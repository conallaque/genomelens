# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The mortality layer: semantics, fail-closed loading, and the pin.

These tests exist because a lifetime model can be numerically
sophisticated and fundamentally wrong in ways that leave every output
looking plausible. Each one targets a specific way that happens.
"""
from __future__ import annotations

import hashlib
import json
import math
import pathlib

import pytest

from econ.lifetime import mortality as m
from econ.mortality_semantics import (AgeOutsideTable, MeasureType,
                                      MortalityDataUnavailable,
                                      MortalityEffectState, MortalityRole,
                                      mx_to_annual_probability,
                                      qx_to_annual_probability,
                                      to_annual_probability)

CSV = pathlib.Path("data/econ/mortality/ssa_period_life_table_2023_TR2026.csv")
PROV = pathlib.Path(
    "data/econ/mortality/ssa_period_life_table_2023_TR2026.provenance.json")


# ── the pin ──────────────────────────────────────────────────────────

def test_the_vendored_table_matches_its_recorded_checksum():
    """If this fails the mortality data changed. That must be deliberate."""
    prov = json.loads(PROV.read_text())
    assert hashlib.sha256(CSV.read_bytes()).hexdigest() == prov["sha256"]


def test_the_provenance_records_everything_needed_to_re_derive_it():
    prov = json.loads(PROV.read_text())
    for k in ("source_agency", "publication_title", "vintage_stamp_verbatim",
              "data_year", "source_url", "retrieval_date", "measure_type",
              "unit_verbatim_from_source", "age_interval", "licence",
              "sha256", "extraction_script", "row_count"):
        assert prov.get(k), f"provenance missing {k}"


def test_the_pin_is_the_file_not_the_url():
    """The upstream endpoint rolls: the current vintage lives at a bare
    address that will serve a later year without erroring. So the
    vintage stamp must be recorded, not just the URL."""
    prov = json.loads(PROV.read_text())
    assert "2023" in prov["vintage_stamp_verbatim"]
    assert "2026 Trustees Report" in prov["vintage_stamp_verbatim"]
    assert any("ROLLING ENDPOINT" in c for c in prov["caveats"])


def test_table_integrity():
    tbl = m.qx_table("Male")
    assert sorted(tbl) == list(range(0, 120))
    assert all(0.0 < q <= 1.0 for q in tbl.values())
    assert not any(math.isnan(q) for q in tbl.values())


def test_mortality_rises_across_decades_but_is_not_asserted_monotone():
    """A real table has an adolescent accident hump that falls again, so
    per-age monotonicity is a false expectation. Decades are the
    biologically true claim."""
    for sex in ("Male", "Female"):
        tbl = m.qx_table(sex)
        for lo, hi in ((30, 40), (40, 50), (50, 60), (60, 70), (70, 80)):
            assert tbl[hi] > tbl[lo]


def test_the_terminal_age_convention_is_not_asserted_to_be_one():
    """This vintage closes at 0.926604 and the previous one at 1.0. An
    equality test here would fail on an equally correct table."""
    assert m.qx_table("Male")[119] < 1.0


# ── semantics: Mx is not q_x ─────────────────────────────────────────

def test_the_two_measures_are_not_interchangeable():
    assert MeasureType.MX_CENTRAL_RATE.needs_rate_conversion
    assert not MeasureType.QX_ANNUAL_PROBABILITY.needs_rate_conversion
    assert MeasureType.MX_CENTRAL_RATE.is_a_rate
    assert MeasureType.QX_ANNUAL_PROBABILITY.is_a_probability


def test_the_production_dataset_declares_itself_a_probability():
    ds = m.dataset()
    assert ds.measure_type is MeasureType.QX_ANNUAL_PROBABILITY
    assert not ds.needs_rate_conversion
    assert ds.role is MortalityRole.PRODUCTION
    assert ds.may_drive_production


def test_converting_a_probability_as_if_it_were_a_rate_understates_it():
    """The silent error this module exists to prevent: applying
    1-exp(-q) to a q_x shrinks it, lengthening modeled life."""
    q = 0.05
    assert qx_to_annual_probability(q) == q
    assert mx_to_annual_probability(q) < q


def test_dispatch_is_on_the_measure_not_the_callers_choice():
    q = 0.05
    assert to_annual_probability(q, MeasureType.QX_ANNUAL_PROBABILITY) == q
    assert to_annual_probability(q, MeasureType.MX_CENTRAL_RATE) == \
        pytest.approx(1 - math.exp(-q))


def test_a_qx_cannot_be_rescaled_to_another_interval():
    with pytest.raises(ValueError, match="one year of age"):
        to_annual_probability(0.05, MeasureType.QX_ANNUAL_PROBABILITY, years=5)


@pytest.mark.parametrize("bad", [-0.1, 1.5])
def test_an_impossible_probability_is_refused(bad):
    with pytest.raises(ValueError):
        qx_to_annual_probability(bad)


# ── fail closed ──────────────────────────────────────────────────────

def test_a_missing_dataset_raises_rather_than_returning_an_empty_table(
        monkeypatch):
    """PHASE 4. The older loader answered a missing file with {} and its
    caller substituted a flat 2%/yr for every age -- measured at 17.84
    life-years against 19.12, a 6.7% swing no reader could see."""
    monkeypatch.setattr(m, "_CSV", pathlib.Path("/nonexistent/table.csv"))
    m.dataset.cache_clear()
    m.qx_table.cache_clear()
    with pytest.raises(MortalityDataUnavailable, match="Nothing substitutes"):
        m.dataset()
    m.dataset.cache_clear()
    m.qx_table.cache_clear()


def test_a_tampered_dataset_raises(monkeypatch, tmp_path):
    """A file that changed without its provenance changing is refused."""
    fake = tmp_path / "t.csv"
    fake.write_text(CSV.read_text() + "999,Male,0.5,0.1\n")
    monkeypatch.setattr(m, "_CSV", fake)
    m.dataset.cache_clear()
    with pytest.raises(MortalityDataUnavailable, match="checksum mismatch"):
        m.dataset()
    m.dataset.cache_clear()
    m.qx_table.cache_clear()


@pytest.mark.parametrize("age", [-1, 120, 500])
def test_an_age_outside_the_table_raises_instead_of_defaulting(age):
    """PHASE 5. `lt.get(age, 0.02)` was worse than a missing file: it
    corrupts part of a curve whose other ages are authoritative, so the
    output stays plausible everywhere."""
    with pytest.raises(AgeOutsideTable, match="No default stands in"):
        m.qx_for_age(age, "Male")


@pytest.mark.parametrize("age", [None, "forty", 40.5, float("nan"), True])
def test_an_unusable_age_is_refused_rather_than_coerced(age):
    with pytest.raises((TypeError, AgeOutsideTable)):
        m.qx_for_age(age, "Male")


def test_no_flat_hazard_default_survives_as_code():
    """Checks CODE, not prose. The module documents the defect it
    removed, so a bare substring search matches its own explanation --
    which is how a regression test can pass while testing nothing.
    """
    import ast
    tree = ast.parse(pathlib.Path("econ/lifetime/mortality.py").read_text())
    defaults = [n.value for n in ast.walk(tree)
                if isinstance(n, ast.Constant) and isinstance(n.value, float)]
    assert 0.02 not in defaults, "a flat hazard literal is back in the code"
    calls = [n for n in ast.walk(tree)
             if isinstance(n, ast.Call)
             and isinstance(n.func, ast.Attribute) and n.func.attr == "get"
             and len(n.args) > 1]
    assert not calls, "a .get() with a fallback can hide a missing age"


# ── sex handling ─────────────────────────────────────────────────────

def test_sex_is_not_defaulted_to_a_population_average():
    """PHASE 13. Silently collapsing an unknown sex to an average is how
    a stratified result becomes the mean without saying so."""
    with pytest.raises(ValueError, match="no population-average column"):
        m.qx_table("Total")
    with pytest.raises(ValueError):
        m.qx_table("")


def test_the_table_is_genuinely_sex_specific_where_it_claims_to_be():
    male, female = m.qx_table("Male"), m.qx_table("Female")
    assert male[60] != female[60]
    assert male[40] > female[40], "male mortality exceeds female at 40"


def test_sex_specificity_is_claimed_only_where_it_holds():
    """The published table stops distinguishing the sexes at 109."""
    male, female = m.qx_table("Male"), m.qx_table("Female")
    assert male[m.SEX_SPECIFIC_THROUGH_AGE] != \
        female[m.SEX_SPECIFIC_THROUGH_AGE]
    assert male[109] == female[109]


# ── the third mortality-effect state ─────────────────────────────────

def test_only_a_modelled_zero_may_be_exactly_zero():
    S = MortalityEffectState
    assert S.MORTALITY_EFFECT_ZERO_BY_MODEL.requires_exactly_zero
    assert not S.MORTALITY_EFFECT_ESTABLISHED.requires_exactly_zero
    assert not S.MORTALITY_EFFECT_NOT_ESTABLISHED.permits_a_numeric_delta_ly


def test_a_composed_effect_may_be_numeric_but_never_headline():
    """The evidence review found a pathway fitting neither zero nor
    absent: a quantified case-fatality rate times an ASSUMED dose
    effect. It yields a number that is only true with its assumption
    attached, and a headline is where assumptions get dropped."""
    S = MortalityEffectState
    assert S.MORTALITY_EFFECT_COMPOSED.permits_a_numeric_delta_ly
    assert not S.MORTALITY_EFFECT_COMPOSED.permits_a_headline_delta_ly
    assert S.MORTALITY_EFFECT_ESTABLISHED.permits_a_headline_delta_ly
