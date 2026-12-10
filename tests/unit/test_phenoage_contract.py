# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The one canonical PhenoAge input contract.

Two implementations used to answer "is this input usable, and what is its
provenance": `wellness/phenoage_inputs.py` in production, which knew only
AVAILABLE and UNAVAILABLE, and `wellness/phenoage_provenance.py` in
validation, which knew about synthetic inputs but was not on the production
path. Production therefore reported a declared placeholder as a MISSING
marker -- "PhenoAge needs hs-CRP" about a file containing hs-CRP.

Runs entirely on a committed synthetic fixture.
"""
from pathlib import Path

import pytest

from wellness import phenoage_inputs as P

#: BUILT HERE, NOT READ FROM DISK. A committed bloodwork JSON is a file
#: someone will eventually fill with real labs, and `.gitignore` carries
#: `bloodwork*.json` precisely because that has been a hazard -- which also
#: meant a fixture file would not survive a fresh clone. Inline values avoid
#: both problems: nothing resembling a lab panel exists in the repository as
#: data, and the tests run anywhere.
#:
#: Every number is invented. These are provenance tests; what matters is
#: where a value came from, never what it is.
_PANEL = {
    "_synthetic_test_inputs": ["crp", "lymphocyte_pct"],
    "albumin": 4.0, "alp": 80.0, "creatinine": 1.0, "crp": 2.0,
    "fasting_glucose": 100.0, "lymphocyte_pct": 30.0, "mcv": 90.0,
    "rdw": 14.0, "wbc": 6.0,
    "testosterone": 500.0, "free_testosterone": 10.0,
}


@pytest.fixture(scope="module")
def panel():
    return dict(_PANEL)


def _norm(panel, *, age=50.0, drop=(), synthetic=None, **over):
    labs = {k: v for k, v in panel.items()
            if not k.startswith("_") and k not in drop}
    labs.update(over)
    syn = panel.get("_synthetic_test_inputs") if synthetic is None else synthetic
    syn_vals = {c: labs.pop(c) for c in (syn or []) if c in labs}
    return P.normalize(labs, age, synthetic=syn_vals)


# ── the vocabulary is the canonical one ───────────────────────────────────
def test_the_provenance_strings_match_the_shared_enum():
    """These are written out rather than imported, because
    `core.marker_provenance` sits inside the hormone subsystem's import
    boundary. A test may import what production may not -- and must, or the
    two drift."""
    from core.marker_provenance import Provenance
    assert P.MEASURED == Provenance.MEASURED.value
    assert P.DERIVED == Provenance.DERIVED.value
    assert P.SYNTHETIC_TEST_INPUT == Provenance.SYNTHETIC_TEST_INPUT.value
    assert P.MISSING == Provenance.MISSING.value
    # USER_SUPPLIED has no counterpart: a typed age is neither a lab result
    # nor a placeholder, and MEASURED would claim a lab drew it.
    assert P.USER_SUPPLIED not in {p.value for p in Provenance}


# ── synthetic is available, not missing ───────────────────────────────────
def test_synthetic_inputs_are_available_not_missing(panel):
    n = _norm(panel)
    assert n["counts"]["missing"] == 0, n["missing"]
    assert n["counts"]["available"] == 10
    for cid in ("crp", "lymphocyte_pct"):
        assert n["inputs"][cid]["state"] == P.INPUT_AVAILABLE
        assert n["inputs"][cid]["provenance"] == P.SYNTHETIC_TEST_INPUT


def test_synthetic_inputs_are_not_promoted_to_measured(panel):
    n = _norm(panel)
    assert n["counts"]["measured"] == 7
    assert n["counts"]["synthetic"] == 2
    assert n["synthetic_inputs"] == ["crp", "lymphocyte_pct"]


def test_a_cli_age_is_user_supplied_not_measured(panel):
    n = _norm(panel)
    assert n["inputs"]["age"]["provenance"] == P.USER_SUPPLIED
    assert n["counts"]["user_supplied"] == 1


# ── the three result states ───────────────────────────────────────────────
def test_synthetic_inputs_give_a_conditional_result(panel):
    assert _norm(panel)["result_state"] == P.PHENOAGE_CONDITIONAL_TEST


def test_an_all_measured_panel_gives_a_measured_result(panel):
    n = _norm(panel, synthetic=[])          # nothing declared synthetic
    assert n["counts"]["synthetic"] == 0
    assert n["result_state"] == P.PHENOAGE_MEASURED


@pytest.mark.parametrize("gone", ["crp", "lymphocyte_pct", "albumin"])
def test_a_truly_absent_input_gives_unavailable(panel, gone):
    n = _norm(panel, drop=(gone,), synthetic=[])
    assert n["result_state"] == P.PHENOAGE_UNAVAILABLE
    assert gone in n["missing"]
    assert n["inputs"][gone]["state"] == P.INPUT_MISSING


def test_no_age_anywhere_gives_unavailable(panel):
    n = _norm(panel, age=None)
    assert n["result_state"] == P.PHENOAGE_UNAVAILABLE
    assert "age" in n["missing"]


# ── present-but-unusable is not missing ───────────────────────────────────
def test_an_out_of_range_value_reports_its_reason_not_an_empty_list(panel):
    """THE 603.8% DEFECT. The value existed, was impossible, and the only
    thing the report could say was that nothing was missing."""
    n = _norm(panel, synthetic=[], lymphocyte_pct=603.8)
    assert n["result_state"] == P.PHENOAGE_UNAVAILABLE
    assert n["missing"] == [], "an out-of-range value is present, not missing"
    assert n["inputs"]["lymphocyte_pct"]["state"] == P.INPUT_OUT_OF_RANGE
    why = n["inputs"]["lymphocyte_pct"]["why"]
    assert "range" in why and "603.8" in str(
        n["inputs"]["lymphocyte_pct"]["value"])


def test_a_non_numeric_value_is_invalid_not_missing(panel):
    n = _norm(panel, synthetic=[], albumin="not a number")
    assert n["inputs"]["albumin"]["state"] == P.INPUT_INVALID
    assert "albumin" not in n["missing"]


# ── CRP conversion happens exactly once ───────────────────────────────────
def test_crp_is_delivered_in_mg_per_litre_and_converted_once(panel):
    """The contract delivers mg/L; `_phenoage_core` divides by 10 to reach
    the mg/dL Levine's coefficients use. Converting here as well would halve
    the logarithm's argument twice over."""
    n = _norm(panel)
    assert n["values"]["crp"] == 2.0, "the contract must not pre-convert"
    assert P.BY_ID["crp"].unit == "mg/L"
    core = Path("wellness/bloodwork.py").read_text()
    i = core.index("def _phenoage_core")
    body = core[i:i + 3000]
    assert body.count("crp_mgL / 10.0") == 1, (
        "CRP must be converted exactly once inside the core")


def test_an_si_declared_crp_converts_and_is_not_double_counted(panel):
    """A caller declaring mg/dL gets one conversion up to mg/L, and the core
    then applies its own single conversion back down."""
    labs = {k: v for k, v in panel.items() if not k.startswith("_")}
    labs["crp"] = 0.2
    n = P.normalize(labs, 50.0, units={"crp": "mg/dL"})
    assert n["values"]["crp"] == pytest.approx(2.0)


# ── the rounding policy is presentation, not model ────────────────────────
def test_the_unrounded_value_is_pinned_so_formatting_cannot_masquerade():
    """A raw value pinned tightly is what keeps a FORMATTING change from
    looking like a MODEL change: the same number displays differently under
    round-half-up and truncation, and only the unrounded figure tells them
    apart.

    Computed from the FICTIONAL fixture panel, never from a real draw.
    """
    from wellness.bloodwork import _phenoage_core
    synthetic_fixture_expected_phenoage = 50.44057305868412
    pa, _ = _phenoage_core(albumin_gdl=4.0, creatinine_mgdl=1.0,
                           glucose_mgdl=100.0, crp_mgL=2.0, lymph_pct=30.0,
                           mcv=90.0, rdw=14.0, alp=80.0, wbc=6.0, age=50.0)
    assert pa == pytest.approx(synthetic_fixture_expected_phenoage, abs=1e-6)
    assert round(pa, 1) == 50.4
