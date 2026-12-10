# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Levine PhenoAge: correct coefficients, honest absence, no fabricated age.

A phenotypic age below chronological age is a legitimate finding, so nothing
here rejects a result for being "too young". Correctness is enforced at the
INPUTS and at the provenance of chronological age, never by a threshold on the
output.
"""

import math

import pytest

from wellness.bloodwork import _phenoage, _phenoage_core


# A mid-range adult profile in US clinical units, used as a fixed anchor.
PROFILE = dict(albumin_gdl=4.2, creatinine_mgdl=0.9, glucose_mgdl=92.0,
               crp_mgL=1.0, lymph_pct=30.0, mcv=90.0, rdw=13.0, alp=70.0,
               wbc=6.0, age=40.0)


def _call(**over):
    d = {**PROFILE, **over}
    return _phenoage_core(d["albumin_gdl"], d["creatinine_mgdl"],
                          d["glucose_mgdl"], d["crp_mgL"], d["lymph_pct"],
                          d["mcv"], d["rdw"], d["alp"], d["wbc"], d["age"])


# ── the published model ──────────────────────────────────────────────────

def test_the_implemented_coefficients_match_levine_2018():
    """Recompute the linear predictor independently and compare.

    Coefficients per Levine et al., Aging 2018 (doi:10.18632/aging.101414),
    applied to SI units: albumin g/L, creatinine umol/L, glucose mmol/L,
    ln(CRP) in mg/dL.
    """
    d = PROFILE
    alb = d["albumin_gdl"] * 10.0
    creat = d["creatinine_mgdl"] * 88.4017
    glu = d["glucose_mgdl"] / 18.0182
    crp = max(d["crp_mgL"] / 10.0, 1e-3)
    # PUBLISHED INTERCEPT, -19.9067 (Levine 2018, Table 2). This test
    # carried -19.907, the same rounding production carried, so it
    # compared production against a transcription of production rather
    # than against the paper -- and agreed for the wrong reason. The
    # rounding biased every result by a constant +0.0033 years.
    xb = (-19.9067
          - 0.0336 * alb + 0.0095 * creat + 0.1953 * glu + 0.0954 * math.log(crp)
          - 0.0120 * d["lymph_pct"] + 0.0268 * d["mcv"] + 0.3306 * d["rdw"]
          + 0.00188 * d["alp"] + 0.0554 * d["wbc"] + 0.0804 * d["age"])
    g = 0.0076927
    m = 1.0 - math.exp(-math.exp(xb) * (math.exp(120 * g) - 1.0) / g)
    expected = 141.50225 + math.log(-0.00553 * math.log(1.0 - m)) / 0.090165

    pa, _ = _call()
    assert pa == pytest.approx(expected, rel=1e-9)


def test_mortality_is_a_probability():
    _, m = _call()
    assert 0.0 < m < 1.0


def test_age_moves_phenoage_in_the_expected_direction():
    younger, _ = _call(age=30.0)
    older, _ = _call(age=60.0)
    assert older > younger


def test_a_favourable_profile_can_be_younger_than_chronological_age():
    """A phenotypic age below chronological age is a legitimate result and must
    not be clamped, floored, or flagged away."""
    pa, _ = _call(albumin_gdl=4.9, crp_mgL=0.2, glucose_mgdl=80.0,
                  rdw=11.8, wbc=4.5, age=40.0)
    assert pa < 40.0


# ── chronological age provenance ─────────────────────────────────────────

def test_phenoage_is_withheld_when_any_input_including_age_is_missing():
    """The engine's MODEL_DEFAULT age must never generate a personal PhenoAge.

    The structural guarantee is that the calculation requires every input to be
    present; there is no default substituted for a missing one.

    ASSERTED AS BEHAVIOR, NOT AS SOURCE TEXT. This grepped
    `compute_advanced_indices` for the literal string
    "all(x is not None for x in pa_inputs)", so it proved that a
    particular line existed -- not that a missing input was refused. It
    broke when the guard moved into `wellness.phenoage_inputs`, while the
    guarantee it names was strictly stronger there. A test keyed to an
    implementation detail cannot survive a correct refactor and cannot
    detect an incorrect one.
    """
    from wellness import phenoage_inputs as pai

    complete = {"albumin": 4.4, "creatinine": 1.0, "fasting_glucose": 90.0,
                "crp": 1.0, "lymphocyte_pct": 30.0, "mcv": 90.0,
                "rdw": 13.0, "alp": 65.0, "wbc": 5.5}

    # With an age supplied, the panel resolves.
    assert pai.normalize(complete, 41.0)["status"] == pai.AVAILABLE

    # With NO age, it refuses and names the age -- no default is taken.
    no_age = pai.normalize(complete, None)
    assert no_age["status"] == pai.UNAVAILABLE_MISSING_INPUT
    assert "age" in no_age["missing"]
    assert "age" not in no_age["values"]

    # And every other required input behaves the same way.
    for marker in sorted(complete):
        short = {k: v for k, v in complete.items() if k != marker}
        out = pai.normalize(short, 41.0)
        assert out["status"] == pai.UNAVAILABLE_MISSING_INPUT, marker
        assert out["values"].get(marker) is None, marker


def test_the_wellness_package_does_not_import_the_engine_age_default():
    """Structural barrier: the econ horizon default cannot reach PhenoAge."""
    import pathlib
    root = pathlib.Path(__file__).resolve().parents[2] / "wellness"
    for f in root.glob("*.py"):
        text = f.read_text()
        assert "_resolve_age" not in text, f"{f.name} imports the engine age resolver"
        assert "DEFAULT_HORIZON_AGE" not in text, f"{f.name} imports the horizon default"


# ── sign convention ──────────────────────────────────────────────────────

def test_age_acceleration_sign_convention():
    """accel = phenoage - chronological; negative means phenotypically younger."""
    from report.renderers import build_biological_age_html
    html = build_biological_age_html({"clinical": {"advanced": {"biological_age": {
        "phenoage": 31.0, "chronological": 40, "accel": -9.0}}}})
    assert "younger than" in html
    html2 = build_biological_age_html({"clinical": {"advanced": {"biological_age": {
        "phenoage": 49.0, "chronological": 40, "accel": 9.0}}}})
    assert "older than" in html2


# ── reporting semantics ──────────────────────────────────────────────────

def test_absence_is_explained_rather_than_silent():
    """A vanishing section is indistinguishable from a removed feature."""
    from report.renderers import build_biological_age_html
    html = build_biological_age_html(None)
    assert "cannot be derived from DNA" in html
    assert "--bloodwork" in html


def test_the_result_is_not_presented_as_genomic():
    from report.renderers import build_biological_age_html
    html = build_biological_age_html({"clinical": {"advanced": {"biological_age": {
        "phenoage": 31.0, "chronological": 40, "accel": -9.0}}}})
    assert "not</strong> a genomic result" in html
    assert "Levine PhenoAge" in html


def test_a_dna_only_run_does_not_fabricate_a_biological_age():
    from pipeline import _biological_age_summary_line
    line = _biological_age_summary_line(None, False)
    assert "not computed" in line
    assert not any(ch.isdigit() for ch in line.split("—")[0])


# ── numerical robustness ─────────────────────────────────────────────────

@pytest.mark.parametrize("field,value", [
    ("age", -1.0), ("glucose_mgdl", -5.0), ("wbc", -1.0),
    ("lymph_pct", 140.0), ("lymph_pct", -2.0),
])
def test_impossible_representations_are_refused(field, value):
    """Representation errors are refused; abnormal-but-possible labs are not.

    Note what is deliberately NOT rejected: a lymphocyte percentage of 0.30.
    It looks like a fraction in the wrong representation, but 0.3% is also
    genuine severe lymphopenia. The two are indistinguishable from the number
    alone, so refusing it would reject real pathology. That question belongs
    to the input schema, not to a range check here."""
    with pytest.raises(ValueError):
        _call(**{field: value})


@pytest.mark.parametrize("field", ["glucose_mgdl", "age", "wbc"])
def test_non_numeric_inputs_are_refused(field):
    with pytest.raises(ValueError):
        _call(**{field: "90"})


def test_abnormal_but_possible_values_remain_analysable():
    """Validation must not reject genuine pathology."""
    pa, _ = _call(crp_mgL=180.0, glucose_mgdl=310.0, wbc=22.0, alp=400.0)
    assert math.isfinite(pa)


def test_crp_at_zero_does_not_raise_a_math_domain_error():
    """ln(CRP) is undefined at zero; the implementation floors it."""
    pa, m = _call(crp_mgL=0.0)
    assert math.isfinite(pa)


@pytest.mark.parametrize("bad", [float("nan"), float("inf")])
def test_non_finite_inputs_do_not_produce_a_finite_confident_answer(bad):
    with pytest.raises(ValueError):
        _call(glucose_mgdl=bad)
