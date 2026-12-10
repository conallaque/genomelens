# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""PREVENT against its primary source, offline.

Every literal below was transcribed from Khan SS et al., *Circulation*
2024;149:430–449 — from Supplemental Appendix 4, which prints the equations
in closed algebraic form, and from Supplemental Table S12.A, which tabulates
the same coefficients. Retrieval log and the 40/40 float-equality comparison:
docs/evidence/PREVENT-PRIMARY-SOURCE.md.

What each test here is actually worth:

* `test_the_ascvd_coefficients_match_the_published_equation` is a CHANGE
  DETECTOR, and is labeled as one. It cannot re-derive the coefficients — it
  compares two transcriptions of the same table. Its job is to make an edit to
  `_PREVENT_ASCVD_10YR` impossible to make silently.
* `test_the_published_worked_example_reproduces` is the real oracle. It is the
  only test in the repo anchored to a number the authors published rather than
  to this repo's own behavior, and it exercises centring, both splines, both
  unit conversions, every interaction, the logistic link and the ×100 at once.
"""
from __future__ import annotations

import math as _math

import pytest

from econ.economic_result import Unestablished

import wellness.bloodwork as bw
from wellness.bloodwork import _PREVENT_ASCVD_10YR as C

# Supplemental Appendix 4, "10 year ASCVD Risk", Women and Men; identical to
# Supplemental Table S12.A columns D and E.
_PUBLISHED_ASCVD = {
    "F": {"constant": -3.819975, "age": 0.719883, "nonHdlC": 0.1176967,
          "hdlC": -0.151185, "sbpLt110": -0.0835358, "sbpGte110": 0.3592852,
          "dm": 0.8348585, "smoking": 0.4831078, "egfrLt60": 0.4864619,
          "egfrGte60": 0.0397779, "bpTx": 0.2265309, "statin": -0.0592374,
          "bpTxSbpGte110": -0.0395762, "statinNonHdlC": 0.0844423,
          "ageNonHdlC": -0.0567839, "ageHdlC": 0.0325692,
          "ageSbpGte110": -0.1035985, "ageDm": -0.2417542,
          "ageSmoking": -0.0791142, "ageEgfrLt60": -0.1671492},
    "M": {"constant": -3.500655, "age": 0.7099847, "nonHdlC": 0.1658663,
          "hdlC": -0.1144285, "sbpLt110": -0.2837212, "sbpGte110": 0.3239977,
          "dm": 0.7189597, "smoking": 0.3956973, "egfrLt60": 0.3690075,
          "egfrGte60": 0.0203619, "bpTx": 0.2036522, "statin": -0.0865581,
          "bpTxSbpGte110": -0.0322916, "statinNonHdlC": 0.114563,
          "ageNonHdlC": -0.0300005, "ageHdlC": 0.0232747,
          "ageSbpGte110": -0.0927024, "ageDm": -0.2018525,
          "ageSmoking": -0.0970527, "ageEgfrLt60": -0.1217081},
}

# Supplemental Table S12.A, sheet `Table S12A base 10yr`, column B — the
# 10-year TOTAL CVD equation for women. Verified against that column the same
# way the ASCVD columns were: all 20 compared by exact float equality, zero
# mismatches, so the worked example below is not resting on an unchecked
# transcription. Present ONLY as the oracle for that example; this repo does
# not implement total CVD and must not start doing so from these numbers.
_TOTAL_CVD_WOMEN_ORACLE = {
    "constant": -3.307728, "age": 0.7939329, "nonHdlC": 0.0305239,
    "hdlC": -0.1606857, "sbpLt110": -0.2394003, "sbpGte110": 0.3600781,
    "dm": 0.8667604, "smoking": 0.5360739, "egfrLt60": 0.6045917,
    "egfrGte60": 0.0433769, "bpTx": 0.3151672, "statin": -0.1477655,
    "bpTxSbpGte110": -0.0663612, "statinNonHdlC": 0.1197879,
    "ageNonHdlC": -0.0819715, "ageHdlC": 0.0306769,
    "ageSbpGte110": -0.0946348, "ageDm": -0.27057, "ageSmoking": -0.078715,
    "ageEgfrLt60": -0.1637806,
}


# ── coefficient parity ───────────────────────────────────────────────────

def test_the_ascvd_coefficients_match_the_published_equation() -> None:
    """CHANGE DETECTOR, not an independent derivation. See module docstring."""
    for sex in ("F", "M"):
        assert set(C[sex]) == set(_PUBLISHED_ASCVD[sex]), "term set drifted"
        for term, published in _PUBLISHED_ASCVD[sex].items():
            assert float(C[sex][term]) == float(published), (
                f"{sex}/{term}: repo {C[sex][term]!r} != published {published!r}")


def test_the_two_sexes_are_not_the_same_equation() -> None:
    """Every one of the 20 terms differs between sexes in the published
    table, so a copy-paste of one column over the other is detectable."""
    shared = [t for t in C["F"] if C["F"][t] == C["M"][t]]
    assert shared == [], f"identical across sexes: {shared}"


def test_bmi_is_absent_because_ascvd_does_not_use_it() -> None:
    """S12.A leaves the three BMI rows blank for ASCVD and fills them only
    for heart failure. An implementation that grew a BMI term would be
    importing the HF model by mistake."""
    assert not [t for t in C["F"] if "bmi" in t.lower()]


# ── the published worked example ─────────────────────────────────────────

def test_the_published_worked_example_reproduces() -> None:
    """Supplemental Appendix 4, Table S25.

    "10 year total CVD risk of 50-year-old women, 200 mg/dL Total
    cholesterol, 45 mg/dL HDL cholesterol, Treated SBP 160 mm Hg, Diabetes,
    No smoking, eGFR 90" → log-odds -1.75961, risk 0.146839 = 14.68%.

    The equations for all five outcomes share one transformation chain, so
    swapping in the published total-CVD column lets this repo's own code be
    checked against a number its authors printed. Nothing here touches the
    ASCVD path's coefficients.
    """
    original = bw._PREVENT_ASCVD_10YR
    try:
        bw._PREVENT_ASCVD_10YR = {"F": _TOTAL_CVD_WOMEN_ORACLE}
        got = bw.prevent_ascvd_10yr("F", 50, 200, 45, 160, 90,
                                    diabetes=1, smoking=0, bp_treated=1,
                                    statin=0)
    finally:
        bw._PREVENT_ASCVD_10YR = original
    assert got is not None
    assert round(got / 100.0, 6) == 0.146839, (
        f"published 0.146839, got {got / 100.0:.8f}")


def test_the_conversion_factor_is_the_published_one() -> None:
    """The worked example is the discriminator between 0.02586 and 1/38.67.

    Dividing by 38.67 is what this repo did before the primary source was
    retrieved. It is wrong by 6.2e-6 relative — far too small to matter
    clinically, and large enough to miss the published example in its last
    printed digit. That is the whole case for the change: not that anyone
    was harmed, but that the paper prints a number and the repo can hit it
    exactly.

    Both candidates are evaluated here, independently of the production
    function, so the test shows the old constant FAILING rather than merely
    showing the new one passing.
    """
    def worked_example(to_mmol) -> float:
        c, a = _TOTAL_CVD_WOMEN_ORACLE, (50 - 55) / 10.0
        nh = to_mmol(200 - 45) - 3.5
        hd = (to_mmol(45) - 1.3) / 0.3
        sh = (max(160, 110) - 130) / 20.0
        x = (c["constant"] + c["age"] * a + c["nonHdlC"] * nh + c["hdlC"] * hd
             + c["sbpGte110"] * sh + c["dm"] + c["bpTx"]
             + c["bpTxSbpGte110"] * sh + c["ageNonHdlC"] * (a * nh)
             + c["ageHdlC"] * (a * hd) + c["ageSbpGte110"] * (a * sh)
             + c["ageDm"] * a)
        return _math.exp(x) / (1 + _math.exp(x))

    published = worked_example(lambda mg: mg * 0.02586)
    superseded = worked_example(lambda mg: mg / 38.67)
    assert round(published, 6) == 0.146839, "the paper's own factor"
    assert round(superseded, 6) != 0.146839, (
        "if this ever passes, the example no longer discriminates and this "
        f"test is worthless: {superseded:.8f}")

    original = bw._PREVENT_ASCVD_10YR
    try:
        bw._PREVENT_ASCVD_10YR = {"F": _TOTAL_CVD_WOMEN_ORACLE}
        got = bw.prevent_ascvd_10yr("F", 50, 200, 45, 160, 90,
                                    diabetes=1, bp_treated=1)
    finally:
        bw._PREVENT_ASCVD_10YR = original
    assert got / 100.0 == pytest.approx(published, abs=1e-12), (
        "production uses the published factor")


# ── the domain the published model was fitted in ─────────────────────────

def test_the_age_range_is_the_published_one() -> None:
    """Khan et al. fit on adults aged 30-79, and the authors' own
    AHAprevent package returns NA outside it.

    This test used to RECORD the gap — it asserted that out-of-domain input
    was computed rather than refused, so that adding a guard would be a
    deliberate change with a test to update. This is that update.
    """
    assert bw.prevent_ascvd_10yr("F", 25, 200, 50, 120, 90) is None
    assert bw.prevent_ascvd_10yr("F", 95, 200, 50, 120, 90) is None
    assert bw.prevent_ascvd_10yr("F", 30, 200, 50, 120, 90) is not None
    assert bw.prevent_ascvd_10yr("F", 79, 200, 50, 120, 90) is not None


@pytest.mark.parametrize("kw,field", [
    (dict(total_chol=100), "total_chol"),
    (dict(total_chol=400), "total_chol"),
    (dict(hdl=10), "hdl"),
    (dict(hdl=150), "hdl"),
    (dict(sbp=60), "sbp"),
    (dict(sbp=260), "sbp"),
])
def test_out_of_range_biomarkers_are_refused_and_named(kw, field) -> None:
    """Was `test_out_of_range_biomarkers_are_currently_unguarded`.

    The ranges are the ones `AHAprevent` enforces at
    AHA_prevent_equations.R:364-370. A refusal must NAME the offending
    field and value — "could not calculate" gives a reader nothing to act
    on.
    """
    base = dict(sex="F", age=55, total_chol=200, hdl=50, sbp=120, egfr=90)
    base.update(kw)
    value, chk = bw.prevent_ascvd_10yr_detailed(**base)
    assert value is None, f"{kw} was computed rather than refused"
    assert not chk.ok
    offenders = {v.field_name for v in chk.violations}
    assert offenders == {field}, offenders
    v = chk.violations[0]
    assert v.reason is Unestablished.OUT_OF_DOMAIN
    assert str(list(kw.values())[0]) in str(v.value)
    assert v.source, "the refusal cites the source line it came from"


def test_the_domain_boundaries_themselves_are_accepted() -> None:
    """Inclusive bounds. An exclusive reading would refuse a valid TC of
    exactly 130, which the source accepts."""
    for kw in (dict(total_chol=130), dict(total_chol=320), dict(hdl=20),
               dict(hdl=100), dict(sbp=90), dict(sbp=200)):
        base = dict(sex="F", age=55, total_chol=200, hdl=50, sbp=120,
                    egfr=90)
        base.update(kw)
        assert bw.prevent_ascvd_10yr(**base) is not None, kw


def test_a_missing_input_is_not_reported_as_out_of_domain() -> None:
    """§8. Different remedies: a missing HDL-C is collectable, an HDL-C of
    10 mg/dL is a correct datum the model does not cover."""
    base = dict(sex="F", age=55, total_chol=200, hdl=50, sbp=120, egfr=90)
    _, absent = bw.prevent_ascvd_10yr_detailed(**{**base, "hdl": None})
    _, outside = bw.prevent_ascvd_10yr_detailed(**{**base, "hdl": 10})
    assert absent.worst_reason is Unestablished.MISSING
    assert outside.worst_reason is Unestablished.OUT_OF_DOMAIN
    assert absent.worst_reason.is_a_data_gap is True
    assert outside.worst_reason.is_a_data_gap is False


def test_an_unrecognised_sex_token_is_refused_not_prefix_matched() -> None:
    """The old code did `(sex or "").upper()[:1]`, so "Fnord" became "F"
    and was silently scored as female. A prefix match on an unrecognized
    token is a guess."""
    v, chk = bw.prevent_ascvd_10yr_detailed("Fnord", 55, 200, 50, 120, 90)
    assert v is None
    assert chk.worst_reason is Unestablished.INVALID_TYPE
    assert {x.field_name for x in chk.violations} == {"sex"}
    # and the encodings the source uses still work
    assert bw.prevent_ascvd_10yr("1", 55, 200, 50, 120, 90) == \
        bw.prevent_ascvd_10yr("F", 55, 200, 50, 120, 90)
    assert bw.prevent_ascvd_10yr("0", 55, 200, 50, 120, 90) == \
        bw.prevent_ascvd_10yr("M", 55, 200, 50, 120, 90)


def test_bmi_is_not_a_domain_constraint_on_ascvd() -> None:
    """AHA_prevent_equations.R:388 sets only the HEART FAILURE outputs to
    NA outside BMI 18.5-40. Enforcing it on ASCVD would refuse valid
    estimates, so the omission is deliberate rather than an oversight."""
    from econ.prevent_domain import BMI_BOUNDS_HF_ONLY, CONTINUOUS_BOUNDS
    assert "bmi" not in CONTINUOUS_BOUNDS
    assert BMI_BOUNDS_HF_ONLY[:2] == (18.5, 40.0)
    assert "388" in BMI_BOUNDS_HF_ONLY[2]


def test_egfr_is_bounded_below_only_not_at_the_spline_knots() -> None:
    """The 60 and 90 knots are a functional form, not a domain. The source
    requires only `egfr > 0` (AHA_prevent_equations.R:379), so an eGFR of
    15 is in-domain and must be computed."""
    base = dict(sex="F", age=55, total_chol=200, hdl=50, sbp=120)
    assert bw.prevent_ascvd_10yr(**base, egfr=15) is not None
    assert bw.prevent_ascvd_10yr(**base, egfr=140) is not None
    v, chk = bw.prevent_ascvd_10yr_detailed(**base, egfr=0)
    assert v is None and chk.worst_reason is Unestablished.OUT_OF_DOMAIN
