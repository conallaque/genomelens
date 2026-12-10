# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""What the PREVENT implementation does, pinned — separately from whether
its coefficients are right.

Two behaviors in this implementation reach a user and previously reached
the dollars: age is protective on some profiles, and being on a statin
raises the estimate. Both are DERIVABLE FROM THE COEFFICIENTS THEMSELVES,
which means they are properties of the interaction structure rather than
mysteries — and pinning them means a future edit that changes either one
has to say so.

The coefficient VALUES are now settled separately: all 40 were verified
against Supplemental Table S12.A of Khan SS et al. *Circulation*
2024;149:430–449 by exact float equality, and the transformation chain
reproduces the worked example in Supplemental Appendix 4 to every printed
digit. See docs/evidence/PREVENT-PRIMARY-SOURCE.md. What that verification
does NOT touch is anything downstream of the risk number — see
docs/evidence/PREVENT-AUDIT.md Part 3.
"""
from __future__ import annotations

import pytest

from wellness.bloodwork import _PREVENT_ASCVD_10YR as C
from wellness.bloodwork import prevent_ascvd_10yr as risk

_TERMS = ("age", "nonHdlC", "hdlC", "sbpLt110", "sbpGte110", "dm", "smoking",
          "egfrLt60", "egfrGte60", "bpTx", "statin", "bpTxSbpGte110",
          "statinNonHdlC", "ageNonHdlC", "ageHdlC", "ageSbpGte110", "ageDm",
          "ageSmoking", "ageEgfrLt60")


# ── structure ────────────────────────────────────────────────────────────

def test_the_model_has_nineteen_predictors_plus_an_intercept() -> None:
    """An independent peer-reviewed description states the PREVENT-CVD base
    equations have 19 coefficients covering risk factors, treatment status
    and age-risk-factor interactions. This is a structural match — it says
    nothing about the values."""
    for sex in ("F", "M"):
        assert set(C[sex]) == set(_TERMS) | {"constant"}
        assert len(_TERMS) == 19


def test_the_two_sexes_are_not_a_copy_paste() -> None:
    assert C["F"] != C["M"]
    differing = [t for t in _TERMS if C["F"][t] != C["M"][t]]
    assert len(differing) == len(_TERMS), "every term should differ"


def test_the_base_model_carries_no_bmi_term() -> None:
    """BMI belongs to other PREVENT outcome models, not the 10-year ASCVD
    base model. A stray BMI term would signal the wrong equation."""
    for sex in ("F", "M"):
        assert not any("bmi" in t.lower() for t in C[sex])


def test_an_unknown_sex_returns_none_rather_than_guessing() -> None:
    assert risk("X", 55, 200, 50, 120, 90) is None
    assert risk("", 55, 200, 50, 120, 90) is None


def test_sex_selects_a_different_equation() -> None:
    f = risk("F", 55, 200, 50, 120, 90)
    m = risk("M", 55, 200, 50, 120, 90)
    assert f is not None and m is not None and f != m


# ── units and transformations ────────────────────────────────────────────

def test_cholesterol_is_converted_to_mmol_per_litre() -> None:
    """The published equation takes non-HDL-C per 1 mmol/L.

    Asserted on behavior, not on source text. Omitting the conversion
    would leave non-HDL-C near 150 instead of near 0.5, adding roughly
    +17 to the linear predictor and pinning every profile at ~100%.
    An earlier version of this test grepped the source for "38.67" and
    would have failed the moment that constant was corrected to the
    paper's own 0.02586 — while a genuinely broken conversion that kept
    the literal would have passed.
    """
    r = risk("F", 55, 200, 50, 120, 90)
    assert r is not None and 0.0 < r < 10.0, (
        f"a 55-year-old with TC 200 / HDL 50 should be low single digits, got {r}")


def test_sbp_is_a_piecewise_spline_with_a_knot_at_110() -> None:
    """Published as a piecewise linear spline, knot 110, per 20 mmHg.

    Asserted on BEHAVIOR. This grepped `inspect.getsource(risk)` for
    "min(sbp, 110)" and broke the moment `risk` became a thin wrapper over
    a domain check — the arithmetic had moved one function down and nothing
    about the spline had changed. Fifth source-text assertion in this
    repository to measure the wrong thing.

    A piecewise spline with a knot at 110 has a distinguishing behavior a
    single line cannot fake: the slope differs either side of 110, and the
    two arms meet there. Both are checked below 130 and above, using the
    unchecked entry point because 100 mmHg and 90 mmHg straddle the knot
    while staying inside the fitted domain.
    """
    from wellness.bloodwork import _prevent_ascvd_10yr_unchecked as raw
    base = dict(sex="F", total_chol=200, hdl=50, egfr=90, age=55)

    def at(sbp):
        return raw(sbp=sbp, **base)

    below = at(100) - at(95)          # lower arm, coefficient sbpLt110
    above = at(140) - at(135)         # upper arm, coefficient sbpGte110
    assert below * above < 0, (
        "the arms must have opposite signs: sbpLt110 is negative and "
        f"sbpGte110 positive, got {below:.5f} and {above:.5f}")
    # continuous at the knot: approaching 110 from both sides agrees
    assert at(110) == pytest.approx(at(110.0001), abs=1e-3)
    assert at(110) == pytest.approx(at(109.9999), abs=1e-3)


def test_the_sbp_spline_is_continuous_at_the_knot() -> None:
    """A discontinuity at 110 would be a transformation error visible
    without the primary source."""
    lo = risk("F", 55, 200, 50, 109.999, 90)
    hi = risk("F", 55, 200, 50, 110.001, 90)
    assert abs(lo - hi) < 1e-3


def test_the_egfr_spline_is_continuous_at_the_knot() -> None:
    lo = risk("F", 55, 200, 50, 120, 59.999)
    hi = risk("F", 55, 200, 50, 120, 60.001)
    assert abs(lo - hi) < 1e-3


def test_the_output_is_a_percentage_in_range() -> None:
    for age in (30, 55, 79):
        for sbp in (90, 120, 200):
            for egfr in (15, 60, 120):
                r = risk("M", age, 300, 30, sbp, egfr, 1, 1, 1, 1)
                assert 0.0 <= r <= 100.0


# ── the two monotonicity behaviors, explained not assumed ───────────────

def test_the_statin_sign_flip_is_the_interaction_term() -> None:
    """d(x)/d(statin) = statin + statinNonHdlC * nonHdlC_centred, so the
    statin term turns positive once non-HDL-C is high enough. Measured
    flip: 162.5 mg/dL (F), 164.6 mg/dL (M) — matching the ~163 mg/dL the
    audit found empirically."""
    for sex, expected in (("F", 162.5), ("M", 164.6)):
        c = C[sex]
        assert c["statinNonHdlC"] > 0 > c["statin"], "opposite signs"
        nh_flip = -c["statin"] / c["statinNonHdlC"]
        mgdl = (nh_flip + 3.5) / 0.02586
        assert mgdl == pytest.approx(expected, abs=0.5)


def test_a_statin_raises_the_estimate_above_the_flip_point() -> None:
    """Observed end to end, not just in the coefficients."""
    hi = dict(sex="F", age=65, total_chol=280, hdl=40, sbp=150, egfr=70,
              diabetes=1, smoking=1)
    assert risk(**hi, statin=1) > risk(**hi, statin=0)


def test_a_statin_lowers_the_estimate_below_the_flip_point() -> None:
    """The sign flip is a flip, not a constant wrong sign — which is what
    distinguishes an interaction from a transcription error."""
    lo = dict(sex="F", age=65, total_chol=150, hdl=60, sbp=150, egfr=70,
              diabetes=1, smoking=1)
    assert risk(**lo, statin=1) < risk(**lo, statin=0)


def test_age_is_protective_only_when_the_interactions_outweigh_it() -> None:
    """Six negative age interactions sum against a +0.72 main effect. On a
    maximally adverse profile the sum wins; on a clean profile it does not.
    """
    c = C["F"]
    adverse = dict(sex="F", total_chol=280, hdl=40, sbp=160, egfr=45,
                   diabetes=1, smoking=1)
    assert risk(**adverse, age=30) > risk(**adverse, age=79), (
        "the audit's profile: age protective")
    clean = dict(sex="F", total_chol=170, hdl=60, sbp=115, egfr=95,
                 diabetes=0, smoking=0)
    assert risk(**clean, age=30) < risk(**clean, age=79), (
        "and on a clean profile age is harmful, as it must be")
    assert all(c[t] < 0 for t in ("ageNonHdlC", "ageSbpGte110", "ageDm",
                                  "ageSmoking", "ageEgfrLt60"))
    assert c["age"] > 0


def test_age_protection_is_confined_to_adverse_profiles() -> None:
    """If age were protective on a healthy profile too, the main age
    coefficient would be suspect rather than the interactions."""
    healthy = dict(sex="M", total_chol=160, hdl=65, sbp=110, egfr=100,
                   diabetes=0, smoking=0, bp_treated=0, statin=0)
    ages = [risk(**healthy, age=a) for a in (35, 45, 55, 65, 75)]
    assert ages == sorted(ages), "risk must rise with age when nothing else does"


def test_these_tests_do_not_claim_the_coefficients_are_correct() -> None:
    """Guard against this file being mistaken for verification.

    Everything above tests the implementation's internal consistency. The
    VALUES came from a third-party package encoding rather than the paper
    they cite, and no test here can detect an error inherited from that
    source."""
    import pathlib
    src = pathlib.Path("wellness/bloodwork.py").read_text()
    assert "preventr" in src, (
        "the provenance comment must stay until the values are verified "
        "against Khan et al. 2024")
