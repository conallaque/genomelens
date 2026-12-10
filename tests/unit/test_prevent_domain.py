# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The PREVENT input domain, and why refusal is not clipping.

Every bound asserted here was read out of `AHAprevent` v1.0.0 — the R package
written by the paper's own authors — not inferred. The count matters: a
previous pass recorded THREE constrained inputs (TC, HDL-C, SBP) and reading
the source found TEN, plus two facts that would have been got wrong by
guessing:

  * eGFR is constrained to `> 0`, not to its 60/90 spline knots.
  * BMI's 18.5–40 bound applies ONLY to the heart-failure model.
"""
from __future__ import annotations

import pytest

from econ.economic_result import Unestablished
from econ.prevent_domain import (BINARY_INPUTS, BMI_BOUNDS_HF_ONLY,
                                 CONTINUOUS_BOUNDS, EGFR_SOURCE, SEX_CODES,
                                 check_domain)

OK = dict(sex="F", age=55, total_chol=200, hdl=50, sbp=120, egfr=90)


def _c(**over):
    return check_domain(**{**OK, **over})


# ── the domain is the source's, and cited ────────────────────────────────

def test_a_plain_in_domain_profile_passes() -> None:
    """Negative control. Without this, every refusal test below could pass
    because the checker refuses everything."""
    c = _c()
    assert c.ok and c.violations == () and c.normalised_sex == "F"


def test_every_bound_cites_the_source_line_it_came_from() -> None:
    for name, (lo, hi, src) in CONTINUOUS_BOUNDS.items():
        assert lo < hi, name
        assert "AHA_prevent_equations.R" in src, name
    for name, src in BINARY_INPUTS.items():
        assert "AHA_prevent_equations.R" in src, name
    assert "AHA_prevent_equations.R" in EGFR_SOURCE


def test_the_published_bounds_are_the_ones_enforced() -> None:
    assert CONTINUOUS_BOUNDS["age"][:2] == (30.0, 79.0)
    assert CONTINUOUS_BOUNDS["total_chol"][:2] == (130.0, 320.0)
    assert CONTINUOUS_BOUNDS["hdl"][:2] == (20.0, 100.0)
    assert CONTINUOUS_BOUNDS["sbp"][:2] == (90.0, 200.0)


def test_ten_inputs_are_constrained_not_three() -> None:
    """The finding that motivated re-reading the source."""
    constrained = set(CONTINUOUS_BOUNDS) | set(BINARY_INPUTS) | {"egfr",
                                                                 "sex"}
    assert len(constrained) == 10, sorted(constrained)
    assert constrained == {"age", "total_chol", "hdl", "sbp", "egfr", "sex",
                           "diabetes", "smoking", "bp_treated", "statin"}


# ── the five reason categories stay separate §8 ──────────────────────────

@pytest.mark.parametrize("over,field,reason", [
    (dict(sbp=225), "sbp", Unestablished.OUT_OF_DOMAIN),
    (dict(age=25), "age", Unestablished.OUT_OF_DOMAIN),
    (dict(egfr=0), "egfr", Unestablished.OUT_OF_DOMAIN),
    (dict(hdl=None), "hdl", Unestablished.MISSING),
    (dict(hdl="unknown"), "hdl", Unestablished.UNKNOWN),
    (dict(total_chol="high"), "total_chol", Unestablished.INVALID_TYPE),
    (dict(sbp=900), "sbp", Unestablished.BIOLOGICALLY_IMPOSSIBLE),
    (dict(age=400), "age", Unestablished.BIOLOGICALLY_IMPOSSIBLE),
    (dict(statin=2), "statin", Unestablished.INVALID_TYPE),
    (dict(diabetes="maybe"), "diabetes", Unestablished.INVALID_TYPE),
    (dict(sex="Fnord"), "sex", Unestablished.INVALID_TYPE),
    (dict(sex=None), "sex", Unestablished.MISSING),
])
def test_each_failure_mode_is_typed_and_named(over, field, reason) -> None:
    c = _c(**over)
    assert not c.ok
    match = [v for v in c.violations if v.field_name == field]
    assert match, f"{field} not named; got {[v.field_name for v in c.violations]}"
    assert match[0].reason is reason, match[0].as_dict()


def test_an_impossible_value_is_not_also_reported_as_out_of_domain() -> None:
    """Reporting both would tell a reader to consult the fitted range for a
    value no human has."""
    c = _c(sbp=900)
    reasons = {v.reason for v in c.violations if v.field_name == "sbp"}
    assert reasons == {Unestablished.BIOLOGICALLY_IMPOSSIBLE}


def test_missing_outranks_out_of_domain_in_the_summary() -> None:
    """With both present, the absent datum is the first thing to say."""
    c = _c(hdl=None, sbp=225)
    assert c.worst_reason is Unestablished.MISSING
    assert len(c.violations) == 2, "both are still reported individually"


def test_the_refusal_detail_names_field_and_value() -> None:
    c = _c(sbp=225)
    assert "sbp" in c.refusal_detail and "225" in c.refusal_detail
    assert "90" in c.refusal_detail and "200" in c.refusal_detail


# ── no clipping, no substitution ─────────────────────────────────────────

def test_nothing_is_clipped_to_a_boundary() -> None:
    """The source specifies no such handling, so inventing one would be a
    silent model change. An out-of-domain SBP must not score as 200."""
    from wellness.bloodwork import prevent_ascvd_10yr as r
    assert r(**{**OK, "sbp": 225}) is None
    at_bound = r(**{**OK, "sbp": 200})
    assert at_bound is not None
    assert r(**{**OK, "sbp": 225}) != at_bound


def test_the_rule_travels_with_the_payload() -> None:
    d = _c(sbp=225).as_dict()
    assert d["ok"] is False
    assert d["reason"] == "out_of_domain"
    assert "never clipped" in d["rule"]
    assert d["violations"][0]["field"] == "sbp"


# ── sex handling ─────────────────────────────────────────────────────────

@pytest.mark.parametrize("token,expect", [("F", "F"), ("M", "M"),
                                          ("f", "F"), ("m", "M"),
                                          ("0", "M"), ("1", "F"),
                                          ("female", "F"), ("MALE", "M")])
def test_accepted_sex_encodings_normalise(token, expect) -> None:
    c = _c(sex=token)
    assert c.ok, c.refusal_detail
    assert c.normalised_sex == expect


@pytest.mark.parametrize("token", ["Fnord", "X", "2", "unknown", "female?",
                                   "MF", ""])
def test_unrecognised_sex_tokens_are_refused(token) -> None:
    """`(sex or "").upper()[:1]` mapped every one of these that starts with
    F or M onto a sex. That is a guess wearing a normalization's clothes."""
    assert not _c(sex=token).ok, token


# ── booleans ─────────────────────────────────────────────────────────────

def test_python_bools_are_accepted_for_the_binary_inputs() -> None:
    assert _c(diabetes=True, smoking=False, bp_treated=True,
              statin=False).ok


def test_a_bool_in_a_continuous_field_is_a_type_error() -> None:
    """`bool` is an `int` in Python, so `sbp=True` would otherwise be
    silently scored as 1 mmHg."""
    c = _c(sbp=True)
    assert not c.ok
    assert c.violations[0].reason is Unestablished.INVALID_TYPE


# ── BMI and eGFR: the two that guessing would get wrong ──────────────────

def test_bmi_does_not_constrain_ascvd() -> None:
    assert "bmi" not in CONTINUOUS_BOUNDS
    assert BMI_BOUNDS_HF_ONLY[:2] == (18.5, 40.0)
    assert "388" in BMI_BOUNDS_HF_ONLY[2], "HF-only line is cited"


def test_egfr_is_bounded_below_only() -> None:
    """The 60/90 knots are a functional form, not a domain."""
    assert _c(egfr=15).ok
    assert _c(egfr=200).ok
    assert not _c(egfr=0).ok
    assert not _c(egfr=-5).ok
