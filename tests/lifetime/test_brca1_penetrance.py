# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Penetrance: the anchors must reproduce, and past risk must not re-enter."""
from __future__ import annotations

import pytest

from econ.lifetime.brca1.penetrance import (BREAST, CURVES, OVARIAN,
                                            REJECTED_AS_PENETRANCE,
                                            Ascertainment,
                                            CumulativeRiskPoint,
                                            PenetranceCurve, SurgeryHandling)


# ── the transformation test the milestone requires ───────────────────

@pytest.mark.parametrize("cancer", ["breast", "ovarian"])
def test_reconstructed_cumulative_risk_matches_every_published_anchor(cancer):
    """ITEM 5. A permanent validation test: the curve must reproduce
    its own source at every age the source publishes."""
    curve = CURVES[cancer]
    for p in curve.points:
        assert curve.cumulative_to(p.age) == pytest.approx(p.value, abs=1e-12)


def test_cumulative_risk_is_zero_before_the_start_age():
    assert BREAST.cumulative_to(20) == 0.0
    assert OVARIAN.cumulative_to(30) == 0.0


def test_cumulative_risk_is_non_decreasing():
    prev = -1.0
    for age in range(20, 100):
        v = BREAST.cumulative_to(age)
        assert v >= prev
        prev = v


def test_a_point_outside_its_own_interval_is_refused():
    """One candidate source prints exactly this defect."""
    with pytest.raises(ValueError, match="outside its own interval"):
        CumulativeRiskPoint(40, 0.052, 0.064, 0.096)


def test_a_decreasing_cumulative_curve_is_refused():
    with pytest.raises(ValueError, match="non-decreasing"):
        PenetranceCurve(
            cancer="x", source_pmid="1", source_note="n", start_age=20,
            surgery_handling=SurgeryHandling.CENSORED_AT_SURGERY,
            ascertainment=Ascertainment.MIXED,
            points=(CumulativeRiskPoint(30, 0.2, 0.1, 0.3),
                    CumulativeRiskPoint(40, 0.1, 0.05, 0.2)))


# ── past risk must not re-enter (items 40-42) ────────────────────────

def test_conditioning_is_not_a_subtraction_of_percentages():
    """The denominator is the whole point. A carrier at 50 has already
    survived the 20-49 risk; charging her again would understate her
    remaining risk."""
    f50 = BREAST.cumulative_to(50)
    f80 = BREAST.cumulative_to(80)
    naive = f80 - f50
    correct = BREAST.conditional_remaining_risk(50, 80)
    assert correct > naive
    assert correct == pytest.approx((f80 - f50) / (1 - f50))


def test_the_relative_conditioning_error_grows_with_index_age():
    """Which is exactly where a lifetime model is most often run.

    The RELATIVE error is the quantity that grows monotonically; it
    equals F(a)/(1-F(a)) exactly. The ABSOLUTE difference does not,
    because it is (F(b)-F(a)) x F(a)/(1-F(a)) -- a falling term times
    a rising one. Asserting monotonicity on the absolute difference
    would be a false invariant, so the true one is asserted instead.
    """
    rel = []
    for age in (30, 40, 50, 60, 70):
        f_a = BREAST.cumulative_to(age)
        naive = BREAST.cumulative_to(80) - f_a
        correct = BREAST.conditional_remaining_risk(age, 80)
        rel.append((correct - naive) / naive)
        assert rel[-1] == pytest.approx(f_a / (1 - f_a))
    assert rel == sorted(rel), rel
    assert rel[-1] > 1.0, "at age 70 the naive figure is under half the truth"


def test_remaining_risk_falls_with_index_age():
    """Less preventable lifetime risk remains at older index ages."""
    prev = 1.1
    for age in (30, 40, 50, 60, 70):
        r = BREAST.conditional_remaining_risk(age, 80)
        assert r < prev
        prev = r


def test_conditioning_over_the_whole_span_returns_the_cumulative_risk():
    assert BREAST.conditional_remaining_risk(20, 80) == pytest.approx(
        BREAST.cumulative_to(80))


def test_a_backwards_interval_is_refused():
    with pytest.raises(ValueError, match="precedes index age"):
        BREAST.conditional_remaining_risk(60, 50)


# ── hazards, not probabilities, leave this module ────────────────────

@pytest.mark.parametrize("age", [25, 35, 45, 55, 65, 75])
def test_the_annual_hazard_is_a_rate_and_recovers_its_probability(age):
    import math
    h = BREAST.annual_hazard(age)
    assert h >= 0.0
    q = BREAST.conditional_remaining_risk(age, age + 1)
    assert 1.0 - math.exp(-h) == pytest.approx(q)


def test_the_breast_hazard_is_highest_in_the_thirties():
    """The source describes incidence rising steeply to 30-40 then
    plateauing, so the reconstruction must show that shape rather than
    a constant."""
    h30s = BREAST.annual_hazard(35)
    h20s = BREAST.annual_hazard(25)
    h70s = BREAST.annual_hazard(75)
    assert h30s > h20s
    assert h30s > h70s


def test_a_constant_hazard_is_not_what_this_curve_produces():
    """The error the milestone forbids: fabricating an age pattern from
    a single lifetime figure."""
    hazards = [BREAST.annual_hazard(a) for a in range(25, 80, 10)]
    assert max(hazards) / min(hazards) > 2.0, hazards


# ── the sources are not interchangeable ──────────────────────────────

def test_only_a_surgery_censored_curve_may_take_a_surgery_effect():
    """Applying one to a curve already net of surgery counts the
    surgery twice, and the result looks entirely plausible."""
    assert SurgeryHandling.CENSORED_AT_SURGERY \
        .permits_applying_a_surgery_effect
    assert not SurgeryHandling.NET_OF_OBSERVED_SURGERY \
        .permits_applying_a_surgery_effect
    assert not SurgeryHandling.UNSTATED.permits_applying_a_surgery_effect
    for c in CURVES.values():
        assert c.may_be_multiplied_by_a_surgery_effect


def test_the_better_ascertained_sources_were_rejected_with_reasons():
    """Not a quality ranking: the best-ascertained curve is rejected
    because multiplying it by a surgery effect would double-count."""
    assert set(REJECTED_AS_PENETRANCE) == {"42530926", "38333895",
                                           "28632866"}
    assert "twice" in REJECTED_AS_PENETRANCE["42530926"].lower()
    assert "recalibrated" in REJECTED_AS_PENETRANCE["38333895"]
    assert "NOT_ACCESSIBLE" in REJECTED_AS_PENETRANCE["28632866"]


def test_the_chosen_source_carries_its_ascertainment_flag():
    """Its own study table misdescribes the largest contributing
    cohort's ascertainment; the bias direction is upward."""
    for c in CURVES.values():
        assert c.ascertainment.inflates_penetrance
        assert any("misdescribes" in x for x in c.limitations)
        assert any("interpolated" in x for x in c.limitations)


def test_every_curve_has_intervals_on_every_anchor():
    for c in CURVES.values():
        for p in c.points:
            assert p.ci_low < p.value < p.ci_high or p.ci_low <= p.value
