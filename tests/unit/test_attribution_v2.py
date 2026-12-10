# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Attribution v2: lead time must change the answer, and only via outcomes.

v1's defining limitation was that lead time was computed, displayed, and
never used: six months and fifteen years produced identical attribution.
These tests exist to prove v2 does not share it -- and, just as importantly,
that v2 does not value time for its own sake.
"""
from __future__ import annotations

import pytest

from econ.attribution_v2 import (AttributionV2, DiscoveryModel,
                                 InterventionEffect)


def _eff(**kw):
    base = dict(event_rate_ratio=0.5, utility_well=0.90,
                utility_with_event=0.60, mortality_after_event=0.05,
                annual_cost=500.0, event_cost=20_000.0,
                provenance="synthetic demo", source_tier="assumption")
    base.update(kw)
    return InterventionEffect(**base)


def _attr(lead=10.0, p_usual=0.5, eff=None, hazard=0.01, **kw):
    return AttributionV2(
        pathway_id="demo",
        discovery=DiscoveryModel(usual_care_discovery_time=lead,
                                 usual_care_detection_probability=p_usual),
        effect=eff if eff is not None else _eff(),
        baseline_event_hazard=hazard, **kw)


# ── the v1 limitation is gone ────────────────────────────────────────────

def test_lead_time_changes_the_valuation() -> None:
    """THE POINT OF v2. Identical detection probability, different lead."""
    short = _attr(lead=0.5).genomic_incremental_nmb
    long = _attr(lead=15.0).genomic_incremental_nmb
    assert short.established and long.established
    assert long.value > short.value, (
        "a longer lead must be worth more when treatment works")
    assert long.value > short.value * 1.5, "the difference must be material"


def test_lead_time_changes_life_years() -> None:
    short = _attr(lead=0.5).incremental_life_years
    long = _attr(lead=15.0).incremental_life_years
    assert long.value > short.value


def test_provenance_states_the_lead_time_actually_used() -> None:
    a = _attr(lead=7.0)
    assert "lead_time=7y" in a.genomic_incremental_nmb.provenance
    assert a.as_dict()["lead_time_used_in_attribution"] is True


# ── but time alone is never valued ───────────────────────────────────────

def test_no_intervention_effect_means_no_value_however_long_the_lead() -> None:
    """A fifteen-year warning about something untreatable is worth nothing."""
    a = _attr(lead=15.0, eff=_eff(event_rate_ratio=None))
    ok, why = a.computable
    assert not ok and "would change nothing" in why
    assert not a.genomic_incremental_nmb.established


def test_an_ineffective_intervention_yields_no_life_years() -> None:
    """rate ratio 1.0 = treatment does nothing to the event rate."""
    a = _attr(lead=15.0, eff=_eff(event_rate_ratio=1.0))
    assert a.incremental_life_years.value == pytest.approx(0.0, abs=1e-9)


def test_zero_lead_with_equal_detection_yields_no_value() -> None:
    """Both channels must be neutralized for the value to vanish.

    An earlier version of this test asserted that zero lead time alone gives
    zero value. It does not, and the model is right: with p_usual=0.5, half
    the usual-care arm is NEVER treated, so genomic detection still creates
    value even with no timing advantage at all. That is the detection
    channel, and keeping it separate from the timing channel is the whole
    point of v2."""
    a = _attr(lead=0.0, p_usual=1.0)
    assert a.incremental_qalys.value == pytest.approx(0.0, abs=1e-9)
    assert a.incremental_life_years.value == pytest.approx(0.0, abs=1e-9)


def test_zero_lead_still_has_value_from_the_detection_channel() -> None:
    """No timing advantage, but usual care misses half the cases."""
    a = _attr(lead=0.0, p_usual=0.5)
    assert a.incremental_qalys.value > 0, (
        "the never-detected fraction is a real, separate value source")


def test_the_two_channels_are_separable() -> None:
    timing_only = _attr(lead=15.0, p_usual=1.0).incremental_qalys.value
    detection_only = _attr(lead=0.0, p_usual=0.5).incremental_qalys.value
    both = _attr(lead=15.0, p_usual=0.5).incremental_qalys.value
    assert timing_only > 0 and detection_only > 0
    assert both > timing_only and both > detection_only


# ── probability and timing are independent inputs ────────────────────────

def test_high_detection_probability_can_still_leave_value() -> None:
    """p=0.90 but usual care is 20 years late: value survives."""
    a = _attr(lead=20.0, p_usual=0.90)
    assert a.genomic_incremental_nmb.value > 0


def test_low_detection_probability_with_no_lead_yields_little() -> None:
    """p=0.40 but usual care finds it almost immediately."""
    late = _attr(lead=20.0, p_usual=0.40).genomic_incremental_nmb.value
    prompt = _attr(lead=0.25, p_usual=0.40).genomic_incremental_nmb.value
    assert prompt < late


def test_probability_and_timing_are_not_collapsed() -> None:
    """Holding one fixed and varying the other must move the answer."""
    base = _attr(lead=10.0, p_usual=0.5).genomic_incremental_nmb.value
    vary_p = _attr(lead=10.0, p_usual=0.9).genomic_incremental_nmb.value
    vary_t = _attr(lead=2.0, p_usual=0.5).genomic_incremental_nmb.value
    assert vary_p != base and vary_t != base


# ── survival only where the mechanism exists ─────────────────────────────

def test_no_excess_mortality_means_no_life_years_gained() -> None:
    """Without a death mechanism, earlier treatment cannot extend life --
    but it can still improve quality."""
    a = _attr(lead=15.0, eff=_eff(mortality_after_event=0.0))
    assert a.incremental_life_years.value == pytest.approx(0.0, abs=1e-9)
    assert a.incremental_qalys.value > 0


def test_life_years_require_a_computable_model() -> None:
    a = AttributionV2(pathway_id="p", discovery=DiscoveryModel(),
                      effect=_eff(), baseline_event_hazard=None)
    ly = a.incremental_life_years
    assert not ly.established and "baseline event hazard" in ly.reason


def test_missing_usual_care_inputs_refuse() -> None:
    a = AttributionV2(
        pathway_id="p",
        discovery=DiscoveryModel(usual_care_discovery_time=5.0),
        effect=_eff(), baseline_event_hazard=0.01)
    assert not a.genomic_incremental_nmb.established


# ── the HealthEffect contract is honored ────────────────────────────────

def test_health_effect_does_not_manufacture_a_decomposition() -> None:
    h = _attr(lead=10.0).health_effect()
    assert h.total_incremental_qalys.established
    assert not h.decomposition_established, (
        "v2 produces a combined QALY delta; splitting it would be invention")
    assert h.dominant_channel is None


def test_health_effect_carries_horizon_and_discount() -> None:
    h = _attr(lead=10.0).health_effect()
    assert h.horizon_years == 30.0 and h.discount_rate == 0.03
    assert h.synthetic is True


def test_qalys_may_exceed_life_years_here_too() -> None:
    """The morbidity channel again. Must not trip any guard."""
    a = _attr(lead=15.0)
    h = a.health_effect()
    assert h.total_incremental_qalys.established
    assert h.incremental_life_years.established


# ── sanity ───────────────────────────────────────────────────────────────

def test_events_are_averted_not_created() -> None:
    assert _attr(lead=10.0).events_averted.value > 0


def test_synthetic_runs_are_labelled() -> None:
    assert "SYNTHETIC" in _attr().genomic_incremental_nmb.provenance
