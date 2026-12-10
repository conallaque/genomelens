# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Competing risks, conservation, and transitions that must be impossible."""
from __future__ import annotations

import math

import pytest

from econ.lifetime.brca1.states import (FORBIDDEN_TRANSITIONS,
                                        BackgroundMortalityTreatment,
                                        BRCA1State, CycleHazards,
                                        StateConservationError, advance,
                                        check_occupancy,
                                        hazard_to_probability,
                                        initial_occupancy)


def _hz(**kw):
    base = dict(background_all_cause=0.005, breast_incidence=0.02,
                ovarian_incidence=0.008,
                breast_cancer_excess_mortality=0.05,
                ovarian_cancer_excess_mortality=0.15)
    base.update(kw)
    return CycleHazards(**base)


# ── conservation, every cycle ────────────────────────────────────────

def test_occupancy_is_conserved_over_a_long_horizon():
    occ = initial_occupancy()
    for cycle in range(70):
        occ = advance(occ, _hz(), cycle)
        assert sum(occ.values()) == pytest.approx(1.0, abs=1e-9)
        assert min(occ.values()) >= -1e-12


def test_conservation_is_checked_every_cycle_not_at_the_end():
    """A leak at cycle 40 checked only at cycle 70 has already
    contaminated forty cycles of reward."""
    bad = {s: 0.0 for s in BRCA1State}
    bad[BRCA1State.CANCER_FREE] = 0.9
    with pytest.raises(StateConservationError, match="sums to"):
        check_occupancy(bad, cycle=3)


def test_negative_occupancy_is_refused():
    bad = {s: 0.0 for s in BRCA1State}
    bad[BRCA1State.CANCER_FREE] = 1.2
    bad[BRCA1State.POST_RRM] = -0.2
    with pytest.raises(StateConservationError, match="negative occupancy"):
        check_occupancy(bad, cycle=1)


def test_the_cohort_eventually_dies():
    occ = initial_occupancy()
    for cycle in range(200):
        occ = advance(occ, _hz(background_all_cause=0.08), cycle)
    assert occ[BRCA1State.DEATH] > 0.99


# ── death is absorbing, and cancer cannot follow it ──────────────────

def test_death_is_absorbing():
    assert BRCA1State.DEATH.is_absorbing
    assert not any(s.is_absorbing for s in BRCA1State
                   if s is not BRCA1State.DEATH)


def test_no_transition_out_of_death_is_permitted():
    assert len(FORBIDDEN_TRANSITIONS) == len(BRCA1State) - 1
    for src, _ in FORBIDDEN_TRANSITIONS:
        assert src is BRCA1State.DEATH


def test_the_dead_do_not_acquire_a_cancer_diagnosis():
    """Mutation guard: start the whole cohort dead and confirm no
    cycle moves anyone out."""
    occ = {s: 0.0 for s in BRCA1State}
    occ[BRCA1State.DEATH] = 1.0
    for cycle in range(5):
        occ = advance(occ, _hz(), cycle)
        assert occ[BRCA1State.DEATH] == pytest.approx(1.0)
        assert occ[BRCA1State.BREAST_CANCER] == 0.0
        assert occ[BRCA1State.OVARIAN_CANCER] == 0.0


def test_nobody_is_diagnosed_in_the_cycle_they_die():
    """Ordering within the cycle: die or survive first, THEN diagnose.

    Asserted on the identity rather than by forcing mortality to 1 --
    which the hazard guard rightly refuses, since a hazard of 50 is
    almost always a mistyped input. The diagnosed fraction must equal
    (survivors) x P(event), never (everyone) x P(event).
    """
    hz = _hz(background_all_cause=0.9)
    occ = advance(initial_occupancy(), hz, cycle=0)
    p_die = hazard_to_probability(hz.background_all_cause)
    p_event = hazard_to_probability(hz.breast_incidence
                                    + hz.ovarian_incidence)
    diagnosed = occ[BRCA1State.BREAST_CANCER] + occ[BRCA1State.OVARIAN_CANCER]
    assert diagnosed == pytest.approx((1.0 - p_die) * p_event)
    assert diagnosed < p_event, "the dead were diagnosed"


# ── hazards, not probabilities ───────────────────────────────────────

def test_the_conversion_is_the_only_one_and_it_is_correct():
    assert hazard_to_probability(0.0) == 0.0
    assert hazard_to_probability(0.02) == pytest.approx(1 - math.exp(-0.02))
    assert hazard_to_probability(0.02, 5.0) == pytest.approx(
        1 - math.exp(-0.1))
    assert 0.0 < hazard_to_probability(10.0) < 1.0, "a probability, always"


@pytest.mark.parametrize("bad", [float("nan"), float("inf"), -0.1])
def test_an_unusable_hazard_is_refused(bad):
    with pytest.raises(ValueError, match="not a usable hazard"):
        _hz(breast_incidence=bad)


def test_a_real_life_table_hazard_at_extreme_age_is_accepted():
    """REGRESSION. The guard originally refused anything above 1.0, on
    backwards reasoning: above 1 is precisely where a value CANNOT be a
    probability. Real hazards exceed 1 at extreme age -- q = 0.9266 at
    119 is a hazard of 2.61 -- so the guard fired on the vendored
    table's own top rows."""
    import math

    from econ.lifetime.mortality import qx_for_age
    h = -math.log(1.0 - qx_for_age(119, "Female"))
    assert h > 2.0
    _hz(background_all_cause=h)          # must not raise


def test_a_percentage_scale_value_is_still_refused():
    """What a magnitude check CAN catch: a rate never divided by 100."""
    with pytest.raises(ValueError, match="plausible annual hazard"):
        _hz(breast_incidence=250.0)


def test_a_misplaced_probability_is_undetectable_by_magnitude():
    """Stated as a test so the limit of the guard is explicit: a
    probability in a rate slot is <= 1 and looks entirely normal. Only
    the type system prevents it, which is why this module accepts
    hazards and nothing else."""
    sneaky = 0.3           # could be a probability or a hazard
    hz = _hz(breast_incidence=sneaky)
    assert hz.breast_incidence == sneaky, (
        "accepted, as it must be -- magnitude cannot distinguish these")


def test_competing_events_never_sum_past_one():
    """The failure that adding probabilities produces."""
    occ = advance(initial_occupancy(),
                  _hz(breast_incidence=0.9, ovarian_incidence=0.9), cycle=0)
    assert sum(occ.values()) == pytest.approx(1.0, abs=1e-12)
    assert all(0.0 <= v <= 1.0 for v in occ.values())


def test_the_two_cancers_split_in_proportion_to_their_hazards():
    occ = advance(initial_occupancy(),
                  _hz(background_all_cause=0.0, breast_incidence=0.03,
                      ovarian_incidence=0.01), cycle=0)
    b, o = occ[BRCA1State.BREAST_CANCER], occ[BRCA1State.OVARIAN_CANCER]
    assert b / (b + o) == pytest.approx(0.75)


# ── risk reduction scales the hazard, and leaves residual risk ───────

def test_surgery_scales_the_hazard_rather_than_zeroing_the_risk():
    """Residual risk after risk-reducing surgery is non-zero unless
    evidence supports elimination."""
    occ = {s: 0.0 for s in BRCA1State}
    occ[BRCA1State.POST_RRM] = 1.0
    after = advance(occ, _hz(background_all_cause=0.0), cycle=0,
                    breast_hazard_scale={BRCA1State.POST_RRM: 0.05})
    assert 0.0 < after[BRCA1State.BREAST_CANCER] < 0.02


def test_a_zero_effect_scale_leaves_incidence_untouched():
    """INTERNAL VALIDATION: effect of 1.0 must change nothing."""
    base = advance(initial_occupancy(), _hz(), cycle=0)
    same = advance(initial_occupancy(), _hz(), cycle=0,
                   breast_hazard_scale={BRCA1State.CANCER_FREE: 1.0})
    assert base == same


def test_post_surgical_states_remain_at_residual_risk():
    assert BRCA1State.POST_RRM.breast_at_risk
    assert BRCA1State.POST_RRSO.ovarian_at_risk
    assert BRCA1State.POST_BOTH.breast_at_risk
    assert BRCA1State.POST_BOTH.ovarian_at_risk


def test_an_incident_cancer_resolves_to_survivorship():
    occ = {s: 0.0 for s in BRCA1State}
    occ[BRCA1State.BREAST_CANCER] = 1.0
    after = advance(occ, _hz(), cycle=0)
    assert after[BRCA1State.POST_BREAST_CANCER] > 0.9


def test_zero_penetrance_leaves_the_cohort_cancer_free():
    """EXTREME VALUE: penetrance 0."""
    occ = initial_occupancy()
    for cycle in range(40):
        occ = advance(occ, _hz(breast_incidence=0.0, ovarian_incidence=0.0),
                      cycle)
    assert occ[BRCA1State.BREAST_CANCER] == 0.0
    assert occ[BRCA1State.OVARIAN_CANCER] == 0.0
    assert occ[BRCA1State.CANCER_FREE] + occ[BRCA1State.DEATH] == \
        pytest.approx(1.0)


# ── the background double-counting question is named, not hidden ─────

def test_the_background_mortality_treatment_declares_its_own_bias():
    t = BackgroundMortalityTreatment
    assert t.NAIVE_ADDITIVE_DOUBLE_COUNTED.double_counts_cancer_death
    assert not t.NAIVE_ADDITIVE_DOUBLE_COUNTED.permits_production
    for ok in (t.GENERAL_POPULATION_PLUS_EXCESS,
               t.CAUSE_DELETED_BACKGROUND,
               t.ALL_CAUSE_NO_ADDITIONAL_CANCER):
        assert not ok.double_counts_cancer_death
        assert ok.permits_production


def test_every_treatment_states_the_evidence_form_it_needs():
    """Mismatching the treatment to the evidence form is the error:
    an overall-survival figure in an excess-hazard slot double-counts,
    and an excess hazard in a cause-deleted slot under-counts."""
    for t in BackgroundMortalityTreatment:
        assert t.requires_evidence_form
