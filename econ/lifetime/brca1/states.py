# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The BRCA1 state space and one cycle of the cohort, conserved by construction.

WHY HAZARDS AND NOT PROBABILITIES CROSS THIS BOUNDARY. A carrier can
develop breast cancer, ovarian cancer, both in sequence, or die of
something else first. These compete, and competing risks compose on
the HAZARD scale. Adding annual probabilities is the classic error: it
can exceed one, it double-counts the overlap, and it silently
overstates every event it touches. So `CycleHazards` accepts hazards,
converts once at the point of use, and there is no code path that
accepts a probability and calls it a hazard.

BACKGROUND MORTALITY IS ALL-CAUSE, WHICH IS THE SUBTLE PROBLEM. The
life table already contains the breast and ovarian cancer deaths of
the general population. Layering a carrier's cancer mortality on top
of it therefore counts those deaths twice -- once in the background
and once in the model. The composition is handled explicitly in
`BackgroundMortalityTreatment` rather than left to a comment, because
the error is invisible in output: it makes both arms die slightly too
fast, which looks like conservatism and is not.

STATE OCCUPANCY IS CHECKED EVERY CYCLE, not at the end. A conservation
bug that appears at cycle 40 and is checked only at cycle 70 has
already contaminated forty cycles of reward.
"""
from __future__ import annotations

import math
from dataclasses import dataclass
from enum import Enum


class BRCA1State(str, Enum):
    """Every state must earn its place with a causal or economic role."""

    CANCER_FREE = "CANCER_FREE"
    POST_RRM = "POST_RRM"
    POST_RRSO = "POST_RRSO"
    POST_BOTH = "POST_BOTH"
    BREAST_CANCER = "BREAST_CANCER"
    POST_BREAST_CANCER = "POST_BREAST_CANCER"
    OVARIAN_CANCER = "OVARIAN_CANCER"
    POST_OVARIAN_CANCER = "POST_OVARIAN_CANCER"
    DEATH = "DEATH"

    @property
    def is_absorbing(self) -> bool:
        return self is BRCA1State.DEATH

    @property
    def breast_at_risk(self) -> bool:
        """Whether incident breast cancer can still occur.

        Residual risk after risk-reducing mastectomy is NON-ZERO unless
        evidence supports elimination, so `POST_RRM` remains at risk
        and its hazard is scaled rather than zeroed.
        """
        return self in (BRCA1State.CANCER_FREE, BRCA1State.POST_RRM,
                        BRCA1State.POST_RRSO, BRCA1State.POST_BOTH,
                        BRCA1State.POST_OVARIAN_CANCER)

    @property
    def ovarian_at_risk(self) -> bool:
        """Residual peritoneal risk persists after RRSO."""
        return self in (BRCA1State.CANCER_FREE, BRCA1State.POST_RRM,
                        BRCA1State.POST_RRSO, BRCA1State.POST_BOTH,
                        BRCA1State.POST_BREAST_CANCER)


#: Transitions that must be impossible. Mutation-tested: the risk is
#: not that they are written deliberately but that a refactor opens one.
FORBIDDEN_TRANSITIONS: frozenset[tuple[BRCA1State, BRCA1State]] = frozenset(
    (BRCA1State.DEATH, s) for s in BRCA1State if s is not BRCA1State.DEATH)


class BackgroundMortalityTreatment(str, Enum):
    """How all-cause background and cancer mortality combine.

    THIS IS A RELEASE BLOCKER, NOT A STYLISTIC CHOICE. A general
    population life table is ALL-CAUSE, so it already contains the
    breast and ovarian cancer deaths of the general population. Three
    structurally different things can be done about that and only one
    of them is right for a given evidence form:

    The failure mode is invisible in output. Double-counting makes
    BOTH arms die slightly too fast, which reads as conservatism while
    actually compressing the window in which prevention can pay -- so
    it biases the incremental result too, not merely the levels.
    """

    #: Background used as published, plus an EXCESS hazard for the
    #: modeled cancer states. Correct when the cancer evidence is in
    #: excess/relative-survival form, because an excess hazard is by
    #: construction the amount ON TOP of population mortality. The
    #: general population's own cancer deaths stay where they are and
    #: are not re-added.
    GENERAL_POPULATION_PLUS_EXCESS = "GENERAL_POPULATION_PLUS_EXCESS"
    #: Background with breast and ovarian cancer mortality REMOVED,
    #: plus fully modeled cancer mortality. Correct when the cancer
    #: evidence is cause-specific or overall survival. Requires
    #: cause-of-death data to construct the cause-deleted table.
    CAUSE_DELETED_BACKGROUND = "CAUSE_DELETED_BACKGROUND"
    #: All-cause background and NO additional cancer mortality. The
    #: honest fallback when cancer mortality cannot be sourced at all:
    #: it models morbidity and cost without claiming a survival effect.
    ALL_CAUSE_NO_ADDITIONAL_CANCER = "ALL_CAUSE_NO_ADDITIONAL_CANCER"
    #: Background as published PLUS full cancer mortality. Counts the
    #: general population's cancer deaths twice. Retained as a named
    #: state so the bias can be MEASURED against it rather than
    #: assumed small, and forbidden in production.
    NAIVE_ADDITIVE_DOUBLE_COUNTED = "NAIVE_ADDITIVE_DOUBLE_COUNTED"

    @property
    def double_counts_cancer_death(self) -> bool:
        return (self is
                BackgroundMortalityTreatment.NAIVE_ADDITIVE_DOUBLE_COUNTED)

    @property
    def permits_production(self) -> bool:
        return not self.double_counts_cancer_death

    @property
    def requires_evidence_form(self) -> str:
        """Which form the cancer mortality evidence must take.

        Stated because picking the treatment without checking the
        evidence form is how the two get mismatched: an overall-survival
        figure fed into an excess-hazard slot double-counts, and an
        excess hazard fed into a cause-deleted slot under-counts.
        """
        return {
            BackgroundMortalityTreatment.GENERAL_POPULATION_PLUS_EXCESS:
                "excess hazard or relative survival",
            BackgroundMortalityTreatment.CAUSE_DELETED_BACKGROUND:
                "cause-specific or overall survival",
            BackgroundMortalityTreatment.ALL_CAUSE_NO_ADDITIONAL_CANCER:
                "none -- no survival claim is made",
            BackgroundMortalityTreatment.NAIVE_ADDITIVE_DOUBLE_COUNTED:
                "any, and it will be wrong",
        }[self]


#: Above any plausible annual all-cause hazard. The vendored table's
#: own terminal row is 2.61, so the ceiling must clear that; a
#: percentage mistaken for a rate would be far larger.
_IMPLAUSIBLE_HAZARD = 20.0


@dataclass(frozen=True)
class CycleHazards:
    """Instantaneous rates for one cycle. Never probabilities.

    All values are per person-year. The conversion to a cycle
    probability happens once, inside `advance`, so no caller can
    perform it twice or forget it.
    """

    background_all_cause: float
    breast_incidence: float
    ovarian_incidence: float
    breast_cancer_excess_mortality: float
    ovarian_cancer_excess_mortality: float

    def __post_init__(self) -> None:
        for name, v in (
                ("background_all_cause", self.background_all_cause),
                ("breast_incidence", self.breast_incidence),
                ("ovarian_incidence", self.ovarian_incidence),
                ("breast_cancer_excess_mortality",
                 self.breast_cancer_excess_mortality),
                ("ovarian_cancer_excess_mortality",
                 self.ovarian_cancer_excess_mortality)):
            if v < 0 or math.isnan(v) or math.isinf(v):
                raise ValueError(f"{name} is not a usable hazard: {v}")
            if v > _IMPLAUSIBLE_HAZARD:
                # THE ORIGINAL GUARD HERE WAS BACKWARDS and refused
                # legitimate data. It rejected anything above 1.0 on
                # the theory that such a value was probably a
                # probability in a rate slot -- but a value above 1 is
                # precisely the range where it CANNOT be a probability,
                # and real life-table hazards exceed 1 at extreme age:
                # q = 0.9266 at 119 is a hazard of 2.61. The guard
                # fired on the vendored table's own top rows.
                #
                # Magnitude cannot detect the dangerous case at all. A
                # probability misplaced into a rate slot is <= 1 and
                # therefore looks entirely normal; only the type system
                # catches that, which is why `CycleHazards` exists and
                # why nothing here accepts a probability. What a
                # magnitude check CAN catch is a percentage that was
                # never divided by 100, so the ceiling is set above any
                # plausible annual hazard and below a percentage.
                raise ValueError(
                    f"{name} = {v} per person-year exceeds any plausible "
                    f"annual hazard ({_IMPLAUSIBLE_HAZARD}). The most "
                    f"likely cause is a percentage that was never divided "
                    f"by 100. Note that a value BELOW this cannot be "
                    f"checked by magnitude: a probability misplaced into a "
                    f"rate slot looks normal, and only the type prevents "
                    f"that.")


def hazard_to_probability(hazard: float, years: float = 1.0) -> float:
    """1 - exp(-h*t). The only conversion in this module."""
    if hazard < 0:
        raise ValueError(f"negative hazard: {hazard}")
    return 1.0 - math.exp(-hazard * years)


Occupancy = dict[BRCA1State, float]


class StateConservationError(AssertionError):
    """Occupancy stopped summing to one, or went negative."""


def check_occupancy(occ: Occupancy, cycle: int, tol: float = 1e-9) -> None:
    total = sum(occ.values())
    if abs(total - 1.0) > tol:
        raise StateConservationError(
            f"cycle {cycle}: state occupancy sums to {total!r}, not 1. A "
            f"cohort that leaks or gains members has been rewarding or "
            f"charging people who do not exist.")
    for state, v in occ.items():
        if v < -tol:
            raise StateConservationError(
                f"cycle {cycle}: negative occupancy in {state.value}: {v}")


def initial_occupancy() -> Occupancy:
    occ = {s: 0.0 for s in BRCA1State}
    occ[BRCA1State.CANCER_FREE] = 1.0
    return occ


def advance(occ: Occupancy, hz: CycleHazards, cycle: int,
            years: float = 1.0,
            breast_hazard_scale: dict[BRCA1State, float] | None = None,
            ovarian_hazard_scale: dict[BRCA1State, float] | None = None,
            ) -> Occupancy:
    """One cycle, with competing risks composed on the hazard scale.

    `*_hazard_scale` multiplies the incidence hazard in a given state,
    which is how risk-reducing surgery is represented: a scale of 0.05
    in `POST_RRM` leaves residual risk rather than eliminating it. The
    scale applies to the HAZARD, before conversion, which is the only
    place a relative risk reduction belongs.

    Death competes with everything. Within a cycle the order is: the
    person either dies or survives; if they survive they may develop a
    cancer. So nobody acquires a diagnosis in the cycle they die, and
    no probability is ever added to another.
    """
    breast_scale = breast_hazard_scale or {}
    ovarian_scale = ovarian_hazard_scale or {}
    nxt = {s: 0.0 for s in BRCA1State}
    nxt[BRCA1State.DEATH] = occ[BRCA1State.DEATH]

    for state, n in occ.items():
        if n == 0.0 or state.is_absorbing:
            continue

        # total mortality hazard in this state, composed additively on
        # the HAZARD scale -- valid, unlike adding probabilities
        excess = 0.0
        if state is BRCA1State.BREAST_CANCER:
            excess += hz.breast_cancer_excess_mortality
        elif state is BRCA1State.OVARIAN_CANCER:
            excess += hz.ovarian_cancer_excess_mortality
        p_die = hazard_to_probability(hz.background_all_cause + excess, years)

        nxt[BRCA1State.DEATH] += n * p_die
        alive = n * (1.0 - p_die)
        if alive == 0.0:
            continue

        h_breast = (hz.breast_incidence * breast_scale.get(state, 1.0)
                    if state.breast_at_risk else 0.0)
        h_ovarian = (hz.ovarian_incidence * ovarian_scale.get(state, 1.0)
                     if state.ovarian_at_risk else 0.0)
        h_event = h_breast + h_ovarian
        p_event = hazard_to_probability(h_event, years)

        if p_event > 0.0:
            # Split the event probability between the two cancers in
            # proportion to their hazards. This is the standard
            # cause-specific decomposition and it is why the hazards
            # had to be kept as rates: the split is only well defined
            # on the hazard scale.
            share_breast = h_breast / h_event
            nxt[BRCA1State.BREAST_CANCER] += alive * p_event * share_breast
            nxt[BRCA1State.OVARIAN_CANCER] += (alive * p_event
                                               * (1.0 - share_breast))
        stayed = alive * (1.0 - p_event)

        # incident cancer states resolve to survivorship next cycle
        if state is BRCA1State.BREAST_CANCER:
            nxt[BRCA1State.POST_BREAST_CANCER] += stayed
        elif state is BRCA1State.OVARIAN_CANCER:
            nxt[BRCA1State.POST_OVARIAN_CANCER] += stayed
        else:
            nxt[state] += stayed

    check_occupancy(nxt, cycle)
    return nxt
