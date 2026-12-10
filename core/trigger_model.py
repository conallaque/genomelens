# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""When, and how likely, a genomic finding becomes clinically live.

A conditional pathway reports `value_if_triggered` and, until now, almost
always a `trigger_probability` of None -- so nothing became expected present
value. That was correct while the probabilities were unsourced, and it is not
the end state: a future clinical use with a defensibly modeled probability and
timing is worth something today, and assigning it zero is as wrong as
assigning it the full payoff.

THE INFERENCE THIS MODULE REFUSES TO MAKE. The easy number to find is a
volume: "clopidogrel is among the most prescribed drugs", "X million
prescriptions annually". Dividing a prescription volume by a population is
not a probability that THIS person will be prescribed the drug -- it conflates
repeat prescriptions, ignores the indication, and ignores age. So
`TriggerModel` accepts an INCIDENCE RATE or a published CUMULATIVE RISK, both
of which are per-person-time quantities, and refuses to accept a volume.

TWO THINGS THAT ARE NOT THE SAME, and both are needed:

    P(clinical event)          e.g. a first myocardial infarction
    P(drug | event)            e.g. a P2Y12 inhibitor decision given ACS

The second is the one epidemiology rarely publishes. Where it is unsourced
the expected value stays unresolved and the payoff is still reported -- the
pathway does not silently inherit P = 1.
"""

from __future__ import annotations

from dataclasses import dataclass, field
from enum import Enum


class ProbabilityBasis(Enum):
    """What kind of quantity the source actually reported."""

    PUBLISHED_CUMULATIVE_RISK = "published_cumulative_risk"
    """A lifetime or n-year risk, published as such. The strongest basis --
    SEER's "3.9 percent of men and women will be diagnosed with colorectal
    cancer at some point during their lifetime" needs no conversion."""

    INCIDENCE_RATE = "incidence_rate"
    """New cases per person per year. Converts to a cumulative probability
    over a horizon, which is a legitimate hazard calculation."""

    PREVALENCE = "prevalence"
    """The share of the population who currently have the condition. A
    CURRENT-CONTEXT anchor, not a forward-looking probability, and labeled so
    it cannot be mistaken for one."""

    GUIDELINE_CERTAINTY = "guideline_certainty"
    """The conditional probability is set by a guideline rather than measured
    -- 'screening should be performed in ALL abacavir-naive individuals
    before initiation' makes P(test | drug) = 1 by standard of care."""

    PRESCRIPTION_VOLUME = "prescription_volume"
    """REFUSED. Present so the refusal is explicit and testable rather than
    a matter of reviewer vigilance."""

    UNSOURCED = "unsourced"

    @property
    def may_produce_expected_value(self) -> bool:
        return self in (ProbabilityBasis.PUBLISHED_CUMULATIVE_RISK,
                        ProbabilityBasis.INCIDENCE_RATE,
                        ProbabilityBasis.PREVALENCE,
                        ProbabilityBasis.GUIDELINE_CERTAINTY)


@dataclass(frozen=True)
class ProbabilityEstimate:
    """One probability, with the kind of evidence behind it."""

    value: float | None
    basis: ProbabilityBasis
    source: str = ""
    population: str = ""
    year: str = ""
    low: float | None = None
    high: float | None = None
    note: str = ""

    def __post_init__(self):
        if self.value is not None and not 0.0 <= self.value <= 1.0:
            raise ValueError(
                f"a probability must be in [0, 1], got {self.value}")
        if (self.basis is ProbabilityBasis.PRESCRIPTION_VOLUME
                and self.value is not None):
            raise ValueError(
                "a prescription volume is not a probability: dividing "
                "dispensed prescriptions by a population conflates repeat "
                "fills, ignores the indication and ignores age. Supply an "
                "incidence rate or a published cumulative risk instead.")

    @property
    def is_usable(self) -> bool:
        """Both a value AND a basis that can produce an expectation."""
        return self.value is not None and self.basis.may_produce_expected_value


UNSOURCED = ProbabilityEstimate(None, ProbabilityBasis.UNSOURCED)


def cumulative_from_annual_hazard(annual: float, years: float) -> float:
    """Cumulative incidence over a horizon, ignoring competing risk.

    Ignoring competing risk OVERSTATES cumulative incidence, which is why
    every caller must declare `competing_risk_note` and why the horizons used
    here are short rather than lifetime.
    """
    return 1.0 - (1.0 - annual) ** years


@dataclass(frozen=True)
class TriggerModel:
    """The probability and timing of a genomic finding becoming live."""

    trigger_id: str
    clinical_event: str
    drug_or_action: str = ""

    event_probability: ProbabilityEstimate = UNSOURCED
    """P(the clinical event happens within the horizon)."""

    action_given_event: ProbabilityEstimate = UNSOURCED
    """P(the drug or action is considered | the event). The link that is
    usually missing."""

    time_horizon_years: float = 10.0
    expected_time_to_trigger_years: float | None = None
    """When the trigger is expected to fire. Defaults to mid-horizon, which
    is what a roughly uniform hazard implies."""

    discount_rate: float = 0.03
    population: str = ""
    age_range: str = ""
    sex: str = "any"
    relevant_diagnoses: tuple[str, ...] = ()

    competing_risk_note: str = ""
    """REQUIRED in practice. Mortality and competing events truncate
    exposure, and ignoring them overstates the trigger."""

    competing_risk_adjusted: bool = False
    correlation_note: str = ""
    provenance: str = ""

    @property
    def trigger_probability(self) -> float | None:
        """P(event) x P(action | event), or None if either is unsourced.

        Never defaults to 1. Never defaults to the event probability alone --
        which would be the quiet way of assuming that anyone who has a heart
        attack receives the drug in question.
        """
        if not (self.event_probability.is_usable
                and self.action_given_event.is_usable):
            return None
        return self.event_probability.value * self.action_given_event.value

    @property
    def unresolved_links(self) -> tuple[str, ...]:
        out = []
        if not self.event_probability.is_usable:
            out.append(f"P({self.clinical_event}) "
                       f"[{self.event_probability.basis.value}]")
        if not self.action_given_event.is_usable:
            out.append(f"P({self.drug_or_action or 'action'} | "
                       f"{self.clinical_event}) "
                       f"[{self.action_given_event.basis.value}]")
        return tuple(out)

    @property
    def time_to_trigger(self) -> float:
        if self.expected_time_to_trigger_years is not None:
            return self.expected_time_to_trigger_years
        return self.time_horizon_years / 2.0

    @property
    def discount_factor(self) -> float:
        return 1.0 / ((1.0 + self.discount_rate) ** self.time_to_trigger)

    def expected_present_value(self, payoff_if_triggered: float | None
                               ) -> float | None:
        """P(trigger) x payoff x discount. None if any input is missing.

        A zero probability gives ZERO -- a real answer -- while an unsourced
        probability gives None. Those are different statements and this is the
        one place the difference is decided.
        """
        p = self.trigger_probability
        if p is None or payoff_if_triggered is None:
            return None
        return round(p * payoff_if_triggered * self.discount_factor, 2)

    def as_dict(self) -> dict:
        return {
            "trigger_id": self.trigger_id,
            "clinical_event": self.clinical_event,
            "drug_or_action": self.drug_or_action,
            "trigger_probability": self.trigger_probability,
            "unresolved_links": list(self.unresolved_links),
            "event_probability": self.event_probability.value,
            "event_basis": self.event_probability.basis.value,
            "event_source": self.event_probability.source,
            "action_given_event": self.action_given_event.value,
            "action_basis": self.action_given_event.basis.value,
            "action_source": self.action_given_event.source,
            "time_horizon_years": self.time_horizon_years,
            "expected_time_to_trigger_years": self.time_to_trigger,
            "discount_rate": self.discount_rate,
            "discount_factor": round(self.discount_factor, 4),
            "competing_risk_adjusted": self.competing_risk_adjusted,
            "competing_risk_note": self.competing_risk_note,
            "correlation_note": self.correlation_note,
            "population": self.population,
            "provenance": self.provenance,
        }
