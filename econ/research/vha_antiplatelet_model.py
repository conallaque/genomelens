# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Genotype-guided P2Y12 selection after ACS or PCI, reconstructed.

WHY THIS PATHWAY AND NOT THE OTHERS. Of every pharmacogenomic pathway
reviewed, this is the only one with a published economic evaluation that
is US-based, reports its denominator as per patient TESTED, models
usual care as observed practice rather than a convenient monotherapy,
and counts the harm its own intervention causes. That combination is
what makes it monetisable when the others are not.

USUAL CARE IS A MIX, WHICH IS THE WHOLE POINT. The observed Veterans
baseline is 74% clopidogrel, 5% prasugrel, 21% ticagrelor. Modeling
"universal clopidogrel" would describe a population that does not
exist, and it is precisely the assumption that makes genotyping look
like a one-directional bet.

THE STRATEGY MOVES IN BOTH DIRECTIONS.

    escalation      LOF carrier on clopidogrel      -> potent P2Y12
                    gains ischemic protection, COSTS bleeding risk
                    and a more expensive drug
    de-escalation   non-carrier on potent P2Y12     -> clopidogrel
                    gains cheaper drug AND less bleeding, gives up
                    nothing the genotype says they need

THE PUBLISHED FINDING THIS MODULE EXISTS TO PRESERVE: the evaluation
states that de-escalation IN CONJUNCTION WITH escalation is required for
testing to be cost-effective and high-value. Escalation is the half
everyone models and it is the half that does not pay. A reconstruction
that silently drops de-escalation reproduces neither the sign nor the
conclusion, so `escalation_only` is implemented here as a first-class
strategy that returns the paper's own scenario verdict.

WHAT IS NOT RECONSTRUCTED, and why it is not guessed. The abstract does
not disaggregate the event deltas between the two directions, and
publishes no event costs, utilities or discount rate. So this module
does NOT rebuild delta-QALY from components -- doing so would require
inventing the utilities and would produce a number that looks derived
and is not. The published aggregates are carried, labeled as published,
and the components that would be needed to re-derive them are named as
absent.

ELIGIBILITY IS A REAL GATE. These figures describe a person facing a
P2Y12 decision after acute coronary syndrome or percutaneous coronary
intervention. For anyone not facing that decision the conditional value
stands and the realized value is zero -- a true modeled zero, because
the decision has not arisen, not an unknown.
"""
from __future__ import annotations

# Restructure Phase 5: `econ.vha_antiplatelet_model` (the old name) is an alias of this module; registering it before anything else
# runs keeps an import of the old name that happens while this module loads (an import cycle) working as before.
import sys as _sys  # noqa: E402

if __name__ != "__main__":   # run as a script, it stays a separate copy, as before
    _sys.modules["econ.vha_antiplatelet_model"] = _sys.modules[__name__]
    setattr(_sys.modules["econ"], "vha_antiplatelet_model", _sys.modules[__name__])

from dataclasses import dataclass, field

from econ.parameters.params import value as _param_value

#: Observed Veterans baseline P2Y12 selection without genotyping.
USUAL_CARE_MIX = {"clopidogrel": 0.74, "prasugrel": 0.05, "ticagrelor": 0.21}

#: CYP2C19 loss-of-function carrier prevalence used by the evaluation.
LOF_CARRIER_PREVALENCE = 0.28

SOURCE = ("CYP2C19-guided P2Y12 therapy in Veterans after ACS or PCI, "
          "Eur Heart J Qual Care Clin Outcomes 2023")
PMID = "35652783"


@dataclass(frozen=True)
class SwitchCounts:
    """Who actually changes drug, and out of which denominator.

    Uptake is below 100% in both directions because the evaluation takes
    adherence to the test result from randomized trials, an INPUT and not
    an observation (85% for escalation and 90% for de-escalation, "per
    RCTs"): 496 escalations of the 583 carriers on clopidogrel (2,083 x
    0.28) and 465 de-escalations of the 516 non-carriers on a potent
    drug (717 x 0.72).
    """

    cohort: int
    escalations: int
    de_escalations: int

    @property
    def clopidogrel_users(self) -> float:
        return self.cohort * USUAL_CARE_MIX["clopidogrel"]

    @property
    def potent_users(self) -> float:
        return self.cohort * (USUAL_CARE_MIX["prasugrel"]
                              + USUAL_CARE_MIX["ticagrelor"])

    @property
    def escalation_rate(self) -> float:
        """Share of clopidogrel users escalated. Published as 24%."""
        return self.escalations / self.clopidogrel_users

    @property
    def de_escalation_rate(self) -> float:
        """Share of potent users de-escalated. Published as 65%."""
        return self.de_escalations / self.potent_users


@dataclass(frozen=True)
class EventDeltas:
    """Events averted and CAUSED, per cohort. Harm is not optional.

    The evaluation counts 3 bleeds caused against its averted events. A
    reconstruction that drops the harm term is not a conservative
    simplification, it is a different and more favorable model.
    """

    mi_averted: int
    stroke_averted: int
    cv_death_averted: int
    bleeds_caused: int

    @property
    def net_events_averted(self) -> int:
        return (self.mi_averted + self.stroke_averted
                + self.cv_death_averted - self.bleeds_caused)


PUBLISHED_SWITCHES = SwitchCounts(cohort=2800, escalations=496,
                                  de_escalations=465)
PUBLISHED_EVENTS = EventDeltas(mi_averted=27, stroke_averted=1,
                               cv_death_averted=8, bleeds_caused=3)

#: Published per-patient-tested results, 2020 USD, VHA, 12 months.
PUBLISHED_DELTA_QALY_PER_PATIENT = 0.0027
PUBLISHED_DELTA_COST_PER_PATIENT = -527.0
PUBLISHED_PROB_DOMINANT = 0.971


@dataclass(frozen=True)
class AntiplateletResult:
    """One strategy, priced. Executes even when it declines to publish."""

    executed: bool
    strategy: str
    status: str
    comparator: str
    denominator: str
    perspective: str
    horizon: str
    currency: str
    price_year: int
    switches: SwitchCounts | None
    events: EventDeltas | None
    delta_qaly_per_patient: float | None
    delta_cost_per_patient: float | None
    probability_dominant: float | None
    basis: str
    eligibility: str
    currently_eligible: bool
    realized_value: float
    limitations: tuple[str, ...] = field(default_factory=tuple)

    @property
    def is_dominant(self) -> bool:
        return bool(self.delta_qaly_per_patient
                    and self.delta_qaly_per_patient > 0
                    and self.delta_cost_per_patient
                    and self.delta_cost_per_patient < 0)

    def restated_delta_cost_per_patient(self) -> float | None:
        """The published cost difference in the engine's price year (CPI-U medical care, `econ.parameters.currency`; decision D-038).

        The module carries the source's own figures, which are FY2020 dollars; the willingness to pay is a price-year figure, so a net
        benefit is formed from the restated cost and never from the cost as printed (F4, 2026-11-28: the unrestated figure was
        848.01 where the restated one is 922.86, and a checked-in dossier still printed 797 from an older threshold)."""
        if self.delta_cost_per_patient is None:
            return None
        from econ.parameters.currency import inflate_usd
        from econ.parameters.params import PRICE_YEAR
        return inflate_usd(float(self.delta_cost_per_patient), int(self.price_year), int(PRICE_YEAR))

    def net_monetary_benefit(self, wtp: float = _param_value("wtp_per_qaly")) -> float | None:
        """`wtp` times the QALY gain less the cost difference, per patient tested, in price-year dollars: the cost is restated first."""
        cost = self.restated_delta_cost_per_patient()
        if self.delta_qaly_per_patient is None or cost is None:
            return None
        return wtp * self.delta_qaly_per_patient - cost

    def as_dict(self, wtp: float = _param_value("wtp_per_qaly")) -> dict:
        return {
            "executed": self.executed, "strategy": self.strategy,
            "status": self.status, "comparator": self.comparator,
            "denominator": self.denominator,
            "perspective": self.perspective, "horizon": self.horizon,
            "currency": self.currency, "price_year": self.price_year,
            "delta_qaly_per_patient": self.delta_qaly_per_patient,
            "delta_cost_per_patient": self.delta_cost_per_patient,
            "delta_cost_per_patient_restated": self.restated_delta_cost_per_patient(),
            "dominant": self.is_dominant,
            "probability_dominant": self.probability_dominant,
            "net_monetary_benefit_if_eligible":
                self.net_monetary_benefit(wtp),
            "realized_value": self.realized_value,
            "events_averted_net": (None if self.events is None
                                   else self.events.net_events_averted),
            "bleeds_caused": (None if self.events is None
                              else self.events.bleeds_caused),
            "basis": self.basis, "eligibility": self.eligibility,
            "currently_eligible": self.currently_eligible,
            "limitations": list(self.limitations),
        }


_ELIGIBILITY = ("facing a P2Y12 selection decision after acute coronary "
                "syndrome or percutaneous coronary intervention")

_COMMON = dict(
    executed=True, perspective="Veterans Health Administration",
    horizon="12 months", currency="USD", price_year=2020,
    denominator="per patient TESTED", eligibility=_ELIGIBILITY)


def build(strategy: str = "escalation_and_de_escalation", *,
          currently_eligible: bool = False) -> AntiplateletResult:
    """Price one strategy against observed usual care.

    Always executes. `escalation_only` executes and declines to publish a
    saving, which is a result about that strategy rather than a failure
    of this function.
    """
    if strategy == "escalation_only":
        return AntiplateletResult(
            strategy=strategy,
            status="NOT_COST_EFFECTIVE_ALONE",
            comparator=("observed usual care: 74% clopidogrel, 5% "
                        "prasugrel, 21% ticagrelor, no genotyping"),
            switches=SwitchCounts(cohort=PUBLISHED_SWITCHES.cohort,
                                  escalations=PUBLISHED_SWITCHES.escalations,
                                  de_escalations=0),
            events=None,
            delta_qaly_per_patient=None, delta_cost_per_patient=None,
            probability_dominant=None,
            basis="DIRECT_PUBLISHED_ECONOMIC_MODEL, scenario analysis",
            currently_eligible=currently_eligible, realized_value=0.0,
            limitations=(
                "The evaluation's scenario analysis states that "
                "de-escalation in conjunction with escalation is "
                "REQUIRED for testing to be cost-effective and "
                "high-value. Escalation alone removes every source of "
                "drug-cost saving while retaining the test cost and the "
                "bleeding harm it causes.",
                "No separate delta is published for this arm, so none is "
                "asserted here. The verdict is the paper's, not a "
                "quantity this module derived.",
            ), **_COMMON)

    if strategy != "escalation_and_de_escalation":
        return AntiplateletResult(
            strategy=strategy, status="UNKNOWN_STRATEGY",
            comparator="n/a", switches=None, events=None,
            delta_qaly_per_patient=None, delta_cost_per_patient=None,
            probability_dominant=None, basis="none",
            currently_eligible=currently_eligible, realized_value=0.0,
            limitations=(f"no published arm named {strategy!r}",),
            **_COMMON)

    return AntiplateletResult(
        strategy=strategy, status="CONDITIONAL_ON_ELIGIBILITY",
        comparator=("observed usual care: 74% clopidogrel, 5% prasugrel, "
                    "21% ticagrelor, no genotyping"),
        switches=PUBLISHED_SWITCHES, events=PUBLISHED_EVENTS,
        delta_qaly_per_patient=PUBLISHED_DELTA_QALY_PER_PATIENT,
        delta_cost_per_patient=PUBLISHED_DELTA_COST_PER_PATIENT,
        probability_dominant=PUBLISHED_PROB_DOMINANT,
        basis=f"DIRECT_PUBLISHED_ECONOMIC_MODEL ({SOURCE}, PMID {PMID})",
        currently_eligible=currently_eligible,
        # A TRUE MODELED ZERO when the decision has not arisen.
        realized_value=0.0,
        limitations=(
            "Veterans after ACS or PCI. Transfer to another population "
            "carries the baseline P2Y12 mix with it, and that mix is "
            "what determines how much de-escalation is available.",
            "12-month horizon. Events after one year are outside it, in "
            "both directions.",
            "Event costs, utilities and the discount rate are not "
            "published in the retrievable record, so delta-QALY is "
            "CARRIED, not re-derived. This module does not reconstruct "
            "it from components it does not have.",
            "The event deltas are not disaggregated between escalation "
            "and de-escalation, so no split is asserted.",
        ), **_COMMON)


def strategies() -> tuple[str, ...]:
    return ("escalation_and_de_escalation", "escalation_only")
