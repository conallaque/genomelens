# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Interventions that change two things must model both.

THE STRUCTURAL DEFECT. The pharmacogenomic schema had exactly one event
class per pathway -- one probability, one relative reduction, one cost,
one utility loss. Across all ten registered pathways there was no field
for a countervailing harm, a second event, a drug-cost differential,
monitoring, or switching. Ten of ten were one-sided by construction, so
their delta-cost and delta-QALY were upper bounds rather than estimates,
and no amount of parameter sourcing could have fixed that.

WHAT ONE-SIDEDNESS COSTS, concretely. Escalating antiplatelet therapy
reduces ischemic events and RAISES bleeding -- the trial's bleeding
hazard ratio moved the wrong way at 1.22. Reducing a chemotherapy dose
avoids toxicity and may cost efficacy. A model that prices only the
favorable direction of a trade-off is not conservative; it is wrong in
a known direction, and the size of the error is the harm it omits.

COMPLETENESS IS A GATE, NOT A SCORE. A pathway whose intervention has a
material countervailing effect cannot reach the strongest tier while
that effect is unmodelled. It can still be a scenario -- the favorable
direction is real -- but it cannot be presented as the incremental
result.
"""
from __future__ import annotations
# Restructure Phase 5: `econ.multi_outcome` (the old name) is an alias of this module; registering it before anything else
# runs keeps an import of the old name that happens while this module loads (an import cycle) working as before.
import sys as _sys  # noqa: E402
if __name__ != "__main__":   # run as a script, it stays a separate copy, as before
    _sys.modules["econ.multi_outcome"] = _sys.modules[__name__]
    setattr(_sys.modules["econ"], "multi_outcome", _sys.modules[__name__])

from dataclasses import dataclass
from enum import Enum


class Completeness(str, Enum):
    MODEL_COMPLETE = "MODEL_COMPLETE"
    MODEL_PARTIAL = "MODEL_PARTIAL"
    MODEL_ONE_SIDED = "MODEL_ONE_SIDED"

    @property
    def permits_strongest_tier(self) -> bool:
        return self is Completeness.MODEL_COMPLETE


class Direction(str, Enum):
    BENEFIT = "benefit"
    HARM = "harm"
    RESOURCE = "resource"


@dataclass(frozen=True)
class Outcome:
    """One consequence of switching strategy, in either direction."""

    name: str
    direction: Direction
    p_usual: float | None
    p_genomic: float | None
    cost: float | None
    utility_loss: float | None
    mortality: float | None
    source: str
    modeled: bool

    @property
    def is_material_and_unmodelled(self) -> bool:
        return not self.modeled


@dataclass(frozen=True)
class PathwayOutcomes:
    economic_pathway_id: str
    outcomes: tuple[Outcome, ...]
    note: str

    @property
    def harms(self) -> tuple[Outcome, ...]:
        return tuple(o for o in self.outcomes
                     if o.direction is Direction.HARM)

    @property
    def unmodelled_harms(self) -> tuple[Outcome, ...]:
        return tuple(o for o in self.harms if o.is_material_and_unmodelled)

    def completeness(self) -> Completeness:
        if self.unmodelled_harms:
            return Completeness.MODEL_ONE_SIDED
        if any(o.is_material_and_unmodelled for o in self.outcomes):
            return Completeness.MODEL_PARTIAL
        return Completeness.MODEL_COMPLETE


PATHWAYS: dict[str, PathwayOutcomes] = {
    "benefit:pgx:clopidogrel": PathwayOutcomes(
        "benefit:pgx:clopidogrel", (
            Outcome("major adverse cardiac event", Direction.BENEFIT,
                    0.059, 0.040, None, None, None,
                    "TAILOR-PCI, PMID 32840598", modeled=True),
            Outcome("major or minor bleeding", Direction.HARM,
                    0.016, 0.019, None, None, None,
                    "TAILOR-PCI: hazard ratio 1.22 (95% CI 0.60-2.51) "
                    "-- bleeding moved the WRONG WAY under escalation",
                    modeled=False),
            Outcome("antiplatelet drug cost difference",
                    Direction.RESOURCE, None, None, None, None, None,
                    "potent agents cost more than clopidogrel",
                    modeled=False),
        ),
        "Escalation buys ischemic protection and PAYS in bleeding and "
        "drug cost. Pricing only the first is wrong in a known "
        "direction."),
    "benefit:pgx:warfarin_dosing": PathwayOutcomes(
        "benefit:pgx:warfarin_dosing", (
            Outcome("major bleeding", Direction.BENEFIT,
                    None, None, None, None, None,
                    "GIFT: relative risk 0.24 (0.05-1.15), 2 events "
                    "against 8 -- not significant", modeled=False),
            Outcome("venous thromboembolism", Direction.HARM,
                    None, None, None, None, None,
                    "GIFT: relative risk 0.85 (0.54-1.34), not "
                    "significant", modeled=False),
            Outcome("monitoring and dose-adjustment burden",
                    Direction.RESOURCE, None, None, None, None, None,
                    "INR excursions are the monitoring signal and carry "
                    "no event cost", modeled=False),
        ),
        "The trade-off runs both ways and neither direction is "
        "individually established. Only the composite is, and it is "
        "carried by a surrogate."),
    "benefit:pgx:tacrolimus_dosing": PathwayOutcomes(
        "benefit:pgx:tacrolimus_dosing", (
            Outcome("acute rejection", Direction.BENEFIT,
                    None, None, None, None, None,
                    "no reduction found in two trials and a cohort",
                    modeled=False),
            Outcome("nephrotoxicity", Direction.HARM,
                    None, None, None, None, None,
                    "the other side of the same dosing decision",
                    modeled=False),
            Outcome("therapeutic drug monitoring", Direction.RESOURCE,
                    None, None, None, None, None,
                    "usual care already performs it", modeled=False),
        ),
        "Dosing higher avoids rejection and causes toxicity. A model "
        "with one arm of that cannot describe the decision."),
    "benefit:pgx:irinotecan_dosing": PathwayOutcomes(
        "benefit:pgx:irinotecan_dosing", (
            Outcome("grade 3-4 neutropenia", Direction.BENEFIT,
                    0.24, 0.065, None, None, None,
                    "Hulshof, PMID 34998046, historical controls",
                    modeled=False),
            Outcome("loss of chemotherapy efficacy from dose reduction",
                    Direction.HARM, None, None, None, None, None,
                    "a 30% dose reduction may cost tumor control; no "
                    "source quantifies the trade-off",
                    modeled=False),
        ),
        "Reducing a cancer drug's dose to avoid toxicity is only a "
        "benefit if efficacy holds. Nothing consulted establishes that."),
    "benefit:pgx:abacavir": PathwayOutcomes(
        "benefit:pgx:abacavir", (
            Outcome("immunologically confirmed hypersensitivity",
                    Direction.BENEFIT, 0.027, 0.0, None, None, None,
                    "PREDICT-1, PMID 18256392", modeled=True),
            Outcome("alternative antiretroviral backbone",
                    Direction.RESOURCE, None, None, None, None, None,
                    "screen-positives receive a different regimen; its "
                    "cost difference is modeled in the published "
                    "evaluation", modeled=True),
        ),
        "The one pathway whose harms are genuinely small: avoiding the "
        "drug in a carrier substitutes a regimen rather than trading one "
        "harm for another. The positive predictive value of 47.9% still "
        "means fewer than half of screen-positives would have reacted."),
    "benefit:pgx:thiopurines_azathioprine_6_mercaptopurine":
        PathwayOutcomes(
            "benefit:pgx:thiopurines_azathioprine_6_mercaptopurine", (
                Outcome("hematologic adverse reaction", Direction.BENEFIT,
                        0.229, 0.026, None, None, None,
                        "TOPIC, PMID 26072396, per carrier",
                        modeled=True),
                Outcome("under-dosing and treatment failure",
                        Direction.HARM, None, None, None, None, None,
                        "dose reduction risks losing disease control; the "
                        "trial reports similar disease activity but does "
                        "not quantify a cost", modeled=False),
            ),
            "Dose reduction avoids marrow toxicity and risks losing "
            "control of the disease being treated."),
}


def outcomes_for(pathway: str) -> PathwayOutcomes | None:
    return PATHWAYS.get(str(pathway))


def completeness_for(pathway: str) -> Completeness:
    p = PATHWAYS.get(str(pathway))
    return Completeness.MODEL_ONE_SIDED if p is None else p.completeness()


def audit() -> dict:
    from collections import Counter
    return {
        "pathways": len(PATHWAYS),
        "by_completeness": dict(Counter(
            p.completeness().value for p in PATHWAYS.values())),
        "permitting_strongest_tier": sorted(
            k for k, p in PATHWAYS.items()
            if p.completeness().permits_strongest_tier),
        "with_unmodelled_harms": sorted(
            k for k, p in PATHWAYS.items() if p.unmodelled_harms),
        "total_unmodelled_harms": sum(
            len(p.unmodelled_harms) for p in PATHWAYS.values()),
    }
