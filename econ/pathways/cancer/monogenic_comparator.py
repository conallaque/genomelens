# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Costed usual-care arms for monogenic cancer-risk management.

WHY THIS MODULE EXISTS. Ten of the 36 economic rows -- five monogenic
findings seen twice, once as NMB and once as delta-cost -- are blocked on
`no_usual_care_comparator`. The curated entries price an averted event
rather than the counterfactual, and an averted-event figure is a gross
quantity wearing an incremental label. Closing that gap needs a real
comparator arm, which is what this registry holds.

THE DECISION PROBLEM HAS TO MATCH. Almost the entire published literature
answers "does finding carriers pay off?" -- a cohort enters test-naive and
the comparator is a different TESTING policy. GenomeLens asks a different
question: the carrier status is already known, so the comparator is
another MANAGEMENT strategy. Borrowing a testing ICER to price a
management decision would import the cost and yield of finding the
carrier into a model where the carrier is already found. The two are kept
apart here, and only the management arms are marked usable.

PENETRANCE IS THE FAULT LINE FOR PALB2, not the cost side. Published
lifetime breast-cancer risk runs 39.5% (CARRIERS/CISNET), 44% (Sun 2019)
and 53% (Yang 2020, the figure Wei 2024 models). A 13-point spread sits
directly across the 29-42% range in which risk-reducing mastectomy turns
cost-effective, so which source is chosen can decide the answer. That is
recorded as a live disagreement rather than resolved by picking one.

NOTHING HERE IS REBASED. Every arm is UK NHS, pounds, 3.5% on both costs
and health, against this engine's US 3%/3%. A transferred ICER whose
price year and discount rates do not match is not a US number.
"""
from __future__ import annotations
# Restructure Phase 5: `econ.monogenic_comparator` (the old name) is an alias of this module; registering it before anything else
# runs keeps an import of the old name that happens while this module loads (an import cycle) working as before.
import sys as _sys  # noqa: E402
if __name__ != "__main__":   # run as a script, it stays a separate copy, as before
    _sys.modules["econ.monogenic_comparator"] = _sys.modules[__name__]
    setattr(_sys.modules["econ"], "monogenic_comparator", _sys.modules[__name__])

from dataclasses import dataclass

from econ.pathways.pgx.usual_care_comparator import Comparability


@dataclass(frozen=True)
class ManagementArm:
    """One published comparison of two MANAGEMENT strategies in a carrier."""

    arm_id: str
    gene: str
    population: str
    comparator: str
    intervention: str
    #: None where the source reports dominance rather than a ratio.
    icer_per_qaly: float | None
    dominant: bool
    currency: str
    price_year: int | None
    discount_rate_costs: float | None
    discount_rate_health: float | None
    perspective: str
    jurisdiction: str
    horizon: str
    source: str
    pmid: str
    #: The decision problem the study actually answers.
    decision_problem: str
    transfer_caveats: tuple[str, ...] = ()

    @property
    def prices_a_management_decision(self) -> bool:
        """False for testing-policy CEAs, which answer another question."""
        return self.decision_problem == "MANAGEMENT_GIVEN_KNOWN_CARRIER"

    @property
    def is_transferable_without_rebasing(self) -> bool:
        return (self.price_year is not None
                and self.discount_rate_costs == 0.03
                and self.discount_rate_health == 0.03
                and self.jurisdiction == "US")


_WEI_2024 = dict(
    currency="GBP", price_year=2021,
    discount_rate_costs=0.035, discount_rate_health=0.035,
    perspective="UK payer (NHS)", jurisdiction="UK", horizon="lifetime",
    source="Wei X et al., JAMA Netw Open 2024;7(2):e2355324. Cost-"
           "effectiveness of gene-specific prevention strategies for "
           "ovarian and breast cancer.",
    pmid="38334999",
    decision_problem="MANAGEMENT_GIVEN_KNOWN_CARRIER",
    population="healthy women aged 30 with a pathogenic variant; no "
               "testing arm -- carrier status is the entry condition",
    comparator="nonsurgical management: high-risk breast surveillance "
               "(annual MRI 30-49, annual mammography 40-69 per the NICE "
               "familial breast cancer guideline) plus medical prevention "
               "with tamoxifen or anastrozole",
    transfer_caveats=(
        "UK NHS in 2021 pounds, discounted 3.5% on costs AND health, "
        "against this engine's US 3%/3%. Not rebased.",
        "Base case assumes 100% uptake of the modeled surgical strategy, "
        "with medical-prevention uptake at 16.3% for 5 years. Real "
        "risk-reducing mastectomy uptake is the largest unmodelled gap "
        "and the authors call for uptake studies.",
        "Built in TreeAge Pro 2021, proprietary, with parameters in PDF "
        "supplements. No runnable model or source is published.",
    ))

MANAGEMENT_ARMS: dict[str, ManagementArm] = {
    "wei2024_palb2": ManagementArm(
        arm_id="wei2024_palb2", gene="PALB2",
        intervention="risk-reducing mastectomy at 40 plus risk-reducing "
                     "salpingo-oophorectomy at 45",
        icer_per_qaly=2381.0, dominant=False, **_WEI_2024),
    "wei2024_brca1": ManagementArm(
        arm_id="wei2024_brca1", gene="BRCA1",
        intervention="gene-specific risk-reducing surgery",
        # REPORTED AS -1942, WHICH IS NOT A RATIO TO USE. A negative ICER
        # means the strategy is cheaper AND more effective; the number
        # itself is uninterpretable as a cost per QALY and ranking on it
        # would be meaningless. Dominance is the finding.
        icer_per_qaly=None, dominant=True, **_WEI_2024),
    "wei2024_brca2": ManagementArm(
        arm_id="wei2024_brca2", gene="BRCA2",
        intervention="gene-specific risk-reducing surgery",
        icer_per_qaly=None, dominant=True, **_WEI_2024),
}

#: A LIVE DISAGREEMENT, not a parameter. Recorded so a model must choose
#: explicitly and a scenario analysis can span the range.
PALB2_LIFETIME_BREAST_RISK: dict[str, dict] = {
    "lowry2022_carriers": {
        "value": 0.395, "range": (0.356, 0.433),
        "source": "Lowry KP et al., JAMA Oncol 2022;8(4):587-596. CISNET "
                  "x BCSC x CARRIERS, model-estimated mean lifetime risk.",
        "pmid": "35175286",
        "note": "NOT AN ECONOMIC EVALUATION. Reports no costs and no "
                "QALYs -- outcomes are mortality reduction, life-years, "
                "false positives and benign biopsies. It is the most "
                "PALB2-specific screening model published and it cannot "
                "source a cost-effectiveness quantity.",
    },
    "yang2020": {
        "value": 0.53, "range": None,
        "source": "Yang X et al. (2020), the penetrance Wei 2024 models.",
        "pmid": "32196388",
        "note": "The figure carried through the Manchanda/Wei model "
                "family, paired with 5% lifetime ovarian risk.",
    },
    "sun2019": {
        "value": 0.44, "range": None,
        "source": "Sun L et al., JAMA Oncol 2019;5(12):1718-1730.",
        "pmid": "31580391",
        "note": "Offers risk-reducing salpingo-oophorectomy to BRCA "
                "carriers only, not to PALB2 carriers.",
    },
}

#: Ovarian management for PALB2 is not reconcilable across sources, so it
#: cannot be averaged into one arm. Wei 2024 assigns 5% lifetime ovarian
#: risk and an RRSO arm at 45; Xi 2025 (PMID 40210464) classifies PALB2 as
#: near-population ovarian risk with no RRSO; Sun 2019 offers RRSO to BRCA
#: carriers only. These change the delta-QALY in different directions.
PALB2_OVARIAN_MANAGEMENT_CONFLICT = (
    "wei2024: 5% lifetime ovarian risk, RRSO at 45",
    "xi2025: near-population ovarian risk, no RRSO",
    "sun2019: RRSO offered to BRCA carriers only",
)


def arm_for(arm_id: str) -> ManagementArm | None:
    return MANAGEMENT_ARMS.get(arm_id)


def arms_for_gene(gene: str) -> list[ManagementArm]:
    return [a for a in MANAGEMENT_ARMS.values()
            if a.gene.upper() == gene.upper()]


def comparability_for(gene: str) -> Comparability:
    """How far these arms can be carried toward a US model.

    PARTIALLY_COMPARABLE where a management arm exists: the decision
    problem matches and the direction is usable, but jurisdiction, price
    year and discount rates all differ, so magnitude does not transfer.
    NOT_COMPARABLE where only testing-policy evidence exists, because a
    testing ICER prices finding the carrier and this engine's carrier is
    already found.
    """
    return (Comparability.PARTIALLY_COMPARABLE if arms_for_gene(gene)
            else Comparability.NOT_COMPARABLE)


def penetrance_disagreement_span() -> tuple[float, float]:
    """Lowest and highest published PALB2 lifetime breast risk."""
    vals = [v["value"] for v in PALB2_LIFETIME_BREAST_RISK.values()]
    return min(vals), max(vals)
