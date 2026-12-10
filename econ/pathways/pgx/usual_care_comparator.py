# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Costed usual-care arms for CYP2C19-guided antiplatelet therapy.

WHY THIS MODULE EXISTS. Four of twelve economic results were blocked on
NO_USUAL_CARE_COMPARATOR: the engine computed an attribution heuristic --
total value times one minus uptake times action -- where a published
cost-effectiveness analysis constructs two fully costed arms and takes a
difference. An attribution share is not an incremental analysis, and
without a comparator arm there is no incremental quantity, only a gross one
wearing an incremental label.

THERE ARE TWO USUAL-CARE ARMS, NOT ONE, and they are not variants of each
other. They price different clinical questions and their trials reached
different answers:

  TAILOR-PCI          comparator: conventional clopidogrel, no genotyping.
                      The MACE-aversion construct. PRIMARY ENDPOINT WAS NOT
                      SIGNIFICANT -- 4.0% vs 5.9%, HR 0.66 (95% CI
                      0.43-1.02), P = .06.
  POPular Genetics    comparator: universal potent P2Y12 (ticagrelor or
                      prasugrel). The DE-ESCALATION construct: less
                      bleeding and a cheaper drug. Dominant.

The engine previously priced only the first construct, and priced it as
though its trial had succeeded.

WHICH ARM APPLIES depends on what the person would otherwise receive, and
US practice is split roughly in half, so neither arm describes the whole
population. That is why both are carried and the mix is explicit rather
than averaged into one number.

WHAT IS NOT DONE HERE. The POPular figures are Dutch, in euros, at an
unstated price year, discounted 4% on costs and 1.5% on utilities against
this engine's 3%/3%. Those differences are recorded on the arm and the
result is NOT silently rebased -- a transferred ICER whose price year and
discount rates are unknown is not a US number, and pretending otherwise
would trade one unsupported figure for another.
"""
from __future__ import annotations
# Restructure Phase 5: `econ.usual_care_comparator` (the old name) is an alias of this module; registering it before anything else
# runs keeps an import of the old name that happens while this module loads (an import cycle) working as before.
import sys as _sys  # noqa: E402
if __name__ != "__main__":   # run as a script, it stays a separate copy, as before
    _sys.modules["econ.usual_care_comparator"] = _sys.modules[__name__]
    setattr(_sys.modules["econ"], "usual_care_comparator", _sys.modules[__name__])

from dataclasses import dataclass
from enum import Enum


@dataclass(frozen=True)
class ComparatorArm:
    """One fully costed usual-care arm from a published analysis."""

    arm_id: str
    comparator: str
    construct: str
    source: str
    pmid: str
    incremental_qaly_per_patient: float | None
    incremental_cost_per_patient: float | None
    currency: str
    price_year: int | None
    discount_rate_costs: float | None
    discount_rate_health: float | None
    perspective: str
    jurisdiction: str
    primary_endpoint_significant: bool | None
    transfer_caveats: tuple[str, ...] = ()

    @property
    def is_transferable_without_rebasing(self) -> bool:
        """Whether this arm can be used in a US 3%/3% model as published.

        Requires a known price year and matching discount rates. Neither
        published arm qualifies, which is the honest state: both are
        citable EVIDENCE that a comparator exists and neither is a US
        number ready to book.
        """
        return (self.price_year is not None
                and self.discount_rate_costs == 0.03
                and self.discount_rate_health == 0.03
                and self.jurisdiction == "US")


#: Verified 2026-09-14 from the primary abstract record, not a summary.
COMPARATOR_ARMS: dict[str, ComparatorArm] = {
    "tailor_pci": ComparatorArm(
        arm_id="tailor_pci",
        comparator="conventional clopidogrel without genotyping",
        construct="MACE aversion",
        source="Pereira NL et al., JAMA 2020;324(8):761-771. Genotype-guided "
               "vs conventional clopidogrel after PCI.",
        pmid="32840598",
        incremental_qaly_per_patient=None,
        incremental_cost_per_patient=None,
        currency="USD", price_year=None,
        discount_rate_costs=None, discount_rate_health=None,
        perspective="trial", jurisdiction="US/Canada/S.Korea/Mexico",
        primary_endpoint_significant=False,
        transfer_caveats=(
            "THE TRIAL OF THIS CONSTRUCT WAS NEGATIVE ON ITS PRIMARY "
            "ENDPOINT. Composite outcome 4.0% (35/903) genotype-guided vs "
            "5.9% (54/946) conventional, HR 0.66 (95% CI 0.43-1.02), "
            "P = .06. The point estimate favors genotyping and the "
            "confidence interval crosses 1. Pricing this construct as "
            "though the effect were established is the error; citing it as "
            "the comparator that EXISTS is not.",
            "No cost-effectiveness quantities are published in the primary "
            "report, so no incremental cost or QALY is carried here.")),
    "popular_genetics": ComparatorArm(
        arm_id="popular_genetics",
        comparator="universal potent P2Y12 (ticagrelor or prasugrel)",
        construct="de-escalation: less bleeding, cheaper drug",
        source="Claassens DMF et al., Am J Cardiovasc Drugs 2021. "
               "Cost-effectiveness of a CYP2C19 genotype-guided strategy.",
        pmid="34490590",
        # Published per 1,000 subjects: +8.98 QALYs, EUR 725,550.69 saved.
        incremental_qaly_per_patient=0.00898,
        incremental_cost_per_patient=-725.55,
        currency="EUR", price_year=None,
        discount_rate_costs=0.04, discount_rate_health=0.015,
        perspective="Dutch healthcare system", jurisdiction="NL",
        primary_endpoint_significant=True,
        transfer_caveats=(
            "Dutch perspective and euros at an UNSTATED price year, so no "
            "deflator or FX conversion can be applied honestly.",
            "Discounted 4% on costs and 1.5% on utilities, against this "
            "engine's 3% and 3%. Asymmetric discounting favors a strategy "
            "whose benefits are health and whose savings are cash, which is "
            "this one, so transferring the figure unchanged would import "
            "that advantage.",
            "The comparator is universal potent P2Y12, which describes "
            "roughly 45% of US practice, not all of it.")),
}

#: Observed US P2Y12 mix. Determines WHICH comparator a person faces, and
#: is the reason neither arm can stand for the whole population.
US_P2Y12_MIX = {"clopidogrel": 0.552, "potent_p2y12": 0.448}
US_P2Y12_MIX_SOURCE = (
    "Contemporary trends in high-potency P2Y12 receptor inhibitor use, "
    "JAHA. 182,986 US AMI-PCI patients across >95 healthcare "
    "organizations, 2016-2023: clopidogrel 55.2%, ticagrelor 37.4%, "
    "prasugrel 7.4%.")


def comparator_for(strategy: str) -> ComparatorArm | None:
    return COMPARATOR_ARMS.get(strategy)


def transferable_arms() -> list[str]:
    """Arms usable in a US 3%/3% model without rebasing. Currently none."""
    return sorted(k for k, a in COMPARATOR_ARMS.items()
                  if a.is_transferable_without_rebasing)


# ── PART XIII: how comparable is a published figure, really ───────────────
#
# An external comparison is only evidence if the two things being compared
# answer the same question. Direction can agree across a wide comparability
# gap; magnitude almost never transfers. This enum forces the distinction to
# be recorded rather than assumed, because the failure mode is specific and
# has already happened once here: a magnitude gap gets an explanation
# attached to it, the explanation is plausible, and it is then cited as
# though it had been demonstrated.


class Comparability(str, Enum):
    """How far a published result can be carried toward this model."""

    DIRECTLY_COMPARABLE = "DIRECTLY_COMPARABLE"
    PARTIALLY_COMPARABLE = "PARTIALLY_COMPARABLE"
    DIFFERENT_COMPARATOR = "DIFFERENT_COMPARATOR"
    DIFFERENT_POPULATION = "DIFFERENT_POPULATION"
    NOT_COMPARABLE = "NOT_COMPARABLE"

    @property
    def supports_direction(self) -> bool:
        """Direction survives everything except outright incomparability."""
        return self is not Comparability.NOT_COMPARABLE

    @property
    def supports_magnitude(self) -> bool:
        """Magnitude survives only a like-for-like comparison."""
        return self is Comparability.DIRECTLY_COMPARABLE


@dataclass(frozen=True)
class ExternalComparison:
    """One model-vs-published comparison, with its limits attached."""

    arm_id: str
    comparability: Comparability
    direction_agrees: bool | None
    model_qaly: float | None
    published_qaly: float | None
    model_cost: float | None
    published_cost: float | None
    #: A magnitude ratio may be RECORDED without being EXPLAINED. When the
    #: comparability is anything short of direct, this is an observation.
    magnitude_ratio_qaly: float | None
    magnitude_ratio_cost: float | None
    magnitude_gap_explained: bool
    unexplained_because: tuple[str, ...] = ()

    def as_dict(self) -> dict:
        return {
            "arm_id": self.arm_id,
            "comparability": self.comparability.value,
            "direction_agrees": self.direction_agrees,
            "supports_direction": self.comparability.supports_direction,
            "supports_magnitude": self.comparability.supports_magnitude,
            "magnitude_ratio_qaly": self.magnitude_ratio_qaly,
            "magnitude_ratio_cost": self.magnitude_ratio_cost,
            "magnitude_gap_explained": self.magnitude_gap_explained,
            "unexplained_because": list(self.unexplained_because),
        }


def compare_to_popular_genetics(model_qaly: float,
                                model_cost: float) -> ExternalComparison:
    """Classify this engine's CYP2C19 output against POPular Genetics.

    PARTIALLY_COMPARABLE, and the magnitude gap is NOT explained. POPular
    randomized an all-comers population to two STRATEGIES, each assigning
    different drugs to carriers and to non-carriers. A strategy result is
    not a carrier-conditional value multiplied by prevalence, so the
    conversion is unavailable without reconstructing the published
    strategy arm by arm.
    """
    arm = COMPARATOR_ARMS["popular_genetics"]
    direction = (model_qaly > 0) == (arm.incremental_qaly_per_patient > 0) \
        and (model_cost < 0) == (arm.incremental_cost_per_patient < 0)
    return ExternalComparison(
        arm_id=arm.arm_id,
        comparability=Comparability.PARTIALLY_COMPARABLE,
        direction_agrees=direction,
        model_qaly=model_qaly,
        published_qaly=arm.incremental_qaly_per_patient,
        model_cost=model_cost,
        published_cost=arm.incremental_cost_per_patient,
        magnitude_ratio_qaly=model_qaly / arm.incremental_qaly_per_patient,
        magnitude_ratio_cost=model_cost / arm.incremental_cost_per_patient,
        magnitude_gap_explained=False,
        unexplained_because=(
            "Denominator: this model is per identified carrier receiving "
            "the drug; POPular reports per patient randomized. The "
            "conversion is not a simple prevalence multiplication because "
            "the published arms assign treatment to non-carriers too.",
            "Comparator: POPular's usual care is universal potent P2Y12, "
            "which is roughly 45% of US practice, not this model's "
            "standard-selection usual care.",
            "Jurisdiction, currency and an unstated price year.",
            "Discounting 4% costs / 1.5% health against 3% / 3%.",
            "The two magnitude ratios agreeing is not corroboration: both "
            "quantities are driven by the same p_adr x rrr product, so a "
            "correlated parameter error reproduces the agreement exactly.",
        ))
