# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Attribution, decided independently of whether a comparator exists.

THE DEFECT THIS REPLACES. Attribution was derived from the comparator,
so the two were perfectly collinear and attribution could never fail
while a comparator held. That is exactly backwards: attribution is the
dimension that fails WHILE the comparator is valid and the quantity is
genuinely incremental.

THE TWO QUESTIONS ARE DIFFERENT.

    COMPARATOR    what happens under the counterfactual, without the
                  genome-informed intervention?
    ATTRIBUTION   how much of that difference is caused by HAVING AND
                  ACTING ON genomic information at this decision point?

A valid comparator with zero attribution is common and is the normal
case for a drug whose management is already self-correcting. If routine
monitoring discovers and fixes the problem before the outcome, the
genotype changed nothing that the monitoring would not have changed.

THE DECISIVE QUESTION IS TIMING, NOT MEANINGFULNESS. A genotype can be
clinically real, guideline-endorsed, and contribute nothing incremental,
because standard care reaches the same management by another route and
reaches it in time. So each pathway records when the genomic
information arrives, when usual care would have learned the same thing,
and whether that gap falls before or after the preventable event.

REFUTED IS NARROW AND EVIDENCED. It means this specific pathway's
incremental causal contribution is established to be absent. It does
not mean the gene is unimportant, and it never generalizes to another
pathway sharing the gene.
"""
from __future__ import annotations
# Restructure Phase 5: `econ.attribution_decision` (the old name) is an alias of this module; registering it before anything else
# runs keeps an import of the old name that happens while this module loads (an import cycle) working as before.
import sys as _sys  # noqa: E402
if __name__ != "__main__":   # run as a script, it stays a separate copy, as before
    _sys.modules["econ.attribution_decision"] = _sys.modules[__name__]
    setattr(_sys.modules["econ"], "attribution_decision", _sys.modules[__name__])

from dataclasses import dataclass
from enum import Enum


class AttributionState(str, Enum):
    ESTABLISHED = "ESTABLISHED"
    PARTIAL = "PARTIAL"
    REFUTED = "REFUTED"
    NOT_APPLICABLE = "NOT_APPLICABLE"
    UNESTABLISHED = "UNESTABLISHED"

    @property
    def permits_a_headline(self) -> bool:
        return self is AttributionState.ESTABLISHED

    @property
    def is_terminal(self) -> bool:
        return self in (AttributionState.ESTABLISHED,
                        AttributionState.REFUTED,
                        AttributionState.NOT_APPLICABLE)


class InformationTiming(str, Enum):
    ONLY_BY_GENOTYPING = "only_by_genotyping"
    """Usual care has no route to this information at all."""

    BEFORE_EXPOSURE_VIA_GENOME = "before_exposure_via_genome"
    AFTER_EXPOSURE_VIA_MONITORING = "after_exposure_via_monitoring"
    """Usual care learns it, but only after the drug is started."""

    ALREADY_KNOWN_FROM_PHENOTYPE = "already_known_from_phenotype"
    """The clinical phenotype carries the same information."""


@dataclass(frozen=True)
class AttributionDecision:
    economic_pathway_id: str
    state: AttributionState
    counterfactual_id: str
    genomic_information_timing: InformationTiming
    usual_care_information_timing: InformationTiming
    management_change: bool | None
    health_effect_change: bool | None
    economic_effect_change: bool | None
    reason: str
    source_provenance: str

    @property
    def timing_gap_matters(self) -> bool:
        """True when usual care would learn it too late to prevent the
        event. That gap is where genomic attribution actually lives."""
        return (self.usual_care_information_timing
                is InformationTiming.AFTER_EXPOSURE_VIA_MONITORING
                or self.usual_care_information_timing
                is InformationTiming.ONLY_BY_GENOTYPING)


_DECISIONS: tuple[AttributionDecision, ...] = (
    AttributionDecision(
        "benefit:pgx:abacavir", AttributionState.ESTABLISHED,
        "screen before first exposure against no screening",
        InformationTiming.BEFORE_EXPOSURE_VIA_GENOME,
        InformationTiming.ONLY_BY_GENOTYPING,
        management_change=True, health_effect_change=True,
        economic_effect_change=True,
        reason="No routine test discovers this allele. Usual care learns "
               "the patient carries it by watching them react, which is "
               "the event being prevented. The information exists only "
               "through genotyping and only in time if it precedes the "
               "first dose, so the whole effect is attributable.",
        source_provenance="PREDICT-1, PMID 18256392"),
    AttributionDecision(
        "benefit:pgx:thiopurines_azathioprine_6_mercaptopurine",
        AttributionState.PARTIAL,
        "genotype before starting against standard dosing with routine "
        "blood-count monitoring",
        InformationTiming.BEFORE_EXPOSURE_VIA_GENOME,
        InformationTiming.AFTER_EXPOSURE_VIA_MONITORING,
        management_change=True, health_effect_change=True,
        economic_effect_change=True,
        reason="PARTIAL, and the trial says why in its own conclusion: "
               "screening did not reduce reactions across all patients "
               "tested BECAUSE routine blood-count monitoring already "
               "catches most events. Attribution survives only for the "
               "carriers in whom the reaction is fast or severe enough "
               "to precede the next count. The tenfold carrier effect "
               "and the null tested-population effect are the same fact "
               "seen from two denominators.",
        source_provenance="TOPIC, PMID 26072396"),
    AttributionDecision(
        "benefit:pgx:tacrolimus_dosing", AttributionState.REFUTED,
        "genotype-guided starting dose against weight-based dosing with "
        "therapeutic drug monitoring",
        InformationTiming.BEFORE_EXPOSURE_VIA_GENOME,
        InformationTiming.AFTER_EXPOSURE_VIA_MONITORING,
        management_change=True, health_effect_change=False,
        economic_effect_change=False,
        reason="Management changes and the outcome does not. Therapeutic "
               "monitoring corrects exposure within days, so the genotype "
               "advances the same correction by a margin that two "
               "randomized trials and a 577-patient cohort found does not "
               "reach rejection. The surrogate is unlinked as well: a "
               "pooled analysis of three trials found trough "
               "concentration uncorrelated with rejection at every "
               "timepoint. A faster route to the same place is not an "
               "incremental outcome.",
        source_provenance="PMID 26714287, 26990694, 27977332, 23480233"),
    AttributionDecision(
        "benefit:pgx:warfarin_dosing", AttributionState.PARTIAL,
        "genotype-guided dose against clinically guided dose with INR "
        "monitoring",
        InformationTiming.BEFORE_EXPOSURE_VIA_GENOME,
        InformationTiming.AFTER_EXPOSURE_VIA_MONITORING,
        management_change=True, health_effect_change=None,
        economic_effect_change=None,
        reason="INR monitoring discovers the patient's dose requirement "
               "within days, so attribution is limited to events "
               "occurring in that window. The trial's only significant "
               "component is the INR excursion itself -- which is the "
               "monitoring signal, not an outcome -- and its two "
               "material events are individually non-significant.",
        source_provenance="GIFT, PMID 28973620"),
    AttributionDecision(
        "benefit:pgx:clopidogrel", AttributionState.UNESTABLISHED,
        "genotype-guided selection against conventional selection",
        InformationTiming.BEFORE_EXPOSURE_VIA_GENOME,
        InformationTiming.ONLY_BY_GENOTYPING,
        management_change=True, health_effect_change=None,
        economic_effect_change=None,
        reason="Timing favors attribution -- no routine test reveals "
               "metabolizer status -- but the outcome effect is not "
               "established, so how much of a difference is attributable "
               "cannot be answered when the difference itself is not.",
        source_provenance="TAILOR-PCI, PMID 32840598"),
    AttributionDecision(
        "benefit:monogenic:ldlr", AttributionState.REFUTED,
        "genotype-informed lipid management against management on the "
        "lipid phenotype alone",
        InformationTiming.BEFORE_EXPOSURE_VIA_GENOME,
        InformationTiming.ALREADY_KNOWN_FROM_PHENOTYPE,
        management_change=False, health_effect_change=False,
        economic_effect_change=False,
        reason="A concentration at or above the treatment threshold "
               "begins high-intensity therapy WITHOUT calculating risk, "
               "so the variant crosses no threshold the phenotype has "
               "not already crossed and changes no management. Cascade "
               "screening of relatives is a real benefit and accrues to "
               "a different person, so it belongs to a different "
               "pathway and a different beneficiary.",
        source_provenance="AHA/ACC lipid management guidance"),
    AttributionDecision(
        "benefit:prevent:ascvd_primary_prevention",
        AttributionState.REFUTED,
        "genomically reclassified risk against guideline risk assessment",
        InformationTiming.BEFORE_EXPOSURE_VIA_GENOME,
        InformationTiming.ALREADY_KNOWN_FROM_PHENOTYPE,
        management_change=False, health_effect_change=False,
        economic_effect_change=False,
        reason="The risk equation's predictor list is closed and holds no "
               "genetic term, so reclassification cannot occur within it. "
               "The threshold link fails independently: an enhancer "
               "favors initiation within a band rather than moving a "
               "numeric threshold.",
        source_provenance="AHA PREVENT equations, PMID 37947085"),
)

DECISIONS: dict[str, AttributionDecision] = {
    d.economic_pathway_id: d for d in _DECISIONS}


def decide(economic_pathway_id: str) -> AttributionDecision:
    """Always returns a decision. An unexamined pathway is
    UNESTABLISHED with a reason, never silently attributed."""
    pid = str(economic_pathway_id or "")
    existing = DECISIONS.get(pid)
    if existing is not None:
        return existing
    return AttributionDecision(
        pid or "(none)", AttributionState.UNESTABLISHED,
        "not declared", InformationTiming.BEFORE_EXPOSURE_VIA_GENOME,
        InformationTiming.AFTER_EXPOSURE_VIA_MONITORING,
        None, None, None,
        "no attribution analysis has been recorded for this pathway",
        "")


def audit() -> dict:
    from collections import Counter
    return {
        "pathways_analysed": len(DECISIONS),
        "by_state": dict(Counter(d.state.value for d in _DECISIONS)),
        "permitting_a_headline": sum(
            d.state.permits_a_headline for d in _DECISIONS),
        "refuted_while_comparator_valid": sorted(
            d.economic_pathway_id for d in _DECISIONS
            if d.state is AttributionState.REFUTED),
        "management_changes_but_outcome_does_not": sorted(
            d.economic_pathway_id for d in _DECISIONS
            if d.management_change and d.health_effect_change is False),
    }
