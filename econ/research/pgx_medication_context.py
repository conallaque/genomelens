# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Medication context as a modality: one genotype, three economic states.

THE MEASUREMENT THAT MOTIVATED THIS FILE. Resolved through
`econ/gateway.py::resolve_economic_pathway`, a CYP2C19 poor metabolizer with

    no medication recorded          -> econ_conditional /
    clopidogrel status HISTORICAL   ->   conditional_on_medication /
    clopidogrel status NEVER_TAKEN  ->   "clopidogrel exposure" / $6,250
                                        (-$3,419 since the pathway's inputs
                                        were read from sources, 2026-10-14)

produces the SAME four values for all three. Three different clinical facts,
one output. The information is not missing at the call site either:
`ClinicalUseContext.drug_in_play` returns UNKNOWN for the first and NO for the
other two, and `_check_context` discards that one line later at
`if state is not Tristate.YES`. This module is the layer that keeps the
distinction, because each of the three implies a different economic question:

    nobody asked          the drug may already be in play and no one wrote it
                          down. A CONDITIONAL result naming the missing
                          circumstance -- never zero, never booked.
    taken in 2019         the exposure has ended. The genotype may explain a
                          past event; it is not a live prescribing decision,
                          and `MedicationStatus.in_play` excludes HISTORICAL
                          for exactly this reason.
    asked, never taken    the might-already-be-on-it branch is CLOSED. The
                          possibilities are a strict subset of "nobody asked",
                          so the claim gets weaker, not stronger.

WHY CYP2C19 / CLOPIDOGREL AND NOT THE OTHER THREE. `econ/pgx_triggers.py`
records, quoting the licensed CPIC and DPWG annotations in `cpic_data/`, that
standard care already genotypes before the drug for abacavir/HLA-B*57:01,
fluoropyrimidines/DPYD and thiopurines/TPMT. Their
`standard_care_tests_before_dosing` flags are True and clopidogrel's is False:
the CPIC clopidogrel annotation says what to do when the genotype is known and
contains no pre-treatment testing recommendation. Clopidogrel is therefore the
one pathway of the four where genomic-first testing retains incremental
health value, which makes it the only honest place to demonstrate this.

WHAT DOES NOT CHANGE, and saying so is the point. The payoff is the same in
all three states (-$3,419; it was $6,250 before 2026-10-14) -- it is `econ/pgx_pathways.py`'s registered CYP2C19 chain and
medication context does not re-price it. What changes is whether the payoff is
LIVE. A layer that reported a dollar difference between these cases would be
claiming the medication record altered the value of avoiding a stent
thrombosis, which it does not.

WHERE THE DOLLARS STOP. `genomic_incremental_value` is null in every state.
`CLOPIDOGREL_COUNTERFACTUAL.real_world_uptake` is UNSOURCED -- no national US
CYP2C19 testing rate exists in the registry, only a 0-78% span between two
guidelines and one dedicated implementation program -- so
`counterfactual_detection_probability` is None and the share of the decision
attributable to sequencing cannot be established. The state machine below
works anyway, which is the demonstration: medication context moves
actionability, exposure, timing and value category with the economics
unresolved throughout.

Every context here is SYNTHETIC. No personal genome and no personal
medication record is read.
"""
from __future__ import annotations
# Restructure Phase 5: `econ.pgx_medication_context` (the old name) is an alias of this module; registering it before anything else
# runs keeps an import of the old name that happens while this module loads (an import cycle) working as before.
import sys as _sys  # noqa: E402
if __name__ != "__main__":   # run as a script, it stays a separate copy, as before
    _sys.modules["econ.pgx_medication_context"] = _sys.modules[__name__]
    setattr(_sys.modules["econ"], "pgx_medication_context", _sys.modules[__name__])

from dataclasses import dataclass
from enum import Enum

from core.clinical_state_context import (ClinicalStateContext, Medication,
                                         MedicationStatus, TemporalContext)
from core.genomic_finding import (EvidenceStatus, Modality,
                                  PgxHaplotypePayload, Provenance,
                                  ResolvedGenomicFinding)
from econ.qualification.gateway import EconResolution, resolve_economic_pathway
from econ.pathways.pathway import EconStatus
from econ.pathways.pgx.pgx_pathways import DRUG_GENE_PATHWAYS, spec_for
from econ.research.pgx_triggers import CLOPIDOGREL_COUNTERFACTUAL, CLOPIDOGREL_TRIGGER
from econ.qualification.value_mechanism import ValueRealizationState
from econ.research.value_of_knowing_earlier import (Quantity, modeled, not_applicable,
                                           refused, unsupported)

# ══════════════════════════════════════════════════════════════════════════
# The registered objects this module stands on. Nothing below is a new number.
# ══════════════════════════════════════════════════════════════════════════

CLOPIDOGREL_PATHWAY = next(p for p in DRUG_GENE_PATHWAYS
                           if p.gene == "CYP2C19" and p.drug == "clopidogrel")
CLOPIDOGREL_SPEC = spec_for(CLOPIDOGREL_PATHWAY)

CLOPIDOGREL_BENEFIT_ID = CLOPIDOGREL_PATHWAY.economic_benefit_id
"""ONE benefit id for the clopidogrel decision, held constant across all three
states. `econ/cross_modal.py` keys deduplication on the ACTION precisely so
that several descriptions of one decision cannot each book it; three
medication states are three such descriptions."""

# READ FROM THE PATHWAY, not retyped: the typed copy still listed the inputs
# the pathway carried before they were read from sources (2026-10-14).
_P = CLOPIDOGREL_PATHWAY
_PAYOFF_PROVENANCE = (
    f"econ/pgx_pathways.py CYP2C19/clopidogrel chain -- act_cost "
    f"${_P.act_cost:,.0f}, p_event|exposure {_P.p_event_given_exposure}, RRR "
    f"{_P.relative_risk_reduction}, event cost ${_P.event_cost:,.0f}, QALY "
    f"loss {_P.qaly_loss_per_event}, switch harm ${_P.switch_harm_cost:,.2f} "
    f"(TAILOR-PCI for the rate and effect; Limdi 2020 for costs, utility and "
    f"bleeding; CPIC CYP2C19/clopidogrel, Lee 2022), combined under the "
    f"repository's incremental convention at the default willingness-to-pay. "
    f"Identical in every medication state: context decides whether this "
    f"payoff is live, not how large it is.")

_INCREMENTAL_UNRESOLVED = (
    "the genomic share of this decision is unresolved in every medication "
    "state: CLOPIDOGREL_COUNTERFACTUAL.real_world_uptake is UNSOURCED -- no "
    "national US CYP2C19 testing rate is registered, only a 0-78% span -- so "
    "counterfactual_detection_probability is None. Reporting the total here "
    "would assert that usual care never genotypes, which the registry "
    "explicitly declines to claim")

#: The synthetic genotype, declared ONCE and shared by reference across every
#: case. Object identity is a stronger proof of "the genotype did not change"
#: than three equal copies would be, because a later edit to one copy could
#: not silently diverge.
CYP2C19_POOR_METABOLIZER = ResolvedGenomicFinding(
    finding_id="synthetic:CYP2C19:*2/*2:pm",
    modality=Modality.PGX_HAPLOTYPE,
    gene="CYP2C19", locus="CYP2C19",
    sample_id="SYNTHETIC-MEDICATION-CONTEXT",
    identity_status="identity_verified",
    evidence_status=EvidenceStatus.POSITIVE,
    clinical_contexts=("CYP2C19 poor metabolizer: clopidogrel activation",),
    provenance=Provenance(
        source_callset="synthetic fixture",
        caller="none -- hand-declared for this demonstration",
        curated_source="synthetic fixture for medication-context resolution",
        identity_evidence="declared verified so that the identity gate is "
                          "not what varies; the variable under test is the "
                          "medication record",
        notes="SYNTHETIC. No personal genome is read by this module."),
    payload=PgxHaplotypePayload(
        gene="CYP2C19", diplotype="*2/*2", allele_1="*2", allele_2="*2",
        phenotype="Poor Metabolizer (PM)", phase_known=True,
        tested_alleles=("*2", "*17"),
        untested_alleles=("*3", "*4", "*6", "*8", "*35")))


# ══════════════════════════════════════════════════════════════════════════
# Exposure: whether the number describes THIS person
# ══════════════════════════════════════════════════════════════════════════


class ExposureBasis(Enum):
    """Where an exposure probability came from, which decides what it means.

    THE CONFLATION THIS PREVENTS. `econ/pgx_pathways.py` carries a population
    prescription probability (`p_rx` 0.10 for clopidogrel) and deliberately
    refuses to use it as a trigger probability, because "10% of US adults are
    prescribed clopidogrel" is not "this person has a 10% chance of needing
    it". Both facts are probabilities of the same event and only one of them
    is about the individual in front of you. Without a label on the basis,
    the two are a single float and indistinguishable downstream.
    """

    OBSERVED_CURRENT = "observed_current"
    """Read off the medication record. Exposure is observed, not estimated,
    and the probability is 1 as a matter of record rather than of model."""

    OBSERVED_PAST_ONLY = "observed_past_only"
    """Exposure happened and has ended. Says nothing forward-looking."""

    POPULATION_AVERAGE = "population_average"
    """A rate for a population, applied to a person because nothing better is
    recorded. Honest as an input and dishonest as a conclusion."""

    NOT_ESTABLISHED = "not_established"

    @property
    def describes_this_individual(self) -> bool:
        """Whether the figure is a statement about the person.

        POPULATION_AVERAGE is False, and that is the whole reason the enum
        exists: a population rate that loses its label becomes an individual
        claim the moment someone prints it next to a name.
        """
        return self in (ExposureBasis.OBSERVED_CURRENT,
                        ExposureBasis.OBSERVED_PAST_ONLY)


@dataclass(frozen=True)
class ExposureProbability:
    """P(this person faces the clopidogrel decision), and what kind of
    statement that is.

    The `Quantity` carries whether a number exists; the basis carries whether
    it is about this person. Both are needed and neither substitutes for the
    other -- a MODELED 0.0232 that has lost its POPULATION_AVERAGE label is
    more misleading than no number at all.
    """

    forward_probability: Quantity
    basis: ExposureBasis
    population: str = ""
    source: str = ""
    note: str = ""

    @property
    def describes_this_individual(self) -> bool:
        return self.basis.describes_this_individual

    @property
    def is_observed(self) -> bool:
        return self.basis in (ExposureBasis.OBSERVED_CURRENT,
                              ExposureBasis.OBSERVED_PAST_ONLY)

    def as_dict(self) -> dict:
        return {"forward_probability": self.forward_probability.as_dict(),
                "basis": self.basis.value,
                "describes_this_individual": self.describes_this_individual,
                "observed": self.is_observed,
                "population": self.population, "source": self.source,
                "note": self.note}


@dataclass(frozen=True)
class DecisionTiming:
    """When the prescribing decision arises, and on whose clock.

    Timing carries the same basis label as exposure because it inherits the
    same weakness: the five years below is `CLOPIDOGREL_TRIGGER`'s mid-horizon
    convention for a population, not a prediction about this person's next
    cardiac event. Discounting a payoff by it and printing the result would
    convert a population timing convention into an individual forecast.
    """

    years_to_decision: Quantity
    basis: ExposureBasis
    discount_rate: float | None = None
    discount_factor: float | None = None
    note: str = ""

    def as_dict(self) -> dict:
        return {"years_to_decision": self.years_to_decision.as_dict(),
                "basis": self.basis.value,
                "describes_this_individual":
                    self.basis.describes_this_individual,
                "discount_rate": self.discount_rate,
                "discount_factor": self.discount_factor,
                "note": self.note}


# ══════════════════════════════════════════════════════════════════════════
# Decision opportunity and value category: a lattice, not a scale
# ══════════════════════════════════════════════════════════════════════════


class DecisionOpportunity(Enum):
    """What decision, if any, the medication record leaves open.

    RANKED, and the ranking is a partial order made total for testability:
    each step down removes possibilities rather than adding them. That is
    what lets a test assert that more context NARROWS the claim, which is the
    property an "added context increases value" layer can never fail and
    therefore can never be trusted on.
    """

    CURRENT = "current"
    """ACTIVE or CONTEMPLATED. A prescribing decision is live now."""

    FUTURE_OR_CURRENT_UNKNOWN = "future_or_current_unknown"
    """NOT_RECORDED. Nobody asked, so the drug may already be in play. The
    widest state, and deliberately not the most valuable one -- width here is
    ignorance, not opportunity."""

    FUTURE_ONLY = "future_only"
    """NEVER_TAKEN: asked and negative. Strictly narrower than the state
    above -- the current branch is closed -- and so it may not outrank it."""

    HISTORICAL_ONLY = "historical_only"
    """HISTORICAL or DISCONTINUED. The exposure has ended. The genotype is
    relevant context and possibly explains a past adverse event; it is not a
    live decision, and treating it as one lets any past exposure book
    present-tense value."""

    @property
    def rank(self) -> int:
        """0 is the strongest claim. Used for ordering assertions only."""
        return {DecisionOpportunity.CURRENT: 0,
                DecisionOpportunity.FUTURE_OR_CURRENT_UNKNOWN: 1,
                DecisionOpportunity.FUTURE_ONLY: 2,
                DecisionOpportunity.HISTORICAL_ONLY: 3}[self]

    @property
    def is_current(self) -> bool:
        return self is DecisionOpportunity.CURRENT


class ValueCategory(Enum):
    """What KIND of value the finding carries in this medication state.

    A category rather than a magnitude, because the magnitude does not move:
    the payoff is the same in every state. Ranking categories instead
    of dollars is what makes "more context reduced the claim" expressible at
    all when the economics are null.
    """

    BOOKABLE_PRESENT_VALUE = "bookable_present_value"
    CONDITIONAL_OPTION = "conditional_option"
    """A real payoff whose exercise probability is a population figure. An
    option payoff without an individual exercise probability."""

    NARROWED_CONDITIONAL_OPTION = "narrowed_conditional_option"
    """The same option with the current-exposure branch positively excluded."""

    RETROSPECTIVE_CONTEXT = "retrospective_context"
    """Explains what happened; changes nothing pending."""

    @property
    def rank(self) -> int:
        return {ValueCategory.BOOKABLE_PRESENT_VALUE: 0,
                ValueCategory.CONDITIONAL_OPTION: 1,
                ValueCategory.NARROWED_CONDITIONAL_OPTION: 2,
                ValueCategory.RETROSPECTIVE_CONTEXT: 3}[self]

    @property
    def bookable(self) -> bool:
        return self is ValueCategory.BOOKABLE_PRESENT_VALUE


# ══════════════════════════════════════════════════════════════════════════
# The six required exposures
# ══════════════════════════════════════════════════════════════════════════


@dataclass(frozen=True)
class UsualCareComparator:
    """What standard care does in THIS medication state.

    Not one comparator per pathway. With no prescribing decision pending
    there is nothing for usual care to do differently today; with the drug
    active there is a live prescription it would leave unchanged; after the
    exposure has ended there is no prescription left to redirect. Collapsing
    the three into "standard prescribing of clopidogrel" -- which is what
    `PathwaySpec.comparator` alone says -- prices a decision against a
    counterfactual that is not available in two of the three states.
    """

    description: str
    standard_care_tests_before_dosing: bool
    detection_probability: Quantity
    """P(the non-genomic route reaches the same management). Null throughout,
    and the reason travels with it."""

    guideline_source: str = ""
    action_given_tested: float | None = None
    note: str = ""

    def as_dict(self) -> dict:
        return {"description": self.description,
                "standard_care_tests_before_dosing":
                    self.standard_care_tests_before_dosing,
                "detection_probability": self.detection_probability.as_dict(),
                "guideline_source": self.guideline_source,
                "action_given_tested": self.action_given_tested,
                "note": self.note}


@dataclass(frozen=True)
class CanonicalState:
    """What the canonical context object and the existing gateway resolved to.

    Kept separate from `context` -- which is the medication modality AS
    ASSERTED -- so that the asserted fact and the resolved state cannot be
    read as one. They differ in exactly the way this module is about: three
    different assertions resolve, upstream, to one state.
    """

    medication_status: MedicationStatus
    econ_status: EconStatus
    realization: ValueRealizationState
    currently_actionable: bool
    present_modalities: tuple[str, ...]
    gateway_trigger: str
    gateway_reason: str

    def as_dict(self) -> dict:
        return {"medication_status": self.medication_status.value,
                "in_play": self.medication_status.in_play,
                "ever_exposed": self.medication_status.ever_exposed,
                "econ_status": self.econ_status.value,
                "realization": self.realization.value,
                "currently_actionable": self.currently_actionable,
                "present_modalities": list(self.present_modalities),
                "gateway_trigger": self.gateway_trigger,
                "gateway_reason": self.gateway_reason}


@dataclass(frozen=True)
class ValueStatus:
    """Three quantities that must never be printed as one.

    `total_management_payoff`   what the right prescribing decision is worth,
                                however it was discovered. Identical in every
                                state.
    `genomic_incremental_value` what sequencing added over the route that
                                would have happened anyway. Null throughout.
    `context_expected_value`    payoff x P(exercise) for this person. Null,
                                and null for a DIFFERENT reason per state --
                                which is why the `Quantity` status vocabulary
                                is used rather than three bare Nones.
    """

    category: ValueCategory
    total_management_payoff: Quantity
    genomic_incremental_value: Quantity
    context_expected_value: Quantity
    bookable_as_present_value: bool
    reason: str = ""

    def as_dict(self) -> dict:
        return {"category": self.category.value,
                "category_rank": self.category.rank,
                "total_management_payoff":
                    self.total_management_payoff.as_dict(),
                "genomic_incremental_value":
                    self.genomic_incremental_value.as_dict(),
                "context_expected_value":
                    self.context_expected_value.as_dict(),
                "bookable_as_present_value": self.bookable_as_present_value,
                "reason": self.reason}


@dataclass(frozen=True)
class MedicationContextResult:
    """One genotype under one medication context, fully stated.

    The six fields the mandate requires are `finding`, `context`,
    `canonical_state`, `decision`, `comparator` and `value`; `exposure`,
    `timing` and `missing_circumstance` are the channels through which the
    medication record acts on them.
    """

    case_id: str
    finding: ResolvedGenomicFinding
    context: Medication | None
    """The medication modality AS ASSERTED. None means no entry exists, which
    is a different fact from an entry recording NEVER_TAKEN and is why this
    field is nullable rather than defaulted."""

    medication_status: MedicationStatus
    canonical_state: CanonicalState
    decision: DecisionOpportunity
    comparator: UsualCareComparator
    value: ValueStatus
    exposure: ExposureProbability
    timing: DecisionTiming
    economic_benefit_id: str
    clinical_pathway_id: str
    missing_circumstance: str = ""
    """The circumstance whose absence makes this conditional, named as a
    CIRCUMSTANCE. The gateway's answer is the string "clopidogrel exposure",
    which names a drug; what a clinician can act on is "whether a P2Y12
    inhibitor decision is pending"."""

    narrative: str = ""

    def as_dict(self) -> dict:
        return {
            "case_id": self.case_id,
            "finding": self.finding.as_dict(),
            "context": ({"ingredient": "clopidogrel", "recorded": False,
                         "status": self.medication_status.value}
                        if self.context is None
                        else {**self.context.as_dict(), "recorded": True}),
            "canonical_state": self.canonical_state.as_dict(),
            "decision_opportunity": {"state": self.decision.value,
                                     "rank": self.decision.rank,
                                     "is_current": self.decision.is_current,
                                     "missing_circumstance":
                                         self.missing_circumstance},
            "usual_care_comparator": self.comparator.as_dict(),
            "value_status": self.value.as_dict(),
            "exposure": self.exposure.as_dict(),
            "timing": self.timing.as_dict(),
            "economic_benefit_id": self.economic_benefit_id,
            "clinical_pathway_id": self.clinical_pathway_id,
            "narrative": self.narrative,
        }


# ══════════════════════════════════════════════════════════════════════════
# Classification
# ══════════════════════════════════════════════════════════════════════════


def classify_decision_opportunity(status: MedicationStatus
                                  ) -> DecisionOpportunity:
    """Medication status -> what decision is open.

    Reads `in_play` rather than re-deriving it, so HISTORICAL cannot become
    current here without `core/clinical_state_context.py` changing its mind
    first. DISCONTINUED joins HISTORICAL: a drug stopped is a drug not being
    prescribed, whatever the reason it was stopped.
    """
    if status.in_play:
        return DecisionOpportunity.CURRENT
    if status in (MedicationStatus.HISTORICAL, MedicationStatus.DISCONTINUED):
        return DecisionOpportunity.HISTORICAL_ONLY
    if status is MedicationStatus.NEVER_TAKEN:
        return DecisionOpportunity.FUTURE_ONLY
    return DecisionOpportunity.FUTURE_OR_CURRENT_UNKNOWN


_POPULATION_EXPOSURE_NOTE = (
    "A POPULATION STATEMENT, not an individual one. This is "
    "CLOPIDOGREL_TRIGGER's P(first MI within 10 years) x P(a P2Y12 selection "
    "decision | that event) over US adults 20+. This person's age, sex and "
    "cardiovascular risk are not recorded, so there is nothing to "
    "individualize it with, and multiplying the payoff by it would convert a "
    "documented population rate into an invented personal forecast -- the "
    "substitution econ/pgx_pathways.py::spec_for refuses by leaving "
    "trigger_probability None.")


def exposure_probability_for(status: MedicationStatus) -> ExposureProbability:
    """What is known about this person facing the clopidogrel decision.

    NEVER_TAKEN gets the SAME population figure as NOT_RECORDED, on purpose.
    Never having taken a drug is a fact about the past and does not lower a
    forward first-MI hazard; inventing a lower number for it because the
    record is 'more negative' would be manufacturing an effect size out of a
    documentation status.
    """
    if status.in_play:
        return ExposureProbability(
            forward_probability=modeled(
                1.0, provenance="observed in the medication record"),
            basis=ExposureBasis.OBSERVED_CURRENT,
            population="this person",
            source="ClinicalStateContext.medications",
            note="Exposure is OBSERVED, not estimated. No trigger model is "
                 "consulted and none should be: a population incidence rate "
                 "cannot improve on a recorded prescription.")

    if status in (MedicationStatus.HISTORICAL, MedicationStatus.DISCONTINUED):
        return ExposureProbability(
            forward_probability=unsupported(
                "no forward exposure probability is established for someone "
                "whose antiplatelet exposure has already occurred. "
                "CLOPIDOGREL_TRIGGER models a FIRST myocardial infarction and "
                "its own note records that recurrent MI is excluded from it, "
                "so reusing it here would apply a first-event model to a "
                "person who has had the event"),
            basis=ExposureBasis.OBSERVED_PAST_ONLY,
            population="this person, retrospectively",
            source="ClinicalStateContext.medications",
            note="Past exposure is observed. Re-exposure risk is a different "
                 "quantity and no registered parameter covers it.")

    return ExposureProbability(
        forward_probability=modeled(
            CLOPIDOGREL_TRIGGER.trigger_probability,
            provenance=f"{CLOPIDOGREL_TRIGGER.trigger_id}: "
                       f"{CLOPIDOGREL_TRIGGER.event_probability.source}"),
        basis=ExposureBasis.POPULATION_AVERAGE,
        population=CLOPIDOGREL_TRIGGER.population,
        source=CLOPIDOGREL_TRIGGER.provenance,
        note=_POPULATION_EXPOSURE_NOTE)


def timing_for(status: MedicationStatus) -> DecisionTiming:
    """When the decision arises. Three different clocks, and one of them has
    stopped."""
    if status.in_play:
        return DecisionTiming(
            years_to_decision=modeled(
                0.0, provenance="the prescribing decision is live now"),
            basis=ExposureBasis.OBSERVED_CURRENT,
            discount_rate=None, discount_factor=1.0,
            note="No discounting: there is no interval to discount over.")

    if status in (MedicationStatus.HISTORICAL, MedicationStatus.DISCONTINUED):
        return DecisionTiming(
            years_to_decision=unsupported(
                "the exposure window has closed and no re-exposure timing is "
                "registered; the first-MI trigger model does not describe a "
                "person who has already had the event"),
            basis=ExposureBasis.NOT_ESTABLISHED,
            note="Timing is unresolved forward and irrelevant backward: the "
                 "decision this pathway prices has already been taken.")

    return DecisionTiming(
        years_to_decision=modeled(
            CLOPIDOGREL_TRIGGER.time_to_trigger,
            provenance=f"{CLOPIDOGREL_TRIGGER.trigger_id} mid-horizon "
                       f"convention over a "
                       f"{CLOPIDOGREL_TRIGGER.time_horizon_years:g}-year "
                       f"window, which is what a roughly uniform hazard "
                       f"implies"),
        basis=ExposureBasis.POPULATION_AVERAGE,
        discount_rate=CLOPIDOGREL_TRIGGER.discount_rate,
        discount_factor=CLOPIDOGREL_TRIGGER.discount_factor,
        note="A POPULATION timing convention. The discount factor is reported "
             "so the interval is visible; it is deliberately NOT applied to "
             "the payoff, because doing so would publish an expected value "
             "built on a population exercise probability.")


def comparator_for(status: MedicationStatus) -> UsualCareComparator:
    """Usual care, per state, from the registered counterfactual.

    All three inherit `standard_care_tests_before_dosing=False` and an
    unresolved detection probability from `CLOPIDOGREL_COUNTERFACTUAL` --
    those are properties of the drug-gene pair, not of the medication record.
    What the record changes is whether usual care has anything to do.
    """
    cf = CLOPIDOGREL_COUNTERFACTUAL
    detection = unsupported(
        f"{cf.incremental_health_reason}. P(the non-genomic route reaches "
        f"the same management) is U x A and U is unsourced, so the product "
        f"is None rather than 1.0 on the strength of a guideline's absence")
    action = (cf.action_given_tested.value
              if cf.action_given_tested.is_usable else None)
    common = dict(standard_care_tests_before_dosing=(
        cf.standard_care_tests_before_dosing),
        detection_probability=detection,
        guideline_source=cf.guideline_source,
        action_given_tested=action)

    if status.in_play:
        return UsualCareComparator(
            description="clopidogrel continued at standard dose without a "
                        "CYP2C19 genotype. Usual care has a live prescription "
                        "and no pre-treatment testing recommendation "
                        "directing it to check; CPIC's recommendation applies "
                        "once the genotype is known.",
            note="Even where a reactive genotype is obtained, 47% of "
                 "identified loss-of-function carriers continued on "
                 "clopidogrel anyway, so a tested patient is not a "
                 "redirected one.", **common)

    if status in (MedicationStatus.HISTORICAL, MedicationStatus.DISCONTINUED):
        return UsualCareComparator(
            description="none available. The exposure has ended, so there is "
                        "no pending prescription for usual care to leave "
                        "unchanged and none for the genotype to redirect. "
                        "What remains is retrospective explanation of the "
                        "past course.",
            note="No registered parameter prices retrospective explanation, "
                 "which is why this state carries a category and not a "
                 "figure.", **common)

    return UsualCareComparator(
        description="no antiplatelet decision is pending, so usual care does "
                    "nothing differently today. If a P2Y12 selection decision "
                    "arises, usual care reaches it without a genotype -- "
                    "there is no pre-treatment CYP2C19 testing "
                    "recommendation -- at an opportunistic rate that is "
                    "unsourced.",
        note="The comparator is a FUTURE usual-care pathway, which is why the "
             "value is an option and not a booked benefit.", **common)


_MISSING_CIRCUMSTANCE = (
    "whether a P2Y12 inhibitor selection decision is pending -- that is, "
    "whether this person has had, or is facing, an acute coronary syndrome or "
    "PCI for which clopidogrel would be considered. The medication record is "
    "silent, and silence is not a negative: nobody asked")

_NEVER_TAKEN_CIRCUMSTANCE = (
    "whether a P2Y12 inhibitor selection decision will arise in future. Past "
    "exposure is positively excluded, which closes the current branch; it "
    "does not close the future one, and no individual forward probability is "
    "registered")


# ══════════════════════════════════════════════════════════════════════════
# Resolution
# ══════════════════════════════════════════════════════════════════════════


def _value_status(res: EconResolution,
                  decision: DecisionOpportunity) -> ValueStatus:
    """Category, payoff and the three nulls.

    The payoff is taken from the resolution in whichever field the gateway
    put it -- `nmb` when the trigger is live, `conditional.value_if_triggered`
    when it is not -- because they are the same number by construction
    (`gateway._value_if_triggered` reuses the same incremental convention on
    purpose) and reading only one of them would make the payoff look
    context-dependent when it is not.
    """
    payoff_value = (res.nmb if res.nmb is not None
                    else (res.conditional.value_if_triggered
                          if res.conditional else None))
    payoff = (modeled(payoff_value, provenance=_PAYOFF_PROVENANCE)
              if payoff_value is not None
              else unsupported("the registered CYP2C19/clopidogrel chain "
                               "produced no payoff"))
    incremental = unsupported(_INCREMENTAL_UNRESOLVED)

    if decision is DecisionOpportunity.CURRENT:
        return ValueStatus(
            category=ValueCategory.BOOKABLE_PRESENT_VALUE,
            total_management_payoff=payoff,
            genomic_incremental_value=incremental,
            context_expected_value=not_applicable(
                "no exercise probability is needed: the exposure is observed, "
                "so the payoff IS the expected value and is reported as "
                "present value rather than as an expectation"),
            bookable_as_present_value=res.carries_present_value,
            reason="the drug is in play, so the registered payoff is live. It "
                   "is TOTAL MANAGEMENT value -- what the right prescribing "
                   "decision is worth however it was reached -- and not the "
                   "genome's share, which stays unresolved.")

    if decision is DecisionOpportunity.HISTORICAL_ONLY:
        return ValueStatus(
            category=ValueCategory.RETROSPECTIVE_CONTEXT,
            total_management_payoff=payoff,
            genomic_incremental_value=incremental,
            context_expected_value=unsupported(
                "no forward exposure probability is established for a person "
                "whose exposure has ended, and no registered parameter prices "
                "retrospective explanation of a past course"),
            bookable_as_present_value=False,
            reason="the exposure has ended. The genotype is relevant context "
                   "and may explain a past event; it is not a current "
                   "decision, and booking it as one would let any historical "
                   "exposure claim present-tense value.")

    category = (ValueCategory.NARROWED_CONDITIONAL_OPTION
                if decision is DecisionOpportunity.FUTURE_ONLY
                else ValueCategory.CONDITIONAL_OPTION)
    narrowing = ("" if category is ValueCategory.CONDITIONAL_OPTION else
                 " The record positively excludes past and current exposure, "
                 "which narrows this relative to an unrecorded context "
                 "without reducing the forward hazard.")
    return ValueStatus(
        category=category,
        total_management_payoff=payoff,
        genomic_incremental_value=incremental,
        context_expected_value=refused(
            "the only available exercise probability is a population average "
            f"({CLOPIDOGREL_TRIGGER.trigger_probability}) over "
            f"{CLOPIDOGREL_TRIGGER.population}; this person's age, sex and "
            "cardiovascular risk are unrecorded, so it cannot be "
            "individualized. Evidence exists and this gate declines to price "
            "it -- reporting payoff x population rate would manufacture an "
            "individual forecast"),
        bookable_as_present_value=False,
        reason="a real payoff whose exercise probability is not an individual "
               "quantity: an option without an exercise probability, reported "
               "as a payoff and not as an expected value." + narrowing)


def resolve_medication_context(context: ClinicalStateContext, *,
                               case_id: str = "") -> MedicationContextResult:
    """Resolve one canonical context against the registered clopidogrel
    pathway, then keep what the gateway discards.

    Runs the REAL gateway rather than re-deriving eligibility, for the reason
    `econ/gateway.py` gives for existing at all: a second eligibility surface
    is a second set of loopholes. What this adds sits strictly above the
    gateway's answer -- it classifies the medication status the gateway
    collapsed, and it never overturns a refusal.
    """
    status = context.medication_status("clopidogrel")
    med = context.medication("clopidogrel")
    decision = classify_decision_opportunity(status)

    res = resolve_economic_pathway(CYP2C19_POOR_METABOLIZER, CLOPIDOGREL_SPEC,
                                   context=context.to_use_context())

    canonical = CanonicalState(
        medication_status=status,
        econ_status=res.eligibility_status,
        realization=res.realization,
        currently_actionable=(
            res.realization is ValueRealizationState.CURRENTLY_ACTIONABLE),
        present_modalities=context.present_modalities,
        gateway_trigger=res.context_trigger,
        gateway_reason=res.exclusion_reason)

    missing = ""
    if decision is DecisionOpportunity.FUTURE_OR_CURRENT_UNKNOWN:
        missing = _MISSING_CIRCUMSTANCE
    elif decision is DecisionOpportunity.FUTURE_ONLY:
        missing = _NEVER_TAKEN_CIRCUMSTANCE

    return MedicationContextResult(
        case_id=case_id or _CASE_IDS.get(status, "?"),
        finding=CYP2C19_POOR_METABOLIZER,
        context=med, medication_status=status,
        canonical_state=canonical, decision=decision,
        comparator=comparator_for(status),
        value=_value_status(res, decision),
        exposure=exposure_probability_for(status),
        timing=timing_for(status),
        economic_benefit_id=CLOPIDOGREL_BENEFIT_ID,
        clinical_pathway_id=CLOPIDOGREL_PATHWAY.clinical_pathway_id,
        missing_circumstance=missing,
        narrative=_NARRATIVE.get(status, ""))


_CASE_IDS = {MedicationStatus.NOT_RECORDED: "A",
             MedicationStatus.ACTIVE: "B",
             MedicationStatus.HISTORICAL: "C",
             MedicationStatus.NEVER_TAKEN: "A-negative"}

_NARRATIVE = {
    MedicationStatus.NOT_RECORDED:
        "Actionable genotype, no medication recorded. The result is "
        "conditional on a circumstance nobody has asked about, so it is "
        "reported as a payoff with its trigger named -- not as zero, which "
        "would assert the drug will never be needed, and not as booked value, "
        "which would assert it already is.",
    MedicationStatus.ACTIVE:
        "Same genotype, clopidogrel active. The exposure is observed rather "
        "than estimated and the decision is live now, so the same payoff "
        "becomes bookable. Nothing about the genome changed.",
    MedicationStatus.HISTORICAL:
        "Same genotype, clopidogrel in the history only. The PGx result is "
        "relevant context and may explain a past adverse event; it is not "
        "automatically a current decision, and the forward exposure "
        "probability is unresolved because the registered trigger models a "
        "FIRST cardiac event.",
    MedicationStatus.NEVER_TAKEN:
        "Same genotype, asked and never taken. Narrower than 'not recorded' "
        "-- the current branch is closed -- with the same forward hazard, "
        "because never having taken a drug is a fact about the past.",
}


# ══════════════════════════════════════════════════════════════════════════
# The three synthetic cases. Only `medications` differs.
# ══════════════════════════════════════════════════════════════════════════

_TEMPORAL = TemporalContext(analysis_date="2026-09-11",
                            context_asserted_at="2026-09-11",
                            genome_reported_at="2026-01-15")

_BASE = ClinicalStateContext(
    sample_id="SYNTHETIC-MEDICATION-CONTEXT",
    genomic_findings=(CYP2C19_POOR_METABOLIZER,),
    genome_assay="synthetic PGx haplotype call",
    temporal=_TEMPORAL,
    context_source="synthetic fixture: econ/pgx_medication_context.py",
    notes="SYNTHETIC. Demographics are deliberately left unrecorded so that "
          "the population exposure rate has nothing to individualize it "
          "with -- which is the honest state for a consumer-genomics report "
          "and the state in which the population/individual distinction "
          "actually bites.")

CASE_A_NO_MEDICATION_RECORDED = _BASE.with_modality(medications=())
"""Actionable genotype, nobody asked about clopidogrel."""

CASE_B_CLOPIDOGREL_ACTIVE = _BASE.with_modality(medications=(
    Medication(ingredient="clopidogrel", status=MedicationStatus.ACTIVE,
               dose="75 mg", route="oral", start_date="2026-07-02",
               indication="post-PCI dual antiplatelet therapy",
               source="synthetic fixture"),))
"""Same genotype, drug active. The only field that moved is `medications`."""

CASE_C_CLOPIDOGREL_HISTORICAL = _BASE.with_modality(medications=(
    Medication(ingredient="clopidogrel", status=MedicationStatus.HISTORICAL,
               dose="75 mg", route="oral", start_date="2019-03-11",
               end_date="2020-03-20",
               indication="post-PCI dual antiplatelet therapy",
               source="synthetic fixture"),))
"""Same genotype, exposure ended six years ago."""

CASE_A_CONFIRMED_NEVER_TAKEN = _BASE.with_modality(medications=(
    Medication(ingredient="clopidogrel", status=MedicationStatus.NEVER_TAKEN,
               indication="", source="synthetic fixture: asked and negative"),))
"""The control for Case A. Asked and answered, where A was never asked -- the
pair that makes 'unknown is not negative' testable rather than asserted."""


def medication_context_ladder() -> tuple[MedicationContextResult, ...]:
    """A, B, C resolved in order. The demonstration, as a value."""
    return tuple(resolve_medication_context(c) for c in (
        CASE_A_NO_MEDICATION_RECORDED, CASE_B_CLOPIDOGREL_ACTIVE,
        CASE_C_CLOPIDOGREL_HISTORICAL))


# ══════════════════════════════════════════════════════════════════════════
# Exclusivity: three states of ONE pathway
# ══════════════════════════════════════════════════════════════════════════


def exclusive_states_audit(results) -> tuple[str, ...]:
    """Flag any reading of these results as separate benefits.

    They are three states of one clopidogrel decision under one benefit id.
    Summing their payoffs gives three times one decision's payoff --
    the same shape as the HFE C282Y homozygote that booked $1,560 twice
    because two tables spelled one genotype differently, and the reason
    `econ/cross_modal.py` keys deduplication on the action.
    """
    problems: list[str] = []
    ids = {r.economic_benefit_id for r in results}
    if len(ids) > 1:
        problems.append(
            f"these results span {len(ids)} benefit ids {sorted(ids)}; the "
            f"exclusivity argument only holds within one clinical decision")
    bookable = [r for r in results if r.value.bookable_as_present_value]
    if len(bookable) > 1:
        problems.append(
            f"{len(bookable)} states are bookable at once "
            f"({[r.case_id for r in bookable]}); a person is in exactly one "
            f"medication state, so at most one may be present value")
    states = [r.medication_status for r in results]
    if len(set(states)) != len(states):
        problems.append(
            f"repeated medication state(s) in {[s.value for s in states]}; "
            f"the same state twice is one state counted twice")
    return tuple(problems)


def present_value_across_states(results) -> float | None:
    """The one bookable figure, or None. Deliberately not a sum.

    A `sum()` over these results type-checks, runs, and returns a number that
    answers no question. This raises instead, so the mistake is loud.
    """
    problems = exclusive_states_audit(results)
    if problems:
        raise ValueError(
            "these are states of one pathway and may not be aggregated: "
            + "; ".join(problems))
    bookable = [r for r in results if r.value.bookable_as_present_value]
    if not bookable:
        return None
    return bookable[0].value.total_management_payoff.value


def summary_table() -> list[dict]:
    """The A/B/C table: what moved, with the genotype held fixed."""
    rows = []
    for r in medication_context_ladder():
        rows.append({
            "case": r.case_id,
            "medication_status": r.medication_status.value,
            "genotype": "CYP2C19 *2/*2 (poor metabolizer)",
            "canonical_realization": r.canonical_state.realization.value,
            "econ_status": r.canonical_state.econ_status.value,
            "currently_actionable": r.canonical_state.currently_actionable,
            "decision_opportunity": r.decision.value,
            "exposure_basis": r.exposure.basis.value,
            "exposure_probability": r.exposure.forward_probability.value,
            "exposure_is_individual": r.exposure.describes_this_individual,
            "years_to_decision": r.timing.years_to_decision.value,
            "value_category": r.value.category.value,
            "payoff_if_triggered": r.value.total_management_payoff.value,
            "bookable": r.value.bookable_as_present_value,
            "genomic_incremental": r.value.genomic_incremental_value.value,
            "comparator": r.comparator.description,
            "benefit_id": r.economic_benefit_id,
        })
    return rows
