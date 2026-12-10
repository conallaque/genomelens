# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The economic-eligibility gateway: the one place a genomic finding was designed to become economic eligibility.

Status in production: the report imports only `ContextRequirement` and `PathwaySpec` from here (the pathway
definitions in `econ/pathways/`). `resolve_economic_pathway` and `resolve_all` run only in research and audit
code, so the report's pricing does not pass through the order below today.

WHY THIS FILE IS THE POINT. GenomeLens has repeatedly grown a correct new
layer beside the old one instead of through it, and then discovered the old
one was still authoritative. Before this file there were FOUR independent
answers to "may this be valued?":

    EconEligibility.resolve            small variants, carrier route
    econ.audit.pgx_value.resolve_pgx_value  pharmacogenomics
    core.hla_state ... may_carry_value HLA
    *Resolution.may_carry_value        mtDNA, repeats, PRS, noncoding

Four surfaces means four sets of rules, and a modality that gets its own
eligibility logic gets its own loopholes. The specific danger is not
hypothetical: the small-variant route enforces identity BEFORE actionability,
and nothing stopped the PGx route from doing the reverse and pricing a finding
whose identity was in conflict.

So modality-specific code answers exactly one question -- what biological
finding exists -- and this module answers the other one. Whether dollars may
be booked is decided here, once, in one order, for every modality.

THE ORDER, and why it is this order:

    capability          can this assay see this class of thing at all?
    identity            which biological event is it?
    genomic evidence    did we see it well enough?
    clinical state      what does it mean for this person?
    actionability       does anything change?
    pathway ownership   is another route already counting this?
    context             is the trigger live, or is the value conditional?
    parameter fit       do we have numbers that apply to THIS state?
    duplicate benefit   has this exact benefit already been claimed?
    ------------------> arithmetic

Each gate makes the later ones meaningless if it fails, which is why a
failure returns immediately with the FIRST reason rather than a list.
"""
from __future__ import annotations
# Restructure Phase 5: `econ.gateway` (the old name) is an alias of this module; registering it before anything else
# runs keeps an import of the old name that happens while this module loads (an import cycle) working as before.
import sys as _sys  # noqa: E402
if __name__ != "__main__":   # run as a script, it stays a separate copy, as before
    _sys.modules["econ.gateway"] = _sys.modules[__name__]
    setattr(_sys.modules["econ"], "gateway", _sys.modules[__name__])

import dataclasses
from dataclasses import dataclass, field

from core.capability_matrix import MODALITY_CAPABILITY
from core.capabilities import CapabilityState
from core.clinical_state import (Actionability, ClinicalState, ParameterFit,
                                 PathwayOwner)
from core.genomic_finding import Modality, ResolvedGenomicFinding
from core.genome_phenotype import (ExpressionState, PathwayPhenotypeSpec,
                                   ResolvedPhenotypeState)
from econ.methods.incremental_information import (IncrementalAttribution,
                                          IncrementalInformationRole)
from core.use_context import (EMPTY_CONTEXT, ClinicalUseContext,
                              MedicationExposure, Tristate)
from econ.pathways.pathway import (EconArm, EconPathway, EconStatus, Money,
                          SourceVariantClass, compute, identity_permits_value,
                          normalise_identity_status)
from econ.qualification.value_mechanism import (ConditionalValue, MechanismStatus,
                                  ValueMechanism, ValueRealizationState)

_MODALITY_TO_SOURCE_CLASS = {
    Modality.SMALL_VARIANT: SourceVariantClass.SMALL_VARIANT,
    Modality.STRUCTURAL_VARIANT: SourceVariantClass.STRUCTURAL_VARIANT,
    Modality.CNV: SourceVariantClass.CNV,
    Modality.HLA: SourceVariantClass.HAPLOTYPE,
    Modality.PGX_HAPLOTYPE: SourceVariantClass.HAPLOTYPE,
    Modality.POLYGENIC: SourceVariantClass.POLYGENIC,
    Modality.COMPOUND_GENE_STATE: SourceVariantClass.AGGREGATE,
}


@dataclass(frozen=True)
class ContextRequirement:
    """What must be true of the person for this pathway's value to be live.

    A pathway with no requirement is unconditional. A pathway that names a
    medication is conditional until the context says the drug is in play --
    which is what stops a genotype frequency from becoming an assumed
    prescription.
    """

    medication: str = ""
    diagnosis: str = ""
    requires_symptomatic: bool = False
    requires_family_planning: bool = False
    requires_surgery_planned: bool = False
    requires_screening_eligible: bool = False
    description: str = ""

    @property
    def is_unconditional(self) -> bool:
        return not (self.medication or self.diagnosis
                    or self.requires_symptomatic
                    or self.requires_family_planning
                    or self.requires_surgery_planned
                    or self.requires_screening_eligible)


@dataclass(frozen=True)
class PathwaySpec:
    """A declared clinical-to-economic pathway.

    Everything the gateway needs to price one benefit, declared rather than
    inferred. `parameter_fit` is on the spec, not on the finding, because it
    describes the PARAMETERS -- whether the numbers apply to this state -- and
    the same variant can have a state-specific pathway and a generic one.
    """

    clinical_pathway_id: str
    economic_benefit_id: str
    mechanism: ValueMechanism = ValueMechanism.INDIVIDUAL_HEALTH
    arm: EconArm = EconArm.INDIVIDUAL_HEALTH
    owner: PathwayOwner = PathwayOwner.NONE
    clinical_state: ClinicalState = ClinicalState.UNCERTAIN
    actionability: Actionability = Actionability.NOT_ASSESSED
    parameter_fit: ParameterFit = ParameterFit.NOT_APPLICABLE
    parameter_set: str = ""
    context_requirement: ContextRequirement = field(
        default_factory=ContextRequirement)

    disease: str = ""
    intervention: str = ""
    comparator: str = ""
    target_population: str = ""

    cost_intervention: float | None = None
    cost_comparator: float | None = None
    qaly_intervention: float | None = None
    qaly_comparator: float | None = None
    base_year: int = 2024

    baseline_event_probability: float | None = None
    relative_effect: float | None = None
    uptake: float | None = None
    adherence: float | None = None

    trigger_probability: float | None = None
    trigger_probability_source: str = ""
    """For a conditional pathway. Both must be present for an expected value
    to exist; a probability without a source is treated as absent."""

    phenotype_spec: PathwayPhenotypeSpec | None = None
    """Which laboratory markers this pathway reads, declared per pathway.
    None means the pathway needs no phenotype -- a PGx dosing decision does
    not become better evidenced by a metabolic panel."""

    requires_expression: bool = False
    """Whether CONFIRMED biochemical expression is required before this
    pathway is currently actionable. True for a treatment arm, False for a
    surveillance arm -- which is how one genotype yields two pathways whose
    realization states differ while their benefit id does not."""

    incremental_role: IncrementalInformationRole | None = None
    """What the genome contributed over the realistic non-genomic route.
    DECLARED, not inferred: inferring it from whether labs happen to be
    present scores a markedly abnormal ferritin as JOINTLY_REQUIRED when the
    truth is LAB_DECISIVE."""

    counterfactual_detection_probability: float | None = None
    counterfactual_source: str = ""
    counterfactual_is_sourced: bool = False
    """Probability the non-genomic pathway reaches the same management. Both
    the number and its source are required before any incremental genomic
    value exists."""

    lead_time_years: float | None = None

    methodology_authorized: bool = False
    source_ids: tuple[str, ...] = ()
    assumptions: tuple[str, ...] = ()
    notes: str = ""


@dataclass(frozen=True)
class EconResolution:
    """The single answer. Everything downstream reads this and recomputes none of it."""

    finding_id: str
    eligibility_status: EconStatus
    exclusion_reason: str = ""
    clinical_pathway_id: str = ""
    economic_benefit_id: str = ""
    analysis_arm: str = "individual_health"
    beneficiary: str = "individual"
    value_mechanism: ValueMechanism = ValueMechanism.INDIVIDUAL_HEALTH
    realization: ValueRealizationState = ValueRealizationState.UNMODELED
    mechanism_status: MechanismStatus = MechanismStatus.NOT_ASSESSED
    parameter_set: str = ""
    parameter_fit: ParameterFit = ParameterFit.NOT_APPLICABLE
    modality: Modality | None = None
    identity_status: str = "identity_unknown"
    evidence_status: str = ""
    capability_detection: str = ""
    clinically_actionable: bool = False
    phenotype_state: str = "not_required"
    expression_state: str = "not_applicable"
    phenotype_reason: str = ""
    phenotype_markers_used: tuple[str, ...] = ()
    phenotype_markers_missing: tuple[str, ...] = ()
    attribution: IncrementalAttribution | None = None
    context_trigger: str = ""
    conditional: ConditionalValue | None = None
    pathway: EconPathway | None = None
    supporting_findings: tuple[str, ...] = ()
    suppressed_duplicate_of: str = ""
    source_route: str = ""

    @property
    def carries_present_value(self) -> bool:
        """Bookable now. Requires BOTH a modeled pathway and a live trigger."""
        return (self.eligibility_status is EconStatus.ECON_MODELED
                and self.realization.bookable_as_present_value
                and self.pathway is not None
                and self.pathway.expected_nmb is not None)

    @property
    def total_pathway_nmb(self) -> float | None:
        """Value of the management strategy, however it was discovered.

        NOT attributable to the genome on its own. Kept as a separate name
        from `genomic_incremental_nmb` so no caller can print one while
        meaning the other.
        """
        return self.nmb

    @property
    def genomic_incremental_nmb(self) -> float | None:
        """The part the genome caused, over the realistic non-genomic route.

        None when unresolved -- and unresolved is the default, because the
        counterfactual has to be sourced before any of the total may be
        attributed to sequencing.
        """
        return (None if self.attribution is None
                else self.attribution.genomic_incremental_nmb)

    @property
    def claims_benefit(self) -> bool:
        """This resolution OWNS its benefit id; no other route may book it.

        Deliberately NOT `carries_present_value`. A benefit is claimed by the
        clinical DECISION it represents, not by whether that decision's value
        happens to be bookable today. Gating the claim on bookability let
        TPMT and NUDT15 -- one thiopurine-dosing decision, one benefit id --
        both report $15,725 the moment their shared value became
        SCENARIO_ONLY, which is the exact double-count the benefit id exists
        to prevent.
        """
        return self.pathway is not None and self.nmb is not None

    @property
    def nmb(self) -> float | None:
        return None if self.pathway is None else self.pathway.expected_nmb

    @property
    def present_value_nmb(self) -> float | None:
        """The only number a total may add."""
        return self.nmb if self.carries_present_value else None

    def as_dict(self) -> dict:
        return {
            "finding_id": self.finding_id,
            "eligibility_status": self.eligibility_status.value,
            "exclusion_reason": self.exclusion_reason,
            "clinical_pathway_id": self.clinical_pathway_id,
            "economic_benefit_id": self.economic_benefit_id,
            "analysis_arm": self.analysis_arm,
            "beneficiary": self.beneficiary,
            "value_mechanism": self.value_mechanism.value,
            "realization": self.realization.value,
            "mechanism_status": self.mechanism_status.value,
            "parameter_set": self.parameter_set,
            "parameter_fit": self.parameter_fit.value,
            "modality": self.modality.value if self.modality else None,
            "identity_status": self.identity_status,
            "evidence_status": self.evidence_status,
            "capability_detection": self.capability_detection,
            "clinically_actionable": self.clinically_actionable,
            "phenotype_state": self.phenotype_state,
            "expression_state": self.expression_state,
            "phenotype_reason": self.phenotype_reason,
            "phenotype_markers_used": list(self.phenotype_markers_used),
            "phenotype_markers_missing": list(self.phenotype_markers_missing),
            "attribution": (self.attribution.as_dict()
                            if self.attribution else None),
            "total_pathway_nmb": self.total_pathway_nmb,
            "genomic_incremental_nmb": self.genomic_incremental_nmb,
            "context_trigger": self.context_trigger,
            "conditional": (self.conditional.as_dict()
                            if self.conditional else None),
            "carries_present_value": self.carries_present_value,
            "nmb": self.nmb,
            "present_value_nmb": self.present_value_nmb,
            "supporting_findings": list(self.supporting_findings),
            "suppressed_duplicate_of": self.suppressed_duplicate_of,
            "source_route": self.source_route,
            "is_zero_estimate": self.eligibility_status.is_zero_estimate,
        }


def _refuse(finding, spec, status, reason, *,
            realization=ValueRealizationState.UNMODELED,
            mechanism_status=MechanismStatus.NOT_ASSESSED,
            conditional=None, trigger="") -> EconResolution:
    cap = MODALITY_CAPABILITY.get(finding.modality)
    return EconResolution(
        finding_id=finding.finding_id, eligibility_status=status,
        exclusion_reason=reason,
        clinical_pathway_id=spec.clinical_pathway_id,
        economic_benefit_id=spec.economic_benefit_id,
        analysis_arm=spec.arm.value, beneficiary=spec.mechanism.beneficiary,
        value_mechanism=spec.mechanism, realization=realization,
        mechanism_status=mechanism_status, parameter_set=spec.parameter_set,
        parameter_fit=spec.parameter_fit, modality=finding.modality,
        identity_status=finding.identity_status,
        evidence_status=finding.evidence_status.value,
        capability_detection=cap.detection.value if cap else "",
        clinically_actionable=spec.actionability.is_clinically_actionable,
        context_trigger=trigger, conditional=conditional,
        source_route=finding.provenance.curated_source)


def resolve_economic_pathway(
        finding: ResolvedGenomicFinding,
        spec: PathwaySpec,
        *,
        context: ClinicalUseContext = EMPTY_CONTEXT,
        evaluating_route: PathwayOwner = PathwayOwner.NONE,
        already_claimed: frozenset = frozenset(),
) -> EconResolution:
    """The gateway. One order, every modality, no exceptions.

    Thin wrapper: `_resolve_gates` runs the chain, then the laboratory
    evidence and the incremental-attribution result are attached to whatever
    it returned. Attaching afterwards rather than at each return site is
    deliberate -- the chain has fourteen exit points and a phenotype field
    forgotten at one of them would read as "no labs" instead of "not
    reached", which is the same missing-becomes-normal error this whole
    tranche exists to prevent.
    """
    res = _resolve_gates(finding, spec, context=context,
                         evaluating_route=evaluating_route,
                         already_claimed=already_claimed)
    return _attach_phenotype(res, spec, context)


def _attach_phenotype(res: EconResolution, spec: PathwaySpec,
                      context: ClinicalUseContext) -> EconResolution:
    """Record what the labs said and what the genome is credited with."""
    pheno = (spec.phenotype_spec.resolve(context.measurements,
                                         sex=context.measurement_sex)
             if spec.phenotype_spec is not None else None)
    attribution = None
    if spec.incremental_role is not None:
        attribution = IncrementalAttribution(
            role=spec.incremental_role,
            total_pathway_nmb=res.nmb,
            counterfactual_detection_probability=(
                spec.counterfactual_detection_probability),
            counterfactual_source=spec.counterfactual_source,
            counterfactual_is_sourced=spec.counterfactual_is_sourced,
            lead_time_years=spec.lead_time_years)
    if pheno is None:
        return dataclasses.replace(res, attribution=attribution)
    return dataclasses.replace(
        res,
        phenotype_state=pheno.phenotype.state.value,
        expression_state=pheno.expression.value,
        phenotype_reason=pheno.phenotype.reason,
        phenotype_markers_used=pheno.phenotype.markers_used,
        phenotype_markers_missing=pheno.phenotype.markers_missing,
        attribution=attribution)


def _resolve_gates(
        finding: ResolvedGenomicFinding,
        spec: PathwaySpec,
        *,
        context: ClinicalUseContext = EMPTY_CONTEXT,
        evaluating_route: PathwayOwner = PathwayOwner.NONE,
        already_claimed: frozenset = frozenset(),
) -> EconResolution:
    """The gate chain itself.

    `already_claimed` holds `(economic_benefit_id, arm, beneficiary)` triples
    already claimed in this analysis, so the duplicate check happens HERE
    rather than in a post-hoc pass that a new modality could forget to call.
    """
    # ── 1. capability ───────────────────────────────────────────────────
    cap = MODALITY_CAPABILITY.get(finding.modality)
    if cap is None:
        return _refuse(finding, spec, EconStatus.ECON_UNSUPPORTED_SV_TYPE,
                       f"no capability declaration for modality "
                       f"{finding.modality}")
    if cap.economic_modeling is CapabilityState.UNSUPPORTED:
        return _refuse(
            finding, spec, EconStatus.ECON_UNSUPPORTED_SV_TYPE,
            f"economic modeling for {finding.modality.value} is UNSUPPORTED: "
            f"{cap.limitation}")

    # ── 2. identity ─────────────────────────────────────────────────────
    # The canonical allowlist: a padded, unrecognized or empty status is
    # refused here, which a denylist of four spellings let through.
    if not identity_permits_value(finding.identity_status):
        st = normalise_identity_status(finding.identity_status) or "unstated"
        return _refuse(
            finding, spec, EconStatus.ECON_IDENTITY_NOT_VERIFIED,
            f"identity is {st}: the biological event "
            f"this would value is not established. Actionability and "
            f"parameters are not consulted, because a variant we have not "
            f"identified has no pathway however attractive the pathway is")

    # ── 3. genomic evidence ─────────────────────────────────────────────
    if not finding.evidence_status.permits_positive_claim:
        return _refuse(
            finding, spec, EconStatus.ECON_EVIDENCE_NOT_ADEQUATE,
            f"sequence evidence state {finding.evidence_status.value!r} does "
            f"not establish the genotype")
    if finding.superseded_by:
        return _refuse(
            finding, spec, EconStatus.ECON_EXCLUDED_BY_POLICY,
            f"superseded by the gene-level state {finding.superseded_by!r}: "
            f"valuing this allele separately would count one condition twice")

    # ── 4. clinical state ───────────────────────────────────────────────
    cs = spec.clinical_state
    if spec.arm is EconArm.INDIVIDUAL_HEALTH:
        if not cs.may_carry_individual_health_value:
            if cs is ClinicalState.SUSCEPTIBILITY_ALLELE:
                return _refuse(
                    finding, spec, EconStatus.ECON_NO_ACTIONABLE_PATHWAY,
                    "susceptibility allele: an association with a disease is "
                    "not a treatment effect, so the disease's cost of illness "
                    "may not be inherited from it")
            if cs in (ClinicalState.RECESSIVE_CARRIER,
                      ClinicalState.X_LINKED_HETEROZYGOUS_FEMALE):
                return _refuse(
                    finding, spec, EconStatus.ECON_NOT_ACTIONABLE,
                    "carrier state: the sequenced person is not the patient, "
                    "so affected-disease individual-health economics do not "
                    "apply")
            return _refuse(
                finding, spec, EconStatus.ECON_NO_FINDING_TO_VALUE,
                f"clinical state {cs.value} supports no individual-health "
                f"pathway")
    elif spec.arm is EconArm.REPRODUCTIVE and not cs.may_carry_reproductive_value:
        return _refuse(finding, spec, EconStatus.ECON_NO_FINDING_TO_VALUE,
                       f"clinical state {cs.value} supports no reproductive "
                       f"pathway")

    # ── 4b. phenotype / laboratory expression ───────────────────────────
    # Placed after clinical state and BEFORE actionability because it
    # resolves what the established genotype is doing today, which is an
    # input to whether action is indicated -- not a substitute for it.
    #
    # This gate never refuses a pathway. A missing ferritin is not evidence
    # against a C282Y homozygote; it is an unanswered question, and the
    # honest result is a conditional value that names the measurement it is
    # waiting on.
    pheno: ResolvedPhenotypeState | None = None
    pheno_realization: ValueRealizationState | None = None
    pheno_reason = ""
    if spec.phenotype_spec is not None:
        pheno = spec.phenotype_spec.resolve(
            context.measurements, sex=context.measurement_sex)
        if spec.requires_expression:
            if pheno.expression is ExpressionState.UNRESOLVED:
                pheno_realization = (
                    ValueRealizationState.CONDITIONAL_ON_PHENOTYPE)
                pheno_reason = (
                    f"biochemical expression unresolved: "
                    f"{pheno.phenotype.reason}. The genotype stands; this is "
                    f"not evidence of absent expression")
            elif pheno.expression is ExpressionState.NOT_EXPRESSING:
                pheno_realization = (
                    ValueRealizationState.CONDITIONAL_ON_PHENOTYPE)
                pheno_reason = (
                    "the named markers are current and in range, so the "
                    "treatment threshold is not met today; the genotype is "
                    "unchanged and surveillance is the indicated pathway")
            elif pheno.expression is ExpressionState.PARTIAL_OR_CONFLICTING:
                pheno_realization = (
                    ValueRealizationState.CONDITIONAL_ON_PHENOTYPE)
                pheno_reason = (
                    f"laboratory evidence is not confirmatory: "
                    f"{pheno.phenotype.reason}")

    # ── 5. actionability ────────────────────────────────────────────────
    act = spec.actionability
    if not act.supports_value:
        if act is Actionability.GUIDELINE_RECOMMENDS_AGAINST:
            return _refuse(
                finding, spec,
                EconStatus.ECON_NOT_ACTIONABLE_AT_THIS_GENOTYPE,
                "a guideline recommends AGAINST intervening on this genotype; "
                "booking a benefit inverts the direction of the evidence")
        if act is Actionability.BELOW_ACTIONABILITY_THRESHOLD:
            return _refuse(
                finding, spec,
                EconStatus.ECON_NOT_ACTIONABLE_AT_THIS_GENOTYPE,
                "the effect size at this genotype does not reach the "
                "threshold at which management guidance changes")
        if act is Actionability.ALREADY_ASCERTAINED:
            return _refuse(
                finding, spec, EconStatus.ECON_NOT_ACTIONABLE,
                "the information is real and not new: another test already "
                "ascertains this, so this result cannot claim the averted "
                "burden")
        if act is Actionability.NO_KNOWN_INTERVENTION:
            return _refuse(finding, spec,
                           EconStatus.ECON_NO_ACTIONABLE_PATHWAY,
                           "no intervention is known to change an outcome at "
                           "this genotype")
        if act is Actionability.CONDITIONAL_ON_CONTEXT:
            pass   # handled by the context gate, which names the trigger or refuses without one
        else:
            return _refuse(finding, spec, EconStatus.ECON_NOT_ACTIONABLE,
                           f"actionability not established ({act.value})")

    # ── 6. pathway ownership ────────────────────────────────────────────
    if (evaluating_route is not PathwayOwner.NONE
            and spec.owner is not PathwayOwner.NONE
            and spec.owner is not evaluating_route):
        return _refuse(
            finding, spec, EconStatus.ECON_DUPLICATE_PATHWAY,
            f"this pathway is owned by the {spec.owner.value!r} route; the "
            f"{evaluating_route.value!r} route may report the finding and "
            f"must not value it a second time")

    # ── 7. context ──────────────────────────────────────────────────────
    req = spec.context_requirement
    if act is Actionability.CONDITIONAL_ON_CONTEXT and req.is_unconditional:
        return _undeclared_trigger(finding, spec)
    realization = (ValueRealizationState.SCENARIO_ONLY if context.is_scenario
                   else ValueRealizationState.CURRENTLY_ACTIONABLE)
    trigger = req.description or ""
    conditional: ConditionalValue | None = None

    if not req.is_unconditional:
        state, why, rstate = _check_context(req, context)
        if state is not Tristate.YES:
            # NOT a refusal to report. The value is real and its trigger is
            # not live, so the payoff is returned separately from an expected
            # value that may not exist.
            conditional = ConditionalValue(
                trigger=why,
                value_if_triggered=_value_if_triggered(spec),
                qalys_if_triggered=_qalys_if_triggered(spec),
                trigger_probability=spec.trigger_probability,
                trigger_probability_source=spec.trigger_probability_source)
            return _refuse(
                finding, spec, EconStatus.ECON_CONDITIONAL,
                f"conditional on {why}: the genotype is actionable and the "
                f"trigger is not established, so the payoff is reported "
                f"without being booked as present value",
                realization=rstate,
                mechanism_status=MechanismStatus.MODELED
                if conditional.probability_supported
                else MechanismStatus.MISSING_PARAMETER,
                conditional=conditional, trigger=why)
        # A satisfied trigger in a HYPOTHETICAL context is a scenario, not a
        # live circumstance. SCENARIO_ONLY is not bookable, so the arithmetic
        # still runs and the figure still reports -- it simply cannot be added
        # to a present-value total.
        if context.is_scenario:
            realization = ValueRealizationState.SCENARIO_ONLY
        trigger = why

    # Phenotype conditionality is applied HERE, after the context gate, so a
    # laboratory result can never satisfy a medication requirement: a
    # thiopurine pathway with a confirmatory CBC and no thiopurine exposure
    # has already returned CONDITIONAL_ON_MEDICATION above.
    if pheno_realization is not None:
        conditional = ConditionalValue(
            trigger=pheno_reason,
            value_if_triggered=_value_if_triggered(spec),
            qalys_if_triggered=_qalys_if_triggered(spec),
            trigger_probability=spec.trigger_probability,
            trigger_probability_source=spec.trigger_probability_source)
        return _refuse(
            finding, spec, EconStatus.ECON_CONDITIONAL, pheno_reason,
            realization=(ValueRealizationState.SCENARIO_ONLY
                         if context.is_scenario else pheno_realization),
            mechanism_status=MechanismStatus.MODELED
            if conditional.probability_supported
            else MechanismStatus.MISSING_PARAMETER,
            conditional=conditional, trigger=pheno_reason)

    # ── 8. parameter applicability ──────────────────────────────────────
    fit = spec.parameter_fit
    if not fit.supports_value_alone:
        if fit in (ParameterFit.DISEASE_POPULATION_PROXY,
                   ParameterFit.GENERIC_PROXY) and not spec.methodology_authorized:
            which = ("measured in people who already have the disease"
                     if fit is ParameterFit.DISEASE_POPULATION_PROXY
                     else "a generic constant carrying none of this "
                          "variant's biology")
            return _refuse(
                finding, spec, EconStatus.ECON_NEEDS_STATE_SPECIFIC_PATHWAY,
                f"the only available parameter is {which}; valuing this "
                f"genotype from it skips penetrance, uptake and intervention "
                f"effect in one step, and no methodology authorization was "
                f"given", realization=realization, trigger=trigger)
        if fit in (ParameterFit.MISSING, ParameterFit.NOT_APPLICABLE):
            return _refuse(
                finding, spec, EconStatus.ECON_MISSING_PARAMETER,
                "actionable and unmodeled: no applicable economic parameter "
                "exists for this state", realization=realization,
                trigger=trigger)

    # ── 9. duplicate benefit ────────────────────────────────────────────
    key = (spec.economic_benefit_id, spec.arm.value,
           spec.mechanism.beneficiary)
    if key in already_claimed:
        return _refuse(
            finding, spec, EconStatus.ECON_DUPLICATE_PATHWAY,
            f"the benefit {spec.economic_benefit_id!r} is already claimed in "
            f"this analysis for arm {spec.arm.value!r} and beneficiary "
            f"{spec.mechanism.beneficiary!r}; two genomic findings may "
            f"support one benefit and must not create two",
            realization=realization, trigger=trigger)

    # ── 10. arithmetic, via the one implementation ──────────────────────
    pw = EconPathway(
        finding_id=finding.finding_id,
        identity_status=finding.identity_status,
        source_variant_class=_MODALITY_TO_SOURCE_CLASS.get(
            finding.modality, SourceVariantClass.UNKNOWN),
        source_callset=finding.provenance.source_callset,
        clinical_pathway_id=spec.clinical_pathway_id,
        arm=spec.arm, disease=spec.disease,
        intervention=spec.intervention, comparator=spec.comparator,
        target_population=spec.target_population,
        baseline_event_probability=spec.baseline_event_probability,
        relative_effect=spec.relative_effect,
        uptake=spec.uptake, adherence=spec.adherence,
        cost_intervention=(None if spec.cost_intervention is None
                           else Money(spec.cost_intervention,
                                      base_year=spec.base_year)),
        cost_comparator=(None if spec.cost_comparator is None
                         else Money(spec.cost_comparator,
                                    base_year=spec.base_year)),
        qaly_intervention=spec.qaly_intervention,
        qaly_comparator=spec.qaly_comparator,
        source_ids=spec.source_ids, assumptions=spec.assumptions)
    computed = compute(pw)

    cap_d = cap.detection.value
    return EconResolution(
        finding_id=finding.finding_id,
        eligibility_status=computed.status,
        exclusion_reason=computed.exclusion_reason,
        clinical_pathway_id=spec.clinical_pathway_id,
        economic_benefit_id=spec.economic_benefit_id,
        analysis_arm=spec.arm.value,
        beneficiary=spec.mechanism.beneficiary,
        value_mechanism=spec.mechanism, realization=realization,
        mechanism_status=(MechanismStatus.MODELED
                          if computed.status is EconStatus.ECON_MODELED
                          else MechanismStatus.MISSING_PARAMETER),
        parameter_set=spec.parameter_set, parameter_fit=spec.parameter_fit,
        modality=finding.modality, identity_status=finding.identity_status,
        evidence_status=finding.evidence_status.value,
        capability_detection=cap_d,
        clinically_actionable=spec.actionability.is_clinically_actionable,
        context_trigger=trigger, pathway=computed,
        source_route=finding.provenance.curated_source)


def _undeclared_trigger(finding: ResolvedGenomicFinding,
                        spec: PathwaySpec) -> EconResolution:
    """Context-conditional actionability on a spec that declares no trigger.

    `Actionability.CONDITIONAL_ON_CONTEXT` is real and not unconditional
    present value, and `EconEligibility` calls it ECON_CONDITIONAL. With no
    `ContextRequirement` there is no trigger to test, so nothing is booked
    and no payoff is reported: a payoff is stated for a named circumstance,
    and a trigger probability, sourced or not, cannot belong to a trigger
    nobody named, so the mechanism is not MODELED either.
    """
    why = "a clinical context this pathway does not declare"
    return _refuse(
        finding, spec, EconStatus.ECON_CONDITIONAL,
        f"conditional on {why}: with no trigger to test, nothing is booked "
        f"as present value and no payoff is reported",
        mechanism_status=MechanismStatus.MISSING_PARAMETER,
        conditional=ConditionalValue(trigger=why), trigger=why)


def _value_if_triggered(spec: PathwaySpec) -> float | None:
    """The payoff, computed the same way as a realized one.

    Deliberately reuses the same incremental convention rather than a
    shortcut: a conditional payoff and a realized payoff must be the same
    number, differing only in whether the trigger holds.
    """
    if spec.cost_intervention is None or spec.cost_comparator is None:
        return None
    if spec.qaly_intervention is None or spec.qaly_comparator is None:
        return None
    from econ.pathways.pathway import (DEFAULT_WTP_PER_QALY, incremental_cost,
                              incremental_qaly, net_monetary_benefit)
    ic = incremental_cost(spec.cost_intervention, spec.cost_comparator)
    iq = incremental_qaly(spec.qaly_intervention, spec.qaly_comparator)
    return net_monetary_benefit(iq, ic, DEFAULT_WTP_PER_QALY)


def _qalys_if_triggered(spec: PathwaySpec) -> float | None:
    if spec.qaly_intervention is None or spec.qaly_comparator is None:
        return None
    from econ.pathways.pathway import incremental_qaly
    return incremental_qaly(spec.qaly_intervention, spec.qaly_comparator)


def _check_context(req: ContextRequirement,
                   ctx: ClinicalUseContext
                   ) -> tuple[Tristate, str, ValueRealizationState]:
    """Whether the pathway's trigger holds, and what to call it if not."""
    if req.medication:
        # THREE DIFFERENT FACTS, previously one string. `drug_in_play`
        # already returns YES / NO / UNKNOWN, and this function discarded the
        # distinction one line later: an unrecorded drug, a drug positively
        # recorded as never taken, and a drug taken years ago all emitted the
        # identical reason `"<drug> exposure"`. Only the middle one supports
        # a negative conclusion, and only the third explains a past adverse
        # event, so collapsing them loses the two facts a reader could act on.
        state = ctx.drug_in_play(req.medication)
        if state is Tristate.YES:
            why = f"{req.medication} is in play"
        elif state is Tristate.NO:
            m = ctx.medication(req.medication)
            why = (f"{req.medication} was taken in the past and is not in "
                   f"play now — historical exposure, not a live decision"
                   if m is not None and m.past.is_yes else
                   f"{req.medication} is positively recorded as not in play")
        else:
            why = _unsettled_exposure(req.medication, ctx.medication(req.medication))
        return (state, why,
                ValueRealizationState.CONDITIONAL_ON_MEDICATION)
    if req.diagnosis:
        yes = ctx.has_diagnosis(req.diagnosis)
        return (Tristate.YES if yes else Tristate.UNKNOWN,
                f"a diagnosis of {req.diagnosis}",
                ValueRealizationState.CONDITIONAL_ON_DIAGNOSIS)
    if req.requires_symptomatic:
        return (ctx.symptomatic, "the person being symptomatic",
                ValueRealizationState.CONDITIONAL_ON_DIAGNOSIS)
    if req.requires_family_planning:
        return (ctx.family_planning, "active family planning",
                ValueRealizationState.CONDITIONAL_ON_FAMILY_PLANNING)
    if req.requires_surgery_planned:
        return (ctx.surgery_planned, "a planned procedure",
                ValueRealizationState.CONDITIONAL_ON_FUTURE_EVENT)
    if req.requires_screening_eligible:
        return (ctx.screening_eligible, "screening eligibility",
                ValueRealizationState.CONDITIONAL_ON_FUTURE_EVENT)
    return (Tristate.YES, req.description or "no requirement",
            ValueRealizationState.CURRENTLY_ACTIONABLE)


def _unsettled_exposure(drug: str, m: MedicationExposure | None) -> str:
    """Why a medication trigger is unknown, saying what is on record.

    A recorded past exposure is not "no exposure is recorded": it can explain
    a past adverse event, and only whether the drug is in play now is open.
    """
    if m is None:
        return (f"no {drug} exposure is recorded — "
                f"unrecorded, which is not the same as absent")
    if m.past.is_yes:
        return (f"{drug} was taken in the past; whether it is in play now is "
                f"not recorded, which is not the same as absent")
    return (f"{drug} is on record without saying whether it is in play now, "
            f"which is not the same as absent")


def resolve_all(pairs: list[tuple[ResolvedGenomicFinding, PathwaySpec]], *,
                context: ClinicalUseContext = EMPTY_CONTEXT,
                evaluating_route: PathwayOwner | None = None
                ) -> list[EconResolution]:
    """Resolve a whole analysis, threading the duplicate-benefit set.

    Ordered so the strongest identity is offered a benefit first; otherwise
    which of two routes wins would depend on input order.

    `evaluating_route=None` evaluates every pathway from ITS OWN declared
    owner. That is what a whole-genome sweep wants, and it exists because the
    alternative was worse: the coverage frontier used to call this once for
    the PGx route and again for the carrier route, appending the results. HFE
    therefore appeared twice -- rejected on ownership by the first pass,
    valued by the second -- which inflated every count it landed in and, more
    quietly, gave the two passes SEPARATE claim sets, so a benefit shared
    across two owning routes could have been booked twice.

    Pass an explicit route to ask the narrower question "may THIS route claim
    this?", which is what the ownership gate is for.
    """
    from econ.pathways.cross_modal import _IDENTITY_RANK
    ordered = sorted(
        pairs,
        key=lambda p: _IDENTITY_RANK.get(p[0].identity_status.lower(), 9))
    claimed: set = set()
    out: list[EconResolution] = []
    for finding, spec in ordered:
        route = spec.owner if evaluating_route is None else evaluating_route
        r = resolve_economic_pathway(finding, spec, context=context,
                                     evaluating_route=route,
                                     already_claimed=frozenset(claimed))
        if r.claims_benefit:
            claimed.add((spec.economic_benefit_id, spec.arm.value,
                         spec.mechanism.beneficiary))
        out.append(r)
    return out


def _sum_over_distinct_benefits(rows, amount) -> tuple[float, int]:
    """Sum an amount ONCE per economic benefit id, not once per row.

    TPMT and NUDT15 are two genomic routes to ONE thiopurine dosing decision
    and they share `benefit:pgx:thiopurines_...`. Summing per row therefore
    reported that decision's payoff twice -- $15,725 became $31,450 in a
    genome carrying both -- which is precisely the double-count the shared
    benefit id exists to prevent.

    `EconResolution.claims_benefit` already guards this for present value,
    but it requires a non-None `nmb`, and a CONDITIONAL row has none by
    definition. So the claim set in `resolve_all` never saw conditional rows
    and the leak sat in the conditional and scenario totals.

    Returns the deduplicated sum and the number of rows collapsed into it.
    Where two routes disagree on the amount the larger is kept: the decision
    is worth what the best-supported route says it is worth, and silently
    averaging two estimates of one quantity would invent a third.

    NO FLOOR AT ZERO. This compared each amount with a default of 0.0, so a
    benefit whose only route carried a NEGATIVE amount -- clopidogrel since
    2026-10-14, once the drug-cost difference of switching is counted --
    entered the total as 0.0: a fake zero, and only ever in one direction.
    """
    best: dict[str, float] = {}
    seen = 0
    for r in rows:
        value = amount(r)
        if value is None:
            continue
        seen += 1
        key = r.economic_benefit_id or f"__row__{id(r)}"
        best[key] = (float(value) if key not in best
                     else max(best[key], float(value)))
    return sum(best.values()), max(0, seen - len(best))


def total_present_value(resolutions: list[EconResolution]) -> dict:
    """The only sanctioned total. Adds nothing that is not present value.

    Conditional and unmodeled figures are counted and reported, never summed
    into the headline -- a conditional payoff has no probability attached and
    an unmodeled state has no figure at all. The genome's incremental share is
    a share of the present value, so its sum and its resolved count read the
    present-value rows only: a SCENARIO_ONLY row adds no present or management
    value and so adds none of the genome's share. The unresolved count still
    reads every row, so a share nobody could resolve stays visible.
    """
    pv = [r for r in resolutions if r.carries_present_value]
    by_arm: dict[str, float] = {}
    for r in pv:
        by_arm[r.analysis_arm] = by_arm.get(r.analysis_arm, 0.0) + (r.nmb or 0)
    conditional = [r for r in resolutions
                   if r.eligibility_status is EconStatus.ECON_CONDITIONAL]
    scenario = [r for r in resolutions
                if r.realization is ValueRealizationState.SCENARIO_ONLY]

    cond_payoff, cond_collapsed = _sum_over_distinct_benefits(
        [r for r in conditional if r.conditional],
        lambda r: r.conditional.value_if_triggered)
    cond_expected, _ = _sum_over_distinct_benefits(
        [r for r in conditional
         if r.conditional and r.conditional.probability_supported],
        lambda r: r.conditional.expected_value)
    scen_nmb, scen_collapsed = _sum_over_distinct_benefits(
        scenario, lambda r: r.nmb)
    return {
        "present_value_nmb": sum(r.nmb or 0.0 for r in pv),
        "present_value_by_arm": by_arm,
        "n_present_value": len(pv),
        "n_conditional": len(conditional),
        "conditional_value_if_triggered": cond_payoff,
        "conditional_expected_value": cond_expected,
        "n_conditional_benefits": len({r.economic_benefit_id
                                       for r in conditional}),
        "n_conditional_routes_collapsed": cond_collapsed,
        "n_conditional_without_trigger_probability": sum(
            1 for r in conditional
            if r.conditional and not r.conditional.probability_supported),
        # TOTAL MANAGEMENT VALUE and INCREMENTAL GENOMIC VALUE, under
        # separate keys, never summed together. A single figure containing
        # both would answer neither question: the first is what appropriate
        # care is worth however it was discovered, the second is what
        # sequencing added over the route that would have happened anyway.
        "total_management_nmb": round(
            sum(r.total_pathway_nmb or 0.0 for r in pv), 2),
        "genomic_incremental_nmb": (
            round(sum(r.genomic_incremental_nmb for r in pv
                      if r.genomic_incremental_nmb is not None), 2)
            if any(r.genomic_incremental_nmb is not None
                   for r in pv) else None),
        "n_incremental_resolved": sum(
            1 for r in pv if r.genomic_incremental_nmb is not None),
        "n_incremental_unresolved": sum(
            1 for r in resolutions
            if r.attribution is not None
            and r.genomic_incremental_nmb is None),
        "n_phenotype_conditional": sum(
            1 for r in resolutions if r.realization is
            ValueRealizationState.CONDITIONAL_ON_PHENOTYPE),
        "scenario_only_nmb": scen_nmb,
        "n_scenario_routes_collapsed": scen_collapsed,
        "n_scenario_only": sum(1 for r in scenario if r.nmb is not None),
        "n_duplicate_suppressed": sum(
            1 for r in resolutions
            if r.eligibility_status is EconStatus.ECON_DUPLICATE_PATHWAY),
        "n_identity_blocked": sum(
            1 for r in resolutions
            if r.eligibility_status is EconStatus.ECON_IDENTITY_NOT_VERIFIED),
        "n_parameter_blocked": sum(
            1 for r in resolutions
            if r.eligibility_status in (
                EconStatus.ECON_MISSING_PARAMETER,
                EconStatus.ECON_NEEDS_STATE_SPECIFIC_PATHWAY)),
        "note": ("conditional figures are payoffs, not expected values; they "
                 "are excluded from present value because a payoff without a "
                 "sourced trigger probability is not an expectation"),
    }
