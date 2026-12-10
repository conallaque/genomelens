# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The economic gateway's gate order, its refusals, and its one sanctioned total.

`econ/qualification/gateway.py` decides, once and in one order, whether a
genomic finding may book dollars: capability, identity, genomic evidence,
clinical state, actionability, ownership, context, parameter fit, duplicate
benefit, then arithmetic. A failing gate returns its own reason first. These
tests hold that order and each gate's reason, the context gate's rule that an
unmet trigger yields a reported payoff rather than present value, and the
rules of `total_present_value`: present value only, one payoff per benefit,
no floor at zero, and management value kept apart from the genome's share.
Synthetic findings, specs and contexts only.
"""
from __future__ import annotations

import dataclasses
from datetime import date

import pytest

from core.capabilities import CapabilityState
from core.capability_matrix import MODALITY_CAPABILITY
from core.clinical_measurement import measurement_set_from_labs
from core.clinical_state import Actionability, ClinicalState, ParameterFit, PathwayOwner
from core.genome_phenotype import PathwayPhenotypeSpec
from core.genomic_finding import EvidenceStatus, Modality, Provenance, ResolvedGenomicFinding
from core.phenotype_evidence import PhenotypeRequirement
from core.use_context import ClinicalUseContext, MedicationExposure, Tristate
from econ.methods.incremental_information import IncrementalInformationRole
from econ.pathways.pathway import EconArm, EconEligibility, EconStatus, identity_permits_value
from econ.qualification.gateway import (
    ContextRequirement,
    PathwaySpec,
    resolve_all,
    resolve_economic_pathway,
    total_present_value,
)
from econ.qualification.value_mechanism import (
    MechanismStatus,
    ValueMechanism,
    ValueRealizationState,
)

DRUG = "synthdrug"
UNSUPPORTED_MODALITIES = sorted(
    (m for m, cap in MODALITY_CAPABILITY.items()
     if cap.economic_modeling is CapabilityState.UNSUPPORTED),
    key=lambda m: m.value)


def _finding(identity: str = "identity_verified", *,
             modality: Modality = Modality.SMALL_VARIANT,
             evidence: EvidenceStatus = EvidenceStatus.POSITIVE,
             superseded_by: str = "", finding_id: str = "synthetic:finding"
             ) -> ResolvedGenomicFinding:
    return ResolvedGenomicFinding(
        finding_id, modality, gene="SYNTH", identity_status=identity,
        evidence_status=evidence, superseded_by=superseded_by,
        provenance=Provenance(curated_source="synthetic:test"))


def _spec(**changes) -> PathwaySpec:
    """A pathway every gate passes: complete, state-specific, unconditional."""
    base = PathwaySpec(
        clinical_pathway_id="pathway:synthetic", economic_benefit_id="benefit:synthetic",
        clinical_state=ClinicalState.DOMINANT_PATHOGENIC_HET,
        actionability=Actionability.GUIDELINE_INDICATED,
        parameter_fit=ParameterFit.STATE_SPECIFIC,
        cost_intervention=1_200.0, cost_comparator=200.0,
        qaly_intervention=10.10, qaly_comparator=10.0)
    return dataclasses.replace(base, **changes)


def _drug_spec(**changes) -> PathwaySpec:
    """A pharmacogenomic pathway whose value is live only with the drug in play."""
    return _spec(clinical_state=ClinicalState.PGX,
                 context_requirement=ContextRequirement(medication=DRUG), **changes)


def _pgx(identity: str = "identity_verified", **kw) -> ResolvedGenomicFinding:
    return _finding(identity, modality=Modality.PGX_HAPLOTYPE, **kw)


def _on_drug(**exposure) -> ClinicalUseContext:
    return ClinicalUseContext(medications=(MedicationExposure(DRUG, **exposure),))


def test_the_synthetic_pathway_passes_every_gate() -> None:
    """Guards the refusals below: each changes one thing, so the refusal is
    that gate's, not an accident of the fixture."""
    r = resolve_economic_pathway(_finding(), _spec())
    assert r.eligibility_status is EconStatus.ECON_MODELED
    assert r.carries_present_value and r.present_value_nmb == r.nmb
    live = resolve_economic_pathway(_pgx(), _drug_spec(),
                                    context=_on_drug(current=Tristate.YES))
    assert live.eligibility_status is EconStatus.ECON_MODELED
    assert live.carries_present_value


# ── 1-3. capability, identity, genomic evidence ───────────────────────────

def test_a_modality_with_no_capability_declaration_is_refused(monkeypatch) -> None:
    monkeypatch.delitem(MODALITY_CAPABILITY, Modality.SMALL_VARIANT)
    r = resolve_economic_pathway(_finding(), _spec())
    assert r.eligibility_status is EconStatus.ECON_UNSUPPORTED_SV_TYPE
    assert "no capability declaration" in r.exclusion_reason
    assert r.pathway is None and not r.carries_present_value


@pytest.mark.parametrize("modality", UNSUPPORTED_MODALITIES, ids=lambda m: m.value)
def test_an_unsupported_modality_is_refused_before_its_identity_is_read(modality) -> None:
    r = resolve_economic_pathway(
        _finding("identity_conflict", modality=modality,
                 evidence=EvidenceStatus.LOW_DEPTH), _spec())
    assert r.eligibility_status is EconStatus.ECON_UNSUPPORTED_SV_TYPE
    assert "UNSUPPORTED" in r.exclusion_reason
    assert r.pathway is None


@pytest.mark.parametrize("status", ["identity_partial", "identity_unknown",
                                    "identity_conflict", "identity_retired",
                                    "IDENTITY_CONFLICT"])
def test_a_denied_identity_is_refused_before_actionability_and_context(status) -> None:
    """On a pathway whose drug is not recorded, a denied identity is refused
    at the identity gate, so no conditional payoff is reported for it."""
    r = resolve_economic_pathway(_pgx(status), _drug_spec())
    assert r.eligibility_status is EconStatus.ECON_IDENTITY_NOT_VERIFIED
    assert r.conditional is None and r.pathway is None
    assert total_present_value([r])["conditional_value_if_triggered"] == 0


#: Spellings the canonical identity rule refuses and a denylist of the four
#: refused statuses (lowered, not stripped) let through: padded, unrecognized
#: and empty.
_LEAKING_IDENTITY = ["identity_conflict ", " identity_conflict", "identity_unverified", ""]


@pytest.mark.parametrize("status", _LEAKING_IDENTITY)
def test_the_canonical_identity_rule_refuses_these_spellings(status) -> None:
    assert identity_permits_value(status) is False


@pytest.mark.parametrize("status", _LEAKING_IDENTITY)
def test_a_padded_or_unrecognized_identity_is_refused_at_the_identity_gate(status) -> None:
    """The gateway's identity gate is the canonical allowlist, so these never
    reach the context gate or report a conditional payoff."""
    r = resolve_economic_pathway(_pgx(status), _drug_spec())
    assert r.eligibility_status is EconStatus.ECON_IDENTITY_NOT_VERIFIED
    assert r.conditional is None
    assert total_present_value([r])["conditional_value_if_triggered"] == 0


def test_an_identity_refusal_names_the_normalized_status() -> None:
    padded = resolve_economic_pathway(_pgx(" identity_conflict "), _drug_spec())
    assert padded.exclusion_reason.startswith("identity is identity_conflict:")
    empty = resolve_economic_pathway(_pgx(""), _drug_spec())
    assert empty.exclusion_reason.startswith("identity is unstated:")


def test_identity_is_judged_before_sequence_evidence() -> None:
    r = resolve_economic_pathway(
        _finding("identity_conflict", evidence=EvidenceStatus.LOW_DEPTH), _spec())
    assert r.eligibility_status is EconStatus.ECON_IDENTITY_NOT_VERIFIED


@pytest.mark.parametrize("evidence", [e for e in EvidenceStatus
                                      if e is not EvidenceStatus.POSITIVE],
                         ids=lambda e: e.value)
def test_evidence_that_does_not_establish_the_genotype_is_refused(evidence) -> None:
    """Only a positive observation supports a positive claim; an
    adequate-depth reference call is a negative, not a finding to value."""
    r = resolve_economic_pathway(_finding(evidence=evidence), _spec())
    assert r.eligibility_status is EconStatus.ECON_EVIDENCE_NOT_ADEQUATE
    assert evidence.value in r.exclusion_reason
    assert r.pathway is None


def test_an_allele_superseded_by_a_gene_level_state_is_not_valued_again() -> None:
    r = resolve_economic_pathway(_finding(superseded_by="compound:SYNTH:biallelic"),
                                 _spec())
    assert r.eligibility_status is EconStatus.ECON_EXCLUDED_BY_POLICY
    assert "compound:SYNTH:biallelic" in r.exclusion_reason
    assert r.pathway is None


# ── 4. clinical state ─────────────────────────────────────────────────────

@pytest.mark.parametrize("state", [s for s in ClinicalState
                                   if not s.may_carry_individual_health_value],
                         ids=lambda s: s.value)
def test_a_state_without_individual_health_value_is_refused_for_its_reason(state) -> None:
    r = resolve_economic_pathway(_finding(), _spec(clinical_state=state))
    if state is ClinicalState.SUSCEPTIBILITY_ALLELE:
        assert r.eligibility_status is EconStatus.ECON_NO_ACTIONABLE_PATHWAY
        assert "not a treatment effect" in r.exclusion_reason
    elif state is ClinicalState.RECESSIVE_CARRIER:
        assert r.eligibility_status is EconStatus.ECON_NOT_ACTIONABLE
        assert "not the patient" in r.exclusion_reason
    else:
        assert r.eligibility_status is EconStatus.ECON_NO_FINDING_TO_VALUE
    assert r.pathway is None


def test_an_x_linked_heterozygous_female_is_not_refused_as_a_carrier() -> None:
    """Skewed X-inactivation makes her state variably expressed, so the
    carrier refusal does not apply to her."""
    r = resolve_economic_pathway(
        _finding(), _spec(clinical_state=ClinicalState.X_LINKED_HETEROZYGOUS_FEMALE))
    assert r.eligibility_status is EconStatus.ECON_MODELED


def test_the_reproductive_arm_takes_a_carrier_and_refuses_a_dominant_state() -> None:
    repro = dict(arm=EconArm.REPRODUCTIVE, mechanism=ValueMechanism.REPRODUCTIVE)
    carrier = resolve_economic_pathway(
        _finding(), _spec(clinical_state=ClinicalState.RECESSIVE_CARRIER, **repro))
    assert carrier.eligibility_status is EconStatus.ECON_MODELED
    assert carrier.beneficiary == "prospective_child"
    dominant = resolve_economic_pathway(
        _finding(), _spec(clinical_state=ClinicalState.DOMINANT_PATHOGENIC_HET, **repro))
    assert dominant.eligibility_status is EconStatus.ECON_NO_FINDING_TO_VALUE
    assert "reproductive" in dominant.exclusion_reason


# ── 5. actionability ──────────────────────────────────────────────────────

@pytest.mark.parametrize("act,status,why", [
    (Actionability.GUIDELINE_RECOMMENDS_AGAINST,
     EconStatus.ECON_NOT_ACTIONABLE_AT_THIS_GENOTYPE, "inverts the direction"),
    (Actionability.BELOW_ACTIONABILITY_THRESHOLD,
     EconStatus.ECON_NOT_ACTIONABLE_AT_THIS_GENOTYPE, "does not reach the threshold"),
    (Actionability.ALREADY_ASCERTAINED, EconStatus.ECON_NOT_ACTIONABLE, "not new"),
    (Actionability.NO_KNOWN_INTERVENTION, EconStatus.ECON_NO_ACTIONABLE_PATHWAY,
     "no intervention is known"),
    (Actionability.NOT_ASSESSED, EconStatus.ECON_NOT_ACTIONABLE,
     "actionability not established"),
], ids=lambda v: getattr(v, "value", None))
def test_actionability_that_supports_no_value_is_refused_for_its_reason(act, status,
                                                                         why) -> None:
    r = resolve_economic_pathway(_finding(), _spec(actionability=act))
    assert r.eligibility_status is status
    assert why in r.exclusion_reason
    assert r.pathway is None and not r.carries_present_value


def test_an_already_ascertained_finding_is_refused_yet_stays_clinically_actionable() -> None:
    """Owned or ascertained elsewhere is not unactionable: the flag keeps the
    finding out of the false-negative inventory's 'nothing to do' column."""
    seen = resolve_economic_pathway(
        _finding(), _spec(actionability=Actionability.ALREADY_ASCERTAINED))
    against = resolve_economic_pathway(
        _finding(), _spec(actionability=Actionability.GUIDELINE_RECOMMENDS_AGAINST))
    assert seen.clinically_actionable is True
    assert against.clinically_actionable is False


def test_a_context_conditional_finding_with_a_declared_trigger_is_conditional() -> None:
    r = resolve_economic_pathway(
        _pgx(), _drug_spec(actionability=Actionability.CONDITIONAL_ON_CONTEXT))
    assert r.eligibility_status is EconStatus.ECON_CONDITIONAL
    assert r.realization is ValueRealizationState.CONDITIONAL_ON_MEDICATION
    assert not r.carries_present_value


def test_the_retained_eligibility_surface_calls_context_conditional_value_conditional(
) -> None:
    e = EconEligibility("synthetic", identity_status="identity_verified",
                        clinical_state=ClinicalState.PGX,
                        actionability=Actionability.CONDITIONAL_ON_CONTEXT,
                        parameter_fit=ParameterFit.GENOTYPE_SPECIFIC)
    assert e.status is EconStatus.ECON_CONDITIONAL


def test_a_context_conditional_finding_with_no_declared_trigger_is_not_present_value(
) -> None:
    """CONDITIONAL_ON_CONTEXT is 'real, and not unconditional present value',
    and EconEligibility calls it ECON_CONDITIONAL; a spec that declares no
    ContextRequirement gives the context gate nothing to test, so the
    arithmetic does not run."""
    r = resolve_economic_pathway(
        _pgx(), _spec(clinical_state=ClinicalState.PGX,
                      actionability=Actionability.CONDITIONAL_ON_CONTEXT))
    assert not r.carries_present_value
    assert total_present_value([r])["present_value_nmb"] == 0


@pytest.mark.parametrize("fit", [ParameterFit.STATE_SPECIFIC, ParameterFit.GENERIC_PROXY,
                                 ParameterFit.MISSING], ids=lambda f: f.value)
def test_an_undeclared_trigger_reports_no_payoff_even_with_a_sourced_probability(fit) -> None:
    """A payoff is stated for a named circumstance; with none named there is
    no payoff to report, and a sourced probability cannot make a mechanism
    for an unnamed trigger MODELED."""
    r = resolve_economic_pathway(_pgx(), _spec(
        clinical_state=ClinicalState.PGX, parameter_fit=fit,
        actionability=Actionability.CONDITIONAL_ON_CONTEXT,
        trigger_probability=0.4, trigger_probability_source="synthetic:declared"))
    assert r.eligibility_status is EconStatus.ECON_CONDITIONAL
    assert r.pathway is None and r.nmb is None
    assert not r.realization.bookable_as_present_value
    assert r.mechanism_status is MechanismStatus.MISSING_PARAMETER
    assert r.conditional.value_if_triggered is None
    assert r.conditional.expected_value is None
    assert "does not declare" in r.context_trigger
    t = total_present_value([r])
    assert t["present_value_nmb"] == 0 and t["conditional_value_if_triggered"] == 0
    assert t["conditional_expected_value"] == 0 and t["n_conditional"] == 1


# ── 6. ownership ──────────────────────────────────────────────────────────

def test_a_route_may_not_value_a_pathway_another_route_owns() -> None:
    owned = _spec(owner=PathwayOwner.PGX)
    other = resolve_economic_pathway(_finding(), owned,
                                     evaluating_route=PathwayOwner.CARRIER)
    assert other.eligibility_status is EconStatus.ECON_DUPLICATE_PATHWAY
    assert "'pgx'" in other.exclusion_reason and "'carrier'" in other.exclusion_reason
    assert resolve_economic_pathway(_finding(), owned, evaluating_route=PathwayOwner.PGX
                                    ).eligibility_status is EconStatus.ECON_MODELED
    assert resolve_economic_pathway(_finding(), owned
                                    ).eligibility_status is EconStatus.ECON_MODELED


# ── 7. context ────────────────────────────────────────────────────────────

_TRIGGERS = [
    (ContextRequirement(diagnosis="atrial fibrillation"),
     ClinicalUseContext(diagnoses=("Atrial fibrillation, paroxysmal",)),
     ValueRealizationState.CONDITIONAL_ON_DIAGNOSIS, "a diagnosis of atrial fibrillation"),
    (ContextRequirement(requires_symptomatic=True),
     ClinicalUseContext(symptomatic=Tristate.YES),
     ValueRealizationState.CONDITIONAL_ON_DIAGNOSIS, "symptomatic"),
    (ContextRequirement(requires_family_planning=True),
     ClinicalUseContext(family_planning=Tristate.YES),
     ValueRealizationState.CONDITIONAL_ON_FAMILY_PLANNING, "family planning"),
    (ContextRequirement(requires_surgery_planned=True),
     ClinicalUseContext(surgery_planned=Tristate.YES),
     ValueRealizationState.CONDITIONAL_ON_FUTURE_EVENT, "planned procedure"),
    (ContextRequirement(requires_screening_eligible=True),
     ClinicalUseContext(screening_eligible=Tristate.YES),
     ValueRealizationState.CONDITIONAL_ON_FUTURE_EVENT, "screening eligibility"),
]
_TRIGGER_IDS = ["diagnosis", "symptomatic", "family_planning", "surgery", "screening"]


@pytest.mark.parametrize("req,live,waits_on,named", _TRIGGERS, ids=_TRIGGER_IDS)
def test_an_unmet_trigger_reports_its_payoff_without_booking_it(req, live, waits_on,
                                                                named) -> None:
    r = resolve_economic_pathway(_finding(), _spec(context_requirement=req))
    assert r.eligibility_status is EconStatus.ECON_CONDITIONAL
    assert r.realization is waits_on
    assert named in r.context_trigger
    assert r.conditional is not None and r.conditional.value_if_triggered is not None
    assert not r.carries_present_value and r.present_value_nmb is None


@pytest.mark.parametrize("req,live,waits_on,named", _TRIGGERS, ids=_TRIGGER_IDS)
def test_a_live_trigger_books_present_value_and_names_the_trigger(req, live, waits_on,
                                                                  named) -> None:
    r = resolve_economic_pathway(_finding(), _spec(context_requirement=req), context=live)
    assert r.eligibility_status is EconStatus.ECON_MODELED
    assert r.realization is ValueRealizationState.CURRENTLY_ACTIONABLE
    assert named in r.context_trigger
    assert r.carries_present_value


def test_a_conditional_payoff_equals_what_the_live_trigger_books() -> None:
    """A conditional payoff and a realized payoff are one number, differing
    only in whether the trigger holds."""
    cond = resolve_economic_pathway(_pgx(), _drug_spec())
    live = resolve_economic_pathway(_pgx(), _drug_spec(),
                                    context=_on_drug(contemplated=Tristate.YES))
    assert cond.conditional.value_if_triggered == pytest.approx(live.nmb)
    assert cond.conditional.qalys_if_triggered == pytest.approx(10.10 - 10.0)


def test_a_conditional_payoff_needs_both_costs_and_both_qalys() -> None:
    no_cost = resolve_economic_pathway(_pgx(), _drug_spec(cost_comparator=None))
    assert no_cost.conditional.value_if_triggered is None, "an unknown cost is not zero"
    assert no_cost.conditional.qalys_if_triggered == pytest.approx(0.10)
    no_qaly = resolve_economic_pathway(_pgx(), _drug_spec(qaly_comparator=None))
    assert no_qaly.conditional.value_if_triggered is None
    assert no_qaly.conditional.qalys_if_triggered is None


def test_only_a_sourced_trigger_probability_makes_the_conditional_mechanism_modeled(
) -> None:
    sourced = resolve_economic_pathway(_pgx(), _drug_spec(
        trigger_probability=0.3, trigger_probability_source="synthetic:declared"))
    assert sourced.mechanism_status is MechanismStatus.MODELED
    assert sourced.conditional.expected_value == pytest.approx(
        0.3 * sourced.conditional.value_if_triggered)
    bare = resolve_economic_pathway(_pgx(), _drug_spec(trigger_probability=0.3))
    assert bare.mechanism_status is MechanismStatus.MISSING_PARAMETER
    assert bare.conditional.expected_value is None


def test_unrecorded_never_taken_and_taken_in_the_past_are_three_different_triggers(
) -> None:
    unrecorded = resolve_economic_pathway(_pgx(), _drug_spec())
    never = resolve_economic_pathway(_pgx(), _drug_spec(), context=_on_drug(
        current=Tristate.NO, contemplated=Tristate.NO))
    past = resolve_economic_pathway(_pgx(), _drug_spec(), context=_on_drug(
        current=Tristate.NO, contemplated=Tristate.NO, past=Tristate.YES))
    triggers = {unrecorded.context_trigger, never.context_trigger, past.context_trigger}
    assert len(triggers) == 3
    assert "past" in past.context_trigger
    for r in (unrecorded, never, past):
        assert r.eligibility_status is EconStatus.ECON_CONDITIONAL
        assert r.realization is ValueRealizationState.CONDITIONAL_ON_MEDICATION


def test_a_recorded_past_exposure_is_not_reported_as_no_exposure_recorded() -> None:
    """The medication trigger keeps three facts apart (unrecorded, recorded as
    not in play, taken in the past); a record of past use with current use
    unrecorded says so rather than that no exposure is recorded."""
    unrecorded = resolve_economic_pathway(_pgx(), _drug_spec())
    past_only = resolve_economic_pathway(_pgx(), _drug_spec(),
                                         context=_on_drug(past=Tristate.YES))
    assert past_only.context_trigger != unrecorded.context_trigger
    assert "past" in past_only.context_trigger
    assert past_only.eligibility_status is EconStatus.ECON_CONDITIONAL


def test_a_record_that_leaves_current_use_open_is_not_reported_as_no_record() -> None:
    unrecorded = resolve_economic_pathway(_pgx(), _drug_spec())
    partial = resolve_economic_pathway(_pgx(), _drug_spec(),
                                       context=_on_drug(current=Tristate.NO))
    assert partial.eligibility_status is EconStatus.ECON_CONDITIONAL
    assert partial.context_trigger != unrecorded.context_trigger
    assert "no synthdrug exposure is recorded" in unrecorded.context_trigger
    for r in (unrecorded, partial):
        assert "not the same as absent" in r.context_trigger


# ── 4b. laboratory expression, applied after the context gate ─────────────

#: A synthetic two-marker requirement on markers the base catalog ranges, so
#: the expression state does not depend on which modules a run has imported.
_BOTH_HIGH = PathwayPhenotypeSpec(
    "synthetic_expression", "SYNTH",
    PhenotypeRequirement(confirmatory=("ferritin", "iron"),
                         require_all_confirmatory=True, direction="high"))


def _labs(**markers: float) -> ClinicalUseContext:
    """Measured today, so the values are current whenever the test runs."""
    return ClinicalUseContext(sex="M", measurements=measurement_set_from_labs(
        markers, sex="M", timestamp=date.today().isoformat()))


def test_conflicting_labs_leave_a_treatment_arm_conditional_and_a_surveillance_arm_live(
) -> None:
    """Labs that disagree are not confirmatory: a treatment arm waits on them
    with its payoff reported, never refused, while a surveillance arm on the
    same genotype does not wait on expression at all."""
    treatment = _spec(phenotype_spec=_BOTH_HIGH, requires_expression=True)
    conflicting = _labs(ferritin=640, iron=90)
    held = resolve_economic_pathway(_finding(), treatment, context=conflicting)
    assert held.eligibility_status is EconStatus.ECON_CONDITIONAL
    assert held.realization is ValueRealizationState.CONDITIONAL_ON_PHENOTYPE
    assert held.expression_state == "partial_or_conflicting"
    assert "not confirmatory" in held.exclusion_reason
    assert held.mechanism_status is MechanismStatus.MISSING_PARAMETER
    confirmed = resolve_economic_pathway(_finding(), treatment,
                                         context=_labs(ferritin=640, iron=220))
    assert confirmed.carries_present_value
    assert held.conditional.value_if_triggered == pytest.approx(confirmed.nmb)
    surveillance = resolve_economic_pathway(
        _finding(), _spec(phenotype_spec=_BOTH_HIGH), context=conflicting)
    assert surveillance.carries_present_value
    sourced = resolve_economic_pathway(_finding(), dataclasses.replace(
        treatment, trigger_probability=0.4,
        trigger_probability_source="synthetic:declared"), context=conflicting)
    assert sourced.mechanism_status is MechanismStatus.MODELED
    assert sourced.conditional.expected_value == pytest.approx(
        0.4 * sourced.conditional.value_if_triggered)


def test_an_early_refusal_still_records_what_the_labs_said() -> None:
    """The phenotype is attached at every exit, so a refusal before the
    phenotype gate does not read as 'no labs'."""
    spec = _spec(phenotype_spec=_BOTH_HIGH, requires_expression=True)
    refused = resolve_economic_pathway(_finding("identity_conflict"), spec,
                                       context=_labs(ferritin=640, iron=220))
    no_labs = resolve_economic_pathway(_finding("identity_conflict"), spec,
                                       context=ClinicalUseContext(sex="M"))
    assert refused.eligibility_status is EconStatus.ECON_IDENTITY_NOT_VERIFIED
    assert set(refused.phenotype_markers_used) == {"ferritin", "iron"}
    assert refused.expression_state == "expressing"
    assert no_labs.expression_state == "unresolved"
    assert set(no_labs.phenotype_markers_missing) == {"ferritin", "iron"}


# ── 8-9. parameter fit and duplicate benefit ──────────────────────────────

@pytest.mark.parametrize("fit", [ParameterFit.DISEASE_POPULATION_PROXY,
                                 ParameterFit.GENERIC_PROXY], ids=lambda f: f.value)
def test_a_proxy_parameter_is_refused_without_a_methodology_authorization(fit) -> None:
    refused = resolve_economic_pathway(_finding(), _spec(parameter_fit=fit))
    assert refused.eligibility_status is EconStatus.ECON_NEEDS_STATE_SPECIFIC_PATHWAY
    assert "no methodology authorization" in refused.exclusion_reason
    assert refused.pathway is None
    authorized = resolve_economic_pathway(
        _finding(), _spec(parameter_fit=fit, methodology_authorized=True))
    assert authorized.eligibility_status is not EconStatus.ECON_NEEDS_STATE_SPECIFIC_PATHWAY


@pytest.mark.parametrize("fit", [ParameterFit.MISSING, ParameterFit.NOT_APPLICABLE],
                         ids=lambda f: f.value)
def test_an_actionable_state_with_no_parameter_is_unmodeled_not_zero(fit) -> None:
    r = resolve_economic_pathway(_finding(), _spec(parameter_fit=fit))
    assert r.eligibility_status is EconStatus.ECON_MISSING_PARAMETER
    assert r.nmb is None and not r.carries_present_value


def test_a_missing_cost_fails_closed_rather_than_counting_as_zero() -> None:
    r = resolve_economic_pathway(_finding(), _spec(cost_comparator=None))
    assert r.eligibility_status is EconStatus.ECON_MISSING_PARAMETER
    assert r.mechanism_status is MechanismStatus.MISSING_PARAMETER
    assert "cost_comparator" in r.exclusion_reason
    assert r.nmb is None and r.present_value_nmb is None


def test_a_claimed_benefit_is_refused_only_for_the_same_arm_and_beneficiary() -> None:
    claimed = frozenset({("benefit:synthetic", "individual_health", "individual")})
    again = resolve_economic_pathway(_finding(), _spec(), already_claimed=claimed)
    assert again.eligibility_status is EconStatus.ECON_DUPLICATE_PATHWAY
    assert "benefit:synthetic" in again.exclusion_reason
    to_relative = resolve_economic_pathway(
        _finding(), _spec(mechanism=ValueMechanism.FAMILY_CASCADE), already_claimed=claimed)
    assert to_relative.eligibility_status is EconStatus.ECON_MODELED


# ── the one sanctioned total ──────────────────────────────────────────────

def test_two_conditional_routes_to_one_benefit_count_once_at_the_larger_payoff() -> None:
    rows = resolve_all([(_pgx(finding_id="route:a"), _drug_spec()),
                        (_pgx(finding_id="route:b"), _drug_spec(cost_intervention=700.0))])
    payoffs = [r.conditional.value_if_triggered for r in rows]
    t = total_present_value(rows)
    assert t["n_conditional"] == 2 and t["n_conditional_benefits"] == 1
    assert t["n_conditional_routes_collapsed"] == 1
    assert t["conditional_value_if_triggered"] == pytest.approx(max(payoffs))
    assert t["present_value_nmb"] == 0


def test_a_negative_conditional_payoff_is_not_floored_at_zero() -> None:
    r = resolve_economic_pathway(_pgx(), _drug_spec(cost_intervention=50_000.0))
    assert r.conditional.value_if_triggered < 0
    assert total_present_value([r])["conditional_value_if_triggered"] == pytest.approx(
        r.conditional.value_if_triggered)


def test_conditional_rows_without_a_benefit_id_are_never_merged() -> None:
    rows = [resolve_economic_pathway(_pgx(finding_id=f"route:{i}"),
                                     _drug_spec(economic_benefit_id=""))
            for i in range(2)]
    t = total_present_value(rows)
    assert t["conditional_value_if_triggered"] == pytest.approx(
        sum(r.conditional.value_if_triggered for r in rows))
    assert t["n_conditional_routes_collapsed"] == 0


def test_the_expected_conditional_value_counts_only_sourced_probabilities() -> None:
    sourced = resolve_economic_pathway(_pgx(), _drug_spec(
        economic_benefit_id="benefit:a", trigger_probability=0.25,
        trigger_probability_source="synthetic:declared"))
    bare = resolve_economic_pathway(_pgx(), _drug_spec(economic_benefit_id="benefit:b"))
    t = total_present_value([sourced, bare])
    assert t["conditional_expected_value"] == pytest.approx(
        0.25 * sourced.conditional.value_if_triggered)
    assert t["n_conditional_without_trigger_probability"] == 1


def test_present_value_is_split_by_arm_and_refusals_add_nothing() -> None:
    individual = resolve_economic_pathway(_finding(), _spec())
    reproductive = resolve_economic_pathway(_finding(), _spec(
        economic_benefit_id="benefit:repro", arm=EconArm.REPRODUCTIVE,
        mechanism=ValueMechanism.REPRODUCTIVE,
        clinical_state=ClinicalState.RECESSIVE_CARRIER))
    blocked = [
        resolve_economic_pathway(_finding("identity_conflict"), _spec()),
        resolve_economic_pathway(_finding(), _spec(parameter_fit=ParameterFit.MISSING)),
        resolve_economic_pathway(_finding(), _spec(parameter_fit=ParameterFit.GENERIC_PROXY)),
        resolve_economic_pathway(_finding(), _spec(owner=PathwayOwner.PGX),
                                 evaluating_route=PathwayOwner.CARRIER),
    ]
    t = total_present_value([individual, reproductive, *blocked])
    assert t["present_value_by_arm"] == {
        "individual_health": pytest.approx(individual.nmb),
        "reproductive": pytest.approx(reproductive.nmb)}
    assert t["present_value_nmb"] == pytest.approx(individual.nmb + reproductive.nmb)
    assert t["n_present_value"] == 2
    assert t["n_identity_blocked"] == 1
    assert t["n_parameter_blocked"] == 2
    assert t["n_duplicate_suppressed"] == 1


def test_management_value_and_the_genomes_share_are_reported_apart() -> None:
    sourced = resolve_economic_pathway(_finding(), _spec(
        incremental_role=IncrementalInformationRole.GENOME_DECISIVE,
        counterfactual_detection_probability=0.25,
        counterfactual_source="synthetic:declared", counterfactual_is_sourced=True))
    unsourced = resolve_economic_pathway(_finding(), _spec(
        economic_benefit_id="benefit:other",
        incremental_role=IncrementalInformationRole.GENOME_DECISIVE,
        counterfactual_detection_probability=0.25,
        counterfactual_source="nobody measured this"))
    lab_decisive = resolve_economic_pathway(_finding(), _spec(
        economic_benefit_id="benefit:labs",
        incremental_role=IncrementalInformationRole.LAB_DECISIVE,
        counterfactual_detection_probability=0.9,
        counterfactual_source="synthetic:declared", counterfactual_is_sourced=True))
    t = total_present_value([sourced, unsourced, lab_decisive])
    assert t["total_management_nmb"] == pytest.approx(
        sourced.nmb + unsourced.nmb + lab_decisive.nmb, abs=0.01)
    assert t["genomic_incremental_nmb"] == pytest.approx(0.75 * sourced.nmb, abs=0.01)
    assert t["n_incremental_resolved"] == 1
    assert t["n_incremental_unresolved"] == 2, "an unsourced or lab-decisive share is unresolved"
    assert lab_decisive.genomic_incremental_nmb is None, "never zero, never the total"


def _scenario_row_with_a_sourced_share():
    return resolve_economic_pathway(_finding(), _spec(
        incremental_role=IncrementalInformationRole.GENOME_DECISIVE,
        counterfactual_detection_probability=0.25,
        counterfactual_source="synthetic:declared", counterfactual_is_sourced=True),
        context=ClinicalUseContext(is_scenario=True))


def test_a_scenario_only_row_books_no_present_or_management_value() -> None:
    r = _scenario_row_with_a_sourced_share()
    t = total_present_value([r])
    assert r.realization is ValueRealizationState.SCENARIO_ONLY
    assert r.nmb is not None and not r.carries_present_value
    assert t["present_value_nmb"] == 0 and t["total_management_nmb"] == 0
    assert t["scenario_only_nmb"] == pytest.approx(r.nmb)


def test_a_scenario_only_row_adds_no_genomic_incremental_value_to_the_total() -> None:
    """total_present_value 'adds nothing that is not present value' and a
    scenario context 'cannot leak into a total': the genome's share is a
    share of the present value."""
    assert not total_present_value([_scenario_row_with_a_sourced_share()])[
        "genomic_incremental_nmb"]


def test_the_genomes_share_and_its_resolved_count_read_the_present_value_rows_only() -> None:
    """The unresolved count still reads every row: a conditional row's share
    has no figure to resolve against, and stays visible as unresolved."""
    share = dict(incremental_role=IncrementalInformationRole.GENOME_DECISIVE,
                 counterfactual_detection_probability=0.25,
                 counterfactual_source="synthetic:declared", counterfactual_is_sourced=True)
    live = resolve_economic_pathway(_finding(), _spec(economic_benefit_id="benefit:live", **share))
    waiting = resolve_economic_pathway(_pgx(), _drug_spec(economic_benefit_id="benefit:waiting",
                                                          **share))
    t = total_present_value([live, _scenario_row_with_a_sourced_share(), waiting])
    assert t["genomic_incremental_nmb"] == pytest.approx(0.75 * live.nmb, abs=0.01)
    assert t["n_incremental_resolved"] == 1
    assert t["n_incremental_unresolved"] == 1
    assert t["total_management_nmb"] == pytest.approx(live.nmb, abs=0.01)
