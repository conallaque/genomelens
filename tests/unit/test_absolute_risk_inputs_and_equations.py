# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The absolute-risk bridge: its input contract, treatment status, equations, blockers.

`econ/research/absolute_risk_bridge.py` refuses to turn a genomic relative
risk into an absolute one and reports why. `test_absolute_risk_bridge.py`
holds its two headline refusals; this file holds the rules underneath them:
an input names what it is read from; a missing, stale, undated, proxied or
unsettled value is never a normal one; treatment status is established only
by a current agent or an explicit never-taken record; an equation is
registered only with its provenance and is selected by evidence, not order;
the reason speaks about the blocker a person can act on; and an estimate
cannot claim a conversion that never happened. Synthetic contexts and
synthetic equations only; the equation registry is restored after each test
that adds to it.
"""
from __future__ import annotations

import pytest

from core.clinical_measurement import MeasurementSet, measurement_from_lab_value
from core.clinical_state_context import (
    ClinicalStateContext,
    Diagnosis,
    DiagnosisStatus,
    Medication,
    MedicationStatus,
    TemporalContext,
    VitalSign,
    VitalsSet,
)
from econ.methods.survival_evidence import (
    ASCERTAINMENT_PRONE,
    EVIDENCE_QUALIFIED_TIERS,
    TIER_ASSUMPTION,
    TIER_DERIVED,
)
from econ.parameters import params
from econ.research.absolute_risk_bridge import (
    _EQUATIONS,
    ANTIHYPERTENSIVE,
    CVD_EVENT_10YR_REQUIREMENT,
    AbsoluteRiskError,
    AbsoluteRiskEstimate,
    AbsoluteRiskReadiness,
    EquationStatus,
    InputAvailability,
    InputSource,
    PopulationBaseline,
    RiskBlocker,
    RiskEquation,
    RiskEquationRequirement,
    RiskInputKind,
    RiskInputSpec,
    TreatmentStatus,
    absolute_risk,
    evaluate_absolute_risk_readiness,
    register_equation,
    remaining_evidence_blockers,
    resolve_risk_inputs,
)
from econ.research.value_of_knowing_earlier import modeled

REQ = CVD_EVENT_10YR_REQUIREMENT
TODAY = "2026-09-11"


@pytest.fixture
def equation_registry():
    """The registry ships empty; a test that registers puts it back."""
    before = dict(_EQUATIONS)
    yield _EQUATIONS
    _EQUATIONS.clear()
    _EQUATIONS.update(before)


def _ctx(**changes) -> ClinicalStateContext:
    base = ClinicalStateContext(
        sample_id="SYNTHETIC-ARB-2", age_years=61.0, sex="F", is_scenario=True,
        context_source="synthetic unit fixture",
        temporal=TemporalContext(analysis_date=TODAY))
    return base.with_modality(**changes) if changes else base


def _vitals(when: str | None = "2026-08-01", **kinds: float) -> VitalsSet:
    return VitalsSet(tuple(VitalSign(k, float(v), timestamp=when) for k, v in kinds.items()),
                     source="synthetic")


def _labs(when: str | None = "2026-08-01", **markers: float) -> MeasurementSet:
    return MeasurementSet(tuple(measurement_from_lab_value(k, v, timestamp=when)
                                for k, v in markers.items()), sex="F")


def _complete_ctx(**changes) -> ClinicalStateContext:
    """Every required input of the ten-year requirement, supplied, with
    treatment status established in both classes."""
    full = dict(
        vitals=_vitals(systolic_bp=148.0, diastolic_bp=91.0),
        labs=_labs(total_cholesterol=231.0, hdl=52.0, ldl=149.0),
        diagnoses=(Diagnosis("type 2 diabetes mellitus", DiagnosisStatus.RULED_OUT),
                   Diagnosis("tobacco use", DiagnosisStatus.RULED_OUT)),
        medications=(Medication("lisinopril", MedicationStatus.NEVER_TAKEN),
                     Medication("rosuvastatin", MedicationStatus.NEVER_TAKEN)))
    full.update(changes)
    return _ctx(**full)


def _resolved(ctx: ClinicalStateContext, kind: RiskInputKind,
              requirement: RiskEquationRequirement = REQ):
    return next(r for r in resolve_risk_inputs(requirement, ctx) if r.spec.kind is kind)


def _equation(equation_id: str = "equation:synthetic:qualified", *,
              requirement_id: str = REQ.requirement_id, horizon_years: float = 10.0,
              tier: str = TIER_DERIVED, design: str = "prospective_cohort",
              recalibration: str = "synthetic recalibration statement",
              evaluate=lambda resolved: 0.083, **extra) -> RiskEquation:
    fields = dict(
        equation_id=equation_id, requirement_id=requirement_id,
        outcome="synthetic outcome", horizon_years=horizon_years,
        calibration_population="SYNTHETIC TEST FIXTURE",
        coefficient_source="SYNTHETIC TEST FIXTURE, not a real equation",
        provenance_tier=tier, study_design=design,
        citation="synthetic:test-fixture (not a real citation)",
        recalibration=recalibration, evaluate=evaluate)
    fields.update(extra)
    return RiskEquation(**fields)


# ── the input contract ────────────────────────────────────────────────────

@pytest.mark.parametrize("source", [InputSource.VITAL, InputSource.LAB,
                                    InputSource.DIAGNOSIS, InputSource.BEHAVIOR],
                         ids=lambda s: s.value)
def test_an_input_read_from_a_record_must_name_what_to_look_up(source) -> None:
    with pytest.raises(AbsoluteRiskError, match="requires a key"):
        RiskInputSpec(RiskInputKind.SYSTOLIC_BP, source, "  ")
    assert RiskInputSpec(RiskInputKind.AGE, InputSource.DEMOGRAPHIC).key == ""


def test_a_medication_input_needs_a_treatment_class_to_resolve_from() -> None:
    with pytest.raises(AbsoluteRiskError, match="treatment_class"):
        RiskInputSpec(RiskInputKind.BP_TREATMENT_STATUS, InputSource.MEDICATION)


# ── horizons ──────────────────────────────────────────────────────────────

def test_a_requirement_with_no_horizon_is_flagged_as_no_probability() -> None:
    req = RiskEquationRequirement("requirement:synthetic:no_horizon", "x",
                                  inputs=REQ.inputs)
    assert req.horizons_agree is None, "an unknown horizon is not agreement"
    r = evaluate_absolute_risk_readiness(req, _complete_ctx())
    assert any("no stated period" in c for c in r.concerns), r.concerns


@pytest.mark.parametrize("param", ["synthetic_param_not_in_registry", ""])
def test_an_unreadable_display_window_is_unknown_rather_than_agreement(param) -> None:
    req = RiskEquationRequirement("requirement:synthetic:window", "x",
                                  horizon_years=10.0, inputs=REQ.inputs,
                                  reporting_horizon_param=param)
    assert req.reporting_horizon_years is None
    assert req.horizons_agree is None
    assert any("unreadable from the registry" in c
               for c in evaluate_absolute_risk_readiness(req, _complete_ctx()).concerns)


def test_a_calibration_horizon_unlike_the_display_window_is_a_concern() -> None:
    window = float(params.value("horizon_years_personal"))
    req = RiskEquationRequirement("requirement:synthetic:mismatch", "x",
                                  horizon_years=window + 5.0, inputs=REQ.inputs)
    assert req.horizons_agree is False
    r = evaluate_absolute_risk_readiness(req, _complete_ctx())
    assert any(c.startswith("horizon mismatch") for c in r.concerns), r.concerns


def test_an_optional_extension_input_never_makes_a_context_incomplete() -> None:
    """Diastolic BP, BMI, heart rate and eGFR are declared for the equations
    that extend the base model; an unrecorded one is not a missing input."""
    optional = {RiskInputKind.DIASTOLIC_BP, RiskInputKind.BMI,
                RiskInputKind.HEART_RATE, RiskInputKind.EGFR}
    assert {s.kind for s in REQ.inputs} - {s.kind for s in REQ.required_inputs} == optional
    bare = evaluate_absolute_risk_readiness(
        REQ, _complete_ctx(vitals=_vitals(systolic_bp=148.0)))
    assert bare.missing_inputs == () and bare.optional_present == ()
    extended = evaluate_absolute_risk_readiness(
        REQ, _complete_ctx(vitals=_vitals(systolic_bp=148.0, bmi=31.2, heart_rate=74.0)))
    assert extended.optional_present == ("bmi", "heart_rate")
    assert extended.present_inputs == bare.present_inputs


def test_a_requirement_record_lists_each_input_with_its_source_and_treatment_class(
) -> None:
    """The input contract is auditable on its own, without an equation."""
    record = REQ.as_dict()
    assert record["horizon_years"] == 10.0
    assert record["reporting_horizon_years"] == float(params.value("horizon_years_personal"))
    assert len(record["inputs"]) == len(REQ.inputs)
    by_kind = {i["kind"]: i for i in record["inputs"]}
    assert by_kind["systolic_bp"] == {"kind": "systolic_bp", "source": "vital",
                                      "key": "systolic_bp", "required": True,
                                      "treatment_class": "antihypertensive"}
    assert by_kind["bp_treatment_status"]["source"] == "medication"
    assert by_kind["bmi"]["required"] is False


@pytest.mark.parametrize("availability", list(InputAvailability), ids=lambda a: a.value)
def test_an_old_or_undated_value_supplies_an_input_without_being_current(availability) -> None:
    supplies = availability in (InputAvailability.MEASURED, InputAvailability.MEASURED_STALE,
                                InputAvailability.MEASURED_UNDATED, InputAvailability.ASSERTED)
    assert availability.supplies_value is supplies
    assert availability.is_missing is not supplies, "missing is never a value"
    assert availability.is_current is (availability in (InputAvailability.MEASURED,
                                                       InputAvailability.ASSERTED))


# ── treatment status ──────────────────────────────────────────────────────

def test_a_combination_product_counts_as_one_agent() -> None:
    ctx = _complete_ctx(medications=(
        Medication("amlodipine/valsartan", MedicationStatus.ACTIVE),
        Medication("rosuvastatin", MedicationStatus.NEVER_TAKEN)))
    bp = _resolved(ctx, RiskInputKind.BP_TREATMENT_STATUS)
    assert bp.treatment.status is TreatmentStatus.TREATED
    assert bp.treatment.n_active_agents == 1, "two class entries, one product"


def test_an_active_agent_outranks_an_explicit_negative_in_the_same_class() -> None:
    ctx = _complete_ctx(medications=(
        Medication("losartan", MedicationStatus.ACTIVE),
        Medication("lisinopril", MedicationStatus.NEVER_TAKEN),
        Medication("rosuvastatin", MedicationStatus.NEVER_TAKEN)))
    bp = _resolved(ctx, RiskInputKind.BP_TREATMENT_STATUS)
    assert bp.treatment.status is TreatmentStatus.TREATED
    assert bp.availability is InputAvailability.ASSERTED and bp.value == 1.0
    lipid = _resolved(ctx, RiskInputKind.LIPID_TREATMENT_STATUS)
    assert lipid.treatment.status is TreatmentStatus.CONFIRMED_UNTREATED
    assert lipid.value == 0.0


def test_a_discontinued_regimen_leaves_treatment_status_unestablished() -> None:
    """Past exposure is neither treated nor cleanly untreated, so an equation
    taking a treatment flag cannot be fed."""
    ctx = _complete_ctx(medications=(
        Medication("lisinopril", MedicationStatus.DISCONTINUED),
        Medication("rosuvastatin", MedicationStatus.NEVER_TAKEN)))
    bp = _resolved(ctx, RiskInputKind.BP_TREATMENT_STATUS)
    assert bp.treatment.status is TreatmentStatus.DISCONTINUED
    assert bp.availability is InputAvailability.NOT_ESTABLISHED and bp.value is None
    r = evaluate_absolute_risk_readiness(REQ, ctx)
    assert RiskInputKind.BP_TREATMENT_STATUS.value in r.missing_inputs


def test_a_discontinued_agent_is_not_hidden_by_another_agent_never_taken() -> None:
    """Past exposure is 'neither treated nor cleanly untreated': stopping
    lisinopril is not undone by never having taken amlodipine, so the
    equation's treatment flag is not asserted as 0."""
    ctx = _complete_ctx(medications=(
        Medication("lisinopril", MedicationStatus.DISCONTINUED),
        Medication("amlodipine", MedicationStatus.NEVER_TAKEN),
        Medication("rosuvastatin", MedicationStatus.NEVER_TAKEN)))
    bp = _resolved(ctx, RiskInputKind.BP_TREATMENT_STATUS)
    assert bp.treatment.status is not TreatmentStatus.CONFIRMED_UNTREATED
    assert bp.availability is not InputAvailability.ASSERTED
    assert bp.treatment.status is TreatmentStatus.DISCONTINUED and bp.value is None
    assert RiskInputKind.BP_TREATMENT_STATUS.value in \
        evaluate_absolute_risk_readiness(REQ, ctx).missing_inputs


def test_a_treated_to_target_value_is_flagged_as_not_the_untreated_state() -> None:
    ctx = _complete_ctx(vitals=_vitals(systolic_bp=118.0), medications=(
        Medication("amlodipine", MedicationStatus.ACTIVE),
        Medication("chlorthalidone", MedicationStatus.ACTIVE),
        Medication("rosuvastatin", MedicationStatus.NEVER_TAKEN)))
    sbp = _resolved(ctx, RiskInputKind.SYSTOLIC_BP)
    assert sbp.treatment_masks_value is True
    concerns = evaluate_absolute_risk_readiness(REQ, ctx).concerns
    assert any(c.startswith("systolic_bp: at target on 2 agent(s)") for c in concerns), concerns


# ── demographics, diagnoses and labs ──────────────────────────────────────

def test_a_sex_other_than_male_or_female_cannot_select_coefficients() -> None:
    unknown = _resolved(_ctx(sex="unknown"), RiskInputKind.SEX)
    assert unknown.availability is InputAvailability.NOT_ESTABLISHED
    assert "sex-specific coefficients cannot be selected" in unknown.detail
    female = _resolved(_ctx(sex="female"), RiskInputKind.SEX)
    assert female.availability is InputAvailability.ASSERTED and female.detail == "F"


def test_a_context_with_no_age_does_not_establish_age() -> None:
    age = _resolved(_ctx(age_years=None), RiskInputKind.AGE)
    assert age.availability is InputAvailability.NOT_ESTABLISHED and age.value is None


@pytest.mark.parametrize("status,availability,value", [
    (DiagnosisStatus.ACTIVE, InputAvailability.ASSERTED, 1.0),
    (DiagnosisStatus.HISTORY, InputAvailability.ASSERTED, 1.0),
    (DiagnosisStatus.RULED_OUT, InputAvailability.ASSERTED, 0.0),
    (DiagnosisStatus.RESOLVED, InputAvailability.NOT_ESTABLISHED, None),
    (DiagnosisStatus.SUSPECTED, InputAvailability.NOT_ESTABLISHED, None),
    (DiagnosisStatus.UNKNOWN, InputAvailability.NOT_ESTABLISHED, None),
], ids=lambda v: getattr(v, "value", None))
def test_a_diagnosis_is_present_ruled_out_or_unsettled(status, availability, value) -> None:
    ctx = _ctx(diagnoses=(Diagnosis("type 2 diabetes mellitus", status),))
    d = _resolved(ctx, RiskInputKind.DIABETES_STATUS)
    assert d.availability is availability
    assert d.value == value


def test_a_condition_absent_from_the_list_is_not_a_negative() -> None:
    d = _resolved(_ctx(diagnoses=(Diagnosis("asthma", DiagnosisStatus.ACTIVE),)),
                  RiskInputKind.DIABETES_STATUS)
    assert d.availability is InputAvailability.NOT_ESTABLISHED and d.value is None


def test_smoking_resolved_from_the_diagnosis_list_says_it_is_a_proxy() -> None:
    ctx = _complete_ctx()
    smoking = _resolved(ctx, RiskInputKind.SMOKING_STATUS)
    assert smoking.availability is InputAvailability.ASSERTED
    assert "by proxy" in smoking.detail
    r = evaluate_absolute_risk_readiness(REQ, ctx)
    assert any(c.startswith("smoking_status") and "proxy" in c for c in r.concerns)
    unsettled = _resolved(_ctx(), RiskInputKind.SMOKING_STATUS)
    assert unsettled.availability is InputAvailability.NOT_ESTABLISHED
    assert "by proxy" in unsettled.detail


def test_an_old_or_undated_lab_resolves_but_is_reported_as_such() -> None:
    stale = _complete_ctx(labs=_labs("2019-03-01", total_cholesterol=231.0, hdl=52.0,
                                     ldl=149.0))
    tc = _resolved(stale, RiskInputKind.TOTAL_CHOLESTEROL)
    assert tc.availability is InputAvailability.MEASURED_STALE and tc.supplies_input
    assert any(c.startswith("total_cholesterol") and "older than" in c
               for c in evaluate_absolute_risk_readiness(REQ, stale).concerns)
    undated = _complete_ctx(labs=_labs(None, total_cholesterol=231.0, hdl=52.0, ldl=149.0))
    assert _resolved(undated, RiskInputKind.HDL_CHOLESTEROL).availability \
        is InputAvailability.MEASURED_UNDATED
    assert any(c.startswith("hdl") and "undated" in c
               for c in evaluate_absolute_risk_readiness(REQ, undated).concerns)


def test_an_unmeasured_lab_is_missing_rather_than_normal() -> None:
    ldl = _resolved(_ctx(), RiskInputKind.LDL_CHOLESTEROL)
    assert ldl.availability is InputAvailability.NOT_MEASURED
    assert ldl.value is None and ldl.within_reference is None


def test_a_measured_value_with_no_reference_range_is_named_as_unjudgeable() -> None:
    ctx = _complete_ctx(vitals=_vitals(systolic_bp=148.0, bmi=31.2))
    bmi = _resolved(ctx, RiskInputKind.BMI)
    assert bmi.supplies_input and bmi.within_reference is None
    blocker = next(b for b in evaluate_absolute_risk_readiness(REQ, ctx).evidence_blockers
                   if b.blocker_id == "no_registered_reference_range")
    assert "bmi" in blocker.missing


# ── the equation registry ─────────────────────────────────────────────────

@pytest.mark.parametrize("change", [dict(tier="gold_standard"),
                                    dict(design="anecdote"),
                                    dict(horizon_years=0.0),
                                    dict(horizon_years=-5.0)],
                         ids=["unknown_tier", "unknown_design", "zero_horizon",
                              "negative_horizon"])
def test_an_equation_needs_a_known_tier_a_known_design_and_a_positive_horizon(change) -> None:
    with pytest.raises(AbsoluteRiskError):
        _equation(**change)


def test_an_assumption_tier_equation_must_state_its_basis() -> None:
    with pytest.raises(AbsoluteRiskError, match="applicability_limitations"):
        _equation(tier=TIER_ASSUMPTION, design="expert_assumption", citation="")
    eq = _equation(tier=TIER_ASSUMPTION, design="expert_assumption",
                   applicability_limitations="synthetic fixture; never reported")
    assert not eq.evidence_qualified and eq.status is EquationStatus.NOT_EVIDENCE_QUALIFIED


def test_an_equation_id_can_be_registered_only_once(equation_registry) -> None:
    register_equation(_equation())
    with pytest.raises(AbsoluteRiskError, match="duplicate"):
        register_equation(_equation())


@pytest.mark.parametrize("assumption_first", [True, False])
def test_an_evidence_qualified_equation_is_chosen_whatever_the_registration_order(
        equation_registry, assumption_first) -> None:
    guess = _equation("equation:a:assumption", tier=TIER_ASSUMPTION,
                      design="expert_assumption",
                      applicability_limitations="synthetic fixture; never reported")
    qualified = _equation("equation:z:derived")
    for eq in ((guess, qualified) if assumption_first else (qualified, guess)):
        register_equation(eq)
    r = evaluate_absolute_risk_readiness(REQ, _complete_ctx())
    assert r.equation.equation_id == "equation:z:derived"
    assert r.equation_status is EquationStatus.REGISTERED


def test_an_unregistered_equation_id_reads_as_no_registered_equation(
        equation_registry) -> None:
    register_equation(_equation())
    r = evaluate_absolute_risk_readiness(REQ, _complete_ctx(),
                                         equation_id="equation:synthetic:absent")
    assert r.equation is None and r.equation_status is EquationStatus.NOT_REGISTERED
    assert RiskBlocker.NO_REGISTERED_EQUATION in r.blockers


def test_a_registered_equation_without_an_implementation_reports_no_number(
        equation_registry) -> None:
    """Registering provenance and implementing the equation are separate
    acts: the record says evidence-qualified but not implemented, and the
    estimate says why there is no number rather than going silent."""
    eq = register_equation(_equation(evaluate=None))
    record = eq.as_dict()
    assert record["evidence_qualified"] is True and record["implemented"] is False
    r = evaluate_absolute_risk_readiness(REQ, _complete_ctx())
    assert r.may_compute_absolute_risk
    assert r.primary_blocker is None
    assert eq.equation_id in r.reason and "evidence-qualified" in r.reason
    est = absolute_risk(REQ, _complete_ctx())
    assert not est.risk.established and est.risk.value is None
    assert "no implementation" in est.risk.reason


def test_an_ascertainment_prone_or_unrecalibrated_equation_raises_concerns(
        equation_registry) -> None:
    prone = sorted(ASCERTAINMENT_PRONE)[0]
    register_equation(_equation(design=prone, recalibration=""))
    concerns = evaluate_absolute_risk_readiness(REQ, _complete_ctx()).concerns
    assert any("ascertainment risk" in c for c in concerns)
    assert any("no recalibration declared" in c for c in concerns)


def test_a_qualified_and_recalibrated_prospective_equation_raises_neither_concern(
        equation_registry) -> None:
    register_equation(_equation())
    concerns = evaluate_absolute_risk_readiness(REQ, _complete_ctx()).concerns
    assert not any("ascertainment risk" in c or "recalibration" in c for c in concerns)


def test_the_unqualified_equation_refusal_names_the_tiers_that_would_qualify(
        equation_registry) -> None:
    register_equation(_equation(tier=TIER_ASSUMPTION, design="expert_assumption",
                                applicability_limitations="synthetic fixture"))
    r = evaluate_absolute_risk_readiness(REQ, _complete_ctx())
    assert r.primary_blocker is RiskBlocker.EQUATION_NOT_EVIDENCE_QUALIFIED
    assert TIER_ASSUMPTION in r.reason
    for tier in EVIDENCE_QUALIFIED_TIERS:
        assert tier in r.reason


def test_an_equation_calibrated_for_another_horizon_does_not_cross_the_bridge(
        equation_registry) -> None:
    """RiskEquationRequirement.horizon_years is 'the horizon an equation for
    this requirement must be CALIBRATED for': a 5-year equation registered
    against the 10-year requirement is refused, and says why."""
    register_equation(_equation(horizon_years=5.0))
    est = absolute_risk(REQ, _complete_ctx())
    assert not est.risk.established
    r = est.readiness
    assert r.equation_status is EquationStatus.REGISTERED and r.status == "UNSUPPORTED"
    assert r.blockers == (RiskBlocker.EQUATION_NOT_APPLICABLE,)
    assert r.primary_blocker is RiskBlocker.EQUATION_NOT_APPLICABLE
    assert "calibrated for 5 years" in r.reason and "declares 10 years" in r.reason
    assert any("not applied" in c for c in r.concerns)
    assert not r.may_compute_absolute_risk
    assert est.horizon_years == 10.0, "the refusal is stated over the requirement's horizon"


def test_an_equation_for_the_requirements_horizon_is_chosen_over_one_for_another(
        equation_registry) -> None:
    register_equation(_equation("equation:a:five_year", horizon_years=5.0))
    register_equation(_equation("equation:b:ten_year"))
    est = absolute_risk(REQ, _complete_ctx())
    assert est.readiness.equation.equation_id == "equation:b:ten_year"
    assert est.risk.established and est.horizon_years == 10.0


def test_a_requirement_with_no_horizon_cannot_be_answered_by_any_equation(
        equation_registry) -> None:
    """A probability with no stated period is not one, so an unstated
    requirement horizon leaves nothing to check a calibration against."""
    req = RiskEquationRequirement("requirement:synthetic:no_horizon", "x", inputs=REQ.inputs)
    register_equation(_equation(requirement_id=req.requirement_id))
    r = evaluate_absolute_risk_readiness(req, _complete_ctx())
    assert RiskBlocker.EQUATION_NOT_APPLICABLE in r.blockers
    assert "declares no horizon" in r.reason
    assert not absolute_risk(req, _complete_ctx()).risk.established


def test_an_equation_registered_for_another_requirement_is_not_applied(
        equation_registry) -> None:
    """Readiness is evaluated 'for this outcome': an explicit equation_id that
    names another requirement's equation is refused, not applied."""
    register_equation(_equation("equation:synthetic:stroke",
                                requirement_id="requirement:synthetic:stroke_5yr"))
    est = absolute_risk(REQ, _complete_ctx(), equation_id="equation:synthetic:stroke")
    assert not est.risk.established
    assert est.readiness.primary_blocker is RiskBlocker.EQUATION_NOT_APPLICABLE
    assert "registered for 'requirement:synthetic:stroke_5yr'" in est.readiness.reason
    assert RiskBlocker.EQUATION_NOT_APPLICABLE.is_equation_blocker


# ── blockers and the reason ───────────────────────────────────────────────

#: A requirement that reads a treated-to-target-prone value (systolic BP with
#: its treatment class) without taking treatment status as an input of its own.
_SBP_ONLY = RiskEquationRequirement(
    "requirement:synthetic:sbp_only", "synthetic outcome", horizon_years=10.0,
    inputs=(RiskInputSpec(RiskInputKind.AGE, InputSource.DEMOGRAPHIC),
            RiskInputSpec(RiskInputKind.SYSTOLIC_BP, InputSource.VITAL, "systolic_bp",
                          treatment_class=ANTIHYPERTENSIVE)))
_CONTROLLED_UNKNOWN = dict(vitals=_vitals(systolic_bp=118.0))


def test_a_controlled_looking_value_with_no_treatment_record_is_an_input_blocker() -> None:
    r = evaluate_absolute_risk_readiness(_SBP_ONLY, _ctx(**_CONTROLLED_UNKNOWN))
    assert RiskBlocker.UNRESOLVED_TREATMENT_STATUS.is_input_blocker
    assert RiskBlocker.UNRESOLVED_TREATMENT_STATUS in r.blockers
    assert r.missing_inputs == (), "every declared input is present"
    assert r.blocked_on_inputs
    assert r.treatment_ambiguities == ("systolic_bp",)


def test_a_qualified_equation_still_refuses_a_controlled_value_with_no_treatment_record(
        equation_registry) -> None:
    """`may_compute_absolute_risk` is stricter than the status: complete
    inputs and a qualified equation do not cross while the classic
    treated-to-target ambiguity is open."""
    register_equation(_equation(requirement_id=_SBP_ONLY.requirement_id))
    r = evaluate_absolute_risk_readiness(_SBP_ONLY, _ctx(**_CONTROLLED_UNKNOWN))
    assert r.status == "READY_FOR_ABSOLUTE_RISK"
    assert r.primary_blocker is RiskBlocker.UNRESOLVED_TREATMENT_STATUS
    assert "systolic_bp" in r.reason and "equation" not in r.reason
    assert not r.may_compute_absolute_risk
    assert not absolute_risk(_SBP_ONLY, _ctx(**_CONTROLLED_UNKNOWN)).risk.established


def test_an_unresolved_treatment_status_outranks_a_missing_equation() -> None:
    """Inputs win when both kinds of blocker are present, and an unresolved
    treatment status is an input blocker, so the reason names the value, not
    the equation."""
    r = evaluate_absolute_risk_readiness(_SBP_ONLY, _ctx(**_CONTROLLED_UNKNOWN))
    assert r.primary_blocker is RiskBlocker.UNRESOLVED_TREATMENT_STATUS
    assert RiskBlocker.NO_REGISTERED_EQUATION in r.blockers
    assert "systolic_bp" in r.reason and "equation" not in r.reason


def test_every_input_blocker_outranks_every_equation_blocker() -> None:
    kinds = list(RiskBlocker)
    assert all(b.is_input_blocker != b.is_equation_blocker for b in kinds)
    for inp in (b for b in kinds if b.is_input_blocker):
        for eqb in (b for b in kinds if b.is_equation_blocker):
            r = AbsoluteRiskReadiness(_SBP_ONLY, "UNSUPPORTED",
                                      EquationStatus.NOT_REGISTERED, blockers=(eqb, inp))
            assert r.primary_blocker is inp


def test_the_transport_blocker_is_raised_only_when_a_ratio_is_offered() -> None:
    plain = evaluate_absolute_risk_readiness(REQ, _complete_ctx())
    assert RiskBlocker.NO_TRANSPORTABLE_BASELINE not in plain.blockers
    offered = absolute_risk(REQ, _complete_ctx(), genomic_relative_risk=1.8)
    assert RiskBlocker.NO_TRANSPORTABLE_BASELINE in offered.readiness.blockers
    assert offered.relative_risk_applied is False


def test_a_ratio_offered_against_a_qualified_equation_is_still_refused(
        equation_registry) -> None:
    """A registered, qualified equation does not license the baseline-times-
    ratio shortcut; the refusal then speaks about the missing baseline."""
    register_equation(_equation())
    est = absolute_risk(REQ, _complete_ctx(), genomic_relative_risk=2.0)
    assert not est.risk.established and est.risk.value is None
    assert est.readiness.primary_blocker is RiskBlocker.NO_TRANSPORTABLE_BASELINE
    assert "transportable baseline" in est.readiness.reason
    assert not est.readiness.may_compute_absolute_risk


def test_structural_blockers_follow_the_inputs_a_requirement_declares(
        equation_registry) -> None:
    lean = RiskEquationRequirement(
        "requirement:synthetic:lean", "x", horizon_years=10.0,
        inputs=(RiskInputSpec(RiskInputKind.AGE, InputSource.DEMOGRAPHIC),
                RiskInputSpec(RiskInputKind.HDL_CHOLESTEROL, InputSource.LAB, "hdl")))
    lean_ids = {b["blocker_id"] for b in remaining_evidence_blockers(lean)["blockers"]}
    full_ids = {b["blocker_id"] for b in remaining_evidence_blockers(REQ)["blockers"]}
    assert {"medication_list_completeness", "no_behavioural_modality"} <= full_ids
    assert not {"medication_list_completeness", "no_behavioural_modality"} & lean_ids
    assert "no_registered_risk_equation" in lean_ids
    register_equation(_equation())
    readiness_ids = {b.blocker_id for b in
                     evaluate_absolute_risk_readiness(REQ, _complete_ctx()).evidence_blockers}
    assert "no_registered_risk_equation" not in readiness_ids, \
        "a qualified registration lifts the equation blocker in the readiness"


# ── baselines and estimates ───────────────────────────────────────────────

def test_an_evidence_qualified_baseline_is_a_modeled_quantity_carrying_its_tier() -> None:
    """The refusal of the generic baseline is about its tier, not about
    baselines: a registered probability at a qualifying tier is MODELED."""
    p = next(p for tier in EVIDENCE_QUALIFIED_TIERS for p in params.by_tier(tier)
             if p.units == "probability")
    baseline = PopulationBaseline(p.key)
    assert baseline.evidence_qualified
    q = baseline.as_quantity()
    assert q.established
    assert q.value == pytest.approx(float(params.value(p.key)))
    assert f"tier={p.tier}" in q.provenance


def test_an_estimate_cannot_record_that_a_ratio_was_applied() -> None:
    readiness = evaluate_absolute_risk_readiness(REQ, _complete_ctx())
    with pytest.raises(AbsoluteRiskError, match="relative risk was applied"):
        AbsoluteRiskEstimate(REQ.requirement_id, readiness,
                             modeled(0.4, provenance="synthetic"), horizon_years=10.0,
                             relative_risk_applied=True)


def test_a_modeled_risk_needs_a_stated_horizon() -> None:
    readiness = evaluate_absolute_risk_readiness(REQ, _complete_ctx())
    with pytest.raises(AbsoluteRiskError, match="horizon"):
        AbsoluteRiskEstimate(REQ.requirement_id, readiness,
                             modeled(0.1, provenance="synthetic"), horizon_years=None)
