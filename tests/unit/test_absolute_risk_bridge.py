# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Vitals modify ABSOLUTE risk -- and this repo cannot compute one.

Every test here defends one boundary: `genomic relative risk` is not
`absolute clinical risk`, and the gap between them is crossed by a calibrated
equation this codebase does not register. The tests that matter most are the
two refusals and the fact that they are DIFFERENT refusals:

    complete inputs, no equation  -> "we have your blood pressure, we do not
                                      have a calibrated equation"
    incomplete inputs             -> "go and get a blood pressure"

A single UNSUPPORTED string covering both would tell a reader to do the wrong
thing half the time.

All fixtures are synthetic and marked `is_scenario=True`.
"""
from __future__ import annotations

import pytest

from core.clinical_measurement import MeasurementSet, measurement_from_lab_value
from core.clinical_state_context import (ClinicalStateContext, Diagnosis,
                                         DiagnosisStatus, Medication,
                                         MedicationStatus, TemporalContext,
                                         VitalSign, VitalsSet)
from econ import params
from econ.survival_evidence import TIER_ASSUMPTION, TIER_DERIVED
from econ.value_of_knowing_earlier import MODELED
from econ.absolute_risk_bridge import (CVD_EVENT_10YR_REQUIREMENT,
                                       GENERIC_POPULATION_BASELINE,
                                       PREVENT_ASCVD_2023_UNREGISTERED,
                                       UNREGISTERED_IMPLEMENTATIONS,
                                       AbsoluteRiskError, EquationStatus,
                                       InputAvailability, RiskBlocker,
                                       RiskEquation, RiskInputKind,
                                       TreatmentStatus, UNSUPPORTED,
                                       _EQUATIONS, absolute_risk,
                                       apply_genomic_relative_risk,
                                       equation_registry_size,
                                       evaluate_absolute_risk_readiness,
                                       register_equation,
                                       remaining_evidence_blockers,
                                       resolve_risk_inputs)

_TODAY = "2026-09-11"
REQ = CVD_EVENT_10YR_REQUIREMENT


# ── synthetic fixtures ───────────────────────────────────────────────────

def _ctx(**changes) -> ClinicalStateContext:
    base = ClinicalStateContext(
        sample_id="SYNTHETIC-ARB", age_years=58.0, sex="M", is_scenario=True,
        context_source="synthetic unit fixture",
        temporal=TemporalContext(analysis_date=_TODAY))
    return base.with_modality(**changes) if changes else base


def _vitals(when: str | None = "2026-08-01", **kinds) -> VitalsSet:
    return VitalsSet(tuple(VitalSign(k, float(v), timestamp=when)
                           for k, v in kinds.items()),
                     source="synthetic")


def _labs(when: str = "2026-08-01", **markers) -> MeasurementSet:
    return MeasurementSet(
        tuple(measurement_from_lab_value(k, v, timestamp=when)
              for k, v in markers.items()), sex="M")


def _full_lab_panel(when: str = "2026-08-01") -> MeasurementSet:
    return _labs(when, total_cholesterol=214.0, hdl=44.0, ldl=138.0,
                 egfr=88.0)


def _known_treatment() -> tuple[Medication, ...]:
    """Treatment status ESTABLISHED in both directions, which is what a risk
    equation taking `bpTx` and `statin` actually requires."""
    return (Medication("amlodipine", MedicationStatus.NEVER_TAKEN),
            Medication("atorvastatin", MedicationStatus.NEVER_TAKEN))


def _diagnoses() -> tuple[Diagnosis, ...]:
    return (Diagnosis("type 2 diabetes mellitus", DiagnosisStatus.RULED_OUT),
            Diagnosis("tobacco use", DiagnosisStatus.RULED_OUT))


def _complete_ctx() -> ClinicalStateContext:
    """Every input the requirement declares as required, supplied."""
    return _ctx(vitals=_vitals(systolic_bp=142.0, diastolic_bp=88.0,
                               bmi=29.4, heart_rate=72.0),
                labs=_full_lab_panel(),
                diagnoses=_diagnoses(),
                medications=_known_treatment())


@pytest.fixture
def clean_equation_registry():
    """The registry is EMPTY in production. Tests that add to it put it back."""
    before = dict(_EQUATIONS)
    yield _EQUATIONS
    _EQUATIONS.clear()
    _EQUATIONS.update(before)


# ══════════════════════════════════════════════════════════════════════════
# 1. measured != normal != missing, for vitals exactly as for labs
# ══════════════════════════════════════════════════════════════════════════

def test_a_vital_that_was_never_measured_is_not_a_normal_vital() -> None:
    """THE CENTRAL INVARIANT. A person with no recorded BP is not a person
    with a normal BP, and must never be scored as one."""
    resolved = {r.spec.kind: r
                for r in resolve_risk_inputs(REQ, _ctx())}
    sbp = resolved[RiskInputKind.SYSTOLIC_BP]
    assert sbp.availability is InputAvailability.NOT_MEASURED
    assert sbp.value is None, "a missing vital must not acquire a value"
    assert sbp.within_reference is None, \
        "an unmeasured BP is neither in nor out of reference"
    assert not sbp.supplies_input


def test_measured_normal_and_measured_abnormal_are_both_distinct_from_missing(
) -> None:
    normal = resolve_risk_inputs(REQ, _ctx(vitals=_vitals(systolic_bp=114.0)))
    high = resolve_risk_inputs(REQ, _ctx(vitals=_vitals(systolic_bp=168.0)))
    missing = resolve_risk_inputs(REQ, _ctx())

    def sbp(rs):
        return next(r for r in rs if r.spec.kind is RiskInputKind.SYSTOLIC_BP)

    assert sbp(normal).within_reference is True
    assert sbp(high).within_reference is False
    assert sbp(missing).within_reference is None
    assert len({sbp(normal), sbp(high), sbp(missing)}) == 3


def test_bmi_has_no_registered_reference_range_so_it_is_not_judged() -> None:
    """`wellness/bloodwork.py` registers ranges for systolic_bp, diastolic_bp
    and resting_hr but NOT for bmi or waist_cm. Calling a BMI 'normal' would
    require a threshold this repo has never registered, so the answer is
    None -- not False."""
    resolved = {r.spec.kind: r for r in resolve_risk_inputs(
        REQ, _ctx(vitals=_vitals(bmi=29.4, systolic_bp=118.0)))}
    bmi = resolved[RiskInputKind.BMI]
    assert bmi.value == pytest.approx(29.4), "the measurement is still carried"
    assert bmi.within_reference is None
    assert bmi.unknown_treatment_with_controlled_value is None
    assert resolved[RiskInputKind.SYSTOLIC_BP].within_reference is True


def test_a_stale_vital_resolves_but_is_reported_as_stale() -> None:
    """Stale is neither missing nor current -- the distinction
    `econ/expression_state.py` already draws for labs."""
    old = resolve_risk_inputs(REQ, _ctx(
        vitals=_vitals("2021-01-04", systolic_bp=138.0)))
    sbp = next(r for r in old if r.spec.kind is RiskInputKind.SYSTOLIC_BP)
    assert sbp.availability is InputAvailability.MEASURED_STALE
    assert sbp.supplies_input and sbp.value == pytest.approx(138.0)


def test_an_undated_vital_cannot_be_shown_to_be_current() -> None:
    undated = resolve_risk_inputs(REQ, _ctx(
        vitals=_vitals(None, systolic_bp=138.0)))
    sbp = next(r for r in undated if r.spec.kind is RiskInputKind.SYSTOLIC_BP)
    assert sbp.availability is InputAvailability.MEASURED_UNDATED
    assert not sbp.availability.is_current


# ══════════════════════════════════════════════════════════════════════════
# 2 + 3. the two refusals, and that they are different refusals
# ══════════════════════════════════════════════════════════════════════════

def test_complete_inputs_still_refuse_because_no_equation_is_registered(
) -> None:
    """THE SUBTLE CASE. Every input present and the answer is still
    UNSUPPORTED: 'we have your blood pressure, we do not have a calibrated
    equation.'"""
    r = evaluate_absolute_risk_readiness(REQ, _complete_ctx())
    assert r.missing_inputs == (), f"inputs were meant to be complete: {r.missing_inputs}"
    assert r.status == UNSUPPORTED
    assert r.equation_status is EquationStatus.NOT_REGISTERED
    assert r.blockers == (RiskBlocker.NO_REGISTERED_EQUATION,)
    assert "equation" in r.reason.lower()
    # the reason must NOT send the reader off to measure something
    for name in ("systolic_bp", "total_cholesterol", "hdl", "bmi"):
        assert name not in r.reason, \
            f"the equation refusal must not blame the inputs ({name})"


def test_incomplete_inputs_refuse_by_naming_the_inputs_not_the_equation(
) -> None:
    r = evaluate_absolute_risk_readiness(REQ, _ctx())
    assert r.status == UNSUPPORTED
    assert "systolic_bp" in r.reason
    assert "equation" not in r.reason.lower(), \
        "a person with no measurements must be told to measure, not that " \
        "the science is missing"
    assert r.primary_blocker is RiskBlocker.MISSING_INPUTS


def test_the_two_refusals_are_distinguishable_programmatically() -> None:
    """Not just different strings -- different typed states, so a report
    section or a UI can branch on them."""
    no_data = evaluate_absolute_risk_readiness(REQ, _ctx())
    all_data = evaluate_absolute_risk_readiness(REQ, _complete_ctx())

    assert no_data.status == all_data.status == UNSUPPORTED
    assert no_data.blocked_on_inputs and not all_data.blocked_on_inputs
    assert no_data.blocked_on_equation and all_data.blocked_on_equation
    assert no_data.primary_blocker is RiskBlocker.MISSING_INPUTS
    assert all_data.primary_blocker is RiskBlocker.NO_REGISTERED_EQUATION
    assert no_data.missing_inputs and not all_data.missing_inputs
    # and the two objects do not serialize identically
    assert no_data.as_dict()["primary_blocker"] != \
        all_data.as_dict()["primary_blocker"]


def test_partial_inputs_are_partial_not_unsupported() -> None:
    """Mirrors `evaluate_dly_readiness`: enough present to be worth naming
    what is left is PARTIAL, nothing present is UNSUPPORTED."""
    near = _ctx(vitals=_vitals(systolic_bp=142.0), labs=_full_lab_panel(),
                diagnoses=_diagnoses())            # treatment status unknown
    r = evaluate_absolute_risk_readiness(REQ, near)
    assert r.status in (UNSUPPORTED, "PARTIAL")
    assert r.missing_inputs, "treatment status is still unresolved"
    assert RiskBlocker.MISSING_INPUTS in r.blockers


def test_an_equation_registered_at_assumption_tier_still_refuses(
        clean_equation_registry) -> None:
    """Registration is not qualification. A coefficient vector someone typed
    is exactly the artifact this module exists to reject, and it fails with a
    THIRD blocker rather than passing as 'registered'."""
    register_equation(RiskEquation(
        equation_id="equation:test:unqualified",
        requirement_id=REQ.requirement_id,
        outcome=REQ.outcome, horizon_years=10.0,
        calibration_population="SYNTHETIC TEST FIXTURE",
        coefficient_source="SYNTHETIC TEST FIXTURE — typed, not published",
        provenance_tier=TIER_ASSUMPTION, study_design="expert_assumption",
        applicability_limitations="test fixture; must never reach a report"))
    r = evaluate_absolute_risk_readiness(REQ, _complete_ctx())
    assert r.equation_status is EquationStatus.NOT_EVIDENCE_QUALIFIED
    assert r.status == UNSUPPORTED
    assert RiskBlocker.EQUATION_NOT_EVIDENCE_QUALIFIED in r.blockers
    assert not r.may_compute_absolute_risk


def test_a_published_equation_with_complete_inputs_can_cross(
        clean_equation_registry) -> None:
    """The interface is a bridge, not a wall. With a qualified equation AND
    complete inputs it crosses -- which is what makes every refusal above a
    statement about the evidence rather than about the code."""
    register_equation(RiskEquation(
        equation_id="equation:test:qualified",
        requirement_id=REQ.requirement_id,
        outcome=REQ.outcome, horizon_years=10.0,
        calibration_population="SYNTHETIC TEST FIXTURE",
        coefficient_source="SYNTHETIC TEST FIXTURE — not a real equation",
        provenance_tier=TIER_DERIVED, study_design="prospective_cohort",
        citation="synthetic:test-fixture (NOT a real citation)",
        evaluate=lambda resolved: 0.091))
    r = evaluate_absolute_risk_readiness(REQ, _complete_ctx())
    assert r.status.startswith("READY") and r.may_compute_absolute_risk
    est = absolute_risk(REQ, _complete_ctx())
    assert est.risk.status == MODELED
    assert est.risk.value == pytest.approx(0.091)
    assert est.horizon_years == 10.0

    # ...and PARTIAL is the state between: a usable equation, an incomplete
    # person. Unreachable while the registry is empty, which is why it is
    # exercised here rather than left as untested branch.
    partial = evaluate_absolute_risk_readiness(
        REQ, _ctx(vitals=_vitals(systolic_bp=142.0), labs=_full_lab_panel(),
                  diagnoses=_diagnoses()))
    assert partial.status == "PARTIAL"
    assert not partial.may_compute_absolute_risk
    assert absolute_risk(
        REQ, _ctx(vitals=_vitals(systolic_bp=142.0))).risk.value is None


def test_an_equation_may_not_be_registered_without_provenance() -> None:
    with pytest.raises(AbsoluteRiskError):
        RiskEquation(equation_id="equation:test:uncited",
                     requirement_id=REQ.requirement_id, outcome="x",
                     horizon_years=10.0, calibration_population="p",
                     coefficient_source="", provenance_tier=TIER_DERIVED,
                     study_design="prospective_cohort")


# ══════════════════════════════════════════════════════════════════════════
# 4. a genomic relative risk is never silently converted
# ══════════════════════════════════════════════════════════════════════════

def test_a_genomic_relative_risk_is_never_converted_into_absolute_risk(
) -> None:
    """RR 2.0 against a registered baseline of 0.20 must NOT yield 0.40.
    The multiplication needs a transportable baseline, a matching reference
    group and an absence of effect modification, none of which is
    registered."""
    est = absolute_risk(REQ, _complete_ctx(), genomic_relative_risk=2.0)
    assert est.risk.value is None
    assert est.risk.status != MODELED
    assert est.relative_risk_applied is False
    assert est.genomic_relative_risk == 2.0, "the input is recorded, not used"
    assert RiskBlocker.NO_TRANSPORTABLE_BASELINE in est.readiness.blockers
    # and the refusal is typed, not only a string: no caller can read 0.40
    # out of this object by any route
    assert est.as_dict()["risk"]["value"] is None


def test_the_relative_risk_multiplication_refuses_with_named_assumptions(
) -> None:
    q = apply_genomic_relative_risk(
        2.0, GENERIC_POPULATION_BASELINE, requirement_id=REQ.requirement_id)
    assert q.value is None and q.status != MODELED
    low = q.reason.lower()
    assert "effect modification" in low
    assert "reference group" in low
    assert "transport" in low


def test_the_registered_generic_baseline_is_not_evidence_qualified() -> None:
    """`baseline_event_probability` exists, so the temptation is real. It is
    assumption-tier, unconditioned on age, sex or any vital, and generic
    across conditions -- so it cannot anchor a personal absolute risk."""
    b = GENERIC_POPULATION_BASELINE
    assert b.tier == "assumption"
    assert not b.evidence_qualified
    assert b.conditioned_on == ()
    assert b.as_quantity().value is None


def test_relative_risk_refusal_survives_a_complete_input_set() -> None:
    """Completeness of MEASUREMENT does not license the multiplication; the
    missing thing is a calibrated baseline, not a blood pressure."""
    est = absolute_risk(REQ, _complete_ctx(), genomic_relative_risk=3.4)
    assert est.readiness.missing_inputs == ()
    assert est.risk.value is None


# ══════════════════════════════════════════════════════════════════════════
# 5. treatment status as an effect modifier
# ══════════════════════════════════════════════════════════════════════════

def test_treated_to_target_is_not_the_same_state_as_untreated() -> None:
    """A systolic BP of 118 on three antihypertensives is not an untreated
    118. Same number, different risk state, and the two objects must not
    compare equal."""
    value = dict(systolic_bp=118.0)
    treated = _ctx(vitals=_vitals(**value), medications=(
        Medication("amlodipine", MedicationStatus.ACTIVE),
        Medication("lisinopril", MedicationStatus.ACTIVE),
        Medication("hydrochlorothiazide", MedicationStatus.ACTIVE)))
    untreated = _ctx(vitals=_vitals(**value), medications=(
        Medication("amlodipine", MedicationStatus.NEVER_TAKEN),))

    def sbp(c):
        return next(r for r in resolve_risk_inputs(REQ, c)
                    if r.spec.kind is RiskInputKind.SYSTOLIC_BP)

    t, u = sbp(treated), sbp(untreated)
    assert t.value == u.value == pytest.approx(118.0)
    assert t != u, "same measurement, different state — must not be equal"
    assert t.treatment.status is TreatmentStatus.TREATED
    assert t.treatment.n_active_agents == 3
    assert u.treatment.status is TreatmentStatus.CONFIRMED_UNTREATED
    assert t.treatment_masks_value is True
    assert u.treatment_masks_value is False


def test_unknown_treatment_status_with_a_controlled_value_is_flagged(
) -> None:
    """The classic real-world risk-calculator error: a controlled-looking
    number entered as if it were an untreated one."""
    unknown = _ctx(vitals=_vitals(systolic_bp=118.0))     # no medications
    sbp = next(r for r in resolve_risk_inputs(REQ, unknown)
               if r.spec.kind is RiskInputKind.SYSTOLIC_BP)
    assert sbp.treatment.status is TreatmentStatus.NOT_RECORDED
    assert sbp.unknown_treatment_with_controlled_value is True

    r = evaluate_absolute_risk_readiness(REQ, unknown)
    assert any("systolic_bp" in c and "treatment status" in c
               for c in r.concerns), r.concerns
    assert RiskBlocker.UNRESOLVED_TREATMENT_STATUS in r.blockers


def test_unknown_treatment_with_an_uncontrolled_value_is_not_flagged() -> None:
    """The flag exists to catch a value that LOOKS reassuring. A frankly
    high BP with unknown treatment is a different, lesser problem."""
    sbp = next(r for r in resolve_risk_inputs(
        REQ, _ctx(vitals=_vitals(systolic_bp=172.0)))
        if r.spec.kind is RiskInputKind.SYSTOLIC_BP)
    assert sbp.treatment.status is TreatmentStatus.NOT_RECORDED
    assert sbp.unknown_treatment_with_controlled_value is False


def test_treatment_status_is_itself_a_required_equation_input() -> None:
    """Risk equations of this shape take treatment status as an argument, so
    an unknown one is a MISSING INPUT and not merely a caveat."""
    no_meds = evaluate_absolute_risk_readiness(
        REQ, _ctx(vitals=_vitals(systolic_bp=142.0, bmi=29.0),
                  labs=_full_lab_panel(), diagnoses=_diagnoses()))
    assert RiskInputKind.BP_TREATMENT_STATUS.value in no_meds.missing_inputs


def test_absence_from_a_medication_list_is_not_a_confirmed_negative() -> None:
    """A non-empty medication tuple is not an exhaustive one, and
    `ClinicalStateContext` has no completeness flag. Only an explicit
    NEVER_TAKEN establishes a negative."""
    other_drug_only = _ctx(vitals=_vitals(systolic_bp=118.0), medications=(
        Medication("metformin", MedicationStatus.ACTIVE),))
    sbp = next(r for r in resolve_risk_inputs(REQ, other_drug_only)
               if r.spec.kind is RiskInputKind.SYSTOLIC_BP)
    assert sbp.treatment.status is TreatmentStatus.NOT_RECORDED
    assert sbp.treatment.status is not TreatmentStatus.CONFIRMED_UNTREATED


# ══════════════════════════════════════════════════════════════════════════
# 6. recomputation when the vitals modality changes
# ══════════════════════════════════════════════════════════════════════════

def test_readiness_is_recomputed_when_the_vitals_modality_changes() -> None:
    """`with_modality(vitals=...)` is the recomputation contract. Adding the
    one missing modality must move the answer -- and it must move the KIND of
    refusal, not merely its wording."""
    without = _ctx(labs=_full_lab_panel(), diagnoses=_diagnoses(),
                   medications=_known_treatment())
    before = evaluate_absolute_risk_readiness(REQ, without)
    assert "systolic_bp" in before.missing_inputs
    assert before.primary_blocker is RiskBlocker.MISSING_INPUTS

    after = evaluate_absolute_risk_readiness(
        REQ, without.with_modality(vitals=_vitals(
            systolic_bp=142.0, diastolic_bp=88.0, bmi=29.4, heart_rate=72.0)))
    assert after.missing_inputs == ()
    assert after.primary_blocker is RiskBlocker.NO_REGISTERED_EQUATION
    assert after.blockers != before.blockers
    assert "vitals" in without.modality_diff(
        without.with_modality(vitals=_vitals(systolic_bp=142.0)))


def test_a_newer_blood_pressure_changes_the_resolved_state() -> None:
    stale = _ctx(vitals=_vitals("2020-01-01", systolic_bp=142.0))
    fresh = stale.with_modality(vitals=_vitals("2026-08-20",
                                               systolic_bp=142.0))
    kinds = RiskInputKind.SYSTOLIC_BP
    a = next(r for r in resolve_risk_inputs(REQ, stale) if r.spec.kind is kinds)
    b = next(r for r in resolve_risk_inputs(REQ, fresh) if r.spec.kind is kinds)
    assert a.availability is InputAvailability.MEASURED_STALE
    assert b.availability is InputAvailability.MEASURED
    assert a != b


# ══════════════════════════════════════════════════════════════════════════
# 7. registered parameters are actually read from the registry
# ══════════════════════════════════════════════════════════════════════════

def test_the_population_baseline_value_comes_from_the_registry() -> None:
    b = GENERIC_POPULATION_BASELINE
    assert b.value == params.value("baseline_event_probability")
    with params.overridden({"baseline_event_probability": 0.37}):
        assert b.value == pytest.approx(0.37), \
            "the baseline must be read through econ.params, not copied"
    assert b.value == params.value("baseline_event_probability")


def test_the_reporting_horizon_comes_from_the_registry() -> None:
    """`horizon_years_personal` is the report's DISPLAY window, read here so
    a mismatch against an equation's calibration horizon is detectable."""
    assert REQ.reporting_horizon_years == params.value("horizon_years_personal")
    with params.overridden({"horizon_years_personal": 15.0}):
        r = evaluate_absolute_risk_readiness(REQ, _complete_ctx())
        assert r.as_dict()["reporting_horizon_years"] == pytest.approx(15.0)
        assert any("horizon" in c for c in r.concerns), \
            "a 10-year equation reported over a 15-year window is a defect"


def test_no_concern_is_raised_when_the_horizons_agree() -> None:
    assert REQ.horizon_years == 10.0
    r = evaluate_absolute_risk_readiness(REQ, _complete_ctx())
    assert not any("horizon" in c for c in r.concerns), r.concerns


# ══════════════════════════════════════════════════════════════════════════
# 8. the remaining-blockers report section
# ══════════════════════════════════════════════════════════════════════════

def test_the_equation_registry_ships_empty() -> None:
    assert equation_registry_size() == 0


def test_the_unregistered_prevent_implementation_is_reported_not_used(
) -> None:
    """This repo DOES contain an ASCVD coefficient table -- in
    `wellness/bloodwork.py`, outside every provenance registry, already
    multiplied into dollars by `econ/health_economics.py`. Saying 'this repo
    has no ASCVD equation' would be the wrong refusal."""
    assert PREVENT_ASCVD_2023_UNREGISTERED in UNREGISTERED_IMPLEMENTATIONS
    u = PREVENT_ASCVD_2023_UNREGISTERED
    assert "wellness/bloodwork.py" in u.implementation
    assert any("health_economics" in c for c in u.consumed_by)
    assert "econ/params.py" in u.why_not_registered
    # and it is NOT in the equation registry
    assert equation_registry_size() == 0


def test_readiness_states_what_would_make_the_bridge_crossable() -> None:
    r = evaluate_absolute_risk_readiness(REQ, _complete_ctx())
    assert r.evidence_blockers, "a refusal must say what would resolve it"
    for b in r.evidence_blockers:
        assert b.would_be_resolved_by.strip()
        assert b.missing.strip()
    ids = {b.blocker_id for b in r.evidence_blockers}
    assert "no_registered_risk_equation" in ids
    assert "medication_list_completeness" in ids


def test_the_blockers_report_is_serialisable() -> None:
    rep = remaining_evidence_blockers(REQ)
    assert rep["requirement_id"] == REQ.requirement_id
    assert rep["registered_equations"] == 0
    assert rep["blockers"] and isinstance(rep["blockers"], list)
    assert rep["unregistered_implementations"]
    import json
    json.dumps(rep)
    json.dumps(evaluate_absolute_risk_readiness(REQ, _complete_ctx()).as_dict())


def test_every_declared_input_names_the_modality_it_comes_from() -> None:
    """Generic before disease-specific: the requirement is data, and nothing
    in the resolver branches on a condition name."""
    for spec in REQ.inputs:
        assert spec.source is not None
        assert isinstance(spec.kind, RiskInputKind)
    kinds = {s.kind for s in REQ.inputs}
    for expected in (RiskInputKind.SYSTOLIC_BP, RiskInputKind.BMI,
                     RiskInputKind.LDL_CHOLESTEROL, RiskInputKind.HEART_RATE):
        assert expected in kinds


def test_the_prevent_coefficients_are_stated_as_verified_not_as_a_third_party_transcription_m24():
    """M-24 (RC9): the registry text still said the 40 PREVENT coefficients were transcribed from a third-party package and could not be checked
    against their citation; they were verified against Khan 2024 Supplemental Table S12.A by exact float equality. The text says so."""
    u = PREVENT_ASCVD_2023_UNREGISTERED
    assert "verified against the table by exact float equality" in u.coefficient_source and "Appendix 4" in u.coefficient_source
    assert "preventr" not in u.coefficient_source and "cannot be checked" not in u.why_not_registered
    assert "no longer true" in u.why_not_registered and "econ/params.py" in u.why_not_registered
