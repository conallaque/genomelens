# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Vitals -> absolute risk: the bridge, and why it currently carries nothing.

    genomic relative risk   IS NOT   absolute clinical risk

A relative risk is a multiplier with no units and no denominator. An absolute
risk is a probability, over a stated horizon, in a stated population. Turning
the first into the second means multiplying by a baseline, and that step is
valid only if no effect modification exists between the genotype and the
baseline's covariates, if the baseline transports to this person, and if the
reference group the ratio was estimated against is the same one the baseline
describes. None of those three is registered anywhere in this repository.

WHAT THE PARAMETER REGISTRY ACTUALLY HOLDS, counted against the inputs an
absolute-risk equation needs (`econ/params.py`, 72 entries):

    baseline event probability, unconditioned     3  all generic
                                                     (`baseline_event_probability` 0.20,
                                                      assumption; plus dementia,
                                                      Parkinson's)
    absolute risk conditioned on a MEASUREMENT    1  `prediabetes_progression_10yr`
                                                     0.35, derived — and its
                                                     conditioning measurement is a
                                                     LAB (glucose/HbA1c), not a vital
    absolute risk conditioned on a VITAL SIGN     0
    risk-equation coefficient vector              0
    baseline stratified by age or sex             0
    treatment status as an effect modifier        0
    competing risk                                0

The single registry entry that mentions a vital at all is
`actionable_rrr_alzheimer` (0.11, SPRINT MIND), and it is a TREATMENT EFFECT
for an intervention defined by a blood-pressure target — it says what happens
when you lower an SBP, never what the risk is at one. So in this registry
vitals reach the economics through intervention eligibility, not through
baseline risk. That asymmetry is the finding, and this module is built to
report it rather than paper over it.

THE ONE THING THAT WOULD BE WORSE THAN REFUSING. Writing a Framingham or
ASCVD coefficient vector from memory. It would produce percentages that look
right, cannot be audited, and would be multiplied into dollars three modules
downstream. Note carefully that this repo is NOT free of that hazard already:
`wellness/bloodwork.py::prevent_ascvd_10yr` carries a full AHA PREVENT 2023
coefficient table, and `econ/health_economics.py` multiplies its output by
`coi_mace` and `statin_rrr_primary` to book avoided cost. Those coefficients
appear in no provenance registry — not `econ/params.py`, not
`econ/survival_evidence.py`. They are recorded below as
`PREVENT_ASCVD_2023_UNREGISTERED` so that the refusal here says the true
thing ("the equation in this repo is unregistered and already priced")
instead of the comfortable false thing ("this repo has no equation").

TWO FAILURES THAT MUST NOT SHARE A MESSAGE. They send the reader in opposite
directions:

    missing inputs    "we do not know your blood pressure"       -> go measure
    missing equation  "we know your blood pressure and we have   -> nothing the
                       no calibrated equation to put it into"       person can do

`RiskBlocker` makes them separate typed states, `primary_blocker` picks which
one the reason speaks about, and both remain visible in `blockers`.

DESIGN VOCABULARY is deliberately the one in `econ/survival_evidence.py`:
READY / PARTIAL / UNSUPPORTED, `provenance_tier` kept orthogonal to
`study_design`, `evidence_qualified` excluding assumption tier, a `concerns`
list, and a `may_compute_*` flag that is stricter than `status`. The two
gates are the same gate applied to different evidence, and should read that
way.
"""
from __future__ import annotations
# Restructure Phase 5: `econ.absolute_risk_bridge` (the old name) is an alias of this module; registering it before anything else
# runs keeps an import of the old name that happens while this module loads (an import cycle) working as before.
import sys as _sys  # noqa: E402
if __name__ != "__main__":   # run as a script, it stays a separate copy, as before
    _sys.modules["econ.absolute_risk_bridge"] = _sys.modules[__name__]
    setattr(_sys.modules["econ"], "absolute_risk_bridge", _sys.modules[__name__])

from collections.abc import Callable
from dataclasses import dataclass
from datetime import date
from enum import Enum

from core.clinical_measurement import (STALE_AFTER_DAYS,
                                       measurement_from_lab_value)
from core.clinical_state_context import (ClinicalStateContext,
                                         DiagnosisStatus, MedicationStatus)
from econ.parameters import params
from econ.methods.survival_evidence import (ASCERTAINMENT_PRONE,
                                    EVIDENCE_QUALIFIED_TIERS, PARTIAL,
                                    STUDY_DESIGNS, TIER_ASSUMPTION, TIERS,
                                    UNSUPPORTED)
from econ.research.value_of_knowing_earlier import (Quantity, modeled, refused,
                                           unsupported)

READY = "READY_FOR_ABSOLUTE_RISK"
"""Deliberately not the string `survival_evidence.READY` ("READY_FOR_DLY").
Two gates, two subjects; a shared constant would let a report claim one
readiness on the strength of the other."""


class AbsoluteRiskError(Exception):
    """A risk equation that cannot be trusted to produce a probability."""


# ══════════════════════════════════════════════════════════════════════════
# What an equation needs, and where it would come from
# ══════════════════════════════════════════════════════════════════════════


class InputSource(Enum):
    """Which modality of `ClinicalStateContext` supplies an input.

    Control flow dispatches on THIS and on nothing else. No resolver branches
    on a condition name, so adding a second equation adds data, not code.
    """

    DEMOGRAPHIC = "demographic"
    VITAL = "vital"
    LAB = "lab"
    DIAGNOSIS = "diagnosis"
    MEDICATION = "medication"
    BEHAVIOR = "behavior"
    """Smoking, alcohol, activity. `ClinicalStateContext` has no behavioral
    modality, so these resolve BY PROXY from the diagnosis list and say so.
    A proxy that does not announce itself is how "no tobacco diagnosis"
    becomes "non-smoker"."""


class RiskInputKind(Enum):
    """The quantities absolute-risk equations of any family ask for.

    Values match the canonical spelling of the modality that supplies them --
    `VITAL_KINDS` entries and `wellness.bloodwork` biomarker ids -- so a
    missing-input message names something the reader can go and measure.
    """

    AGE = "age"
    SEX = "sex"
    SYSTOLIC_BP = "systolic_bp"
    DIASTOLIC_BP = "diastolic_bp"
    BMI = "bmi"
    HEART_RATE = "heart_rate"
    WAIST = "waist_cm"
    TOTAL_CHOLESTEROL = "total_cholesterol"
    HDL_CHOLESTEROL = "hdl"
    LDL_CHOLESTEROL = "ldl"
    NON_HDL_CHOLESTEROL = "non_hdl"
    EGFR = "egfr"
    HBA1C = "hba1c"
    DIABETES_STATUS = "diabetes_status"
    SMOKING_STATUS = "smoking_status"
    BP_TREATMENT_STATUS = "bp_treatment_status"
    LIPID_TREATMENT_STATUS = "lipid_treatment_status"


@dataclass(frozen=True)
class TreatmentClass:
    """A group of agents whose presence changes what a measured value means.

    DETECTION ONLY. This carries no effect size and never will: how much a
    given regimen lowers an SBP, and by how much that changes event risk, are
    both unregistered. The class exists so that "118 on three
    antihypertensives" and "untreated 118" become different objects, which is
    the minimum needed to stop them being averaged together.
    """

    class_id: str
    ingredients: tuple[str, ...]
    modifies: str = ""
    exhaustive: bool = False
    """Always False. The tuple is a detection list, not a formulary, and a
    drug outside it must fail to match rather than be assumed absent."""


@dataclass(frozen=True)
class RiskInputSpec:
    """One input an equation requires, and the modality that supplies it."""

    kind: RiskInputKind
    source: InputSource
    key: str = ""
    """Vital kind, biomarker id or diagnosis term. Empty for demographics,
    where the field name is implied by `kind`."""

    required: bool = True
    treatment_class: TreatmentClass | None = None
    """Set on a MEASURED input when treatment modifies its meaning (an SBP),
    and on a MEDICATION input when treatment status IS the input (`bpTx`).
    Both are needed: the first makes the value interpretable, the second is
    an argument the equation literally takes."""

    max_age_days: int = STALE_AFTER_DAYS
    """Reuses the lab staleness policy rather than declaring a second one.
    A blood pressure from 2019 is not this person's blood pressure."""

    def __post_init__(self) -> None:
        needs_key = (InputSource.VITAL, InputSource.LAB,
                     InputSource.DIAGNOSIS, InputSource.BEHAVIOR)
        if self.source in needs_key and not self.key.strip():
            raise AbsoluteRiskError(
                f"{self.kind.value}: source {self.source.value} requires a "
                f"key naming the measurement or condition to look up")
        if self.source is InputSource.MEDICATION and not self.treatment_class:
            raise AbsoluteRiskError(
                f"{self.kind.value}: a medication-sourced input requires a "
                f"treatment_class; there is nothing else to resolve it from")


@dataclass(frozen=True)
class RiskEquationRequirement:
    """The input contract of an absolute-risk model, stated as data.

    Declaring WHICH inputs an equation needs is not inventing coefficients,
    and the distinction is the reason this type can exist while no equation
    can. A requirement is auditable on its own: a reviewer can check that a
    Framingham-shaped model wants age, sex, SBP, total cholesterol, HDL,
    smoking, diabetes and treatment status without anyone committing to what
    the model does with them.
    """

    requirement_id: str
    outcome: str
    horizon_years: float | None = None
    """The horizon an equation for this requirement must be CALIBRATED for. Declared, never sourced. `None`
    means unstated, which is itself a blocker: a probability with no horizon is not a probability."""

    population: str = ""
    inputs: tuple[RiskInputSpec, ...] = ()

    reporting_horizon_param: str = "horizon_years_personal"
    """A registry key, read at use. NOT the same quantity as
    `horizon_years`: `econ/params.py` documents `horizon_years_personal` as
    the report's DISPLAY window ("chosen for interpretability", the Markov
    model "runs to age 100 internally and is truncated to this window").
    Binding an equation's calibration horizon to a display constant is
    exactly the plausible-looking 10 this module exists to catch, so the two
    are held separately and a disagreement is reported as a concern."""

    @property
    def required_inputs(self) -> tuple[RiskInputSpec, ...]:
        return tuple(s for s in self.inputs if s.required)

    @property
    def reporting_horizon_years(self) -> float | None:
        """The display window, read through the registry so a sensitivity
        override moves it."""
        if not self.reporting_horizon_param:
            return None
        try:
            return float(params.value(self.reporting_horizon_param))
        except KeyError:
            return None

    @property
    def horizons_agree(self) -> bool | None:
        """None when either horizon is unknown -- which is not agreement."""
        rep = self.reporting_horizon_years
        if self.horizon_years is None or rep is None:
            return None
        return abs(self.horizon_years - rep) < 1e-9

    def as_dict(self) -> dict:
        return {"requirement_id": self.requirement_id,
                "outcome": self.outcome,
                "horizon_years": self.horizon_years,
                "population": self.population,
                "reporting_horizon_param": self.reporting_horizon_param,
                "reporting_horizon_years": self.reporting_horizon_years,
                "horizons_agree": self.horizons_agree,
                "inputs": [{"kind": s.kind.value, "source": s.source.value,
                            "key": s.key, "required": s.required,
                            "treatment_class": (s.treatment_class.class_id
                                                if s.treatment_class else "")}
                           for s in self.inputs]}


# ══════════════════════════════════════════════════════════════════════════
# Treatment status: an effect modifier, not a footnote
# ══════════════════════════════════════════════════════════════════════════


class TreatmentStatus(Enum):
    """Whether a measured value is being held where it is by a drug.

    THE ERROR THIS PREVENTS is the commonest one made with risk calculators in clinic: entering a
    treated-to-target systolic BP of 118 into a field that means "untreated systolic BP". The person's risk
    state includes the three drugs holding that number down, and a calculator that does not ask returns the
    risk of someone who never needed them.
    """

    NOT_RECORDED = "not_recorded"
    """Nobody wrote it down. NOT the same as untreated, and the default."""

    CONFIRMED_UNTREATED = "confirmed_untreated"
    """An agent of this class is EXPLICITLY recorded as never taken, and none is recorded as current or past.

    Deliberately strict. Absence from a medication list does not qualify: `ClinicalStateContext.medications`
    is a tuple with no completeness assertion, so a list containing only metformin proves nothing about
    antihypertensives. Only `MedicationStatus.NEVER_TAKEN` is a negative.
    """

    TREATED = "treated"
    DISCONTINUED = "discontinued"
    """Exposed in the past, not now. Neither treated nor cleanly untreated: the measured value is current, the
    drug effect is not, and a washout period nobody recorded sits between them."""

    @property
    def is_unknown(self) -> bool:
        return self is TreatmentStatus.NOT_RECORDED

    @property
    def is_established(self) -> bool:
        """Whether an equation taking a treatment flag could be fed."""
        return self in (TreatmentStatus.TREATED,
                        TreatmentStatus.CONFIRMED_UNTREATED)


@dataclass(frozen=True)
class TreatmentState:
    """Resolved treatment status for one class, with the agents behind it."""

    class_id: str
    status: TreatmentStatus = TreatmentStatus.NOT_RECORDED
    active_agents: tuple[str, ...] = ()
    explicit_negatives: tuple[str, ...] = ()

    @property
    def n_active_agents(self) -> int:
        """Regimen intensity as a count, which is all this repo can honestly say. Three agents at target is a
        different risk state from one, and the direction is known even though the magnitude is not."""
        return len(self.active_agents)

    @property
    def is_unknown(self) -> bool:
        return self.status.is_unknown

    def as_dict(self) -> dict:
        return {"class_id": self.class_id, "status": self.status.value,
                "active_agents": list(self.active_agents),
                "n_active_agents": self.n_active_agents,
                "explicit_negatives": list(self.explicit_negatives)}


def _resolve_treatment(cls: TreatmentClass,
                       ctx: ClinicalStateContext) -> TreatmentState:
    """Match a detection list against the medications modality.

    Matches are deduplicated on the CONTEXT's ingredient string, not on the class entry:
    `ClinicalStateContext.medication()` matches on containment in both directions, so a combination product would
    otherwise be counted once per component and inflate the agent count. Past exposure to one agent outranks an
    explicit never-taken record for another: a person who stopped lisinopril is not cleanly untreated for having
    never taken amlodipine.
    """
    active: dict[str, None] = {}
    negatives: dict[str, None] = {}
    past: dict[str, None] = {}
    for ingredient in cls.ingredients:
        m = ctx.medication(ingredient)
        if m is None:
            continue
        if m.status.is_current:
            active[m.ingredient] = None
        elif m.status is MedicationStatus.NEVER_TAKEN:
            negatives[m.ingredient] = None
        elif m.status in (MedicationStatus.HISTORICAL,
                          MedicationStatus.DISCONTINUED):
            past[m.ingredient] = None
    if active:
        status = TreatmentStatus.TREATED
    elif past:
        status = TreatmentStatus.DISCONTINUED
    elif negatives:
        status = TreatmentStatus.CONFIRMED_UNTREATED
    else:
        status = TreatmentStatus.NOT_RECORDED
    return TreatmentState(cls.class_id, status, tuple(active),
                          tuple(negatives))


# ══════════════════════════════════════════════════════════════════════════
# Resolving one input against the canonical context
# ══════════════════════════════════════════════════════════════════════════


class InputAvailability(Enum):
    """Whether the context can supply this input, and on what terms.

    NOT_MEASURED is the member every other layer gets wrong. A person with no
    recorded blood pressure is not a person with a normal blood pressure, and
    an equation fed a population mean in that slot returns someone else's
    risk under this person's name.
    """

    MEASURED = "measured"
    MEASURED_STALE = "measured_stale"
    """Older than the spec's `max_age_days`. Resolves the input and says the
    evidence is old -- the treatment `econ/expression_state.py` already gives
    a stale ferritin."""

    MEASURED_UNDATED = "measured_undated"
    """A value with no date. `core/clinical_measurement.py` records that the
    common bloodwork snapshot carries no date at all, so this is frequent and
    cannot be shown to be current."""

    NOT_MEASURED = "not_measured"
    ASSERTED = "asserted"
    """A non-numeric input established from diagnoses, medications or
    demographics -- in either direction. A RULED_OUT diabetes diagnosis is an
    assertion, and a positive one for the equation's purposes."""

    NOT_ESTABLISHED = "not_established"
    """Nothing in the context settles it. The categorical twin of NOT_MEASURED, and equally not a negative."""

    @property
    def supplies_value(self) -> bool:
        return self in (InputAvailability.MEASURED,
                        InputAvailability.MEASURED_STALE,
                        InputAvailability.MEASURED_UNDATED,
                        InputAvailability.ASSERTED)

    @property
    def is_current(self) -> bool:
        return self in (InputAvailability.MEASURED,
                        InputAvailability.ASSERTED)

    @property
    def is_missing(self) -> bool:
        return self in (InputAvailability.NOT_MEASURED,
                        InputAvailability.NOT_ESTABLISHED)


@dataclass(frozen=True)
class ResolvedRiskInput:
    """One input, as the context can actually supply it."""

    spec: RiskInputSpec
    availability: InputAvailability
    value: float | None = None
    """None whenever the input is missing. Never a default, never a population mean, never zero."""

    measured_on: str | None = None
    interpretation: str = ""
    """The catalog's own classifier key (`optimal`, `high`, ...), empty when no reference range is registered
    for this quantity."""

    within_reference: bool | None = None
    """TRI-STATE ON PURPOSE. `wellness/bloodwork.py` registers ranges for systolic_bp, diastolic_bp and
    resting_hr but NOT for bmi or waist_cm, so a BMI genuinely cannot be called normal or abnormal here without
    a threshold nobody registered. None means "cannot be judged"; collapsing it to False would make the
    treatment flag below silently never fire."""

    treatment: TreatmentState | None = None
    detail: str = ""

    @property
    def supplies_input(self) -> bool:
        return self.availability.supplies_value

    @property
    def treatment_masks_value(self) -> bool:
        """The measured value understates the untreated state.

        True only when treatment is active AND the value is at target: a treated-but-still-high BP hides much
        less, and flagging it the same way would drown the case that matters.
        """
        return bool(self.treatment
                    and self.treatment.status is TreatmentStatus.TREATED
                    and self.within_reference is True)

    @property
    def unknown_treatment_with_controlled_value(self) -> bool | None:
        """THE DETECTABLE FORM OF THE CLASSIC ERROR.

        True when nobody recorded whether this person is on treatment and the number looks reassuring -- the
        exact combination that gets entered into a risk calculator as an untreated value. None when the
        question cannot be asked (no treatment class, or no registered reference range to judge "controlled"
        against).
        """
        if self.treatment is None or self.within_reference is None:
            return None
        if not self.treatment.is_unknown:
            return False
        return bool(self.within_reference)

    def as_dict(self) -> dict:
        return {"kind": self.spec.kind.value,
                "source": self.spec.source.value,
                "availability": self.availability.value,
                "value": self.value, "measured_on": self.measured_on,
                "interpretation": self.interpretation,
                "within_reference": self.within_reference,
                "supplies_input": self.supplies_input,
                "treatment": (self.treatment.as_dict()
                              if self.treatment else None),
                "treatment_masks_value": self.treatment_masks_value,
                "unknown_treatment_with_controlled_value":
                    self.unknown_treatment_with_controlled_value,
                "detail": self.detail}


def _normalise_sex(raw: str) -> str | None:
    s = (raw or "").strip().upper()[:1]
    return s if s in ("M", "F") else None


def _interpret(key: str, value: float, sex: str | None
               ) -> tuple[str, bool | None]:
    """Read a value against the EXISTING catalog, never a local threshold.

    Routed through `measurement_from_lab_value` so alias resolution is the
    one in `wellness/bloodwork.py` -- `heart_rate` lands on `resting_hr`
    there, and a second mapping here would be a second definition of it.
    An unrecognized quantity yields ("", None): unjudgeable, not normal.
    """
    m = measurement_from_lab_value(key, value)
    interp = m.interpret(sex)
    if interp is None:
        return "", None
    return interp.status, interp.within_reference


def _availability_for_age(age_days: int | None, max_age: int
                          ) -> InputAvailability:
    if age_days is None:
        return InputAvailability.MEASURED_UNDATED
    return (InputAvailability.MEASURED_STALE if age_days > max_age
            else InputAvailability.MEASURED)


def _resolve_one(spec: RiskInputSpec, ctx: ClinicalStateContext,
                 as_of: date, sex: str | None) -> ResolvedRiskInput:
    treatment = (_resolve_treatment(spec.treatment_class, ctx)
                 if spec.treatment_class else None)

    if spec.source is InputSource.DEMOGRAPHIC:
        if spec.kind is RiskInputKind.AGE:
            if ctx.age_years is None:
                return ResolvedRiskInput(spec, InputAvailability.NOT_ESTABLISHED,
                                         detail="no age on the context")
            return ResolvedRiskInput(spec, InputAvailability.ASSERTED,
                                     value=float(ctx.age_years))
        if sex is None:
            return ResolvedRiskInput(
                spec, InputAvailability.NOT_ESTABLISHED,
                detail=f"sex {ctx.sex!r} is not M or F; sex-specific "
                       f"coefficients cannot be selected")
        return ResolvedRiskInput(spec, InputAvailability.ASSERTED,
                                 detail=sex)

    if spec.source is InputSource.VITAL:
        v = ctx.vitals.latest(spec.key)
        if v is None:
            return ResolvedRiskInput(
                spec, InputAvailability.NOT_MEASURED, treatment=treatment,
                detail=f"{spec.key} was never measured — which is not the "
                       f"same as a normal {spec.key}")
        on = v.measured_on
        avail = _availability_for_age(
            None if on is None else (as_of - on).days, spec.max_age_days)
        status, within = _interpret(spec.key, v.value, sex)
        return ResolvedRiskInput(spec, avail, value=float(v.value),
                                 measured_on=v.timestamp,
                                 interpretation=status, within_reference=within,
                                 treatment=treatment)

    if spec.source is InputSource.LAB:
        m = ctx.labs.latest(spec.key)
        if m is None:
            return ResolvedRiskInput(
                spec, InputAvailability.NOT_MEASURED, treatment=treatment,
                detail=f"{spec.key} was never measured")
        avail = _availability_for_age(m.age_in_days(as_of), spec.max_age_days)
        interp = m.interpret(sex)
        return ResolvedRiskInput(
            spec, avail, value=float(m.value), measured_on=m.timestamp,
            interpretation=(interp.status if interp else ""),
            within_reference=(interp.within_reference if interp else None),
            treatment=treatment)

    if spec.source in (InputSource.DIAGNOSIS, InputSource.BEHAVIOR):
        proxy = (" (resolved by proxy from the diagnosis list; there is no "
                 "behavioral modality on ClinicalStateContext)"
                 if spec.source is InputSource.BEHAVIOR else "")
        d = ctx.diagnosis(spec.key)
        if d is None:
            return ResolvedRiskInput(
                spec, InputAvailability.NOT_ESTABLISHED, treatment=treatment,
                detail=f"nothing on the context establishes {spec.key} "
                       f"either way{proxy}")
        if d.status in (DiagnosisStatus.ACTIVE, DiagnosisStatus.HISTORY):
            return ResolvedRiskInput(spec, InputAvailability.ASSERTED,
                                     value=1.0, treatment=treatment,
                                     detail=f"{d.condition}: "
                                            f"{d.status.value}{proxy}")
        if d.status is DiagnosisStatus.RULED_OUT:
            return ResolvedRiskInput(spec, InputAvailability.ASSERTED,
                                     value=0.0, treatment=treatment,
                                     detail=f"{d.condition}: ruled out{proxy}")
        return ResolvedRiskInput(
            spec, InputAvailability.NOT_ESTABLISHED, treatment=treatment,
            detail=f"{d.condition}: {d.status.value} — neither present nor "
                   f"excluded{proxy}")

    # MEDICATION: treatment status is itself an equation argument.
    assert treatment is not None  # guaranteed by RiskInputSpec.__post_init__
    if treatment.status.is_established:
        return ResolvedRiskInput(
            spec, InputAvailability.ASSERTED,
            value=1.0 if treatment.status is TreatmentStatus.TREATED else 0.0,
            treatment=treatment,
            detail=(", ".join(treatment.active_agents)
                    or f"explicitly not taking: "
                       f"{', '.join(treatment.explicit_negatives)}"))
    return ResolvedRiskInput(
        spec, InputAvailability.NOT_ESTABLISHED, treatment=treatment,
        detail=f"{treatment.class_id} treatment status is "
               f"{treatment.status.value}; absence from a medication list is "
               f"not a confirmed negative")


def resolve_risk_inputs(requirement: RiskEquationRequirement,
                        ctx: ClinicalStateContext
                        ) -> tuple[ResolvedRiskInput, ...]:
    """Resolve every declared input against the canonical context.

    Reads `ClinicalStateContext` and nothing else -- no caller-supplied side
    channel -- for the reason `econ/expression_state.py` gives: a resolver
    with a private input path can claim behavior production does not have.
    """
    as_of = ctx.temporal.as_of
    sex = _normalise_sex(ctx.sex)
    return tuple(_resolve_one(s, ctx, as_of, sex) for s in requirement.inputs)


# ══════════════════════════════════════════════════════════════════════════
# The equation registry — empty, and that is the honest state
# ══════════════════════════════════════════════════════════════════════════


class EquationStatus(Enum):
    NOT_REGISTERED = "not_registered"
    NOT_EVIDENCE_QUALIFIED = "not_evidence_qualified"
    """Registered, and still unusable. Registration records provenance; it does not confer it. An assumption-tier
    coefficient vector is a typed, auditable guess -- which is the point -- but it cannot back a probability
    offered to a person."""

    REGISTERED = "registered"


@dataclass(frozen=True)
class RiskEquation:
    """A calibrated absolute-risk equation, fully attributed.

    Mirrors `survival_evidence.SurvivalParam`: `provenance_tier` says how the numbers entered this codebase,
    `study_design` says what kind of evidence they are, and the two stay orthogonal because a `published`
    equation can still have been fitted in a cohort that transports badly to a presymptomatic genomic population.

    `calibration_population` is mandatory for a sourced equation and is not decoration: an equation is a
    probability statement ABOUT a population, and the same coefficients applied to a different one are
    miscalibrated even when every input is correct. For the same reason an equation answers only the requirement
    it is registered against, over the horizon that requirement declares (`_equation_mismatch`).
    """

    equation_id: str
    requirement_id: str
    outcome: str
    horizon_years: float
    calibration_population: str
    coefficient_source: str
    provenance_tier: str
    study_design: str
    citation: str = ""
    recalibration: str = ""
    applicability_limitations: str = ""
    evaluate: Callable[[tuple[ResolvedRiskInput, ...]], float] | None = None
    """The implementation. Optional, because registering the PROVENANCE of an equation and implementing it are
    separate acts and the first is useful alone -- a registered equation with no implementation reports as
    evidence-qualified-but-uncomputable rather than silently absent."""

    def __post_init__(self) -> None:
        if self.provenance_tier not in TIERS:
            raise AbsoluteRiskError(
                f"{self.equation_id}: unknown tier {self.provenance_tier!r}")
        if self.study_design not in STUDY_DESIGNS:
            raise AbsoluteRiskError(
                f"{self.equation_id}: unknown study_design "
                f"{self.study_design!r}")
        if not self.horizon_years or self.horizon_years <= 0:
            raise AbsoluteRiskError(
                f"{self.equation_id}: a risk equation needs a positive "
                f"horizon; a probability over no stated period is not one")
        if self.provenance_tier in EVIDENCE_QUALIFIED_TIERS:
            for field_name in ("citation", "coefficient_source",
                               "calibration_population"):
                if not getattr(self, field_name).strip():
                    raise AbsoluteRiskError(
                        f"{self.equation_id}: tier {self.provenance_tier} "
                        f"requires {field_name} — a coefficient vector whose "
                        f"origin is unstated is the defect this registry "
                        f"exists to prevent")
        elif self.provenance_tier == TIER_ASSUMPTION \
                and not self.applicability_limitations.strip():
            raise AbsoluteRiskError(
                f"{self.equation_id}: an assumption-tier equation must state "
                f"its basis in `applicability_limitations`")

    @property
    def evidence_qualified(self) -> bool:
        return self.provenance_tier in EVIDENCE_QUALIFIED_TIERS

    @property
    def ascertainment_risk(self) -> bool:
        return self.study_design in ASCERTAINMENT_PRONE

    @property
    def status(self) -> EquationStatus:
        return (EquationStatus.REGISTERED if self.evidence_qualified
                else EquationStatus.NOT_EVIDENCE_QUALIFIED)

    def as_dict(self) -> dict:
        return {"equation_id": self.equation_id,
                "requirement_id": self.requirement_id,
                "outcome": self.outcome,
                "horizon_years": self.horizon_years,
                "calibration_population": self.calibration_population,
                "coefficient_source": self.coefficient_source,
                "provenance_tier": self.provenance_tier,
                "study_design": self.study_design,
                "citation": self.citation,
                "recalibration": self.recalibration,
                "applicability_limitations": self.applicability_limitations,
                "evidence_qualified": self.evidence_qualified,
                "ascertainment_risk": self.ascertainment_risk,
                "implemented": self.evaluate is not None}


_EQUATIONS: dict[str, RiskEquation] = {}
"""EMPTY IN PRODUCTION, and `test_the_equation_registry_ships_empty` holds it that way. Nothing is registered
here because nothing in this repository has the provenance to be: see `UNREGISTERED_IMPLEMENTATIONS`."""


def register_equation(eq: RiskEquation) -> RiskEquation:
    if eq.equation_id in _EQUATIONS:
        raise AbsoluteRiskError(f"duplicate equation id {eq.equation_id!r}")
    _EQUATIONS[eq.equation_id] = eq
    return eq


def get_equation(equation_id: str) -> RiskEquation | None:
    return _EQUATIONS.get(equation_id)


def equations_for(requirement_id: str) -> list[RiskEquation]:
    return [e for e in _EQUATIONS.values()
            if e.requirement_id == requirement_id]


def equation_registry_size() -> int:
    return len(_EQUATIONS)


@dataclass(frozen=True)
class UnregisteredEquation:
    """Absolute-risk code that exists in this repo outside every registry.

    Recording these is not pedantry. An unregistered equation is worse than
    an absent one: it produces numbers, the numbers look right, and nothing
    in the provenance machinery knows they were produced. `assumption_burden`
    in `econ/params.py` cannot count what was never registered.
    """

    implementation: str
    outcome: str
    horizon_years: float
    coefficient_source: str
    consumed_by: tuple[str, ...]
    why_not_registered: str

    def as_dict(self) -> dict:
        return {"implementation": self.implementation,
                "outcome": self.outcome,
                "horizon_years": self.horizon_years,
                "coefficient_source": self.coefficient_source,
                "consumed_by": list(self.consumed_by),
                "why_not_registered": self.why_not_registered}


PREVENT_ASCVD_2023_UNREGISTERED = UnregisteredEquation(
    implementation="wellness/bloodwork.py::prevent_ascvd_10yr "
                   "(_PREVENT_ASCVD_10YR, 20 sex-specific coefficients)",
    outcome="10-year atherosclerotic cardiovascular disease event",
    horizon_years=10.0,
    coefficient_source="AHA PREVENT 2023 base model, Khan et al. Circulation 2024;149:430-449, Supplemental Table S12.A: all 40 coefficients "
                       "verified against the table by exact float equality, and the Supplemental Appendix 4 worked example reproduced to every "
                       "printed digit (`econ/totals/health_economics.py` and `econ/research/prevent_chain.py` record the verification)",
    consumed_by=("wellness/bloodwork.py — emitted as the `prevent_ascvd` "
                 "clinical index",
                 "econ/health_economics.py:3350 — multiplied by coi_mace and "
                 "statin_rrr_primary to book an avoided-cost figure, and "
                 "used to set a 'high'/'moderate' confidence label at a "
                 "7.5% threshold",
                 "tools/chat.py:173 — surfaced to the user as a percentage"),
    why_not_registered=(
        "No entry in econ/params.py, so it carries no tier, no uncertainty "
        "range and no place in assumption_burden(); no SurvivalParam in "
        "econ/survival_evidence.py, so it declares no study design and no "
        "ascertainment risk; and no eGFR-availability or age-range guard "
        "reaches the economic consumer. The coefficients themselves ARE "
        "verified against the primary table (they were once transcribed from "
        "a third-party package, and that is no longer true), so the remaining "
        "links of the provenance chain, not the equation, are what keep the "
        "bridge closed: registering it here would make the bridge crossable "
        "before those links are in place."),
)

UNREGISTERED_IMPLEMENTATIONS = (PREVENT_ASCVD_2023_UNREGISTERED,)


# ══════════════════════════════════════════════════════════════════════════
# Population baselines, read from the parameter registry
# ══════════════════════════════════════════════════════════════════════════


@dataclass(frozen=True)
class PopulationBaseline:
    """A registered baseline event probability, and what it is not.

    Reads `econ/params.py` at use rather than copying a float, so a
    sensitivity override moves it and `tier` stays attached to the number.
    That attachment is the whole value: `baseline_event_probability` is 0.20,
    which is a perfectly usable figure right up until someone asks over what
    horizon, in whom, for which condition -- at which point the registry's
    own note answers "a generic stand-in for a quantity that genuinely varies
    by condition, age and sex".
    """

    parameter_key: str
    conditioned_on: tuple[str, ...] = ()
    """Covariates this baseline is stratified by. EMPTY for every baseline in
    this registry, which is precisely why none of them can be personalized by
    a blood pressure."""

    @property
    def param(self):
        return params.get(self.parameter_key)

    @property
    def value(self) -> float:
        return float(params.value(self.parameter_key))

    @property
    def tier(self) -> str:
        return self.param.tier

    @property
    def evidence_qualified(self) -> bool:
        return self.tier in EVIDENCE_QUALIFIED_TIERS

    def as_quantity(self) -> Quantity:
        """MODELED only if the registry tier earns it. Assumption tier does
        not -- a stated guess is honest and is still not evidence."""
        if not self.evidence_qualified:
            return unsupported(
                f"{self.parameter_key} is tier {self.tier!r}, unconditioned "
                f"on age, sex or any vital sign, and generic across "
                f"conditions; it cannot anchor a personal absolute risk")
        return modeled(self.value,
                        provenance=f"econ.params.{self.parameter_key}, "
                                   f"tier={self.tier}")

    def as_dict(self) -> dict:
        return {"parameter_key": self.parameter_key, "value": self.value,
                "tier": self.tier, "units": self.param.units,
                "conditioned_on": list(self.conditioned_on),
                "evidence_qualified": self.evidence_qualified}


GENERIC_POPULATION_BASELINE = PopulationBaseline("baseline_event_probability")
"""The registry's generic baseline. Named here so that the refusal below can
point at the specific parameter someone would otherwise reach for."""


# ══════════════════════════════════════════════════════════════════════════
# Blockers and readiness
# ══════════════════════════════════════════════════════════════════════════


class RiskBlocker(Enum):
    """Why the bridge cannot be crossed. Typed so a caller can branch."""

    MISSING_INPUTS = "missing_inputs"
    NO_REGISTERED_EQUATION = "no_registered_equation"
    EQUATION_NOT_EVIDENCE_QUALIFIED = "equation_not_evidence_qualified"
    EQUATION_NOT_APPLICABLE = "equation_not_applicable"
    """The equation was registered for another requirement, or calibrated for a horizon other than the one
    the requirement declares (or the requirement declares none): it answers a different question."""

    UNRESOLVED_TREATMENT_STATUS = "unresolved_treatment_status"
    """Raised only for the dangerous shape: a measured value that looks controlled with no record of whether
    a drug is holding it there. An unknown treatment status on an uncontrolled value is already covered by
    MISSING_INPUTS and does not need a second alarm."""

    NO_TRANSPORTABLE_BASELINE = "no_transportable_baseline"

    @property
    def is_input_blocker(self) -> bool:
        return self in (RiskBlocker.MISSING_INPUTS,
                        RiskBlocker.UNRESOLVED_TREATMENT_STATUS)

    @property
    def is_equation_blocker(self) -> bool:
        return self in (RiskBlocker.NO_REGISTERED_EQUATION, RiskBlocker.EQUATION_NOT_EVIDENCE_QUALIFIED,
                        RiskBlocker.EQUATION_NOT_APPLICABLE, RiskBlocker.NO_TRANSPORTABLE_BASELINE)


@dataclass(frozen=True)
class EvidenceBlocker:
    """One thing that would have to be sourced for the bridge to carry load.

    Feeds the report's remaining-blockers section. `would_be_resolved_by` is
    mandatory: a refusal that does not say what would lift it is a dead end
    rather than a work item.
    """

    blocker_id: str
    missing: str
    would_be_resolved_by: str
    owner: str = ""

    def as_dict(self) -> dict:
        return {"blocker_id": self.blocker_id, "missing": self.missing,
                "would_be_resolved_by": self.would_be_resolved_by,
                "owner": self.owner}


_BLOCKER_NO_EQUATION = EvidenceBlocker(
    blocker_id="no_registered_risk_equation",
    missing="a calibrated absolute-risk equation: a coefficient vector read "
            "off a primary source table, the cohort it was fitted in, the "
            "horizon it was calibrated for, and a citation that resolves",
    would_be_resolved_by="registering it through register_equation() at "
                         "tier=published with the primary citation, plus an "
                         "external validation or recalibration statement for "
                         "the population this product actually serves",
    owner="econ/absolute_risk_bridge.py")

_BLOCKER_NO_STRATIFIED_BASELINE = EvidenceBlocker(
    blocker_id="no_age_sex_stratified_baseline",
    missing="every baseline in econ/params.py is unconditioned: "
            "baseline_event_probability (0.20, assumption) is generic across "
            "conditions, and no entry is stratified by age, sex or any vital",
    would_be_resolved_by="a life-table or prospective-cohort incidence "
                         "stratified by age and sex, registered as a "
                         "SurvivalParam with measure_type=event_incidence so "
                         "its study design and ascertainment risk are visible",
    owner="econ/params.py / econ/survival_evidence.py")

_BLOCKER_RR_TRANSPORT = EvidenceBlocker(
    blocker_id=RiskBlocker.NO_TRANSPORTABLE_BASELINE.value,
    missing="the three assumptions that make baseline x relative risk valid: "
            "absence of effect modification between the genotype and the "
            "baseline's covariates, transportability of the baseline to this "
            "person's population, and a declared reference group for the "
            "ratio",
    would_be_resolved_by="a baseline estimated in the same population and "
                         "reference group the relative risk was estimated "
                         "against, or a joint model that carries both",
    owner="econ/absolute_risk_bridge.py")

_BLOCKER_MED_COMPLETENESS = EvidenceBlocker(
    blocker_id="medication_list_completeness",
    missing="ClinicalStateContext.medications is a tuple with no 'this list "
            "is complete' assertion, so absence of an antihypertensive can "
            "never establish that a person is untreated — only an explicit "
            "MedicationStatus.NEVER_TAKEN can",
    would_be_resolved_by="a reconciliation assertion on the medications "
                         "modality (e.g. medications_reconciled: Tristate) "
                         "so a negative list becomes a usable negative",
    owner="core/clinical_state_context.py")

_BLOCKER_NO_BEHAVIOUR_MODALITY = EvidenceBlocker(
    blocker_id="no_behavioural_modality",
    missing="smoking status has no field on ClinicalStateContext and is "
            "resolved by proxy from the diagnosis list; a person with no "
            "tobacco diagnosis is not a non-smoker",
    would_be_resolved_by="a behavioral modality carrying smoking status, "
                         "pack-years and quit date with the same "
                         "recorded/not-recorded discipline as the others",
    owner="core/clinical_state_context.py")


def _unjudgeable_range_blocker(kinds: tuple[str, ...]) -> EvidenceBlocker:
    return EvidenceBlocker(
        blocker_id="no_registered_reference_range",
        missing=f"wellness/bloodwork.py registers no reference range for "
                f"{', '.join(kinds)}, so these values are carried but cannot "
                f"be called normal or abnormal, and no treated-to-target "
                f"check can fire on them",
        would_be_resolved_by="registering the ranges in the existing "
                             "biomarker catalog with their source, as "
                             "systolic_bp and resting_hr already are",
        owner="wellness/bloodwork.py")


@dataclass(frozen=True)
class AbsoluteRiskReadiness:
    """Can this context support an absolute risk for this requirement?

    The sibling of `survival_evidence.evaluate_dly_readiness`, and blunt in the same way: a missing required
    input yields UNSUPPORTED and never a fallback to a population mean.
    """

    requirement: RiskEquationRequirement
    status: str
    equation_status: EquationStatus
    equation: RiskEquation | None = None
    resolved: tuple[ResolvedRiskInput, ...] = ()
    blockers: tuple[RiskBlocker, ...] = ()
    concerns: tuple[str, ...] = ()
    evidence_blockers: tuple[EvidenceBlocker, ...] = ()

    @property
    def present_inputs(self) -> tuple[str, ...]:
        return tuple(r.spec.kind.value for r in self.resolved
                     if r.spec.required and r.supplies_input)

    @property
    def missing_inputs(self) -> tuple[str, ...]:
        return tuple(r.spec.kind.value for r in self.resolved
                     if r.spec.required and not r.supplies_input)

    @property
    def optional_present(self) -> tuple[str, ...]:
        return tuple(r.spec.kind.value for r in self.resolved
                     if not r.spec.required and r.supplies_input)

    @property
    def blocked_on_inputs(self) -> bool:
        return any(b.is_input_blocker for b in self.blockers)

    @property
    def blocked_on_equation(self) -> bool:
        return any(b.is_equation_blocker for b in self.blockers)

    @property
    def primary_blocker(self) -> RiskBlocker | None:
        """Which failure the reason speaks about.

        Inputs win when both are present, because that is the one the person in front of you can do
        something about; within each kind, `RiskBlocker`'s declaration order decides. The equation
        blocker stays visible in `blockers` either way -- it is not hidden, just not the headline.
        """
        order = list(RiskBlocker)
        return min(self.blockers, key=lambda b: (not b.is_input_blocker, order.index(b)), default=None)

    @property
    def treatment_ambiguities(self) -> tuple[str, ...]:
        return tuple(r.spec.kind.value for r in self.resolved
                     if r.unknown_treatment_with_controlled_value is True)

    @property
    def reason(self) -> str:
        """One sentence, about the PRIMARY blocker only.

        The two refusals deliberately share no vocabulary: the input message never mentions the equation, and
        the equation message never names an input. A reader who is told both at once acts on neither.
        """
        b = self.primary_blocker
        if b is None:
            return (f"every declared input is available and "
                    f"{self.equation.equation_id!r} is registered and "
                    f"evidence-qualified"
                    if self.equation else "no blockers recorded")
        if b is RiskBlocker.MISSING_INPUTS:
            return (f"required input(s) not available from the clinical "
                    f"context: {', '.join(self.missing_inputs)}")
        if b is RiskBlocker.NO_REGISTERED_EQUATION:
            return (f"no calibrated risk equation is registered for "
                    f"{self.requirement.requirement_id!r}; every declared "
                    f"input is available and the missing thing is the "
                    f"equation itself")
        if b is RiskBlocker.EQUATION_NOT_EVIDENCE_QUALIFIED:
            return (f"{self.equation.equation_id!r} is registered at tier "
                    f"{self.equation.provenance_tier!r}; an absolute risk "
                    f"offered to a person needs "
                    f"{' or '.join(EVIDENCE_QUALIFIED_TIERS)}")
        if b is RiskBlocker.EQUATION_NOT_APPLICABLE:
            return f"{_equation_mismatch(self.equation, self.requirement)}, so the equation answers another question"
        if b is RiskBlocker.UNRESOLVED_TREATMENT_STATUS:
            return (f"treatment status unrecorded against a controlled-"
                    f"looking value: {', '.join(self.treatment_ambiguities)}")
        return ("no transportable baseline is registered for this "
                "requirement")

    @property
    def may_compute_absolute_risk(self) -> bool:
        """Stricter than `status`, exactly as `may_compute_dly` is."""
        return (self.status == READY
                and self.equation_status is EquationStatus.REGISTERED
                and not self.blockers)

    def as_dict(self) -> dict:
        return {
            "requirement_id": self.requirement.requirement_id,
            "outcome": self.requirement.outcome,
            "status": self.status,
            "equation_status": self.equation_status.value,
            "equation_id": self.equation.equation_id if self.equation else "",
            "horizon_years": self.requirement.horizon_years,
            "reporting_horizon_years":
                self.requirement.reporting_horizon_years,
            "present": list(self.present_inputs),
            "missing": list(self.missing_inputs),
            "optional_present": list(self.optional_present),
            "blockers": [b.value for b in self.blockers],
            "primary_blocker": (self.primary_blocker.value
                                if self.primary_blocker else None),
            "blocked_on_inputs": self.blocked_on_inputs,
            "blocked_on_equation": self.blocked_on_equation,
            "treatment_ambiguities": list(self.treatment_ambiguities),
            "concerns": list(self.concerns),
            "evidence_blockers": [b.as_dict() for b in self.evidence_blockers],
            "may_compute_absolute_risk": self.may_compute_absolute_risk,
            "reason": self.reason,
            "inputs": [r.as_dict() for r in self.resolved],
        }


def _equation_mismatch(eq: RiskEquation | None, requirement: RiskEquationRequirement) -> str:
    """Why `eq` cannot answer `requirement`, or "" when it can or there is none: an equation answers only the
    requirement it was registered against, over the horizon that requirement says it must be calibrated for."""
    if eq is None:
        return ""
    if eq.requirement_id != requirement.requirement_id:
        return f"{eq.equation_id!r} is registered for {eq.requirement_id!r}, not {requirement.requirement_id!r}"
    if requirement.horizon_years is None or abs(eq.horizon_years - requirement.horizon_years) >= 1e-9:
        need = "no horizon" if requirement.horizon_years is None else f"{requirement.horizon_years:g} years"
        return (f"{eq.equation_id!r} is calibrated for {eq.horizon_years:g} years and "
                f"{requirement.requirement_id!r} declares {need}")
    return ""


def _select_equation(requirement: RiskEquationRequirement, equation_id: str
                     ) -> RiskEquation | None:
    if equation_id:
        return get_equation(equation_id)
    candidates = equations_for(requirement.requirement_id)
    if not candidates:
        return None
    # Prefer an equation that answers this requirement, then an evidence-qualified registration over an
    # assumption-tier one, deterministically rather than by registration order — the ordering bug
    # `survival_evidence.registered_mortality` already had to fix once.
    return sorted(candidates, key=lambda e: (bool(_equation_mismatch(e, requirement)),
                                             not e.evidence_qualified, e.equation_id))[0]


def evaluate_absolute_risk_readiness(requirement: RiskEquationRequirement,
                                     ctx: ClinicalStateContext, *,
                                     equation_id: str = "",
                                     relative_risk_offered: bool = False
                                     ) -> AbsoluteRiskReadiness:
    """Can this person's context support an absolute risk for this outcome?

    Two independent gates, reported separately. A complete input set does not unlock the answer and an empty
    one does not hide the equation problem -- the failure modes compose rather than mask each other. An
    equation that does not answer this requirement (`_equation_mismatch`) raises EQUATION_NOT_APPLICABLE.

    `relative_risk_offered` is set by `absolute_risk()` when a caller hands over a genomic ratio. It raises
    NO_TRANSPORTABLE_BASELINE, because that blocker is about the baseline-times-ratio route specifically and
    would be noise on a caller who never asked for it.
    """
    resolved = resolve_risk_inputs(requirement, ctx)
    missing = [r for r in resolved if r.spec.required and not r.supplies_input]
    present = [r for r in resolved if r.spec.required and r.supplies_input]

    eq = _select_equation(requirement, equation_id)
    eq_status = eq.status if eq else EquationStatus.NOT_REGISTERED
    mismatch = _equation_mismatch(eq, requirement)

    blockers: list[RiskBlocker] = []
    if missing:
        blockers.append(RiskBlocker.MISSING_INPUTS)
    if eq_status is EquationStatus.NOT_REGISTERED:
        blockers.append(RiskBlocker.NO_REGISTERED_EQUATION)
    elif eq_status is EquationStatus.NOT_EVIDENCE_QUALIFIED:
        blockers.append(RiskBlocker.EQUATION_NOT_EVIDENCE_QUALIFIED)
    if mismatch:
        blockers.append(RiskBlocker.EQUATION_NOT_APPLICABLE)
    if any(r.unknown_treatment_with_controlled_value is True
           for r in resolved):
        blockers.append(RiskBlocker.UNRESOLVED_TREATMENT_STATUS)
    if relative_risk_offered:
        blockers.append(RiskBlocker.NO_TRANSPORTABLE_BASELINE)

    concerns: list[str] = []
    for r in resolved:
        if r.availability is InputAvailability.MEASURED_STALE:
            concerns.append(
                f"{r.spec.kind.value}: measured {r.measured_on}, older than "
                f"{r.spec.max_age_days}d — resolves the input, does not "
                f"describe the current state")
        if r.availability is InputAvailability.MEASURED_UNDATED:
            concerns.append(
                f"{r.spec.kind.value}: undated, so it cannot be shown to be "
                f"current")
        if r.unknown_treatment_with_controlled_value is True:
            concerns.append(
                f"{r.spec.kind.value}: treatment status for "
                f"{r.treatment.class_id} is not recorded and the measured "
                f"value is within the reference range — a treated-to-target "
                f"value read as untreated understates risk")
        if r.treatment_masks_value:
            concerns.append(
                f"{r.spec.kind.value}: at target on "
                f"{r.treatment.n_active_agents} agent(s); the measured value "
                f"is a treated value and is not this person's untreated risk "
                f"state")
        if r.supplies_input and r.spec.source is InputSource.BEHAVIOR:
            concerns.append(
                f"{r.spec.kind.value}: resolved by proxy from the diagnosis "
                f"list, not from a behavioral record")

    if requirement.horizons_agree is False:
        concerns.append(
            f"horizon mismatch: the requirement declares "
            f"{requirement.horizon_years}y but "
            f"{requirement.reporting_horizon_param} reports over "
            f"{requirement.reporting_horizon_years}y — a 10-year probability "
            f"displayed on a 15-year window is a different claim")
    elif requirement.horizons_agree is None:
        concerns.append(
            "horizon undeclared on the requirement or unreadable from the "
            "registry; a probability with no stated period is not one")

    if eq is not None and eq.ascertainment_risk:
        concerns.append(
            f"{eq.equation_id}: {eq.study_design} — ascertainment risk when "
            f"applied to a presymptomatic genomic cohort")
    if eq is not None and eq.evidence_qualified and not eq.recalibration:
        concerns.append(
            f"{eq.equation_id}: no recalibration declared against the "
            f"population this product serves")
    if mismatch:
        concerns.append(f"{mismatch}: not applied")

    # ── what would make it crossable ──────────────────────────────────
    evidence: list[EvidenceBlocker] = []
    if eq_status is not EquationStatus.REGISTERED or mismatch:
        evidence.append(_BLOCKER_NO_EQUATION)
    evidence.append(_BLOCKER_NO_STRATIFIED_BASELINE)
    evidence.append(_BLOCKER_RR_TRANSPORT)
    if any(s.treatment_class for s in requirement.inputs):
        evidence.append(_BLOCKER_MED_COMPLETENESS)
    if any(s.source is InputSource.BEHAVIOR for s in requirement.inputs):
        evidence.append(_BLOCKER_NO_BEHAVIOUR_MODALITY)
    unjudgeable = tuple(sorted({
        r.spec.kind.value for r in resolved
        if r.supplies_input and r.spec.source in (InputSource.VITAL,
                                                  InputSource.LAB)
        and r.within_reference is None}))
    if unjudgeable:
        evidence.append(_unjudgeable_range_blocker(unjudgeable))

    # ── status: the equation gate dominates ───────────────────────────
    if missing:
        input_status = UNSUPPORTED if len(present) < 2 else PARTIAL
    else:
        input_status = READY
    status = (input_status if eq_status is EquationStatus.REGISTERED and not mismatch
              else UNSUPPORTED)

    return AbsoluteRiskReadiness(
        requirement=requirement, status=status, equation_status=eq_status,
        equation=eq, resolved=resolved, blockers=tuple(blockers),
        concerns=tuple(concerns), evidence_blockers=tuple(evidence))


# ══════════════════════════════════════════════════════════════════════════
# The crossing itself, and the guard on the relative-risk shortcut
# ══════════════════════════════════════════════════════════════════════════


def apply_genomic_relative_risk(relative_risk: float,
                                baseline: PopulationBaseline, *,
                                requirement_id: str = "") -> Quantity:
    """The shortcut everyone reaches for, refused in one place.

    `baseline x RR` is the single most common way a genomics report acquires
    a personal percentage, and here it would be `baseline_event_probability`
    (0.20, assumption tier, generic across conditions) times a PGS or variant
    ratio: RR 2.0 would print "40% chance". Every part of that is wrong at
    once -- the baseline is not this person's condition, age or sex; the
    reference group the ratio was estimated against is undeclared; and
    whether the genotype's effect is modified by the covariates the baseline
    averages over is unknown.

    REFUSED rather than UNSUPPORTED: the ingredients exist, a gate declines
    to combine them. Returning a number here would be indistinguishable from
    a real estimate everywhere downstream.
    """
    return refused(
        f"a genomic relative risk of {float(relative_risk):g} was NOT applied "
        f"to {baseline.parameter_key} (= {baseline.value:g}, tier "
        f"{baseline.tier}): the multiplication requires that no effect "
        f"modification exists between the genotype and the baseline's "
        f"covariates, that the baseline transports to this person's "
        f"population, and that the reference group the ratio was estimated "
        f"against matches the one the baseline describes — none of which is "
        f"registered"
        + (f" for {requirement_id!r}" if requirement_id else ""))


@dataclass(frozen=True)
class AbsoluteRiskEstimate:
    """An absolute risk, or a typed account of why there is not one."""

    requirement_id: str
    readiness: AbsoluteRiskReadiness
    risk: Quantity
    horizon_years: float | None = None
    genomic_relative_risk: float | None = None
    relative_risk_applied: bool = False
    """INVARIANT: always False. The field exists so that any result can be
    audited for the conversion having happened, rather than the absence of a
    conversion being something a reader has to take on trust."""

    def __post_init__(self) -> None:
        if self.relative_risk_applied:
            raise AbsoluteRiskError(
                "a genomic relative risk was applied to a population "
                "baseline; no registered evidence supports that step")
        if self.risk.established and self.horizon_years is None:
            raise AbsoluteRiskError(
                "a modeled absolute risk requires a stated horizon")

    def as_dict(self) -> dict:
        return {"requirement_id": self.requirement_id,
                "risk": self.risk.as_dict(),
                "horizon_years": self.horizon_years,
                "genomic_relative_risk": self.genomic_relative_risk,
                "relative_risk_applied": self.relative_risk_applied,
                "readiness": self.readiness.as_dict()}


def absolute_risk(requirement: RiskEquationRequirement,
                  ctx: ClinicalStateContext, *,
                  genomic_relative_risk: float | None = None,
                  equation_id: str = "",
                  baseline: PopulationBaseline = GENERIC_POPULATION_BASELINE
                  ) -> AbsoluteRiskEstimate:
    """The one entry point. Returns a Quantity that knows if it is a number.

    Three outcomes, all typed:

        a registered, evidence-qualified, implemented equation with every
        input present                                      -> MODELED
        a genomic relative risk offered as a shortcut      -> REFUSED
        anything else                                      -> UNSUPPORTED
    """
    readiness = evaluate_absolute_risk_readiness(
        requirement, ctx, equation_id=equation_id,
        relative_risk_offered=genomic_relative_risk is not None)
    eq = readiness.equation
    horizon = (eq.horizon_years if eq and not _equation_mismatch(eq, requirement)
               else requirement.horizon_years)

    if genomic_relative_risk is not None:
        return AbsoluteRiskEstimate(
            requirement.requirement_id, readiness,
            apply_genomic_relative_risk(
                genomic_relative_risk, baseline,
                requirement_id=requirement.requirement_id),
            horizon_years=horizon,
            genomic_relative_risk=float(genomic_relative_risk))

    if not readiness.may_compute_absolute_risk:
        return AbsoluteRiskEstimate(requirement.requirement_id, readiness,
                                    unsupported(readiness.reason),
                                    horizon_years=horizon)

    if eq.evaluate is None:
        return AbsoluteRiskEstimate(
            requirement.requirement_id, readiness,
            unsupported(f"{eq.equation_id!r} is registered with provenance "
                        f"but carries no implementation"),
            horizon_years=horizon)

    return AbsoluteRiskEstimate(
        requirement.requirement_id, readiness,
        modeled(float(eq.evaluate(readiness.resolved)),
                 provenance=f"{eq.equation_id}: {eq.coefficient_source}; "
                            f"tier={eq.provenance_tier}, "
                            f"{eq.study_design}, calibrated in "
                            f"{eq.calibration_population}"),
        horizon_years=horizon)


def remaining_evidence_blockers(requirement: RiskEquationRequirement) -> dict:
    """The report's remaining-blockers section for this requirement.

    Context-free on purpose: these are the blockers no amount of measuring
    will clear. What a person can fix by having their blood pressure taken
    belongs in `AbsoluteRiskReadiness.missing_inputs`, and mixing the two
    would let a measurable gap read as an evidence gap.
    """
    structural = [_BLOCKER_NO_EQUATION, _BLOCKER_NO_STRATIFIED_BASELINE,
                  _BLOCKER_RR_TRANSPORT]
    if any(s.treatment_class for s in requirement.inputs):
        structural.append(_BLOCKER_MED_COMPLETENESS)
    if any(s.source is InputSource.BEHAVIOR for s in requirement.inputs):
        structural.append(_BLOCKER_NO_BEHAVIOUR_MODALITY)
    return {
        "requirement_id": requirement.requirement_id,
        "outcome": requirement.outcome,
        "horizon_years": requirement.horizon_years,
        "registered_equations": len(equations_for(requirement.requirement_id)),
        "registry_size": equation_registry_size(),
        "baseline": GENERIC_POPULATION_BASELINE.as_dict(),
        "blockers": [b.as_dict() for b in structural],
        "unregistered_implementations": [u.as_dict()
                                         for u in UNREGISTERED_IMPLEMENTATIONS],
    }


# ══════════════════════════════════════════════════════════════════════════
# The first instance: a ten-year cardiovascular event requirement
# ══════════════════════════════════════════════════════════════════════════
#
# DATA, not code. Nothing above branches on cardiovascular anything; adding a
# second requirement adds another constant here. The id deliberately carries
# no input names, so the equation refusal cannot accidentally quote one.

ANTIHYPERTENSIVE = TreatmentClass(
    class_id="antihypertensive",
    ingredients=("amlodipine", "lisinopril", "ramipril", "losartan",
                 "valsartan", "hydrochlorothiazide", "chlorthalidone",
                 "metoprolol", "bisoprolol", "atenolol", "carvedilol",
                 "diltiazem", "indapamide", "spironolactone", "doxazosin"),
    modifies="systolic_bp, diastolic_bp")
"""NON-EXHAUSTIVE and detection-only. A regimen outside this list resolves to
NOT_RECORDED, which is the safe direction: the flag under-fires rather than
manufacturing a confident negative."""

LIPID_LOWERING = TreatmentClass(
    class_id="lipid_lowering",
    ingredients=("atorvastatin", "rosuvastatin", "simvastatin",
                 "pravastatin", "ezetimibe", "evolocumab", "alirocumab",
                 "bempedoic acid"),
    modifies="ldl, total_cholesterol, non_hdl")

CVD_EVENT_10YR_REQUIREMENT = RiskEquationRequirement(
    requirement_id="requirement:cardiovascular_event_10yr",
    outcome="first major atherosclerotic cardiovascular event",
    horizon_years=10.0,
    population="adults without established cardiovascular disease; the "
               "calibration population of any equation registered against "
               "this requirement must be stated and must be defensible for "
               "the people this product serves",
    inputs=(
        RiskInputSpec(RiskInputKind.AGE, InputSource.DEMOGRAPHIC),
        RiskInputSpec(RiskInputKind.SEX, InputSource.DEMOGRAPHIC),
        RiskInputSpec(RiskInputKind.SYSTOLIC_BP, InputSource.VITAL,
                      "systolic_bp", treatment_class=ANTIHYPERTENSIVE),
        RiskInputSpec(RiskInputKind.TOTAL_CHOLESTEROL, InputSource.LAB,
                      "total_cholesterol", treatment_class=LIPID_LOWERING),
        RiskInputSpec(RiskInputKind.HDL_CHOLESTEROL, InputSource.LAB, "hdl"),
        RiskInputSpec(RiskInputKind.LDL_CHOLESTEROL, InputSource.LAB, "ldl",
                      treatment_class=LIPID_LOWERING),
        RiskInputSpec(RiskInputKind.DIABETES_STATUS, InputSource.DIAGNOSIS,
                      "diabetes"),
        RiskInputSpec(RiskInputKind.SMOKING_STATUS, InputSource.BEHAVIOR,
                      "tobacco"),
        RiskInputSpec(RiskInputKind.BP_TREATMENT_STATUS,
                      InputSource.MEDICATION,
                      treatment_class=ANTIHYPERTENSIVE),
        RiskInputSpec(RiskInputKind.LIPID_TREATMENT_STATUS,
                      InputSource.MEDICATION,
                      treatment_class=LIPID_LOWERING),
        # Declared but not required: the equations of this family that use
        # them are extensions rather than the base model, and demanding a
        # waist circumference nobody records would make every context
        # incomplete for the wrong reason.
        RiskInputSpec(RiskInputKind.DIASTOLIC_BP, InputSource.VITAL,
                      "diastolic_bp", required=False,
                      treatment_class=ANTIHYPERTENSIVE),
        RiskInputSpec(RiskInputKind.BMI, InputSource.VITAL, "bmi",
                      required=False),
        RiskInputSpec(RiskInputKind.HEART_RATE, InputSource.VITAL,
                      "heart_rate", required=False),
        RiskInputSpec(RiskInputKind.EGFR, InputSource.LAB, "egfr",
                      required=False),
    ))
"""An input contract with no equation behind it -- which is the point.

Every input here is resolvable from `ClinicalStateContext` today, so the
refusal this requirement produces against a fully-measured person is a
statement about the evidence base and not about the plumbing.
"""
