# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Survival evidence: a registry for the layer GenomeLens does not have.

WHY THIS EXISTS. The parameter registry holds 72 entries -- 14 utilities, 25
costs, 7 event-effect ratios, 2 discount/horizon. Measured against the ten
concepts a survival model needs, five are entirely absent:

    baseline all-cause mortality          0 registered
    disease-specific excess mortality     0
    intervention effect ON MORTALITY      0
    competing risk                        0
    age/sex stratification                0   (the three apparent hits are
                                               substring noise: cover-AGE,
                                               shrink-AGE, w-AGE)

That is the shape of a COST-UTILITY registry, which is why ΔQALY works and
ΔLY cannot. It is not one missing parameter; it is a missing layer, and
bolting a hazard ratio onto a generic registry would produce a number resting
on four unregistered foundations.

Two separate ideas are kept apart deliberately:

    provenance tier   how the number entered this codebase
    study design      what kind of evidence it is

A paper can be `published` tier and still be a retrospective
clinically-ascertained cohort that transports badly to a presymptomatic
genomic population -- which is precisely the critique this repo already makes
of its own Niederau and Ladabaum sources. Collapsing the two would hide it.
"""
from __future__ import annotations
# Restructure Phase 5: `econ.survival_evidence` (the old name) is an alias of this module; registering it before anything else
# runs keeps an import of the old name that happens while this module loads (an import cycle) working as before.
import sys as _sys  # noqa: E402
if __name__ != "__main__":   # run as a script, it stays a separate copy, as before
    _sys.modules["econ.survival_evidence"] = _sys.modules[__name__]
    setattr(_sys.modules["econ"], "survival_evidence", _sys.modules[__name__])

from dataclasses import dataclass, field

# ── what kind of quantity ────────────────────────────────────────────────
BASELINE_ALL_CAUSE = "baseline_all_cause_mortality"
DISEASE_SPECIFIC = "disease_specific_mortality"
EXCESS_MORTALITY = "excess_mortality"
POST_EVENT_MORTALITY = "post_event_mortality"
INTERVENTION_MORTALITY_EFFECT = "intervention_effect_on_mortality"
EVENT_INCIDENCE = "event_incidence"
PENETRANCE = "penetrance"
COMPETING_RISK = "competing_risk"
DETECTION_HAZARD = "detection_hazard"

MEASURE_TYPES = (
    BASELINE_ALL_CAUSE, DISEASE_SPECIFIC, EXCESS_MORTALITY,
    POST_EVENT_MORTALITY, INTERVENTION_MORTALITY_EFFECT, EVENT_INCIDENCE,
    PENETRANCE, COMPETING_RISK, DETECTION_HAZARD,
)

# ── how the number entered the codebase (mirrors econ.params.TIERS) ─────
TIER_PUBLISHED = "published"
TIER_DERIVED = "derived"
TIER_ASSUMPTION = "assumption"
TIERS = (TIER_PUBLISHED, TIER_DERIVED, TIER_ASSUMPTION)

# ── what kind of evidence it is — ORTHOGONAL to tier ────────────────────
RANDOMIZED = "randomized"
META_ANALYSIS = "meta_analysis"
PROSPECTIVE_COHORT = "prospective_cohort"
RETROSPECTIVE_COHORT = "retrospective_cohort"
REGISTRY_DATA = "registry"
CLAIMS = "claims"
CASE_CONTROL = "case_control"
LIFE_TABLE = "life_table"
MODELED = "modeled"
EXPERT_ASSUMPTION = "expert_assumption"

STUDY_DESIGNS = (RANDOMIZED, META_ANALYSIS, PROSPECTIVE_COHORT,
                 RETROSPECTIVE_COHORT, REGISTRY_DATA, CLAIMS, CASE_CONTROL,
                 LIFE_TABLE, MODELED, EXPERT_ASSUMPTION)

#: Designs whose populations are usually clinically ascertained, i.e. people
#: who already presented. Applying them to a PRESYMPTOMATIC genomic cohort
#: overstates penetrance and severity. Flagged, never silently accepted.
ASCERTAINMENT_PRONE = (RETROSPECTIVE_COHORT, CASE_CONTROL, REGISTRY_DATA)


class SurvivalEvidenceError(Exception):
    """A survival parameter that cannot be trusted to drive a ΔLY."""


@dataclass(frozen=True)
class SurvivalParam:
    """One survival/natural-history quantity, fully attributed."""

    parameter_id: str
    pathway_id: str
    measure_type: str
    estimate: float
    unit: str
    source: str
    provenance_tier: str
    study_design: str
    clinical_state: str = ""
    age_range: tuple[int, int] | None = None
    sex: str = "any"
    population: str = ""
    genotype_population: str = ""
    intervention: str = ""
    comparator: str = ""
    horizon_years: float | None = None
    pmid: str = ""
    doi: str = ""
    year: int | None = None
    transformation: str = ""
    uncertainty: tuple[float, float] | None = None
    applicability_limitations: str = ""

    def __post_init__(self) -> None:
        if self.measure_type not in MEASURE_TYPES:
            raise SurvivalEvidenceError(
                f"{self.parameter_id}: unknown measure_type "
                f"{self.measure_type!r}")
        if self.provenance_tier not in TIERS:
            raise SurvivalEvidenceError(
                f"{self.parameter_id}: unknown tier {self.provenance_tier!r}")
        if self.study_design not in STUDY_DESIGNS:
            raise SurvivalEvidenceError(
                f"{self.parameter_id}: unknown study_design "
                f"{self.study_design!r}")
        # A published/derived claim must be able to point at something.
        if self.provenance_tier in (TIER_PUBLISHED, TIER_DERIVED):
            if not (self.pmid or self.doi or self.source.strip()):
                raise SurvivalEvidenceError(
                    f"{self.parameter_id}: tier {self.provenance_tier} "
                    f"requires a citation")
        if self.provenance_tier == TIER_ASSUMPTION and not self.transformation \
                and not self.applicability_limitations:
            raise SurvivalEvidenceError(
                f"{self.parameter_id}: an assumption must state its basis "
                f"in `transformation` or `applicability_limitations`")
        if self.uncertainty is not None:
            lo, hi = self.uncertainty
            if lo > hi:
                raise SurvivalEvidenceError(
                    f"{self.parameter_id}: uncertainty {self.uncertainty} "
                    f"is inverted")

    @property
    def ascertainment_risk(self) -> bool:
        """Likely drawn from people who already presented clinically."""
        return self.study_design in ASCERTAINMENT_PRONE

    @property
    def transportable_to_presymptomatic(self) -> bool | None:
        """Can this be applied to a presymptomatic genomic cohort?

        None when undeclared -- which is itself a finding, not a pass.
        """
        if self.applicability_limitations.strip():
            return False
        if self.ascertainment_risk:
            return False
        return True if self.study_design in (
            RANDOMIZED, META_ANALYSIS, PROSPECTIVE_COHORT, LIFE_TABLE) else None

    def as_dict(self) -> dict:
        return {
            "parameter_id": self.parameter_id, "pathway_id": self.pathway_id,
            "measure_type": self.measure_type, "estimate": self.estimate,
            "unit": self.unit, "clinical_state": self.clinical_state,
            "age_range": self.age_range, "sex": self.sex,
            "population": self.population,
            "genotype_population": self.genotype_population,
            "intervention": self.intervention, "comparator": self.comparator,
            "horizon_years": self.horizon_years, "source": self.source,
            "pmid": self.pmid, "doi": self.doi, "year": self.year,
            "provenance_tier": self.provenance_tier,
            "study_design": self.study_design,
            "transformation": self.transformation,
            "uncertainty": self.uncertainty,
            "applicability_limitations": self.applicability_limitations,
            "ascertainment_risk": self.ascertainment_risk,
            "transportable_to_presymptomatic":
                self.transportable_to_presymptomatic,
        }


# ── the registry ─────────────────────────────────────────────────────────
_REGISTRY: dict[str, SurvivalParam] = {}


def register(p: SurvivalParam) -> SurvivalParam:
    if p.parameter_id in _REGISTRY:
        raise SurvivalEvidenceError(f"duplicate id {p.parameter_id!r}")
    _REGISTRY[p.parameter_id] = p
    return p


def get(parameter_id: str) -> SurvivalParam | None:
    return _REGISTRY.get(parameter_id)


def for_pathway(pathway_id: str) -> list[SurvivalParam]:
    return [p for p in _REGISTRY.values() if p.pathway_id == pathway_id]


def registry_size() -> int:
    return len(_REGISTRY)


# ── the ΔLY evidence gate ────────────────────────────────────────────────
READY = "READY_FOR_DLY"
PARTIAL = "PARTIAL"
UNSUPPORTED = "UNSUPPORTED"

#: Every concept a pathway-level ΔLY requires. Absence of any one of these
#: is why no pathway can currently produce one.
REQUIRED_FOR_DLY = (
    BASELINE_ALL_CAUSE,
    EVENT_INCIDENCE,
    PENETRANCE,
    POST_EVENT_MORTALITY,
    INTERVENTION_MORTALITY_EFFECT,
)

OPTIONAL_FOR_DLY = (COMPETING_RISK, DETECTION_HAZARD, DISEASE_SPECIFIC,
                    EXCESS_MORTALITY)


def evaluate_dly_readiness(pathway_id: str) -> dict:
    """Can this pathway support an evidence-qualified ΔLY?

    Machine-readable, and deliberately blunt: a missing required concept
    yields UNSUPPORTED, never a fallback to a hardcoded default.
    """
    have = {p.measure_type: p for p in for_pathway(pathway_id)}
    missing = [m for m in REQUIRED_FOR_DLY if m not in have]
    present = [m for m in REQUIRED_FOR_DLY if m in have]

    concerns = []
    for m, p in have.items():
        if p.provenance_tier == TIER_ASSUMPTION:
            concerns.append(f"{p.parameter_id}: assumption-tier")
        if p.ascertainment_risk:
            concerns.append(
                f"{p.parameter_id}: {p.study_design} — ascertainment risk "
                f"when applied to a presymptomatic genomic cohort")
        if p.uncertainty is None:
            concerns.append(f"{p.parameter_id}: no uncertainty declared")

    if missing:
        status = UNSUPPORTED if len(present) < 2 else PARTIAL
    else:
        status = READY
    return {
        "pathway_id": pathway_id, "status": status,
        "required": list(REQUIRED_FOR_DLY),
        "present": present, "missing": missing,
        "optional_present": [m for m in OPTIONAL_FOR_DLY if m in have],
        "concerns": concerns,
        "may_compute_dly": status == READY and not any(
            "assumption-tier" in c for c in concerns),
        "reason": ("all required survival concepts registered"
                   if status == READY else
                   f"missing required survival evidence: {', '.join(missing)}"),
    }


def require_ready(pathway_id: str) -> None:
    """Raise unless the pathway may compute an evidence-qualified ΔLY."""
    r = evaluate_dly_readiness(pathway_id)
    if not r["may_compute_dly"]:
        raise SurvivalEvidenceError(
            f"{pathway_id}: {r['status']} — {r['reason']}"
            + (f"; concerns: {r['concerns']}" if r["concerns"] else ""))


# ── the mortality input contract ─────────────────────────────────────────
# WHY THIS IS HERE AND NOT IN engine.py. `run_markov` had
# `excess_mortality_rr: float = 1.5` as a bare function default. It is one of
# only two channels through which that model can produce a survival gain (the
# other is the life table), it appears nowhere in `econ/params.py`, it carries
# no citation and no tier, and -- measured -- it reached production results
# through `incremental_analysis`, which never passed the argument at all.
#
# A float cannot carry provenance, so no amount of care at the call site can
# make the engine's OUTPUT self-describing. This type replaces the float.

TIER_SYNTHETIC = "synthetic"
TIER_LEGACY_DEFAULT = "legacy_default"

#: Tiers that may back an evidence-qualified survival claim. Deliberately
#: excludes `assumption` -- a stated guess is honest, but it is not evidence.
EVIDENCE_QUALIFIED_TIERS = (TIER_PUBLISHED, TIER_DERIVED)

#: Measure types that can serve as the excess-mortality multiplier.
MORTALITY_MULTIPLIER_TYPES = (EXCESS_MORTALITY, POST_EVENT_MORTALITY,
                              DISEASE_SPECIFIC)


@dataclass(frozen=True)
class MortalityInput:
    """An excess-mortality multiplier that knows where it came from."""

    value: float
    tier: str
    provenance: str
    pathway_id: str = ""
    parameter_id: str = ""

    @property
    def evidence_qualified(self) -> bool:
        return self.tier in EVIDENCE_QUALIFIED_TIERS

    @property
    def is_synthetic(self) -> bool:
        return self.tier in (TIER_SYNTHETIC, TIER_LEGACY_DEFAULT)

    @property
    def is_legacy_default(self) -> bool:
        return self.tier == TIER_LEGACY_DEFAULT

    def as_dict(self) -> dict:
        return {"value": self.value, "tier": self.tier,
                "provenance": self.provenance, "pathway_id": self.pathway_id,
                "parameter_id": self.parameter_id,
                "evidence_qualified": self.evidence_qualified,
                "synthetic": self.is_synthetic}


LEGACY_DEFAULT_MORTALITY = MortalityInput(
    value=1.5,
    tier=TIER_LEGACY_DEFAULT,
    provenance=(
        "UNREGISTERED FUNCTION DEFAULT (excess_mortality_rr=1.5). Uncited, "
        "untiered, present in no registry. Retained for backward "
        "compatibility with existing callers and tests; CANNOT back an "
        "evidence-qualified life-year claim."),
)
"""The old default, named so it is visible in any result that used it."""


def synthetic_mortality(value: float, provenance: str = "") -> MortalityInput:
    """An explicit synthetic multiplier, for demos and model testing.

    Legitimate and permitted -- it simply cannot be evidence-qualified, and
    every result built on it says so.
    """
    return MortalityInput(
        value=float(value), tier=TIER_SYNTHETIC,
        provenance="SYNTHETIC" + (f" — {provenance}" if provenance else
                                  " — explicit test/demo value, not evidence"))


def registered_mortality(pathway_id: str) -> MortalityInput:
    """The ONLY route to an evidence-qualified excess-mortality multiplier.

    Two gates, both of which must pass:

      1. the pathway is READY_FOR_DLY and `may_compute_dly` -- every required
         survival concept registered, none of them assumption-tier;
      2. one of those registrations is actually a mortality multiplier.

    Raises rather than falling back. A fallback here is precisely the defect
    this function exists to remove.
    """
    require_ready(pathway_id)
    have = {x.measure_type: x for x in for_pathway(pathway_id)}
    # Iterate the PREFERENCE ORDER of measure types, not registration order.
    # Keying on insertion order made the answer depend on which parameter a
    # curator happened to register first: a pathway carrying both an excess
    # mortality ratio and a post-event mortality rate silently returned
    # whichever was added earlier, and the two are not interchangeable.
    for want in MORTALITY_MULTIPLIER_TYPES:
        p = have.get(want)
        if p is not None:
            if p.provenance_tier not in EVIDENCE_QUALIFIED_TIERS:
                raise SurvivalEvidenceError(
                    f"{pathway_id}: mortality multiplier {p.parameter_id!r} "
                    f"is tier {p.provenance_tier!r}; an evidence-qualified "
                    f"ΔLY needs {' or '.join(EVIDENCE_QUALIFIED_TIERS)}")
            return MortalityInput(
                value=float(p.estimate), tier=p.provenance_tier,
                provenance=f"{p.source} ({p.pmid or p.doi or 'no id'}), "
                           f"{p.study_design}, measure={p.measure_type}",
                pathway_id=pathway_id, parameter_id=p.parameter_id)
    raise SurvivalEvidenceError(
        f"{pathway_id}: no registered mortality multiplier "
        f"({', '.join(MORTALITY_MULTIPLIER_TYPES)}); the engine default "
        f"(1.5) is uncited and must not be substituted")
