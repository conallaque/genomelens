# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Low modeled value is not low risk. Keeping those apart.

WHY THIS EXISTS. Run 03's headline was 0.0105 QALYs -- about four days. A
reader sees that and concludes "my genome does not matter much". The correct
reading is almost the opposite: of 358 routed findings, 34 reached economics,
8 carried a QALY estimate, and 0 carried a survival model. The number is
small because MODEL COVERAGE is small, not because risk is low.

Stated as the rule this module enforces:

    A low modeled health gain does not mean a low-risk genome.
    It may mean few pathways have evidence complete enough to value.

Four states must never collapse into one another:

    NO_ELEVATED_RISK          looked, found nothing elevated
    RISK_NOT_MODELLED         elevated risk identified, no economic model
    PATHWAY_UNRESOLVED        model exists, inputs incomplete
    MODELLED_LOW_VALUE        fully modeled, genuinely low incremental value

Only the first and last are statements about the person. The middle two are
statements about GenomeLens.
"""
from __future__ import annotations
# Restructure Phase 5: `econ.model_coverage` (the old name) is an alias of this module; registering it before anything else
# runs keeps an import of the old name that happens while this module loads (an import cycle) working as before.
import sys as _sys  # noqa: E402
if __name__ != "__main__":   # run as a script, it stays a separate copy, as before
    _sys.modules["econ.model_coverage"] = _sys.modules[__name__]
    setattr(_sys.modules["econ"], "model_coverage", _sys.modules[__name__])

from dataclasses import dataclass, field

# ── per-finding interpretation states ────────────────────────────────────
NO_ELEVATED_RISK = "no_elevated_risk_identified"
RISK_NOT_MODELLED = "elevated_risk_identified_not_economically_modelled"
PATHWAY_UNRESOLVED = "pathway_unresolved"
MODELLED_LOW_VALUE = "modelled_low_incremental_value"
MODELLED_MATERIAL_VALUE = "modelled_material_incremental_value"

FINDING_STATES = (NO_ELEVATED_RISK, RISK_NOT_MODELLED, PATHWAY_UNRESOLVED,
                  MODELLED_LOW_VALUE, MODELLED_MATERIAL_VALUE)

#: States that say something about the PERSON.
ABOUT_THE_PERSON = (NO_ELEVATED_RISK, MODELLED_LOW_VALUE,
                    MODELLED_MATERIAL_VALUE)
#: States that say something about the MODEL.
ABOUT_THE_MODEL = (RISK_NOT_MODELLED, PATHWAY_UNRESOLVED)

# ── coverage bands ───────────────────────────────────────────────────────
LIMITED = "LIMITED"
MODERATE = "MODERATE"
BROAD = "BROAD"


@dataclass
class ModelCoverage:
    """How much of the finding space was actually economically modeled."""

    findings_interpreted: int = 0
    findings_with_clinical_state: int = 0
    pathways_with_health_effect_model: int = 0
    pathways_with_qaly_support: int = 0
    pathways_with_dly_support: int = 0
    pathways_with_counterfactual: int = 0
    pathways_with_attribution: int = 0
    pathways_fully_valued: int = 0
    pathways_unresolved: int = 0
    finding_states: dict = field(default_factory=dict)

    # ── bands, from transparent rules ───────────────────────────────────
    @property
    def qaly_coverage(self) -> float | None:
        n = self.findings_interpreted
        return (self.pathways_with_qaly_support / n) if n else None

    @property
    def full_coverage(self) -> float | None:
        n = self.findings_interpreted
        return (self.pathways_fully_valued / n) if n else None

    @property
    def status(self) -> str:
        """BROAD only when most findings are FULLY valued -- not merely
        touched by economics. The rule is deliberately hard to satisfy."""
        f = self.full_coverage
        if f is None or f < 0.10:
            return LIMITED
        if f < 0.50:
            return MODERATE
        return BROAD

    @property
    def headline_caveat(self) -> str:
        """The sentence that must accompany any modeled total."""
        if self.status == LIMITED:
            return (
                "MODEL COVERAGE IS LIMITED. This total covers only the "
                "pathways GenomeLens can currently model end-to-end. It is "
                "not a measure of how much risk this genome carries, and a "
                "small figure here does not indicate a low-risk genome.")
        if self.status == MODERATE:
            return ("Model coverage is partial: a substantial share of "
                    "findings could not be valued end-to-end, so this total "
                    "understates rather than summarizes the genome.")
        return ("Model coverage is broad, though unvalued pathways remain; "
                "see the coverage funnel.")

    def describe(self) -> dict:
        return {
            "findings_interpreted": self.findings_interpreted,
            "findings_with_clinical_state": self.findings_with_clinical_state,
            "pathways_with_health_effect_model":
                self.pathways_with_health_effect_model,
            "pathways_with_qaly_support": self.pathways_with_qaly_support,
            "pathways_with_dly_support": self.pathways_with_dly_support,
            "pathways_with_counterfactual": self.pathways_with_counterfactual,
            "pathways_with_attribution": self.pathways_with_attribution,
            "pathways_fully_valued": self.pathways_fully_valued,
            "pathways_unresolved": self.pathways_unresolved,
            "qaly_coverage": self.qaly_coverage,
            "full_coverage": self.full_coverage,
            "model_coverage_status": self.status,
            "headline_caveat": self.headline_caveat,
            "finding_states": dict(self.finding_states),
            "interpretation_rule": (
                "A low modeled health gain does not mean a low-risk genome. "
                "It may mean few pathways have evidence complete enough to "
                "support quantitative valuation."),
        }


def classify_finding(*, risk_elevated: bool | None, has_economic_model: bool,
                     inputs_complete: bool, modelled_value: float | None,
                     material_threshold: float = 1000.0) -> str:
    """Which of the four states a finding is in.

    `risk_elevated=None` means risk itself was not assessed -- which is NOT
    the same as "no elevated risk" and must not be reported as reassurance.
    """
    if not has_economic_model:
        if risk_elevated:
            return RISK_NOT_MODELLED
        if risk_elevated is None:
            return PATHWAY_UNRESOLVED
        return NO_ELEVATED_RISK
    if not inputs_complete or modelled_value is None:
        return PATHWAY_UNRESOLVED
    return (MODELLED_MATERIAL_VALUE if abs(modelled_value) >= material_threshold
            else MODELLED_LOW_VALUE)


def phrase_headline(qalys: float | None, coverage: ModelCoverage) -> str:
    """Consumer wording that cannot be read as a risk statement.

    Rejected: "Your genome only adds 0.0105 QALYs."
    That sentence attributes a model limitation to the person.
    """
    if qalys is None:
        return ("No modeled health gain is available: no pathway reached a "
                "complete health-effect model. " + coverage.headline_caveat)
    return (
        f"Across the pathways GenomeLens can currently model end to end, the "
        f"expected modeled gain is {qalys:.4f} QALYs. "
        + coverage.headline_caveat)


def run03_measured() -> ModelCoverage:
    """Run 03 scored against these definitions."""
    c = ModelCoverage(
        findings_interpreted=332,
        findings_with_clinical_state=0,
        pathways_with_health_effect_model=8,
        pathways_with_qaly_support=8,
        pathways_with_dly_support=0,
        pathways_with_counterfactual=0,
        pathways_with_attribution=0,
        pathways_fully_valued=0,
        pathways_unresolved=26,
    )
    c.finding_states = {RISK_NOT_MODELLED: 298, PATHWAY_UNRESOLVED: 26,
                        MODELLED_LOW_VALUE: 8}
    return c


# ══════════════════════════════════════════════════════════════════════════
# Multimodal coverage: "context incomplete" is not "low value"
# ══════════════════════════════════════════════════════════════════════════
# THE SAME ERROR CLASS THIS MODULE WAS BUILT TO FIX, one layer up. Run 03's
# 0.0105-QALY headline read as "low-risk genome" when it actually meant "8 of
# 332 findings had any health-effect model". The multimodal analogue is a
# pathway that reports LOW VALUE when the truth is that nobody drew the
# ferritin. An HFE C282Y homozygote with no iron studies is not a person whose
# genome is worth little; it is a person one blood test away from an answer.
#
# So the funnel gains an axis. Eight stages, each of which can independently
# be the binding constraint, and a pathway must be able to say WHICH.

FINDING_COVERAGE = "finding"
CLINICAL_STATE_COVERAGE = "clinical_state"
CONTEXT_COVERAGE = "multimodal_context"
DECISION_COVERAGE = "decision"
COMPARATOR_COVERAGE = "comparator"
HEALTH_EFFECT_COVERAGE = "health_effect"
ECONOMIC_COVERAGE = "economic"
SURVIVAL_COVERAGE = "survival_evidence"

#: Ordered. Each stage presupposes the one before it, so the FIRST unmet
#: stage is the binding constraint and the only one worth reporting as the
#: reason. Reporting "no survival evidence" for a pathway that never had a
#: clinical state is technically true and completely useless.
COVERAGE_STAGES = (FINDING_COVERAGE, CLINICAL_STATE_COVERAGE,
                   CONTEXT_COVERAGE, DECISION_COVERAGE, COMPARATOR_COVERAGE,
                   HEALTH_EFFECT_COVERAGE, ECONOMIC_COVERAGE,
                   SURVIVAL_COVERAGE)

#: A pathway blocked HERE is blocked on data someone could go and collect.
#: A pathway blocked later is blocked on evidence that has to be published.
#: The distinction decides whether the honest message is "get a blood test"
#: or "the literature does not support this yet".
COLLECTABLE_STAGES = (CLINICAL_STATE_COVERAGE, CONTEXT_COVERAGE)

CONTEXT_INCOMPLETE = "context_incomplete"
"""A pathway status distinct from `modelled_low_incremental_value`. The
first says GenomeLens is missing an input about the person; the second says
the model ran and the answer was small. Collapsing them tells a C282Y
homozygote their genome does not matter when the truth is nobody measured
their iron."""


@dataclass
class PathwayCoverage:
    """Which stage a single pathway actually reached."""

    pathway_id: str
    stages_met: frozenset = field(default_factory=frozenset)
    missing_modalities: tuple = ()
    """Named, because "context incomplete" without saying WHICH context is
    not actionable. `('labs',)` means order a blood test."""

    missing_evidence: tuple = ()
    notes: tuple = ()

    @property
    def binding_stage(self) -> str | None:
        """The first unmet stage. None when fully covered."""
        for s in COVERAGE_STAGES:
            if s not in self.stages_met:
                return s
        return None

    @property
    def blocked_on_collectable_data(self) -> bool:
        """Whether the block is a blood draw rather than a literature gap."""
        return self.binding_stage in COLLECTABLE_STAGES

    @property
    def status(self) -> str:
        b = self.binding_stage
        if b is None:
            return "fully_covered"
        if b in COLLECTABLE_STAGES:
            return CONTEXT_INCOMPLETE
        return PATHWAY_UNRESOLVED

    @property
    def headline(self) -> str:
        b = self.binding_stage
        if b is None:
            return "Modeled end to end."
        if self.blocked_on_collectable_data:
            what = (", ".join(self.missing_modalities)
                    if self.missing_modalities else "clinical context")
            return (f"CONTEXT INCOMPLETE — this pathway is waiting on "
                    f"{what}, not on evidence. This is not a low-value "
                    f"finding; it is an unanswered question, and the answer "
                    f"is collectable.")
        miss = (f" ({', '.join(self.missing_evidence)})"
                if self.missing_evidence else "")
        return (f"Not modeled end to end: blocked at the {b.replace('_',' ')}"
                f" stage{miss}. This reflects the model's limits, not the "
                f"person's risk.")

    def as_dict(self) -> dict:
        return {"pathway_id": self.pathway_id,
                "stages_met": [s for s in COVERAGE_STAGES
                               if s in self.stages_met],
                "binding_stage": self.binding_stage,
                "status": self.status,
                "blocked_on_collectable_data":
                    self.blocked_on_collectable_data,
                "missing_modalities": list(self.missing_modalities),
                "missing_evidence": list(self.missing_evidence),
                "headline": self.headline, "notes": list(self.notes)}


def funnel(pathways: list[PathwayCoverage]) -> dict:
    """How many pathways cleared each stage, and where they stopped."""
    n = len(pathways)
    cleared = {s: sum(1 for p in pathways if s in p.stages_met)
               for s in COVERAGE_STAGES}
    blocked: dict = {}
    for p in pathways:
        blocked.setdefault(p.binding_stage or "fully_covered", []).append(
            p.pathway_id)
    collectable = [p.pathway_id for p in pathways
                   if p.blocked_on_collectable_data]
    return {
        "n_pathways": n,
        "cleared_by_stage": cleared,
        "blocked_at": {k: sorted(v) for k, v in blocked.items()},
        "blocked_on_collectable_data": sorted(collectable),
        "n_context_incomplete": len(collectable),
        "interpretation_rule": (
            "A pathway blocked at the clinical-state or multimodal-context "
            "stage is CONTEXT INCOMPLETE, not low value. The distinction is "
            "actionable: context gaps are closed by collecting data about "
            "the person, evidence gaps by publishing a study."),
    }


# ══════════════════════════════════════════════════════════════════════════
# Value-confidence profile: eight dimensions, deliberately NOT one score
# ══════════════════════════════════════════════════════════════════════════


@dataclass(frozen=True)
class ConfidenceProfile:
    """How complete each independent input to a valuation is.

    WHY THERE IS NO OVERALL SCORE. Averaging these would let strong genomic
    evidence compensate for absent survival evidence, and they do not trade
    off: a perfectly attributed variant with no mortality parameter still
    cannot produce a life-year. A single number also hides WHICH dimension is
    binding, which is the only part a reader can act on. The mandate says not
    to combine them; this class makes combining them awkward on purpose --
    there is no `.score`, only `.weakest` and `.incomplete`.
    """

    genomic_evidence_complete: bool = False
    clinical_context_complete: bool = False
    medication_context_complete: bool = False
    lab_context_complete: bool = False
    family_history_complete: bool = False
    counterfactual_quality: str = "unknown"
    """Not a boolean: a comparator can be absent, assumed, derived or
    sourced, and 'assumed' is the interesting middle the other flags cannot
    express."""

    economic_evidence_complete: bool = False
    survival_evidence_complete: bool = False

    DIMENSIONS = ("genomic_evidence_complete", "clinical_context_complete",
                  "medication_context_complete", "lab_context_complete",
                  "family_history_complete", "counterfactual_quality",
                  "economic_evidence_complete",
                  "survival_evidence_complete")

    @property
    def incomplete(self) -> tuple[str, ...]:
        out = [d for d in self.DIMENSIONS
               if d != "counterfactual_quality" and not getattr(self, d)]
        if self.counterfactual_quality in ("unknown", "absent", "assumed"):
            out.append("counterfactual_quality")
        return tuple(out)

    @property
    def complete(self) -> bool:
        return not self.incomplete

    def as_dict(self) -> dict:
        d = {k: getattr(self, k) for k in self.DIMENSIONS}
        d["incomplete_dimensions"] = list(self.incomplete)
        d["all_complete"] = self.complete
        d["combining_rule"] = (
            "These dimensions are reported separately and are NOT averaged. "
            "They do not trade off: complete genomic evidence cannot "
            "substitute for absent survival evidence.")
        return d
