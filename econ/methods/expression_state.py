# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Genotype -> biochemistry -> organ damage, resolved from real measurements.

WHY THIS IS GENERIC AND NOT AN HFE MODULE. `tools/hfe_state_demo.py` proved
the thesis -- one genotype, four bloodwork states, four different economic
answers -- but it proved it with four hand-written states and a hardcoded
table. Nothing read a measurement. That made it a slide, not an engine: no
production path could reach it (a repo-wide grep for `hfe_state_demo` returns
only its own usage docstring), and the ladder could not be reused for the next
condition that has the same shape.

The shape is not rare. It is every condition where a genotype confers risk, a
laboratory marker shows the risk becoming real, and an organ eventually
registers the damage:

    HFE C282Y/C282Y  -> ferritin + transferrin saturation -> cirrhosis
    familial hyper-  -> LDL-C                             -> premature CAD
      cholesterolemia
    alpha-1 AT       -> serum AAT level                   -> emphysema
    Wilson disease   -> caeruloplasmin, urinary copper     -> hepatic failure

So the ladder is a SPEC, and HFE is the first instance of it.

THE INVARIANT THIS LAYER EXISTS TO PROTECT. A missing measurement is not a
normal measurement. `MeasurementSet.latest()` returns None both when the marker
was never drawn and -- if a caller is careless -- reads as falsey next to a
genuine zero. An unmeasured ferritin must produce EXPRESSION_UNRESOLVED and it
must never decay into NOT_EXPRESSING, because those two states carry opposite
clinical advice and opposite economic value. The four states below are
MUTUALLY EXCLUSIVE states of ONE pathway sharing ONE benefit id; a longitudinal
model moves between them and never sums them.
"""
from __future__ import annotations
# Restructure Phase 5: `econ.expression_state` (the old name) is an alias of this module; registering it before anything else
# runs keeps an import of the old name that happens while this module loads (an import cycle) working as before.
import sys as _sys  # noqa: E402
if __name__ != "__main__":   # run as a script, it stays a separate copy, as before
    _sys.modules["econ.expression_state"] = _sys.modules[__name__]
    setattr(_sys.modules["econ"], "expression_state", _sys.modules[__name__])

from dataclasses import dataclass
from datetime import date
from enum import Enum
from typing import TYPE_CHECKING

if TYPE_CHECKING:   # a type only: the engine does not import the product at run time (tests/structure/test_engine_boundary.py)
    from core.clinical_state_context import ClinicalStateContext


class ExpressionState(Enum):
    """Where on the genotype->disease ladder this person currently stands."""

    GENOTYPE_ONLY_UNRESOLVED = "expression_unresolved"
    """Risk genotype confirmed; the markers that would show expression were
    never measured. NOT reassurance. This is the default for a
    consumer-genomics report and it is the state with the HIGHEST information
    value, because one blood draw resolves it."""

    NOT_CURRENTLY_EXPRESSING = "not_currently_expressing"
    """Measured, and currently normal. 'Currently' is load-bearing: a normal
    ferritin at 40 does not promise a normal ferritin at 55, so this state
    supports surveillance rather than discharge."""

    BIOCHEMICAL_EXPRESSION = "biochemical_expression"
    """Markers abnormal, no organ evidence. The state in which treatment
    prevents the most and therefore the state early detection is FOR."""

    ORGAN_INVOLVEMENT = "organ_involvement"
    """Damage established. Management is still valuable; the value of having
    known EARLIER has largely already been lost, which is the honest and
    uncomfortable half of this product's thesis."""

    NOT_APPLICABLE = "not_applicable"
    """The risk genotype is absent, so the ladder does not apply at all."""

    @property
    def is_resolved(self) -> bool:
        return self is not ExpressionState.GENOTYPE_ONLY_UNRESOLVED

    @property
    def measurement_would_resolve(self) -> bool:
        """Whether a blood draw would change the answer. Drives the
        information-value claim, which is the one claim this product can make
        without a survival citation."""
        return self is ExpressionState.GENOTYPE_ONLY_UNRESOLVED


@dataclass(frozen=True)
class ExpressionMarker:
    """One laboratory marker and what an abnormal value would mean here."""

    biomarker_id: str
    direction: str = "high"
    """'high' or 'low' -- which tail indicates expression. Ferritin high means
    iron loading; serum AAT LOW means alpha-1 deficiency. A ladder that
    assumed 'abnormal' without a direction would score an iron-deficient
    C282Y homozygote as expressing."""

    required: bool = False
    """Whether the ladder can be resolved at all without this marker."""


@dataclass(frozen=True)
class ExpressionSpec:
    """The ladder for one condition."""

    pathway_id: str
    benefit_id: str
    genotype_label: str
    markers: tuple[ExpressionMarker, ...]
    organ_conditions: tuple[str, ...] = ()
    """Diagnoses that establish organ involvement for THIS pathway."""

    max_marker_age_days: int = 365
    """Beyond this a marker is stale. Stale is not missing and not current:
    it resolves the ladder but the result says the evidence is old."""


@dataclass(frozen=True)
class ExpressionResolution:
    """The resolved state, and every reason behind it."""

    state: ExpressionState
    spec: ExpressionSpec
    markers_measured: tuple[str, ...] = ()
    markers_missing: tuple[str, ...] = ()
    markers_abnormal: tuple[str, ...] = ()
    markers_stale: tuple[str, ...] = ()
    organ_evidence: tuple[str, ...] = ()
    reason: str = ""

    @property
    def benefit_id(self) -> str:
        """ONE benefit id across every state. The states are positions on one
        ladder, not four separate benefits, and must never both book."""
        return self.spec.benefit_id

    @property
    def resolving_test(self) -> tuple[str, ...]:
        """What to measure to move off an unresolved state."""
        return (self.markers_missing
                if self.state.measurement_would_resolve else ())

    def as_dict(self) -> dict:
        return {"state": self.state.value, "pathway_id": self.spec.pathway_id,
                "benefit_id": self.benefit_id,
                "genotype": self.spec.genotype_label,
                "markers_measured": list(self.markers_measured),
                "markers_missing": list(self.markers_missing),
                "markers_abnormal": list(self.markers_abnormal),
                "markers_stale": list(self.markers_stale),
                "organ_evidence": list(self.organ_evidence),
                "measurement_would_resolve":
                    self.state.measurement_would_resolve,
                "resolving_test": list(self.resolving_test),
                "reason": self.reason}


def resolve_expression(spec: ExpressionSpec, ctx: ClinicalStateContext, *,
                       genotype_present: bool = True
                       ) -> ExpressionResolution:
    """Place a person on one ladder, using their actual measurements.

    Reads `ClinicalStateContext.labs` -- the canonical modality -- rather than
    a caller-supplied side channel, which is the whole point: production and
    the demo now walk the same code path, so the demo cannot drift into
    claiming behavior production does not have.
    """
    if not genotype_present:
        return ExpressionResolution(ExpressionState.NOT_APPLICABLE, spec,
                                    reason="risk genotype absent")

    as_of: date = ctx.temporal.as_of
    sex = ctx.sex if ctx.sex in ("M", "F") else (
        "M" if (ctx.sex or "").lower().startswith("m") else
        "F" if (ctx.sex or "").lower().startswith("f") else None)

    measured, missing, abnormal, stale = [], [], [], []
    for m in spec.markers:
        latest = ctx.labs.latest(m.biomarker_id)
        if latest is None:
            missing.append(m.biomarker_id)
            continue
        measured.append(m.biomarker_id)
        age = latest.age_in_days(as_of)
        if age is not None and age > spec.max_marker_age_days:
            stale.append(m.biomarker_id)
        interp = latest.interpret(sex)
        if interp is None:
            continue
        if (interp.is_high if m.direction == "high" else interp.is_low):
            abnormal.append(m.biomarker_id)

    # Organ involvement outranks biochemistry: once an organ is affected, the
    # question is management, not detection, whatever the current markers say.
    # A treated patient can have normal iron studies and established cirrhosis.
    # `establishes_disease`, NOT `known_to_care_system`: the latter includes
    # SUSPECTED, and a differential diagnosis of cirrhosis must not move
    # someone to the most severe rung of the ladder. A workup being open is
    # a fact about usual care, not about the person's organs.
    organ = [d.condition for d in ctx.diagnoses
             if d.status.establishes_disease
             and any(c.lower() in d.condition.lower()
                     or d.condition.lower() in c.lower()
                     for c in spec.organ_conditions)]
    if organ:
        return ExpressionResolution(
            ExpressionState.ORGAN_INVOLVEMENT, spec, tuple(measured),
            tuple(missing), tuple(abnormal), tuple(stale), tuple(organ),
            reason=f"organ involvement recorded: {', '.join(organ)}")

    if abnormal:
        return ExpressionResolution(
            ExpressionState.BIOCHEMICAL_EXPRESSION, spec, tuple(measured),
            tuple(missing), tuple(abnormal), tuple(stale), (),
            reason=f"abnormal: {', '.join(abnormal)}")

    # THE CRITICAL BRANCH. Nothing measured, or a required marker missing,
    # means UNRESOLVED -- never "not expressing". Normal-what-was-measured
    # while a required marker is absent is still an unanswered question.
    required_missing = [m.biomarker_id for m in spec.markers
                        if m.required and m.biomarker_id in missing]
    if not measured or required_missing:
        return ExpressionResolution(
            ExpressionState.GENOTYPE_ONLY_UNRESOLVED, spec, tuple(measured),
            tuple(missing), (), tuple(stale), (),
            reason=("no relevant measurement on record" if not measured else
                    f"required marker(s) not measured: "
                    f"{', '.join(required_missing)}"))

    return ExpressionResolution(
        ExpressionState.NOT_CURRENTLY_EXPRESSING, spec, tuple(measured),
        tuple(missing), (), tuple(stale), (),
        reason=("all measured markers within reference"
                + (f"; STALE (> {spec.max_marker_age_days}d): "
                   f"{', '.join(stale)}" if stale else "")))


# ── the first instance: HFE hereditary hemochromatosis ──────────────────
# Benefit id matches `econ/hfe_iron_pathways.py::BENEFIT_ID` exactly. That is
# the canonical spelling -- it is the one `econ/mendelian_pathways.py` emits
# and the one `tools/coverage_frontier_v5.py` books against. The demo used to
# carry a second spelling, `benefit:hfe:iron_overload`, which shared no dedup
# bucket with it.
HFE_SPEC = ExpressionSpec(
    pathway_id="pathway:hfe:hfe_hh1_management",
    benefit_id="benefit:hfe_hh1_management",
    genotype_label="HFE C282Y/C282Y (rs1800562 A/A)",
    markers=(ExpressionMarker("ferritin", "high", required=True),
             ExpressionMarker("transferrin_sat", "high")),
    organ_conditions=("cirrhosis", "hepatic fibrosis", "hepatocellular",
                      "cardiomyopathy", "diabetes mellitus",
                      "hypogonadism", "arthropathy"),
)
