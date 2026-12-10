# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Genome x laboratory clinical-state resolution.

Genotype says which biological pathway may exist. Bloodwork can say whether
that pathway is expressing now. Combining them resolves a patient-specific
state that neither source produces alone -- and the combination is
PATHWAY-SPECIFIC, declared per pathway, never a global rule.

There is deliberately no "abnormal labs increase value" mechanism here. There
is no such clinical rule to encode: a raised ALT is decisive for a liver
pathway and irrelevant to a thiopurine dosing decision, and a normal ferritin
means something quite different in a C282Y homozygote (not expressing yet)
than in a person with no HFE variant (nothing to express).

Each resolver declares exactly which markers it reads and why. Where the
biomarker catalog does not carry the marker a pathway would need, the pathway
is declared unsupported rather than approximated -- see `G6PD_ENZYME`.
"""

from __future__ import annotations

from dataclasses import dataclass
from datetime import date
from enum import Enum

from core.clinical_measurement import MeasurementSet
from core.phenotype_evidence import (PhenotypeEvidence, PhenotypeRequirement,
                                     PhenotypeState,
                                     resolve_phenotype_evidence)


class ExpressionState(Enum):
    """Whether a genotype-defined pathway is expressing in this person now."""

    NOT_APPLICABLE = "not_applicable"
    """The pathway does not express in measurable chemistry, so the question
    is malformed rather than unanswered."""

    UNRESOLVED = "unresolved"
    """Labs missing, stale, undated or an incomplete panel. The genotype
    stands and current expression is simply unknown. This is NOT
    'not expressing'."""

    NOT_EXPRESSING = "not_expressing"
    """Measured, current, in range. Genetically at risk with no biochemical
    expression today -- a surveillance situation, not a treatment one."""

    PARTIAL_OR_CONFLICTING = "partial_or_conflicting"

    EXPRESSING = "expressing"
    """Confirmatory markers abnormal in the predicted direction."""

    ORGAN_INVOLVEMENT_SUSPECTED = "organ_involvement_suspected"
    """Expressing, plus markers suggesting the affected organ is involved.
    SUSPECTED, not established: raised transaminases are consistent with
    hepatic involvement and are also raised by alcohol, fatty liver, and
    dozens of other things. Establishing end-organ disease needs imaging,
    biopsy or elastography, none of which GenomeLens sees."""


@dataclass(frozen=True)
class PathwayPhenotypeSpec:
    """One pathway's declared laboratory expectations."""

    pathway_id: str
    gene: str
    requirement: PhenotypeRequirement
    organ_markers: tuple[str, ...] = ()
    """Markers suggesting end-organ involvement once expression is
    confirmed. Only read when expression is already confirmed -- an abnormal
    ALT on its own says nothing about iron."""

    organ_marker_note: str = ""
    supported: bool = True
    unsupported_reason: str = ""

    def resolve(self, measurements: MeasurementSet, *,
                sex: str | None = None, as_of: date | None = None
                ) -> "ResolvedPhenotypeState":
        return resolve_expression(self, measurements, sex=sex, as_of=as_of)


@dataclass(frozen=True)
class ResolvedPhenotypeState:
    """Genotype-relevant pathway + what the labs say about it today."""

    pathway_id: str
    expression: ExpressionState
    phenotype: PhenotypeEvidence
    organ_markers_abnormal: tuple[str, ...] = ()
    management_implication: str = ""
    caveat: str = ""

    @property
    def is_resolved(self) -> bool:
        return self.expression not in (ExpressionState.UNRESOLVED,)

    @property
    def supports_treatment_pathway(self) -> bool:
        """Only confirmed expression licenses a treatment pathway. Penetrance
        alone never does, and neither does a genotype with no labs."""
        return self.expression in (ExpressionState.EXPRESSING,
                                   ExpressionState.ORGAN_INVOLVEMENT_SUSPECTED)


def resolve_expression(spec: PathwayPhenotypeSpec,
                       measurements: MeasurementSet, *,
                       sex: str | None = None,
                       as_of: date | None = None) -> ResolvedPhenotypeState:
    """Resolve one pathway's expression state from its declared markers."""
    if not spec.supported:
        return ResolvedPhenotypeState(
            spec.pathway_id, ExpressionState.NOT_APPLICABLE,
            PhenotypeEvidence(PhenotypeState.NOT_REQUIRED,
                              spec.unsupported_reason),
            management_implication="no laboratory confirmation is available "
                                   "for this pathway",
            caveat=spec.unsupported_reason)

    ev = resolve_phenotype_evidence(spec.requirement, measurements,
                                    sex=sex, as_of=as_of)

    if ev.state is PhenotypeState.NOT_REQUIRED:
        return ResolvedPhenotypeState(spec.pathway_id,
                                      ExpressionState.NOT_APPLICABLE, ev)

    if ev.state.is_unresolved:
        return ResolvedPhenotypeState(
            spec.pathway_id, ExpressionState.UNRESOLVED, ev,
            management_implication="current expression is unknown; the "
                                   "genotype-defined risk stands unchanged")

    if ev.state is PhenotypeState.BIOCHEMICALLY_NORMAL:
        return ResolvedPhenotypeState(
            spec.pathway_id, ExpressionState.NOT_EXPRESSING, ev,
            management_implication="genetically at risk with no current "
                                   "biochemical expression: surveillance, "
                                   "not treatment",
            caveat="a normal result does not remove the genotype; it dates "
                   "the absence of expression to this measurement")

    if ev.state in (PhenotypeState.CONFLICTING, PhenotypeState.SUPPORTIVE):
        return ResolvedPhenotypeState(
            spec.pathway_id, ExpressionState.PARTIAL_OR_CONFLICTING, ev,
            management_implication="repeat or complete the panel before "
                                   "acting")

    # Confirmed. Only now are organ markers read.
    abnormal_organ = []
    for b in spec.organ_markers:
        m = measurements.latest(b)
        if m is None:
            continue
        i = m.interpret(sex or measurements.sex)
        if i is not None and i.is_high:
            abnormal_organ.append(b)

    if abnormal_organ:
        return ResolvedPhenotypeState(
            spec.pathway_id, ExpressionState.ORGAN_INVOLVEMENT_SUSPECTED, ev,
            tuple(abnormal_organ),
            management_implication="confirmed expression with markers "
                                   "suggesting organ involvement; clinical "
                                   "assessment indicated",
            caveat=spec.organ_marker_note or
                   "organ involvement is SUSPECTED from blood markers only "
                   "and requires clinical confirmation")

    return ResolvedPhenotypeState(
        spec.pathway_id, ExpressionState.EXPRESSING, ev,
        management_implication="confirmed biochemical expression; the "
                               "management pathway may be currently "
                               "indicated",
        caveat="a research pipeline result: confirm with clinical-grade "
               "testing before any management change")


# ── declared pathway specs ─────────────────────────────────────────────────

HFE_IRON = PathwayPhenotypeSpec(
    "hfe_iron_overload", "HFE",
    PhenotypeRequirement(
        confirmatory=("ferritin", "transferrin_sat"),
        supporting=("iron",),
        require_all_confirmatory=True, direction="high",
        rationale="Iron overload is defined biochemically by a raised "
                  "transferrin saturation together with a raised ferritin, "
                  "and BOTH are required here because either alone is "
                  "routinely abnormal for unrelated reasons: ferritin rises "
                  "with inflammation, alcohol and fatty liver, and "
                  "transferrin saturation is labile with fasting state. The "
                  "existing catalog already carries both, with ferritin "
                  "sex-specific (M 30-400, F 15-200 ng/mL) and transferrin "
                  "saturation 20-45%, and already names HFE on both."),
    organ_markers=("alt", "ast", "ggt"),
    organ_marker_note="Raised transaminases in confirmed iron overload are "
                      "consistent with hepatic involvement but are not "
                      "diagnostic of it; hepatic iron quantification or "
                      "elastography would be required.")

APOB_LIPID = PathwayPhenotypeSpec(
    "apob_lipid_phenotype", "APOB",
    PhenotypeRequirement(
        confirmatory=("ldl",), supporting=("apob", "non_hdl"),
        require_all_confirmatory=True, direction="high",
        rationale="A pathogenic APOB variant predicts familial "
                  "hypercholesterolemia; the current lipid phenotype "
                  "determines treatment intensity. LDL-C is confirmatory "
                  "because it is what lipid guidelines threshold on; ApoB "
                  "and non-HDL support it. All three exist in the catalog, "
                  "non-HDL as a derived marker."))

HEMOGLOBINOPATHY_CBC = PathwayPhenotypeSpec(
    "hemoglobinopathy_red_cell_indices", "HBB",
    PhenotypeRequirement(
        confirmatory=("mcv",), supporting=("hemoglobin", "hematocrit"),
        require_all_confirmatory=True, direction="low",
        rationale="A low MCV with a normal-to-raised red cell count is the "
                  "classic thalassemia-trait index picture and helps "
                  "separate a carrier from an affected state. LIMITED "
                  "SUPPORT: the catalog has MCV, hemoglobin and hematocrit "
                  "but carries NO hemolysis markers -- no reticulocyte "
                  "count, LDH, haptoglobin or indirect bilirubin -- so an "
                  "affected hemolytic state cannot be confirmed here, only "
                  "suggested."))

G6PD_ENZYME = PathwayPhenotypeSpec(
    "g6pd_enzyme_activity", "G6PD",
    PhenotypeRequirement(),
    supported=False,
    unsupported_reason="G6PD enzyme activity is not in the biomarker "
                       "catalog, and no combination of the markers that are "
                       "there is a substitute for it. The brief forbids "
                       "inventing a marker to make a pathway reachable, so "
                       "this pathway is declared unsupported rather than "
                       "approximated from hemoglobin or bilirubin.")

PHENOTYPE_SPECS: dict[str, PathwayPhenotypeSpec] = {
    s.pathway_id: s for s in
    (HFE_IRON, APOB_LIPID, HEMOGLOBINOPATHY_CBC, G6PD_ENZYME)
}
