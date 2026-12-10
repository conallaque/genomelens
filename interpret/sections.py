# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The section taxonomy, and why it is a VIEW rather than a partition.

A NAIVE TAXONOMY IS CLINICALLY UNSAFE HERE, for two reasons found by review
of this repository rather than by reasoning from the outside.

FIRST, SECTIONS ARE NOT A PARTITION. One genomic event can carry several
clinical meanings, and `core/genomic_finding.py:281-285` states the
consequence directly: `clinical_contexts` is a tuple because GBA N370S is a
Gaucher carrier allele AND a Parkinson's susceptibility allele, so "a single
clinical label would suppress one of them." A finding may therefore appear
in several sections and receive one interpretation per meaning. Coverage is
accounted per (section, finding) pair for exactly this reason.

SECOND, AN UNSUPPORTED MODALITY IS NOT AN EMPTY ONE. `core/capability_matrix.py`
is the authoritative gate -- it derives `may_report_absence` from the
detection and normalization axes rather than declaring it, so it "cannot be
edited into permitting a claim the pipeline cannot support." Structural
variants, CNVs, repeat expansions and clinical mtDNA have NO production
producer in this repository. Handing a model an empty finding list for one
of those invites it to write a reassuring negative, which is the single
worst thing this engine could do: a reader who sees Huntington's absent from
a report will infer it was tested for. So an unsupported section is built
from the CAPABILITY RECORD, carries zero findings, and states what was not
assessed in the capability module's own words.

The grouping keys below are not efficiency choices. Each one is forced by a
place where splitting changes the clinical answer; the comment on each says
which.
"""
from __future__ import annotations

from dataclasses import dataclass
from enum import Enum


class Section(str, Enum):
    """Interpretation sections.

    Mapped onto `core.clinical_state.PathwayOwner` where one exists, so this
    taxonomy does not become a second, divergent notion of ownership.
    """

    CLINICAL_VARIANTS = "clinical_variants"
    PHARMACOGENOMICS = "pharmacogenomics"
    CARRIER_REPRODUCTIVE = "carrier_reproductive"
    RISK_SUSCEPTIBILITY = "risk_susceptibility"
    HLA = "hla"
    STRUCTURAL_VARIANTS = "structural_variants"
    REPEAT_EXPANSIONS = "repeat_expansions"
    MITOCHONDRIAL = "mitochondrial"
    POLYGENIC = "polygenic"
    GENOME_PHENOTYPE = "genome_phenotype"
    MODULE_NOTES = "module_notes"
    OTHER_REVIEW = "other_review"
    """Reported, not valued. Maps to PathwayOwner.NONE."""


@dataclass(frozen=True)
class SectionSpec:
    """How one section is grouped, and whether it may exist at all."""

    section: Section
    title: str
    grouping_key: str
    grouping_rationale: str
    modality_names: tuple[str, ...] = ()
    """`core.genomic_finding.Modality` member names this section reports.
    Empty means the section is not modality-scoped (a clinical purpose)."""
    pathway_owner: str = ""
    supported: bool = True
    unsupported_reason: str = ""


#: Sections with no production producer, deliberately EXCLUDED from the
#: required production set rather than padded with an empty placeholder.
#:
#: A section that exists only to satisfy a taxonomy is worse than one that
#: is absent with a reason: it invites a reader to conclude that nothing was
#: found, when in fact nothing was looked for. Fewer meaningful sections
#: beat decorative completeness.
NO_PRODUCER_SECTIONS = frozenset({"other_review"})


#: Loci declared in `core/modality_resolvers.py` but never called by any
#: production path. Enumerated BY NAME because a reader who does not see
#: Huntington's in a genomic report will assume it was excluded.
DECLARED_UNCALLED_REPEAT_LOCI = ("HTT", "FMR1", "DMPK", "FXN", "C9orf72",
                                 "ATXN1")

SECTION_SPECS: dict[Section, SectionSpec] = {
    Section.CLINICAL_VARIANTS: SectionSpec(
        Section.CLINICAL_VARIANTS, "Clinical findings", "gene",
        "Compound heterozygosity is a gene-level question. "
        "core/clinical_state.py:544-555 returns COMPOUND_HET_CANDIDATE only "
        "when it can see another pathogenic allele in the SAME gene; split "
        "the gene across batches and one candidate becomes two independent "
        "carrier findings -- a downgrade from 'possibly affected, needs "
        "phasing' to 'two silent traits', and specifically not two carrier "
        "values to be summed.",
        modality_names=("SMALL_VARIANT",),
        pathway_owner="clinical_variants"),
    Section.PHARMACOGENOMICS: SectionSpec(
        Section.PHARMACOGENOMICS, "Medication findings", "gene",
        "A star allele is a HAPLOTYPE, not an independent SNP. "
        "pgx/core.py:621-648 runs two passes so a variant that is a core "
        "member of another allele subtracts its effect once: rs1065852 "
        "(*10) is subsumed_by rs3892097 (*4). Batch them apart and the "
        "parent dosage is invisible, 0.5 is subtracted twice, and a *4/*10 "
        "activity score of 0.25 becomes 0.0 -- reporting a genuine CPIC "
        "intermediate metabolizer as a POOR metabolizer, with no error and "
        "no missing row. `variant_calls` therefore stays NESTED under the "
        "gene and is never flattened into batch rows.",
        modality_names=("PGX_HAPLOTYPE",), pathway_owner="pgx"),
    Section.CARRIER_REPRODUCTIVE: SectionSpec(
        Section.CARRIER_REPRODUCTIVE, "Family planning findings", "gene",
        "risk/carrier_clinical.py:1338-1364 declares six NAMED compound "
        "genotypes keyed on a frozenset of canonical ids -- HbS+HbC is HbSC "
        "disease, not two carrier findings. resolve_sample marks "
        "contributors superseded_by precisely so one condition is not "
        "valued twice while also being mislabeled. A superseded finding "
        "must never travel in a different batch from the compound that "
        "supersedes it.",
        modality_names=("SMALL_VARIANT", "COMPOUND_GENE_STATE"),
        pathway_owner="carrier"),
    Section.RISK_SUSCEPTIBILITY: SectionSpec(
        Section.RISK_SUSCEPTIBILITY, "Health risk findings", "condition",
        "pgx/interactions.py declares multi-variant patterns that only mean "
        "anything read together: MTHFR C677T + A1298C compound "
        "heterozygosity approaches homozygous C677T functionally and is "
        "'missed because each variant is reported alone'. Interaction sets "
        "are whole units.",
        modality_names=("SMALL_VARIANT",)),
    Section.HLA: SectionSpec(
        Section.HLA, "Immune-type findings", "(allele, drug)",
        "core/hla_state.py:205-214: a tag result and a direct type both "
        "mean 'do not prescribe abacavir' -- one clinical decision, one "
        "benefit id. Every call in this repository is a TAG PROXY or "
        "UNTYPEABLE; none is direct, so no allele-level absence may be "
        "reported. The allele, drug, typing method, LD quality and ancestry "
        "caveat travel together, because a negative tag in non-European "
        "ancestry is not a negative type.",
        modality_names=("HLA",), pathway_owner="hla",
        supported=True),
    Section.POLYGENIC: SectionSpec(
        Section.POLYGENIC, "Polygenic scores", "score_id",
        "A percentile without an absolute risk and a named threshold is not "
        "a finding. core/modality_resolvers.resolve_prs declares the ladder "
        "that would make one, and it has no production callers -- so this "
        "section carries percentiles as percentiles and must not emit a "
        "negative on the strength of may_report_absence being True.",
        modality_names=("POLYGENIC",), pathway_owner="prs"),
    Section.GENOME_PHENOTYPE: SectionSpec(
        Section.GENOME_PHENOTYPE, "Genome and bloodwork", "pathway_id",
        "core/genome_phenotype.py:179-198 requires BOTH ferritin and "
        "transferrin saturation for HFE, because either alone is routinely "
        "abnormal for unrelated reasons. phenotype_evidence.py:207-215 "
        "returns INSUFFICIENT on a partial panel, and one-of-two abnormal "
        "is CONFLICTING rather than partial confirmation. Organ markers "
        "(ALT/AST/GGT) are only read once expression is confirmed: alone in "
        "a batch, a model will connect transaminases to iron overload "
        "unprompted. Genotype plus every confirmatory marker plus organ "
        "markers form ONE unit.",
        pathway_owner=""),
    Section.MODULE_NOTES: SectionSpec(
        Section.MODULE_NOTES, "Module notes", "module",
        "One note per descriptive module (D7c extension, 2026-11-23): a module's digest is read whole, because a note "
        "about a trait panel that dropped half its rows would describe a different person. It is a view across "
        "modules with no modality of its own, so it may never report absence, and its units carry no presence "
        "authority: these modules state tendencies, and the clinical sections own the decisions. A module a clinical "
        "section already owns is not built here; `interpret.candidates.MODULE_NOTES_NOT_BUILT` says why for each.",
        modality_names=(), pathway_owner=""),
    Section.STRUCTURAL_VARIANTS: SectionSpec(
        Section.STRUCTURAL_VARIANTS, "Structural variants", "n/a",
        "No grouping: no findings. Built from the capability record.",
        modality_names=("STRUCTURAL_VARIANT", "CNV"), supported=False,
        unsupported_reason=(
            "core/sv_identity.py exists and parses synthetic VCFs, but has "
            "no production importer: no SV callset is read, so no SV may be "
            "reported present OR absent")),
    Section.REPEAT_EXPANSIONS: SectionSpec(
        Section.REPEAT_EXPANSIONS, "Repeat expansions", "n/a",
        "No grouping: no findings. Every declared locus is listed as NOT "
        "ASSESSED by name.",
        modality_names=("REPEAT_EXPANSION",), supported=False,
        unsupported_reason=(
            "core/modality_resolvers.py declares thresholds for "
            + ", ".join(DECLARED_UNCALLED_REPEAT_LOCI)
            + " and resolve_repeat_locus has no production caller, so a "
              "report cannot say 'no expansion detected' at any of them")),
    Section.MITOCHONDRIAL: SectionSpec(
        Section.MITOCHONDRIAL, "Mitochondrial", "n/a",
        "No grouping: no clinical findings. Haplogroup output belongs to "
        "ancestry, not here.",
        modality_names=("MITOCHONDRIAL",), supported=False,
        unsupported_reason=(
            "mt haplogroup calling IS in production, but its marker table "
            "carries lineage fields only -- no pathogenic or disease "
            "annotation -- and no mtDNA-aware caller with NUMT filtering "
            "exists, so heteroplasmy cannot be quantified. Routing "
            "haplogroup SNPs into a clinical section would present a "
            "lineage panel as a mitochondrial disease screen")),
    Section.OTHER_REVIEW: SectionSpec(
        Section.OTHER_REVIEW, "Reported, not valued", "finding_id",
        "PathwayOwner.NONE: no route owns economics for these. Retained in "
        "the taxonomy because the concept is real, but NOT in the required "
        "production set -- see NO_PRODUCER_SECTIONS.",
        pathway_owner="none", supported=False,
        unsupported_reason=(
            "no production analysis emits a residual-review bucket, so this "
            "section has no producer. It is declared rather than dropped "
            "because PathwayOwner.NONE is a real state -- a finding that is "
            "reported but not valued -- and a future producer would belong "
            "here. Emitting an empty interpretable section instead would be "
            "decorative: it would satisfy the taxonomy while telling a "
            "reader nothing")),
}


def section_is_supported(section: Section) -> bool:
    """Whether this section may carry findings at all.

    Consults `core.capability_matrix` -- the authoritative gate -- for every
    modality the section reports, and falls back to the declared spec when
    the module or a Modality member is unavailable. `core/capabilities.py`
    is deliberately NOT used: it keys on prose class names rather than
    Modality and has no POLYGENIC entry, and capability_matrix "wins for the
    absence question" by its own docstring.
    """
    spec = SECTION_SPECS[section]
    if not spec.supported:
        return False
    if not spec.modality_names:
        return True
    try:
        from core.capability_matrix import MODALITY_CAPABILITY
        from core.genomic_finding import Modality
    except ImportError:
        return spec.supported
    for name in spec.modality_names:
        modality = getattr(Modality, name, None)
        if modality is None:
            continue
        cap = MODALITY_CAPABILITY.get(modality)
        if cap is not None and getattr(cap, "detection", None) is not None:
            if str(getattr(cap.detection, "name", "")).upper() == "SUPPORTED":
                return True
    return spec.supported


def section_may_report_absence(section: Section) -> bool:
    """Whether a NEGATIVE claim is permitted for this section.

    A different question from `section_is_supported`, and conflating them is
    how a tag-proxy result becomes a reassuring negative. HLA can carry
    findings -- every allele in `core/hla_state.py` resolves through a tag
    proxy -- yet none may be reported ABSENT, because a negative tag is not
    a negative type and `HLA-B*15:02` and `HLA-A*31:01` have no tag at all.
    B*15:02 carries carbamazepine SJS/TEN risk at 5-20% frequency in Han
    Chinese and Thai/Malay populations, so a false negative there is the
    expensive direction.

    Delegates to `core.capability_matrix.may_report_absence`, which DERIVES
    the answer from the detection and normalization axes so it cannot be
    edited into permitting an unsupported claim.
    """
    spec = SECTION_SPECS[section]
    if not spec.supported:
        return False
    if not spec.modality_names:
        return False  # a cross-axis view states no modality-level absence
    try:
        from core.capability_matrix import may_report_absence
        from core.genomic_finding import Modality
    except ImportError:
        return False
    for name in spec.modality_names:
        modality = getattr(Modality, name, None)
        if modality is None or not may_report_absence(modality):
            return False
    return True


def absence_wording(section: Section) -> str:
    """What a report may say about this section finding nothing.

    Taken from the capability module rather than composed here, so the
    wording cannot drift into a stronger claim than the pipeline supports.
    """
    spec = SECTION_SPECS[section]
    try:
        from core.capability_matrix import negative_claim_wording
        from core.genomic_finding import Modality
        for name in spec.modality_names:
            modality = getattr(Modality, name, None)
            if modality is not None:
                return negative_claim_wording(modality)
    except (ImportError, AttributeError):
        pass
    return (spec.unsupported_reason
            or f"{spec.title} was not assessed. This says nothing about "
               f"whether such findings are present.")


def unsupported_records(section: Section) -> list[dict]:
    """Rows for an unsupported section, built from capability -- never from
    an empty finding list.

    Repeat expansions enumerate their declared loci by name: an unnamed
    "not assessed" banner leaves a reader to assume Huntington's was
    excluded rather than never looked for.
    """
    spec = SECTION_SPECS[section]
    if section is Section.REPEAT_EXPANSIONS:
        return [{
            "finding_id": f"repeat:{locus}",
            "locus": locus,
            "state": "NOT_ASSESSED",
            "reason": spec.unsupported_reason,
        } for locus in DECLARED_UNCALLED_REPEAT_LOCI]
    return [{
        "finding_id": f"unsupported:{section.value}",
        "state": "UNSUPPORTED",
        "reason": spec.unsupported_reason or absence_wording(section),
    }]


def grouping_key_for(section: Section) -> str:
    return SECTION_SPECS[section].grouping_key


def taxonomy() -> list[dict]:
    """The taxonomy, for the run manifest and for review."""
    return [{
        "section": s.value,
        "title": spec.title,
        "grouping_key": spec.grouping_key,
        "supported": section_is_supported(s),
        "may_report_absence": section_may_report_absence(s),
        "modalities": list(spec.modality_names),
        "pathway_owner": spec.pathway_owner,
        "unsupported_reason": spec.unsupported_reason,
    } for s, spec in SECTION_SPECS.items()]
