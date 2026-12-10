# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""One representation for findings from fundamentally different assays.

WHY THIS EXISTS. Every layer of GenomeLens was built as though a genomic
finding were a small variant: `(chrom, pos, ref, alt)` plus a diploid genotype
string. That assumption is wrong for most of a genome, and each place it broke
it broke silently:

  * a hemizygous male G6PD call does not fit a two-character genotype string,
    so a deficient male could receive no verdict at all;
  * a 40 kb deletion has no REF and no ALT, and forcing one produces an
    anchor base that means nothing;
  * a star allele is a phased haplotype, not a position -- and CYP2D6 also
    has copy number and hybrid structures;
  * an HLA type is an allele name at a locus, and a tag SNP standing in for
    one is a different claim with different confidence;
  * a repeat expansion is a COUNT with a confidence interval;
  * an mtDNA variant has heteroplasmy, which is a fraction, not a dosage of
    0, 1 or 2.

So the shared object holds what is genuinely common -- identity status,
evidence, clinical contexts, provenance -- and each modality carries its own
payload with its own schema. Nothing is coerced into a coordinate it does not
have.

WHAT THIS IS NOT. It holds no economics and imports nothing from `econ/`. It
is the interface the one economic engine consumes, which is what lets a
BRCA1 SNV and a BRCA1 exon deletion arrive at the same clinical pathway and
therefore the same single benefit.
"""
from __future__ import annotations

from dataclasses import dataclass, field
from enum import Enum


class Modality(Enum):
    """How the biology was established. Never how it is valued.

    The modality decides what evidence is needed to believe a finding. It must
    not decide the arithmetic applied afterwards -- an SV that implies the same
    intervention as an SNV is worth the same, and gets it from the same engine.
    """

    SMALL_VARIANT = "small_variant"
    STRUCTURAL_VARIANT = "structural_variant"
    CNV = "cnv"
    HLA = "hla"
    PGX_HAPLOTYPE = "pgx_haplotype"
    REPEAT_EXPANSION = "repeat_expansion"
    MITOCHONDRIAL = "mitochondrial"
    POLYGENIC = "polygenic"
    COMPOUND_GENE_STATE = "compound_gene_state"
    NONCODING_REGULATORY = "noncoding_regulatory"

    @property
    def uses_point_coordinates(self) -> bool:
        """Whether `(chrom, pos, ref, alt)` is a meaningful identity here."""
        return self in (Modality.SMALL_VARIANT, Modality.MITOCHONDRIAL,
                        Modality.NONCODING_REGULATORY)


class EvidenceStatus(Enum):
    """Whether the assay actually supports the claim being made.

    Separate from identity: identity asks "which biological event is this?",
    evidence asks "did we see it well enough?".
    """

    POSITIVE = "positive"
    REFERENCE_ADEQUATE_DEPTH = "reference_adequate_depth"
    """Observed as reference at adequate depth. A real negative for an SNV,
    and NOT a negative for anything the caller cannot see -- a reference block
    from a caller without local assembly cannot exclude a repeat-context
    indel."""

    LOW_DEPTH = "low_depth"
    NOT_IN_CALLSET = "not_in_callset"
    CALLER_CANNOT_ASSESS = "caller_cannot_assess"
    """The locus was covered and this caller cannot answer the question. The
    honest state for a repeat expansion in a short-read small-variant VCF."""

    NOT_ASSESSED = "not_assessed"

    @property
    def permits_positive_claim(self) -> bool:
        return self is EvidenceStatus.POSITIVE

    @property
    def permits_negative_claim(self) -> bool:
        """UNSUPPORTED IS NOT NEGATIVE. This property is the enforcement
        point for that rule: only an adequate-depth reference observation may
        be reported as an absence."""
        return self is EvidenceStatus.REFERENCE_ADEQUATE_DEPTH


# ── modality payloads ──────────────────────────────────────────────────────
#
# Each carries the fields its own identity actually needs. They deliberately
# do not share a base class with coordinates on it.

@dataclass(frozen=True)
class SmallVariantPayload:
    chrom: str = ""
    pos: int | None = None
    ref: str = ""
    alt: str = ""
    rsid: str = ""
    genotype: str = ""
    allele_count: int | None = None
    ploidy: int | None = None


@dataclass(frozen=True)
class StructuralVariantPayload:
    """An SV is an EVENT with breakpoints, not a substitution.

    `ref`/`alt` are absent on purpose. A single anchor base cannot represent a
    deletion, and the project has already been bitten by that: a single-letter
    allele stored for BRCA1 185delAG is counted against the anchor base, which
    makes the call arbitrary in both directions.
    """

    chrom: str = ""
    start: int | None = None
    end: int | None = None
    svtype: str = ""
    svlen: int | None = None
    ci_pos: tuple[int, int] | None = None
    ci_end: tuple[int, int] | None = None
    orientation: str = ""
    partner_chrom: str = ""
    partner_pos: int | None = None
    inserted_sequence: str = ""
    copy_number: float | None = None
    genotype: str = ""
    caller: str = ""
    quality: float | None = None
    external_ids: tuple[str, ...] = ()
    filter_status: str = ""


@dataclass(frozen=True)
class HlaPayload:
    """An allele name at a locus, plus HOW it was determined.

    `typing_method` is not decoration. A tag SNP standing in for HLA-B*57:01
    is a documented proxy, not the allele, and the carrier panel's own row
    says so. Collapsing the two would let a proxy inherit a direct type's
    confidence.
    """

    locus: str = ""
    allele: str = ""
    second_allele: str = ""
    typing_method: str = "unknown"      # direct | imputed | tag_proxy
    tag_rsids: tuple[str, ...] = ()
    confidence: float | None = None
    resolution_fields: int | None = None


@dataclass(frozen=True)
class PgxHaplotypePayload:
    """A star allele is a phased haplotype, and sometimes a copy number.

    `phase_known` and `copy_number_known` exist so CYP2D6 cannot pretend that
    unphased SNP calls resolved a diplotype. They default False.
    """

    gene: str = ""
    diplotype: str = ""
    allele_1: str = ""
    allele_2: str = ""
    phenotype: str = ""
    activity_score: float | None = None
    phase_known: bool = False
    copy_number_known: bool = False
    copy_number: float | None = None
    structural_variation: str = ""
    defining_rsids: tuple[str, ...] = ()
    tested_alleles: tuple[str, ...] = ()
    untested_alleles: tuple[str, ...] = ()


@dataclass(frozen=True)
class RepeatExpansionPayload:
    """A count with an interval, against a threshold."""

    locus: str = ""
    gene: str = ""
    motif: str = ""
    repeat_count: int | None = None
    repeat_count_ci: tuple[int, int] | None = None
    allele_counts: tuple[int, ...] = ()
    pathogenic_threshold: int | None = None
    premutation_threshold: int | None = None
    caller: str = ""


@dataclass(frozen=True)
class MitochondrialPayload:
    """Heteroplasmy is a FRACTION, not an allele dosage.

    Treating 0.62 heteroplasmy as "heterozygous" loses the only number that
    matters clinically: most mtDNA disorders have a threshold effect, and
    tissue sampled is not tissue affected.
    """

    position: int | None = None
    ref: str = ""
    alt: str = ""
    heteroplasmy_fraction: float | None = None
    depth: int | None = None
    homoplasmic: bool | None = None
    tissue: str = ""
    threshold_fraction: float | None = None
    haplogroup_context: str = ""


@dataclass(frozen=True)
class PolygenicPayload:
    """A score is not a finding until it crosses a decision threshold."""

    score_id: str = ""
    trait: str = ""
    n_variants: int | None = None
    n_variants_observed: int | None = None
    raw_score: float | None = None
    percentile: float | None = None
    ancestry_calibrated_for: str = ""
    sample_ancestry: str = ""
    absolute_risk: float | None = None
    absolute_risk_horizon_years: int | None = None
    decision_threshold: float | None = None
    threshold_name: str = ""
    crosses_threshold: bool | None = None


@dataclass(frozen=True)
class CompoundGeneStatePayload:
    """The gene-level genotype, which is often the real economic unit."""

    gene: str = ""
    label: str = ""
    contributing_finding_ids: tuple[str, ...] = ()
    contributing_canonical_ids: tuple[str, ...] = ()
    total_pathogenic_alleles: int | None = None
    phase_known: bool = False


@dataclass(frozen=True)
class NoncodingPayload:
    chrom: str = ""
    pos: int | None = None
    ref: str = ""
    alt: str = ""
    consequence: str = ""
    regulatory_element: str = ""
    functional_evidence: str = ""
    clinvar_significance: str = ""
    predicted_only: bool = True
    """Defaults True: a prediction is the usual case and must not be valued as
    though it were experimental support."""


@dataclass(frozen=True)
class Provenance:
    """Where the claim came from, so a reader can go and check."""

    source_callset: str = ""
    caller: str = ""
    reference_build: str = "GRCh38"
    curated_source: str = ""
    identity_evidence: str = ""
    notes: str = ""


@dataclass(frozen=True)
class ResolvedGenomicFinding:
    """A finding from any modality, ready for clinical interpretation.

    `clinical_contexts` is a list because one genomic event can carry several
    clinical meanings -- GBA N370S is a Gaucher carrier allele and a
    Parkinson's susceptibility allele, and a single clinical label would
    suppress one of them.
    """

    finding_id: str
    modality: Modality
    gene: str = ""
    locus: str = ""
    sample_id: str = ""
    genome_build: str = "GRCh38"
    identity_status: str = "identity_unknown"
    evidence_status: EvidenceStatus = EvidenceStatus.NOT_ASSESSED
    clinical_contexts: tuple[str, ...] = ()
    provenance: Provenance = field(default_factory=Provenance)
    payload: object = None
    superseded_by: str = ""

    @property
    def identity_verified(self) -> bool:
        return self.identity_status == "identity_verified"

    @property
    def may_produce_clinical_finding(self) -> bool:
        """Both gates, together. Identity says we know WHAT it is; evidence
        says the assay actually saw it."""
        return (self.identity_verified
                and self.evidence_status.permits_positive_claim
                and not self.superseded_by)

    @property
    def may_report_absence(self) -> bool:
        """Whether a NEGATIVE may be stated for this finding's locus."""
        return self.evidence_status.permits_negative_claim

    def as_dict(self) -> dict:
        import dataclasses
        pay = (dataclasses.asdict(self.payload)
               if dataclasses.is_dataclass(self.payload) else self.payload)
        return {"finding_id": self.finding_id, "modality": self.modality.value,
                "gene": self.gene, "locus": self.locus,
                "sample_id": self.sample_id, "genome_build": self.genome_build,
                "identity_status": self.identity_status,
                "evidence_status": self.evidence_status.value,
                "clinical_contexts": list(self.clinical_contexts),
                "provenance": dataclasses.asdict(self.provenance),
                "payload": pay, "superseded_by": self.superseded_by,
                "may_produce_clinical_finding":
                    self.may_produce_clinical_finding,
                "may_report_absence": self.may_report_absence}


PAYLOAD_FOR_MODALITY: dict[Modality, type] = {
    Modality.SMALL_VARIANT: SmallVariantPayload,
    Modality.STRUCTURAL_VARIANT: StructuralVariantPayload,
    Modality.CNV: StructuralVariantPayload,
    Modality.HLA: HlaPayload,
    Modality.PGX_HAPLOTYPE: PgxHaplotypePayload,
    Modality.REPEAT_EXPANSION: RepeatExpansionPayload,
    Modality.MITOCHONDRIAL: MitochondrialPayload,
    Modality.POLYGENIC: PolygenicPayload,
    Modality.COMPOUND_GENE_STATE: CompoundGeneStatePayload,
    Modality.NONCODING_REGULATORY: NoncodingPayload,
}


def validate_payload(finding: ResolvedGenomicFinding) -> list[str]:
    """Check the payload matches the declared modality.

    Catches the class of error this module exists to prevent: an SV described
    with a small-variant payload, which is how a 40 kb deletion ends up
    carrying a single anchor base.
    """
    problems: list[str] = []
    expected = PAYLOAD_FOR_MODALITY.get(finding.modality)
    if expected is None:
        problems.append(f"{finding.finding_id}: unknown modality")
        return problems
    if finding.payload is None:
        problems.append(f"{finding.finding_id}: no payload")
    elif not isinstance(finding.payload, expected):
        problems.append(
            f"{finding.finding_id}: modality {finding.modality.value} needs "
            f"{expected.__name__}, got {type(finding.payload).__name__}")
    return problems
