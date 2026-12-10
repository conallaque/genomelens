# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Per-axis capability for every genomic modality.

`core/capabilities.py` states capability per variant CLASS in prose, with one
overall state. This adds the structured matrix: six independent axes per
modality, because they genuinely come apart. SV detection could be SUPPORTED
while SV economic modeling stays UNSUPPORTED, and reporting one number would
hide which half is missing.

THE INVARIANT THIS FILE EXISTS TO ENFORCE:

    unsupported != negative

`may_report_absence` is DERIVED, not declared, so no modality can be given
permission to state an absence by editing a field. A report may say "no
pathogenic variant detected" only where detection and normalization are both
SUPPORTED. It may never say "no repeat expansion detected" while no
repeat-expansion caller exists -- a short-read small-variant callset is silent
at those loci whether or not an expansion is present, and silence is not a
negative.
"""
from __future__ import annotations

from dataclasses import dataclass

from core.capabilities import CapabilityState as S
from core.genomic_finding import Modality

# AUTHORITATIVE FOR `may_report_absence`.
#
# Two capability modules now exist: `core/capabilities.py` keys on variant
# CLASS NAME in prose with one overall state, and this one keys on `Modality`
# with six independent axes. Where they overlap they agree, and a renderer
# must not have to guess which to consult -- so:
#
#   this module      decides whether an absence may be stated, per modality
#   core/capabilities.py  supplies the reader-facing prose and per-class
#                         limitations
#
# If they ever disagree, this module wins for the absence question, because
# `may_report_absence` here is DERIVED from the detection and normalization
# axes rather than declared, and a derived answer cannot be edited into
# permitting a claim the pipeline cannot support.


@dataclass(frozen=True)
class ModalityCapability:
    """Six axes, each answered independently."""

    modality: Modality
    detection: S
    normalization: S
    identity_verification: S
    clinical_interpretation: S
    economic_modeling: S
    basis: str = ""
    limitation: str = ""

    # ── how an UNSUPPORTED axis would become supported ────────────────────
    # A backlog row reading "specialized caller required" is not actionable:
    # it names a gap without naming what closes it, so it cannot be planned,
    # costed or licence-reviewed. These five fields turn the same row into an
    # implementable architecture. They are DESCRIPTIVE -- filling them in
    # grants no capability and cannot move `may_report_absence`, which stays
    # derived from the detection and normalization axes alone.
    external_caller: str = ""
    """The caller or interface that would supply this modality, or "" if the
    question has not been researched yet. Naming one is not adopting it."""
    caller_input_required: str = ""
    """What that caller needs from the specimen -- typically BAM/CRAM. This
    is usually the binding constraint, not the caller choice."""
    adapter_status: str = "not designed"
    """State of the canonical adapter downstream modules would consume, so
    that no scientific module parses caller-specific output itself."""
    licence_status: str = "unreviewed"
    """License and commercial-use position for the caller AND for any
    reference database it depends on. These are frequently different and
    must not be collapsed."""
    implementation_status: str = "not started"

    @property
    def is_blocked_on_input(self) -> bool:
        """True when the named caller cannot run on what this pipeline has.

        Recorded separately from "no caller chosen" because they are
        different problems with different fixes: one is a research question,
        the other is an architectural one about what the pipeline ingests.
        """
        return bool(self.caller_input_required) and self.external_caller != ""

    @property
    def may_report_absence(self) -> bool:
        """DERIVED. Stating an absence requires being able to look.

        Normalization is included because an event this pipeline cannot
        normalize is one it cannot recognize as present either -- an
        un-normalized indel at a different anchor reads as a different
        variant, so its absence is not established.
        """
        return (self.detection is S.SUPPORTED
                and self.normalization is S.SUPPORTED)

    @property
    def negative_claim_wording(self) -> str:
        if self.may_report_absence:
            return (f"No {self.modality.value.replace('_', ' ')} finding was "
                    f"detected, with adequate sequence evidence at the "
                    f"assessed loci.")
        return (f"{self.modality.value.replace('_', ' ').capitalize()} "
                f"findings were NOT assessed. This says nothing about whether "
                f"such findings are present in this specimen.")

    @property
    def may_produce_economics(self) -> bool:
        return (self.identity_verification is not S.UNSUPPORTED
                and self.clinical_interpretation is not S.UNSUPPORTED
                and self.economic_modeling is not S.UNSUPPORTED)


MODALITY_CAPABILITY: dict[Modality, ModalityCapability] = {
    Modality.SMALL_VARIANT: ModalityCapability(
        Modality.SMALL_VARIANT,
        detection=S.SUPPORTED, normalization=S.SUPPORTED,
        identity_verification=S.SUPPORTED,
        clinical_interpretation=S.SUPPORTED,
        economic_modeling=S.PARTIAL,
        basis="read from a provider small-variant VCF; canonical "
              "(assembly, chrom, pos, ref, alt) identity with pair-based "
              "verification; the renderer emits an evidence-conditioned "
              "per-locus negative",
        limitation="economic modeling is PARTIAL because most verified "
                   "findings have no applicable state-specific parameter -- "
                   "the gap is parameters, not biology"),
    Modality.STRUCTURAL_VARIANT: ModalityCapability(
        Modality.STRUCTURAL_VARIANT,
        detection=S.UNSUPPORTED, normalization=S.PARTIAL,
        identity_verification=S.PARTIAL,
        clinical_interpretation=S.PARTIAL,
        economic_modeling=S.UNSUPPORTED,
        basis="`core/sv_identity.py` normalizes caller-specific SVTYPE "
              "spellings, parses END/CIPOS/CIEND/breakends, grades matches "
              "against an evidence hierarchy, and classifies consequence "
              "against exon coordinates. No SV caller is wired in, so "
              "detection is UNSUPPORTED.",
        limitation="architecture and parser exist against synthetic VCFs; no "
                   "production SV callset is read, so no SV may be reported "
                   "present or absent"),
    Modality.CNV: ModalityCapability(
        Modality.CNV,
        detection=S.UNSUPPORTED, normalization=S.PARTIAL,
        identity_verification=S.PARTIAL,
        clinical_interpretation=S.PARTIAL,
        economic_modeling=S.UNSUPPORTED,
        basis="shares the SV identity object; a CNV additionally requires a "
              "copy number, and a record without one fails closed rather "
              "than defaulting to a loss",
        limitation="dosage-sensitivity is a required declaration and is not "
                   "populated, so a whole-gene duplication resolves to "
                   "WHOLE_GENE_DUPLICATION rather than a consequence"),
    Modality.HLA: ModalityCapability(
        Modality.HLA,
        detection=S.PARTIAL, normalization=S.PARTIAL,
        identity_verification=S.PARTIAL,
        clinical_interpretation=S.SUPPORTED,
        economic_modeling=S.PARTIAL,
        basis="`core/hla_state.py` declares 11 alleles with typing method, "
              "tag rsIDs, LD quality and route owner; interpretation is "
              "SUPPORTED because the drug consequences are unambiguous",
        limitation="from a variant file alone every call is a tag proxy or "
                   "untypeable, so no allele-level absence may be reported, "
                   "and HLA-A*31:01 and HLA-B*15:02 have no tag at all. With "
                   "an alignment (--bam) and no --hla-typing file, stage 3 "
                   "types HLA-A, -B and -C directly with T1K (71 of 72 alleles "
                   "matched at two fields on 12 public 1000 Genomes genomes, "
                   "2026-10-20); a confidently typed allele is a DIRECT typing, "
                   "which the PGx HLA section (pgx/hla.py, since 2026-11-07) "
                   "and the drug-hypersensitivity entries in "
                   "risk/allergy_genetics.py read, so B*57:01, B*15:02, "
                   "A*31:01 and B*58:01 are reported present or absent there. "
                   "A --hla-typing file that says \"method\": \"direct\" (a "
                   "clinical result) is read the same way since 2026-11-25 and "
                   "takes the place of T1K; an imputed one reaches the allergy "
                   "section only. "
                   "The local-model interpretation still may not write an "
                   "absence (this section's flag stays off). Class II is not "
                   "typed from reads",
        external_caller="RECOMMENDED: a permissively licensed caller -- T1K "
                        "(MIT), Kourami or OptiType (both BSD-3-Clause) -- "
                        "so no GPL subprocess question arises. "
                        "before it is a technical one. Permissive: T1K "
                        "(MIT), Kourami (BSD-3-Clause), OptiType "
                        "(BSD-3-Clause). Copyleft: HLA*LA, arcasHLA and "
                        "HISAT-genotype are all GPL-3.0. xHLA carries no "
                        "license statement at all and is unusable on that "
                        "basis regardless of accuracy.",
        caller_input_required="aligned BAM/CRAM (or FASTQ for some). "
                              "Available via --bam, so not blocked on "
                              "ingestion.",
        adapter_status="WIRED for class I with --bam (2026-10-20): "
                       "core/hla_t1k.py runs T1K v1.0.10 on the MHC reads; "
                       "pipeline/stages/reads.py keeps the genes typed with "
                       "confidence as a DIRECT typing (hla_from_reads)",
        licence_status="TOOL LICENSES VERIFIED FROM SOURCE FILES. THE "
                       "REFERENCE DATABASE IS NOW ALSO RESOLVED, and it "
                       "constrains the design more than any tool license "
                       "does. IPD-IMGT/HLA is published under a Creative "
                       "Commons Attribution-NoDerivs license: commercial "
                       "use IS permitted with citation (Barker et al., "
                       "Nucleic Acids Research 2025;54:D1152-D1158), "
                       "mirroring is discouraged in favor of linking, and "
                       "-- the operative clause -- distributing a MODIFIED "
                       "version of the data requires prior permission. So "
                       "GenomeLens may call HLA commercially, and may NOT "
                       "bundle a restructured or trimmed allele table "
                       "derived from IPD-IMGT/HLA. The database is fetched "
                       "or user-supplied, never vendored. Separately, "
                       "whether invoking a GPL-3.0 caller as a subprocess "
                       "creates a distribution obligation is a legal "
                       "question and is deliberately not answered here; "
                       "choosing a permissive caller (T1K MIT, Kourami or "
                       "OptiType BSD-3-Clause) avoids needing the answer.",
        implementation_status="built 2026-10-20 for HLA class I with an "
                              "alignment; class II and runs without one are "
                              "unchanged"),
    Modality.PGX_HAPLOTYPE: ModalityCapability(
        Modality.PGX_HAPLOTYPE,
        detection=S.PARTIAL, normalization=S.PARTIAL,
        identity_verification=S.PARTIAL,
        clinical_interpretation=S.PARTIAL,
        economic_modeling=S.PARTIAL,
        basis="`pgx/state.py` declares 11 genes with tested and untested "
              "star alleles, phase and copy-number requirements; economics "
              "is drug-specific (p_rx x p_adr x rrr x adr_cost) with "
              "per-drug parameters",
        limitation="10 of 11 genes require phase that is not observed, so "
                   "every diplotype is inferred; CYP2D6 also needs copy "
                   "number: from a variant file alone it cannot identify an "
                   "ultrarapid metabolizer, while with an alignment (--bam) "
                   "stage 3 calls it with Cyrius (copy number, *5, "
                   "duplications and CYP2D6/2D7 hybrids; 11 of 12 public 1000 "
                   "Genomes diplotypes matched, the twelfth the same copies "
                   "phased differently, 2026-10-20) and pgx/cyp2d6_reads.py "
                   "scores it, so Ultrarapid is reachable; DPYD has economics "
                   "attached and no state model, plus an exchanged-rsID "
                   "identity conflict",
        external_caller="Cyrius v1.1.1 (Illumina) for CYP2D6, PINNED TO THAT "
                        "TAG; the other ten genes have no read-level caller",
        caller_input_required="aligned BAM/CRAM (--bam)",
        adapter_status="WIRED for CYP2D6 with --bam (2026-10-20): "
                       "core/cyp2d6_cyrius.py, pgx/cyp2d6_reads.py "
                       "(CPIC CC0 activity values)",
        licence_status="APACHE-2.0 AT TAG v1.1.1; PolyForm Strict on master, "
                       "so the tag is load-bearing",
        implementation_status="built 2026-10-20 for CYP2D6 with an "
                              "alignment; the other genes are unchanged"),
    Modality.REPEAT_EXPANSION: ModalityCapability(
        Modality.REPEAT_EXPANSION,
        detection=S.UNSUPPORTED, normalization=S.UNSUPPORTED,
        identity_verification=S.PARTIAL,
        clinical_interpretation=S.PARTIAL,
        economic_modeling=S.UNSUPPORTED,
        basis="six loci declared with motif and pathogenic threshold; the "
              "resolver refuses to report an absence and flags a count whose "
              "confidence interval straddles the threshold",
        limitation="a run with no alignment (--bam) assesses no repeat locus, so "
                   "the axes here describe that run. With one, stage 3 sizes "
                   "every catalog locus with ExpansionHunter (decision D-040): "
                   "alleles up to about a read length are sized, a longer one "
                   "is a lower bound, a count does not measure methylation or "
                   "interruptions, and a locus without a rule read from a "
                   "primary source is shown with its count and no category",
        external_caller="ExpansionHunter v5.0.0 (Illumina), PINNED TO THAT "
                        "TAG. Its catalog covers every locus declared here "
                        "and more -- HTT, FMR1, DMPK, FXN, C9orf72, ATXN1/2/"
                        "3/7/8OS/10, AR, ATN1, CACNA1A, TBP, RFC1, CNBP, "
                        "CSTB, JPH3, NOP56, PPP2R2B, PABPN1, NIPA1, TCF4 "
                        "and others.",
        caller_input_required="aligned BAM/CRAM, PCR-free WGS. GenomeLens "
                              "already accepts this via --bam as an input "
                              "ALONGSIDE the VCF (core/reads.py), so this is "
                              "not blocked on ingestion.",
        adapter_status=("WIRED for runs with --bam (stage 3, 2026-11-07): "
                        "core/repeat_eh.py translates ExpansionHunter's JSON "
                        "into core/repeat_calls.RepeatCall; the rules are in "
                        "REPEAT_RULES (HTT and AR in code, the rest built from "
                        "docs/evidence/repeats/ into data/repeat/repeat_rules.json "
                        "by tools/builders/build_repeat_rules.py, each read from a "
                        "primary source and checked against public genomes). A "
                        "locus with no such rule returns INDETERMINATE rather "
                        "than borrowing a neighbor's boundary."),
        licence_status="APACHE-2.0 AT TAG v5.0.0 -- commercial use and "
                       "redistribution permitted. THE TAG IS LOAD-BEARING: "
                       "the master branch was relicensed to PolyForm Strict "
                       "1.0.0, which permits noncommercial purposes only and "
                       "forbids sublicensing or transfer. v5.0.0 is the "
                       "newest tag; anything taken from master after it is "
                       "not commercially usable. Verified by reading "
                       "LICENSE.txt at each tag and at master, not from a "
                       "search summary -- a search summary reported "
                       "'Apache 2.0' without the divergence.",
        implementation_status="built 2026-11-07 for runs with an alignment (decision D-040)"),
    Modality.MITOCHONDRIAL: ModalityCapability(
        Modality.MITOCHONDRIAL,
        detection=S.UNSUPPORTED, normalization=S.PARTIAL,
        identity_verification=S.PARTIAL,
        clinical_interpretation=S.PARTIAL,
        economic_modeling=S.UNSUPPORTED,
        basis="heteroplasmy is carried as a fraction with a depth "
              "requirement and a tissue caveat; thresholds gate "
              "interpretation",
        limitation="a run with no alignment (--bam) assesses no mitochondrial "
                   "variant, so the axes here describe that run. With one, "
                   "stage 3 runs mutserve (1% detection floor, its own "
                   "strand and quality filters), HaploGrep 3 and Haplocheck "
                   "(decision D-040): single-base variants on a curated "
                   "ClinVar list are reported with their blood level; large "
                   "deletions are not looked for; blood heteroplasmy does "
                   "not bound the level in muscle or brain",
        external_caller="mutserve v2.0.3, HaploGrep 3 v3.3.2 and Haplocheck "
                        "v1.3.3 (all MIT), run on the mitochondrial reads "
                        "through core/external_callers.py (Java 17)",
        caller_input_required="aligned BAM/CRAM with mitochondrial reads "
                              "(--bam)",
        adapter_status="WIRED for runs with --bam: core/mito_reads.py (calls), "
                       "risk/mito_interpret.py (curated list and the MT-RNR1 "
                       "aminoglycoside result)",
        licence_status="MIT for all three tools at their pinned tags; the "
                       "variant list is ClinVar (public domain), MITOMAP is "
                       "not used as a data source",
        implementation_status="built 2026-11-07 for runs with an alignment (decision D-040)"),
    Modality.POLYGENIC: ModalityCapability(
        Modality.POLYGENIC,
        detection=S.SUPPORTED, normalization=S.SUPPORTED,
        identity_verification=S.PARTIAL,
        clinical_interpretation=S.PARTIAL,
        economic_modeling=S.UNSUPPORTED,
        basis="scores compute from genotypes that are present; the resolver "
              "requires validation, ancestry calibration, absolute risk, a "
              "named threshold crossing and a changed intervention before "
              "any value",
        limitation="economic modeling is UNSUPPORTED by design until a score "
                   "is wired to a real decision threshold. A percentile is "
                   "worth nothing, and this is the easiest place in the "
                   "system to manufacture value"),
    Modality.COMPOUND_GENE_STATE: ModalityCapability(
        Modality.COMPOUND_GENE_STATE,
        detection=S.SUPPORTED, normalization=S.SUPPORTED,
        identity_verification=S.SUPPORTED,
        clinical_interpretation=S.SUPPORTED,
        economic_modeling=S.PARTIAL,
        basis="`risk/carrier_clinical.resolve_sample` resolves gene-level "
              "genotypes above the per-variant layer for CFTR, HBB, GBA, "
              "MEFV, PAH plus named HFE and SERPINA1 combinations, and marks "
              "contributing alleles superseded so they cannot each be valued",
        limitation="phase is not observed, so a two-allele genotype resolves "
                   "to COMPOUND_HET_CANDIDATE rather than affected; "
                   "economics is PARTIAL for the same parameter reason as "
                   "small variants"),
    Modality.NONCODING_REGULATORY: ModalityCapability(
        Modality.NONCODING_REGULATORY,
        detection=S.PARTIAL, normalization=S.SUPPORTED,
        identity_verification=S.PARTIAL,
        clinical_interpretation=S.UNSUPPORTED,
        economic_modeling=S.UNSUPPORTED,
        basis="the resolver requires an authoritative pathogenic "
              "classification or stated experimental support; a predicted "
              "consequence is refused",
        limitation="no curated noncoding variant set is wired in, so "
                   "clinical interpretation is UNSUPPORTED -- the gate exists "
                   "and there is nothing declared to pass through it"),
}

assert set(MODALITY_CAPABILITY) == set(Modality), (
    "every modality needs a capability declaration")


def matrix() -> list[dict]:
    return [{
        "modality": c.modality.value,
        "detection": c.detection.value,
        "normalization": c.normalization.value,
        "identity_verification": c.identity_verification.value,
        "clinical_interpretation": c.clinical_interpretation.value,
        "economic_modeling": c.economic_modeling.value,
        "may_report_absence": c.may_report_absence,
        "may_produce_economics": c.may_produce_economics,
        "limitation": c.limitation,
    } for c in MODALITY_CAPABILITY.values()]


def may_report_absence(modality: Modality) -> bool:
    cap = MODALITY_CAPABILITY.get(modality)
    return bool(cap and cap.may_report_absence)


def negative_claim_wording(modality: Modality) -> str:
    cap = MODALITY_CAPABILITY.get(modality)
    if cap is None:
        return (f"{modality} was not assessed. This says nothing about "
                f"whether such findings are present.")
    return cap.negative_claim_wording
