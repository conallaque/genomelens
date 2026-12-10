# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Stage 4 of 29: VCF enrichment and profiling; sequence evidence.

Layer: L4 orchestration. The stage body is unchanged from the single-function pipeline; see `pipeline/__init__.py` for the run order."""
from __future__ import annotations

from pipeline.common import (
    log,
)
from pipeline.context import RunContext


def _orient_inverted_segments(snps_df, log) -> None:
    """E-799: rows in a segment whose strand is flipped between GRCh37 and GRCh38 are put on the GRCh38 plus strand the curated rows use (a GRCh37 callset states GRCh37 plus-strand letters)."""
    try:
        from core.strand_segments import to_grch38_orientation
        n = to_grch38_orientation(snps_df)
        if n:
            log(f"  {n} genotype(s) in GRCh37 inverted segments put on the GRCh38 plus strand")
    except Exception as e:
        log(f"  WARNING: inverted-segment orientation failed: {e}")


def run(ctx: RunContext):
    """Stage 4 of 29: VCF enrichment and profiling; sequence evidence.

    Reads: detected_build, read_source, snps_df, vcf_profile.
    Writes: evidence_provenance, evidence_reader, snps_df, vcf_profile.
    """
    args = ctx.args
    if "detected_build" in ctx:
        detected_build = ctx.detected_build
    if "snps_df" in ctx:
        snps_df = ctx.snps_df
    if "vcf_profile" in ctx:
        vcf_profile = ctx.vcf_profile
    try:
        from core import genome_input
        if genome_input.looks_like_vcf(args.dna_file):
            log(f"Input detected as VCF (build: {detected_build}). Enriching + profiling ...")
            snps_df, vcf_profile = genome_input.enrich_and_profile_vcf(
                snps_df, args.dna_file, detected_build, log=log)
            # enrichment rebuilds the frame; re-stamp so .attrs survives it
            from core import assay as _assay2
            # the SAME decision as at intake: a VCF is sequence-derived unless its header says it is an array's or the person declared it so (`core/assay.py`)
            _assay2.stamp_from_path(snps_df, args.dna_file, declared=getattr(args, "assay_scope", None))
            # THE BUILD MUST BE RE-STAMPED TOO. `.attrs` does not survive the
            # concat inside enrichment (see the note where `detected_build` is
            # captured), and only the assay was restored here. Without a build
            # on the frame `resolve_locus` refuses every callable-region mask
            # lookup as MASK_BUILD_UNSUPPORTED, so on a variant-only WGS VCF
            # every homozygous-reference locus was reported "not tested" in the
            # modules downstream -- measured on HG002: 47 carrier genes and 13
            # traits untested with a vouching mask installed.
            if detected_build in ("grch37", "grch38"):
                snps_df.attrs["build"] = detected_build
    except Exception as e:
        log(f"  WARNING: VCF enrichment failed: {e}")

    _orient_inverted_segments(snps_df, log)       # E-799

    # ── Sequence-evidence layer ───────────────────────────────────────────
    # The callset already carries depth, allele depths, genotype quality and
    # reference-block MinDP, and the caller is named in its own header. None of
    # it reached interpretation, so no locus could be given an evidence state.
    # Indexed point lookups, so asking about the panel costs seeks rather than
    # a rescan of the whole file.
    evidence_reader = None
    evidence_provenance = None
    try:
        from core.evidence import EvidenceReader
        if genome_input.looks_like_vcf(args.dna_file):
            _er = EvidenceReader(args.dna_file, assembly=detected_build)
            if _er.available:
                evidence_reader = _er
                from core.evidence import set_active_reader as _set_reader
                _set_reader(_er)
                from pgx.definition_calls import (
                    set_alignment as _set_alignment,  # the reads, when `--bam` is given, phase heterozygous defining sites the VCF leaves unphased
                )
                _set_alignment(getattr(args, "bam", None), getattr(args, "reference", None))
                evidence_provenance = {
                    **_er.provenance,
                    "capability": {
                        "name": _er.capability.name,
                        "version": _er.capability.version,
                        "local_assembly": _er.capability.local_assembly,
                        "refblock_excludes_indels": _er.capability.refblock_excludes_indels,
                        "refblock_excludes_snvs": _er.capability.refblock_excludes_snvs,
                        "basis": _er.capability.basis,
                    },
                }
                log(f"  Sequence evidence: caller {_er.capability.name} "
                    f"{_er.capability.version} "
                    f"(local assembly: {_er.capability.local_assembly})")
                # The locus resolver reads this: a reference block from a caller documented to exclude indels in its blocks may establish "no indel here"
                try:
                    snps_df.attrs["refblock_excludes_indels"] = bool(_er.capability.refblock_excludes_indels)
                    snps_df.attrs["caller_name"] = _er.capability.name
                except AttributeError:     # a capability record without that field
                    pass
            else:
                _er.close()
                log("  Sequence evidence: no index available, evidence states "
                    "not assigned")
    except Exception as _ee:
        log(f"  Sequence evidence unavailable: {_ee}")
    # ── the ABO O-allele determinant from the reads, when the file holds no record of it (P1, 2026-12-01; core/abo_reads.py) ──
    try:
        _rs = ctx.read_source if "read_source" in ctx else None
        if _rs is not None and "snps_df" in locals():
            from core import abo_reads as _abo
            _reading = _abo.o_allele_from_reads(_rs, snps_df, detected_build if "detected_build" in locals() else None)
            if _reading is not None:
                snps_df = _abo.apply(snps_df, _reading)
                log(f"  ABO rs8176719 from the reads: {_reading['reason']}")
    except Exception as _ae:                                  # a reading that cannot run leaves the site as the file left it
        log(f"  ABO rs8176719 from the reads: not read ({type(_ae).__name__})")
    ctx.save(locals(), ("evidence_provenance", "evidence_reader", "snps_df", "vcf_profile",))
