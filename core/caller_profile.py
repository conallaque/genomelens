# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""What a variant caller can and cannot establish.

WHY THIS EXISTS. A gVCF reference block asserts that the caller reported no
variant across a span. Whether that is *evidence of absence* depends on the
caller, not on the genome.

The measured case: F508del sits inside a reference block on the 30x
genome at chr7:117,559,480-117,562,379 with MinDP 18. Eighteen reads minimum,
across 2,900 bp, and nothing called. That is not a coverage failure. The
callset was produced by `bcftools mpileup` + `bcftools call`, a pileup caller
with no local assembly -- the class that under-calls short indels in repeat
context. The same block, at the same depth, IS reasonable evidence of
hom-reference for a single-base substitution.

So one reference block yields different evidence states for different variant
classes, and the discriminating fact is a property of the caller. Recording it
here, as a declared capability, is what makes that a derived conclusion rather
than a hardcoded indel exception buried in carrier logic.

Nothing in this module infers capability from behavior. Each entry is a claim
about a named caller, and an unrecognized caller gets the conservative profile.
"""
from __future__ import annotations

from dataclasses import dataclass


@dataclass(frozen=True)
class CallerCapability:
    """What this caller's output supports as a claim."""

    name: str
    version: str = ""
    # Local re-assembly of reads around a candidate site. The property that
    # separates callers which resolve repeat-context indels from those which
    # do not.
    local_assembly: bool = False
    # Whether a reference block from this caller may establish absence of an
    # indel. False for pileup callers even at high depth.
    refblock_excludes_indels: bool = False
    # Whether a reference block may establish absence of a substitution given
    # adequate depth. True for every germline caller here.
    refblock_excludes_snvs: bool = True
    basis: str = ""

    @property
    def is_conservative_default(self) -> bool:
        return self.name == "unknown"


# Keyed on the lowercase token that appears in a VCF header. Order matters:
# the first token found in the header wins, so more specific tokens come first.
_PROFILES: tuple[tuple[str, CallerCapability], ...] = (
    ("deepvariant", CallerCapability(
        name="deepvariant", local_assembly=True,
        refblock_excludes_indels=True,
        basis="CNN over pileup images with local realignment; validated indel "
              "recall on GIAB benchmarks")),
    # Illumina DRAGEN (the pipeline behind most 30x consumer genomes). Documented behavior: SNVs and indels are called by column-wise detection plus local de novo assembly of
    # haplotypes, and a gVCF position is hom-ref only when the reads support neither a variant nor the artificial <NON_REF> allele, scored as a Phred-scaled hom-ref GQ
    # (help.dragen.illumina.com, DRAGEN small-variant calling and gVCF output). Applied only when the header names DRAGEN; any other header is unaffected.
    ("dragen", CallerCapability(
        name="dragen", local_assembly=True, refblock_excludes_indels=True,
        basis="local de novo haplotype assembly; gVCF hom-ref confidence counts reads that support neither the reference nor any variant (NON_REF)")),
    ("haplotypecaller", CallerCapability(
        name="gatk_haplotypecaller", local_assembly=True,
        refblock_excludes_indels=True,
        basis="local de novo assembly of each active region")),
    ("gatk", CallerCapability(
        name="gatk", local_assembly=True, refblock_excludes_indels=True,
        basis="assembly-based germline calling")),
    ("strelka", CallerCapability(
        name="strelka2", local_assembly=True, refblock_excludes_indels=True,
        basis="candidate indel realignment")),
    ("freebayes", CallerCapability(
        name="freebayes", local_assembly=True, refblock_excludes_indels=False,
        basis="haplotype-based within a window; indel sensitivity in long "
              "repeats not established here")),
    # The caller behind the validation genome.
    ("bcftools", CallerCapability(
        name="bcftools_mpileup", local_assembly=False,
        refblock_excludes_indels=False,
        basis="pileup/consensus calling without local reassembly; reduced "
              "sensitivity to short indels in repeat context, so a reference "
              "block does not exclude one")),
    ("samtools", CallerCapability(
        name="samtools_mpileup", local_assembly=False,
        refblock_excludes_indels=False,
        basis="pileup calling without local reassembly")),
    # Genotyping arrays assay fixed positions. A position that was not on the
    # array was not examined at all, so nothing about it is excluded.
    ("array", CallerCapability(
        name="array", local_assembly=False,
        refblock_excludes_indels=False, refblock_excludes_snvs=False,
        basis="fixed-content genotyping array; only typed positions are "
              "examined and there are no reference blocks")),
)

UNKNOWN = CallerCapability(
    name="unknown", local_assembly=False,
    refblock_excludes_indels=False, refblock_excludes_snvs=False,
    basis="caller not identified from the header; no capability is assumed, so "
          "no negative claim is supported")


def capability_for(caller_token: str, version: str = "") -> CallerCapability:
    """Capability for a caller named in a VCF header.

    An unrecognized caller returns ``UNKNOWN``, which supports no negative
    claim at all. That is deliberate: guessing a capability is how an
    unexamined locus comes to be reported as screened negative.
    """
    tok = (caller_token or "").strip().lower()
    if not tok:
        return UNKNOWN
    for needle, cap in _PROFILES:
        if needle in tok:
            return CallerCapability(
                name=cap.name, version=version or "",
                local_assembly=cap.local_assembly,
                refblock_excludes_indels=cap.refblock_excludes_indels,
                refblock_excludes_snvs=cap.refblock_excludes_snvs,
                basis=cap.basis)
    return CallerCapability(
        name=tok, version=version or "",
        local_assembly=UNKNOWN.local_assembly,
        refblock_excludes_indels=UNKNOWN.refblock_excludes_indels,
        refblock_excludes_snvs=UNKNOWN.refblock_excludes_snvs,
        basis=UNKNOWN.basis)
