# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""What GenomeLens can and cannot resolve from a WGS callset, stated explicitly.

WHY THIS IS A MODULE AND NOT A README. The single most dangerous thing a
genomic report can do is let an unexamined locus read as a negative result.
The identity work already found the small-variant version of that failure --
"Not on chip (cannot determine)" printed for positions that were sequenced --
and the fix was to make the evidence state a computed value rather than a
sentence someone wrote once.

Capability accounting is the same idea one level up. A variant CLASS that this
software cannot interpret must be reported as unsupported, and unsupported must
never be presented as absent. `UNSUPPORTED` here means "we did not look", not
"there is nothing there", and :attr:`Capability.supports_negative_claim` is the
flag that keeps those apart.

The states are deliberately coarse. A three-value scale that is accurate is
worth more than a percentage that implies precision nobody measured.
"""
from __future__ import annotations

from dataclasses import dataclass
from enum import Enum


class CapabilityState(Enum):
    SUPPORTED = "supported"
    """Detected, identity-verifiable, and interpretable end to end."""

    PARTIAL = "partial"
    """Some part of the chain works and some does not -- typically detection
    without identity verification, or identity without clinical
    interpretation. The gap must be named, never averaged away."""

    UNSUPPORTED = "unsupported"
    """Not attempted. Carries no information about whether such variants are
    present in the specimen."""

    @property
    def supports_negative_claim(self) -> bool:
        """Whether silence in this class may be reported as absence.

        Only full support permits it. PARTIAL is excluded on purpose: partial
        detection produces exactly the confident-looking negative this module
        exists to prevent.
        """
        return self is CapabilityState.SUPPORTED


@dataclass(frozen=True)
class Capability:
    """One variant class, and what is honestly claimable about it."""

    name: str
    state: CapabilityState
    detection: str
    """How, or whether, events of this class are detected today."""
    identity: str
    """Whether a detected event can be resolved to a canonical identity."""
    clinical: str
    """Whether a verified event can be mapped to a clinical consequence."""
    economic: str
    """Whether a clinical consequence can reach a canonical EconPathway."""
    limitation: str = ""
    negative_claim_wording: str = ""
    """The sentence a report may use when nothing is found in this class.
    Written here so it cannot drift into implying absence."""

    @property
    def supports_negative_claim(self) -> bool:
        return self.state.supports_negative_claim


def _unsupported_wording(name: str) -> str:
    return (f"{name} were not assessed. This says nothing about whether such "
            f"variants are present in this specimen.")


# Grounded in the measured BAM-first audit: SV/CNV/STR/mosaic matched zero
# production modules; HLA exists as tag-SNP proxies only; CYP2D6 is referenced
# in 24 modules with no haplotyping or CNV calling; SMN1 and chrM have depth
# telemetry but no variant calling.
CAPABILITIES: tuple[Capability, ...] = (
    # SUPPORTED at CLASS level, which is a different question from whether
    # any individual target is verified. The chain exists end to end for
    # substitutions -- detection, pair-verified identity, clinical mapping,
    # canonical economics -- and the renderer already emits an
    # evidence-conditioned negative per locus ("No alternate allele detected,
    # with adequate sequence evidence", stating MinDP and caller). Marking the
    # class PARTIAL because some individual assertions are IDENTITY_PARTIAL
    # would conflate two levels and contradict a negative the report is
    # entitled to make. Per-target eligibility stays with the evidence state.
    Capability(
        "SNVs", CapabilityState.SUPPORTED,
        detection="read from a provider small-variant VCF; no independent calling",
        identity="canonical (assembly, chrom, pos, ref, alt) with pair-based "
                 "verification and per-ALT intent",
        clinical="curated panels plus a ClinVar x VCF screen",
        economic="reaches canonical economics where identity is verified",
        limitation="262 curated assertions remain IDENTITY_PARTIAL because "
                   "per-ALT intent is unestablished at multiallelic sites, and "
                   "those cannot produce economic value",
        negative_claim_wording="No alternate allele detected, with adequate "
                               "sequence evidence (depth and caller stated "
                               "per target)."),
    Capability(
        "Small indels", CapabilityState.PARTIAL,
        detection="read from the provider VCF",
        identity="left-aligned and REF-verified; equivalent representations at "
                 "different anchors are recognized as incomparable rather than "
                 "as mismatches",
        clinical="curated panels",
        economic="same canonical path as SNVs",
        limitation="a reference block from a pileup caller cannot establish "
                   "absence of a repeat-context indel, so such targets resolve "
                   "UNRESOLVED rather than negative",
        negative_claim_wording="Not established as absent; a reference block "
                               "from this caller does not exclude an indel."),
    Capability(
        "Structural variants", CapabilityState.UNSUPPORTED,
        detection="none; no SV callset is ingested today",
        identity="no SV identity model exists yet",
        clinical="none", economic="none",
        limitation="DEL/DUP/INS/INV/BND are not parsed, normalized or "
                   "interpreted. Interval or gene overlap would not constitute "
                   "identity verification even once parsing exists.",
        negative_claim_wording=_unsupported_wording("Structural variants")),
    Capability(
        "CNVs", CapabilityState.UNSUPPORTED,
        detection="none", identity="none", clinical="none", economic="none",
        limitation="no copy-number representation exists. Generic CNV support, "
                   "when built, will NOT constitute a CYP2D6 star-allele "
                   "caller: that locus needs haplotype and copy-number "
                   "interpretation together.",
        negative_claim_wording=_unsupported_wording("Copy-number variants")),
    Capability(
        "HLA types", CapabilityState.PARTIAL,
        detection="tag SNPs only, not typed alleles",
        identity="tag direction verified for one tag against allele frequency; "
                 "5 of 12 tags remain unverified and one counts an allele at "
                 "population frequency 0.000000",
        clinical="probabilistic inference from a tag, not a typed result",
        economic="not routed to canonical economics",
        limitation="a tag supports a statistical inference about an HLA type; "
                   "it is not an HLA typing result",
        negative_claim_wording="No risk-associated tag allele detected; this is "
                               "a tag-based inference, not HLA typing."),
    Capability(
        "Repeat expansions", CapabilityState.UNSUPPORTED,
        detection="none", identity="none", clinical="none", economic="none",
        limitation="no STR sizing. Short reads bound what is resolvable even "
                   "with a dedicated caller, so some loci will stay "
                   "unsupported by technology rather than by effort.",
        negative_claim_wording=_unsupported_wording("Repeat expansions")),
    Capability(
        "Mitochondrial variants", CapabilityState.UNSUPPORTED,
        detection="chrM depth is measured; no mtDNA variant calling",
        identity="none", clinical="none", economic="none",
        limitation="heteroplasmy fraction is not estimated",
        negative_claim_wording=_unsupported_wording("Mitochondrial variants")),
    Capability(
        "PGx haplotypes", CapabilityState.PARTIAL,
        detection="single defining SNVs per star allele",
        identity="plus-strand orientation verified for audited loci; two "
                 "confirmed coding-orientation defects remain (TPMT *3B, "
                 "CYP2D6 *4) and star-allele definitions are not derivable "
                 "from the available per-ALT data",
        clinical="genotype-to-phenotype mapping is incomplete",
        economic="no PGx pathway reaches canonical economics today",
        limitation="a star allele is a haplotype. Inferring a phenotype from "
                   "one SNV is wrong where the locus needs phase plus copy "
                   "number, which is the CYP2D6 case exactly.",
        negative_claim_wording="No assessed star-allele-defining variant "
                               "detected; diplotype not called."),
    Capability(
        "Complex loci", CapabilityState.UNSUPPORTED,
        detection="SMN1/SMN2 and PMS2 have depth telemetry only",
        identity="none", clinical="none", economic="none",
        limitation="paralogous and pseudogene-bearing loci need specialized "
                   "callers; depth alone does not resolve copy state",
        negative_claim_wording=_unsupported_wording("Complex paralogous loci")),
)

BY_NAME = {c.name: c for c in CAPABILITIES}


def summary() -> dict[str, list[str]]:
    out: dict[str, list[str]] = {s.value: [] for s in CapabilityState}
    for c in CAPABILITIES:
        out[c.state.value].append(c.name)
    return out


def may_report_absence(class_name: str) -> bool:
    c = BY_NAME.get(class_name)
    return bool(c and c.supports_negative_claim)
