# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Verify a stored allele assertion against authoritative truth, by PAIR.

Status: used by tools only; not on the production path (`validation/production_reachability.json`).

WHAT THE OLD CHECK DID AND WHY IT FAILED. The previous validator asked "is the
stored letter among this rsID's registered ALTs?". dbSNP's ALT set is a union of
all submissions -- 236 of 651 audited sites list all three other bases -- so the
answer is almost always yes, and three separate defect classes walked straight
through:

  * Factor V Leiden stores 'A', the transcript complement of the true ALT 'T'.
    'A' IS a registered ALT at that site, so membership passed while the PAIR
    (C->A vs the true C->T) was wrong. Real heterozygotes counted zero copies.
  * rs17879961 stores the ALT for p.Ile157Ser under a label reading "I157T".
    A registered ALT, a correct-looking pair, the wrong biological target.
  * rs80357906 stores 'T', which is the REFERENCE base -- membership is not even
    the relevant question, and nothing asked whether an allele can equal REF.

So verification reasons about (REF -> ALT) as a pair, plus coordinate and build,
plus -- at a multiallelic site -- per-ALT intent. Anything less returns
IDENTITY_PARTIAL rather than a pass.
"""
from __future__ import annotations

from dataclasses import dataclass
from enum import Enum

from core.variant_identity import (COMPLEMENT, SENTINELS, Harm, IdentityStatus,
                                   complement_pair, is_palindromic)


class PairFinding(Enum):
    """What the comparison of a stored pair against truth actually showed."""

    PAIR_EXACT = "pair_exact"
    REFERENCE_IS_RISK = "reference_is_risk"
    ALLELE_EQUALS_REF = "allele_equals_ref"
    REF_ALT_SWAPPED = "ref_alt_swapped"
    STRAND_REPRESENTATION = "strand_representation"
    SIBLING_ALT_ERROR = "sibling_alt_error"
    MULTIALLELIC_INTENT_UNKNOWN = "multiallelic_intent_unknown"
    NOT_A_REGISTERED_PAIR = "not_a_registered_pair"
    PALINDROMIC_UNRESOLVABLE = "palindromic_unresolvable"
    INDEL_AS_SINGLE_BASE = "indel_as_single_base"
    COORDINATE_MISMATCH = "coordinate_mismatch"
    NO_TRUTH = "no_truth"
    SENTINEL = "sentinel"


@dataclass(frozen=True)
class Verdict:
    finding: PairFinding
    status: IdentityStatus
    reason: str
    suggested_alt: str = ""
    harm: Harm = Harm.COSMETIC

    @property
    def may_produce_clinical_finding(self) -> bool:
        return self.status.may_produce_clinical_finding


@dataclass(frozen=True)
class Truth:
    """Authoritative GRCh38 fact for one site, plus optional per-ALT intent."""
    chrom: str
    pos: int
    ref: str
    alts: tuple[str, ...]
    intended_alt: str = ""
    """The ALT whose per-ALT record matches the row's own clinical name. Empty
    when no per-ALT evidence exists -- which is the 247-row partial state."""
    site_is_indel: bool = False

    @property
    def multiallelic(self) -> bool:
        return len(self.alts) > 1


def verify(stored_alt: str,
           truth: Truth | None,
           *,
           stored_ref: str = "",
           stored_chrom: str = "",
           stored_pos: int | None = None,
           rare_pathogenic: bool = False,
           clinical_route: bool = True) -> Verdict:
    """Classify one stored allele assertion.

    ``rare_pathogenic`` is the discriminator the audit showed is essential: an
    allele equal to REF is a legitimate, common finding for a GWAS tag (151 of
    199 such rows) and a probable data error on a rare pathogenic row (4 of
    199). The same syntactic fact carries opposite meanings, so the caller must
    say which population the row belongs to rather than have this function
    guess.
    """
    v = (stored_alt or "").upper()
    if v in SENTINELS:
        return Verdict(PairFinding.SENTINEL, IdentityStatus.IDENTITY_UNKNOWN,
                       f"{v!r} is a sentinel, not an allele; identity must come "
                       f"from the canonical key", harm=Harm.COSMETIC)
    if truth is None:
        return Verdict(PairFinding.NO_TRUTH, IdentityStatus.IDENTITY_UNKNOWN,
                       "no authoritative record for this rsID",
                       harm=Harm.SUPPRESSES_ACTIONABLE if clinical_route
                       else Harm.TRAIT_ONLY)

    # ── coordinate first: an allele check against the wrong locus is noise ──
    if stored_chrom and stored_chrom.replace("chr", "") != truth.chrom:
        return Verdict(PairFinding.COORDINATE_MISMATCH,
                       IdentityStatus.IDENTITY_CONFLICT,
                       f"stored chromosome {stored_chrom} but truth is "
                       f"{truth.chrom}; the allele cannot be evaluated",
                       harm=Harm.EVIDENCE_MISATTRIBUTION)
    if stored_pos is not None and stored_pos != truth.pos:
        return Verdict(PairFinding.COORDINATE_MISMATCH,
                       IdentityStatus.IDENTITY_CONFLICT,
                       f"stored position {stored_pos} but truth is {truth.pos} "
                       f"(delta {stored_pos - truth.pos:+d} bp); this attaches "
                       f"one locus's evidence to another",
                       harm=Harm.EVIDENCE_MISATTRIBUTION)

    # ── an indel target cannot be a single base ──
    if truth.site_is_indel and len(v) == 1:
        return Verdict(PairFinding.INDEL_AS_SINGLE_BASE,
                       IdentityStatus.IDENTITY_CONFLICT,
                       f"site is an indel ({truth.ref}>{'/'.join(truth.alts)}) "
                       f"but the stored target is the single base {v!r}; no "
                       f"letter count can represent this event, and if {v!r} "
                       f"is also the reference base every genotype the locus "
                       f"can produce will score as affected",
                       harm=Harm.IMPOSSIBLE_GENOTYPE)

    # ── an exact transposition, when a stored REF makes it provable ──
    #
    # Checked BEFORE the equals-REF rule below, because both descriptions are
    # true of a transposed pair and this one names the remedy. Without a
    # stored REF the transposition is invisible and the row degrades to
    # ALLELE_EQUALS_REF -- which is itself an argument for storing pairs.
    if stored_ref:
        _sr = stored_ref.upper()
        _reg = tuple(a.upper() for a in truth.alts)
        if v == truth.ref.upper() and _sr in _reg:
            return Verdict(PairFinding.REF_ALT_SWAPPED,
                           IdentityStatus.IDENTITY_CONFLICT,
                           f"stored pair {_sr}>{v} is the exact transposition "
                           f"of the registered {truth.ref}>{_sr}; the stored "
                           f"target is the reference base",
                           suggested_alt=_sr, harm=Harm.FALSE_PATHOGENIC)

    # ── the allele IS the reference base ──
    if v == truth.ref.upper():
        if rare_pathogenic:
            return Verdict(PairFinding.ALLELE_EQUALS_REF,
                           IdentityStatus.IDENTITY_CONFLICT,
                           f"a rare pathogenic target equal to the GRCh38 "
                           f"reference base {truth.ref}; a homozygous-reference "
                           f"genotype scores two pathogenic copies",
                           suggested_alt="/".join(truth.alts),
                           harm=Harm.FALSE_PATHOGENIC)
        return Verdict(PairFinding.REFERENCE_IS_RISK,
                       IdentityStatus.IDENTITY_VERIFIED,
                       f"the reference base {truth.ref} is the associated "
                       f"allele; legitimate for a common risk allele or tag "
                       f"(reference is not the same as non-risk)",
                       harm=Harm.COSMETIC)

    registered = tuple(a.upper() for a in truth.alts)

    # ── the pair, judged as a pair ──
    if stored_ref:
        sr = stored_ref.upper()
        if sr == truth.ref.upper() and v in registered:
            return _resolve_intent(v, truth)
        if v == truth.ref.upper() and sr in registered:
            return Verdict(PairFinding.REF_ALT_SWAPPED,
                           IdentityStatus.IDENTITY_CONFLICT,
                           f"stored pair {sr}>{v} is the transposition of the "
                           f"registered {truth.ref}>{sr}",
                           suggested_alt=sr, harm=Harm.FALSE_PATHOGENIC)
        cr, ca = complement_pair(sr, v)
        if cr == truth.ref.upper() and ca in registered:
            if is_palindromic(sr, v):
                return Verdict(PairFinding.PALINDROMIC_UNRESOLVABLE,
                               IdentityStatus.IDENTITY_PARTIAL,
                               f"pair {sr}>{v} is palindromic; orientation "
                               f"cannot be recovered from the alleles and needs "
                               f"external evidence",
                               harm=Harm.SUPPRESSES_ACTIONABLE)
            return Verdict(PairFinding.STRAND_REPRESENTATION,
                           IdentityStatus.IDENTITY_CONFLICT,
                           f"stored pair {sr}>{v} is the transcript-strand "
                           f"representation of {truth.ref}>{ca}; a plus-strand "
                           f"genotype never contains {v}, so real carriers "
                           f"count zero copies",
                           suggested_alt=ca, harm=Harm.SUPPRESSES_ACTIONABLE)

    # ── no stored REF: fall back to the ALT alone, and say so ──
    if v in registered:
        return _resolve_intent(v, truth)
    comp = COMPLEMENT.get(v, "")
    if comp and comp in registered:
        return Verdict(PairFinding.STRAND_REPRESENTATION,
                       IdentityStatus.IDENTITY_CONFLICT,
                       f"{v} is not registered but its complement {comp} is; "
                       f"stored in transcript orientation",
                       suggested_alt=comp, harm=Harm.SUPPRESSES_ACTIONABLE)
    return Verdict(PairFinding.NOT_A_REGISTERED_PAIR,
                   IdentityStatus.IDENTITY_CONFLICT,
                   f"neither {v} nor its complement {comp or '?'} is registered "
                   f"at this site (truth {truth.ref}>{'/'.join(registered)})",
                   harm=Harm.FALSE_PATHOGENIC)


def _resolve_intent(v: str, truth: Truth) -> Verdict:
    """A registered ALT is not yet the RIGHT ALT.

    At a biallelic site a pair match settles identity. At a multiallelic site it
    does not: rs17879961 stores a registered ALT whose protein consequence is
    Ile157Ser under a row labeled I157T. So intent must come from per-ALT
    evidence, and its absence is reported as PARTIAL rather than rounded up to
    a pass.
    """
    if not truth.multiallelic:
        return Verdict(PairFinding.PAIR_EXACT, IdentityStatus.IDENTITY_VERIFIED,
                       f"biallelic site; pair {truth.ref}>{v} matches the "
                       f"registered variant", harm=Harm.COSMETIC)
    if truth.intended_alt:
        if v == truth.intended_alt.upper():
            return Verdict(PairFinding.PAIR_EXACT,
                           IdentityStatus.IDENTITY_VERIFIED,
                           f"multiallelic site with {len(truth.alts)} ALTs; "
                           f"per-ALT evidence confirms {v} is the intended "
                           f"target", harm=Harm.COSMETIC)
        return Verdict(PairFinding.SIBLING_ALT_ERROR,
                       IdentityStatus.IDENTITY_CONFLICT,
                       f"{v} is a registered ALT but per-ALT evidence names "
                       f"{truth.intended_alt} as this row's target; {v} is a "
                       f"different substitution at the same base",
                       suggested_alt=truth.intended_alt,
                       harm=Harm.FALSE_PATHOGENIC)
    return Verdict(PairFinding.MULTIALLELIC_INTENT_UNKNOWN,
                   IdentityStatus.IDENTITY_PARTIAL,
                   f"{v} is one of {len(truth.alts)} registered ALTs "
                   f"({'/'.join(truth.alts)}) and no per-ALT evidence "
                   f"establishes which this row intends",
                   harm=Harm.FALSE_PATHOGENIC)
