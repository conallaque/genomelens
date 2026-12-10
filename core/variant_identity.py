# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Canonical variant identity, and what it takes to call one verified.

WHY THIS MODULE EXISTS. Identity in this repository was an rsID plus a single
letter, spread across four tables that could disagree. The reconciliation audit
(docs/history/ALLELE-RECONCILIATION.md) found what that permits:

  * one rsID standing for TWO different BRCA1 founder mutations 66,965 bp apart,
    with a stored allele equal to the reference base -- so every genotype the
    locus can produce reported two copies of a founder mutation, a genotype that
    is embryonic-lethal and therefore impossible;
  * Factor V Leiden stored in transcript orientation in BOTH clinical tables,
    so a real heterozygote (CT on the plus strand) counted zero copies;
  * two DPYD 5-FU-toxicity variants with their rsIDs exchanged;
  * an MLH1 row asserting a Lynch splice variant at a position where every
    registered allele is benign or conflicting.

The structural lesson is narrow and load-bearing: **an rsID is not a variant
identity**. 432 of 643 audited sites are multiallelic, and dbSNP's ALT set is a
UNION OF ALL SUBMISSIONS -- 236 of 651 sites list all three other bases -- so
"the stored letter belongs to this rsID" is nearly information-free. Identity
must be the (assembly, chrom, pos, ref, alt) tuple with ONE specific ALT, and
verification must reason about the (REF -> ALT) PAIR, never single-letter
membership.

WHY A PAIR MATCH IS NOT ENOUGH. At a multiallelic site a correct-looking pair
can still be the wrong biological target: rs17879961 is labeled CHEK2 I157T and
stores the allele for p.Ile157Ser; rs1061472 is labeled K832R and stores the
one for p.Lys832Thr. Both are registered ALTs at their sites, so both survive
every membership and orientation check. So a pair match at a multiallelic site
yields IDENTITY_PARTIAL, and only per-ALT evidence -- a ClinVar record or an
HGVS protein consequence naming the row's own variant -- can raise it to
IDENTITY_VERIFIED. 247 assertions currently sit in exactly that partial state.

FAIL CLOSED. Nothing here defaults to verified. A consumer that can emit a
pathogenic, carrier, PGx, reproductive, high-risk or economically material
finding must refuse to speak when identity is not established, because the
alternative -- a confident claim about the wrong variant -- is the failure this
whole layer exists to prevent.
"""
from __future__ import annotations

from dataclasses import dataclass, field
from enum import Enum

ASSEMBLY = "GRCh38"
COMPLEMENT = {"A": "T", "T": "A", "C": "G", "G": "C"}

# Values that are deliberately not a base. They must be structurally impossible
# to letter-count: BRCA1 5382insC was stored as "T", a single base that was also
# the reference base, and the INS/DEL skip guard therefore never fired.
SENTINELS = frozenset({"INS", "DEL", "I", "D", "INDEL", "UNRESOLVED", "",
                       "-", "NONE", "?"})


class IdentityStatus(Enum):
    """How much of a variant's identity has actually been established."""

    IDENTITY_VERIFIED = "identity_verified"
    """Coordinate, REF and the SPECIFIC intended ALT all confirmed against an
    external authority, and per-ALT intent established where the site is
    multiallelic."""

    IDENTITY_PARTIAL = "identity_partial"
    """Coordinate and REF confirmed and the stored allele is a registered ALT,
    but which ALT the row intends is not established. The common case at a
    multiallelic site, and the state that hides sibling-ALT errors."""

    IDENTITY_UNKNOWN = "identity_unknown"
    """No usable external truth. Never treat as verified, and never as a
    negative result either."""

    IDENTITY_CONFLICT = "identity_conflict"
    """Sources disagree, or the stored tuple contradicts the assembly. Includes
    an allele equal to REF on a rare pathogenic row, a wrong build, and one
    rsID carrying two biological events."""

    IDENTITY_RETIRED = "identity_retired"
    """Deliberately withdrawn: the rsID was retracted or merged, the named
    variant lives elsewhere, or no pathogenic allele exists at the locus.
    Retired is a RESULT, not a gap -- it must not be silently re-derived."""

    @property
    def may_produce_clinical_finding(self) -> bool:
        """Only a fully verified identity may drive a clinical claim.

        PARTIAL is excluded on purpose. It is precisely the state the two
        confirmed sibling-ALT defects occupied while looking correct.
        """
        return self is IdentityStatus.IDENTITY_VERIFIED

    @property
    def is_gap(self) -> bool:
        """Distinguishes "we do not know" from "we decided not to"."""
        return self in (IdentityStatus.IDENTITY_UNKNOWN,
                        IdentityStatus.IDENTITY_PARTIAL)


class Harm(Enum):
    """Severity by DOWNSTREAM HARM, not by syntactic disagreement.

    The previous model ranked by defect shape and put the BRCA1 row at
    severity 3, describing its output as "arbitrary in both directions". It is
    not arbitrary: it is deterministically two copies for every genotype the
    locus can produce. Ranking by shape mis-sorted the single most dangerous
    row in the repository, so severity is now keyed on what the defect can
    make the system SAY.
    """

    IMPOSSIBLE_GENOTYPE = 0
    """Reports a genotype that cannot exist -- e.g. biallelic BRCA1 loss of
    function, which is embryonic-lethal. Ranked first because it is
    unfalsifiable by any downstream check and maximally alarming to a reader."""

    FALSE_PATHOGENIC = 1
    """Can assert a pathogenic or affected state that is not present."""

    EVIDENCE_MISATTRIBUTION = 2
    """Attaches one locus's evidence to another -- e.g. reporting "adequate
    sequence evidence" for 185delAG while quoting depth from a position
    66,965 bp away. Corrupts the audit trail itself, so a reviewer checking
    the claim is shown confirming evidence for the wrong thing."""

    SUPPRESSES_ACTIONABLE = 3
    """Silently hides a clinically actionable finding -- Factor V Leiden
    heterozygotes reported as screened negative. Ranked below false positives
    only because a negative invites less irreversible action, not because it
    is less wrong."""

    WRONG_PGX = 4
    """Incorrect drug-gene guidance, e.g. the exchanged DPYD labels governing
    fluoropyrimidine dosing."""

    WRONG_RISK_MAGNITUDE = 5
    """Distorts a risk score or dosage without inverting the verdict."""

    TRAIT_ONLY = 6
    """Affects a wellness or trait statement with no clinical claim."""

    COSMETIC = 7
    """Label, provenance or annotation only; no computed output changes."""

    @property
    def blocks_release(self) -> bool:
        """Harm classes that must be empty before identity work is complete."""
        return self.value <= Harm.WRONG_PGX.value


@dataclass(frozen=True)
class VariantIdentity:
    """One biological variant, keyed on one specific ALT.

    The primary key is ``normalized_variant_key``. ``rsid`` is an annotation:
    it may be shared by several identities (rs80357906 carried two founder
    mutations), it may be merged away (rs121912747 -> rs121912745), and it may
    be withdrawn entirely (five audited rsIDs were).
    """

    # ── identity: the primary key ──
    assembly: str
    chrom: str
    pos: int
    ref: str
    alt: str
    variant_type: str                       # snv | mnv | ins | del | indel | complex

    # ── the intended clinical target, stated rather than inferred ──
    intended_alt: str = ""
    """Which ALT this record MEANS. Equal to ``alt`` for a verified record;
    empty when intent was never established. Separate from ``alt`` so a
    mismatch between what is stored and what is meant is representable instead
    of invisible."""
    target_alt_index: int | None = None
    """Index of ``alt`` within a callset's ALT array, for index-based dosage."""

    # ── annotation, never identity ──
    rsid: str = ""
    gene: str = ""
    gene_strand: str = ""
    transcript: str = ""
    hgvs_g: str = ""
    hgvs_c: str = ""
    hgvs_p: str = ""
    protein_consequence: str = ""
    clinvar_variation_id: str = ""
    clinical_name: str = ""
    clinical_classification: str = ""
    inheritance: str = ""

    # ── provenance and status ──
    orientation_provenance: str = ""
    """How plus-strand orientation was established, e.g. "assembly REF check",
    "ClinVar canonical_spdi", "coding change complemented against minus-strand
    gene". A bare assertion of orientation is what produced 170 strand
    errors."""
    source_provenance: str = ""
    evidence_source: str = ""
    evidence_id: str = ""
    identity_status: IdentityStatus = IdentityStatus.IDENTITY_UNKNOWN
    status_reason: str = ""
    harm_if_wrong: Harm = Harm.COSMETIC
    n_alts_at_site: int = 1
    notes: str = ""
    supersedes: tuple[str, ...] = field(default_factory=tuple)

    # ── derived ──
    @property
    def normalized_variant_key(self) -> tuple[str, str, int, str, str]:
        return (self.assembly, self.chrom, self.pos, self.ref, self.alt)

    @property
    def variant_id(self) -> str:
        """Stable, human-legible, and ALT-specific by construction."""
        return f"{self.assembly}-{self.chrom}-{self.pos}-{self.ref}-{self.alt}"

    @property
    def is_multiallelic(self) -> bool:
        return self.n_alts_at_site > 1

    @property
    def is_length_changing(self) -> bool:
        return len(self.ref) != len(self.alt)

    @property
    def may_produce_clinical_finding(self) -> bool:
        """The single gate every clinical consumer must consult."""
        return self.identity_status.may_produce_clinical_finding

    @property
    def intent_established(self) -> bool:
        return bool(self.intended_alt) and self.intended_alt == self.alt

    def refuse(self) -> str:
        """Why this identity cannot drive a clinical claim, for reporting.

        Consumers must surface this rather than substituting a zero: a zero
        removes the row from the report so no reader can question it, while a
        stated gap invites follow-up.
        """
        if self.may_produce_clinical_finding:
            return ""
        return (f"{self.variant_id} ({self.rsid or 'no rsID'} "
                f"{self.clinical_name or self.gene}): "
                f"{self.identity_status.value} -- {self.status_reason}")


def variant_type_of(ref: str, alt: str) -> str:
    r, a = (ref or "").upper(), (alt or "").upper()
    if not r or not a or a in SENTINELS or r in SENTINELS:
        return "unknown"
    if len(r) == 1 and len(a) == 1:
        return "snv"
    if len(r) == len(a):
        return "mnv"
    if len(a) > len(r):
        return "ins"
    return "del"


def complement_pair(ref: str, alt: str) -> tuple[str, str]:
    """Complement a (REF, ALT) pair, or return it unchanged if not simple.

    Pairs, not letters. Judging orientation one letter at a time is what let
    Factor V Leiden's transcript-oriented 'A' pass: 'A' is a registered ALT at
    that site, so single-letter membership succeeds while the PAIR is wrong.
    """
    if len(ref) != 1 or len(alt) != 1:
        return (ref, alt)
    if ref not in COMPLEMENT or alt not in COMPLEMENT:
        return (ref, alt)
    return (COMPLEMENT[ref], COMPLEMENT[alt])


def is_palindromic(ref: str, alt: str) -> bool:
    """A/T and C/G pairs, where orientation cannot be recovered from alleles.

    These need external orientation evidence; a strand heuristic on a
    palindromic pair is guesswork wearing a check's clothing.
    """
    return complement_pair(ref, alt) in ((ref, alt), (alt, ref))
