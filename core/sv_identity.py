# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Structural variants and CNVs: identity, normalization, clinical semantics.

Status: used by tests only; not on the production path (`validation/production_reachability.json`).

WHY AN SV CANNOT BORROW THE SNV MODEL. A small variant is identified by
`(chrom, pos, ref, alt)`. A structural variant is an EVENT: a span, a type, a
pair of breakpoints, sometimes a copy number, and often a confidence interval
around each end. This repository already has the scar tissue from pretending
otherwise -- a single letter 'C' stored as the allele for BRCA1 185delAG,
which the reconciliation ledger flags INDEL_UNREPRESENTABLE_AS_SINGLE_BASE
because a single base counted against the anchor makes the call arbitrary in
both directions. Scale that from 2 bp to 80 kb and the representation stops
being merely wrong and starts being meaningless.

THE IDENTITY RULE THAT MATTERS MOST. Overlapping a gene is NOT identity.

    a deletion overlapping BRCA1  !=  a pathogenic BRCA1 deletion

An intron-only 500 bp deletion inside BRCA1 overlaps the gene and does
nothing. A 3' UTR duplication overlaps the gene and does nothing. The same
logic that made `"CC".count("DEL")` report F508del as screened negative --
answering a different question than the one asked -- would let interval
arithmetic manufacture a hereditary cancer finding. Gene overlap is
SUPPORTING evidence and can never establish a pathogenic identity on its own.

ECONOMICS DELIBERATELY ABSENT. There is no SV economic calculator here and
there must not be one. Once an SV resolves to the same clinical consequence as
an SNV -- a loss-of-function BRCA1 allele is a loss-of-function BRCA1 allele
however it arose -- it goes to the same pathway and the same engine. Two
genomic findings, one economic benefit.
"""
from __future__ import annotations

from dataclasses import dataclass
from enum import Enum

from core.evidence_packs import triplosensitivity_established
from core.genomic_finding import (
    EvidenceStatus,
    Modality,
    Provenance,
    ResolvedGenomicFinding,
    StructuralVariantPayload,
)


class SvType(Enum):
    DEL = "DEL"
    DUP = "DUP"
    CNV = "CNV"
    INS = "INS"
    INV = "INV"
    BND = "BND"
    """A single breakend. On its own it describes half a rearrangement, so it
    cannot be interpreted without its partner."""

    COMPLEX = "COMPLEX"
    UNSUPPORTED = "UNSUPPORTED"

    @property
    def is_dosage_event(self) -> bool:
        """Whether the event changes copy number, which is what dosage-
        sensitivity reasoning requires."""
        return self in (SvType.DEL, SvType.DUP, SvType.CNV)

    @property
    def interpretable_alone(self) -> bool:
        """BND and COMPLEX fail closed. A breakend without its partner and a
        complex rearrangement without resolved structure are not findings; they
        are observations awaiting interpretation."""
        return self in (SvType.DEL, SvType.DUP, SvType.CNV, SvType.INS,
                        SvType.INV)


_SVTYPE_ALIASES = {
    "DEL": SvType.DEL, "DELETION": SvType.DEL, "<DEL>": SvType.DEL,
    "CN0": SvType.DEL, "LOSS": SvType.DEL,
    "DUP": SvType.DUP, "DUPLICATION": SvType.DUP, "<DUP>": SvType.DUP,
    "GAIN": SvType.DUP, "DUP:TANDEM": SvType.DUP,
    "CNV": SvType.CNV, "<CNV>": SvType.CNV,
    "INS": SvType.INS, "INSERTION": SvType.INS, "<INS>": SvType.INS,
    "INV": SvType.INV, "INVERSION": SvType.INV, "<INV>": SvType.INV,
    "BND": SvType.BND, "TRA": SvType.BND, "TRANSLOCATION": SvType.BND,
    "CTX": SvType.BND,
    "CPX": SvType.COMPLEX, "COMPLEX": SvType.COMPLEX,
}


def normalize_svtype(raw: str) -> SvType:
    """Fold caller-specific spellings onto the canonical vocabulary.

    Every caller writes these differently -- Manta says DUP:TANDEM, DRAGEN
    says <DUP>, array pipelines say GAIN or CN0. An unrecognized type becomes
    UNSUPPORTED rather than a guess, because a mis-typed event is worse than
    an unhandled one.
    """
    return _SVTYPE_ALIASES.get(str(raw or "").strip().upper(),
                               SvType.UNSUPPORTED)


class SvMatchLevel(Enum):
    """How strongly an observed event matches a curated one. Lower is better.

    The hierarchy is the whole point: the bottom rung is explicitly not
    sufficient for a pathogenic claim.
    """

    EXACT_EXTERNAL_ID = 0
    """The same variation id (e.g. a ClinVar/dbVar accession). Unambiguous."""

    EXACT_NORMALIZED_EVENT = 1
    """Same type, same breakpoints after normalization, within stated CIs."""

    JUSTIFIED_BREAKPOINT_MATCH = 2
    """Breakpoints agree within the callers' confidence intervals and the
    reasoning is recorded."""

    VALIDATED_INTERVAL_MATCH = 3
    """A clinically validated interval -- a recurrent microdeletion syndrome
    region, for instance -- where interval-level matching IS the accepted
    standard."""

    GENE_OVERLAP_ONLY = 4
    """SUPPORTING EVIDENCE ONLY. Never sufficient."""

    NO_MATCH = 5

    @property
    def establishes_identity(self) -> bool:
        return self.value <= SvMatchLevel.VALIDATED_INTERVAL_MATCH.value

    @property
    def identity_status(self) -> str:
        if self.value <= SvMatchLevel.EXACT_NORMALIZED_EVENT.value:
            return "identity_verified"
        if self.value <= SvMatchLevel.VALIDATED_INTERVAL_MATCH.value:
            return "identity_partial"
        return "identity_unknown"


class SvConsequence(Enum):
    """What the event does to the gene. Not the same as whether it overlaps."""

    WHOLE_GENE_DELETION = "whole_gene_deletion"
    EXON_DELETION = "exon_deletion"
    PARTIAL_DUPLICATION = "partial_duplication"
    WHOLE_GENE_DUPLICATION = "whole_gene_duplication"
    DOSAGE_SENSITIVE_CNV = "dosage_sensitive_cnv"
    BREAKPOINT_DISRUPTION = "breakpoint_disruption"
    REGULATORY_EVENT = "regulatory_event"
    MULTI_GENE_EVENT = "multi_gene_event"
    INTRONIC_OR_NONCODING_ONLY = "intronic_or_noncoding_only"
    """Overlaps the gene and touches nothing that changes its product. The
    state that stops overlap arithmetic from becoming a finding."""

    UNCERTAIN = "uncertain"

    @property
    def implies_loss_of_function(self) -> bool:
        """Deliberately narrow. A partial duplication may or may not disrupt
        the product depending on where it lands and whether it is in tandem;
        a breakpoint disruption depends on which exons it separates. Neither
        is asserted here."""
        return self in (SvConsequence.WHOLE_GENE_DELETION,
                        SvConsequence.EXON_DELETION)


@dataclass(frozen=True)
class SvIdentity:
    """The modality-specific identity of one structural event."""

    build: str = "GRCh38"
    chrom: str = ""
    start: int | None = None
    end: int | None = None
    svtype: SvType = SvType.UNSUPPORTED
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
    filter_status: str = ""
    external_ids: tuple[str, ...] = ()

    @property
    def span(self) -> int | None:
        if self.start is None or self.end is None:
            return None
        return self.end - self.start

    @property
    def well_formed(self) -> tuple[bool, str]:
        """Whether the record has what its own type requires.

        Each branch is a real failure mode: a DEL with no end has no span, a
        BND with no partner is half a rearrangement, a CNV with no copy number
        cannot say whether it is a gain or a loss.
        """
        if self.svtype is SvType.UNSUPPORTED:
            return False, "unrecognized SVTYPE"
        if not self.chrom or self.start is None:
            return False, "no chromosome or start position"
        if self.svtype is SvType.BND:
            if not self.partner_chrom or self.partner_pos is None:
                return False, ("a breakend without its partner describes half "
                               "a rearrangement")
            return True, ""
        if self.svtype is SvType.INS:
            return True, ""
        if self.end is None:
            return False, f"{self.svtype.value} requires an END position"
        if self.end < self.start:
            return False, "END precedes START"
        if self.svtype is SvType.CNV and self.copy_number is None:
            return False, ("a CNV without a copy number cannot be called a "
                           "gain or a loss")
        return True, ""

    def normalized_key(self) -> str:
        """A canonical string for exact-event comparison."""
        if self.svtype is SvType.BND:
            ends = sorted([(self.chrom, self.start),
                           (self.partner_chrom, self.partner_pos)])
            return (f"{self.build}|BND|{ends[0][0]}:{ends[0][1]}"
                    f"|{ends[1][0]}:{ends[1][1]}")
        return (f"{self.build}|{self.svtype.value}|{self.chrom}"
                f":{self.start}-{self.end}")


def _within(a: int | None, b: int | None,
            ci_a: tuple[int, int] | None,
            ci_b: tuple[int, int] | None, slop: int) -> bool:
    """Whether two breakpoints agree, respecting both confidence intervals."""
    if a is None or b is None:
        return False
    lo = slop + (abs(ci_a[0]) if ci_a else 0) + (abs(ci_b[0]) if ci_b else 0)
    hi = slop + (abs(ci_a[1]) if ci_a else 0) + (abs(ci_b[1]) if ci_b else 0)
    return -lo <= (b - a) <= hi


def match_sv(observed: SvIdentity, curated: SvIdentity, *,
             slop: int = 0,
             validated_interval: bool = False,
             reciprocal_overlap_required: float = 0.8
             ) -> tuple[SvMatchLevel, str]:
    """Grade the match between an observed event and a curated one.

    Returns the STRONGEST level that holds, with the reasoning. Never returns
    a level above GENE_OVERLAP_ONLY on the strength of overlap alone -- that
    is enforced by this function refusing to consider gene identity at all.
    """
    if observed.svtype is not curated.svtype:
        # Same-type is a precondition, not evidence. A DUP and a DEL over the
        # same interval are opposite events.
        if not (observed.svtype.is_dosage_event
                and curated.svtype is SvType.CNV):
            return (SvMatchLevel.NO_MATCH,
                    f"type mismatch: {observed.svtype.value} vs "
                    f"{curated.svtype.value}")

    shared = set(observed.external_ids) & set(curated.external_ids)
    if shared:
        return (SvMatchLevel.EXACT_EXTERNAL_ID,
                f"shared variation id(s): {', '.join(sorted(shared))}")

    if observed.build != curated.build:
        return (SvMatchLevel.NO_MATCH,
                f"different reference builds ({observed.build} vs "
                f"{curated.build}); coordinates are not comparable")

    if observed.chrom != curated.chrom:
        return SvMatchLevel.NO_MATCH, "different chromosomes"

    if observed.normalized_key() == curated.normalized_key():
        return (SvMatchLevel.EXACT_NORMALIZED_EVENT,
                "identical normalized event")

    if (_within(curated.start, observed.start, curated.ci_pos,
                observed.ci_pos, slop)
            and _within(curated.end, observed.end, curated.ci_end,
                        observed.ci_end, slop)):
        return (SvMatchLevel.JUSTIFIED_BREAKPOINT_MATCH,
                f"both breakpoints agree within confidence intervals "
                f"(slop {slop} bp)")

    if validated_interval and observed.span and curated.span:
        lo = max(observed.start, curated.start)
        hi = min(observed.end, curated.end)
        inter = max(0, hi - lo)
        recip = min(inter / observed.span, inter / curated.span)
        if recip >= reciprocal_overlap_required:
            return (SvMatchLevel.VALIDATED_INTERVAL_MATCH,
                    f"reciprocal overlap {recip:.2f} against a clinically "
                    f"validated interval")
        return (SvMatchLevel.NO_MATCH,
                f"reciprocal overlap {recip:.2f} below the required "
                f"{reciprocal_overlap_required}")

    return (SvMatchLevel.NO_MATCH,
            "no external id, no exact event, and breakpoints do not agree "
            "within confidence intervals")


def classify_consequence(sv: SvIdentity, *, gene: str,
                         gene_start: int | None = None,
                         gene_end: int | None = None,
                         coding_exons: tuple[tuple[int, int], ...] = (),
                         dosage_sensitive: bool | None = None,
                         n_genes_spanned: int = 1) -> tuple[SvConsequence, str]:
    """What the event does to a gene -- structurally, not by name matching.

    Requires exon coordinates to claim an exon deletion. Without them the
    answer is UNCERTAIN, because "overlaps the gene" cannot distinguish an
    intronic event from a frameshifting one.
    """
    if not sv.svtype.interpretable_alone:
        return (SvConsequence.UNCERTAIN,
                f"{sv.svtype.value} is not interpretable without resolved "
                f"structure")
    if n_genes_spanned > 1:
        return (SvConsequence.MULTI_GENE_EVENT,
                f"spans {n_genes_spanned} genes; the consequence is not a "
                f"single-gene statement")
    if gene_start is None or gene_end is None:
        return (SvConsequence.UNCERTAIN,
                f"no coordinates for {gene}, so overlap cannot be assessed")
    if sv.start is None or sv.end is None:
        return SvConsequence.UNCERTAIN, "event has no span"

    if not (sv.start < gene_end and sv.end > gene_start):
        return SvConsequence.UNCERTAIN, f"no overlap with {gene}"

    engulfs = sv.start <= gene_start and sv.end >= gene_end
    if sv.svtype is SvType.DEL and engulfs:
        return (SvConsequence.WHOLE_GENE_DELETION,
                f"the deletion spans all of {gene}")
    if sv.svtype in (SvType.DUP, SvType.CNV) and engulfs:
        # `dosage_sensitive` was a parameter nothing filled. When the caller leaves it undeclared and the optional ClinGen dosage-sensitivity pack is installed
        # (core/evidence_packs.py, `setup.py --evidence-packs`), the gene's own ClinGen triplosensitivity score answers it: True only for score 3 (sufficient
        # evidence), never for a gene ClinGen has not scored, and never without the pack. A caller that passes True or False keeps its answer.
        from_pack = False
        if dosage_sensitive is None and triplosensitivity_established(gene):
            dosage_sensitive, from_pack = True, True
        if dosage_sensitive:
            return (SvConsequence.DOSAGE_SENSITIVE_CNV,
                    f"{gene} is triplosensitive and the event spans it"
                    + (" (ClinGen dosage sensitivity: triplosensitivity score 3)" if from_pack else ""))
        return (SvConsequence.WHOLE_GENE_DUPLICATION,
                f"the duplication spans all of {gene}; consequence depends on "
                f"whether {gene} is dosage-sensitive, which is not declared")

    if not coding_exons:
        return (SvConsequence.UNCERTAIN,
                f"the event overlaps {gene} and no exon coordinates are "
                f"available, so an intronic event cannot be distinguished "
                f"from a coding one -- overlap alone is not a consequence")

    hit = [(s, e) for s, e in coding_exons
           if sv.start < e and sv.end > s]
    if not hit:
        return (SvConsequence.INTRONIC_OR_NONCODING_ONLY,
                f"the event overlaps {gene} but no coding exon; overlap is "
                f"not loss of function")
    if sv.svtype is SvType.DEL:
        return (SvConsequence.EXON_DELETION,
                f"deletes {len(hit)} coding exon(s) of {gene}")
    if sv.svtype is SvType.DUP:
        return (SvConsequence.PARTIAL_DUPLICATION,
                f"duplicates {len(hit)} coding exon(s) of {gene}; whether the "
                f"product is disrupted depends on tandem orientation, which "
                f"is not resolved here")
    if sv.svtype is SvType.INV:
        return (SvConsequence.BREAKPOINT_DISRUPTION,
                f"an inversion breakpoint falls within {gene}'s coding "
                f"sequence")
    return SvConsequence.UNCERTAIN, "consequence not determined"


def resolve_sv_finding(sv: SvIdentity, *, gene: str = "",
                       match: SvMatchLevel = SvMatchLevel.NO_MATCH,
                       match_reason: str = "",
                       consequence: SvConsequence = SvConsequence.UNCERTAIN,
                       consequence_reason: str = "",
                       clinical_contexts: tuple[str, ...] = (),
                       callset: str = "") -> ResolvedGenomicFinding:
    """Assemble the common representation for a structural event.

    Fails closed twice: a malformed record and an uninterpretable type both
    produce an evidence state that cannot support a positive claim.
    """
    ok, why = sv.well_formed
    modality = (Modality.CNV if sv.svtype is SvType.CNV
                else Modality.STRUCTURAL_VARIANT)
    if not ok:
        evidence = EvidenceStatus.CALLER_CANNOT_ASSESS
        identity = "identity_unknown"
        note = f"malformed SV record: {why}"
    elif not sv.svtype.interpretable_alone:
        evidence = EvidenceStatus.CALLER_CANNOT_ASSESS
        identity = "identity_unknown"
        note = (f"{sv.svtype.value} events are not interpretable without "
                f"resolved structure")
    else:
        evidence = (EvidenceStatus.POSITIVE
                    if match.establishes_identity
                    else EvidenceStatus.NOT_ASSESSED)
        identity = match.identity_status
        note = match_reason

    return ResolvedGenomicFinding(
        finding_id=f"sv:{sv.normalized_key()}",
        modality=modality, gene=gene,
        locus=f"{sv.chrom}:{sv.start}-{sv.end}" if sv.start else sv.chrom,
        genome_build=sv.build,
        identity_status=identity, evidence_status=evidence,
        clinical_contexts=clinical_contexts,
        provenance=Provenance(
            source_callset=callset, caller=sv.caller,
            reference_build=sv.build,
            identity_evidence=f"match={match.name}: {note}",
            notes=f"consequence={consequence.value}: {consequence_reason}"),
        payload=StructuralVariantPayload(
            chrom=sv.chrom, start=sv.start, end=sv.end,
            svtype=sv.svtype.value, svlen=sv.svlen,
            ci_pos=sv.ci_pos, ci_end=sv.ci_end, orientation=sv.orientation,
            partner_chrom=sv.partner_chrom, partner_pos=sv.partner_pos,
            inserted_sequence=sv.inserted_sequence,
            copy_number=sv.copy_number, genotype=sv.genotype,
            caller=sv.caller, quality=sv.quality,
            external_ids=sv.external_ids, filter_status=sv.filter_status))


# ══════════════════════════════════════════════════════════════════════════
# PARSING
# ══════════════════════════════════════════════════════════════════════════

def _int(v):
    try:
        return int(str(v).strip())
    except (TypeError, ValueError):
        return None


def _ci(v) -> tuple[int, int] | None:
    if not v:
        return None
    parts = str(v).split(",")
    if len(parts) != 2:
        return None
    lo, hi = _int(parts[0]), _int(parts[1])
    return None if lo is None or hi is None else (lo, hi)


def parse_info(info: str) -> dict:
    out: dict = {}
    for field in str(info or "").split(";"):
        if not field:
            continue
        k, _, v = field.partition("=")
        out[k.strip()] = v.strip() if v else True
    return out


def parse_sv_vcf_line(line: str, *, build: str = "GRCh38",
                      caller: str = "") -> SvIdentity | None:
    """Parse one VCF data line into an `SvIdentity`.

    Handles the representations a real SV VCF actually uses:

      * `END` in INFO, since an SV's span is not `len(REF)`;
      * symbolic ALTs `<DEL>` / `<DUP>` / `<CNV>`;
      * breakend ALTs like `N[chr5:12345[`, whose partner is IN the ALT field;
      * `CIPOS` / `CIEND` confidence intervals, which are what make a
        breakpoint match defensible rather than lucky;
      * `SVLEN`, negative for deletions.

    Returns None for header and blank lines. An unparseable record yields an
    identity whose `well_formed` is False rather than a silent skip -- a
    dropped SV is an SV that reads as absent.
    """
    line = (line or "").rstrip("\n")
    if not line or line.startswith("#"):
        return None
    f = line.split("\t")
    if len(f) < 8:
        return None
    chrom, pos, vid, ref, alt, qual, filt, info = f[:8]
    inf = parse_info(info)

    svtype = normalize_svtype(inf.get("SVTYPE") or alt)
    start = _int(pos)
    end = _int(inf.get("END"))
    svlen = _int(inf.get("SVLEN"))

    partner_chrom, partner_pos, orientation = "", None, ""
    if svtype is SvType.BND:
        import re
        m = re.search(r"[\[\]]([^\[\]:]+):(\d+)[\[\]]", alt)
        if m:
            partner_chrom, partner_pos = m.group(1), _int(m.group(2))
        # The bracket direction encodes which side of each breakend joins.
        orientation = ("]]" if alt.count("]") == 2
                       else "[[" if alt.count("[") == 2 else alt[:1])

    if end is None and svlen is not None and start is not None:
        # Derive END only where the arithmetic is defined. An insertion's
        # SVLEN is inserted sequence length, not a span, so END stays None.
        if svtype in (SvType.DEL, SvType.DUP, SvType.CNV, SvType.INV):
            end = start + abs(svlen)

    cn = inf.get("CN")
    genotype = ""
    if len(f) >= 10:
        fmt, sample = f[8].split(":"), f[9].split(":")
        d = dict(zip(fmt, sample))
        genotype = d.get("GT", "")
        if cn is None:
            cn = d.get("CN")

    ext: list[str] = []
    for key in ("CLNVI", "CLNACC", "DBVARID", "ALLELEID"):
        if isinstance(inf.get(key), str):
            ext.extend(x for x in str(inf[key]).replace("|", ",").split(",")
                       if x)
    if vid and vid not in (".", ""):
        ext.extend(x for x in vid.split(";") if x and x != ".")

    try:
        cn_val = float(cn) if cn not in (None, True, "", ".") else None
    except (TypeError, ValueError):
        cn_val = None
    try:
        q = float(qual) if qual not in (".", "", None) else None
    except (TypeError, ValueError):
        q = None

    return SvIdentity(
        build=build, chrom=chrom, start=start, end=end, svtype=svtype,
        svlen=svlen, ci_pos=_ci(inf.get("CIPOS")), ci_end=_ci(inf.get("CIEND")),
        orientation=orientation, partner_chrom=partner_chrom,
        partner_pos=partner_pos,
        inserted_sequence=(alt if svtype is SvType.INS
                           and not alt.startswith("<") else ""),
        copy_number=cn_val, genotype=genotype,
        caller=caller or str(inf.get("CALLER") or ""), quality=q,
        filter_status=filt, external_ids=tuple(dict.fromkeys(ext)))


def parse_sv_vcf(text: str, *, build: str = "GRCh38",
                 caller: str = "") -> list[SvIdentity]:
    """Parse a whole SV VCF body. Reads a string, never a path.

    Taking text rather than a filename is deliberate: nothing in this module
    can be pointed at a file, so it cannot be aimed at a personal genome.
    """
    out: list[SvIdentity] = []
    for line in str(text or "").splitlines():
        sv = parse_sv_vcf_line(line, build=build, caller=caller)
        if sv is not None:
            out.append(sv)
    return out
