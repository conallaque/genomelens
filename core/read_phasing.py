# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Whether two heterozygous variants lie on the same chromosome copy or on opposite ones, read from the reads that span both (route 05, lane B, B16, 2026-11-24).

WHY THIS EXISTS. Two different pathogenic variants in one recessive gene are a compound heterozygote, an affected genotype, only when they are on OPPOSITE copies (in trans). On the same copy (in cis) the person is a
carrier of one damaged chromosome. A variant file gives each heterozygous call without saying which chromosome it sits on, so `risk/clinical_variants.py` flags the pair "possible compound heterozygote, phase unknown" and counts it
as affected-consistent. An alignment can answer it directly: a fragment that covers both sites shows, on one DNA molecule, which allele it carries at each. Fragments carrying (alt, alt) or (ref, ref) support cis; (alt, ref)
or (ref, alt) support trans.

WHAT IT DOES. For two single-base variants `phase_pair` fetches the reads over the span, groups them into fragments by read name (so one mate covering each site counts as one fragment), reads each fragment's base at the two sites
(a read that fails the mapping-quality, base-quality, flag or overlap-agreement checks is dropped, not guessed), and calls:
  * `cis` or `trans` when at least `min_fragments` informative fragments agree, with at most `max_discordance` of them disagreeing, and the log-likelihood ratio for the direction clears a threshold under a per-fragment error
    rate (`ERROR_RATE`, 0.02: a sequencing or mapping error at either of two sites);
  * `unknown` otherwise, and says why: sites on different chromosomes, farther apart than a fragment can span, an indel (not read here), no read covers both, too few fragments, or conflicting fragments.
Nothing is called from linkage, from population frequency or from the genotypes alone: phase from reads or no phase. A person with no alignment gets `unknown` and the reason "no alignment".

WHAT IT CANNOT DO. Short reads span a few hundred bases: variants farther apart than `MAX_DISTANCE_BP` are `unknown` (the CFTR R117H and 5T tract, 17.6 kb apart, is the declared example in `core/cftr_panel.py`), and a pair with an indel
is `unknown` because the alleles of an indel are not read here. Parental genotypes or long reads resolve those; this module never pretends to. Mosaicism and mapping artifacts in a duplicated region appear as discordant fragments and
leave the pair `unknown`.
"""
from __future__ import annotations

import math
from dataclasses import dataclass
from pathlib import Path

from core.variant_norm import bare_chrom

#: reads beyond this many mapped to the span are not read (a pile-up in a repeat), so a call costs bounded time
MAX_READS = 20_000
#: variants farther apart than this cannot share a fragment of a typical 30x library (reads of 150 bases, fragments of 300 to 600)
MAX_DISTANCE_BP = 1_000
MIN_MAPQ = 20
MIN_BASEQ = 20
MIN_FRAGMENTS = 3
#: the share of informative fragments that may disagree with the call before the pair is left unknown
MAX_DISCORDANCE = 0.10
#: per-fragment chance of looking like the other phase (an error or a mapping artifact at either site)
ERROR_RATE = 0.02
#: odds, in favor of one phase over the other, needed to call (about 100 to 1)
MIN_LOG_ODDS = math.log(100.0)

CIS, TRANS, UNKNOWN = "cis", "trans", "unknown"
_BAD_FLAGS = 0x4 | 0x100 | 0x200 | 0x400 | 0x800      # unmapped, secondary, QC-fail, duplicate, supplementary


@dataclass(frozen=True)
class Site:
    chrom: str
    pos: int                 # 1-based
    ref: str
    alt: str

    @property
    def is_snv(self) -> bool:
        return len(self.ref) == 1 and len(self.alt) == 1 and self.ref != "-" and self.alt != "-" and self.ref.upper() in "ACGT" and self.alt.upper() in "ACGT"


@dataclass(frozen=True)
class PhaseCall:
    status: str                      # "cis" | "trans" | "unknown"
    reason: str = ""                 # why unknown; "" for a call
    method: str = "reads"
    distance_bp: int | None = None
    fragments: dict | None = None    # {"alt_alt", "ref_ref", "alt_ref", "ref_alt", "informative", "dropped"}
    log_odds: float | None = None    # ln(odds of the called phase over the other); None when unknown

    @property
    def known(self) -> bool:
        return self.status in (CIS, TRANS)

    @property
    def n_fragments(self) -> int:
        """The informative fragments the call rests on (those that covered both sites and read a known allele at each): the N of "Phased from your reads (N fragments)"."""
        return int((self.fragments or {}).get("informative", 0))

    def as_dict(self) -> dict:
        return {"status": self.status, "reason": self.reason, "method": self.method, "distance_bp": self.distance_bp, "fragments": self.fragments,
                "log_odds": None if self.log_odds is None else round(self.log_odds, 2)}


def unknown(reason: str, **kw) -> PhaseCall:
    return PhaseCall(UNKNOWN, reason, **kw)


def decide(counts: dict) -> PhaseCall:
    """The call from the four fragment counts alone (alt_alt, ref_ref, alt_ref, ref_alt), so the rule is testable without reads."""
    cis = counts["alt_alt"] + counts["ref_ref"]
    trans = counts["alt_ref"] + counts["ref_alt"]
    n = cis + trans
    if n == 0:
        return unknown("no fragment covers both sites", fragments=counts)
    if n < MIN_FRAGMENTS:
        return unknown(f"only {n} fragment{'s' if n != 1 else ''} cover{'s' if n == 1 else ''} both sites (at least {MIN_FRAGMENTS} are needed)", fragments=counts)
    llr = (cis - trans) * math.log((1.0 - ERROR_RATE) / ERROR_RATE)
    status = CIS if llr > 0 else TRANS if llr < 0 else UNKNOWN
    minority = min(cis, trans)
    if status == UNKNOWN or minority / n > MAX_DISCORDANCE or abs(llr) < MIN_LOG_ODDS:
        return unknown(f"the {n} fragments that cover both sites conflict ({cis} fit cis, {trans} fit trans)", fragments=counts, log_odds=abs(llr))
    return PhaseCall(status, "", fragments=counts, log_odds=abs(llr))


def _base_at(read, pos0: int) -> tuple[str | None, int | None]:
    """The base a read has at a 0-based reference position and its quality, or (None, None) when it is deleted, clipped or the read does not cover it."""
    if read.reference_start is None or read.reference_end is None or not (read.reference_start <= pos0 < read.reference_end):
        return None, None
    for qpos, rpos in read.get_aligned_pairs(matches_only=True):
        if rpos == pos0:
            qual = read.query_qualities[qpos] if read.query_qualities is not None else None
            return read.query_sequence[qpos].upper(), qual
        if rpos is not None and rpos > pos0:
            break
    return None, None


def _contig_name(bam, chrom: str) -> str | None:
    want = bare_chrom(chrom)
    for name in bam.references:
        if bare_chrom(name) == want:
            return name
    return None


def phase_pair(alignment: str | Path, a: Site, b: Site, *, reference: str | None = None) -> PhaseCall:
    """Phase of two heterozygous single-base variants from the fragments of a local BAM or CRAM that cover both, or `unknown` with the reason."""
    if bare_chrom(a.chrom) != bare_chrom(b.chrom):
        return unknown("the variants are on different chromosomes")
    distance = abs(int(a.pos) - int(b.pos))
    if distance == 0:
        return unknown("the variants are at the same position", distance_bp=0)
    if not (a.is_snv and b.is_snv):
        return unknown("an indel is not read by this method: only two single-base variants are phased from reads", distance_bp=distance)
    if distance > MAX_DISTANCE_BP:
        return unknown(f"the variants are {distance:,} bases apart, more than a short-read fragment spans ({MAX_DISTANCE_BP:,})", distance_bp=distance)
    try:
        import pysam
        bam = pysam.AlignmentFile(str(alignment), reference_filename=reference)
    except (OSError, ValueError) as e:                     # a missing, unindexed or unreadable alignment is "no phase", never a guess
        return unknown(f"the alignment could not be opened ({type(e).__name__})", distance_bp=distance)
    with bam:
        contig = _contig_name(bam, a.chrom)
        if contig is None:
            return unknown("the alignment has no such chromosome", distance_bp=distance)
        lo, hi = sorted((int(a.pos), int(b.pos)))
        sites = ((int(a.pos) - 1, a.ref.upper(), a.alt.upper()), (int(b.pos) - 1, b.ref.upper(), b.alt.upper()))
        per_fragment: dict[str, list] = {}
        try:
            for n_reads, read in enumerate(bam.fetch(contig, lo - 1, hi)):
                if n_reads >= MAX_READS:
                    break
                if read.flag & _BAD_FLAGS or read.mapping_quality < MIN_MAPQ or read.is_unmapped:
                    continue
                obs = per_fragment.setdefault(read.query_name, [None, None, False])
                for i, (pos0, ref, alt) in enumerate(sites):
                    base, qual = _base_at(read, pos0)
                    if base is None or qual is None or qual < MIN_BASEQ:
                        continue
                    state = "ref" if base == ref else "alt" if base == alt else "other"
                    if obs[i] is not None and obs[i] != state:        # two mates of one fragment disagree at a site
                        obs[2] = True
                    obs[i] = obs[i] or state
        except (OSError, ValueError) as e:
            return unknown(f"the reads could not be read ({type(e).__name__})", distance_bp=distance)
    counts = {"alt_alt": 0, "ref_ref": 0, "alt_ref": 0, "ref_alt": 0, "dropped": 0}
    for first, second, conflict in per_fragment.values():
        if first is None or second is None:
            continue
        if conflict or "other" in (first, second):
            counts["dropped"] += 1
            continue
        counts[f"{first}_{second}"] += 1
    counts["informative"] = counts["alt_alt"] + counts["ref_ref"] + counts["alt_ref"] + counts["ref_alt"]
    call = decide(counts)
    return PhaseCall(call.status, call.reason, "reads", distance, call.fragments, call.log_odds)


@dataclass(frozen=True)
class AlleleSite:
    """A heterozygous site given as the LOCAL SEQUENCE each of its two alleles has over a reference window, so an indel or a repeat count is read the same way a single base is (RC9, 2026-12-05).

    `start` and `end` are 1-based, inclusive, on the alignment's own build; `alleles` are the two sequences a read has between those reference positions (insertions inside the window included, deleted bases absent). The window carries at least one matching
    reference base on each side of the variable part, so a read that spans the window whole has read the whole allele: a deletion, an insertion or the repeat count. A single base is a window of one."""
    chrom: str
    start: int
    end: int
    alleles: tuple[str, str]


def _local_sequence(read, start0: int, end0: int) -> tuple[str | None, int | None]:
    """The read's bases between two 0-based reference positions (inclusive, insertions inside included), and the lowest base quality among them; (None, None) when the read does not span both ends with an aligned base."""
    if read.reference_start is None or read.reference_end is None or read.reference_start > start0 or read.reference_end <= end0 or read.query_sequence is None:
        return None, None
    seq: list[str] = []
    quals = read.query_qualities
    low = None
    inside = False
    saw_end = False
    for qpos, rpos in read.get_aligned_pairs():
        if rpos is not None and rpos == start0:
            if qpos is None:
                return None, None                      # the window's first base is deleted: the edge is not read
            inside = True
        if inside and qpos is not None:
            seq.append(read.query_sequence[qpos].upper())
            if quals is not None:
                low = quals[qpos] if low is None else min(low, quals[qpos])
        if rpos is not None and rpos == end0:
            if qpos is None:
                return None, None
            saw_end = True
            break
    if not (inside and saw_end):
        return None, None
    return "".join(seq), low


def phase_alleles(alignment: str | Path, a: AlleleSite, b: AlleleSite, *, reference: str | None = None) -> PhaseCall:
    """Phase of two heterozygous sites, each a window with two allele sequences, from the fragments that cover both windows whole (`unknown` with the reason otherwise). The rule is `decide`'s: at least MIN_FRAGMENTS informative fragments, at most MAX_DISCORDANCE disagreeing, odds of about 100 to 1;
    a fragment whose bases at a window match neither allele is dropped, never forced into one."""
    if bare_chrom(a.chrom) != bare_chrom(b.chrom):
        return unknown("the sites are on different chromosomes")
    first, second = sorted((a, b), key=lambda x: x.start)
    distance = abs(int(a.start) - int(b.start))
    if first.end >= second.start:
        return unknown("the two windows overlap, so they are one site", distance_bp=distance)
    if second.end - first.start + 1 > MAX_DISTANCE_BP:
        return unknown(f"the sites are {distance:,} bases apart, more than a short-read fragment spans ({MAX_DISTANCE_BP:,})", distance_bp=distance)
    try:
        import pysam
        bam = pysam.AlignmentFile(str(alignment), reference_filename=reference)
    except (OSError, ValueError) as e:
        return unknown(f"the alignment could not be opened ({type(e).__name__})", distance_bp=distance)
    with bam:
        contig = _contig_name(bam, a.chrom)
        if contig is None:
            return unknown("the alignment has no such chromosome", distance_bp=distance)
        windows = ((first.start - 1, first.end - 1, first.alleles), (second.start - 1, second.end - 1, second.alleles))
        per_fragment: dict[str, list] = {}
        try:
            for n_reads, read in enumerate(bam.fetch(contig, first.start - 1, second.end)):
                if n_reads >= MAX_READS:
                    break
                if read.flag & _BAD_FLAGS or read.mapping_quality < MIN_MAPQ or read.is_unmapped:
                    continue
                obs = per_fragment.setdefault(read.query_name, [None, None, False])
                for i, (s0, e0, alleles) in enumerate(windows):
                    got, low = _local_sequence(read, s0, e0)
                    if got is None or low is None or low < MIN_BASEQ:
                        continue
                    state = "ref" if got == alleles[0].upper() else "alt" if got == alleles[1].upper() else "other"
                    if obs[i] is not None and obs[i] != state:
                        obs[2] = True
                    obs[i] = obs[i] or state
        except (OSError, ValueError) as e:
            return unknown(f"the reads could not be read ({type(e).__name__})", distance_bp=distance)
    counts = {"alt_alt": 0, "ref_ref": 0, "alt_ref": 0, "ref_alt": 0, "dropped": 0}
    for f, g, conflict in per_fragment.values():
        if f is None or g is None:
            continue
        if conflict or "other" in (f, g):
            counts["dropped"] += 1
            continue
        counts[f"{f}_{g}"] += 1
    counts["informative"] = counts["alt_alt"] + counts["ref_ref"] + counts["alt_ref"] + counts["ref_alt"]
    call = decide(counts)
    return PhaseCall(call.status, call.reason, "reads", distance, call.fragments, call.log_odds)


def make_phase_reader(alignment: str | None, *, reference: str | None = None):
    """A function `(sites) -> PhaseCall` for the two sites of a compound-heterozygote candidate, over one alignment (None: always `unknown`, "no alignment").

    A candidate with other than exactly two sites is `unknown` ("three or more distinct alleles: pairwise phase is not resolved here")."""
    def read(sites: list[Site]) -> PhaseCall:
        if not alignment:
            return unknown("no alignment is attached, so there are no reads to phase from", method="none")
        if len(sites) != 2:
            return unknown(f"{len(sites)} distinct variants in the gene: pairwise phase is not resolved here")
        return phase_pair(alignment, sites[0], sites[1], reference=reference)
    return read
