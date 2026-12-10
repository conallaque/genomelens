# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""What a somatic variant does to a gene's protein: nonsense, frameshift, canonical splice site, a named missense, or something else. 2026-11-07.

WHY HERE. Clonal hematopoiesis is defined by driver variants in a short list of genes (core/chip_reads.py): protein-truncating changes in tumor suppressors such as
TET2, ASXL1 and PPM1D, and specific missense hotspots such as DNMT3A R882, JAK2 V617F and SF3B1 K700. A caller reports a position and bases; this module turns them
into the consequence on the canonical transcript, from the transcript's own CDS coordinates and the repository's GRCh38 FASTA, so the driver rule is applied to the
protein change and not to a guess.

INPUT. A `Gene` is the canonical transcript's CDS exons in transcript order (genomic, 1-based, inclusive; for a minus-strand gene the first exon has the highest
coordinates), built by tools/builders/build_chip_regions.py from Ensembl's MANE Select transcript and checked there (the CDS must start with ATG, end with a stop and have
no internal stop). Variants are VCF-style (left-aligned, the anchor base kept for an indel).

WHAT IT DOES NOT DO. It does not score a missense (it names it), and it does not model splice effects beyond the two canonical intronic bases on each side of an exon
that has an intron on that side. An indel that spans an exon boundary is classed as splice. Anything else outside the CDS is `non_coding`.
"""
from __future__ import annotations

from dataclasses import dataclass

_CODON = {
    "TTT": "F", "TTC": "F", "TTA": "L", "TTG": "L", "CTT": "L", "CTC": "L", "CTA": "L", "CTG": "L", "ATT": "I", "ATC": "I", "ATA": "I", "ATG": "M",
    "GTT": "V", "GTC": "V", "GTA": "V", "GTG": "V", "TCT": "S", "TCC": "S", "TCA": "S", "TCG": "S", "CCT": "P", "CCC": "P", "CCA": "P", "CCG": "P",
    "ACT": "T", "ACC": "T", "ACA": "T", "ACG": "T", "GCT": "A", "GCC": "A", "GCA": "A", "GCG": "A", "TAT": "Y", "TAC": "Y", "TAA": "*", "TAG": "*",
    "CAT": "H", "CAC": "H", "CAA": "Q", "CAG": "Q", "AAT": "N", "AAC": "N", "AAA": "K", "AAG": "K", "GAT": "D", "GAC": "D", "GAA": "E", "GAG": "E",
    "TGT": "C", "TGC": "C", "TGA": "*", "TGG": "W", "CGT": "R", "CGC": "R", "CGA": "R", "CGG": "R", "AGT": "S", "AGC": "S", "AGA": "R", "AGG": "R",
    "GGT": "G", "GGC": "G", "GGA": "G", "GGG": "G",
}
_COMP = str.maketrans("ACGTacgt", "TGCAtgca")


@dataclass(frozen=True)
class Gene:
    symbol: str
    chrom: str
    strand: int                                   # +1 or -1
    cds: tuple[tuple[int, int], ...]              # CDS exons in transcript order, genomic 1-based inclusive
    transcript: str = ""
    exon_numbers: tuple[int, ...] = ()            # each CDS exon's number in the transcript (UTR exons counted), parallel to `cds`; empty when unknown

    def exon_of(self, pos: int, margin: int = 0) -> int | None:
        """The transcript exon number holding `pos` (within `margin` bases of a coding exon), or None."""
        for i, (a, b) in enumerate(self.cds):
            if a - margin <= pos <= b + margin:
                return self.exon_numbers[i] if i < len(self.exon_numbers) else None
        return None

    def positions(self) -> list[int]:
        """The genomic coordinate of every CDS base, in transcript order."""
        out: list[int] = []
        for a, b in self.cds:
            out.extend(range(a, b + 1) if self.strand > 0 else range(b, a - 1, -1))
        return out


@dataclass(frozen=True)
class Consequence:
    kind: str                                     # nonsense | frameshift | splice | missense | synonymous | inframe_indel | start_lost | non_coding
    protein_pos: int | None = None                # 1-based codon number
    ref_aa: str | None = None
    alt_aa: str | None = None
    hgvs_p: str | None = None
    exon: int | None = None                       # the transcript exon number (a splice-site change: the exon it borders)

    @property
    def truncating(self) -> bool:
        return self.kind in ("nonsense", "frameshift", "splice", "start_lost")


def _rc(s: str) -> str:
    return s.translate(_COMP)[::-1]


def _splice_sites(gene: Gene) -> set[int]:
    """The two intronic bases beside each exon edge that borders an intron (a transcript's first CDS start and last CDS end do not)."""
    sites: set[int] = set()
    n = len(gene.cds)
    for i, (a, b) in enumerate(gene.cds):
        has_left_intron, has_right_intron = (i > 0, i < n - 1) if gene.strand > 0 else (i < n - 1, i > 0)
        if has_left_intron:
            sites.update((a - 1, a - 2))
        if has_right_intron:
            sites.update((b + 1, b + 2))
    return sites


def _codon_at(gene: Gene, fasta, positions: list[int], idx: int) -> tuple[str, list[int]]:
    """The reference codon (transcript orientation) containing CDS base index `idx`, and its three genomic positions."""
    c0 = (idx // 3) * 3
    pos3 = positions[c0:c0 + 3]
    bases = [fasta.fetch(gene.chrom, p - 1, p).upper() for p in pos3]
    if gene.strand < 0:
        bases = [b.translate(_COMP) for b in bases]
    return "".join(bases), pos3


def consequence(gene: Gene, fasta, pos: int, ref: str, alt: str) -> Consequence:
    """The effect of one VCF-style variant on `gene`'s canonical transcript, with the transcript exon it falls in (or borders)."""
    from dataclasses import replace
    c = _consequence(gene, fasta, pos, ref, alt)
    if c.kind == "non_coding":
        return c
    anchor = pos if len(ref) == len(alt) == 1 else pos + 1
    return replace(c, exon=gene.exon_of(anchor, margin=2 if c.kind == "splice" else 0) or gene.exon_of(pos, margin=2))


def _consequence(gene: Gene, fasta, pos: int, ref: str, alt: str) -> Consequence:
    """The effect of one VCF-style variant, without the exon number. `fasta` is a pysam.FastaFile (or anything with `.fetch(chrom, start0, end0)`)."""
    positions = gene.positions()
    where = {p: i for i, p in enumerate(positions)}
    ref, alt = ref.upper(), alt.upper()
    splice = _splice_sites(gene)
    if len(ref) == len(alt) == 1:                                      # SNV
        if pos in where:
            idx = where[pos]
            codon, pos3 = _codon_at(gene, fasta, positions, idx)
            if len(codon) != 3:
                return Consequence("non_coding")
            k = pos3.index(pos)
            a = alt if gene.strand > 0 else alt.translate(_COMP)
            new = codon[:k] + a + codon[k + 1:]
            n_aa = idx // 3 + 1
            ra, aa = _CODON.get(codon), _CODON.get(new)
            if ra is None or aa is None:
                return Consequence("non_coding")
            if n_aa == 1 and ra == "M" and aa != "M":
                return Consequence("start_lost", n_aa, ra, aa, "p.Met1?")
            if ra == aa:
                return Consequence("synonymous", n_aa, ra, aa, f"p.{ra}{n_aa}=")
            if aa == "*":
                return Consequence("nonsense", n_aa, ra, aa, f"p.{ra}{n_aa}*")
            return Consequence("missense", n_aa, ra, aa, f"p.{ra}{n_aa}{aa}")
        if pos in splice:
            return Consequence("splice")
        return Consequence("non_coding")
    # indel: the bases that change are the ones after the shared anchor base
    delta = len(alt) - len(ref)
    touched = list(range(pos + 1, pos + len(ref)))                    # deleted bases (empty for a pure insertion)
    if any(p in splice for p in [*touched, pos, pos + 1]):
        return Consequence("splice")
    in_cds = [p for p in touched if p in where]
    if not in_cds and not (pos in where and pos + 1 in where):
        return Consequence("non_coding")
    idx = where.get(in_cds[0]) if in_cds else where.get(pos if gene.strand > 0 else pos + 1)
    n_aa = (idx // 3 + 1) if idx is not None else None
    if delta % 3 != 0:
        return Consequence("frameshift", n_aa, hgvs_p=f"p.{n_aa}fs" if n_aa else None)
    return Consequence("inframe_indel", n_aa, hgvs_p=f"p.{n_aa}_indel" if n_aa else None)
