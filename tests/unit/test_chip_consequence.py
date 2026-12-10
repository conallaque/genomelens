# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The consequence of a somatic variant on a canonical transcript: nonsense, frameshift, splice, missense, and the strand handling. 2026-11-07.

Synthetic gene on a fabricated contig, so nothing here needs reference data or a caller.
"""
from __future__ import annotations

import pysam
import pytest

from core.chip_consequence import Gene, consequence

# contig "T": 1-based. Plus-strand gene, two CDS exons: 11-28 (18 bp = 6 codons) and 41-52 (12 bp = 4 codons); CDS = ATG AAA GGG CCC TTT TGG | CAA GAA TAA ...
EXON1 = "ATGAAAGGGCCCTTTTGG"           # M K G P F W
EXON2 = "CAAGAATAGTAA"                # Q E * V? -> Q E stop, then 'GTAA' filler: CDS ends at the stop
SEQ = "N" * 10 + EXON1 + "GTAAGTTTTTTT" + EXON2 + "N" * 10   # intron 29-40 starts GT: splice donor 29,30
# positions: exon1 11..28, intron 29..40, exon2 41..52


@pytest.fixture()
def fasta(tmp_path):
    # unambiguous bases: pysam handles N fine
    p = tmp_path / "t.fa"
    p.write_text(">T\n" + SEQ + "\n")
    pysam.faidx(str(p))
    return pysam.FastaFile(str(p))


PLUS = Gene("TEST", "T", +1, ((11, 28), (41, 52)), "ENST_TEST")


def test_missense_nonsense_and_synonymous_on_the_plus_strand(fasta):
    # codon 2 is AAA (K) at 14-16: A->G at 14 gives GAA (E); A->T at 14 gives TAA (stop); third base A->G gives AAG (K, synonymous)
    c = consequence(PLUS, fasta, 14, "A", "G")
    assert (c.kind, c.protein_pos, c.ref_aa, c.alt_aa, c.hgvs_p) == ("missense", 2, "K", "E", "p.K2E")
    assert consequence(PLUS, fasta, 14, "A", "T").kind == "nonsense"
    assert consequence(PLUS, fasta, 16, "A", "G").kind == "synonymous"


def test_frameshift_versus_inframe_indel(fasta):
    assert consequence(PLUS, fasta, 13, "GA", "G").kind == "frameshift"          # one base deleted after the anchor, in codon 1/2
    assert consequence(PLUS, fasta, 13, "G", "GT").kind == "frameshift"
    assert consequence(PLUS, fasta, 13, "GAAA", "G").kind == "inframe_indel"      # three bases


def test_canonical_splice_bases_only_where_there_is_an_intron(fasta):
    assert consequence(PLUS, fasta, 29, "G", "A").kind == "splice"                # first intron base after exon 1
    assert consequence(PLUS, fasta, 30, "T", "A").kind == "splice"
    assert consequence(PLUS, fasta, 31, "A", "C").kind == "non_coding"
    assert consequence(PLUS, fasta, 10, "N", "A").kind == "non_coding"            # before the first CDS base: no intron there


def test_a_minus_strand_gene_reads_the_complement_in_transcript_order(tmp_path):
    # the same protein on the other strand: reverse-complement the plus-strand contig and mirror the exon coordinates
    seq = SEQ
    rc = seq.translate(str.maketrans("ACGTN", "TGCAN"))[::-1]
    p = tmp_path / "m.fa"
    p.write_text(">T\n" + rc + "\n")
    pysam.faidx(str(p))
    f = pysam.FastaFile(str(p))
    n = len(seq)
    # exon coordinates mirrored: plus 11..28 -> minus n+1-28 .. n+1-11; in transcript order the plus-strand first exon comes first
    minus = Gene("TESTM", "T", -1, ((n + 1 - 28, n + 1 - 11), (n + 1 - 52, n + 1 - 41)), "ENST_M")
    # codon 2 (AAA) is genomic (mirrored) 14..16 -> n+1-16 .. n+1-14; the variant at the codon's first base (transcript) is genomic n+1-14, A->G in transcript = T->C on the contig
    g = consequence(minus, f, n + 1 - 14, "T", "C")
    assert (g.kind, g.protein_pos, g.hgvs_p) == ("missense", 2, "p.K2E")
    assert consequence(minus, f, n + 1 - 14, "T", "A").kind == "nonsense"        # A->T in transcript orientation is TAA = stop


def test_truncating_flag():
    from core.chip_consequence import Consequence
    assert Consequence("nonsense").truncating and Consequence("frameshift").truncating and Consequence("splice").truncating
    assert not Consequence("missense").truncating and not Consequence("synonymous").truncating
