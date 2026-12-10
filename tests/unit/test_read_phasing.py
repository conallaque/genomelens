# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Phase of two heterozygous variants from the reads that span both (route 05, lane B, B16, 2026-11-24).

`core/read_phasing.py` calls cis or trans only from fragments that cover both sites; everything else is `unknown` with the reason. SYNTHETIC alignments built here with pysam: a made-up chromosome, made-up reads
of 150 bases, two made-up sites 100 bases apart. No genome is read.
"""
from __future__ import annotations

import pysam
import pytest

from core import read_phasing as RP
from core.read_phasing import CIS, TRANS, UNKNOWN, Site, decide, make_phase_reader, phase_pair

A = Site("1", 1000, "A", "G")        # 1-based; offsets below are 0-based
B = Site("1", 1100, "C", "T")
START = 959                           # a 150-base read starting here covers positions 960..1109 (1-based)


def _seq(a_allele: str | None, b_allele: str | None, start=START, length=150) -> str:
    s = ["T"] * length                # the background base is never one a site reads
    if a_allele is not None and 0 <= 999 - start < length:
        s[999 - start] = a_allele
    if b_allele is not None and 0 <= 1099 - start < length:
        s[1099 - start] = b_allele
    return "".join(s)


def _bam(path, reads, contig="1"):
    """reads: (name, start0, sequence, flag, mapq, qual) tuples; every record maps as a 150M or len(sequence)M match."""
    header = {"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": contig, "LN": 5000}]}
    with pysam.AlignmentFile(str(path), "wb", header=header) as out:
        for name, start0, seq, flag, mapq, qual in sorted(reads, key=lambda r: r[1]):
            r = pysam.AlignedSegment(out.header)
            r.query_name, r.query_sequence, r.flag, r.reference_id = name, seq, flag, 0
            r.reference_start, r.mapping_quality, r.cigar = start0, mapq, [(0, len(seq))]
            r.query_qualities = pysam.qualitystring_to_array(chr(33 + qual) * len(seq))
            out.write(r)
    pysam.index(str(path))
    return str(path)


def frag(name, a, b, flag=0, mapq=60, qual=40):
    return (name, START, _seq(a, b), flag, mapq, qual)


def many(prefix, n, a, b, **kw):
    return [frag(f"{prefix}{i}", a, b, **kw) for i in range(n)]


# ── the rule, from the four counts ──────────────────────────────────────────────────────────────

def counts(aa=0, rr=0, ar=0, ra=0):
    return {"alt_alt": aa, "ref_ref": rr, "alt_ref": ar, "ref_alt": ra, "informative": aa + rr + ar + ra, "dropped": 0}


def test_cis_fragments_call_cis_and_trans_fragments_call_trans():
    assert decide(counts(aa=5, rr=4)).status == CIS
    assert decide(counts(ar=6, ra=5)).status == TRANS
    assert decide(counts(aa=3)).status == CIS and decide(counts(ra=3)).status == TRANS      # one-sided but unanimous: three fragments are enough


def test_too_few_fragments_is_unknown_and_says_how_few():
    assert decide(counts()).reason == "no fragment covers both sites"
    two = decide(counts(aa=2))
    assert two.status == UNKNOWN and "only 2 fragments" in two.reason and "at least 3" in two.reason
    assert "only 1 fragment covers" in decide(counts(ar=1)).reason


def test_conflicting_fragments_are_unknown():
    mixed = decide(counts(aa=6, ar=3))
    assert mixed.status == UNKNOWN and "conflict (6 fit cis, 3 fit trans)" in mixed.reason
    assert decide(counts(aa=3, ar=3)).status == UNKNOWN                                       # an exact tie is no call


def test_the_discordance_limit_is_a_tenth_of_the_informative_fragments():
    assert decide(counts(aa=18, ar=2)).status == CIS             # 2 of 20 = 10%: at the limit, still a call
    assert decide(counts(aa=17, ar=3)).status == UNKNOWN         # 15%
    assert decide(counts(ar=18, aa=2)).status == TRANS           # symmetric


def test_the_call_carries_its_counts_and_log_odds():
    c = decide(counts(aa=8, rr=7))
    assert c.known and c.fragments["informative"] == 15 and c.log_odds > RP.MIN_LOG_ODDS and c.method == "reads"
    assert decide(counts(aa=1)).log_odds is None


# ── reads ───────────────────────────────────────────────────────────────────────────────────────

def test_fragments_carrying_both_alleles_or_neither_call_cis(tmp_path):
    p = _bam(tmp_path / "cis.bam", many("a", 8, "G", "T") + many("r", 7, "A", "C"))
    c = phase_pair(p, A, B)
    assert c.status == CIS and c.reason == "" and c.distance_bp == 100
    assert c.fragments == {"alt_alt": 8, "ref_ref": 7, "alt_ref": 0, "ref_alt": 0, "dropped": 0, "informative": 15}


def test_fragments_carrying_one_allele_each_call_trans(tmp_path):
    p = _bam(tmp_path / "trans.bam", many("a", 8, "G", "C") + many("b", 7, "A", "T"))
    c = phase_pair(p, A, B)
    assert c.status == TRANS and c.fragments["alt_ref"] == 8 and c.fragments["ref_alt"] == 7


def test_the_order_of_the_two_sites_does_not_change_the_call(tmp_path):
    p = _bam(tmp_path / "s.bam", many("a", 6, "G", "C") + many("b", 6, "A", "T"))
    assert phase_pair(p, A, B).status == phase_pair(p, B, A).status == TRANS


def test_two_mates_that_each_cover_one_site_are_one_fragment(tmp_path):
    reads = []
    for i in range(6):                                   # mate 1 covers only A, mate 2 only B; both carry the alt: cis
        reads.append((f"m{i}", 900, _seq("G", None, start=900, length=120), 99, 60, 40))
        reads.append((f"m{i}", 1090, _seq(None, "T", start=1090, length=120), 147, 60, 40))
    c = phase_pair(_bam(tmp_path / "mates.bam", reads), A, B)
    assert c.status == CIS and c.fragments["alt_alt"] == 6


def test_two_mates_of_a_fragment_that_disagree_at_a_site_are_dropped(tmp_path):
    reads = many("ok", 5, "G", "T")
    for i in range(4):                                   # an overlapping pair that reads two different bases at A
        reads.append((f"d{i}", START, _seq("G", "T"), 99, 60, 40))
        reads.append((f"d{i}", START + 10, _seq("A", "T", start=START + 10, length=140), 147, 60, 40))
    c = phase_pair(_bam(tmp_path / "disagree.bam", reads), A, B)
    assert c.status == CIS and c.fragments["alt_alt"] == 5 and c.fragments["dropped"] == 4


def test_a_third_base_at_a_site_drops_the_fragment(tmp_path):
    c = phase_pair(_bam(tmp_path / "other.bam", many("a", 5, "G", "T") + many("x", 3, "C", "T")), A, B)
    assert c.fragments["alt_alt"] == 5 and c.fragments["dropped"] == 3 and c.status == CIS


@pytest.mark.parametrize("kw", [{"mapq": 10}, {"qual": 10}, {"flag": 0x400}, {"flag": 0x100}, {"flag": 0x800}, {"flag": 0x200}, {"flag": 0x4}])
def test_a_read_failing_a_filter_is_not_counted(tmp_path, kw):
    c = phase_pair(_bam(tmp_path / "f.bam", many("good", 4, "G", "T") + many("bad", 9, "G", "C", **kw)), A, B)
    assert c.fragments["informative"] == 4 and c.fragments["alt_ref"] == 0 and c.status == CIS


def test_fewer_than_three_covering_fragments_is_unknown(tmp_path):
    c = phase_pair(_bam(tmp_path / "few.bam", many("a", 2, "G", "T")), A, B)
    assert c.status == UNKNOWN and "only 2 fragments" in c.reason and c.method == "reads"


def test_reads_that_cover_only_one_site_give_no_call(tmp_path):
    reads = [(f"o{i}", 900, _seq("G", None, start=900, length=150), 0, 60, 40) for i in range(10)]
    c = phase_pair(_bam(tmp_path / "one.bam", reads), A, B)
    assert c.status == UNKNOWN and c.reason == "no fragment covers both sites"


def test_conflicting_reads_are_unknown(tmp_path):
    c = phase_pair(_bam(tmp_path / "mix.bam", many("a", 5, "G", "T") + many("b", 4, "G", "C")), A, B)
    assert c.status == UNKNOWN and "conflict" in c.reason and c.log_odds is not None


def test_contig_naming_is_matched_either_way(tmp_path):
    p = _bam(tmp_path / "chr.bam", many("a", 5, "G", "T"), contig="chr1")
    assert phase_pair(p, A, B).status == CIS
    assert phase_pair(p, Site("chr1", 1000, "A", "G"), Site("chr1", 1100, "C", "T")).status == CIS


# ── what is not tried ───────────────────────────────────────────────────────────────────────────

def test_sites_that_cannot_share_a_fragment_are_unknown_without_opening_the_file(tmp_path):
    far = phase_pair(tmp_path / "nonexistent.bam", A, Site("1", 3000, "A", "T"))
    assert far.status == UNKNOWN and "2,000 bases apart" in far.reason and far.distance_bp == 2000
    assert "different chromosomes" in phase_pair(tmp_path / "x.bam", A, Site("2", 1100, "C", "T")).reason
    assert "same position" in phase_pair(tmp_path / "x.bam", A, Site("1", 1000, "A", "T")).reason


def test_an_indel_is_not_read_by_this_method(tmp_path):
    p = _bam(tmp_path / "i.bam", many("a", 6, "G", "T"))
    for bad in (Site("1", 1100, "CT", "C"), Site("1", 1100, "C", "CT"), Site("1", 1100, "C", "-")):
        c = phase_pair(p, A, bad)
        assert c.status == UNKNOWN and "indel" in c.reason


def test_an_alignment_that_cannot_be_opened_or_lacks_the_contig_is_unknown_not_an_error(tmp_path):
    assert "could not be opened" in phase_pair(tmp_path / "missing.bam", A, B).reason
    p = _bam(tmp_path / "other.bam", many("a", 5, "G", "T"), contig="7")
    assert phase_pair(p, A, B).reason == "the alignment has no such chromosome"


# ── the reader a stage hands to the clinical-variants pass ──────────────────────────────────────

def test_the_phase_reader_says_so_when_there_is_no_alignment_or_not_two_sites(tmp_path):
    none = make_phase_reader(None)([A, B])
    assert none.status == UNKNOWN and none.method == "none" and "no alignment" in none.reason
    three = make_phase_reader(str(tmp_path / "x.bam"))([A, B, Site("1", 1200, "G", "A")])
    assert three.status == UNKNOWN and "3 distinct variants" in three.reason


def test_the_phase_reader_phases_two_sites_from_the_alignment(tmp_path):
    p = _bam(tmp_path / "r.bam", many("a", 6, "G", "C") + many("b", 6, "A", "T"))
    assert make_phase_reader(p)([A, B]).status == TRANS
