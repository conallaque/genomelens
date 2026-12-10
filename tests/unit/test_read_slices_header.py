# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Slicing for callers with header demands: only the contigs a reference knows, and one read group GATK can take a sample name from. 2026-11-07."""
from __future__ import annotations

import pysam

from core.read_slices import extract_slice


def _bam(path):
    hdr = {"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": "chr1", "LN": 5000}, {"SN": "chrUn_decoy", "LN": 2000}],
           "RG": [{"ID": "old", "SM": "someone"}]}
    with pysam.AlignmentFile(str(path), "wb", header=hdr) as o:
        for cid, pos in ((0, 100), (0, 300), (1, 50)):
            a = pysam.AlignedSegment(o.header)
            a.query_name, a.query_sequence, a.flag, a.reference_id = f"r{cid}_{pos}", "ACGT" * 5, 0, cid
            a.reference_start, a.mapping_quality, a.cigar = pos, 60, [(0, 20)]
            a.query_qualities = pysam.qualitystring_to_array("I" * 20)
            a.set_tag("RG", "old")
            o.write(a)
    pysam.index(str(path))


def test_only_contigs_drops_header_contigs_the_reference_lacks(tmp_path):
    src = tmp_path / "s.bam"
    _bam(src)
    out = tmp_path / "o.bam"
    n = extract_slice(str(src), [("1", 0, 1000), ("chrUn_decoy", 0, 500)], out, naming="ensembl", only_contigs=frozenset({"1"}))
    with pysam.AlignmentFile(str(out)) as f:
        assert f.references == ("1",) and sum(1 for _ in f.fetch(until_eof=True)) == 2
    assert n["reads"] == 2 and n["missing_contigs"] == ["chrUn_decoy"]


def test_a_slice_with_a_read_group_replaces_the_sources_group_on_header_and_reads(tmp_path):
    src = tmp_path / "s.bam"
    _bam(src)
    out = tmp_path / "o.bam"
    extract_slice(str(src), [("1", 0, 1000)], out, naming="ensembl", with_read_group=True)
    with pysam.AlignmentFile(str(out)) as f:
        assert [(g["ID"], g["SM"]) for g in f.header.to_dict()["RG"]] == [("genomelens", "sample")]
        assert {r.get_tag("RG") for r in f.fetch(until_eof=True)} == {"genomelens"}
    plain = tmp_path / "p.bam"
    extract_slice(str(src), [("1", 0, 1000)], plain, naming="ensembl")
    with pysam.AlignmentFile(str(plain)) as f:
        assert "RG" not in f.header.to_dict()                          # the default is unchanged: no read group is invented for Cyrius or T1K


def test_a_mate_on_a_dropped_contig_is_marked_absent_not_sent_to_the_last_contig(tmp_path):
    """A read whose mate sat on a decoy the slice leaves out was written with mate contig id -1, which a caller reads as the LAST contig: ExpansionHunter
    then tried to fetch "MT:142731" on a real public genome and aborted. The mate is now marked as not in the file."""
    src = tmp_path / "m.bam"
    hdr = {"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": "chr1", "LN": 5000}, {"SN": "chrUn_decoy", "LN": 200000}, {"SN": "chrM", "LN": 16569}]}
    with pysam.AlignmentFile(str(src), "wb", header=hdr) as o:
        for name, mate_tid, mate_pos in (("to_decoy", 1, 142730), ("to_chr1", 0, 400)):
            a = pysam.AlignedSegment(o.header)
            a.query_name, a.query_sequence, a.flag, a.reference_id = name, "ACGT" * 5, 1 | 32 | 64, 0
            a.reference_start, a.mapping_quality, a.cigar = 100, 60, [(0, 20)]
            a.next_reference_id, a.next_reference_start, a.template_length = mate_tid, mate_pos, 0
            a.query_qualities = pysam.qualitystring_to_array("I" * 20)
            o.write(a)
    pysam.index(str(src))
    out = tmp_path / "o.bam"
    extract_slice(str(src), [("1", 0, 1000)], out, naming="ensembl", only_contigs=frozenset({"1", "MT"}))
    with pysam.AlignmentFile(str(out)) as f:
        reads = {r.query_name: r for r in f.fetch(until_eof=True)}
    lost = reads["to_decoy"]
    assert lost.next_reference_id == -1 and lost.mate_is_unmapped and not lost.mate_is_reverse and lost.next_reference_start in (-1, 0)
    kept = reads["to_chr1"]
    assert kept.next_reference_name == "1" and kept.next_reference_start == 400 and not kept.mate_is_unmapped
