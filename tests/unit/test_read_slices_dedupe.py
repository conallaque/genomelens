# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The slicer can skip its once-only check, for whole-contig slices (route 03, lane B, B10, 2026-11-23).

By default `extract_slice` remembers every read it has written, so a read that lies in two overlapping regions is written once. That record is one entry per read, which is fine for a few
gene regions and not for a whole 30x chromosome 1 (tens of millions of reads). A whole contig is one region, so no read can be fetched twice and the record is dead weight:
`dedupe=False` drops it. The default does not change.

SYNTHETIC alignment: three 20-base reads.
"""
from __future__ import annotations

import pysam

from core.read_slices import extract_slice


def _bam(path):
    with pysam.AlignmentFile(str(path), "wb", header={"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": "chr1", "LN": 5000}]}) as out:
        for pos in (100, 300, 500):
            a = pysam.AlignedSegment(out.header)
            a.query_name, a.query_sequence, a.flag, a.reference_id = f"r{pos}", "ACGT" * 5, 0, 0
            a.reference_start, a.mapping_quality, a.cigar = pos, 60, [(0, 20)]
            a.query_qualities = pysam.qualitystring_to_array("I" * 20)
            out.write(a)
    pysam.index(str(path))


def _names(bam):
    with pysam.AlignmentFile(str(bam)) as f:
        return sorted(r.query_name for r in f.fetch(until_eof=True))


def test_overlapping_regions_write_a_read_once_by_default(tmp_path):
    _bam(tmp_path / "s.bam")
    out = tmp_path / "o.bam"
    n = extract_slice(str(tmp_path / "s.bam"), [("1", 0, 400), ("1", 250, 600)], out, naming="ensembl")
    assert n["reads"] == 3 and _names(out) == ["r100", "r300", "r500"]


def test_without_the_check_overlapping_regions_repeat_a_read_which_is_why_it_is_only_for_disjoint_ones(tmp_path):
    _bam(tmp_path / "s.bam")
    out = tmp_path / "o.bam"
    n = extract_slice(str(tmp_path / "s.bam"), [("1", 0, 400), ("1", 250, 600)], out, naming="ensembl", dedupe=False)
    assert n["reads"] == 4 and _names(out) == ["r100", "r300", "r300", "r500"]


def test_a_whole_contig_is_the_same_either_way(tmp_path):
    _bam(tmp_path / "s.bam")
    a, b = tmp_path / "a.bam", tmp_path / "b.bam"
    extract_slice(str(tmp_path / "s.bam"), [("chr1", 0, 5000)], a, naming="ensembl")
    extract_slice(str(tmp_path / "s.bam"), [("chr1", 0, 5000)], b, naming="ensembl", dedupe=False)
    assert _names(a) == _names(b) == ["r100", "r300", "r500"]
