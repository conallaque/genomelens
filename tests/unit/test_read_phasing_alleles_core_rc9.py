# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""RC9 (2026-12-05): `core.read_phasing.phase_alleles` reads an indel or a repeat count as an allele (pure tests, SYNTHETIC BAMs, no gene logic).

A site is a reference window plus the two local sequences an allele has over it; a fragment that spans the window whole reads which one it carries. Nothing is called from fewer than three informative fragments, from conflicting fragments, or from a fragment whose bases match neither allele.
"""
from __future__ import annotations

import pytest

from core import read_phasing as RP

pysam = pytest.importorskip("pysam")

START = 1_000
WIN = "CCGATATATATATATAGGCT"                 # a TA(7) repeat with flanks
WIN8 = "CCGATATATATATATATAGGCT"              # TA(8)
SNV_POS = 800


def _bam(tmp_path, frags):
    """frags: (n, SNV allele 0|1, repeat 'TA7'|'TA8'|'weird'): one read per fragment over both sites, on contig 'chr2' (length of GRCh38 chr2)."""
    header = {"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": "chr2", "LN": 242_193_529}]}
    path = tmp_path / "a.bam"
    r0 = 780
    with pysam.AlignmentFile(str(path), "wb", header=header) as out:
        i = 0
        for n, a, rep in frags:
            for _ in range(n):
                pre = ["A"] * (START - 1 - r0)
                pre[SNV_POS - 1 - r0] = "T" if a else "C"
                if rep == "TA7":
                    body, cig = WIN, [(0, len(WIN))]
                elif rep == "TA8":
                    body, cig = WIN8, [(0, 4 + 14), (1, 2), (0, len(WIN) - 4 - 14)]
                else:
                    body, cig = "G" * len(WIN), [(0, len(WIN))]
                q = "".join(pre) + body
                rd = pysam.AlignedSegment(out.header)
                rd.query_name, rd.query_sequence, rd.flag, rd.reference_id = f"r{i}", q, 0, 0
                rd.reference_start, rd.mapping_quality = r0, 60
                rd.cigar = [(0, len(pre)), *cig]
                rd.query_qualities = pysam.qualitystring_to_array(chr(33 + 40) * len(q))
                out.write(rd)
                i += 1
    pysam.index(str(path))
    return str(path)


def _sites():
    return RP.AlleleSite("chr2", SNV_POS, SNV_POS, ("C", "T")), RP.AlleleSite("chr2", START, START + len(WIN) - 1, (WIN, WIN8))


def test_a_single_base_and_a_repeat_count_are_phased_cis(tmp_path):
    a, b = _sites()
    call = RP.phase_alleles(_bam(tmp_path, [(5, 1, "TA8"), (5, 0, "TA7")]), a, b)
    assert call.status == RP.CIS and call.n_fragments == 10 and call.known and call.distance_bp == START - SNV_POS


def test_a_single_base_and_a_repeat_count_are_phased_trans(tmp_path):
    a, b = _sites()
    call = RP.phase_alleles(_bam(tmp_path, [(5, 1, "TA7"), (5, 0, "TA8")]), a, b)
    assert call.status == RP.TRANS and call.n_fragments == 10


def test_too_few_conflicting_and_neither_allele_fragments_stay_unknown(tmp_path):
    a, b = _sites()
    assert RP.phase_alleles(_bam(tmp_path, [(1, 1, "TA8"), (1, 0, "TA7")]), a, b).status == RP.UNKNOWN
    assert RP.phase_alleles(_bam(tmp_path, [(4, 1, "TA8"), (4, 0, "TA7"), (3, 1, "TA7"), (3, 0, "TA8")]), a, b).status == RP.UNKNOWN
    call = RP.phase_alleles(_bam(tmp_path, [(5, 1, "TA8"), (5, 0, "TA7"), (8, 1, "weird")]), a, b)
    assert call.status == RP.CIS and call.fragments["dropped"] == 8


def test_far_or_overlapping_or_cross_chromosome_windows_are_unknown():
    a = RP.AlleleSite("2", 100, 100, ("A", "C"))
    assert RP.phase_alleles("x.bam", a, RP.AlleleSite("2", 5_000, 5_000, ("A", "C"))).status == RP.UNKNOWN
    assert "overlap" in RP.phase_alleles("x.bam", a, RP.AlleleSite("2", 100, 110, ("A", "C"))).reason
    assert "different chromosomes" in RP.phase_alleles("x.bam", a, RP.AlleleSite("3", 150, 150, ("A", "C"))).reason


def test_phase_pair_is_unchanged_for_two_single_bases():
    assert RP.phase_pair("x.bam", RP.Site("2", 10, "A", "AT"), RP.Site("2", 20, "A", "C")).status == RP.UNKNOWN            # an indel through the old entry point is still not read
