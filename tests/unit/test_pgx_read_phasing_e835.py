# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Read-backed phasing from an alignment resolves allele pairs a VCF leaves open (ledger E-835, 2026-12-04; PGX-EXCEED-PHARMCAT plan item 4). SYNTHETIC gVCF and BAM; no real person.

SLCO1B1 *4/*37 and *1/*14 (*14 carries both the *4 and the *37 change) give the same letters at the two sites 75 bases apart. With no alignment both pairs are listed. With fragments that span
both sites the pair is named: alt at one site only (trans) is *4/*37, alt at both (cis) is *1/*14. Nothing is named from too few fragments, a low mapping quality or conflicting fragments.
"""
from __future__ import annotations

import pytest

from pgx import definition_calls as C

pysam = pytest.importorskip("pysam")

P14, P2 = 21176804, 21176879


@pytest.fixture(autouse=True)
def _no_alignment_left_over():
    yield
    C.set_alignment(None)


def _letters(tmp_path):
    from tests.unit._pgx_definition_fixtures import _letter
    g = C.genes()["SLCO1B1"]
    return {p: (g["grch38_reference"][str(p)], _letter("SLCO1B1", "*14", p, g["grch38_reference"][str(p)])) for p in (P14, P2)}


def _bam(tmp_path, frags, name="r"):
    """frags: (n, (at P14: 'ref'|'alt'), (at P2), mapq). Each fragment is one 100-base read over both sites."""
    lt = _letters(tmp_path)
    start0 = P14 - 20
    header = {"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": "chr12", "LN": 133_275_309}, {"SN": "chr1", "LN": 248_956_422}]}
    path = tmp_path / f"{name}.bam"
    with pysam.AlignmentFile(str(path), "wb", header=header) as out:
        i = 0
        for n, a, b, mapq in frags:
            for _ in range(n):
                seq = ["A"] * 100
                seq[P14 - 1 - start0] = lt[P14][1] if a == "alt" else lt[P14][0]
                seq[P2 - 1 - start0] = lt[P2][1] if b == "alt" else lt[P2][0]
                r = pysam.AlignedSegment(out.header)
                r.query_name, r.query_sequence, r.flag, r.reference_id = f"{name}{i}", "".join(seq), 0, 0
                r.reference_start, r.mapping_quality, r.cigar = start0, mapq, [(0, 100)]
                r.query_qualities = pysam.qualitystring_to_array(chr(33 + 40) * 100)
                out.write(r)
                i += 1
    pysam.index(str(path))
    return str(path)


def _call(tmp_path, bam, name):
    from tests.unit._pgx_definition_fixtures import synthetic_reader
    C.set_alignment(bam)
    return C.call_gene("SLCO1B1", None, synthetic_reader(tmp_path, "SLCO1B1", "*37", "*4", name))


def test_without_an_alignment_both_pairs_are_listed(tmp_path):
    got = _call(tmp_path, None, "n")
    assert got["diplotype"] is None and set(got["pairs"]) == {"*4/*37", "*1/*14"}, got


def test_fragments_with_alt_at_one_site_only_name_the_trans_pair(tmp_path):
    got = _call(tmp_path, _bam(tmp_path, [(6, "alt", "ref", 60), (6, "ref", "alt", 60)]), "t")
    assert got["diplotype"] == "*4/*37" and got["resolved_by_phasing"] and got["phasing"]["from_reads"]["pairs_linked"] == 1, got


def test_fragments_with_alt_at_both_sites_name_the_cis_pair(tmp_path):
    got = _call(tmp_path, _bam(tmp_path, [(6, "alt", "alt", 60), (6, "ref", "ref", 60)]), "c")
    assert got["diplotype"] == "*1/*14" and got["resolved_by_phasing"], got


def test_too_few_spanning_fragments_name_nothing(tmp_path):
    got = _call(tmp_path, _bam(tmp_path, [(1, "alt", "alt", 60), (1, "ref", "ref", 60)]), "few")
    assert got["diplotype"] is None and len(got["pairs"]) == 2 and not got.get("resolved_by_phasing"), got


def test_low_mapping_quality_fragments_are_not_counted(tmp_path):
    got = _call(tmp_path, _bam(tmp_path, [(10, "alt", "alt", 5), (10, "ref", "ref", 5)]), "mq")
    assert got["diplotype"] is None and len(got["pairs"]) == 2, got


def test_conflicting_fragments_name_nothing(tmp_path):
    got = _call(tmp_path, _bam(tmp_path, [(5, "alt", "alt", 60), (5, "ref", "ref", 60), (5, "alt", "ref", 60), (5, "ref", "alt", 60)]), "mix")
    assert got["diplotype"] is None and len(got["pairs"]) == 2, got
