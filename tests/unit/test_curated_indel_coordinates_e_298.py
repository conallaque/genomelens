# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""E-298: two more curated indel rows are counted from the reads, and five stay no-calls with their reasons (2026-12-03).

CHEK2 1100delC and GJB2 167delT had no canonical, left-aligned coordinate, so the read rule of A-01 could not look at them. data/curated_indel_coordinates.tsv holds them, each REF verified against the assembly and
left-aligned by `core.variant_norm.normalize`. GJB2 35delG (a run of six C), NOD2 1007fs (a run of three C), MMP1 1G/2G (a run of two C), ACE I/D (a 287-base Alu insertion) and CCR5 delta32 (a 32-base deletion that short reads under-call: public HG00097 showed 0.18 of reads, which
the bands would have read as no call or, at a lower fraction, as none) are left out on purpose.
"""
from __future__ import annotations

import os

import pytest

from core.tier1_reads import _indel_sites, read_genotypes

FASTA = os.environ.get("GENOMELENS_TEST_GRCH38_FASTA", "")        # a public GRCh38 FASTA; the check below is skipped where none is named


class _Src:
    def __init__(self, indel_reads, depth):
        self.ev = {"indel_reads": indel_reads, "depth": depth, "unverified_reads": 0}
        self.asked = []

    def indel_support(self, chrom, pos, ref_len=1, flank=3, **kw):
        self.asked.append((chrom, pos, ref_len, kw))
        return dict(self.ev)


def _assess(source, chrom, pos, rec, **kw):
    return {"state": "screened_negative", "reason": "r", "effective_depth": 40.0}


def _row(rsid, risk="DEL"):
    return [{"rsid": rsid, "risk_allele": risk, "call_state": "no_call", "my_genotype": "", "risk_copies": None}]


@pytest.mark.parametrize("rsid,chrom,delta", [("rs555607708", "22", -1), ("rs80338942", "13", -1)])
def test_the_two_rows_are_read_from_the_reads_with_their_own_event(rsid, chrom, delta):
    assert rsid in _indel_sites()
    src = _Src(20, 40)
    got = read_genotypes(_row(rsid), src, assess=_assess)
    assert got[rsid]["risk_copies"] == 1 and got[rsid]["label"] == "from the reads (callset no-call)"
    assert src.asked[0][0] == chrom and src.asked[0][3]["expect_delta"] == delta


@pytest.mark.parametrize("rsid", ["rs80338939", "rs2066847", "rs1799750", "rs1799752", "rs333"])
def test_the_run_and_alu_rows_stay_no_calls(rsid):
    assert rsid not in _indel_sites()
    assert read_genotypes(_row(rsid), _Src(20, 40), assess=_assess) == {}


@pytest.mark.skipif(not (FASTA and os.path.exists(FASTA)), reason="set GENOMELENS_TEST_GRCH38_FASTA to a GRCh38 FASTA to check the coordinates against it")
def test_every_ref_matches_the_assembly_and_is_left_aligned():
    import csv

    from core.variant_norm import Reference, normalize
    path = os.path.join(os.path.dirname(__file__), "..", "..", "data", "curated_indel_coordinates.tsv")
    with open(path, newline="") as fh, Reference(FASTA) as ref:
        rows = [r for r in csv.DictReader((ln for ln in fh if not ln.startswith("#")), delimiter="\t")]
        assert len(rows) == 2
        for r in rows:
            assert ref.fetch(r["chrom"], int(r["pos"]) - 1, int(r["pos"]) - 1 + len(r["ref"])) == r["ref"], r["rsid"]
            n = normalize(ref, r["chrom"], int(r["pos"]), r["ref"], r["alt"])
            assert (n.pos, n.ref, n.alt) == (int(r["pos"]), r["ref"], r["alt"]), r["rsid"]
