# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""G3 A-01: curated rows defined by an insertion or deletion are counted from the reads when the callset left them without a genotype (2026-12-03). PUBLIC GENOME HG00096 reproduction.

BRCA1 5382insC, BRCA2 6174delT, CFTR F508del and SMPD1 R608del printed "no genotype at this position" while the read-level carrier screen read the same indels. They are counted by the same house rules as
the single-base loci (`read_genotypes`), with the indel's own gates: the reads must carry THIS insertion or deletion (`ReadSource.indel_support` with the record's own event), at twice the depth floor.
Only an indel with a canonical, left-aligned coordinate (data/carrier_coordinates.tsv) is read: dbSNP's spellings of the others are not the alleles the reads carry.
"""
from __future__ import annotations

import pandas as pd

from analyze import tier1_lookup
from core.tier1_reads import read_genotypes


class _Src:
    def __init__(self, indel_reads, depth, unverified=0):
        self.ev = {"indel_reads": indel_reads, "depth": depth, "unverified_reads": unverified}
        self.asked = []

    def indel_support(self, chrom, pos, ref_len=1, flank=3, **kw):
        self.asked.append((chrom, pos, ref_len, kw))
        return dict(self.ev)


def _assess(state="screened_negative", depth=40.0):
    return lambda source, chrom, pos, rec, **kw: {"state": state, "reason": "r", "effective_depth": depth}


def _row(rsid, risk):
    return [{"rsid": rsid, "risk_allele": risk, "call_state": "no_call", "my_genotype": "", "risk_copies": None}]


def test_a_het_deletion_is_counted_with_the_events_own_gates():
    src = _Src(indel_reads=20, depth=40)
    got = read_genotypes(_row("rs80359550", "DEL"), src, assess=_assess())
    g = got["rs80359550"]
    assert g["risk_copies"] == 1 and g["genotype"] == "GT/G" and g["label"] == "from the reads (callset no-call)" and g["depth"] == 40
    chrom, pos, ref_len, kw = src.asked[0]
    assert (chrom, pos, ref_len) == ("13", 32340300, 2) and kw["expect_delta"] == -1


def test_an_insertion_row_counts_the_insertion_and_a_clean_negative_is_zero():
    got = read_genotypes(_row("rs80357906", "INS"), _Src(0, 40), assess=_assess())
    assert got["rs80357906"]["risk_copies"] == 0 and got["rs80357906"]["genotype"] == "T/T"
    got = read_genotypes(_row("rs80357906", "INS"), _Src(40, 40), assess=_assess())
    assert got["rs80357906"]["risk_copies"] == 2 and got["rs80357906"]["genotype"] == "TG/TG"


def test_below_the_rules_nothing_is_called():
    assert read_genotypes(_row("rs80359550", "DEL"), _Src(8, 40), assess=_assess()) == {}, "0.20 is in the gap"
    assert read_genotypes(_row("rs80359550", "DEL"), _Src(2, 10), assess=_assess()) == {}, "depth 10 is under an indel's floor of 20"
    assert read_genotypes(_row("rs80359550", "DEL"), _Src(20, 40, unverified=3), assess=_assess("not_assessable")) == {}
    assert read_genotypes(_row("rs80338939", "DEL"), _Src(20, 40), assess=_assess()) == {}, "35delG sits in a run of six: no coordinate (E-298)"


def test_the_counted_row_carries_risk_copies_through_tier1():
    snps = pd.DataFrame([{"rsid": "rs80359550", "chrom": "13", "pos": 32340300, "genotype": None, "source": "wgs_unreconciled"}]).set_index("rsid")
    db = {"rs80359550": {"gene": "BRCA2", "name": "6174delT", "category": "Hereditary Cancer", "risk_allele": "DEL", "normal_allele": "INS", "significance": "high", "summary": "s", "recommendation": "r"}}
    plain, _ = tier1_lookup(snps, db)
    assert plain[0]["call_state"] == "no_call"
    rg = read_genotypes(plain, _Src(20, 40), assess=_assess())
    rows, _ = tier1_lookup(snps, db, read_genotypes=rg)
    r = rows[0]
    assert r["risk_copies"] == 1 and r["evidence"] == "reads" and not r["unresolved"] and r["read_call"]["label"] == "from the reads (callset no-call)"
