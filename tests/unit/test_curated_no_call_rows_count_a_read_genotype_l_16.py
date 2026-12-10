# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""G3 L16, the coordinator's ruling of 2026-12-03: a curated locus the callset left without a genotype is COUNTED from the reads when they clear the house rules (project: "use the data / estimate, don't refuse").

House rules, the ones the ABO reader already uses (`core.abo_reads`): usable depth of at least 10 behind the mapping-quality gate of `core.reads.assess_site`; the alternate-allele fraction in bands with a gap
between them (<= 0.10 none, 0.25 to 0.75 one copy, >= 0.85 two, anything else no call); and at least 3 alternate reads before any copy is called. Below them the row stays a no-call with the reads' statement.
The counted row is labeled "from the reads (callset no-call)" with the depth and the allele counts.
"""
from __future__ import annotations

import pandas as pd

from analyze import tier1_lookup
from core.tier1_reads import read_genotypes

RS = "rs1799945"      # HFE H63D, GRCh38 6:26090951 C>G; the curated risk allele is G


class _Counts:
    def __init__(self, counts):
        self.counts = counts


class _Src:
    def __init__(self, counts, state="screened_negative", depth=40.0):
        self.c, self.state, self.depth = counts, state, depth

    def allele_counts(self, chrom, pos):
        return _Counts(self.c)


def _assess(state="screened_negative", depth=40.0):
    return lambda source, chrom, pos, rec, **kw: {"state": state, "reason": "r", "effective_depth": depth}


def _rows():
    return [{"rsid": RS, "risk_allele": "G", "call_state": "no_call", "my_genotype": "", "risk_copies": None}]


def test_a_het_hom_ref_and_hom_alt_are_called_with_their_counts():
    for counts, gt, alt_copies in (({"A": 0, "C": 20, "G": 20, "T": 0}, "CG", 1), ({"A": 0, "C": 38, "G": 1, "T": 0}, "CC", 0), ({"A": 0, "C": 2, "G": 38, "T": 0}, "GG", 2)):
        got = read_genotypes(_rows(), _Src(counts), assess=_assess())
        assert got[RS]["genotype"] == gt and got[RS]["alt_copies"] == alt_copies
        assert got[RS]["label"] == "from the reads (callset no-call)"
        assert got[RS]["depth"] == sum(counts.values()) and got[RS]["counts"]["C"] == counts["C"]


def test_below_the_house_thresholds_nothing_is_called():
    assert read_genotypes(_rows(), _Src({"A": 0, "C": 6, "G": 3, "T": 0}), assess=_assess()) == {}, "depth 9 is under the floor of 10"
    assert read_genotypes(_rows(), _Src({"A": 0, "C": 32, "G": 8, "T": 0}), assess=_assess()) == {}, "fraction 0.20 is in the gap"
    assert read_genotypes(_rows(), _Src({"A": 0, "C": 17, "G": 3, "T": 0}), assess=_assess()) == {}, "0.15 sits in the gap between none and one copy"
    assert read_genotypes(_rows(), _Src({"A": 0, "C": 20, "G": 20, "T": 0}), assess=_assess("not_assessable")) == {}, "the site's own mapping gate failed"


def test_a_counted_row_carries_the_genotype_the_copies_and_the_label():
    snps = pd.DataFrame([{"rsid": RS, "chrom": "6", "pos": 26090951, "genotype": None, "source": "wgs_unreconciled"}]).set_index("rsid")
    db = {RS: {"gene": "HFE", "name": "H63D", "category": "Iron Metabolism", "risk_allele": "G", "normal_allele": "C", "significance": "moderate", "summary": "s", "recommendation": "r"}}
    plain, _ = tier1_lookup(snps, db)
    assert plain[0]["call_state"] == "no_call" and plain[0]["risk_copies"] is None
    rg = read_genotypes(plain, _Src({"A": 0, "C": 20, "G": 20, "T": 0}), assess=_assess())
    rows, _ = tier1_lookup(snps, db, read_genotypes=rg)
    r = rows[0]
    assert r["my_genotype"] == "CG" and r["risk_copies"] == 1 and r.get("call_state") != "no_call"
    assert r["evidence"] == "reads" and r["read_call"]["label"] == "from the reads (callset no-call)" and r["read_call"]["depth"] == 40
