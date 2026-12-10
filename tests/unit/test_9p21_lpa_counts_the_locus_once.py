# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The 9p21 + Lp(a) compound finding counts the 9p21 locus once (ledger E-101; the coordinator's ruling of 25 November 2026 on the project's delegation; the same defect class as E-061).

THE DEFECT. `_coronary_9p21_lpa_findings` summed the doses of three 9p21 SNPs (rs10757278, rs1333049, rs2383206) and fired a HIGH-severity "Compound Coronary Risk" flag at three or more of six risk alleles
together with one LPA risk allele. The three SNPs are one locus (an aggregate r2 of 0.5 or more in the European group of 1000 Genomes), so the sum counted one signal three times, and the state it fired on, one
copy at each, is one that about seven in ten people of European ancestry are in. A high-severity flag on a majority state is a flag that means nothing.

THE RULE NOW (the coordinator's, because the finding's own text gives no threshold): the locus is read once, as 0 to 2 copies at the lead SNP (rs1333049 C; the first genotyped proxy when the lead is not);
the HIGH compound flag needs two copies plus an LPA risk allele; one copy plus an LPA risk allele is a LOW-severity informational line that states the copy count in plain words; fewer is nothing.
SYNTHETIC genotypes only.
"""
from __future__ import annotations

import itertools

import pandas as pd
import pytest

from pgx.interactions import _coronary_9p21_lpa_findings

LEAD, PROXY_A, PROXY_B = "rs1333049", "rs10757278", "rs2383206"
LPA_A, LPA_B = "rs10455872", "rs3798220"
#: the genotypes that carry 0, 1 and 2 copies of the risk allele at each 9p21 SNP (risk alleles: C, G, G)
COPIES = {LEAD: {0: "TT", 1: "CT", 2: "CC"}, PROXY_A: {0: "AA", 1: "AG", 2: "GG"}, PROXY_B: {0: "AA", 1: "AG", 2: "GG"}}
LPA_ALLELE = {LPA_A: "AG", LPA_B: "CT"}                  # one copy of an LPA risk allele (G at rs10455872, C at rs3798220)
LPA_NONE = {LPA_A: "AA", LPA_B: "TT"}


def findings(genotypes: dict) -> list[dict]:
    out: list[dict] = []
    _coronary_9p21_lpa_findings(pd.DataFrame({"genotype": list(genotypes.values())}, index=list(genotypes)), out)
    return out


def nine(lead=None, a=None, b=None) -> dict:
    return {rs: COPIES[rs][n] for rs, n in ((LEAD, lead), (PROXY_A, a), (PROXY_B, b)) if n is not None}


# ── the defect: one copy at each of the three SNPs is not a high-severity flag ───────────────────

def test_one_copy_at_each_of_the_three_correlated_snps_is_no_longer_a_high_severity_compound():
    """Three heterozygous SNPs summed to 3 of 6 alleles and fired HIGH. It is one locus with one copy, the state of most Europeans."""
    got = findings({**nine(lead=1, a=1, b=1), **LPA_ALLELE})
    assert [f["severity"] for f in got] == ["low"], got
    assert "Compound Coronary Risk" not in got[0]["title"] and "informational" in got[0]["title"]


def test_the_high_flag_needs_two_copies_at_the_lead_snp_whatever_the_other_two_say():
    """Over every genotype of the three SNPs: HIGH exactly when the lead has two copies."""
    for lead, a, b in itertools.product((0, 1, 2), repeat=3):
        got = findings({**nine(lead, a, b), **LPA_ALLELE})
        high = [f for f in got if f["severity"] == "high"]
        assert bool(high) == (lead == 2), (lead, a, b, [f["severity"] for f in got])
        if lead == 1:
            assert [f["severity"] for f in got] == ["low"]
        if lead == 0:
            assert got == []


# ── the rule: two copies plus an LPA allele ───────────────────────────────────────────────────────

def test_two_copies_plus_an_lpa_risk_allele_is_the_high_compound_flag_and_it_says_which_snp_and_how_many_copies():
    (f,) = findings({LEAD: "CC", **LPA_ALLELE})
    assert f["severity"] == "high" and f["title"] == "9p21 + Lp(a): Compound Coronary Risk"
    assert f["variants"] == ["rs1333049 (9p21, two copies)", "rs10455872/rs3798220 (LPA)"]
    assert "Two copies of the 9p21 coronary risk allele" in f["interpretation"] and "counted once" in f["interpretation"]
    assert "one-time Lp(a) blood test" in f["action"]


def test_one_copy_plus_an_lpa_risk_allele_is_a_low_line_that_states_the_count_in_plain_words():
    (f,) = findings({LEAD: "CT", **LPA_ALLELE})
    assert f["severity"] == "low" and f["variants"] == ["rs1333049 (9p21, one copy)", "rs10455872/rs3798220 (LPA)"]
    assert "one copy of the 9p21 coronary risk allele" in f["interpretation"] and "needs two copies" in f["interpretation"]
    assert "seven in ten" in f["interpretation"] and "adds nothing beyond it" in f["action"]


@pytest.mark.parametrize("lpa", [{LPA_A: "AG", LPA_B: "TT"}, {LPA_A: "AA", LPA_B: "CT"}, {LPA_A: "GG", LPA_B: "CC"}])
def test_either_lpa_snp_is_enough(lpa):
    assert [f["severity"] for f in findings({LEAD: "CC", **lpa})] == ["high"]


def test_two_copies_without_an_lpa_risk_allele_is_nothing_and_so_is_an_lpa_allele_without_a_9p21_copy():
    assert findings({LEAD: "CC", **LPA_NONE}) == []
    assert findings({LEAD: "TT", **LPA_ALLELE}) == []


# ── the locus is read once, and from a proxy only when the lead is not genotyped ──────────────────

def test_a_proxy_is_read_only_when_the_lead_is_missing_and_the_finding_names_it():
    (f,) = findings({PROXY_A: "GG", **LPA_ALLELE})
    assert f["severity"] == "high" and f["variants"][0] == "rs10757278 (9p21, two copies)"
    (g,) = findings({PROXY_B: "AG", **LPA_ALLELE})
    assert g["severity"] == "low" and g["variants"][0] == "rs2383206 (9p21, one copy)"


def test_the_lead_wins_over_a_proxy_that_disagrees_the_proxies_are_not_added_to_it():
    (f,) = findings({LEAD: "CT", PROXY_A: "GG", PROXY_B: "GG", **LPA_ALLELE})
    assert f["severity"] == "low" and f["variants"][0] == "rs1333049 (9p21, one copy)"


def test_nothing_genotyped_at_the_locus_is_nothing_not_zero():
    assert findings({**LPA_ALLELE}) == []
    assert findings({LEAD: "NN", **LPA_ALLELE}) == [], "a no-call at the lead is not a dose; with no proxy there is nothing to read"
