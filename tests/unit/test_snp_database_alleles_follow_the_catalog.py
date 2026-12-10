# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The curated table's risk alleles follow the GWAS Catalog for the row's own trait (ledger E-166; E-167 edits the text of one protective row, rs11209026, and its note says so; Lane A's E-109 request, 27 November 2026).

THE DEFECT. Running the E-164 check over `data/snp_database.json` found 22 of its 541 common-variant rows (category COMMON_GWAS or UNCERTAIN) that name as the risk allele the allele that, in the largest GWAS the catalog lists for the row's
own trait, LOWERS it (and, for four of them, a summary that says the opposite in words). A person with two copies of the protective allele was told they carry two copies of the risk allele. Lane A's four panel variants (PICALM
rs3851179, SLC24A4 rs10498633, CASS4 rs7274581, MORF4L1 rs7173743) were among them; so were the SORT1 letters E-163 had already corrected in the PheWAS and Mendelian randomization tables.

WHAT THIS PINS. Each of the 22 rows names the allele the catalog says raises the trait (the table below is the evidence summary; each row's `provenance_note` has the study, p value and frequency), the sentences that state a direction
state the catalog's, a person's risk copies count the right allele, and the rows that list the PROTECTIVE allele on purpose (and say so) and the two rows left for the author are untouched. The data only; SYNTHETIC genotypes.
"""
from __future__ import annotations

import json
import pathlib

import pandas as pd
import pytest

ROOT = pathlib.Path(__file__).resolve().parents[2]
DB = json.loads((ROOT / "data" / "snp_database.json").read_text(encoding="utf-8"))

#: rsID -> (the risk allele the catalog supports, the other allele, the trait and the catalog's evidence in a few words)
CORRECTED = {
    "rs3851179": ("C", "T", "Alzheimer's: T has OR 0.90 (Bellenguez 2022)"),
    "rs10498633": ("G", "T", "Alzheimer's: G has OR 1.10 (Lambert 2013)"),
    "rs7274581": ("T", "C", "Alzheimer's: C lowers risk (Jansen 2019)"),
    "rs7173743": ("T", "C", "coronary artery disease: T has OR 1.07 (Aragam 2022)"),
    "rs1746048": ("C", "T", "coronary heart disease: C has OR 1.09 (Schunkert 2011)"),
    "rs190982": ("A", "G", "Alzheimer's: A has OR 1.08 (Lambert 2013)"),
    "rs1530440": ("C", "T", "blood pressure: C raises it (Hoffmann 2017)"),
    "rs17036101": ("G", "A", "type 2 diabetes: G has OR 1.15 (Zeggini 2008)"),
    "rs1801214": ("T", "C", "type 2 diabetes: C lowers it and HbA1c (Verma 2024)"),
    "rs2284033": ("G", "A", "asthma: G has OR 1.12 (Moffatt 2010)"),
    "rs2305480": ("G", "A", "childhood asthma: G has OR 1.32 (Bonnelykke 2014)"),
    "rs3771166": ("G", "A", "asthma: G has OR 1.15 (Moffatt 2010)"),
    "rs2853677": ("G", "A", "lung cancer: A has OR 0.84 (Zhu 2026)"),
    "rs7178572": ("G", "A", "type 2 diabetes: G raises it (Elashi 2024, Zhao 2017)"),
    "rs9349379": ("G", "A", "coronary artery disease: A has OR 0.89 (Aragam 2022)"),
    "rs9657904": ("T", "C", "multiple sclerosis: T has OR 1.4, Sardinian cohorts only (Sanna 2010)"),
    "rs10792832": ("G", "A", "Alzheimer's: A has OR 0.88 to 0.90 (EADB 2026)"),
    "rs12740374": ("G", "T", "LDL: T lowers it by 0.15 SD (Graham 2021)"),
    "rs13266634": ("C", "T", "type 2 diabetes: C has OR 1.11, T lowers fasting glucose (Vujkovic 2020)"),
    "rs2228671": ("C", "T", "LDL and total cholesterol: C raises them (Aulchenko 2009)"),
    "rs599839": ("A", "G", "LDL and coronary artery disease: A raises them (Jee 2025)"),
    "rs646776": ("T", "C", "LDL: C lowers it (Hoffmann 2018)"),
}
#: rows that list the PROTECTIVE allele in `risk_allele` on purpose and say so in their own words: not errors, not changed
PROTECTIVE_ON_PURPOSE = {"rs11209026": ("A", "G", "protective"), "rs11218343": ("C", "T", "protective"), "rs2229616": ("T", "C", "protective"), "rs6511720": ("T", "G", "Favorable")}
#: rows the check could not settle: left for the author, unchanged
UNCERTAIN = {"rs1042031": ("T", "C"), "rs2972146": ("G", "T")}


@pytest.mark.parametrize("rsid", sorted(CORRECTED))
def test_a_corrected_row_names_the_allele_the_catalog_says_raises_the_trait(rsid):
    risk, normal, _evidence = CORRECTED[rsid]
    assert (DB[rsid]["risk_allele"], DB[rsid]["normal_allele"]) == (risk, normal), rsid


@pytest.mark.parametrize("rsid", sorted(CORRECTED))
def test_a_corrected_row_says_why_it_was_swapped(rsid):
    note = DB[rsid].get("provenance_note", "")
    assert note.startswith("E-166 (2026-11-27): risk and normal alleles swapped.") and "PMID" in note, rsid


def test_exactly_twenty_two_rows_were_corrected_and_each_keeps_its_two_alleles():
    assert len(CORRECTED) == 22
    for rsid, (risk, normal, _e) in CORRECTED.items():
        assert {DB[rsid]["risk_allele"], DB[rsid]["normal_allele"]} == {risk, normal}


def test_the_sentences_that_state_a_direction_state_the_catalogs():
    assert "LOWERS LDL" in DB["rs12740374"]["summary"] and "common G allele is the LDL-raising" in DB["rs12740374"]["summary"] and "creates a C/EBP" in DB["rs12740374"]["summary"]
    assert "common T allele raises LDL" in DB["rs646776"]["summary"] and "C allele raises" not in DB["rs646776"]["summary"]
    assert "PROTECTIVE" in DB["rs13266634"]["summary"] and "increased T2D risk" not in DB["rs13266634"]["summary"]
    assert "supplementation may be beneficial" not in DB["rs13266634"]["recommendation"] and "No genotype-specific supplement" in DB["rs13266634"]["recommendation"]
    assert "T allele (the common allele)" in DB["rs7274581"]["summary"] and "C allele is associated" not in DB["rs7274581"]["summary"]


@pytest.mark.parametrize("rsid", sorted(PROTECTIVE_ON_PURPOSE))
def test_a_row_that_lists_the_protective_allele_on_purpose_and_says_so_is_unchanged(rsid):
    risk, normal, word = PROTECTIVE_ON_PURPOSE[rsid]
    row = DB[rsid]
    assert (row["risk_allele"], row["normal_allele"]) == (risk, normal) and not str(row.get("provenance_note", "")).startswith("E-166")
    assert word.lower() in (row["summary"] + " " + row["recommendation"]).lower(), rsid


def test_the_two_rows_the_check_could_not_settle_are_left_for_the_owner():
    for rsid, (risk, normal) in UNCERTAIN.items():
        assert (DB[rsid]["risk_allele"], DB[rsid]["normal_allele"]) == (risk, normal) and "provenance_note" not in DB[rsid], rsid


@pytest.mark.parametrize("genotype, copies", [("GG", 2), ("GT", 1), ("TT", 0)])
def test_a_persons_risk_copies_count_the_ldl_raising_allele_at_the_sort1_locus(genotype, copies):
    """rs12740374: before, TT (the LDL-LOWERING genotype) was told it carries two copies of the risk allele and GG none."""
    from analyze import tier1_lookup
    frame = pd.DataFrame({"genotype": [genotype]}, index=pd.Index(["rs12740374"], name="rsid"))
    rows, _ = tier1_lookup(frame, {"rs12740374": DB["rs12740374"]})
    row = next(r for r in rows if r["rsid"] == "rs12740374")
    assert not row["unresolved"], row["unresolved_reason"]
    assert row["risk_copies"] == copies and row["risk_allele"] == "G"
