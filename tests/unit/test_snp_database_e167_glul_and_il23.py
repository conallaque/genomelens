# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The curated table's GLUL letters and its IL-23 sentences follow the evidence (ledger E-167; Lane B's reading of the rows E-166's catalog check could not reach, 27 November 2026).

THE DEFECTS. (1) GLUL rs10911021 named the T allele (gnomAD frequency 0.349) as the risk allele for coronary heart disease in people with type 2 diabetes. The only study the GWAS Catalog lists (Qi 2013, PMID 23982368, p 2e-8, odds ratio 1.36) has a risk allele
frequency of 0.733 in cases and 0.679 in controls: that is the common C allele, and T is the protective one. E-166's check left the row unchecked (no trait key for "coronary disease in diabetics"), so a person with two protective T copies was told they carry two risk copies.
(2) IL23R rs7517847's summary said the T allele "is protective against inflammatory bowel disease and ankylosing spondylitis" while the row's own letters (risk T, normal G) and the catalog agree that T RAISES Crohn's disease risk (Liu 2015, PMID 26192919, p 1e-159, odds ratio 1.40:
the catalog names the allele A, which is T on the table's strand; its risk allele frequency 0.56 is the frequency of T, and gnomAD has G at 0.382). E-166 judged the row SUPPORTED on its letters and never read the sentence.
(3) Two rows (rs7517847 and rs11209026) told a reader that IL-23 biologics (ustekinumab, risankizumab) are effective if ankylosing spondylitis develops. They are not: risankizumab did not beat placebo in active ankylosing spondylitis (Baeten 2018, PMID 29945918) and the 2022 ASAS-EULAR review
found IL-23 and IL-12/23 inhibitors failed to show relevant benefit in axial spondyloarthritis (Webers 2023, PMID 36270657).

WHAT THIS PINS. The GLUL letters, the people's risk copies through `analyze.tier1_lookup` on SYNTHETIC genotypes, the IL23R sentences, and that no row recommends an IL-23 drug for ankylosing spondylitis. The data only.
"""
from __future__ import annotations

import json
import pathlib
import re

import pandas as pd
import pytest

ROOT = pathlib.Path(__file__).resolve().parents[2]
DB = json.loads((ROOT / "data" / "snp_database.json").read_text(encoding="utf-8"))


def test_the_glul_row_names_the_allele_the_study_calls_the_risk_allele():
    row = DB["rs10911021"]
    assert (row["risk_allele"], row["normal_allele"]) == ("C", "T")
    note = row.get("provenance_note", "")
    assert note.startswith("E-167 (2026-11-27): risk and normal alleles swapped.") and "PMID 23982368" in note


@pytest.mark.parametrize("genotype, copies", [("CC", 2), ("CT", 1), ("TT", 0)])
def test_a_persons_risk_copies_count_the_common_allele_at_glul(genotype, copies):
    """Before the change TT, the protective genotype, counted two copies and CC none."""
    from analyze import tier1_lookup
    frame = pd.DataFrame({"genotype": [genotype]}, index=pd.Index(["rs10911021"], name="rsid"))
    rows, _ = tier1_lookup(frame, {"rs10911021": DB["rs10911021"]})
    row = next(r for r in rows if r["rsid"] == "rs10911021")
    assert not row["unresolved"], row["unresolved_reason"]
    assert row["risk_copies"] == copies and row["risk_allele"] == "C"


def test_the_il23r_tag_row_states_the_direction_its_letters_and_the_catalog_give():
    row = DB["rs7517847"]
    assert (row["risk_allele"], row["normal_allele"]) == ("T", "G")          # the letters were right; the sentence was not
    summary = row["summary"]
    assert "T allele" in summary and "higher risk of Crohn's disease" in summary and "G allele is protective" in summary
    assert "T allele is protective" not in summary and "protective against inflammatory bowel disease" not in summary
    note = row.get("provenance_note", "")
    assert note.startswith("E-167 (2026-11-27): the sentences were corrected, the letters were not.") and "PMID 26192919" in note and "PMID 29945918" in note


def test_no_row_recommends_an_il23_drug_for_ankylosing_spondylitis():
    offenders = sorted(rs for rs, e in DB.items()
                       if re.search(r"\bAS\b|ankylosing", e.get("recommendation", ""), re.I)
                       and re.search(r"IL-23|ustekinumab|risankizumab|guselkumab|mirikizumab", e.get("recommendation", ""), re.I))
    assert not offenders, offenders


def test_the_protective_il23r_variant_keeps_its_letters_and_its_summary():
    row = DB["rs11209026"]
    assert (row["risk_allele"], row["normal_allele"]) == ("A", "G") and "ankylosing spondylitis" in row["summary"]
    assert "inflammatory bowel disease" in row["recommendation"] and "IBD/AS" not in row["recommendation"]
