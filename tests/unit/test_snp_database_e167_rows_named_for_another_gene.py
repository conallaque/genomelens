# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Two curated rows whose rsID is not in the gene the row names still follow the catalog's direction for the row's own trait (ledger E-167; the advisor's consistency question on E-166, 27 November 2026).

THE RULE (D-P3-22, applied to every row alike). A curated row's risk allele is the allele that raises the row's OWN trait in the GWAS the catalog lists for it, whether or not the row's gene label is right: E-166 swapped CD58 rs9657904 (really the CBLB region of chromosome 3) and PLEKHA7 rs1530440
(really chromosome 10) on that rule, and the identity note ("Flagged, not corrected") says what the rsID is. The same two cases are here.
  rs6905288, labeled VAV3 and "a modest blood-pressure effect": the rsID is at chr6:43,791,136 (the VEGFA region). Blood pressure studies agree that A RAISES diastolic and systolic pressure (Keaton 2024, PMID 38689001, p 1e-23 and 3e-11; Plotnikov 2022, PMID 35762941, p 6e-11),
  and the MTAG analyses that reuse them have G lowering both; the table named G.
  rs2284665, labeled CFI and about age-related macular degeneration: the rsID is at chr10:122,467,114 (the ARMS2/HTRA1 region). T raises the risk (Yan 2018, PMID 29346644, p 8e-43, odds ratio 2.06, frequency 0.30; Kawashima-Kumagai 2017, PMID 28775256, p 2e-9) and G lowers it
  (Verma 2024, PMID 39024449, p 6e-13); the table named G.
WHAT THIS PINS. The letters, the provenance notes, that the gene labels are left alone for the curator, and the risk copies through `analyze.tier1_lookup` on SYNTHETIC genotypes.
"""
from __future__ import annotations

import json
import pathlib

import pandas as pd
import pytest

from core import curated_name_identity as CI

ROOT = pathlib.Path(__file__).resolve().parents[2]
DB = json.loads((ROOT / "data" / "snp_database.json").read_text(encoding="utf-8"))
#: rsID -> (risk allele, normal allele, the gene the row names, the chromosome that gene is on)
CASES = {"rs6905288": ("A", "G", "VAV3", "1"), "rs2284665": ("T", "G", "CFI", "4")}


@pytest.mark.parametrize("rsid", sorted(CASES))
def test_the_row_names_the_allele_the_catalog_says_raises_its_trait(rsid):
    risk, normal, _gene, _chrom = CASES[rsid]
    row = DB[rsid]
    assert (row["risk_allele"], row["normal_allele"]) == (risk, normal)
    note = row.get("provenance_note", "")
    assert note.startswith("E-167 (2026-11-27): risk and normal alleles swapped.") and "PMID" in note and "identity note" in note and "RC4a" in note


#: RC4a (2026-12-01): the curator's gene labels were corrected (data/curated_identity_decisions.tsv); the gate still flags a row that keeps the old label
RELABELED = {"rs6905288": ("VEGFA", "6"), "rs2284665": ("HTRA1", "10")}


@pytest.mark.parametrize("rsid", sorted(CASES))
def test_the_gene_label_was_corrected_and_the_identity_gate_flags_the_old_one(rsid):
    _risk, _normal, gene, chrom = CASES[rsid]
    now, on = RELABELED[rsid]
    assert DB[rsid]["gene"] == now and CI.check(rsid, DB[rsid], {now: frozenset({on})}) is None
    found = CI.check(rsid, {**DB[rsid], "gene": gene}, {gene: frozenset({chrom})})
    assert found is not None and found["gene_mismatch"] and found["note"].startswith("Flagged, not corrected")


@pytest.mark.parametrize("rsid, genotype, copies", [("rs6905288", "AA", 2), ("rs6905288", "AG", 1), ("rs6905288", "GG", 0),
                                                    ("rs2284665", "TT", 2), ("rs2284665", "GT", 1), ("rs2284665", "GG", 0)])
def test_a_persons_risk_copies_count_the_allele_that_raises_the_trait(rsid, genotype, copies):
    from analyze import tier1_lookup
    frame = pd.DataFrame({"genotype": [genotype]}, index=pd.Index([rsid], name="rsid"))
    rows, _ = tier1_lookup(frame, {rsid: DB[rsid]})
    row = next(r for r in rows if r["rsid"] == rsid)
    assert not row["unresolved"], row["unresolved_reason"]
    assert row["risk_copies"] == copies and row["risk_allele"] == CASES[rsid][0]
