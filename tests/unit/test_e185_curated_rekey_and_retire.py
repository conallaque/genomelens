# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""E-185: the NBPF3 vitamin B6 row is keyed to rs4654748, the variant its words describe, and four rows whose intended variant could not be verified are retired (2026-11-30, the project's decision).

THE DEFECT. Five curated rows stored a risk letter that does not occur at their rsID's site on either strand, and each rsID lies far from the gene the row names (dbSNP build 157): NBPF3 rs6584433 is an NRG3 intron
variant on chromosome 10; ESR1 rs9342590 was merged into rs4571549, 85 Mb from ESR1; CLOCK rs10925130 is in EDARADD on chromosome 1; LIN28B rs9536614 is on chromosome 13; CDKN2A rs187429064 is TM6SF2 p.Leu156Pro on
chromosome 19.

WHAT WAS DONE. Each row's intended variant was looked for from its own gene, name and sentence in the GWAS Catalog (REST v2, by mapped gene) and the paper. NBPF3 "Vitamin B6 levels": the catalog's NBPF3 vitamin B6
association is rs4654748 (Tanaka 2009, PMID 19303062, Table 2: alleles C/T, coded C at 0.50, 1.45 ng/mL lower B6 per copy of C), and the stored risk letter C is that allele, so the row was re-keyed (normal
letter T). The other four were retired: ESR1 has more than 40 breast cancer SNPs in the catalog and the lead, rs2046210-A, does not match the stored C/T; the catalog has no chronotype association at CLOCK
(the CLOCK T3111C row, rs1801260, keeps its own); LIN28B has three schizophrenia SNPs (rs160593, rs221618, rs314272, each risk G against A), so choosing one would be a guess and the stored T is none of their
letters; the CDKN2A row describes familial mutations and names none. SYNTHETIC frames and committed tables only.
"""
from __future__ import annotations

import json
from pathlib import Path

import pandas as pd
import pytest

from core.tier1 import _site_alleles, tier1_lookup

ROOT = Path(__file__).resolve().parents[2]
DB = json.loads((ROOT / "data" / "snp_database.json").read_text(encoding="utf-8"))
RETIRED = ("rs6584433", "rs9342590", "rs10925130", "rs9536614", "rs187429064")


@pytest.mark.parametrize("rsid", RETIRED)
def test_the_five_rsids_are_gone_from_the_curated_table_and_its_tables(rsid):
    assert rsid not in DB
    for table in ("dbsnp_alleles.tsv", "rsid_grch38_coordinates.tsv", "curated_site_frequencies.tsv", "allele_reconciliation.tsv", "validation/curated_rows_dbsnp_b157.tsv"):
        text = (ROOT / "data" / table).read_text(encoding="utf-8")
        assert f"\t{rsid}\t" not in text and not text.startswith(f"{rsid}\t") and f"\n{rsid}\t" not in text, (rsid, table)


def test_the_nbpf3_row_is_rs4654748_with_the_papers_allele():
    e = DB["rs4654748"]
    assert (e["gene"], e["name"], e["risk_allele"], e["normal_allele"]) == ("NBPF3", "Vitamin B6 levels", "C", "T")
    assert _site_alleles("rs4654748") == ("C", ["A", "G", "T"])
    for printed in ("PMID 19303062", "1.45 ng/mL", "frequency 0.50", "1:21459575", "0.53 in 1000 Genomes phase 3 EUR"):
        assert printed in e["provenance_note"], printed
    assert list(DB).index("rs4654748") == list(DB).index("rs10822873") + 1        # where rs6584433 stood


@pytest.mark.parametrize("gt,copies", [("CC", 2), ("CT", 1), ("TT", 0)])
def test_the_nbpf3_row_counts_the_lower_b6_allele_on_a_whole_genome_file(gt, copies):
    frame = pd.DataFrame({"chrom": ["1"], "pos": [21459575], "genotype": [gt], "source": ["wgs"]}, index=pd.Index(["rs4654748"], name="rsid"))
    [r], _apoe = tier1_lookup(frame, {"rs4654748": DB["rs4654748"]})
    assert r["unresolved"] is False and r["risk_copies"] == copies and not r.get("risk_copies_estimated"), r
