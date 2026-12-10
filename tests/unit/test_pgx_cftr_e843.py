# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""CFTR from the callset (E-843): CPIC's ivacaftor result for the pair read, display only. Synthetic genomes only."""
import pytest

from pgx import definition_calls as C
from pgx import extra_genes
from tests.unit._pgx_definition_fixtures import synthetic_reader

REF = "ivacaftor non-responsive CFTR sequence"


def test_the_definitions_hold_cpics_cftr_table():
    g = C.genes()["CFTR"]
    assert len(g["alleles"]) == 104 and len(g["diplotype_phenotype"]) == 5460
    assert g["alleles"]["G551D"]["sites"][0]["rsid"] == "rs75527207"
    assert sum(1 for v in g["diplotype_phenotype"].values() if "non-responsive" in v) == 1


@pytest.mark.parametrize("a,b,want", [("G551D", REF, "ivacaftor responsive in CF patients"), ("G551D", "G1244E", "ivacaftor responsive in CF patients"),
                                      (REF, REF, "ivacaftor non-responsive in CF patients")])
def test_cpics_result_is_carried_for_display_and_never_as_the_drug_row_phenotype(tmp_path, a, b, want):
    out = extra_genes.call("CFTR", None, synthetic_reader(tmp_path, "CFTR", a, b))
    assert out["cpic_phenotype"] == want
    assert out["phenotype_code"] == "IND" and out["phenotype"] == "Indeterminate"
    assert "people with cystic fibrosis" in out["cpic_note"]


def test_nothing_read_says_why():
    out = extra_genes.call("CFTR", None, None)
    assert out["diplotype"] is None and out["reason"] and out.get("cpic_phenotype") is None


def test_ivacaftor_rows_are_byte_identical_with_and_without_the_cftr_entry(tmp_path):
    import json
    from pathlib import Path

    from report.pages.pgx import _folded_drug_database
    rec = next(d for d in json.loads((Path(__file__).resolve().parents[2] / "data/cpic_cc0/drug_table.json").read_text())["drugs"] if d["drug_name"].lower() == "ivacaftor")
    finding = {"drug": "ivacaftor", "genes": ["CFTR"], "matched_snps": [], "n_matched": 1, "n_markers": 1, "recommendation": rec.get("dosing_recommendation", ""),
               "recommendations": rec["recommendations"], "phenotypes": []}
    entry = extra_genes.call("CFTR", None, synthetic_reader(tmp_path, "CFTR", "G551D", REF))
    base = {"database_findings": [finding], "per_gene": {}, "drug_phenotypes": {"CYP2B6": {"phenotype": "Normal Metabolizer", "phenotype_code": "NM"}}}
    withit = {**base, "drug_phenotypes": {**base["drug_phenotypes"], "CFTR": entry}}
    html = _folded_drug_database(base)
    assert html and "vacaftor" in html
    assert _folded_drug_database(withit).encode() == html.encode()
