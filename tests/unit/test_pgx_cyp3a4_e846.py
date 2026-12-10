# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""CYP3A4 *22 and *20 from the callset, read from their published definitions (E-846), display only. Synthetic genomes only."""
import json
from pathlib import Path

import pytest

from pgx import definition_calls as C
from pgx import extra_genes
from tests.unit._pgx_definition_fixtures import synthetic_reader

ROOT = Path(__file__).resolve().parents[2]


def test_the_definitions_carry_positions_papers_and_a_labeled_function_for_each_allele():
    g = C.genes()["CYP3A4"]
    assert g["alleles"]["*22"]["sites"][0]["rsid"] == "rs35599367" and g["alleles"]["*22"]["sites"][0]["position"] == 99768693
    assert g["alleles"]["*20"]["sites"][0]["rsid"] == "rs67666821" and g["alleles"]["*20"]["sites"][0]["allele"] == "T(6)"
    assert g["functions"]["*22"]["paper"].endswith("(PMID 20386561)") and g["functions"]["*20"]["paper"].endswith("(PMID 29256966)")
    assert all(f["basis"] == "Estimated (literature)" for f in g["functions"].values())
    assert g["grch38_reference"] == {"99758184": "T", "99768693": "G"}
    prov = json.loads((ROOT / "data/pgx_definitions/published_genes_allele_definitions.json").read_text())["provenance"]
    assert len(prov["requests"]) == 4 and all(len(r["sha256"]) == 64 for r in prov["requests"])


@pytest.mark.parametrize("a,b", [("*1", "*1"), ("*1", "*22"), ("*22", "*22"), ("*1", "*20"), ("*20", "*22")])
def test_each_genotype_is_named_with_the_published_function_and_never_a_phenotype(tmp_path, a, b):
    out = extra_genes.call("CYP3A4", None, synthetic_reader(tmp_path, "CYP3A4", a, b))
    assert sorted(out["diplotype"].split("/")) == sorted([a, b])
    assert out["phenotype_code"] == "IND" and out["phenotype"] == "Indeterminate"
    assert set(out["published_function"]) == {a, b}
    assert "no recommendation is shown" in out["cpic_note"]
    assert "recommendation" not in {k for k in out if k != "cpic_note"}


def test_nothing_read_says_why():
    out = extra_genes.call("CYP3A4", None, None)
    assert out["diplotype"] is None and out["reason"] and "published_function" not in out


def test_existing_drug_rows_are_byte_identical_with_the_entry(tmp_path):
    from report.pages.pgx import _folded_drug_database
    table = json.loads((ROOT / "data/cpic_cc0/drug_table.json").read_text())["drugs"]
    rec = next(d for d in table if d["drug_name"].lower() == "warfarin")
    finding = {"drug": "warfarin", "genes": ["CYP2C9"], "matched_snps": [], "n_matched": 1, "n_markers": 1, "recommendation": rec.get("dosing_recommendation", ""),
               "recommendations": rec["recommendations"], "phenotypes": []}
    entry = extra_genes.call("CYP3A4", None, synthetic_reader(tmp_path, "CYP3A4", "*1", "*22"))
    base = {"database_findings": [finding], "per_gene": {}, "drug_phenotypes": {"CYP2B6": {"phenotype": "Normal Metabolizer", "phenotype_code": "NM"}}}
    withit = {**base, "drug_phenotypes": {**base["drug_phenotypes"], "CYP3A4": entry}}
    html = _folded_drug_database(base)
    assert html and "arfarin" in html
    assert _folded_drug_database(withit).encode() == html.encode()
