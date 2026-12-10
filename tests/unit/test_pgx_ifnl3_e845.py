# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""IFNL3 from the callset (E-845): the rs12979860 genotype as CPIC's allele names, display only. Synthetic genomes only."""
import json
from pathlib import Path

import pytest

from pgx import definition_calls as C
from pgx import extra_genes
from tests.unit._pgx_definition_fixtures import synthetic_reader

REF = "rs12979860 reference (C)"
VAR = "rs12979860 variant (T)"


def test_the_definitions_hold_cpics_two_ifnl3_alleles_on_the_plus_strand():
    g = C.genes()["IFNL3"]
    assert set(g["alleles"]) == {REF, VAR} and g["lookup_method"] == "ALLELE_STATUS" and g["diplotype_phenotype"] == {}
    site = g["alleles"][VAR]["sites"][0]
    assert site["rsid"] == "rs12979860" and site["hgvs_g"] == "g.39248147C>T" and g["grch38_reference"] == {"39248147": "C"}


@pytest.mark.parametrize("a,b", [(REF, REF), (REF, VAR), (VAR, VAR)])
def test_each_genotype_is_named_and_never_given_a_phenotype_or_a_recommendation(tmp_path, a, b):
    out = extra_genes.call("IFNL3", None, synthetic_reader(tmp_path, "IFNL3", a, b))
    assert sorted(out["diplotype"].split("/")) == sorted([a, b])
    assert out["phenotype_code"] == "IND" and out["phenotype"] == "Indeterminate"
    assert "retired" in out["cpic_note"] and "no recommendation is shown" in out["cpic_note"]
    assert "cpic_phenotype" not in out


def test_nothing_read_says_why():
    out = extra_genes.call("IFNL3", None, None)
    assert out["diplotype"] is None and out["reason"]


def test_the_drug_table_has_no_ifnl3_row_and_existing_rows_are_byte_identical_with_the_entry(tmp_path):
    from report.pages.pgx import _folded_drug_database
    table = json.loads((Path(__file__).resolve().parents[2] / "data/cpic_cc0/drug_table.json").read_text())["drugs"]
    assert not any("IFNL3" in json.dumps(d) for d in table), "CPIC's table holds no IFNL3 recommendation, so there is no text to change"
    rec = next(d for d in table if d["drug_name"].lower() == "warfarin")
    finding = {"drug": "warfarin", "genes": ["CYP2C9"], "matched_snps": [], "n_matched": 1, "n_markers": 1, "recommendation": rec.get("dosing_recommendation", ""),
               "recommendations": rec["recommendations"], "phenotypes": []}
    entry = extra_genes.call("IFNL3", None, synthetic_reader(tmp_path, "IFNL3", REF, VAR))
    base = {"database_findings": [finding], "per_gene": {}, "drug_phenotypes": {"CYP2B6": {"phenotype": "Normal Metabolizer", "phenotype_code": "NM"}}}
    withit = {**base, "drug_phenotypes": {**base["drug_phenotypes"], "IFNL3": entry}}
    html = _folded_drug_database(base)
    assert html and "arfarin" in html
    assert _folded_drug_database(withit).encode() == html.encode()
