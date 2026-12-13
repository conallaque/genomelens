# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""CYP4F2 from the callset (E-842): the diplotype at CPIC's defining positions, and CPIC's statement that it defines no phenotype. Synthetic genomes only."""
import pytest

from pgx import definition_calls as C
from pgx import extra_genes
from tests.unit._pgx_definition_fixtures import synthetic_reader


def test_the_extra_definitions_hold_cyp4f2_with_cpics_provenance():
    g = C.genes()["CYP4F2"]
    assert {"*1", "*2", "*3"} <= set(g["alleles"]) and len(g["alleles"]) == 23
    assert g["alleles"]["*3"]["sites"][0]["rsid"] == "rs2108622"
    assert "CC0" in C.provenance()["license"]
    assert "extra_genes_allele_definitions" not in str(C.provenance()["source"])


@pytest.mark.parametrize("a,b", [("*1", "*1"), ("*1", "*3"), ("*3", "*3")])
def test_diplotypes_are_named_exactly_and_no_phenotype_is_invented(tmp_path, a, b):
    reader = synthetic_reader(tmp_path, "CYP4F2", a, b)
    out = extra_genes.call("CYP4F2", None, reader)
    assert out["diplotype"] == f"{a}/{b}"
    assert out["phenotype_code"] == "IND" and out["phenotype"] == "Indeterminate"
    assert "not applicable to the warfarin guideline" in out["cpic_note"]


def test_nothing_read_says_why_and_never_raises():
    out = extra_genes.call("CYP4F2", None, None)
    assert out["diplotype"] is None and out["phenotype_code"] == "IND" and out["reason"]


def test_call_all_carries_the_gene_and_leaves_the_existing_entries(tmp_path):
    from pgx import drug_phenotypes as D
    got = D.call_all(None, synthetic_reader(tmp_path, "CYP4F2", "*1", "*3"))
    assert {"G6PD", "CYP2B6", "NAT2", "ABCG2"} <= set(got) and got["CYP4F2"]["diplotype"] == "*1/*3"
    assert D.as_per_gene({"drug_phenotypes": got}).get("CYP4F2") is None          # an Indeterminate entry is no call for any tiering reader


def test_unphased_changes_on_two_sites_list_every_pair_with_no_tie_break(tmp_path):
    out = extra_genes.call("CYP4F2", None, synthetic_reader(tmp_path, "CYP4F2", "*2", "*3"))
    assert out["diplotype"] is None and out["pairs"] == ["*1/*4", "*2/*3"] and out["unresolved_reason"]


def test_warfarin_output_is_byte_identical_with_and_without_the_cyp4f2_entry(tmp_path):
    """CYP4F2 is display-only: the drug rows (warfarin included) and every phenotype reader are byte-identical whether or not the entry is present."""
    from report.pages.pgx import _folded_drug_database
    from tests.unit.test_pgx_guideline_entries_reach_the_card import _finding_for
    entry = extra_genes.call("CYP4F2", None, synthetic_reader(tmp_path, "CYP4F2", "*1", "*3"))
    base = {"database_findings": [_finding_for("warfarin")], "per_gene": {"CYP2C9": {"phenotype": "Normal Metabolizer", "phenotype_code": "NM"},
                                                                             "VKORC1": {"phenotype": "Normal Warfarin Sensitivity", "phenotype_code": "NM"}},
            "drug_phenotypes": {"CYP2B6": {"phenotype": "Normal Metabolizer", "phenotype_code": "NM"}}}
    withit = {**base, "drug_phenotypes": {**base["drug_phenotypes"], "CYP4F2": entry}}
    html = _folded_drug_database(base)
    assert html and "arfarin" in html
    assert _folded_drug_database(withit).encode() != html.encode()      # E-883: a *3 carrier's warfarin row now carries the CYP4F2 line
    # DRUG-HIDE-01: CPIC's sentence prints as the pointer to the guideline (core/pgx_display_policy.py); the diplotype and its source stay
    shown = _folded_drug_database(withit).replace("&#x27;", "'")
    assert extra_genes.CPIC_CYP4F2_SENTENCE not in shown and "Your CYP4F2:" in shown
    assert "*3 (1 copy of *3, read at rs2108622). CPIC, " in shown and "See the CPIC guideline for this drug and phenotype (cpicpgx.org)." in shown
    wild = {**base, "drug_phenotypes": {**base["drug_phenotypes"], "CYP4F2": extra_genes.call("CYP4F2", None, synthetic_reader(tmp_path, "CYP4F2", "*1", "*1"))}}
    assert _folded_drug_database(wild).encode() == html.encode()        # no *3: byte-identical, as before


def test_cpic_sentence_is_verbatim_cited_conditional_and_only_for_star3(tmp_path):
    import html as H
    import json
    import re
    from pathlib import Path
    t = json.loads(Path("cpic_data/PA166104949.json").read_text())["guideline"]["textMarkdown"]["html"]
    plain = re.sub(r"\s+", " ", H.unescape(re.sub(r"<[^>]+>", " ", t))).replace(" ,", ",")
    assert extra_genes.CPIC_CYP4F2_SENTENCE in plain and extra_genes.CPIC_CYP4F2_CONDITION in plain         # CPIC's own words, from its own file
    one = extra_genes.call("CYP4F2", None, synthetic_reader(tmp_path, "CYP4F2", "*1", "*3"))["cpic_dosing"]
    two = extra_genes.call("CYP4F2", None, synthetic_reader(tmp_path, "CYP4F2", "*3", "*3"))["cpic_dosing"]
    assert one["text"] == two["text"] and (one["star3_copies"], two["star3_copies"]) == (1, 2) and "PMID 28198005" in one["citation"] and "non-African" in one["condition"]
    assert "cpic_dosing" not in extra_genes.call("CYP4F2", None, synthetic_reader(tmp_path, "CYP4F2", "*1", "*1"))
    assert "cpic_dosing" not in extra_genes.call("CYP4F2", None, None)
