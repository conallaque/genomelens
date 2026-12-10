# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Coordinator follow-up to batch 37 (2026-12-03): once ClinGen reads a gene as recessive, its P/LP carrier is a carrier, and the row that had
priced it as "uncertain inheritance" (about $1,025,848 with two copies) went away with no figure in its place. Now:

  * the carrier row: $0 for the carrier's own health (a carrier of one copy; no effect expected), labeled, where ClinGen's curations of the
    gene are all autosomal recessive;
  * the reproductive row: the chance of an affected child (partner carrier frequency x 1/4) times the two-copy value, labeled Estimated,
    with the two-copy figure beside it;
  * the partner's test priced from CMS: the gene's own code where one is registered (CFTR CPT 81220), else the expanded carrier screening
    panel, CPT 81443, $2,448.56 on the CY2026 CLFS. Never "no sourced price".

Every AR carrier, not only RBM8A and CCDC40: a gene the carrier-panel table lacks takes the table's method (gnomAD v4 x ClinVar P/LP,
data/econ/carrier_frequency_ar_genes.json) and, where that has nothing, a labeled default. SYNTHETIC rows -- NOT A REAL PERSON.
"""
from __future__ import annotations

import pytest

from core import provenance_labels as pl
from econ.parameters.params import value as param
from econ.pathways.reproductive import reproductive_information as RI
from econ.totals import modeled_total as M
from econ.totals import unanchored_variants as uv

TWO_COPY = uv.burden(uv._load(uv.DEFAULTS_PATH), param("wtp_per_qaly"), "recessive_two_copies")


def test_rbm8a_off_the_panel_gets_a_partner_frequency_and_is_no_longer_unresolved():
    r = RI.partner_testing("RBM8A")
    assert r is not None and r["partner_carrier_probability"] > 0
    assert r["partner_frequency_label"] == pl.CALCULATED_FROM_PUBLISHED and "gnomAD v4" in r["partner_frequency_source"]
    assert M.reproductive_unresolved([], extra_genes=["RBM8A"]) == []
    assert [x["gene"] for x in M.reproductive_information([], extra_genes=["RBM8A"])] == ["RBM8A"]


def test_an_ar_gene_in_no_table_takes_the_labeled_default_frequency(monkeypatch):
    monkeypatch.setattr(RI, "_ar_table", lambda: {})
    gene = "RBM8A"
    r = RI.partner_testing(gene)
    assert r["partner_carrier_probability"] == RI.DEFAULT_PARTNER_FREQUENCY and r["partner_frequency_label"] == pl.ESTIMATED
    assert "median" in r["partner_frequency_source"]


@pytest.mark.parametrize("gene", ["CCDC40", "RBM8A", "PAH"])
def test_the_partner_test_is_priced_from_cms(gene):
    r = RI.partner_testing(gene)
    assert r["partner_test_price"] == {"usd": 2448.56, "year": 2026, "source": RI.PANEL_TEST_PRICE[2]}
    assert "81443" in r["partner_test_price"]["source"] and r["cost_per_at_risk_couple_identified"] == pytest.approx(2448.56 / r["p_at_risk_couple"])


def test_cftr_keeps_its_own_test_code():
    assert "81220" in RI.partner_testing("CFTR")["partner_test_price"]["source"]


@pytest.mark.parametrize("gene", ["CCDC40", "RBM8A"])
def test_the_reproductive_row_prices_the_childs_risk_with_the_two_copy_value(gene):
    r = RI.partner_testing(gene)
    cr = r["child_risk"]
    assert cr["label"] == pl.ESTIMATED and cr["two_copy_value"] == round(TWO_COPY, 2)
    assert cr["expected_value_per_pregnancy"] == pytest.approx(r["partner_carrier_probability"] / 4 * TWO_COPY, abs=0.01)
    assert round(TWO_COPY) == 1_025_848


def test_a_gene_with_its_own_condition_cost_keeps_it():
    assert "child_risk" not in RI.partner_testing("ABCA3")


def test_the_carrier_row_reads_zero_for_an_autosomal_recessive_gene():
    table = uv._load(uv.INHERITANCE_PATH)
    e = uv.carrier_or_trait({"finding": "RBM8A carrier — heterozygote health"}, table)
    assert e["value_usd"] == 0.0 and e["carrier_unaffected"] is True
    assert e["cell"] == "$0 (a carrier of one copy; no effect expected)"


def test_the_projection_table_prints_the_zero_in_the_base_case_cell():
    from report.economic_opportunity import _carrier_zero_cell
    e = {"state": "no_model_yet", "shown_values": [uv.carrier_or_trait({"finding": "CCDC40 carrier — heterozygote health"},
                                                                       uv._load(uv.INHERITANCE_PATH))]}
    assert _carrier_zero_cell(e) == "$0 (a carrier of one copy; no effect expected)"
    assert _carrier_zero_cell({"state": "no_model_yet", "shown_values": []}) is None


def test_the_page_prints_the_child_risk_and_the_two_copy_figure_and_the_test_price():
    from report.pages.economics.summary import _reproductive_items
    r = RI.partner_testing("CCDC40")
    from report import econ_anchor as ea
    mt = {"available": True, "reproductive_information": [r]}
    h = _reproductive_items(mt, {e.key: e for e in ea.modeled_total_entities({"modeled_total": mt})})
    assert "no sourced partner-test price" not in h and ("$2,449" in h or "$2,448.56" in h)
    assert f"${TWO_COPY:,.0f}" in h and "Estimated" in h
