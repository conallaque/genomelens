# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""HLA drug-hypersensitivity rows: actionable, and not valued.

The three `HLA_ECONOMICS` rows booked 45,000 / 35,000 / 60,000 USD to every
carrier, with no probability that the drug is ever started and no reaction
risk given that it is. None of the cited sources states those figures
(validation/hla_source_audit.md). The rows now carry no value and name the
inputs that would price them. These tests pin that state on every surface
that used to show the old figure, and pin that it is `None`, never 0.

Synthetic inputs only.
"""
from __future__ import annotations

import html as _html
import re

import pandas as pd
import pytest

import econ.health_economics as he
from core.hla_state import canonical_hla_benefit_id
from econ.external_cea import EXTERNAL_CEAS
from econ.pathway import NOT_PRICED_BASES, EconStatus, economic_refusal

EMPTY = pd.DataFrame(columns=["rsid", "chromosome", "position", "genotype"])
ALLELES = ["HLA-B*58:01", "HLA-A*31:01", "HLA-B*15:02"]
HLA = {"carrier_alleles": ALLELES}
CYP2C19_PM = {"pgx_summary": {"CYP2C19": {"phenotype": "Poor Metabolizer",
                                          "confidence": "high"}}}


def _text(html: str) -> str:
    return _html.unescape(re.sub(r"\s+", " ", re.sub(r"<[^>]+>", " ", html)))


@pytest.fixture(scope="module")
def hla_only():
    return he.analyze_health_economics({}, EMPTY, hla_result=HLA)


@pytest.fixture(scope="module")
def mixed_pair():
    return (he.analyze_health_economics(CYP2C19_PM, EMPTY),
            he.analyze_health_economics(CYP2C19_PM, EMPTY, hla_result=HLA))


# ── the producer ─────────────────────────────────────────────────────────

@pytest.mark.parametrize("allele", ALLELES)
def test_a_carrier_is_emitted_actionable_with_no_value(allele):
    (rec,) = he._hla_findings({"carrier_alleles": [allele]})
    for k in ("outcome_value", "qaly_gain", "intervention_cost",
              "npv_3year", "roi", "payback_months"):
        assert rec[k] is None, k
    assert rec["valuation_state"] == "actionable_but_unvalued"
    assert rec["clinically_actionable"] is True
    assert rec["econ_status"] == EconStatus.ECON_MISSING_PARAMETER.value
    assert rec["econ_eligible"] is False
    assert "not a figure of zero" in rec["not_valued_reason"]
    # B*58:01 has every other input sourced (hla_b5801_strata); the stratum is the one thing missing
    needed = "ancestry stratum" if allele == "HLA-B*58:01" else "probability the drug is started"
    assert any(needed in p for p in rec["missing_parameters"])
    assert rec["canonical_benefit_id"] == canonical_hla_benefit_id(
        allele, he.HLA_ECONOMICS[allele]["drug"])
    # The clinical guidance is the one thing that must survive.
    assert rec["clinical_benefit"].lower().startswith("avoid")


def test_the_two_carbamazepine_alleles_remain_two_benefits():
    recs = he._hla_findings({"carrier_alleles": ["HLA-A*31:01",
                                                 "HLA-B*15:02"]})
    assert len({r["canonical_benefit_id"] for r in recs}) == 2


def test_the_stratum_gate_is_enforceable_and_no_table_row_carries_a_value_of_its_own():
    """Each row is declared not chargeable without an ancestry stratum, and `_hla_findings` now receives one. A value kept on the
    table row would still be charged to every genome: the stratified row is valued per person, at emission, inside its published stratum."""
    from econ.producer_attribution import scope_enforceability
    assert scope_enforceability()["HLA_ECONOMICS"]["declared_scope_is_enforceable"]
    for key, row in he.HLA_ECONOMICS.items():
        assert row["outcome_value"] is None, key
        assert row["qaly_gain"] is None, key
        assert row["cost"] is None, key
    assert he.HLA_ECONOMICS["HLA-B*58:01"]["stratified_by"] == "ancestry"
    assert not any(r.get("stratified_by") for k, r in he.HLA_ECONOMICS.items() if k != "HLA-B*58:01")


def test_every_row_cites_evidence_that_resolves():
    for key, row in he.HLA_ECONOMICS.items():
        assert re.search(r"PMID:\d{7,8}", row["src"]), key
        assert row["evidence"], key
        for ref in row["evidence"]:
            assert ref in EXTERNAL_CEAS, (key, ref)
            assert EXTERNAL_CEAS[ref].pmid.isdigit()


# ── the registry loop and the canonical predicate ────────────────────────

def test_the_registry_loop_does_not_turn_unvalued_into_zero(hla_only):
    rows = hla_only["findings_with_economics"]
    assert {r["gene"] for r in rows} == set(ALLELES)
    for r in rows:
        assert r["registry_basis"] == "actionable-unvalued"
        assert r["outcome_value"] is None and r["qaly_gain"] is None


def test_the_basis_is_a_refusal_on_its_own():
    """Even a row that lost its reason text is still refused."""
    assert NOT_PRICED_BASES["actionable-unvalued"] is \
        EconStatus.ECON_MISSING_PARAMETER
    assert economic_refusal({"registry_basis": "actionable-unvalued"})


# ── totals: HLA must add exactly nothing ─────────────────────────────────

def test_adding_hla_carriers_changes_no_total(mixed_pair):
    base, with_hla = mixed_pair
    for block in ("payer_impact", "clinic_dashboard"):
        for k in ("total_cost", "total_benefit", "total_qalys", "n_findings"):
            assert with_hla[block][k] == base[block][k], (block, k)
    declined = {e["finding"] for e in
                with_hla["payer_impact"]["correction"]["excluded_not_valued"]}
    assert {he.HLA_ECONOMICS[a]["finding"] for a in ALLELES} <= declined
    assert (he.analyze_personal_economics(with_hla)["total_net"]
            == he.analyze_personal_economics(base)["total_net"])


def test_the_value_of_information_path_still_refuses_them(hla_only):
    from econ.value_of_information import analyze_value_of_information
    voi = analyze_value_of_information(economics_result=hla_only,
                                       person={"sex": "male", "age": 50},
                                       input_type="wgs", seed=1)
    assert voi["n_findings"] == 0
    refused = {u["finding"] for u in voi["unvalued_findings"]}
    assert {he.HLA_ECONOMICS[a]["finding"] for a in ALLELES} <= refused


def test_the_personal_ledger_keeps_the_action_and_the_reason(hla_only):
    pe = he.analyze_personal_economics(hla_only)
    assert pe["total_net"] == 0 and pe["items"] == []
    by_gene = {n["gene"]: n for n in pe["not_monetized"]}
    for a in ALLELES:
        n = by_gene[a]
        assert n["decision"] == he.HLA_ECONOMICS[a]["clinical_benefit"]
        assert "not a figure of zero" in n["reason"]
        assert n["indicative_cost"] is None


def test_cohort_summaries_do_not_state_a_zero_they_never_computed(hla_only):
    for block in ("clinic_dashboard", "payer_impact"):
        s = hla_only[block]["summary"]
        assert "not valued" in s and "$0" not in s, s
        assert "3 declined a value" in s


# ── what the reader sees ─────────────────────────────────────────────────

def test_the_html_shows_the_state_and_no_figure(hla_only):
    from report.renderers import build_economics_html
    t = _text(build_economics_html(hla_only))
    assert "$" not in t.replace("per $ spent", "")
    assert "None" not in t
    assert t.count("ACTIONABLE BUT UNVALUED") == 3
    assert "Top high-confidence" not in t
    # The cohort panels are a payer's view; where they render, they say
    # "not valued" and list the declined findings.
    from core.privacy_mode import ExecutionMode, active_mode, set_active_mode
    prev = active_mode()
    set_active_mode(ExecutionMode.SYNTHETIC_TEST)
    try:
        t = _text(build_economics_html(hla_only))
    finally:
        set_active_mode(prev)
    i = t.index("Cohort Projection")
    assert "not valued" in t[i:i + 60]
    for a in ALLELES:
        assert he.HLA_ECONOMICS[a]["finding"] in t[i:]


def test_the_top_list_ranks_only_rows_that_carry_a_value(mixed_pair):
    """Only bookable rows are ranked. CYP2C19 carries a value and is not
    bookable, so there is no list -- and an HLA row can never be in one."""
    from report.renderers import build_economics_html
    with_hla = mixed_pair[1]
    for r in with_hla["findings_with_economics"]:
        assert not r.get("result_bookable"), r["gene"]
    assert "Top high-confidence" not in _text(build_economics_html(with_hla))
    rows = [dict(r, result_bookable=True)
            for r in with_hla["findings_with_economics"]]
    booked = {**with_hla, "findings_with_economics": rows,
              "high_confidence": [r for r in rows
                                  if r.get("confidence") == "high"]}
    t = _text(build_economics_html(booked))
    top = t[t.index("Top high-confidence"):]
    top = top[:top.index("What each figure rests on")]
    assert "CYP2C19" in top
    assert not any(a in top for a in ALLELES)


def test_the_disposition_badge_reads_the_stored_lowercase_status():
    from report.renderers import _econ_disposition_cell
    assert "econ-disp-priced" in _econ_disposition_cell(
        {"econ_status": EconStatus.ECON_MODELED.value})
    cell = _econ_disposition_cell(
        {"econ_status": EconStatus.ECON_MISSING_PARAMETER.value,
         "valuation_state": "actionable_but_unvalued"})
    assert "ACTIONABLE BUT UNVALUED" in cell
    assert ">missing parameter<" in cell


def test_the_qualified_surface_types_the_gap(hla_only):
    from report.payload import build_report_payload
    pe = he.analyze_personal_economics(hla_only)
    p = build_report_payload(hla_only, {}, pe, {})
    rows = [r for r in p.qualified_economics["results"]
            if str(r.get("benefit_id", "")).startswith("benefit:hla:")]
    assert len(rows) == 2 * len(ALLELES)
    assert {r["quantity"] for r in rows} == {"EXPECTED_COST_OFFSET",
                                             "NPV_BENEFIT_MINUS_SPEND"}
    for r in rows:
        assert r["value"] is None
        assert not r["bookable"] and not r["headline_eligible"]
        assert "not a figure of zero" in r["reasons"][0]
    assert p.qualified_economics["n_headline_eligible"] == 0
