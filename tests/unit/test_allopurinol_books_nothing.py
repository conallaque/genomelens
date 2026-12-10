# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The modeled total's allopurinol decision books nothing while it is stratum-blind (lane B, phase 3; the coordinator's ruling on the project's delegation, 2026-11-24: B13's question 2).

THE GAP. B13 values an HLA-B*58:01 carrier inside the person's own published ancestry stratum (Jutkowitz 2017 is stratified by ancestry at source) and credits that row to no total, because the stratum
is not always observed. Separately, the modeled total's allopurinol decision priced EVERY carrier from the lowest stratum (White and Hispanic: "ancestry is not modeled"), $28.73 additive in the reference
scenario: a figure not measured for a carrier of any other ancestry, in the headline, while the stratified figure stayed out of it. The ruling: while the decision is stratum-blind it books nothing, the
rule the engine already applies to a NUDT15 carrier on a TPMT-only trial ("an effect no one measured books nothing"). It is an exclusion with its reason, not a zero. SYNTHETIC inputs only.
"""
from __future__ import annotations

import pytest

import econ.health_economics as he
from econ import modeled_total as MT

KEY = ("allopurinol", "HLA-B*58:01")
HLA = {"carrier_alleles": ["HLA-B*58:01", "HLA-B*15:02"]}
PGX = {"CYP2C19": {"phenotype": "Intermediate Metabolizer", "confidence": "high"}}


@pytest.fixture(scope="module")
def fwe():
    return he.analyze_health_economics({"pgx_summary": PGX}, None, hla_result=HLA)["findings_with_economics"]


def build(fwe, **kw):
    return MT.build(disease_rows=[], fwe_rows=fwe, pgx_table={}, evidence_haircut=lambda c: 1.0, wtp=1e5, test_cost=599.0, alt_wtp=None, sex="male", age=55,
                    planned_drugs=["allopurinol", "carbamazepine", "clopidogrel"], pgx_called=sorted(PGX), **kw)


def test_the_rule_is_declared_with_its_reason():
    assert KEY in MT.NOT_ESTABLISHED_FOR_GENE
    why = MT.NOT_ESTABLISHED_FOR_GENE[KEY]
    for words in ("stratified by ancestry at source", "27916277", "lowest stratum", "is not added to this total"):
        assert words in why, words


def test_an_hla_b5801_carrier_books_nothing_from_the_allopurinol_decision(fwe):
    out = build(fwe)
    assert "allopurinol" not in {d["decision"] for d in out["decisions"]}
    assert not [d for d in out["conditional"] if str(d.get("decision")).startswith("allopurinol")]


def test_the_finding_is_listed_as_actionable_and_unquantified_with_the_reason_not_as_a_zero(fwe):
    out = build(fwe)
    rows = [e for e in out["excluded"] if "HLA-B*58:01" in (e.get("genes") or ())]
    assert rows, "the carrier is stated somewhere"
    assert all(e["method"] == "ACTIONABLE_FINDING_NO_ECONOMIC_ANCHOR" for e in rows)
    assert all("stratified by ancestry at source" in e["reason"] for e in rows)
    assert not [d for d in out["decisions"] if d.get("nmb") == 0.0 and "allopurinol" in str(d.get("decision"))], "no zero is booked in its place"


def test_the_removal_is_the_only_change_the_other_decisions_and_their_figures_are_untouched(fwe, monkeypatch):
    after = build(fwe)
    monkeypatch.delitem(MT.NOT_ESTABLISHED_FOR_GENE, KEY)
    before = build(fwe)
    b = {d["decision"]: d for d in before["decisions"]}
    a = {d["decision"]: d for d in after["decisions"]}
    assert "allopurinol" in b and b["allopurinol"]["nmb"] > 0, "the premise: without the rule the decision books"
    assert set(b) - set(a) == {"allopurinol"}
    for k in a:
        assert a[k]["nmb"] == b[k]["nmb"], k
    assert before["evidence_supported_value"] is not None


def test_the_other_hla_decisions_and_other_genes_still_book(fwe):
    out = build(fwe)
    keys = {d["decision"] for d in out["decisions"]}
    assert "carbamazepine_b1502" in keys and "clopidogrel" in keys


def test_the_decision_model_itself_is_kept_so_its_ranges_and_context_are_still_audited():
    assert "allopurinol" in MT.DECISIONS and MT.DECISIONS["allopurinol"].label.startswith("HLA-B*58:01-guided")
