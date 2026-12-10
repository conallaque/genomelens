# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""GOLDEN-PRODUCER tests (audit round 3, 2026-09-26): the real producers'
rows, on synthetic phenotypes, fed to modeled_total.build, with POSITIVE
assertions. Every earlier gate test asserted that something does NOT fire,
so none could catch over-blocking; these assert what MUST fire."""
from __future__ import annotations

import pytest

import econ.health_economics as he
from econ import modeled_total as MT
from econ.value_of_information import _collect

PGX = {"CYP2D6": {"phenotype": "Poor Metabolizer", "confidence": "high"},
       "CYP2C19": {"phenotype": "Intermediate Metabolizer", "confidence": "high"},
       "CYP3A5": {"phenotype": "Poor Metabolizer", "confidence": "high"},
       "CYP2C9": {"phenotype": "Intermediate Metabolizer", "confidence": "high"},
       # warfarin is priced only with CYP2C9 AND VKORC1 called (2026-09-26)
       "VKORC1": {"phenotype": "High Warfarin Sensitivity", "confidence": "high"}}
HLA = {"carrier_alleles": ["HLA-B*58:01", "HLA-B*15:02"]}


@pytest.fixture(scope="module")
def fwe():
    res = he.analyze_health_economics({"pgx_summary": PGX}, None, hla_result=HLA)
    return res["findings_with_economics"]


def _build(fwe, dr=(), **kw):
    return MT.build(disease_rows=list(dr), fwe_rows=fwe, pgx_table={},
                    evidence_haircut=lambda c: 1.0, wtp=1e5, test_cost=599.0,
                    alt_wtp=None, **kw)


def test_the_real_producers_rows_fire_their_decisions(fwe, monkeypatch):
    # generic machinery, exercised on a decision the applicability table now
    # moves to the testing-strategy ledger; the table is off here and pinned in
    # tests/unit/test_closure_2026_09_28.py (closure pass 2026-09-28)
    monkeypatch.setattr(MT, "PERSON_APPLICABILITY", {})
    out = _build(fwe, sex="male", age=55,
                 planned_drugs=["allopurinol", "carbamazepine", "clopidogrel"],
                 pgx_called=sorted(PGX))
    k = {d["decision"]: d for d in out["decisions"]}
    # HLA rows arrive "actionable-unvalued": a soft refusal of the generic
    # estimate, which the decision replaces
    # a planned start is modeled until its indication is stated (round 5) -- EXCEPT allopurinol since 2026-11-25: its decision is stratum-blind (it prices every carrier from the
    # lowest published stratum), so an HLA-B*58:01 carrier books nothing from it (the NUDT15 rule), and the exclusion list says why (tests/unit/test_allopurinol_books_nothing.py)
    assert "allopurinol" not in k
    assert k["carbamazepine_b1502"]["nmb"] > 0
    # CYP2D6 / CYP3A5 arrive "cea-refuted": decisions still price them
    # the antidepressant strategy is priced by its selected model (one of two
    # models of one strategy since 2026-09-28)
    assert any(d.get("decision_key") == "antidepressant_selection" for d in k.values())
    assert k["opioid_analgesia"]["status"] == MT.STATUS_NULL
    # a CYP3A5 POOR metabolizer is a non-expressor: CPIC's standard dose, so
    # no tacrolimus decision starts (audit 2026-09-27)
    assert "tacrolimus" not in k
    assert k["clopidogrel"]["nmb"] > 0          # an intermediate metabolizer
    assert "warfarin" in k


def test_a_cea_refuted_curated_row_is_never_priced_beside_its_decision(fwe):
    out = _build(fwe, sex="male", age=55)
    assert not any(p.get("gene") in ("CYP2D6", "CYP3A5")
                   for p in out["drug_response"])


def test_the_clinvar_path_prices_cardiac_genes_without_a_condition_name():
    cvr = {"available": True, "buckets": {"actionable": [
        {"gene": "KCNQ1", "condition": "Long QT syndrome 1", "category": "cardiac",
         "clinical_significance": "Pathogenic"},
        {"gene": "MYBPC3", "condition": "Hypertrophic cardiomyopathy",
         "category": "cardiac", "clinical_significance": "Pathogenic"}]}}
    rows = _collect({}, cvr, None)
    out = MT.build(disease_rows=rows, fwe_rows=[], pgx_table={},
                   evidence_haircut=lambda c: 1.0, wtp=1e5, test_cost=599.0,
                   alt_wtp=None, sex="male", age=45)
    # context-conditional since 2026-09-26 (family-ascertained penetrance)
    k = {d["decision"] for d in out["conditional"]}
    assert {"carrier_lqt_b45", "carrier_hcm_b45"} <= k


@pytest.mark.parametrize("cv", [c for c in MT.CARRIER_VALUES if len(c.rows) > 1],
                         ids=lambda c: c.key)
def test_within_one_source_the_value_never_rises_with_age(cv):
    """Audit round 3: the value of identifying a carrier falls with the age
    at identification; a source's rows must say so."""
    vals = [MT._carrier_value(cv, r, 1e5)[0] for r in sorted(cv.rows)]
    if cv.rises_with_age:
        # a model built per carrier identified, not a source's rows: the rule
        # does not hold and the row says why (the Lynch lifetime model)
        assert len(cv.rises_with_age) > 40 and not cv.source_ages
        return
    if all(v <= 0 for v in vals):
        # A strategy that costs more than it is worth at every age (PALB2 MRI
        # surveillance) loses less the later it starts: fewer years of
        # screening. The rule is about a benefit, so it binds on magnitude.
        assert all(a <= b + 1e-6 for a, b in zip(vals[1:], vals[2:])), vals
        return
    assert all(a >= b - 1e-6 for a, b in zip(vals, vals[1:])), vals


def test_a_shared_gene_is_valued_only_for_the_condition_clinvar_names():
    def rows(cond):
        cvr = {"available": True, "buckets": {"actionable": [
            {"gene": "SCN5A", "condition": cond, "category": "cardiac",
             "clinical_significance": "Pathogenic"}]}}
        return _collect({}, cvr, None)
    def k(cond):
        out = MT.build(disease_rows=rows(cond), fwe_rows=[], pgx_table={},
                       evidence_haircut=lambda c: 1.0, wtp=1e5, test_cost=599.0,
                       alt_wtp=None, sex="male", age=45)
        return ({d["decision"] for d in out["decisions"]}
                | {c["decision"] for c in out["conditional"]})
    assert "carrier_lqt_b45" in k("Long QT syndrome 3")
    assert "carrier_lqt_b45" not in k("Brugada syndrome 1")
