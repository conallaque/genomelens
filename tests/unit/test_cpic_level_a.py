# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The CPIC level A gene-drug pairs, and what the engine does with each (route 05, lane B, B17, 2026-11-24).

`data/cpic_cc0/level_a_pairs.json` is CPIC's own table (CC0, built by `scripts/build_cpic_level_a_pairs.py`); `econ/pathways/pgx/cpic_level_a.py` labels each of its 96 pairs by what the engine's registries hold.
These tests hold the file's integrity, the labels for the genes the engine knows, that no pair earns primary credit, and that the written coverage document is the module's own output.
"""
from __future__ import annotations

import json
import re
from pathlib import Path

import pytest

from econ.pathways.pgx import cpic_level_a as C

ROOT = Path(__file__).resolve().parents[2]
BY = {(p.gene, p.drug): p for p in C.pairs()}


def label(gene, drug):
    return C.label(BY[(gene, drug)])


def test_the_table_is_cpics_own_and_says_where_and_when_it_came_from():
    prov = C.provenance()
    assert prov["n_pairs"] == len(C.pairs()) == 96 and prov["date_accessed"] == "2026-11-24"
    assert prov["license"].startswith("CC0 1.0 Universal") and prov["source"].startswith("https://api.cpicpgx.org/v1/pair_view")
    assert re.fullmatch(r"[0-9a-f]{64}", prov["raw_sha256"]["pair_view_level_a.json"]) and "accessed 2026-11-24" in prov["attribution"]
    assert all(p.cpic_level == "A" for p in C.pairs())
    assert len(BY) == len(C.pairs())                                         # no pair twice


def test_the_builder_reproduces_the_file_from_a_response():
    import importlib.util
    spec = importlib.util.spec_from_file_location("build_cpic_level_a_pairs", ROOT / "scripts" / "build_cpic_level_a_pairs.py")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    doc = json.loads(C.DATA.read_text(encoding="utf-8"))
    raw = json.dumps([{"genesymbol": p["gene"], "drugname": p["drug"], "cpiclevel": "A", "clinpgxlevel": p["clinpgx_level"], "pgxtesting": p["pgx_testing"], "guidelinename": p["guideline"],
                       "guidelineurl": p["guideline_url"], "pmids": p["pmids"], "provisional": p["provisional"], "usedforrecommendation": p["used_for_recommendation"]}
                      for p in doc["pairs"]]).encode()
    rebuilt = mod.build(raw, "2026-11-24")
    assert rebuilt["pairs"] == doc["pairs"] and rebuilt["n_pairs"] == 96
    with pytest.raises(SystemExit):
        mod.build(json.dumps([{"cpiclevel": "B"}]).encode(), "2026-11-24")


def test_the_pairs_the_engine_declares_a_decision_for():
    want = {("CYP2C19", "clopidogrel"): "clopidogrel", ("CYP2C9", "warfarin"): "warfarin_dosing", ("VKORC1", "warfarin"): "warfarin_dosing", ("CYP3A5", "tacrolimus"): "tacrolimus_dosing",
            ("SLCO1B1", "simvastatin"): "simvastatin_myopathy_avoidance", ("UGT1A1", "irinotecan"): "irinotecan_dosing", ("HLA-B", "abacavir"): "abacavir",
            ("DPYD", "fluorouracil"): "fluoropyrimidines_5_fluorouracil_capecitabine", ("DPYD", "capecitabine"): "fluoropyrimidines_5_fluorouracil_capecitabine",
            ("TPMT", "azathioprine"): "thiopurines_azathioprine_6_mercaptopurine", ("NUDT15", "mercaptopurine"): "thiopurines_azathioprine_6_mercaptopurine",
            ("CYP2D6", "codeine"): "codeine_tramadol_analgesia", ("CYP2D6", "tramadol"): "codeine_tramadol_analgesia",
            ("CYP2D6", "amitriptyline"): "tricyclic_dosing", ("CYP2D6", "nortriptyline"): "tricyclic_dosing"}
    for (gene, drug), decision in want.items():
        r = label(gene, drug)
        assert r["engine_state"] == C.DECLARED and r["decision"] == f"benefit:pgx:{decision}", (gene, drug)


def test_the_hla_pairs_are_findings_rows_not_decisions_and_oxcarbazepine_is_not_named():
    """Allopurinol left this list in phase 3 (see below): it is the one HLA pair with a decision identity."""
    for gene, drug in (("HLA-A", "carbamazepine"), ("HLA-B", "carbamazepine"), ("HLA-B", "phenytoin"), ("HLA-B", "fosphenytoin")):
        assert label(gene, drug)["engine_state"] == C.FINDINGS_ROW and label(gene, drug)["decision"] == "", (gene, drug)
    assert label("HLA-B", "oxcarbazepine")["engine_state"] == C.NOT_DECLARED


def test_hla_b5801_with_allopurinol_has_a_decision_identity_and_still_no_primary_credit():
    """The booking layer now sees the stratified, priced HLA row (lane B, phase 3): the decision is declared with its causal pair, and its comparator arms stay unpromotable."""
    r = label("HLA-B", "allopurinol")
    assert r["engine_state"] == C.DECLARED and r["decision"] == "benefit:pgx:allopurinol" and r["primary_credit"] is False


def test_a_second_drug_of_a_declared_gene_is_not_given_the_first_drugs_decision():
    """The point of the split and of B2's keying: only the declared drugs resolve."""
    for gene, drug in (("CYP2D6", "tamoxifen"), ("CYP2D6", "ondansetron"), ("CYP2D6", "paroxetine"), ("CYP2D6", "atomoxetine"), ("CYP2C19", "voriconazole"), ("CYP2C19", "amitriptyline"),
                       ("CYP2C9", "phenytoin"), ("CYP2C9", "celecoxib"), ("SLCO1B1", "atorvastatin"), ("TPMT", "thioguanine"), ("UGT1A1", "atazanavir"), ("CYP4F2", "warfarin")):
        assert label(gene, drug)["engine_state"] == C.NOT_DECLARED and label(gene, drug)["decision"] == "", (gene, drug)


def test_the_coverage_counts_add_up_and_say_how_much_the_engine_does_not_model():
    c = C.coverage()
    assert c["n_pairs"] == 96 and sum(c["by_state"].values()) == 96
    assert c["by_state"] == {C.DECLARED: 18, C.FINDINGS_ROW: 4, C.NOT_DECLARED: 74}      # HLA-B*58:01 with allopurinol moved from the second to the first (phase 3)


def test_no_pair_has_primary_credit_because_no_comparator_may_promote():
    assert C.coverage()["primary_credit"] == 0
    assert not any(C.primary_credit_allowed(p) for p in C.pairs())


def test_primary_credit_would_follow_an_admissible_arm_and_only_a_declared_decision(monkeypatch):
    """The gate is live, not a constant: an arm for the decision's pathway that passes `may_promote` would open it, and an undeclared pair stays closed."""
    from econ.audit import comparator_admissibility as CA
    pair = BY[("CYP2D6", "codeine")]
    monkeypatch.setitem(CA.CHECKS, "synthetic_arm", CA.AdmissibilityCheck("synthetic_arm", "codeine_tramadol_analgesia", mismatches=(), is_null=False, sign_flips_by_perspective=False,
                                                                           rebasing_validated=True, note="a made-up direct match"))
    assert C.primary_credit_allowed(pair) is True
    assert C.primary_credit_allowed(BY[("CYP2D6", "tamoxifen")]) is False
    assert C.primary_credit_allowed(BY[("CYP2D6", "nortriptyline")]) is False       # a different decision of the same gene


def test_the_evidence_label_is_cpics_own_and_does_not_upgrade_a_weak_pair():
    assert "CPIC level A" in label("CYP2C19", "clopidogrel")["evidence"] and "testing: actionable pgx" in label("CYP2C19", "clopidogrel")["evidence"]
    assert "PMID 21716271, 23698643, 35034351" in label("CYP2C19", "clopidogrel")["evidence"]
    weak = label("G6PD", "dapsone")["evidence"]
    assert "ClinPGx level 4 (the weakest annotation)" in weak and "CPIC level A" in weak
    assert "ClinPGx level 3" in label("G6PD", "nitrofurantoin")["evidence"]
    assert "(provisional)" in " ".join(label(p.gene, p.drug)["evidence"] for p in C.pairs() if p.provisional)
    assert "no guideline listed in CPIC's table (no PMID listed)" in label("UGT1A1", "irinotecan")["evidence"]


def test_the_written_coverage_document_is_the_modules_own_output():
    doc = (ROOT / "docs" / "CPIC_LEVEL_A_COVERAGE.md").read_text(encoding="utf-8")
    assert doc == C.markdown(), "run `python -m tools.dev.cpic_level_a_doc` and commit the result"
    assert "| 18 |" in doc and "| 74 |" in doc and doc.count("\n| ") > 96
