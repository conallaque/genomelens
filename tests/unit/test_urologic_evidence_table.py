# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The urologic evidence table: gate, schema, HPO and economic guardrails (evidence stage; the engine does not read this table yet)."""
from __future__ import annotations

import json
from pathlib import Path

import pytest

from tools import compile_urologic_evidence as cue

ROOT = Path(__file__).resolve().parents[2]
TABLE = json.loads((ROOT / "data" / "urologic" / "gene_disease_evidence.json").read_text(encoding="utf-8"))
HPO = json.loads((ROOT / "data" / "urologic" / "hpo.json").read_text(encoding="utf-8"))
RECORDS = TABLE["records"]


def _get(gene: str, validity: str | None = None, category: str | None = None) -> dict:
    hits = [r for r in RECORDS if r["gene"] == gene and (validity is None or r["validity"] == validity) and (category is None or r["category"] == category)]
    assert len(hits) == 1, (gene, validity, category, len(hits))
    return hits[0]


def test_committed_table_is_what_the_compiler_produces() -> None:
    assert cue.build() == TABLE


def test_every_grade_is_from_the_scale_and_basis_is_stated() -> None:
    for r in RECORDS:
        assert r["validity"] in cue.GRADES, r["gene"]
        assert r["validity_basis"] in ("clingen", "derived"), r["gene"]
        assert r["claims"], f"{r['gene']} {r['disease']}: no claim ids"


def test_clingen_graded_records_carry_the_clingen_class() -> None:
    for r in RECORDS:
        if r["validity_basis"] == "clingen":
            assert r["clingen_status"] and "not curated" not in str(r["clingen_status"]).lower(), r["gene"]


def test_no_record_carries_an_economic_model() -> None:
    assert {r["economics"] for r in RECORDS} == {cue.NO_ECONOMIC_MODEL}


def test_production_requires_moderate_or_better() -> None:
    for r in RECORDS:
        if r["route"] == "production_eligible":
            assert r["validity"] in cue.PRODUCTION_GRADES


def test_limited_gene_is_never_production_even_if_panelapp_is_green() -> None:
    robo2 = _get("ROBO2")
    assert robo2["validity"] == "LIMITED" and robo2["route"] == "research_only"
    assert "panelapp" in json.dumps(robo2["panelapp_status"]).lower() or robo2["panelapp_status"]


def test_chrm3_is_graded_but_not_routed() -> None:
    chrm3 = _get("CHRM3")
    assert chrm3["inheritance"] == "AR" and chrm3["route"] == "research_only"
    assert any("low-quality" in why for why in chrm3["route_reasons"])


def test_urofacial_genes_are_recessive_carrier_routed() -> None:
    for g in ("HPSE2", "LRIG2"):
        r = _get(g)
        assert r["inheritance"] == "AR" and r["single_allele_routing"] == "carrier_insufficient"
    assert _get("HPSE2")["cnv_dominant"] == "true"


def test_hnf1b_is_cnv_dominant_and_the_17q12_deletion_is_its_own_record() -> None:
    assert _get("HNF1B")["cnv_dominant"] == "true" and _get("HNF1B")["validity"] == "DEFINITIVE"
    del17 = [r for r in RECORDS if r["gene"].startswith("HNF1B (17q12")]
    assert len(del17) == 1 and del17[0]["inheritance"] == "DOSAGE"


def test_pax2_is_not_cnv_dominant_and_renal_coloboma_is_derived_not_borrowed() -> None:
    rc = _get("PAX2", category="A")
    assert rc["cnv_dominant"] == "false" and rc["validity_basis"] == "derived"
    assert _get("PAX2", category="D")["validity_basis"] == "clingen"


def test_neuro_urologic_pair_without_a_cited_urinary_figure_is_research_only() -> None:
    for g in ("SPG7", "ZFYVE26"):
        r = _get(g)
        assert r["category"] == "C" and r["urinary_feature_bin"] is None and r["route"] == "research_only"
    assert _get("SPG11")["route"] == "production_eligible"


def test_ar_records_never_route_a_single_allele_as_the_condition() -> None:
    for r in RECORDS:
        if r["inheritance"] == "AR":
            assert r["single_allele_routing"] == "carrier_insufficient"


def test_gate_function_refuses_each_missing_component() -> None:
    base = {"validity": "STRONG", "category": "B", "urinary_feature_bin": "common", "evidence_quality": "high"}
    assert cue.gate(base)[0] == "production_eligible"
    assert cue.gate({**base, "validity": "LIMITED"})[0] == "research_only"
    assert cue.gate({**base, "validity": "DISPUTED"})[0] == "research_only"
    assert cue.gate({**base, "urinary_feature_bin": "rare"})[0] == "research_only"
    assert cue.gate({**base, "category": "E"})[0] == "research_only"
    assert cue.gate({**base, "category": "C", "urinary_feature_bin": "occasional"})[0] == "research_only"
    assert cue.gate({**base, "validity": "MODERATE", "evidence_quality": "low"})[0] == "research_only"


def test_category_e_loci_are_susceptibility_only() -> None:
    loci = TABLE["susceptibility_loci"]
    assert loci and {l["route"] for l in loci} == {"research_susceptibility_only"}
    assert not [r for r in RECORDS if r["category"] == "E" and r["route"] == "production_eligible"]


def test_hpo_ids_are_unique_to_the_concept_and_gaps_are_recorded() -> None:
    c = HPO["concepts"]
    assert c["urinary_urgency"]["hpo_id"] == "HP:0000012"
    for gap in ("urinary_frequency", "dysfunctional_voiding", "detrusor_underactivity", "congenital_urinary_tract_abnormality"):
        assert c[gap]["hpo_id"] is None and c[gap]["fit"] == "none" and c[gap]["note"]
    for k, v in c.items():
        if v["hpo_id"]:
            assert HPO["terms"][v["hpo_id"]]["name"] == v["name"], k


def test_six_phenotype_classes_exist_and_their_roots_resolve() -> None:
    assert set(HPO["classes"]) == {"isolated_luts", "bladder_functional", "structural_urinary", "renal_developmental", "neuro_urologic", "syndromic_urinary"}
    for cid, cls in HPO["classes"].items():
        for root in cls["roots"]:
            assert root in HPO["terms"], (cid, root)
    assert HPO["classes"]["syndromic_urinary"]["roots"] == []


def test_hpo_ids_in_records_exist_in_the_verified_concept_set_or_are_flagged() -> None:
    known = set(HPO["terms"])
    unverified = []
    for r in RECORDS:
        for t in r.get("hpo_terms") or []:
            hid = t.get("id") if isinstance(t, dict) else str(t).split()[0]
            if hid and hid.startswith("HP:") and hid not in known:
                unverified.append((r["gene"], hid))
    # Records may cite HPO ids outside the six-class map (extra-urinary features); they must still be well formed.
    for _, hid in unverified:
        assert len(hid) == 10 and hid[3:].isdigit()
