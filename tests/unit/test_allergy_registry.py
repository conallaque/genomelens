# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The SHIPPED allergy registry (data/allergy/registry.json) and its gene-screen conditions, held to the rules the engine assumes.

The engine tests (test_allergy_genetics.py) use stub registries; these read the real one, so a curation slip (a reversed allele, a HLA allele read
from a tag SNP, a tier 4 entry that could fire) fails here rather than in a report.
"""
from __future__ import annotations

import json
import pathlib

import pytest

from risk import allergy_genetics as A
from tools import build_allergy_registry as B

ROOT = pathlib.Path(__file__).resolve().parents[2]
FIX = ROOT / "tests" / "fixtures" / "synthetic" / "allergy_wgs"


@pytest.fixture(scope="module")
def reg():
    return A.load_registry()


def _entry(reg, eid):
    return next(e for e in reg["entries"] if e["entry_id"] == eid)


def test_the_shipped_registry_is_valid(reg):
    assert A.validate_registry(reg) == []
    assert len(reg["entries"]) >= 90


def test_every_read_allele_matches_the_grch38_coordinate_registry(reg):
    assert A.check_against_coordinates(reg) == []


def test_the_registry_files_are_built_from_the_research_entries_and_curation():
    assert B.main(["--check"]) == 0, "run python3 -m tools.build_allergy_registry"


@pytest.mark.parametrize("eid,rsid,allele", [
    ("il13_kif3a_5q31_atopic_dermatitis", "rs20541", "A"),        # IL13 R130Q: the Gln allele is the GRCh38 reference and the risk allele
    ("il13_kif3a_5q31_atopic_dermatitis", "rs2897442", "C"),
    ("il13_kif3a_5q31_atopic_dermatitis", "rs12188917", "C"),
    ("tslp_5q22_asthma_allergic_disease", "rs1438673", "C"),
    ("clec16a_dexi_16p13_atopic_dermatitis", "rs2041733", "T"),   # paper effect allele C with OR 0.92, so the risk allele is T
    ("cyp2c9_phenytoin_scar_susceptibility", "rs1057910", "C"),   # CYP2C9*3, plus strand
    ("f12_hereditary_angioedema_normal_c1inh", "rs118204456", "T"),  # c.983C>A on the minus-strand F12 gene = plus T
])
def test_pinned_effect_alleles(reg, eid, rsid, allele):
    """Hand-checked against the quoted primary source and the strand of the gene. A change here is an allele reversal until shown otherwise."""
    got = [v["effect_allele"] for v in _entry(reg, eid)["variants"] if v["rsid"] == rsid]
    assert allele in got, (eid, rsid, got)


def test_no_hla_allele_is_read_from_a_snp(reg):
    """The brief: no high-resolution HLA inference from SNP genotypes. A drug HLA entry is answered only by typing, and its tag SNPs stay unread."""
    tags = {"rs2395029", "rs10484555", "rs144012689", "rs17179220", "rs1061235", "rs9263726"}
    read = {v["rsid"] for e in reg["entries"] if e["assessment"]["kind"] == A.KIND_SNV for v in e["variants"]}
    assert not (tags & read)
    for e in reg["entries"]:
        if e["category"] == "drug_hypersensitivity" and any(str(v.get("label", "")).startswith("HLA-") for v in e["variants"]):
            assert e["assessment"]["kind"] == A.KIND_HLA, e["entry_id"]


def test_a_hla_entry_cannot_be_answered_from_a_vcf(reg):
    out = A.analyze_allergy_genetics(None, registry=reg)
    for x in out["entries"]:
        if x["kind"] == A.KIND_HLA:
            assert x["state"] == A.STATE_NOT_ASSESSABLE, x["entry_id"]


def test_hereditary_alpha_tryptasemia_needs_a_validated_copy_number(reg):
    e = _entry(reg, "tpsab1_hereditary_alpha_tryptasemia")
    assert e["assessment"]["kind"] == A.KIND_CNV and not e["variants"]
    out = {x["entry_id"]: x for x in A.analyze_allergy_genetics(None, registry=reg)["entries"]}
    assert out["tpsab1_hereditary_alpha_tryptasemia"]["state"] == A.STATE_NOT_ASSESSABLE
    unvalidated = {"TPSAB1": {"copies": 4, "method": "WGS read depth", "validated": False}}
    out = {x["entry_id"]: x for x in A.analyze_allergy_genetics(None, registry=reg, copy_number=unvalidated)["entries"]}
    assert out["tpsab1_hereditary_alpha_tryptasemia"]["state"] == A.STATE_NOT_ASSESSABLE
    ok = {"TPSAB1": {"copies": 3, "method": "ddPCR", "validated": True}}
    out = {x["entry_id"]: x for x in A.analyze_allergy_genetics(None, registry=reg, copy_number=ok)["entries"]}
    assert out["tpsab1_hereditary_alpha_tryptasemia"]["state"] == A.STATE_DETECTED


def test_tier_4_and_somatic_entries_never_read_a_variant(reg):
    for e in reg["entries"]:
        if e["tier"] == 4:
            assert e["assessment"]["kind"] == A.KIND_NONE and not e["variants"], e["entry_id"]
    kit = _entry(reg, "kit_d816v_somatic_systemic_mastocytosis")
    assert kit["tier"] == 4 and kit.get("documented_variants")


def test_every_unread_variant_says_why(reg):
    for e in reg["entries"]:
        for v in e.get("documented_variants") or []:
            assert v.get("not_read_because"), (e["entry_id"], v.get("label"))


def test_common_gwas_alleles_never_become_findings(reg):
    """Most people carry them: an odds ratio near 1.1 per copy is an association, not a finding about one person."""
    common = [e for e in reg["entries"] if e["assessment"].get("common_variant")]
    assert len(common) >= 20
    assert all(e["evidence_quality"] in ("replicated_gwas", "single_gwas") for e in common)
    assert not _entry(reg, "cyp2c9_phenytoin_scar_susceptibility")["assessment"].get("common_variant")


def test_gene_screen_conditions_match_the_registry_and_the_gene_models(reg):
    conds = json.loads(A.GENE_CONDITIONS_PATH.read_text())["conditions"]
    want = {e["assessment"]["condition_id"] for e in reg["entries"] if e["assessment"]["kind"] == A.KIND_GENE}
    assert want == set(conds)
    genes = json.loads((ROOT / "data" / "gene_detection" / "transcripts.json").read_text())["genes"]
    for cid, c in conds.items():
        assert c["section"] == "allergy" and c["rules_only"]
        for g in c["genes"]:
            assert g in genes, (cid, g, "run python3 -m tools.build_gene_detection_data")
        for r in c["genotype_rules"]:
            assert all(q.get("trait_any") or q.get("hgvs_c") or q.get("hgvs_p") for q in r["requires"]), (
                cid, r["id"], "every rule must be limited to the condition's ClinVar traits or to a published named variant")
        if c["inheritance"] == "autosomal recessive":
            assert any(r["state"] == "carrier" and not r["counts_as_detected"] for r in c["genotype_rules"]), cid


def test_drug_entries_carry_their_economics_status(reg):
    for e in reg["entries"]:
        if e["category"] == "drug_hypersensitivity" and e["tier"] in (1, 2):
            assert e.get("heor", {}).get("status") in ("priced_elsewhere", "external_cea_only", "not_modelled"), e["entry_id"]
    out = {x["entry_id"]: x for x in A.analyze_allergy_genetics(None, registry=reg)["entries"]}
    for eid in ("hla_b_5701_abacavir", "hla_b_5801_allopurinol", "hla_a_3101_carbamazepine", "hla_b_1502_carbamazepine"):
        recs = out[eid]["heor"]["external_cea"]
        assert recs and all("error" not in r and r["pmid"] for r in recs), eid


def test_no_registry_text_is_reassuring_or_suggests_an_unsupervised_exposure(reg):
    for e in reg["entries"]:
        text = json.dumps({k: e.get(k) for k in ("condition", "clinical_validity", "clinical_actionability", "confirmatory_testing", "limitations",
                                                 "follow_up_if_detected", "tier_rationale")})
        assert not A._REASSURING.search(text), e["entry_id"]
        assert not A.unsupervised_advice(text), e["entry_id"]


def test_the_registry_carries_no_local_path(reg):
    assert "/Users/" not in A.REGISTRY_PATH.read_text() and "/Users/" not in A.GENE_CONDITIONS_PATH.read_text()
