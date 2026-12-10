# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The allergy genetics engine: states, tiers, evidence rules and report wording.

SYNTHETIC GENOMES ONLY -- NOT A REAL PERSON. The registry used here is a small stub built in this file; the shipped registry is held to the same validator by
tests/unit/test_allergy_registry.py.
"""
from __future__ import annotations

import copy
import json

import pandas as pd
import pytest

from core import assay as A
from core.rsid_coordinates import lookup
from report.allergy_section import build_allergy_html
from risk import allergy_genetics as G

# rsIDs that exist in the canonical coordinate registry; reference bases are READ from it, never assumed
RS_A, RS_B = "rs4680", "rs762551"
REF_A, REF_B = lookup(RS_A).ref, lookup(RS_B).ref
ALT_A = lookup(RS_A).alt_alleles[0]
ALT_B = next(a for a in lookup(RS_B).alt_alleles if len(a) == 1)


def _src(i="s1", verified=True, **kw):
    return {"id": i, "pmid": "12345678", "doi": None, "guideline": None, "citation": "Author A. A title. A Journal 2020.", "url": None,
            "retrieved": "2026-10-14", "verified": verified, "how_verified": "NCBI E-utilities record matched", **kw}


def _snv(rsid, effect, ref):
    return {"label": rsid, "rsid": rsid, "type": "snv", "assembly": "GRCh38", "effect_allele": effect, "effect_allele_strand": "plus",
            "effect_allele_quote": "the A allele was associated with ...", "reference_base_at_site": ref}


def _entry(eid, kind, tier=2, variants=None, **kw):
    e = {"entry_id": eid, "category": "respiratory_allergy", "condition": f"Condition {eid}", "specific_allergen_or_drug": None, "genes": ["GENE1"],
         "variants": variants if variants is not None else [], "inheritance": "susceptibility_allele", "mechanism": "a sourced mechanism", "tier": tier,
         "tier_rationale": "replicated in several cohorts", "evidence_quality": "replicated_gwas" if tier == 2 else "single_gwas",
         "reproducibility": "replicated", "effect_size": [], "populations": {"studied": ["European"], "limitations": "European only"},
         "clinical_validity": "an association with small individual predictive value", "clinical_actionability": "none from the genotype alone",
         "confirmatory_testing": "specific IgE testing as a clinician judges appropriate", "assay_requirements": {"standard_vcf_sufficient": True, "needs": "none",
                                                                                                                   "blind_spots": ["other variants"]},
         "limitations": ["association only"], "sources": [_src()], "assessment": {"kind": kind}}
    e.update(kw)
    return e


def _registry(*entries):
    return {"schema_version": 1, "registry_version": "test", "entries": list(entries), "_sha256": "x"}


def _frame(rows: dict, assay: str = A.WGS) -> pd.DataFrame:
    df = pd.DataFrame({"genotype": list(rows.values())}, index=list(rows))
    return A.stamp(df, assay)


def _one(reg, df, **kw):
    out = G.analyze_allergy_genetics(df, registry=reg, **kw)
    return {x["entry_id"]: x for x in out["entries"]}, out


# ── the validator ───────────────────────────────────────────────────────────────────────────────────────────────────────

def test_a_well_formed_registry_validates():
    reg = _registry(_entry("snp_one", G.KIND_SNV, variants=[_snv(RS_A, ALT_A, REF_A)]))
    assert G.validate_registry(reg) == []


@pytest.mark.parametrize("mutate,expect", [
    (lambda e: e.update(tier=4), "tier 4"),
    (lambda e: e["variants"][0].update(reference_base_at_site=None), "reference_base_at_site"),
    (lambda e: e["variants"][0].update(effect_allele_quote=""), "effect_allele_quote"),
    (lambda e: e["variants"][0].update(assembly="GRCh37"), "GRCh38"),
    (lambda e: e["variants"][0].update(effect_allele="N"), "effect_allele"),
    (lambda e: e["variants"][0].update(effect_allele_strand="minus"), "strand"),
    (lambda e: e["sources"][0].update(verified=False), "verified source"),
    (lambda e: e["sources"][0].update(retrieved=None), "retrieval date"),
    (lambda e: e["sources"][0].update(pmid=None), "PMID, DOI, guideline or database URL"),
    (lambda e: e.update(clinical_validity="You are not allergic to this."), "reassuring"),
    (lambda e: e.update(confirmatory_testing="Try the food at home yourself to see."), "unsupervised"),
    (lambda e: e.update(tier=1), "tier 1 needs guideline"),
    (lambda e: e.update(category="astrology"), "category"),
])
def test_the_validator_refuses_what_would_mislead(mutate, expect):
    e = _entry("snp_one", G.KIND_SNV, variants=[_snv(RS_A, ALT_A, REF_A)])
    mutate(e)
    problems = G.validate_registry(_registry(e))
    assert any(expect in p for p in problems), problems


def test_duplicate_ids_and_incomplete_kinds_are_refused():
    a = _entry("dup", G.KIND_SNV, variants=[_snv(RS_A, ALT_A, REF_A)])
    assert any("duplicate" in p for p in G.validate_registry(_registry(a, copy.deepcopy(a))))
    assert any("hla_resolution_needed" in p for p in G.validate_registry(_registry(_entry("h", G.KIND_HLA, tier=2, variants=[{"label": "B*57:01", "assembly": "GRCh38"}]))))
    assert any("condition_id" in p for p in G.validate_registry(_registry(_entry("g", G.KIND_GENE))))
    assert any("copy_number" in p for p in G.validate_registry(_registry(_entry("c", G.KIND_CNV))))
    t4 = _entry("t4", G.KIND_NONE, tier=4)
    assert G.validate_registry(_registry(t4)) == []
    t4["assessment"]["kind"] = G.KIND_SNV
    assert any("not_testable" in p or "tier 4" in p for p in G.validate_registry(_registry(t4)))


def test_an_invalid_registry_stops_the_run_rather_than_reporting():
    bad = _entry("snp_one", G.KIND_SNV, variants=[_snv(RS_A, ALT_A, None)])
    with pytest.raises(ValueError, match="invalid"):
        G.analyze_allergy_genetics(_frame({RS_A: REF_A + REF_A}), registry=_registry(bad))


# ── position-read variants ──────────────────────────────────────────────────────────────────────────────────────────────

def _snp_reg(effect=ALT_A, ref=REF_A, tier=2):
    return _registry(_entry("snp_one", G.KIND_SNV, tier=tier, variants=[_snv(RS_A, effect, ref)]))


def test_a_carrier_is_detected_with_copies():
    got, _ = _one(_snp_reg(), _frame({RS_A: REF_A + ALT_A}))
    x = got["snp_one"]
    assert x["state"] == G.STATE_DETECTED and x["loci"][0]["copies"] == 1 and x["reportable_finding"]
    got, _ = _one(_snp_reg(), _frame({RS_A: ALT_A + ALT_A}))
    assert got["snp_one"]["loci"][0]["copies"] == 2


def test_a_read_non_carrier_is_not_detected_and_never_called_clear():
    got, _ = _one(_snp_reg(), _frame({RS_A: REF_A + REF_A}))
    x = got["snp_one"]
    assert x["state"] == G.STATE_NOT_DETECTED and not x["reportable_finding"]
    assert "does not rule out" in x["finding"] and not G._REASSURING.search(x["finding"])


def test_silence_on_a_whole_genome_is_unresolved_not_negative():
    got, _ = _one(_snp_reg(), _frame({"rs_other": REF_A + REF_A}))
    assert got["snp_one"]["state"] == G.STATE_UNRESOLVED


def test_a_locus_the_array_never_probed_is_not_assessable():
    got, _ = _one(_snp_reg(), _frame({"rs_other": "AA"}, assay=A.ARRAY))
    assert got["snp_one"]["state"] == G.STATE_NOT_ASSESSABLE


@pytest.mark.parametrize("gt", ["--", "NN", "00", "A", "DI"])
def test_no_call_codes_and_non_snv_strings_are_never_counted(gt):
    got, _ = _one(_snp_reg(), _frame({RS_A: gt}))
    assert got["snp_one"]["state"] in (G.STATE_UNRESOLVED, G.STATE_NOT_ASSESSABLE)
    assert got["snp_one"]["loci"][0]["copies"] is None


def _refblock_frame(rsid):
    df = pd.DataFrame({"genotype": [None], "alt_dosage": [0], "source": ["wgs_refblock"], "depth": [30]}, index=[rsid])
    return A.stamp(df, A.WGS)


def test_a_reference_block_reads_the_reference_allele_and_counts_it_correctly():
    # effect allele is NOT the reference base: a block is a real negative
    got, _ = _one(_snp_reg(effect=ALT_A), _refblock_frame(RS_A))
    assert got["snp_one"]["state"] == G.STATE_NOT_DETECTED and got["snp_one"]["loci"][0]["evidence"] == "reference block"
    # effect allele IS the reference base: two copies, which is a true statement about this genome and why the registry records the reference base
    got, _ = _one(_snp_reg(effect=REF_A, ref=REF_A), _refblock_frame(RS_A))
    assert got["snp_one"]["state"] == G.STATE_DETECTED and got["snp_one"]["loci"][0]["copies"] == 2


def test_a_multi_locus_entry_is_detected_if_any_locus_is_and_unresolved_if_only_some_were_read():
    reg = _registry(_entry("two", G.KIND_SNV, variants=[_snv(RS_A, ALT_A, REF_A), _snv(RS_B, ALT_B, REF_B)]))
    got, _ = _one(reg, _frame({RS_A: REF_A + REF_A}))                         # one read clean, one silent
    assert got["two"]["state"] == G.STATE_UNRESOLVED and "1 of 2" in got["two"]["why"]
    got, _ = _one(reg, _frame({RS_A: REF_A + REF_A, RS_B: REF_B + REF_B}))
    assert got["two"]["state"] == G.STATE_NOT_DETECTED
    got, _ = _one(reg, _frame({RS_A: REF_A + ALT_A}))
    assert got["two"]["state"] == G.STATE_DETECTED


def test_a_minus_strand_genotype_is_converted_and_a_mismatch_is_refused():
    comp = {"A": "T", "T": "A", "C": "G", "G": "C"}
    got, _ = _one(_snp_reg(), _frame({RS_A: comp[REF_A] + comp[ALT_A]}, assay=A.ARRAY))
    x = got["snp_one"]
    assert x["state"] == G.STATE_DETECTED and x["loci"][0]["copies"] == 1 and "minus-strand" in x["loci"][0]["evidence"]
    letters = {"A", "C", "G", "T"} - {REF_A, ALT_A, comp[REF_A], comp[ALT_A]}
    if letters:                                                                # letters that fit neither strand: a build or strand mismatch
        bad = next(iter(letters)) * 2
        got, _ = _one(_snp_reg(), _frame({RS_A: bad}))
        assert got["snp_one"]["state"] == G.STATE_UNRESOLVED and "mismatch" in got["snp_one"]["why"]


def test_an_indel_is_read_only_from_a_record_never_from_a_block():
    ind = {"label": "indel", "rsid": RS_A, "type": "indel", "assembly": "GRCh38", "effect_allele": "-", "effect_allele_strand": "plus", "chrom": "22", "vcf_pos": 100, "vcf_ref": "GA", "vcf_alt": "G",
           "effect_allele_quote": "the four-base deletion ..."}
    reg = _registry(_entry("indel_one", G.KIND_SNV, variants=[ind]))
    got, _ = _one(reg, _refblock_frame(RS_A))
    assert got["indel_one"]["state"] == G.STATE_UNRESOLVED


# ── tiers ────────────────────────────────────────────────────────────────────────────────────────────────────────────────

def test_only_tier_1_and_2_detections_are_findings():
    reg = _registry(_entry("t1", G.KIND_SNV, tier=2, variants=[_snv(RS_A, ALT_A, REF_A)]),
                    _entry("t3", G.KIND_SNV, tier=3, variants=[_snv(RS_A, ALT_A, REF_A)]),
                    _entry("t4", G.KIND_NONE, tier=4))
    got, out = _one(reg, _frame({RS_A: ALT_A + ALT_A}))
    assert got["t1"]["reportable_finding"] and not got["t3"]["reportable_finding"] and not got["t4"]["reportable_finding"]
    assert got["t3"]["state"] == G.STATE_DETECTED                              # read, shown as research, never a conclusion
    assert got["t4"]["state"] == G.STATE_NOT_ASSESSABLE
    assert out["by_tier"] == {1: 0, 2: 1, 3: 1, 4: 1}


# ── HLA, copy number, gene screen ───────────────────────────────────────────────────────────────────────────────────────

def _hla_reg():
    v = {"label": "HLA-B*57:01", "assembly": "GRCh38", "hla_resolution_needed": "two-field", "effect_allele_quote": "carriers of HLA-B*57:01 ..."}
    return _registry(_entry("hla", G.KIND_HLA, tier=2, variants=[v]))


def test_hla_is_not_assessable_from_a_vcf_and_never_from_snp_genotypes():
    got, _ = _one(_hla_reg(), _frame({"rs2395029": "TG"}))                     # a tag SNP genotype is present and must change nothing
    assert got["hla"]["state"] == G.STATE_NOT_ASSESSABLE and "allele-resolution" in got["hla"]["why"]


@pytest.mark.parametrize("typing,state", [
    ({"alleles": ["B*57:01:01", "B*07:02"], "method": "direct", "resolution": "three_field"}, G.STATE_DETECTED),
    ({"alleles": ["B*57:01", "B*07:02"], "method": "direct", "resolution": "two_field"}, G.STATE_DETECTED),
    ({"alleles": ["HLA-B*35:01", "HLA-B*07:02"], "method": "direct", "resolution": "two_field"}, G.STATE_NOT_DETECTED),
    ({"alleles": ["B*57:01", "B*07:02"], "method": "imputed", "resolution": "two_field"}, G.STATE_DETECTED),
    ({"alleles": ["B*57:01"], "method": "tag_proxy", "resolution": "two_field"}, G.STATE_NOT_ASSESSABLE),
    ({"alleles": ["B*57:01"], "method": "untypeable", "resolution": "two_field"}, G.STATE_NOT_ASSESSABLE),
    ({"alleles": ["B*57"], "method": "direct", "resolution": "one_field"}, G.STATE_UNRESOLVED),
    ({"alleles": ["A*02:01"], "method": "direct", "resolution": "two_field"}, G.STATE_UNRESOLVED),
    ({"alleles": ["B*57:01"], "method": "guess", "resolution": "two_field"}, G.STATE_NOT_ASSESSABLE),
])
def test_hla_typing_must_carry_a_method_and_the_resolution_the_allele_needs(typing, state):
    got, _ = _one(_hla_reg(), _frame({}), hla_typing=typing)
    assert got["hla"]["state"] == state, got["hla"]["why"]


def _cnv_reg():
    e = _entry("cnv", G.KIND_CNV, tier=2, assessment={"kind": G.KIND_CNV, "copy_number": {"gene": "TPSAB1", "metric": "alpha-tryptase copies", "detected_min": 3,
                                                                                         "accepted_methods": ["ddPCR"]}})
    return _registry(e)


@pytest.mark.parametrize("cn,state", [
    (None, G.STATE_NOT_ASSESSABLE),
    ({"TPSAB1": {"copies": 4, "method": "short_read_depth", "validated": False}}, G.STATE_NOT_ASSESSABLE),
    ({"TPSAB1": {"copies": 4, "method": "ddPCR", "validated": False}}, G.STATE_NOT_ASSESSABLE),
    ({"TPSAB1": {"copies": 4, "method": "ddPCR", "validated": True}}, G.STATE_DETECTED),
    ({"TPSAB1": {"copies": 2, "method": "ddPCR", "validated": True}}, G.STATE_NOT_DETECTED),
    ({"TPSAB1": {"method": "ddPCR", "validated": True}}, G.STATE_UNRESOLVED),
])
def test_copy_number_is_accepted_only_from_a_validated_method(cn, state):
    got, _ = _one(_cnv_reg(), _frame({RS_A: REF_A * 2}), copy_number=cn)
    assert got["cnv"]["state"] == state


@pytest.mark.parametrize("status,state", [
    ("pathogenic_detected", G.STATE_DETECTED), ("genotype_detected", G.STATE_DETECTED), ("carrier_detected", G.STATE_DETECTED),
    ("none_detected", G.STATE_NOT_DETECTED), ("small_variants_only", G.STATE_NOT_DETECTED), ("no_deletion_called", G.STATE_NOT_DETECTED),
    ("limited_review", G.STATE_UNRESOLVED), ("not_assessed", G.STATE_UNRESOLVED), ("something_new", G.STATE_UNRESOLVED),
])
def test_gene_screen_statuses_map_to_the_four_states(status, state):
    reg = _registry(_entry("g", G.KIND_GENE, tier=2, assessment={"kind": G.KIND_GENE, "condition_id": "g1"}))
    gr = {"conditions": {"g1": {"status": status, "headline": "h", "n_pathogenic": 1, "not_assessed_reason": "coverage"}}}
    got, _ = _one(reg, _frame({}), gene_result=gr)
    assert got["g"]["state"] == state


def test_a_gene_screen_that_did_not_run_is_unresolved_and_a_small_variant_screen_says_so():
    reg = _registry(_entry("g", G.KIND_GENE, tier=2, assessment={"kind": G.KIND_GENE, "condition_id": "g1"}))
    got, _ = _one(reg, _frame({}))
    assert got["g"]["state"] == G.STATE_UNRESOLVED and "not run" in got["g"]["why"]
    got, _ = _one(reg, _frame({}), gene_result={"conditions": {"g1": {"status": "small_variants_only", "headline": "h"}}})
    assert "deletions and rearrangements were not assessed" in got["g"]["why"]


# ── determinism, report wording ─────────────────────────────────────────────────────────────────────────────────────────

def test_the_reading_is_deterministic():
    reg = _snp_reg()
    a = G.analyze_allergy_genetics(_frame({RS_A: REF_A + ALT_A}), registry=reg)
    b = G.analyze_allergy_genetics(_frame({RS_A: REF_A + ALT_A}), registry=copy.deepcopy(reg))
    assert json.dumps(a, sort_keys=True) == json.dumps(b, sort_keys=True)


def _full_result():
    reg = _registry(_entry("a", G.KIND_SNV, tier=2, variants=[_snv(RS_A, ALT_A, REF_A)]),
                    _entry("b", G.KIND_SNV, tier=2, variants=[_snv(RS_B, ALT_B, REF_B)]),
                    _entry("h", G.KIND_HLA, tier=2, variants=[{"label": "HLA-B*57:01", "assembly": "GRCh38", "hla_resolution_needed": "two-field",
                                                                "effect_allele_quote": "q"}]),
                    _entry("t3", G.KIND_SNV, tier=3, variants=[_snv(RS_A, ALT_A, REF_A)]),
                    _entry("t4", G.KIND_NONE, tier=4, condition="Venom allergy of an unknown kind", tier_rationale="no reproducible association"))
    return G.analyze_allergy_genetics(_frame({RS_A: REF_A + ALT_A, RS_B: REF_B + REF_B}), registry=reg)


def test_the_report_prints_every_warning_and_the_limits_and_never_reassures():
    html = build_allergy_html(_full_result())
    for w in G.MANDATORY_WARNINGS:
        assert w.replace("&", "&amp;") in html or w in html
    assert "Tier 2: established susceptibility association" in html and "Research-grade associations" in html and "no supported genetic test" in html
    assert "Not assessable from this file" in html
    text = json.dumps(_full_result()) + html
    assert not G._REASSURING.search(text) and G.unsupervised_advice(text) is None


def test_the_report_escapes_registry_text():
    reg = _registry(_entry("a", G.KIND_SNV, variants=[_snv(RS_A, ALT_A, REF_A)], condition="<script>alert(1)</script> asthma"))
    html = build_allergy_html(G.analyze_allergy_genetics(_frame({RS_A: ALT_A * 2}), registry=reg))
    assert "<script>" not in html and "&lt;script&gt;" in html


def test_an_unavailable_result_prints_a_stub_with_the_warnings_and_none_prints_nothing():
    html = build_allergy_html(G.unavailable("the module failed (ValueError)"))
    assert "could not be produced" in html and "not a finding about you" in html and all(w in html for w in G.MANDATORY_WARNINGS)
    assert build_allergy_html(None) == ""


def test_the_result_names_the_registry_it_was_read_against():
    out = _full_result()
    assert out["registry_version"] == "test" and out["n_entries"] == 5 and sum(out["counts"].values()) == 5


@pytest.mark.parametrize("text,flagged", [
    ("Try the food at home yourself to see.", True), ("Do not try an allergen again at home.", False), ("Never eat it on your own.", False),
    ("Eat a small amount on your own and watch.", True), ("A supervised challenge in clinic decides it.", False),
])
def test_a_prohibition_is_not_flagged_but_advice_to_self_expose_is(text, flagged):
    assert (G.unsupervised_advice(text) is not None) is flagged


# ── duplicates, conflicts, population, economics, inputs ─────────────────────────────────────────────────────────────────

def test_a_duplicated_annotation_and_opposite_directions_are_refused():
    a = _entry("one", G.KIND_SNV, variants=[_snv(RS_A, ALT_A, REF_A)])
    b = copy.deepcopy(a)
    b["entry_id"] = "two"
    assert any("duplicate annotation" in p for p in G.validate_registry(_registry(a, b)))
    c = copy.deepcopy(a)
    c["entry_id"] = "three"
    c["variants"][0]["effect_allele"] = REF_A
    assert any("two different effect alleles" in p for p in G.validate_registry(_registry(a, c)))
    d = copy.deepcopy(c)
    d["condition"] = "A different condition"                                  # same site, different condition: not a conflict
    assert not any("two different effect alleles" in p for p in G.validate_registry(_registry(a, d)))


def test_conflicting_evidence_cannot_sit_at_a_high_tier_unresolved():
    e = _entry("c", G.KIND_SNV, tier=2, variants=[_snv(RS_A, ALT_A, REF_A)], conflicting_evidence=["a second cohort found the opposite direction"])
    assert any("conflict_resolution" in p for p in G.validate_registry(_registry(e)))
    e["conflict_resolution"] = "the second cohort was underpowered; a meta-analysis resolves it in favor of the first"
    assert G.validate_registry(_registry(e)) == []
    e3 = _entry("c3", G.KIND_SNV, tier=3, variants=[_snv(RS_A, ALT_A, REF_A)], conflicting_evidence=["a second cohort found the opposite direction"])
    assert G.validate_registry(_registry(e3)) == []
    got, _ = _one(_registry(e3), _frame({RS_A: ALT_A * 2}))
    assert got["c3"]["conflicting_evidence"] and not got["c3"]["reportable_finding"]


def test_population_specific_evidence_says_where_it_comes_from_and_whether_it_applies():
    e = _entry("p", G.KIND_SNV, variants=[_snv(RS_A, ALT_A, REF_A)], populations={"studied": ["East Asian"], "limitations": "East Asian cohorts only",
                                                                                   "ancestry_specific": True})
    reg = _registry(e)
    got, _ = _one(reg, _frame({RS_A: ALT_A * 2}))
    assert got["p"]["population"]["applies_to_you"] == "not assessed" and got["p"]["population"]["studied"] == ["East Asian"]
    got, _ = _one(reg, _frame({RS_A: ALT_A * 2}), ancestry_groups=["European"])
    assert "not established" in got["p"]["population"]["applies_to_you"]
    got, _ = _one(reg, _frame({RS_A: ALT_A * 2}), ancestry_groups=["East Asian"])
    assert got["p"]["population"]["applies_to_you"] == "studied in your ancestry group"


def test_economics_are_read_from_the_repository_source_records_and_nothing_is_computed_here():
    from econ.external_cea import EXTERNAL_CEAS
    e = _entry("drug", G.KIND_SNV, variants=[_snv(RS_A, ALT_A, REF_A)],
               heor={"status": "external_cea_only", "pathway": "abacavir", "external_cea": ["abacavir_schackman"], "missing": "an up-to-date price gap"})
    got, _ = _one(_registry(e), _frame({RS_A: ALT_A * 2}))
    h = got["drug"]["heor"]
    rec = EXTERNAL_CEAS["abacavir_schackman"]
    assert h["status"] == "external_cea_only" and h["external_cea"][0]["icer"] == rec.icer and h["external_cea"][0]["pmid"] == rec.pmid
    assert h["external_cea"][0]["caveat"] == rec.caveat
    bad = _entry("drug2", G.KIND_SNV, variants=[_snv(RS_B, ALT_B, REF_B)], heor={"status": "external_cea_only", "external_cea": ["no_such_record"]})
    got, _ = _one(_registry(bad), _frame({RS_B: ALT_B * 2}))
    assert "error" in got["drug2"]["heor"]["external_cea"][0]


def test_typing_inputs_are_validated_and_a_bad_file_is_dropped_with_a_message(tmp_path):
    good = tmp_path / "hla.json"
    good.write_text(json.dumps({"alleles": ["B*57:01"], "method": "direct", "resolution": "two_field", "source": "a lab"}))
    cn = tmp_path / "cn.json"
    cn.write_text(json.dumps({"TPSAB1": {"copies": 4, "method": "ddPCR", "validated": True}}))
    hla, copies, problems = G.load_typing_inputs(str(good), str(cn))
    assert hla["alleles"] == ["B*57:01"] and copies["TPSAB1"]["copies"] == 4 and problems == []
    bad = tmp_path / "bad.json"
    bad.write_text(json.dumps({"alleles": ["rs2395029"], "method": "direct"}))
    hla, copies, problems = G.load_typing_inputs(str(bad), str(tmp_path / "missing.json"))
    assert hla is None and copies is None and len(problems) == 2
    notjson = tmp_path / "x.json"
    notjson.write_text("not json")
    assert G.load_typing_inputs(str(notjson), None)[2]


def test_the_cli_accepts_the_two_inputs_and_the_cloud_gate_refuses_them():
    from cli import build_parser
    from core import public_allowlist as PA
    ns = build_parser().parse_args(["x.vcf", "--hla-typing", __file__, "--copy-number", __file__, "--ancestry", "European"])
    assert ns.hla_typing == __file__ and ns.copy_number == __file__ and ns.ancestry == "European"
    files, deny = PA.inputs_from_args(ns)
    assert any("--hla-typing" in d for d in deny) and any("--copy-number" in d for d in deny) and any("--ancestry" in d for d in deny)


# ── what each kind of input can answer ──────────────────────────────────────────────────────────────────────────────────

def test_assay_classes_follow_from_the_entry_alone():
    snv = _entry("a", G.KIND_SNV, variants=[_snv(RS_A, ALT_A, REF_A)])
    assert G.assay_class(snv) == "wgs_vcf_evaluable" and G.extra_needs(snv) == []
    ind = {"label": "indel", "rsid": RS_A, "type": "indel", "assembly": "GRCh38", "effect_allele": "-", "effect_allele_strand": "plus", "chrom": "22", "vcf_pos": 100, "vcf_ref": "GA", "vcf_alt": "G", "effect_allele_quote": "q"}
    assert G.assay_class(_entry("b", G.KIND_SNV, variants=[ind])) == "wgs_vcf_partial"
    rep = _entry("c", G.KIND_SNV, variants=[_snv(RS_A, ALT_A, REF_A)])
    rep["assay_requirements"] = {"standard_vcf_sufficient": False, "needs": "long_reads", "blind_spots": ["repeat region"]}
    assert G.assay_class(rep) == "wgs_vcf_partial" and G.extra_needs(rep) == ["long_reads"]
    gene = _entry("d", G.KIND_GENE, assessment={"kind": G.KIND_GENE, "condition_id": "g"})
    assert G.assay_class(gene) == "wgs_vcf_partial"                           # it lists a blind spot
    gene["assay_requirements"] = {"standard_vcf_sufficient": True, "needs": "structural", "blind_spots": []}
    assert G.assay_class(gene) == "wgs_vcf_evaluable" and G.extra_needs(gene) == ["structural"]
    assert G.assay_class(_hla_reg()["entries"][0]) == "needs_hla_typing" and G.extra_needs(_hla_reg()["entries"][0]) == ["hla_typing"]
    assert G.assay_class(_cnv_reg()["entries"][0]) == "needs_copy_number" and G.extra_needs(_cnv_reg()["entries"][0]) == ["copy_number"]
    assert G.assay_class(_entry("t4", G.KIND_NONE, tier=4)) == "unsupported"


def test_the_inventory_documents_list_every_entry_once_and_say_what_needs_a_dedicated_test():
    from tools import allergy_inventory as T
    reg = _registry(_entry("a", G.KIND_SNV, variants=[_snv(RS_A, ALT_A, REF_A)]), _hla_reg()["entries"][0], _cnv_reg()["entries"][0],
                    _entry("t4", G.KIND_NONE, tier=4, condition="Venom allergy"))
    inv, asm = T.inventory_md(reg), T.assessability_md(reg)
    for e in reg["entries"]:
        assert inv.count(f"`{e['entry_id']}`") == 1
    assert "Needs dedicated HLA typing (1)" in asm and "Needs validated copy-number testing (1)" in asm and "Clinical allergy testing" in asm
    assert "Venom allergy" in asm and "cannot answer whether you are allergic" in asm
    assert T.inventory_md(reg) == inv and T.assessability_md(reg) == asm       # deterministic
