# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Pathways added 2026-09-26: PALB2 natural history, the CAD genome x lab
gate, unanchored actionable findings, DPYD from ClinVar, and the method
states. Synthetic inputs only."""
import contextlib
import io

import pytest

import econ.health_economics as he
import econ.modeled_total as MT
import econ.value_of_information as voi
from econ import monetization_state as ms
from econ import palb2_surveillance as P
from econ import params as ep
from econ.pce import risk, risk_interval
from risk.clinical_variants import _classify


def _cv(gene, cond, pos=100):
    return {"chrom": "1", "pos": pos, "ref": "C", "alt": "T", "gene": gene,
            "condition": cond, "significance": "Pathogenic", "stars": 3,
            "vc": "SNV", "is_vus": False, "zygosity": "heterozygous"}


def _mt(genes, sex, age, **person):
    cvr = _classify([_cv(g, c, 100 + i) for i, (g, c) in enumerate(genes)],
                    1000, sex)
    with contextlib.redirect_stdout(io.StringIO()):
        econ = he.analyze_health_economics({}, None, clinical_variants_result=cvr,
                                           person={"sex": sex, "age": age})
        r = voi.analyze_value_of_information(
            econ, cvr, None, input_type="wgs", n_mc=40, seed=1,
            person={"sex": sex, "age": age, **person})
    return r["modeled_total"]


# ── pooled cohort equations ───────────────────────────────────────────────
@pytest.mark.parametrize("sex,race,printed", [
    ("female", "white", 0.021), ("female", "black", 0.030),
    ("male", "white", 0.053), ("male", "black", 0.061)])
def test_pce_reproduces_the_guideline_worked_example(sex, race, printed):
    """Goff 2013: 55 y, TC 213, HDL 50, SBP 120 untreated, non-smoker, no
    diabetes. The white-male figure differs by 0.08 points because the
    guideline rounds its intermediate sum (60.69) before exponentiating."""
    v = risk(sex=sex, race=race, age=55, tc=213, hdl=50, sbp=120,
             bp_treated=False, smoker=False, diabetes=False)
    assert v == pytest.approx(printed, abs=0.001)


def test_pce_spans_unknown_inputs_and_never_defaults_them():
    iv = risk_interval(sex="male", age=55, tc=213, hdl=50, sbp=120)
    assert iv["available"] and iv["low"] <= 0.054 < iv["high"]
    assert {"smoking", "treated blood pressure", "diabetes"} <= set(iv["unknown"])
    assert not risk_interval(sex=None, age=55, tc=213, hdl=50, sbp=120)["available"]


# ── the CAD genome x lab gate ─────────────────────────────────────────────
_CAD = [{"kind": "prs", "condition": "Coronary Artery Disease",
         "category": "Polygenic Risk",
         "finding": "Elevated coronary-artery-disease polygenic risk"}]


def _cad(labs, age=55, sex="male", current=None):
    return MT.build(disease_rows=[], fwe_rows=_CAD, pgx_table={},
                    evidence_haircut=lambda c: 1.0, wtp=1e5, test_cost=599.0,
                    alt_wtp=None, sex=sex, age=age, labs=labs,
                    current_drugs=current)


def test_in_band_labs_price_the_score_as_genome_x_lab_evidence():
    labs = {"total_cholesterol": 213, "hdl": 50, "systolic_bp": 130,
            "hba1c": 5.3, "smoker": False, "bp_treated": False, "race": "white"}
    out = _cad(labs)
    d = {x["decision"]: x for x in out["decisions"]}["prs_cad_statin"]
    assert d["method"] == "PRICED_GENOME_X_LAB"
    # A19 (2026-11-24; review B1): the row is still priced, from the genome and the labs, but it is research until the engine's 14-SNP score
    # is validated: the source's value was measured on a genome-wide score, and each transfer to this score is an input that says so. Its
    # value is unchanged; only the tier moved.
    assert d["status"] not in MT.EVIDENCE_SUPPORTED and d["nmb"] > 1500
    assert out["evidence_supported_value"] == 0
    assert sum(1 for i in d["inputs"] if i["name"].startswith(("instrument transfer", "percentile reference", "age transfer"))) == 3
    assert not out["conditional"]


@pytest.mark.parametrize("labs,current", [
    ({"total_cholesterol": 170, "hdl": 70, "systolic_bp": 110, "hba1c": 5.2,
      "smoker": False, "bp_treated": False, "race": "white"}, None),
    ({"ldl": 200, "hdl": 45, "systolic_bp": 130}, None),
    ({"total_cholesterol": 213, "hdl": 50, "systolic_bp": 130}, ["rosuvastatin"]),
    ({"total_cholesterol": 213, "hdl": 50, "systolic_bp": 130, "hba1c": 7.1}, None)])
def test_outside_the_band_the_score_changes_nothing(labs, current):
    out = _cad(labs, current=current)
    assert "prs_cad_statin" not in {x["decision"] for x in out["decisions"]}
    assert any(e["reason"].startswith(MT.EXCL_CAD_DECIDED) for e in out["excluded"])


def test_without_labs_the_score_is_conditional_and_its_expectation_research():
    out = _cad(None)
    d = {x["decision"]: x for x in out["decisions"]}["prs_cad_statin"]
    assert d["status"] not in MT.EVIDENCE_SUPPORTED
    (c,) = out["conditional"]
    assert c["decision"] == "prs_cad_statin" and c["value_if_context"] > d["nmb"]
    assert out["evidence_supported_value"] == 0


# ── PALB2 ─────────────────────────────────────────────────────────────────
def test_palb2_reproduces_lowry_increments():
    r = P.per_carrier(30)
    assert r["mri_start"] == 30
    assert r["deaths_averted"] == pytest.approx((44.7 - 29.7) / 1000)
    assert r["extra_exams"] == pytest.approx((61_694 - 27_412) / 1000)
    assert r["benign_biopsies"] == pytest.approx((1_439 - 279) / 1000)
    # in the range of the published US high-risk analogue and above it
    # (Cott Chubiz 2013, BRCA2: $215,700/QALY; PALB2 is lower risk)
    assert 215_700 < r["icer"] < 400_000


def test_palb2_is_never_extrapolated_past_the_printed_start_ages():
    assert P.per_carrier(40) is not None and P.per_carrier(41) is None


def test_palb2_woman_gets_the_natural_history_value_and_no_pool():
    mt = _mt([("PALB2", "Hereditary_breast_ovarian_cancer")], "female", 30)
    d = {x["decision"]: x for x in mt["decisions"]}
    assert d["carrier_palb2_surveillance"]["nmb"] < 0
    assert not mt["conditions"]
    (s,) = [c for c in mt["conditional"] if c["decision"] == "palb2_risk_reducing_surgery"]
    assert s["in_total"] is False and s["preference_sensitive"]
    us = s["us_reconstructed"]
    assert us["dqaly_wei"] == pytest.approx(1.67)
    assert us["inmb_us"] == pytest.approx(1.67 * float(ep.value("wtp_per_qaly")) - us["dcost_us"])   # 214,081.67 (was 182,533.10 at $100,000)
    total = mt["evidence_supported_value"] + mt["research_value"]
    assert total == pytest.approx(d["carrier_palb2_surveillance"]["nmb"], abs=1)


def test_palb2_man_is_zero_decision_delta():
    mt = _mt([("PALB2", "Hereditary_breast_ovarian_cancer")], "male", 40)
    assert "carrier_palb2_surveillance" not in {x["decision"] for x in mt["decisions"]}
    st = {ms.classify_exclusion(e) for e in mt["excluded"] if "PALB2" in e["label"]}
    assert st == {ms.State.ZERO_DECISION_DELTA}


# ── unanchored actionable findings ────────────────────────────────────────
def test_unanchored_actionable_findings_reach_their_registered_values():
    mt = _mt([("MYBPC3", "Hypertrophic_cardiomyopathy_4"),
              ("KCNQ1", "Long_QT_syndrome_1"),
              ("SDHB", "Hereditary_paraganglioma-pheochromocytoma_syndromes")],
             "male", 45)
    # release gate 2026-09-26: Bennette's cardiac values assume
    # family-ascertained penetrance, so they are context-conditional
    cond = {c["decision"] for c in mt["conditional"]}
    assert {"carrier_hcm_b45", "carrier_lqt_b45"} <= cond
    assert not {"carrier_hcm_b45", "carrier_lqt_b45"} & {x["decision"] for x in mt["decisions"]}
    sdhb = [e for e in mt["excluded"] if "SDHB" in e["label"]]
    assert sdhb and ms.classify_exclusion(sdhb[0]) is ms.State.ACTIONABLE_NO_ANCHOR
    assert not mt["conditions"]            # never pooled


def test_dpyd_clinvar_call_reaches_the_fluoropyrimidine_option_value():
    mt = _mt([("DPYD", "Dihydropyrimidine_dehydrogenase_deficiency")], "male", 45)
    d = {x["decision"]: x for x in mt["decisions"]}
    assert "dpyd" in d and ms.classify_decision(d["dpyd"]) is ms.State.OPTION_VALUE


# ── method states ─────────────────────────────────────────────────────────
def test_every_row_of_a_rich_run_has_a_method_state():
    mt = _mt([("PALB2", "Hereditary_breast_ovarian_cancer"),
              ("MSH2", "Lynch_syndrome"), ("MYBPC3", "Hypertrophic_cardiomyopathy_4"),
              ("CFTR", "Cystic_fibrosis")], "female", 35)
    inv = ms.inventory(mt)
    assert inv["n_unclassified"] == 0, [r for r in inv["rows"]
                                        if r["state"] == "UNCLASSIFIED"]


def test_states_never_enter_totals_by_themselves():
    """The totals filter on the evidence tier; a CONTEXT_CONDITIONAL value
    is never summed."""
    out = _cad(None)
    cond = sum(c["value_if_context"] for c in out["conditional"])
    assert out["research_value"] < cond


# ── phenotype-aware PGx rows (legacy per-finding block) ────────────────────
def test_rapid_metabolizer_is_not_given_the_loss_of_function_pathway():
    rows = he._pgx_findings({"CYP2C19": {"phenotype": "Rapid Metabolizer (RM)"},
                             "CYP3A5": {"phenotype": "Poor Metabolizer (PM)"}})
    by = {r["gene"]: r for r in rows}
    for g in ("CYP2C19", "CYP3A5"):
        assert by[g]["not_valued_reason"].startswith("Valued at zero: the genotype does not change care")
        assert "non-response" not in by[g]["clinical_benefit"]
        assert ms.classify_legacy({"reason": by[g]["not_valued_reason"]}) \
            is ms.State.ZERO_DECISION_DELTA
    # an intermediate metabolizer keeps the loss-of-function pathway
    (im,) = he._pgx_findings({"CYP2C19": {"phenotype": "Intermediate Metabolizer (IM)"}})
    assert not im.get("not_valued_reason") and "non-response" in im["clinical_benefit"]


def test_warfarin_genes_name_one_joint_decision():
    rows = he._pgx_findings({"VKORC1": {"phenotype": "Increased Warfarin Sensitivity"},
                             "CYP2C9": {"phenotype": "Intermediate Metabolizer (IM)"}})
    assert len({r["clinical_benefit"] for r in rows}) == 1
    assert "one prescribing decision" in rows[0]["clinical_benefit"]


def test_ccr5_does_not_claim_to_change_prep():
    e = he.IMMUNOGENETICS_ECONOMICS["CCR5"]
    assert "does not change" in e["clinical_benefit"]
    assert e["no_change_reason"].startswith("Valued at zero: the genotype does not change care")


# ── genome x lab: HFE and measured iron ────────────────────────────────────
def test_a_reported_transferrin_saturation_is_read_as_measured(tmp_path):
    import json
    from core.bloodwork_ingest import ingest_bloodwork
    from wellness.bloodwork import clinical_marker_value, compare_bloodwork
    f = tmp_path / "labs.json"
    f.write_text(json.dumps({"transferrin_saturation": 62, "ferritin": 850,
                             "iron": 100, "tibc": 400}))
    res = compare_bloodwork(ingest_bloodwork(str(f)), None)
    assert clinical_marker_value(res, "transferrin_sat") == 62.0   # not 25


def _hh(labs):
    row = {"kind": "coi", "label": "HFE C282Y homozygote", "gene": "HFE",
           "coi_key": "IronOverload", "clinical_state": "recessive_affected",
           "econ_inert": True, "econ_status": "econ_needs_state_specific_pathway",
           "p_event": 0.3, "rrr": 0.5, "qaly": 1.0, "intervention": 100.0}
    return MT.build(disease_rows=[row], fwe_rows=[], pgx_table={},
                    evidence_haircut=lambda c: 1.0, wtp=1e5, test_cost=599.0,
                    alt_wtp=None, sex="male", age=30, labs=labs)


def test_measured_iron_overload_leaves_the_genome_no_treatment_credit():
    base = {d["decision"]: d for d in _hh(None)["decisions"]}
    assert "carrier_hh_male" in base
    normal = {d["decision"]: d for d in _hh({"transferrin_sat": 30, "ferritin": 150})["decisions"]}
    assert normal["carrier_hh_male"]["method"] == "PRICED_GENOME_X_LAB"
    over = _hh({"transferrin_sat": 62, "ferritin": 850})
    assert "carrier_hh_male" not in {d["decision"] for d in over["decisions"]}
    assert any(c["decision"] == "hfe_venesection_lab_driven" and not c["in_total"]
               for c in over["conditional"])
    assert any(e["reason"].startswith(MT.EXCL_LABS_DECIDE) for e in over["excluded"])


# ── reproductive decision information ──────────────────────────────────────
def test_partner_testing_record_is_information_never_value():
    from econ import reproductive_information as ri
    r = ri.partner_testing("CFTR")
    assert 0.02 < r["p_at_risk_couple"] < 0.06              # ~1 in 27 (gnomAD v4)
    assert r["partner_tests_per_at_risk_couple"] == pytest.approx(1 / r["p_at_risk_couple"])
    assert r["cost_per_at_risk_couple_identified"] == pytest.approx(
        556.60 / r["p_at_risk_couple"])
    low, high = (r["residual_risk_per_pregnancy_after_negative"][k]
                 for k in ("detection_90", "detection_99"))
    assert high < low < r["p_affected_per_pregnancy"]
    assert not any(k in r for k in ("nmb", "value", "qaly"))
    assert ri.partner_testing("SMN1") is None               # CNV: not measurable


def test_carrier_genes_reach_the_reproductive_ledger_outside_every_total():
    out = MT.build(disease_rows=[], fwe_rows=[], pgx_table={},
                   evidence_haircut=lambda c: 1.0, wtp=1e5, test_cost=599.0,
                   alt_wtp=None, sex="female", age=30,
                   reproductive_carriers=["CFTR", "HEXA"])
    assert {x["gene"] for x in out["reproductive_information"]} == {"CFTR", "HEXA"}
    assert out["evidence_supported_value"] == 0 and out["research_value"] == 0


# ── hypothetical panel rows resolve to the decision that owns them ─────────
@pytest.mark.parametrize("gene,drug,state", [
    ("SLCO1B1", "atorvastatin", "DEMONSTRATED_NULL"),
    ("OPRM1", None, "DEMONSTRATED_NULL"),
    ("CHRNA5", None, "ZERO_DECISION_DELTA"),
    ("CRHR1", None, "ZERO_DECISION_DELTA"),
    ("CYP2C19", "amitriptyline", "COUNTED_ELSEWHERE")])
def test_panel_rows_resolve_to_their_decision(gene, drug, state):
    assert MT.resolve_gene_route(gene, drug)[0] == state


@pytest.mark.parametrize("gene,drug", [("CYP2D6", "amiodarone"),
                                       ("VKORC1", "acenocoumarol"), ("GABRA2", None)])
def test_a_drug_no_decision_values_gets_no_route(gene, drug):
    assert MT.resolve_gene_route(gene, drug) is None


# ── CYP2C19: the comparator is explicit ────────────────────────────────────
def test_rapid_metabolizer_deescalation_is_a_scenario_with_its_comparator():
    fwe = [{"kind": "pgx", "gene": "CYP2C19", "drug": "clopidogrel",
            "phenotype": "Rapid Metabolizer (RM)",
            "finding": "CYP2C19 Rapid Metabolizer (RM) (clopidogrel)"}]
    out = MT.build(disease_rows=[], fwe_rows=fwe, pgx_table={},
                   evidence_haircut=lambda c: 1.0, wtp=1e5, test_cost=599.0,
                   alt_wtp=None, sex="male", age=55)
    (c,) = [x for x in out["conditional"] if x["decision"] == "cyp2c19_p2y12_deescalation"]
    assert "ticagrelor" in c["comparator"] and "zero" in c["engine_comparator"]
    assert c["in_total"] is False and c["value_if_context"] > 0
    assert "clopidogrel" not in {d["decision"] for d in out["decisions"]}


# ── an observed genotype is never scaled by its prevalence ─────────────────
def test_no_genomic_record_is_priced_through_prevalence_scaling():
    import pandas as pd
    cvr = _classify([_cv("BRCA1", "HBOC"), _cv("LDLR", "FH", 200)], 1000, "female")
    prof = {"pgx_summary": {"CYP2C19": {"phenotype": "Intermediate Metabolizer (IM)"},
                            "TPMT": {"phenotype": "Intermediate Metabolizer (IM)"}}}
    with contextlib.redirect_stdout(io.StringIO()):
        econ = he.analyze_health_economics(prof, pd.DataFrame(), clinical_variants_result=cvr)
        econ["findings_with_economics"].append(
            {"gene": "LDLR", "finding": "LDLR x", "cost": 100, "prevalence": 0.004,
             "outcome_value": 10_000, "qaly_gain": 1.0})
        pers = he.analyze_personal_economics(econ, clinical_variants_result=cvr)
    assert not any("curated per-condition" in str(i.get("basis", ""))
                   for i in pers["items"] if i.get("gene"))


# ── research-driven fixes (queue genes, 2026-09-26) ────────────────────────
def test_searched_queue_genes_state_their_missing_link():
    mt = _mt([("TP53", "Li-Fraumeni_syndrome"), ("APC", "Familial_adenomatous_polyposis_1"),
              ("CDH1", "Hereditary_diffuse_gastric_cancer")], "female", 45)
    ex = {e["label"].split()[0]: e for e in mt["excluded"]
          if e["label"].split()[0] in ("TP53", "APC", "CDH1")}
    assert set(ex) == {"TP53", "APC", "CDH1"}
    for e in ex.values():
        assert ms.classify_exclusion(e) is ms.State.EVIDENCE_INSUFFICIENT
        assert e["reason"].startswith("evidence insufficient after a search")


def test_low_fraction_tp53_is_flagged_as_possible_clonal_hematopoiesis(tmp_path):
    from risk import clinical_variants as CV
    res = {"buckets": {"actionable": [
        {"gene": "TP53", "zygosity": "heterozygous", "allele_fraction": 0.12, "depth": 60},
        {"gene": "TP53", "zygosity": "heterozygous", "allele_fraction": 0.48, "depth": 60},
        {"gene": "TP53", "zygosity": "heterozygous", "allele_fraction": None, "depth": None}]}}
    CV._flag_possible_chip(res)
    low, germ, unknown = res["buckets"]["actionable"]
    assert low["possible_clonal_hematopoiesis"] and "clonal" in low["not_valued_reason"]
    assert not germ.get("possible_clonal_hematopoiesis") and not germ.get("not_valued_reason")
    assert "cannot be checked" in unknown["germline_origin_note"]


def test_allele_fraction_is_read_from_ad():
    from risk.clinical_variants import allele_fraction
    assert allele_fraction("GT:AD:DP", "0/1:40,10:50", 1) == (0.2, 50)
    assert allele_fraction("GT", "0/1", 1) == (None, None)


def test_apc_i1307k_does_not_borrow_fap_records_at_its_position():
    """rs1801155 (c.3920T>A) is 'conflicting; risk factor' in ClinVar; the
    distilled table keys on the exact allele, so the T>A call matches none of
    the FAP records at 5:112175211 (a T>G VUS and indels)."""
    from risk.clinical_variants import load_clinvar_table, norm_key
    table = load_clinvar_table("grch37")
    if not table:
        pytest.skip("full ClinVar table not installed")
    assert table.get(norm_key("5", 112175211, "T", "A")) is None


def test_a_zero_delta_phenotype_is_priced_on_no_surface_through_the_full_producer():
    """Trio regression 2026-09-26: HG003 (CYP2C19 RM) had its clopidogrel row
    re-priced at $301 in the drug-response table once the producer marked it
    zero-delta. Through the full producer and correction loop, no priced row
    may name a rapid metabolizer."""
    import pandas as pd
    prof = {"pgx_summary": {"CYP2C19": {"phenotype": "Rapid Metabolizer (RM)",
                                        "confidence": "high"},
                            "CYP3A5": {"phenotype": "Poor Metabolizer (PM)"}}}
    with contextlib.redirect_stdout(io.StringIO()):
        econ = he.analyze_health_economics(prof, pd.DataFrame())
    out = MT.build(disease_rows=[], fwe_rows=econ["findings_with_economics"],
                   pgx_table=he.PGX_ECONOMICS, evidence_haircut=lambda c: 1.0,
                   wtp=1e5, test_cost=599.0, alt_wtp=None, sex="male", age=45)
    priced = [p["label"] for p in out["drug_response"]] + [
        d["decision"] for d in out["decisions"] if d["decision"].startswith("clopidogrel")]
    assert not any("Rapid" in x or x.startswith("clopidogrel") for x in priced), priced
    assert any(ms.classify_exclusion(e) is ms.State.ZERO_DECISION_DELTA
               for e in out["excluded"] if "Rapid" in e["label"])


def test_partner_testing_uses_the_partners_own_ancestry_frequency_when_known():
    from econ.reproductive_information import partner_testing, _table
    row = _table()["HBB"]
    afr = partner_testing("HBB", ancestry="afr")
    assert afr["ancestry"] == "afr"
    assert afr["partner_carrier_probability"] == row["het_afr"]
    d = 0.99
    p = row["het_afr"]
    assert abs(afr["residual_risk_per_pregnancy_after_negative"]["detection_99"]
               - (p * (1 - d) / (1 - p * d)) / 4.0) < 1e-15
    pan = partner_testing("HBB")
    assert pan["ancestry"] == "all" and pan["partner_carrier_probability"] == row["het_freq_all"]
    # an unknown group falls back to pan-ancestry, visibly
    odd = partner_testing("HBB", ancestry="martian")
    assert odd["ancestry"] == "all" and odd["ancestry_requested"] == "martian"
