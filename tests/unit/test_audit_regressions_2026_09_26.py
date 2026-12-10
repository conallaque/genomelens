# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Regression tests for the hostile HEOR audit of 2026-09-26
(~/cleanroom-review/headline-rework/audit/heor_audit_2026-09-26.md).
Each test reproduces a defect with synthetic rows and pins the fix."""
from __future__ import annotations

import pytest

from econ import modeled_total as MT
from econ.parameters import params as ep


def _b(dr, fwe=(), **kw):
    return MT.build(disease_rows=list(dr), fwe_rows=list(fwe), pgx_table={},
                    evidence_haircut=lambda c: 1.0, wtp=float(ep.value("wtp_per_qaly")), test_cost=599.0,
                    alt_wtp=None, **kw)


def _keys(out):
    return {d["decision"]: d for d in out["decisions"]}


# C1: a CYP2C19 rapid metabolizer is not a loss-of-function carrier
def test_c1_a_rapid_metabolizer_never_gets_the_lof_clopidogrel_value():
    fwe = [{"kind": "pgx", "gene": "CYP2C19", "drug": "clopidogrel",
            "finding": "CYP2C19 Rapid Metabolizer (clopidogrel)",
            "phenotype": "Rapid Metabolizer"}]
    for kw in ({}, {"planned_drugs": ["clopidogrel"]}):
        out = _b([], fwe, sex="male", age=55, **kw)
        assert not any("clopidogrel" in k for k in _keys(out))
    im = [dict(fwe[0], finding="CYP2C19 Intermediate Metabolizer (clopidogrel)",
               phenotype="Intermediate Metabolizer")]
    assert "clopidogrel" in _keys(_b([], im, sex="male", age=55))


# C2: a refused row triggers no decision
@pytest.mark.parametrize("row", [
    {"kind": "coi", "gene": "CYP2C19", "label": "CYP2C19 x", "econ_inert": True,
     "identity_status": "identity_conflict", "coi_key": "Pathogenic"},
    {"kind": "coi", "gene": "RYR1", "label": "RYR1 VUS", "econ_inert": True,
     "econ_status": "econ_not_actionable", "coi_key": "Pathogenic"},
])
def test_c2_a_refused_row_triggers_nothing(row):
    out = _b([row], sex="male", age=55)
    assert not out["decisions"] and out["evidence_supported_value"] == 0.0


# C3: a typed non-pathogenic state never gets a pathogenic carrier value
@pytest.mark.parametrize("state", ["dominant_risk_het", "susceptibility_allele",
                                   "compound_het_candidate", "uncertain"])
def test_c3_non_pathogenic_states_get_no_carrier_value(state):
    row = {"kind": "coi", "gene": "BRCA2", "label": "BRCA2 x", "econ_inert": False,
           "clinical_state": state, "coi_key": "BreastOvarian",
           "condition": "BreastOvarian"}
    out = _b([row], sex="female", age=30)
    assert not any(k.startswith("carrier_hboc") for k in _keys(out))
    row["clinical_state"] = ""          # the curated / actionable-ClinVar path
    assert "carrier_hboc" in _keys(_b([row], sex="female", age=30))


# M1: no change in care only for the variant / state the source addresses
def test_m1_chek2_1100delc_and_gaucher_are_not_no_change():
    chek = {"kind": "coi", "gene": "CHEK2", "label": "CHEK2 c.1100delC",
            "clinical_state": "dominant_pathogenic_het", "econ_inert": False,
            "coi_key": "BreastOvarian", "condition": "Breast"}
    assert not _b([chek], sex="female", age=35)["no_change_in_care"]
    gba = {"kind": "coi", "gene": "GBA1", "label": "GBA1 N370S homozygous",
           "clinical_state": "recessive_affected", "econ_inert": False,
           "coi_key": "Pathogenic"}
    assert not _b([gba], sex="female", age=35)["no_change_in_care"]


# M3: a carrier owns its decision over a polygenic row
def test_m3_an_fh_carrier_is_not_valued_by_the_polygenic_statin_row():
    ldlr = {"kind": "coi", "gene": "LDLR", "label": "LDLR pathogenic",
            "coi_key": "CAD", "condition": "CAD", "econ_inert": False,
            "clinical_state": ""}
    prs = {"kind": "prs", "prs_percentile": 95.0, "condition": "Coronary Artery Disease",
           "category": "Polygenic Risk",
           "finding": "Elevated coronary-artery-disease polygenic risk"}
    # at a printed age the FH value owns the decision
    k = _keys(_b([ldlr], [prs], sex="male", age=35))
    assert "carrier_fh" in k and "prs_cad_statin" not in k
    # closure pass 2026-09-28: above the source's printed ages (20, 35) the FH
    # value is unquantified, and the polygenic row still does not stand in
    out = _b([ldlr], [prs], sex="male", age=55)
    k = _keys(out)
    assert "carrier_fh" not in k and "prs_cad_statin" not in k
    assert any("Spencer 2022 prints QALYs and costs at screening ages 20 and 35"
               in str(e.get("reason")) for e in out["excluded"])


# M7: the HFE homozygote gate recognizes HGVS compound-heterozygote labels
@pytest.mark.parametrize("label,valued", [
    ("HFE C282Y homozygous", True), ("HFE C282Y/C282Y", True),
    ("HFE p.Cys282Tyr/p.His63Asp", False), ("HFE C282Y/H63D", False)])
def test_m7_hfe_gate(label, valued):
    row = {"kind": "coi", "gene": "HFE", "label": label,
           "condition": "Hereditary Hemochromatosis",
           "clinical_state": "recessive_affected", "coi_key": "Pathogenic",
           "econ_inert": True, "econ_status": "econ_needs_state_specific_pathway"}
    assert ("carrier_hh_male" in _keys(_b([row], sex="male", age=30))) == valued


# M8: a carrier value routes every present row of its gene out of the pools
def test_m8_no_pool_prices_the_gene_a_second_time():
    hom = {"kind": "coi", "gene": "HFE", "label": "HFE C282Y homozygous",
           "condition": "Hereditary Hemochromatosis",
           "clinical_state": "recessive_affected", "coi_key": "Pathogenic",
           "econ_inert": True, "econ_status": "econ_needs_state_specific_pathway"}
    iron = {"kind": "coi", "gene": "HFE", "label": "HFE iron overload risk",
            "coi_key": "IronOverload", "condition": "IronOverload",
            "econ_inert": False, "clinical_state": ""}
    out = _b([hom, iron], sex="male", age=30)
    assert "carrier_hh_male" in _keys(out) and not out["conditions"]


# M9: the malignant-hyperthermia carrier row competes for its decision
def test_m9_the_bennette_mh_row_is_reachable():
    # an EMHG-listed diagnostic variant (closure pass 2026-09-28: the MH value
    # needs one; an unnamed variant fails closed, tests/unit/test_closure_2026_09_28.py)
    row = {"kind": "coi", "gene": "RYR1", "label": "RYR1 pathogenic", "hgvs": "c.7300G>A",
           "clinical_state": "", "econ_inert": False, "coi_key": "Pathogenic"}
    out = _b([row], sex="male", age=45)
    k = _keys(out)
    # 2026-09-26: Bennette's 0.00174 is the death risk of an MH-SUSCEPTIBLE
    # carrier per surgery (Table 1), so its value is that context's,
    # reachable in the conditional ledger; the genome-first chain is expected
    cond = {c["decision"]: c for c in out["conditional"]}
    assert "carrier_mh_b45" in cond and "carrier_mh_b45" not in k
    assert cond["carrier_mh_b45"]["value_if_context"] > k["ryr1_anesthesia"]["nmb"]
    # the chain carries its strategy's own costs and the disclosure (worked
    # comparison, 2026-09-26): a valid negative for a genome-first carrier
    from tools import ryr1_worked_comparison as WC
    assert k["ryr1_anesthesia"]["nmb"] == pytest.approx(
        WC.engine_chain(45.0, "male", costs=True, disclosure=True)["nmb"], abs=1.0)
    assert "MH-susceptible" in cond["carrier_mh_b45"]["context"]
    # no value past 50, where the age-specific decision applies
    out60 = _b([row], sex="male", age=60)
    assert "carrier_mh_b45" not in {c["decision"] for c in out60["conditional"]}
    assert "ryr1_anesthesia" in _keys(out60)


# M2: between equally evidenced sources, the one whose age row is closest
def test_m2_the_closest_source_age_wins_a_tie():
    row = {"kind": "coi", "gene": "MLH1", "label": "MLH1 pathogenic",
           "coi_key": "Colorectal", "condition": "Colorectal",
           "econ_inert": False, "clinical_state": ""}
    assert "carrier_lynch" in _keys(_b([row], sex="female", age=30))
    # at 46 Bennette's row ranks below on its penetrance caveat before the
    # age tie-break is reached (review round 2, 2026-09-28); the tie-break
    # rule itself: equal evidence and caveats, the closer source age first
    out = _b([row], sex="female", age=46)
    # F6 (2026-10-23) selected the engine's age-conditional row at 46. Decision D-045 (2026-11-19): that row rests on the marginal-cost
    # fraction, now an assumption, so it is DEFAULT / ASSUMPTION and ranks below on evidence before any age tie-break is reached.
    # Selected carrier_lynch_mlh1_female -> carrier_lynch (the age-30 row carried to 46); the engine row and Bennette's are alternatives
    assert "carrier_lynch" in _keys(out) and "carrier_lynch_mlh1_female" not in _keys(out)
    assert _keys(out)["carrier_lynch"]["age_basis"]["class"] == "TRANSFERRED"
    assert {c["decision"] for c in out["alternatives"]} >= {"carrier_lynch_mlh1_female", "carrier_lynch_b45"}
    near = {"decision": "a", "status": MT.STATUS_MODELLED, "inputs": [], "_age_gap": 1.0}
    far = dict(near, decision="b", _age_gap=16.0)
    assert min((far, near), key=MT._model_rank) is near


# m1: polygenic expected values are not rescaled at the higher threshold
def test_m1_polygenic_rows_are_flagged_as_held_at_the_base_threshold():
    prs = {"kind": "prs", "prs_percentile": 95.0, "condition": "Type 2 Diabetes",
           "category": "Polygenic Risk",
           "finding": "Elevated Type 2 Diabetes polygenic risk"}
    out = MT.build(disease_rows=[], fwe_rows=[prs], pgx_table={},
                   evidence_haircut=lambda c: 1.0, wtp=1e5, test_cost=599.0,
                   age=45)
    assert out["at_alt_wtp"]["held_at_base_wtp"] == ["prs_t2d_prs"]


# ── round 2 (audit/heor_audit_round2_2026-09-26.md) ──────────────────────
def test_r2_m2_no_evidence_value_from_a_row_more_than_5_years_away():
    row = {"kind": "coi", "gene": "MLH1", "label": "MLH1 pathogenic",
           "coi_key": "Colorectal", "condition": "Colorectal",
           "econ_inert": False, "clinical_state": ""}
    for age in range(25, 61):
        for d in _b([row], sex="female", age=age)["decisions"]:
            if d["status"] in MT.EVIDENCE_SUPPORTED and d.get("age_at_identification"):
                assert abs(d["age_at_identification"] - age) <= 5, (age, d["decision"])


@pytest.mark.parametrize("pheno", ["Ultrarapid Metabolizer (UM)", "UM",
                                   "*17/*17", "Increased function",
                                   "Indeterminate"])
def test_r2_c1_phenotype_allowlist(pheno):
    fwe = [{"kind": "pgx", "gene": "CYP2C19", "drug": "clopidogrel",
            "finding": f"CYP2C19 {pheno} (clopidogrel)", "phenotype": pheno}]
    out = _b([], fwe, sex="male", age=55, planned_drugs=["clopidogrel"])
    assert not any("clopidogrel" in k for k in _keys(out))


@pytest.mark.parametrize("state", ["identity_blocked", "not_observed",
                                   "Dominant_Risk_Het ", "recessive_affected"])
def test_r2_c3_state_allowlist_for_dominant_carriers(state):
    row = {"kind": "coi", "gene": "BRCA2", "label": "BRCA2 x", "econ_inert": False,
           "clinical_state": state, "coi_key": "BreastOvarian",
           "condition": "BreastOvarian"}
    assert not any(k.startswith("carrier_hboc")
                   for k in _keys(_b([row], sex="female", age=30)))


def test_r2_the_decision_path_reads_state_too():
    vus = {"kind": "coi", "gene": "RYR1", "label": "RYR1 VUS", "econ_inert": False,
           "clinical_state": "uncertain", "coi_key": "Pathogenic"}
    assert not _b([vus], sex="male", age=55)["decisions"]


def test_r2_the_brca_scenario_is_only_on_brca_carrier_rows():
    prs = {"kind": "prs", "prs_percentile": 95.0, "condition": "Breast Cancer", "category": "Polygenic Risk",
           "finding": "Elevated breast cancer polygenic risk"}
    out = _b([], [prs], sex="female", age=45)
    assert not any(d.get("scenario") for d in out["decisions"])


def test_r2_a_carrier_value_owns_its_disease_across_genes():
    brca = {"kind": "coi", "gene": "BRCA1", "label": "BRCA1 pathogenic",
            "coi_key": "BreastOvarian", "condition": "BreastOvarian",
            "econ_inert": False, "clinical_state": ""}
    palb2 = dict(brca, gene="PALB2", label="PALB2 pathogenic")
    out = _b([brca, palb2], sex="female", age=30)
    assert "carrier_hboc" in _keys(out)
    assert not [c for c in out["conditions"] if c["condition"] == "BreastOvarian"]


def test_r2_a_womans_hfe_pool_row_is_not_dropped_by_the_male_only_value():
    hom = {"kind": "coi", "gene": "HFE", "label": "HFE C282Y homozygous",
           "condition": "Hereditary Hemochromatosis",
           "clinical_state": "recessive_affected", "coi_key": "Pathogenic",
           "econ_inert": True, "econ_status": "econ_needs_state_specific_pathway"}
    iron = {"kind": "coi", "gene": "HFE", "label": "HFE iron overload risk",
            "coi_key": "IronOverload", "condition": "IronOverload",
            "econ_inert": False, "clinical_state": ""}
    out = _b([hom, iron], sex="female", age=45)
    assert "carrier_hh_male" not in _keys(out)
    assert not any(e["label"] == "HFE iron overload risk"
                   and e["reason"] == MT.EXCL_BY_DECISION for e in out["excluded"])


def test_r2_cardiac_rows_need_their_condition():
    brugada = {"kind": "coi", "gene": "SCN5A", "label": "SCN5A pathogenic",
               "condition": "Brugada syndrome", "coi_key": "Pathogenic",
               "econ_inert": False, "clinical_state": ""}
    assert "carrier_lqt_b45" not in _keys(_b([brugada], sex="male", age=45))


def test_r2_chek2_is_decided_per_row_and_i157t_in_other_notations():
    ivs = {"kind": "coi", "gene": "CHEK2", "label": "CHEK2 c.470T>C",
           "clinical_state": "dominant_risk_het", "econ_inert": True,
           "econ_status": "econ_identity_not_verified", "coi_key": "Pathogenic"}
    assert [z["gene"] for z in _b([ivs], sex="female", age=35)["no_change_in_care"]] == ["CHEK2"]
    delc = {"kind": "coi", "gene": "CHEK2", "label": "CHEK2 c.1100delC",
            "clinical_state": "dominant_pathogenic_het", "econ_inert": False,
            "coi_key": "BreastOvarian", "condition": "Breast"}
    out = _b([ivs, delc], sex="female", age=35)
    assert not any(e["label"] == "CHEK2 c.1100delC"
                   and e["reason"] == MT.EXCL_NO_CHANGE_ROW for e in out["excluded"])


@pytest.mark.parametrize("label", ["HFE c.845G>A/c.187C>G", "HFE rs1800562/rs1799945"])
def test_r2_hfe_compound_heterozygote_in_other_notations(label):
    row = {"kind": "coi", "gene": "HFE", "label": label,
           "condition": "Hereditary Hemochromatosis",
           "clinical_state": "recessive_affected", "coi_key": "Pathogenic",
           "econ_inert": True, "econ_status": "econ_needs_state_specific_pathway"}
    assert "carrier_hh_male" not in _keys(_b([row], sex="male", age=30))


# ── round 4 (audit/heor_audit_round4_2026-09-26.md) ──────────────────────
def test_r4_a_predicted_variant_is_never_a_carrier_or_a_decision():
    for gene, lab in (("BRCA1", "predicted-pathogenic BRCA1 (chr17)"),
                      ("MLH1", "predicted-pathogenic MLH1 (chr3)"),
                      ("RYR1", "predicted-pathogenic RYR1 (chr19)")):
        row = {"kind": "coi", "gene": gene, "label": lab, "coi_key": "BreastOvarian",
               "condition": "BreastOvarian", "econ_inert": False,
               "clinical_state": "", "predictor_ppv": 0.2}
        out = _b([row], sex="female", age=45)
        assert not any(k.startswith("carrier_") or k.startswith("ryr1")
                       for k in _keys(out)), gene


def test_r4_interpolation_never_stretches_a_younger_row_over_an_older_person():
    row = {"kind": "coi", "gene": "BRCA1", "label": "BRCA1 pathogenic",
           "coi_key": "BreastOvarian", "condition": "BreastOvarian",
           "econ_inert": False, "clinical_state": ""}
    v = {a: _keys(_b([row], sex="female", age=a))["carrier_hboc"]["nmb"]
         for a in (30, 31, 38, 45)}
    assert v[30] > v[31] > v[38] > v[45]          # falls with age, no plateau


def test_r4_a_man_is_not_valued_from_a_breast_ovarian_pool():
    palb2 = {"kind": "coi", "gene": "PALB2", "label": "PALB2 pathogenic",
             "coi_key": "BreastOvarian", "condition": "BreastOvarian",
             "econ_inert": False, "clinical_state": "", "p_event": 0.4,
             "rrr": 0.5, "qaly": 1.0, "qaly_explicit": True, "intervention": 500.0}
    out = _b([palb2], sex="male", age=45)
    assert not out["conditions"]


def test_r4_a_low_confidence_call_is_never_evidence():
    fwe = [{"kind": "pgx", "gene": "CYP2C19", "drug": "clopidogrel",
            "finding": "CYP2C19 Intermediate Metabolizer (clopidogrel)",
            "phenotype": "Intermediate Metabolizer", "confidence": "low"}]
    out = _b([], fwe, sex="male", age=55, planned_drugs=["clopidogrel"])
    d = _keys(out)["clopidogrel"]
    assert d["status"] not in MT.EVIDENCE_SUPPORTED


def test_r4_a_measured_null_stays_a_measured_null_on_a_low_confidence_call():
    fwe = [{"kind": "pgx", "gene": "OPRM1", "drug": "naltrexone",
            "finding": "OPRM1 A118G (naltrexone)", "phenotype": "",
            "confidence": "low"}]
    out = _b([], fwe, sex="male", age=45)
    d = _keys(out).get("naltrexone")
    assert d is not None and d["status"] == MT.STATUS_NULL


def test_r4_a_phewas_finding_is_not_priced_as_a_decision_and_a_pool():
    lab = "Genetically predicted LDL (PheWAS)"
    fwe = [{"kind": "prs", "prs_percentile": 95.0, "category": "PheWAS", "condition": "lipid", "finding": lab}]
    dr = [{"kind": "coi", "label": lab, "coi_key": "CAD", "condition": "CAD",
           "econ_inert": False, "clinical_state": "", "p_event": 0.1, "rrr": 0.2,
           "qaly": 1.0, "qaly_explicit": True, "intervention": 100.0}]
    out = MT.build(disease_rows=dr, fwe_rows=fwe, pgx_table={},
                   evidence_haircut=lambda c: 1.0, wtp=1e5, test_cost=599.0,
                   alt_wtp=None, age=50)
    assert "prs_biomarker_lipids" in _keys(out) and not out["conditions"]


# ── round 5 (audit/heor_audit_round5_2026-09-26.md) ──────────────────────
def test_r5_p1_a_pool_prices_only_the_penetrance_reachable_in_the_horizon():
    from econ.value_of_information import _collect
    cvr = {"available": True, "buckets": {"actionable": [
        {"gene": "PALB2", "condition": "Breast cancer", "category": "cancer",
         "clinical_significance": "Pathogenic"}]}}
    rows = _collect({}, cvr, None)
    v, pooled = {}, {}
    for age in (25, 45, 60, 75):
        out = MT.build(disease_rows=rows, fwe_rows=[], pgx_table={},
                       evidence_haircut=lambda c: 1.0, wtp=1e5, test_cost=599.0,
                       alt_wtp=None, sex="female", age=age)
        pooled[age] = sum(c["nmb"] for c in out["conditions"])
        v[age] = {d["decision"]: d["nmb"] for d in out["decisions"]}
    # 2026-09-26: PALB2 in women is priced by its natural-history carrier
    # value (econ/palb2_surveillance), which replaces the breast pool, so no
    # pool prices a lifetime risk in one decade at any age. The value exists
    # where Lowry 2022 prints an MRI start (identification at 25-40), and is
    # refused, never extrapolated, above it.
    assert all(x == 0 for x in pooled.values())
    assert "carrier_palb2_surveillance" in v[25]
    assert all("carrier_palb2_surveillance" not in v[a] for a in (45, 60, 75))


def test_r5_s1_sex_is_inferred_from_calls_not_rows():
    import pandas as pd
    from core.qc import SEX_NOT_DETERMINABLE, run_qc
    def df(chroms, genos):
        return pd.DataFrame({"chrom": chroms, "pos": range(len(chroms)), "genotype": genos},
                            index=pd.Index([f"rs{i}" for i in range(len(chroms))], name="rsid"))
    male_no_y = df(["X"] * 50, ["AA"] * 50)
    assert run_qc(male_no_y)["inferred_sex"].startswith("unknown")
    # round 6: heterozygous Y calls are mis-mapping, not maleness
    fem_mismapped = df(["Y"] * 150 + ["X"] * 30, ["AG"] * 150 + ["AG", "AA", "AG"] * 10)
    assert run_qc(fem_mismapped)["inferred_sex"] == "female"
    # an rsID-less genome back-fills ~50 chrY sites: 50 hemizygous calls = male
    rsidless_male = df(["Y"] * 50 + ["X"] * 10, ["A"] * 50 + ["AA"] * 10)
    assert run_qc(rsidless_male)["inferred_sex"] == "male"
    # one PAR-free het among a handful of X calls is not enough to read female
    few = df(["X"] * 5, ["AG", "AA", "AA", "AA", "AA"])
    assert run_qc(few)["inferred_sex"].startswith("unknown")


def test_r5_i2_brand_names_reach_the_decisions():
    from pipeline import intake_drugs
    assert intake_drugs("Plavix, Coumadin, Zyloprim") == [
        "clopidogrel", "warfarin", "allopurinol"]



# ── round 6 (audit/heor_audit_round6_2026-09-26.md) ──────────────────────
@pytest.mark.parametrize("gene,p", [("PALB2", 0.35), ("MSH6", 0.17), ("PMS2", 0.11)])
def test_r6_f1_the_window_risk_never_exceeds_the_quote(gene, p):
    from econ.penetrance_horizon import to_horizon
    for age in range(18, 70):
        for T in (5, 10, 20, 50):
            ph, _ = to_horizon(gene, p, T, age)
            assert ph is not None and ph <= p + 1e-12, (gene, age, T)


def test_r6_f6_both_engines_price_the_same_pool():
    import econ.health_economics as he
    from econ.value_of_information import analyze_value_of_information
    cvr = {"available": True, "buckets": {"actionable": [
        {"gene": "PALB2", "condition": "Breast cancer", "category": "cancer",
         "clinical_significance": "Pathogenic", "zygosity": "heterozygous"}]}}
    econ = he.analyze_health_economics({"pgx_summary": {}}, None,
                                       clinical_variants_result=cvr)
    for sex, age in (("female", 45), ("female", 80), ("male", 45), ("female", None)):
        v = analyze_value_of_information(economics_result=econ,
                                         clinical_variants_result=cvr,
                                         person={"sex": sex, "age": age},
                                         input_type="wgs", n_mc=50, seed=1)
        ref = sum(c.get("inmb", 0) for c in v["pooled_economics"].get("conditions", []))
        if age is None:
            assert ref == 0          # the reference case fails closed without an age
            continue
        mod = sum(c["nmb"] for c in v["modeled_total"]["conditions"])
        assert abs(ref - mod) <= 1, (sex, age, ref, mod)
        if sex == "male" or age == 80:
            assert ref == 0


def test_r6_s2_sex_specific_panels_are_not_valued_with_sex_unresolved():
    rows = [{"kind": "prs", "prs_percentile": 95.0, "condition": "Breast Cancer", "category": "Polygenic Risk",
             "finding": "Elevated breast cancer polygenic risk"},
            {"kind": "prs", "prs_percentile": 95.0, "condition": "Prostate Cancer", "category": "Polygenic Risk",
             "finding": "Elevated prostate cancer polygenic risk"}]
    out = MT.build(disease_rows=[], fwe_rows=rows, pgx_table={},
                   evidence_haircut=lambda c: 1.0, wtp=1e5, test_cost=599.0,
                   alt_wtp=None, sex=None, age=50)
    assert not any(k in _keys(out) for k in ("prs_breast_prs", "prs_prostate_prs"))
    her = MT.build(disease_rows=[], fwe_rows=rows, pgx_table={},
                   evidence_haircut=lambda c: 1.0, wtp=1e5, test_cost=599.0,
                   alt_wtp=None, sex="female", age=50)
    assert "prs_breast_prs" in _keys(her) and "prs_prostate_prs" not in _keys(her)
