# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The four economist models: arithmetic, registry agreement and engine behavior."""
from __future__ import annotations

import contextlib
import io
import itertools

import pytest

import econ.health_economics as he
import econ.value_of_information as voi
from econ import modeled_total as MT
from econ import pediatric_models as pm
from econ.parameters import params as _params
from risk import pediatric_registry as pr
from risk.clinical_variants import _classify

_WTP = _params.value("wtp_per_qaly")      # the one threshold, in the price year (2026) dollars (D-038): 118,891.36, was 100,000


def _age_for(calc: dict) -> float:
    """Birth. A registry value is per carrier identified at birth and stands only to the age its own model states (data/pediatric_registry/
    age_rules.json, final audit R2 F1), so the mechanics tests run the newborn the value is built for; the ages are tested in
    test_pediatric_age_rules.py."""
    return 0.0


def _allowed_allele(gene):
    """(chrom, pos, ref, alt) of the first allowlisted allele of a row gated on an allowlist (allele_include: MEN2), else the generic C>T."""
    for c in pr.load()["conditions"]:
        k = c["calculation"]
        if gene in (k.get("genes") or ()) and k.get("allele_include"):
            ch, pos, ref, alt = sorted(k["allele_include"])[0].split("-")
            return ch, int(pos), ref, alt
    return "1", 100, "C", "T"


def _run(gene, cond, age, zyg="heterozygous", mc="", sex="female"):
    """`mc`: ClinVar's molecular consequence, for a row whose gate reads it (lof_only: COL2A1 Stickler type 1). `sex`: a boys-only row
    (hereditary hemochromatosis, 2026-10-13) is run for a boy."""
    ch, pos, ref, alt = _allowed_allele(gene)
    v = {"chrom": ch, "pos": pos, "ref": ref, "alt": alt, "gene": gene, "condition": cond,
         "significance": "Pathogenic", "stars": 3, "vc": "SNV", "is_vus": False, "zygosity": zyg, "mc": mc}
    with contextlib.redirect_stdout(io.StringIO()):
        cvr = _classify([v], 1000, sex)
        econ = he.analyze_health_economics({}, None, clinical_variants_result=cvr, person={"sex": sex, "age": age})
        r = voi.analyze_value_of_information(econ, cvr, None, input_type="wgs", n_mc=40, seed=1,
                                             person={"sex": sex, "age": age})
    return r["modeled_total"]


def _ids(mt, key="decisions"):
    return {x["decision"]: x for x in mt.get(key, [])}


def test_annuity_matches_the_closed_form():
    assert pm.annuity(1) == pytest.approx(1 / 1.03)
    assert pm.annuity(70) == pytest.approx((1 - 1.03 ** -70) / 0.03)


def test_base_case_arithmetic():
    q, c = pm.retinoblastoma(pm.RB_BASE)
    # death_preventable_share 0.62 (Yeh 2021), surveillance 59,313 and confirmation 362.56 since the 2026-10-12 research (were 0.5, 12,000, 500);
    # qaly_loss_per_enucleation 1.07 since decision D-010 (was an assumed 2.0)
    assert q == pytest.approx(0.75 * (0.503 * 1.07 + 0.044 * 0.62 * 25.0))
    assert c == pytest.approx(59_313.0 + 362.56)
    q, c = pm.ctx(pm.CTX_BASE)
    # counseling 82542 + 99204 since batch 2 (was 500); a child's dose by weight since decision D-017: one 250 mg tablet a day at ages
    # 5-9, two at 10-13, the adult 750 mg from 14 (it was the adult dose from 5)
    third, two_thirds, adult = (pm.annuity(10) - pm.annuity(5)), (pm.annuity(14) - pm.annuity(10)), (pm.annuity(32) - pm.annuity(14))
    assert q == pm.CTX_BASE["qaly_gain"]["value"] and c == pytest.approx(697_663.0 * (third / 3 + two_thirds * 2 / 3 + adult) + 201.45)


@pytest.mark.parametrize("name,key,lo,hi", [("retinoblastoma", "surveillance_cost", 5_000.0, 300_000.0),
                                            ("long_qt", "surveillance_cost_year", 0.0, 30_000.0),
                                            ("ctx", "annual_price", 10_000.0, 856_000.0)])   # about $24,500 since the weight-based child dose (D-017); $19,000 since qaly_gain 3.4 -> 3.0 (2026-10-30)
def test_a_break_even_is_where_net_benefit_is_zero(name, key, lo, hi):
    fn, base, _ = pm.MODELS[name]
    x = pm.breakeven(name, key, lo, hi)
    assert x is not None
    assert pm.nmb(*pm.evaluate(name, pm.with_(base, **{key: x}))) == pytest.approx(0.0, abs=1.0)   # restated, as breakeven is


def test_the_registry_slots_equal_the_model():
    doc = pr.load()
    for rank, slot in pm.slots().items():
        calc = next(c for c in doc["conditions"] if c["original_rank"] == rank)["calculation"]
        assert calc["outputs"]["incremental_qaly"] == slot["outputs"]["incremental_qaly"]
        assert calc["outputs"]["incremental_cost"] == slot["outputs"]["incremental_cost"]
        assert calc["status"] in ("modeled", "modelled_not_wired")
        assert {a["name"] for a in calc["assumptions"]} == {q["name"] for q in calc["parameters"] if q["tier"] == "assumption"}
    assert pr.problems(doc) == []


def test_retinoblastoma_child_is_priced_as_research_and_adult_is_not():
    mt = _run("RB1", "Retinoblastoma", 0.0)
    d = _ids(mt)["carrier_ped_ped044"]
    assert d["status"] == "EXPECTED / MODELED" and mt["evidence_supported_value"] == 0.0
    assert d["nmb"] == pytest.approx(round(0.75 * (0.503 * 1.07 + 0.044 * 0.62 * 25.0), 4) * _WTP, abs=1)   # full coverage: no cost charged to the person; 108,809.37 (was 91,520.00 at 100,000)
    assert "carrier_ped_ped044" not in _ids(_run("RB1", "Retinoblastoma", 40))


def test_msud_is_a_priced_zero_that_says_why():
    """Decision D-015: classic MSUD is diagnosed by newborn screening before the report, so the row stays, at $0 value and $0 cost, with
    the reason; it is neither dropped nor a bare zero."""
    d = _ids(_run("BCKDHA", "Maple_syrup_urine_disease", 0.1, zyg="homozygous"))["carrier_ped_ped107"]
    assert d["nmb"] == 0.0 and d["payer_cost"] == 0.0 and d["nmb_full_cost"] == 0.0 and d["status"] == "EXPECTED / MODELED"
    assert "valued at zero" in d["note"] and "diagnosed by newborn screening" in d["note"]
    assert "carrier_ped_ped107" not in _ids(_run("BCKDHA", "Maple_syrup_urine_disease", 0.1))     # one allele: a carrier, not priced

def test_long_qt_child_is_priced_without_a_contradicting_pediatric_refusal():
    mt = _run("KCNQ1", "Long_QT_syndrome_1", 0.0)
    assert "carrier_ped_ped005" in _ids(mt)
    assert not [e for e in mt["excluded"] if e.get("code") == MT.CODE_PEDIATRIC]
    adult = _run("KCNQ1", "Long_QT_syndrome_1", 40)
    assert "carrier_lqt_b45" in _ids(adult, "conditional") and not _ids(adult)


def test_neonatal_diabetes_prices_the_activating_genes_not_hyperinsulinism():
    assert "carrier_ped_ped099" in _ids(_run("KCNJ11", "Permanent_neonatal_diabetes_mellitus", 0.0))
    assert "carrier_ped_ped099" not in _ids(_run("ABCC8", "Hyperinsulinism", 0.0))


# Verbatim CLNDN strings from the distilled public ClinVar table (GRCh38): ClinVar joins every submitter's trait, so real records rarely name one.
_CHI_LOF_CLNDN = [
    # ABCC8 c.25G>T p.Glu9Ter (VCV 3599432): truncating, cannot activate the channel, yet names permanent neonatal diabetes 3
    ("ABCC8", "Hereditary_hyperinsulinism|Type_2_diabetes_mellitus|Leucine-induced_hypoglycemia|Diabetes_mellitus,_permanent_neonatal_3|"
              "Diabetes_mellitus,_transient_neonatal,_2|Hyperinsulinemic_hypoglycemia,_familial,_1"),
    # KCNJ11 c.100C>T p.Arg34Cys: a hyperinsulinism allele whose record also names neonatal and type 2 diabetes
    ("KCNJ11", "Familial_hyperinsulinism|Monogenic_diabetes|not_provided|Permanent_neonatal_diabetes_mellitus|Diabetes_mellitus,_transient_neonatal,_3|"
               "Hyperinsulinemic_hypoglycemia,_familial,_2|Permanent_neonatal_diabetes_mellitus_1|Type_2_diabetes_mellitus"),
]
_ACTIVATING_CLNDN = [
    # KCNJ11 c.602G>A p.Arg201His, the commonest activating allele: its record carries the trait "Hyperinsulinemia", which is not a CHI disease name
    ("KCNJ11", "Diabetes_mellitus,_permanent_neonatal_2|KCNJ11-related_disorder|not_provided|Neonatal_diabetes_mellitus|Permanent_neonatal_diabetes_mellitus|"
               "Diabetes_mellitus,_transient_neonatal,_3|Neonatal_insulin-dependent_diabetes_mellitus|Hyperinsulinemia"),
    # KCNJ11 c.175G>A p.Val59Met (DEND)
    ("KCNJ11", "Diabetes_mellitus,_permanent_neonatal_2|Transitory_neonatal_diabetes_mellitus|not_provided|Neonatal_diabetes_mellitus|"
               "Permanent_neonatal_diabetes_mellitus|Neonatal_insulin-dependent_diabetes_mellitus"),
    # ABCC8 c.638T>G p.Leu213Arg
    ("ABCC8", "Diabetes_mellitus,_permanent_neonatal_3|Permanent_neonatal_diabetes_mellitus"),
]


@pytest.mark.parametrize("gene,cond", _CHI_LOF_CLNDN)
def test_a_heterozygous_hyperinsulinism_allele_naming_diabetes_is_not_priced_as_neonatal_diabetes(gene, cond):
    """THE MECHANISM GATE (groupC F1). A healthy heterozygous carrier of a recessive loss-of-function CHI allele (about 1 in 350 births) fired the
    activating neonatal-diabetes row because the record's joined trait list also names diabetes."""
    mt = _run(gene, cond, 0.1)
    assert not [d for d in {**_ids(mt), **_ids(mt, "conditional")} if d.startswith("carrier_ped_ped099")]


@pytest.mark.parametrize("gene,cond", _ACTIVATING_CLNDN)
def test_an_activating_neonatal_diabetes_allele_with_a_real_trait_list_is_still_priced(gene, cond):
    assert "carrier_ped_ped099" in _ids(_run(gene, cond, 0.1))


def _run_alleles(gene, alleles, age=0.1):
    """_run for several findings of one gene: (pos, ref, alt, CLNDN, stars[, ClinVar MC]), all heterozygous."""
    vs = [{"chrom": "11", "pos": a[0], "ref": a[1], "alt": a[2], "gene": gene, "condition": a[3], "significance": "Pathogenic",
           "stars": a[4], "vc": "SNV" if len(a[1]) == len(a[2]) else "Deletion", "is_vus": False, "zygosity": "heterozygous",
           "mc": a[5] if len(a) > 5 else ""}
          for a in alleles]
    with contextlib.redirect_stdout(io.StringIO()):
        cvr = _classify(vs, 1000, "female")
        econ = he.analyze_health_economics({}, None, clinical_variants_result=cvr, person={"sex": "female", "age": age})
        r = voi.analyze_value_of_information(econ, cvr, None, input_type="wgs", n_mc=40, seed=1, person={"sex": "female", "age": age})
    mt = r["modeled_total"]
    return {**_ids(mt), **_ids(mt, "conditional")}


_PED099_LOF = [
    # KCNJ11 frameshift duplication (17387735 A>AG) and c.123del p.Cys42fs: a frameshift cannot activate the channel, whatever the record names
    ("KCNJ11", [(17387735, "A", "AG", "Permanent_neonatal_diabetes_mellitus", 1)]),
    ("KCNJ11", [(17387968, "AG", "A", "Permanent_neonatal_diabetes_mellitus", 1)]),
    # ABCC8 c.580A>T p.Arg194Ter: its record names only type 2 diabetes, which is not neonatal diabetes
    ("ABCC8", [(17461824, "T", "A", "Type_2_diabetes_mellitus", 1)]),
]


@pytest.mark.parametrize("gene,alleles", _PED099_LOF)
def test_a_frameshift_or_a_type_2_diabetes_record_is_not_priced_as_neonatal_diabetes(gene, alleles):
    assert not [d for d in _run_alleles(gene, alleles) if d.startswith("carrier_ped_ped099")]


def test_an_in_frame_deletion_naming_neonatal_diabetes_is_still_priced():
    """The length rule refuses frameshifts only: ABCC8 17427887 ATGT>A removes one codon."""
    assert "carrier_ped_ped099" in _run_alleles("ABCC8", [(17427887, "ATGT", "A", "Diabetes_mellitus,_permanent_neonatal_3", 1)])


@pytest.mark.parametrize("first", [(17476752, "C", "A", _CHI_LOF_CLNDN[0][1], 2),             # p.Glu9Ter, hyperinsulinism record
                                   (17461800, "AG", "A", "Diabetes_mellitus,_permanent_neonatal_3", 2)])   # a frameshift
def test_a_refused_first_allele_does_not_hide_an_activating_second_allele(first):
    """Findings are ranked by review stars and the candidate row is the first; ABCC8 p.Leu213Arg behind it must still fire the row."""
    assert "carrier_ped_ped099" in _run_alleles("ABCC8", [first, (17461767, "A", "C", _ACTIVATING_CLNDN[2][1], 1)])


def test_a_nonsense_allele_whose_record_names_neonatal_diabetes_is_refused_by_its_clinvar_consequence():
    """KCNJ11 c.937C>T p.Gln313Ter (GRCh38 17387155 G>A): its record names only permanent neonatal diabetes and it is an SNV, so neither
    the tokens nor the length rule can see it; ClinVar's MC (distilled since 2026-10-09) says nonsense."""
    nonsense = (17387155, "G", "A", "Permanent_neonatal_diabetes_mellitus", 1, "nonsense")
    assert not [d for d in _run_alleles("KCNJ11", [nonsense]) if d.startswith("carrier_ped_ped099")]
    # the same record read as missense fires: the consequence, not the position, refuses it
    assert "carrier_ped_ped099" in _run_alleles("KCNJ11", [nonsense[:5] + ("missense_variant",)])
    # a splice-donor consequence on another transcript also refuses (the error is toward no value)
    splice = (17461767, "A", "C", _ACTIVATING_CLNDN[2][1], 1, "missense_variant,splice_donor_variant")
    assert not [d for d in _run_alleles("ABCC8", [splice]) if d.startswith("carrier_ped_ped099")]


def test_a_ctx_child_is_dosed_by_weight_in_whole_tablets():
    """Decision D-017: up to 15 mg/kg/day in whole 250 mg tablets at the median weight (EU label), the adult 750 mg as a ceiling."""
    shares = [pm._ctx_dose_share(a, 15.0) for a in range(19)]
    assert shares[5] == shares[9] == pytest.approx(1 / 3) and shares[10] == shares[13] == pytest.approx(2 / 3) and shares[14:] == [1.0] * 5
    assert all(a <= b for a, b in itertools.pairwise(shares)) and max(shares) == 1.0
    assert pm._ctx_dose_share(2, 15.0) == pytest.approx(15.0 * pm.CTX_CHILD_WEIGHT_KG[2] / 750.0)      # below one tablet: the exact dose
    assert pm._ctx_dose_share(30, 5.0) == 1.0                                                         # an adult takes the adult dose

def test_ctx_is_shown_in_the_conditional_ledger_and_in_no_total():
    mt = _run("CYP27A1", "Cerebrotendinous_xanthomatosis", 0.0, "homozygous")
    c = _ids(mt, "conditional")["carrier_ped_ped048"]
    assert c["in_total"] is False and c["value_if_context"] == pytest.approx(pm.CTX_BASE["qaly_gain"]["value"] * _WTP, abs=1)   # 356,674.08 (was 300,000)
    payer = [i for i in c["inputs"] if i["name"].startswith("payer cost per carrier")]
    assert payer and payer[0]["value"] > 8_000_000           # the cost is recorded, not charged (11.0 million before D-017)
    assert mt["research_value"] == 0 and mt["evidence_supported_value"] == 0.0


def test_apc_child_is_priced_and_the_adult_keeps_the_searched_reason():
    mt = _run("APC", "Familial_adenomatous_polyposis_1", 0.0)
    assert "carrier_ped_ped027" in _ids(mt)
    adult = _run("APC", "Familial_adenomatous_polyposis_1", 45)
    assert not _ids(adult)
    (e,) = [x for x in adult["excluded"] if x["label"].startswith("APC")]
    assert e["reason"].startswith("evidence insufficient after a search")


def test_cpvt_ryr2_child_is_priced_as_research():
    mt = _run("RYR2", "Catecholaminergic_polymorphic_ventricular_tachycardia", 0.0)
    d = _ids(mt)["carrier_ped_ped035"]
    assert d["status"] == "EXPECTED / MODELED" and d["nmb"] == pytest.approx(round(pm.cpvt(pm.CPVT_BASE)[0], 4) * _WTP, abs=5)   # 4,826.99 (was 4,060)
    assert any(i["name"].startswith("payer cost per carrier") and i["value"] > 20_000 for i in d["inputs"])


def test_glut1_child_is_priced_and_xlh_is_modelled_but_not_wired():
    assert "carrier_ped_ped058" in _ids(_run("SLC2A1", "Glucose_transporter_type_1_deficiency", 0.0))
    assert not [k for k in _ids(_run("PHEX", "Hypophosphatemic_rickets_X-linked_dominant", 0.0)) if k == "carrier_ped_ped052"]


def test_wilson_homozygote_and_vhl_carrier_children_are_priced():
    w = _ids(_run("ATP7B", "Wilson_disease", 0.0, "homozygous"))
    assert "carrier_ped_ped064" in w and w["carrier_ped_ped064"]["status"] == "EXPECTED / MODELED"
    assert "carrier_ped_ped064" not in _ids(_run("ATP7B", "Wilson_disease", 0.0))     # a carrier is not affected
    assert "carrier_ped_ped070" in _ids(_run("VHL", "Von_Hippel-Lindau_syndrome", 0.0))


@pytest.mark.parametrize("name", sorted(pm.MODELS))
def test_psa_is_reproducible_and_its_shares_sum_to_one(name):
    a, b = pm.psa(name, n=400), pm.psa(name, n=400)
    assert a == b
    assert 0.0 <= a["prob_positive"] <= 1.0 and a["p2_5"] <= a["mean_nmb"] <= a["p97_5"]
    assert sum(a["variance_share"].values()) == pytest.approx(1.0, abs=0.01)


def test_individual_and_payer_views_are_both_reported():
    r = pm.run()["glut1"]
    assert r["cost_to_individual"] > 0 and r["payer_cost"] != r["cost_per_carrier"]                     # food is the household's; the rest is covered
    # qaly_per_carrier is rounded to 4 places, which alone moves QALY x the threshold by up to $6 (118,891 x 0.00005)
    assert r["nmb_individual"] == pytest.approx(r["qaly_per_carrier"] * _WTP - r["cost_to_individual"], abs=6)
    assert pm.run()["ctx"]["cost_to_individual"] == 0 and pm.run()["ctx"]["payer_cost"] > 8_000_000   # 11.0 million before the weight-based child dose (D-017)


def test_dravet_is_priced_for_the_severe_phenotype_only():
    assert "carrier_ped_ped039" in _ids(_run("SCN1A", "Developmental_and_epileptic_encephalopathy,_6", 0.0))
    assert "carrier_ped_ped039" not in _ids(_run("SCN1A", "Generalized_epilepsy_with_febrile_seizures_plus,_type_2", 0.0))


def test_tsc_child_is_priced_and_the_adult_keeps_the_searched_reason():
    assert "carrier_ped_ped019" in _ids(_run("TSC2", "Tuberous_sclerosis_syndrome", 0.0))
    adult = _run("TSC2", "Tuberous_sclerosis_syndrome", 45)
    assert "carrier_ped_ped019" not in _ids(adult)
    (e,) = [x for x in adult["excluded"] if x["label"].startswith("TSC2")]
    assert e["reason"].startswith("evidence insufficient after a search")


def test_every_wired_row_is_cited_and_reports_the_payer_apart():
    doc = pr.load()
    wired = [c for c in doc["conditions"] if c["calculation"].get("status") == "modeled"]
    assert len(wired) == 58                  # 11 researched models + 39 analyst scenarios + 6 of the 8 added 2026-10-07 (CHI, PDE held 2026-10-09) + COL2A1 Stickler (2026-10-12) + hereditary hemochromatosis ped111 (2026-10-13, the registry's 111th condition)
    for c in wired:
        k = c["calculation"]
        inh = k.get("inheritance") or c["pathway"]["inheritance"]
        # a model whose genes are different diseases is priced PER GENE: one row each, never an averaged row
        for gene in (list(k["by_gene"]) if k.get("by_gene") else [k["genes"][0]]):
            cond = (k["require_tokens"][0].title() if k.get("require_tokens") else c["condition"]).replace(" ", "_")
            # a single-heterozygote slot (SMA since 2026-10-13: the other SMN1 allele is a deletion short reads cannot see) is run heterozygous
            zyg = "homozygous" if inh == "AR" and not k.get("single_heterozygote") else "heterozygous"
            mt = _run(gene, cond, _age_for(k), zyg, "nonsense" if (k.get("lof_only") or k.get("null_genotype_only")) else "", k.get("sex") or "female")
            key = f"carrier_ped_{c['id']}_{gene.lower()}" if k.get("by_gene") else f"carrier_ped_{c['id']}"
            row = {**_ids(mt), **_ids(mt, "conditional")}.get(key)
            if gene in (k.get("gene_not_wired") or {}):
                assert row is None, (c["id"], key, "a gene row held out of the engine is priced")
                continue
            assert row is not None, (c["id"], key)
            assert row["perspective"].startswith("the ") and "payer_cost" in row and row["citations"], c["id"]
            assert any(i["name"].startswith("payer cost per carrier") for i in row["inputs"]), c["id"]
            assert all(x["url"] for x in row["citations"]), c["id"]
        if k.get("by_gene"):
            assert f"carrier_ped_{c['id']}" not in {**_ids(mt), **_ids(mt, "conditional")}, f"{c['id']}: an averaged row is still emitted"
    pv = {x["decision"]: x for x in mt["payer_view"]}
    assert pv and all("never" in x["note"] or x["note"] for x in pv.values())


def test_sickle_and_beta_thalassemia_are_one_ledger():
    both = _ids(_run("HBB", "Sickle_cell_disease_and_beta_thalassemia", 0.0, "homozygous"))
    assert "carrier_ped_ped010" in both and "carrier_ped_ped090" not in both
    thal = _ids(_run("HBB", "Beta_thalassemia", 0.0, "homozygous"))
    assert "carrier_ped_ped090" in thal and "carrier_ped_ped010" not in thal


def test_the_rendered_section_shows_the_consumer_value_with_the_payer_cost_and_links():
    from report.renderers import render_modeled_total_section
    from tests.unit.test_audit_regressions_round7 import _run as payload_run
    _econ, r, p = payload_run("TP53", "female", 0)
    html = render_modeled_total_section(p)
    assert "Insurer's cost, not charged" in html                         # TP53 now has a researched model: the payer cost is shown apart
    _econ, r, p = payload_run("RB1", "female", 0.0)
    mt = r["modeled_total"]
    d = _ids(mt)["carrier_ped_ped044"]
    html = render_modeled_total_section(p)
    assert f"${d['nmb']:,.0f}" in html
    assert "Insurer's cost, not charged" in html and "pubmed.ncbi.nlm.nih.gov" in html
    assert mt["payer_view"][0]["decision"] == "carrier_ped_ped044" and mt["payer_view"][0]["in_consumer_total"] is True


# ── defensibility guards, applied to EVERY model ─────────────────────────
_TIERS = {"published", "proxy_published", "derived", "assumption"}

#: Models whose inconsistencies are knowingly accepted: none. (The eight found when these guards were first applied were repaired in
#: econ/pediatric_models.py `_repair_ranges`; add a model here only with a written reason, and strict xfail will force its removal.)
_OLD_RANGE_DEFECTS: dict = {}
_OLD_TIER_DEFECTS: dict = {}


def _names(defects):
    return [pytest.param(n, marks=pytest.mark.xfail(strict=True, reason=defects[n])) if n in defects else n
            for n in sorted(pm.MODELS)]


@pytest.mark.parametrize("name", _names(_OLD_TIER_DEFECTS))
def test_every_parameter_has_a_valid_tier_and_every_non_assumption_cites_a_source(name):
    """A parameter tagged published/derived/proxy must name a PMID or web source in its basis; an untagged or
    uncited number is exactly what a reviewer will ask about."""
    _fn, base, _rank = pm.MODELS[name]
    bad = []
    for k, p in base.items():
        if p["tier"] not in _TIERS:
            bad.append(f"{k}: tier {p['tier']!r}")
        elif p["tier"] != "assumption" and not pm.sources_of(p["basis"]):
            bad.append(f"{k}: {p['tier']} with no PMID/web source in its basis")
        if not str(p["basis"]).strip():
            bad.append(f"{k}: empty basis")
    assert not bad, bad


@pytest.mark.parametrize("name", _names(_OLD_RANGE_DEFECTS))
def test_ranges_bracket_the_base_case_and_the_psa_sits_inside_the_one_way(name):
    """A one-way or PSA range that excludes its own base case is a typo; a PSA range wider than the one-way range
    contradicts the two sensitivity displays."""
    _fn, base, _rank = pm.MODELS[name]
    one_way = {k: (lo, hi) for k, lo, hi in pm.RANGES[name]}
    for k, lo, hi in pm.RANGES[name]:
        lo, hi = min(lo, hi), max(lo, hi)
        assert lo - 1e-12 <= base[k]["value"] <= hi + 1e-12, f"{name}.{k}: base outside the one-way range"
    for k, lo, hi in pm.PSA_RANGES[name]:
        lo, hi = min(lo, hi), max(lo, hi)
        assert k in base, f"{name}: PSA range for unknown parameter {k}"
        assert lo - 1e-12 <= base[k]["value"] <= hi + 1e-12, f"{name}.{k}: base outside the PSA range"
        if k in one_way:
            olo, ohi = min(one_way[k]), max(one_way[k])
            assert olo - 1e-9 <= lo and hi <= ohi + 1e-9, f"{name}.{k}: PSA range wider than the one-way range"


# ── price years ──────────────────────────────────────────────────────────
import re as _re

_COST_NAME = _re.compile(r"cost|price|fee|saving|_pv$|^tx_|spend|charge|^c_", _re.I)


@pytest.mark.parametrize("name", sorted(pm.PRICE_YEARS))
def test_every_cost_in_a_restated_model_states_its_price_year_or_records_that_it_is_unstated(name):
    _fn, base, _rank = pm.MODELS[name]
    unstated = set(pm.PRICE_YEAR_UNSTATED.get(name, ()))
    loose = [k for k, p in base.items()
             if _COST_NAME.search(k) and isinstance(p["value"], (int, float)) and abs(p["value"]) >= 20
             and "price_year" not in p and k not in unstated]
    assert not loose, f"{name}: cost parameters with no price year and no recorded reason: {loose}"
    for k in unstated:
        assert "price_year" not in base[k], f"{name}.{k} is listed as unstated but carries a year"


def test_restatement_moves_a_cost_by_the_published_index_and_leaves_the_stored_value():
    from econ.modeled_total import CPI_MEDICAL_CARE
    _fn, base, _ = pm.MODELS["tp53"]
    r = pm.restate(base)
    assert base["surv_cost_0_17"]["value"] == 2279.0                      # the number printed in the source
    # restated to COST_YEAR (2026, D-038), no longer 2024: 2015 -> 2026 is x1.3263 (it was 2015 -> 2024, x1.2621)
    assert r["surv_cost_0_17"]["value"] == pytest.approx(2279.0 * CPI_MEDICAL_CARE[pm.COST_YEAR] / CPI_MEDICAL_CARE[2015])
    assert r["uptake_child"]["value"] == base["uptake_child"]["value"]    # non-costs untouched


def test_an_uncovered_price_year_is_an_error_not_a_silent_one():
    with pytest.raises(ValueError):
        pm.cost_factor(1985)
    # COST_YEAR is 2026 (D-038): a 2026 cost is not moved, a year with no stated year is not moved, and 2024 -> 2026 is x1.05095
    # (it was 2024 that was the identity, and 2025-2026 that were left unrestated because the index ended at 2024)
    from econ.modeled_total import CPI_MEDICAL_CARE
    assert pm.cost_factor(None) == 1.0 and pm.cost_factor(2026) == 1.0
    assert pm.cost_factor(2024) == pytest.approx(CPI_MEDICAL_CARE[2026] / CPI_MEDICAL_CARE[2024]) == pytest.approx(1.05095, abs=1e-5)


def test_a_per_gene_row_charges_the_individual_the_same_way_a_single_row_does():
    """Round-2 review: per-gene rows once put the PAYER cost into the person's net benefit, so a SUFU child showed a negative consumer value
    beside the text 'insurer's cost, not charged', while every single-row model charged the individual nothing."""
    doc = pr.load()
    for c in doc["conditions"]:
        k = c["calculation"]
        if k.get("status") != "modeled" or not k.get("by_gene"):
            continue
        for gene in k["by_gene"]:
            mt = _run(gene, c["condition"].replace(" ", "_"), _age_for(k), "heterozygous", "nonsense" if (k.get("lof_only") or k.get("null_genotype_only")) else "")
            row = {**_ids(mt), **_ids(mt, "conditional")}.get(f"carrier_ped_{c['id']}_{gene.lower()}")
            if gene in (k.get("gene_not_wired") or {}):
                assert row is None, (c["id"], gene)
                continue
            assert row is not None, (c["id"], gene)
            # the engine states every cost in its own price year, restating the registry's dollars once from the registry's cost year
            # (since D-038 both are 2026, so the factor is 1; before, the registry's 2024 dollars were restated to 2019)
            from econ import modeled_total as _mt
            assert row["payer_cost"] == pytest.approx(k["by_gene"][gene]["payer_cost"] * _mt.price_factor(k["cost_year"]), rel=1e-4), (c["id"], gene)
            # the person's net benefit is QALY x the threshold priced in one year, not reduced by the payer cost
            if "nmb" not in row:        # a row in the conditional ledger (SMAD4: partial pathway) is shown but valued in no total
                assert (k.get("gene_context") or {}).get(gene), (c["id"], gene)
                continue
            # WAS `row["nmb"] > 0`. Since the 2026-10-16 HHT research (older, less disabling, less often fatal PAVM events) ACVRL1's QALY
            # to the person is NEGATIVE (-0.0014: screening harms exceed its lower PAVM benefit), so the check is that the person's value
            # carries the sign of the person's QALY -- a payer cost leaking in would turn a positive-QALY gene negative
            q = k["by_gene"][gene]["incremental_qaly"]
            assert (row["nmb"] > 0) == (q > 0), (c["id"], gene, row["nmb"], q)


# ── the three tests the round-2 review named as missing ───────────────────
def _pediatric_rows():
    """(condition, gene, row key, calc) for every wired researched model, one entry per gene row."""
    doc = pr.load()
    out = []
    for c in doc["conditions"]:
        k = c["calculation"]
        if k.get("status") != "modeled" or not k.get("input_research"):
            continue
        for gene in (list(k["by_gene"]) if k.get("by_gene") else [k["genes"][0]]):
            if gene in (k.get("gene_not_wired") or {}):
                continue
            key = f"carrier_ped_{c['id']}_{gene.lower()}" if k.get("by_gene") else f"carrier_ped_{c['id']}"
            out.append((c, gene, key, k))
    return out


def test_every_researched_row_values_the_person_in_qalys_and_charges_them_only_what_they_bear():
    """THE PERSPECTIVE INVARIANT (review Part C, test 1). The engine row's net benefit is QALY x 100,000 less the cost the INDIVIDUAL bears;
    under full coverage that is zero, so it must equal the QALY value alone, for every row and every gene. A row that nets the payer cost into the
    person's value printed 'insurer's cost, not charged' beside a number that did charge it."""
    rows = _pediatric_rows()
    assert len(rows) >= 18, "the test must exercise the researched models, not nothing"
    checked: list = []
    for c, gene, key, k in rows:
        cond = (k["require_tokens"][0].title() if k.get("require_tokens") else c["condition"]).replace(" ", "_")
        inh = k.get("inheritance") or (c.get("pathway") or {}).get("inheritance")
        mt = _run(gene, cond, _age_for(k), "homozygous" if inh == "AR" else "heterozygous", "nonsense" if (k.get("lof_only") or k.get("null_genotype_only")) else "")
        row = {**_ids(mt), **_ids(mt, "conditional")}.get(key)
        assert row is not None, (c["id"], key)
        if "nmb" not in row:            # a row in the conditional ledger (CTX) is shown but valued in no total
            continue
        checked.append(key)
        q = (k["by_gene"][gene]["incremental_qaly"] if k.get("by_gene") else k["outputs"]["incremental_qaly"])
        from econ import modeled_total as _mt
        borne = (k["by_gene"][gene].get("cost_to_individual", 0.0) if k.get("by_gene") else k["outputs"].get("cost_to_individual") or 0.0)
        # the engine states every cost in its own price year (2019); only a cost the household itself pays (GLUT1 food) enters the person's value
        expected = round(q, 4) * _WTP - borne * _mt.price_factor(int(k["cost_year"]))
        assert row["nmb"] == pytest.approx(expected, abs=2.0), (c["id"], gene, row["nmb"], expected)
    assert len(checked) >= 15, checked


_OPPOSITE_DISORDERS = [
    # gene, a ClinVar condition string from a mechanistically opposite disorder of the same gene, the row id that must NOT fire
    ("ABCC8", "Permanent_neonatal_diabetes_mellitus", "ped086"),
    ("KCNJ11", "Permanent_neonatal_diabetes_mellitus", "ped086"),
    ("SMAD4", "Myhre_syndrome", "ped018"),
    ("FBN1", "Acromicric_dysplasia", "ped017"),
    ("FBN1", "Geleophysic_dysplasia_2", "ped017"),
    ("FBN1", "Stiff_skin_syndrome", "ped017"),
    ("SUFU", "Joubert_syndrome_32", "ped066"),
    ("PTCH1", "Holoprosencephaly_7", "ped066"),
]


@pytest.mark.parametrize("gene,cond,rid", _OPPOSITE_DISORDERS)
def test_a_mechanistically_opposite_disorder_of_the_same_gene_does_not_fire_the_row(gene, cond, rid):
    """THE NEGATIVE GATES (review Part C, test 2). Gain-of-function hyperglycemia must not be priced as hyperinsulinism, Myhre syndrome is not HHT,
    the TB5-domain fibrillinopathies are not Marfan, Joubert syndrome is not Gorlin."""
    mt = _run(gene, cond, 0.0, "homozygous")
    fired = [d for d in {**_ids(mt), **_ids(mt, "conditional")} if d.startswith(f"carrier_ped_{rid}")]
    assert not fired, fired


def test_the_registry_has_one_genomic_result_turnaround():
    """THE SHARED-QUANTITY RATCHET (review Part C, test 3). Congenital hyperinsulinism assumed 13 days and OTC 34 for the same screen, and that
    one disagreement set CHI's sign. Every model that depends on the turnaround reads the same value; the rapid turnaround is a scenario."""
    for model, (param, unit) in pm.RESULT_DAY_PARAM.items():
        v = pm.MODELS[model][1][param]["value"]
        assert v == pytest.approx(pm._result_day_value(unit, pm.RESULT_DAY_US)), (model, param, v)
        assert "rapid result (13 days)" in pm.SCENARIOS[model], model


#: Ranged parameters that legitimately do not move the PER-RESULT value (they scale the number of results or are reported for context).
_INFORMATIONAL = {"yield_ptch1", "yield_sufu", "yield_eng", "yield_acvrl1", "yield_smad4"}


#: Ranged parameters that cannot move the output at the base case AND under every recorded scenario, each with the reason.
_LATENT = {"gorlin": {"p_mb_sufu_family": "a cap on the population-anchored medulloblastoma risk that binds only in the 'family' mode"}}


@pytest.mark.parametrize("name", sorted(pm.PRICE_YEARS))
def test_every_ranged_parameter_moves_the_output(name):
    """A range on a parameter the function never reads is a flat tornado row that dilutes the variance shares (review U4). The yield parameters
    are excluded for the per-gene models, where they move the paired penetrance only through the averaged row."""
    _fn, base, _ = pm.MODELS[name]
    # a parameter that is inert at the base case may be live under a recorded scenario (OTC's neonatal branch at a rapid result, the 5% epistaxis
    # recovery in HHT, pancreatectomy avoidance in CHI): it counts as live if it moves the output in ANY of them
    worlds = [pm.with_(base)] + [pm.with_(base, **o) for o in pm.SCENARIOS.get(name, {}).values()]
    dead = []
    for tbl in (pm.RANGES[name], pm.PSA_RANGES[name]):
        for k, lo, hi in tbl:
            if k in _INFORMATIONAL or k in _LATENT.get(name, {}):
                continue
            moved = any(pm.evaluate(name, pm.with_(w, **{k: x})) != pm.evaluate(name, w) for w in worlds for x in (lo, hi))
            if not moved:
                dead.append(k)
    assert not dead, f"{name}: ranged parameters that never move the output: {sorted(set(dead))}"


@pytest.mark.parametrize("name", sorted(pm.MODELS)[:8])
def test_the_psa_carries_hema_quantities_with_their_caveat(name):
    """HEMA 2026: expected loss of each option and EVPI beside the summary, with the identities that tie them together."""
    h = pm.psa(name, n=400)["hema"]
    el = h["expected_loss"]
    mean = pm.psa(name, n=400)["mean_nmb"]
    assert el["no_screening"] - el["screening"] == pytest.approx(mean, abs=1.5)
    assert h["evpi"] == pytest.approx(min(el.values()), abs=0.01) and h["evpi"] >= 0
    assert "assume a benefit exists" in h["caveat"]
