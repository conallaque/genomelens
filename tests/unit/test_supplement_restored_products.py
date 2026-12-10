# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Genotype-selected supplement products are back (project decision, 2026-10-10), priced and labeled.

SYNTHETIC GENOTYPES AND LABS -- NOT A REAL PERSON.

On 2026-10-09 every single-SNP rule became a note with no product, dose or cost, so a normal genome with normal labs printed
"0 items (~$0/mo)". The author rejected that ("it used to read 118/m now nothing renders"). Pinned here:
- every rule that fires gives its pre-fc99d1f catalog product (name, dose, timing, form, monthly cost);
- every product card carries STRUCTURAL labels: basis, evidence tier, basis label, dose basis, cost basis;
- a measurement outranks the genotype: a deficiency replaces the product, a normal value keeps it as optional, a toxic-high value
  removes it and adds an AVOID card;
- iron is offered only with a read HFE and a ferritin below the catalog's own 50 ng/mL rule;
- the stack reaches report.html (the page a run opens).
"""
from __future__ import annotations

import json

import pandas as pd
import pytest

from wellness import bloodwork as bw
from wellness import supplement_safety as ss
from wellness import supplements as S

#: the pre-fc99d1f catalog (git show fc99d1f^:wellness/supplements.py): name, timing, form and monthly cost of each product
PRE_FC99D1F = {
    "vitamin_d3_k2": ("Vitamin D3 + K2 (MK-7)", "With fattiest meal of the day", "Cholecalciferol (D3) with menaquinone-7", 12),
    # sourced correction: "avoid cyanocobalamin" dropped (Obeid 2015, PMID 25820384: the coenzyme forms are not superior)
    "methylcobalamin_b12": ("Methylcobalamin B12", "Morning", "Methylcobalamin or cyanocobalamin (neither form is superior)", 10),
    # one sourced correction: "with vitamin C" dropped (BSG 2021, PMID 34497146, does not recommend adding vitamin C to oral iron)
    "iron_bisglycinate": ("Gentle Iron (bisglycinate)", "Empty stomach, away from coffee/tea", "Ferrous bisglycinate (lower GI side-effects)", 8),
    "epa_dha": ("EPA/DHA (fish or algal oil)", "With largest meal", "Triglyceride-form fish oil or algal oil (vegetarian)", 22),
    "zinc_picolinate": ("Zinc Picolinate", "Evening with food", "Picolinate or bisglycinate", 7),
    "curcumin": ("Curcumin (with piperine or phytosome)", "With meals 1-2× daily", "Meriva / Longvida / BCM-95 or curcumin + 5-10 mg piperine", 20),
    "nac": ("N-Acetyl Cysteine (NAC)", "Empty stomach 1-2× daily", "NAC capsule", 15),
    "l_theanine": ("L-Theanine", "Paired with morning coffee", "Suntheanine or generic L-theanine", 9),
    "creatine": ("Creatine Monohydrate", "Any time, consistency > timing", "Micronized monohydrate (skip exotic forms)", 8),
    "magnesium_glycinate": ("Magnesium Glycinate", "Evening (calming)", "Glycinate or threonate", 14),
    "sam_e": ("SAM-e (optional)", "Morning, empty stomach", "Enteric-coated S-adenosyl-methionine", 28),
}

FULL = dict(rs4680="AA", rs10741657="GG", rs2282679="GT", rs2228570="AG", rs731236="AA", rs602662="GG", rs1801198="CG",
            rs855791="AG", rs174547="CT", rs1799941="AG", rs1800795="GC", rs1695="AG", rs6721961="GT", rs762551="AC",
            rs1815739="CT", rs1801133="CT", rs1801131="AC")
SCHEMA_FIELDS = ("product_id", "family", "basis", "evidence_tier", "basis_label", "dose_basis", "cost_basis", "nutrients",
                 "lab_confirmation", "timing_slot", "monthly_cost_usd", "rule_id", "sources")


def _df(**gts) -> pd.DataFrame:
    return pd.DataFrame({"genotype": list(gts.values())}, index=list(gts))


def _labs(tmp_path, **vals):
    p = tmp_path / "labs.json"
    p.write_text(json.dumps(vals))
    return bw.compare_bloodwork(str(p), None, None, {"sex": "male", "age": 40})


@pytest.fixture
def hfe_read_clear(monkeypatch):
    """The whole-gene screen read all four genes and found nothing (as a clean 30x WGS does)."""
    real = ss.assess_supplement_safety

    def fake(*a, **k):
        out = real(*a, **k)
        for g in out["genes"].values():
            g["state"] = ss.NOT_TRIGGERED if hasattr(ss, "NOT_TRIGGERED") else "not_triggered"
            g["blocks"] = []
        out["blocks"], out["cards"], out["n_refused"] = [], [], 0
        return out
    monkeypatch.setattr(ss, "assess_supplement_safety", fake)


def _products(res):
    return {r["product_id"]: r for t in S.POSITIVE_TIERS for r in res["tiers"][t]}


def test_the_catalog_is_the_pre_fc99d1f_catalog():
    for pid, (name, timing, form, cost) in PRE_FC99D1F.items():
        p = S.PRODUCTS[pid]
        assert (p["name"], p["timing"], p["form"], p["monthly_cost_usd"]) == (name, timing, form, cost), pid
    # the two deliberate corrections: magnesium capped at the supplemental-magnesium upper limit; VDR no longer escalates (below)
    assert S.PRODUCTS["magnesium_glycinate"]["dose"] == "300-350 mg elemental" and "350 mg" in S.PRODUCTS["magnesium_glycinate"]["dose_basis"]


def test_a_genome_with_every_rule_firing_gets_a_priced_labelled_stack(hfe_read_clear):
    res = S.build_supplement_stack(snps_df=_df(**FULL))
    got = _products(res)
    assert set(got) == {"magnesium_glycinate", "vitamin_d3_k2", "nac", "curcumin", "epa_dha", "methylcobalamin_b12", "creatine",
                        "zinc_picolinate", "l_theanine", "iron_bisglycinate"}
    assert res["n_supplements"] == 10 and res["total_estimated_cost_usd_monthly"] == pytest.approx(sum(r["monthly_cost_usd"] for r in got.values()))
    # the scale of the stack he used to see (~$118/mo) at the CATALOG estimates; a researched retail median may replace a card's cost
    assert sum(S.PRODUCTS[pid]["monthly_cost_usd"] for pid in got) > 100 and res["total_estimated_cost_usd_monthly"] > 0
    for r in got.values():
        if r["cost_basis"].startswith("US retail median"):
            assert r["catalog_monthly_cost_usd"] == S.PRODUCTS[r["product_id"]]["monthly_cost_usd"] and r["price_sources"]
    for r in got.values():
        for f in SCHEMA_FIELDS:
            assert f in r, (r["product_id"], f)
        assert r["basis"] == S.BASIS_GENOTYPE and r["basis_label"] == S.GENOTYPE_BASIS_LABEL
        assert r["evidence_tier"] == S.RULE_EVIDENCE[r["rule_id"]]["evidence_tier"]
        assert "default assumption, not sourced" in r["cost_basis"] or r["cost_basis"].startswith("US retail median")
        assert r["dose"] != "—" and r["monthly_cost_usd"] > 0
    assert res["stack_summary"]["by_basis"][S.BASIS_GENOTYPE] == {"n": 10, "monthly_usd": res["total_estimated_cost_usd_monthly"]}


@pytest.mark.parametrize("cyp2r1,gc,dose,tier", [("AA", "TT", "1000 IU", S.TIER_OPTIONAL), ("AG", "TT", "1000-2000 IU", S.TIER_RECOMMENDED),
                                                 ("GG", "TT", "2000-3000 IU", S.TIER_RECOMMENDED), ("GG", "GT", "4000 IU", S.TIER_ESSENTIAL)])
def test_the_vitamin_d_ladder_is_the_old_one_and_vdr_does_not_escalate(cyp2r1, gc, dose, tier):
    for fok in ("GG", "AA"):                                                   # the FokI f allele (A) used to force 4000 IU 'essential'
        d = _products(S.build_supplement_stack(snps_df=_df(rs10741657=cyp2r1, rs2282679=gc, rs2228570=fok)))["vitamin_d3_k2"]
        assert d["dose"].startswith(dose + " D3") and d["tier"] == tier
        assert max(n["high"] for n in d["nutrients"] if n["nutrient"] == "vitamin_d") <= 4000   # never above the 4,000 IU upper limit


def test_a_measured_deficiency_replaces_the_genotype_product(tmp_path, hfe_read_clear):
    res = S.build_supplement_stack(snps_df=_df(**FULL), bloodwork_result=_labs(tmp_path, vitamin_d=14, vitamin_b12=150))
    got = _products(res)
    assert "vitamin_d3_k2" not in got and "methylcobalamin_b12" not in got
    assert got["lab_vitamin_d3"]["basis"] == S.BASIS_LAB and got["lab_b12_oral"]["basis"] == S.BASIS_LAB
    assert {r["product_id"] for r in res["superseded_by_labs"]} == {"vitamin_d3_k2", "methylcobalamin_b12"}
    assert any(s.startswith("rs10741657") for s in got["lab_vitamin_d3"]["snps"])      # the genotype reading moves onto the lab card
    assert res["stack_summary"]["by_basis"][S.BASIS_LAB]["n"] == 2


def test_a_normal_measurement_keeps_the_product_as_optional_and_says_so(tmp_path, hfe_read_clear):
    res = S.build_supplement_stack(snps_df=_df(**FULL), bloodwork_result=_labs(tmp_path, vitamin_d=45, vitamin_b12=600, ferritin=40))
    got = _products(res)
    for pid in ("vitamin_d3_k2", "methylcobalamin_b12", "iron_bisglycinate"):     # ferritin 40: not deficient, below the iron rule's 50
        assert got[pid]["tier"] == S.TIER_OPTIONAL and got[pid]["lab_confirmation"]["state"] == "not_deficient", pid
        assert "not deficient" in got[pid]["lab_confirmation"]["text"]
    assert res["n_supplements"] == 10


def test_iron_is_withdrawn_at_a_ferritin_of_50_or_more(tmp_path, hfe_read_clear):
    res = S.build_supplement_stack(snps_df=_df(**FULL), bloodwork_result=_labs(tmp_path, ferritin=50))
    assert "iron_bisglycinate" not in _products(res)
    (gone,) = [r for r in res["superseded_by_labs"] if r["product_id"] == "iron_bisglycinate"]
    assert "50" in gone["superseded_by"]


def test_a_toxic_high_measurement_removes_the_product_and_adds_an_avoid_card(tmp_path, hfe_read_clear):
    res = S.build_supplement_stack(snps_df=_df(**FULL), bloodwork_result=_labs(tmp_path, vitamin_d=130, ferritin=650))
    got = _products(res)
    assert "vitamin_d3_k2" not in got and "iron_bisglycinate" not in got
    avoid = [r["name"] for r in res["avoid"]]
    assert any(n.startswith("AVOID vitamin D supplements: measured") for n in avoid) and any(n.startswith("AVOID iron supplements: measured") for n in avoid)
    assert set(res["lab_blocks"]) == {"vitamin_d", "iron"}


def test_iron_needs_a_read_hfe():
    res = S.build_supplement_stack(snps_df=_df(rs855791="AA"))                 # no gene detection at all: HFE refused
    assert "iron_bisglycinate" not in _products(res)
    (note,) = [r for r in res["informational"] if r["rule_id"] == "tmprss6"]
    assert note["dose"] == "—" and note["monthly_cost_usd"] == 0 and "hemochromatosis" in note["reasoning"]


def test_magnesium_and_omega3_index_have_measured_rules(tmp_path, hfe_read_clear):
    res = S.build_supplement_stack(snps_df=_df(**FULL), bloodwork_result=_labs(tmp_path, magnesium=1.5, omega3_index=3.2))
    got = _products(res)
    assert {"lab_magnesium", "lab_epa_dha"} <= set(got) and "magnesium_glycinate" not in got and "epa_dha" not in got
    assert all(n["high"] <= 350 for n in got["lab_magnesium"]["nutrients"])


def test_the_page_and_the_main_report_show_the_labels(hfe_read_clear):
    res = S.build_supplement_stack(snps_df=_df(**FULL))
    import html as _h
    for page in (S.render_supplements_html(res), S.render_classic_html(res)):
        text = _h.unescape(page)
        assert S.GENOTYPE_BASIS_LABEL in text and "Creatine Monohydrate" in text
        for t in S.POSITIVE_TIERS:
            for r in res["tiers"][t]:
                assert r["cost_basis"] in text and r["dose_basis"] in text, r["name"]   # the labels are on the page, never hidden
    report = ("<html><body><nav class='toc'><a href='#quality-control' class='nl nl-pro'>Data quality and callability</a></nav>"
              '<section class="qc-section" id="quality-control"></section><section class="apoe-section apoe-gray" id="apoe"></section></body></html>')
    out = S.inject_report_section(report, res)
    assert 'id="supplements"' in out and out.index('id="supplements"') < out.index('id="apoe"')
    assert "href='#supplements'" in out and "supplements.html" in out
    assert S.inject_report_section(report, None) == report


# ── Hostile-review regressions (2026-10-10, supp-v3/review F1-F22) ─────────────────────────────────────────────

@pytest.mark.parametrize("gt,dose", [("CC", "2 g EPA+DHA"), ("CT", "1.5 g EPA+DHA"), ("TT", None)])
def test_fads1_counts_the_minor_c_allele(gt, dose):
    """F7: the minor C allele of rs174547 carries the lower desaturase activity (Wang 2021, PMID 33331250); TT is the efficient genotype."""
    got = _products(S.build_supplement_stack(snps_df=_df(rs174547=gt)))
    assert (got["epa_dha"]["dose"] if "epa_dha" in got else None) == dose
    assert "33331250" in {x["pmid"] for x in S.RULE_EVIDENCE["fads1"]["sources"]}


@pytest.mark.parametrize("gt,fires", [("GG", True), ("AG", True), ("AA", False)])
def test_fut2_fires_on_the_lower_b12_g_allele(gt, fires):
    """F8: Hazra 2008 Table 1 -- Ser/Ser (A/A) had the highest plasma B12; the G (Gly258) allele marks lower B12."""
    assert ("methylcobalamin_b12" in _products(S.build_supplement_stack(snps_df=_df(rs602662=gt)))) is fires


def test_a_vitamin_d_of_exactly_100_is_high(tmp_path, hfe_read_clear):
    """F1: the bloodwork page grades 100 ng/mL as critical high; the stack agrees."""
    res = S.build_supplement_stack(snps_df=_df(**FULL), bloodwork_result=_labs(tmp_path, vitamin_d=100))
    assert "vitamin_d3_k2" not in _products(res) and any(r["name"].startswith("AVOID vitamin D") for r in res["avoid"])


def test_vitamin_d_at_50_or_more_withdraws_the_genotype_product(tmp_path, hfe_read_clear):
    """F15: IOM 2011 -- levels above 50 ng/mL should raise concern."""
    res = S.build_supplement_stack(snps_df=_df(**FULL), bloodwork_result=_labs(tmp_path, vitamin_d=55))
    assert "vitamin_d3_k2" not in _products(res)
    (gone,) = [r for r in res["superseded_by_labs"] if r["product_id"] == "vitamin_d3_k2"]
    assert "IOM" in gone["stop_line_basis"]


def test_high_magnesium_removes_the_magnesium_product(tmp_path, hfe_read_clear):
    """F2: measured hypermagnesemia must not keep an essential magnesium product."""
    res = S.build_supplement_stack(snps_df=_df(**FULL), bloodwork_result=_labs(tmp_path, magnesium=3.0))
    assert "magnesium_glycinate" not in _products(res) and any("magnesium" in r["name"].lower() for r in res["avoid"])


def test_a_magnesium_below_1_2_is_never_a_self_supplement_product(tmp_path, hfe_read_clear):
    """F4/F5: 0.85 is severe in mg/dL and NORMAL in mmol/L -- either way not a priced product; the card says to check the unit."""
    res = S.build_supplement_stack(snps_df=_df(**FULL), bloodwork_result=_labs(tmp_path, magnesium=0.85))
    got = _products(res)
    assert "lab_magnesium" not in got and "magnesium_glycinate" not in got
    (card,) = [r for r in res["indicated"] if r["rule_id"] == "lab_magnesium_prompt"]
    assert "mmol/L" in card["reasoning"] and card["monthly_cost_usd"] == 0


def test_a_chip_hfe_compound_heterozygote_gets_no_iron(hfe_read_clear):
    """F6: the carrier panel's C282Y/H63D compound heterozygote withholds iron even when the whole-gene screen reads clear."""
    carrier = {"affected": [], "carriers": [{"gene": "HFE", "rsid": "rs1800562", "variant": "C282Y", "dosage": 1},
                                            {"gene": "HFE", "rsid": "rs1799945", "variant": "H63D", "dosage": 1}]}
    res = S.build_supplement_stack(snps_df=_df(**FULL), carrier_result=carrier)
    assert "iron_bisglycinate" not in _products(res)
    assert any(r["rule_id"] == "tmprss6" and "C282Y/H63D" in r["reasoning"] for r in res["informational"])


def test_a_man_with_normal_ferritin_gets_no_iron(tmp_path, hfe_read_clear):
    """F10: for a man the iron stop line is the deficiency threshold (30); a woman keeps the catalog's 50."""
    man = S.build_supplement_stack(snps_df=_df(**FULL), bloodwork_result=_labs(tmp_path, ferritin=40), inferred_sex="male")
    woman = S.build_supplement_stack(snps_df=_df(**FULL), bloodwork_result=_labs(tmp_path, ferritin=40), inferred_sex="female")
    assert "iron_bisglycinate" not in _products(man) and "iron_bisglycinate" in _products(woman)


def test_a_stated_warfarin_drops_k2_and_keeps_vitamin_d(hfe_read_clear):
    """F9: a stated drug changes the stack, not only the interaction table."""
    res = S.build_supplement_stack(snps_df=_df(**FULL), current_drugs=["warfarin"])
    got = _products(res)
    if (res["intelligence"] or {}).get("status") != "ok":
        pytest.skip("stack-intelligence module not installed")
    assert "vitamin_d3_k2" not in got and "vitamin_d3_only" in got
    assert "K2" not in got["vitamin_d3_only"]["dose"] and not any(n["nutrient"] == "vitamin_k2" for n in got["vitamin_d3_only"]["nutrients"])
    # the intelligence layer no longer sees any K2 product, so the warfarin "avoid" row is gone and no K2 upper-limit row remains
    assert not [d for d in res["intelligence"]["drug_interactions"] if d["supplement"] == got["vitamin_d3_only"]["name"]]
    assert not [u for u in res["intelligence"]["upper_limits"] if u["nutrient"].startswith("vitamin_k")]
    assert res["withheld_for_drugs"]
    assert res["n_supplements"] == len(got) and res["total_estimated_cost_usd_monthly"] == pytest.approx(sum(r["monthly_cost_usd"] for r in got.values()))


def test_a_stated_maoi_withholds_sam_e_and_an_ssri_puts_the_caution_on_its_card(hfe_read_clear):
    res = S.build_supplement_stack(snps_df=_df(rs4680="GG"), current_drugs=["phenelzine"])
    if (res["intelligence"] or {}).get("status") != "ok":
        pytest.skip("stack-intelligence module not installed")
    assert "sam_e" not in _products(res) and res["withheld_for_drugs"]
    assert any(r.get("decision") == "withheld_by_drug" and r["rule_id"] == "comt" for r in res["informational"])
    ssri = _products(S.build_supplement_stack(snps_df=_df(rs4680="GG"), current_drugs=["sertraline"]))
    assert "CAUTION, you listed sertraline" in ssri["sam_e"]["reasoning"] and ssri["sam_e"]["drug_caution"]


def test_a_stated_child_age_gets_no_adult_products(hfe_read_clear):
    """F22: every dose here is an adult dose."""
    res = S.build_supplement_stack(snps_df=_df(**FULL), age=6)
    assert res["n_supplements"] == 0 and res["total_estimated_cost_usd_monthly"] == 0
    assert all(r.get("decision") == "withheld_by_age" for r in res["informational"] if r.get("basis") == S.BASIS_GENOTYPE)


def test_a_noncarrier_product_says_so():
    """F13: creatine for ACTN3 XX and vitamin D with no low-25(OH)D allele are catalog defaults, labeled as such."""
    got = _products(S.build_supplement_stack(snps_df=_df(rs1815739="TT", rs10741657="AA", rs2282679="TT")))
    assert got["creatine"]["basis_label"] == S.NONCARRIER_BASIS_LABEL and got["vitamin_d3_k2"]["basis_label"] == S.NONCARRIER_BASIS_LABEL


@pytest.mark.parametrize("code", ["II", "DD", "DI", "--", "A"])
def test_an_indel_or_partial_code_at_an_snv_locus_fires_nothing(code):
    """F20: only a two-letter A/C/G/T reading is a genotype."""
    res = S.build_supplement_stack(snps_df=_df(rs4680=code, rs1815739=code, rs10741657=code, rs2282679=code))
    assert res["n_supplements"] == 0


def test_the_vitamin_d_cutoffs_warn_about_nmol_per_litre(tmp_path, hfe_read_clear):
    """A bare 25(OH)D in nmol/L is read as ng/mL by the loader; the stop line and the AVOID card both say how to fix it."""
    stop = S.build_supplement_stack(snps_df=_df(**FULL), bloodwork_result=_labs(tmp_path, vitamin_d=75))
    (gone,) = [r for r in stop["superseded_by_labs"] if r["product_id"] == "vitamin_d3_k2"]
    assert "nmol/L" in gone["superseded_by"]
    high = S.build_supplement_stack(snps_df=_df(**FULL), bloodwork_result=_labs(tmp_path, vitamin_d=130))
    assert any("nmol/L" in r["reasoning"] for r in high["avoid"] if r["name"].startswith("AVOID vitamin D"))


def test_the_result_counts_the_rule_loci_read():
    full = S.build_supplement_stack(snps_df=_df(**FULL))
    assert full["rule_loci"] == {"total": len(S._KEY_RULE_SNPS), "read": len(S._KEY_RULE_SNPS)}
    one = S.build_supplement_stack(snps_df=_df(rs4680="AA"))
    assert one["rule_loci"]["read"] == 1 and S.build_supplement_stack()["rule_loci"]["read"] == 0
