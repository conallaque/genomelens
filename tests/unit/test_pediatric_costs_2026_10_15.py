# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The 2026-10-15 cost research of the pediatric models: US prices first, a converted foreign figure only where no US figure exists.

The project's rule (2026-10-15): everything has a cost. Each replaced assumption is priced from CY2024 Medicare claims averages (the
data.cms.gov inpatient, physician and outpatient files), the PCD adjunct tests from an EU micro-costing converted by econ/currency.py,
and every range bound is one of the research's own sourced options. Research record:
docs/research/pediatric/param_research/costs_2026-10-15.md.
"""
from __future__ import annotations

import pytest

from econ import currency as cx
from econ import pediatric_models as PM

C = PM.CMS24
REPLACED = {("aadc", "c_workup"), ("chi", "c_surgery"), ("chi", "c_dm_year"), ("hht", "cost_sedation"),
            ("hht", "cost_bavm_treatment"), ("pcd", "c_adjunct_tests"), ("pcd", "c_exac"), ("pcd", "q_exac"),
            ("gaucher", "c_surv_child"), ("alagille", "c_kasai")}
#: the second batch: bundles of CY2024 Medicare unit prices with the modeler's counts (labeled defaults)
BUNDLES = {("otc", "counselling_cost"), ("hfi", "c_counsel"), ("alagille", "c_counselling"), ("chi", "c_counsel"),
           ("otc", "monitor_cost_year"), ("hfi", "c_follow_year"), ("dravet", "monitoring_cost"), ("hht", "cost_confirmation_counselling"),
           ("gaucher", "c_confirm"), ("alagille", "c_surv_labs"), ("alagille", "c_baseline_labs")}
REPLACED = REPLACED | BUNDLES
#: the third batch (round 2): US drug, claims and published-study prices, each in its own price year
ROUND2 = {("dravet", "drug_cost_year"), ("tsc", "dre_cost_pv"), ("tsc", "vigabatrin_cost"), ("aadc", "c_odyssey"), ("rpe65", "c_ae"),
          ("otc", "cost_crisis_late"), ("hfi", "c_crisis"), ("hfi", "c_odyssey"), ("pde", "c_formula_year"), ("pde", "c_arg_year"),
          ("pde", "c_pyr_year"), ("xlh", "therapy_cost_year"), ("gorlin", "dental_cost_per_year"),
          ("neonatal_diabetes", "monitoring_cost"), ("gaucher", "c_admin_inf")}
#: the fourth batch: the last Medicare bundles (labeled defaults)
BATCH_D = {("gaucher", "c_surv_adult"), ("pde", "c_dietitian_year"), ("alagille", "c_parents"), ("nf2", "cost_incidental")}
SEARCHED = {("alagille", "c_confirm_child"), ("chi", "c_early_action"), ("pcd", "c_care_other_year"), ("alagille", "c_mra"), ("alagille", "c_workup"),
            ("otc", "cost_crisis_neonatal"), ("pcd", "c_undx_year"), ("hht", "cost_early_mgmt_shift")}


def _p(model, name):
    return PM.MODELS[model][1][name]


def _rng(table, model, name):
    return next((a, b) for k, a, b in table[model] if k == name)


def test_the_record_names_every_key_and_nothing_else():
    rec = {(m, k) for m, ks in PM.RESEARCHED_2026_10_15.items() for k in ks}
    assert rec == REPLACED | ROUND2 | BATCH_D | SEARCHED
    for m, k in SEARCHED:
        r = PM.RESEARCHED_2026_10_15[m][k]
        later = PM.RESEARCHED_2026_10_30.get(m, {}).get(k, {})   # a later decision may set a new value (HHT's cost, decision D-009)
        assert r["searched_only"] and r["was"] == r["now"] == later.get("was", _p(m, k)["value"]) and _p(m, k)["tier"] == "assumption"
        assert "searched 2026-10-15" in _p(m, k)["basis"]
    for m, k in REPLACED:
        assert PM.REPLACED[m][k]["now"] == _p(m, k)["value"], (m, k)


def test_each_bundle_is_the_sum_of_its_medicare_prices():
    assert _p("aadc", "c_workup")["value"] == pytest.approx(
        C["62270F"] + C["00635F"] + 3 * C["82542O"] + C["83497O"] + C["83150O"] + 2 * C["81403O"] + C["99205O"], abs=0.005) == 871.09
    assert _p("chi", "c_surgery")["value"] == pytest.approx(C["drg629"] + C["48146F"] + C["00794F"], abs=0.005) == 23_254.89
    assert _p("hht", "cost_sedation")["value"] == C["01922F"] == 142.24       # the hospital is paid nothing extra (42 CFR 419.2(b))
    assert _p("hht", "cost_bavm_treatment")["value"] == pytest.approx(
        C["drg027"] + C["61624F"] + C["36224F"] + C["01926F"], abs=0.005) == 27_795.93
    assert _p("gaucher", "c_surv_child")["value"] == pytest.approx(C["99214O"] + C["85025O"] + C["77080O"], abs=0.005) == 157.04
    assert _p("alagille", "c_kasai")["value"] == pytest.approx(C["drg409"] + C["00790F"] + C["74300F"], abs=0.005) == 20_840.84


def test_price_years_are_stated_and_a_2022_figure_is_restated_once():
    for m, k in REPLACED - {("pcd", "q_exac"), ("chi", "c_dm_year")}:
        assert _p(m, k)["price_year"] == PM.CMS_PRICE_YEAR, (m, k)    # CY2024 Medicare prices carry 2024 and restate once (D-038)
        if m in PM.PRICE_YEARS:                       # dravet is registered and restated since decision D-012
            assert PM.PRICE_YEARS[m][k] == PM.CMS_PRICE_YEAR and k not in PM.PRICE_YEAR_UNSTATED[m], (m, k)
    dm = _p("chi", "c_dm_year")
    assert dm["value"] == 12_022.0 and dm["price_year"] == 2022                # Parker 2024 prints 2022 dollars
    assert PM.restate({"x": dm})["x"]["value"] == pytest.approx(12_022.0 * PM.cost_factor(2022))


def test_the_pcd_adjunct_tests_are_a_labelled_transfer_and_are_not_restated_twice():
    """No US price or code exists for nasal NO or high-speed video microscopy, so the EU micro-costing is converted. econ.currency
    converts it to 2024 dollars, the year of the CMS prices it is added to, so the stored figure carries 2024 and restate() moves it
    once, to the price year (D-038)."""
    c = cx.to_usd(107.5, "EUR", 2019, country="CYP", target_year=PM.CMS_PRICE_YEAR)
    p = _p("pcd", "c_adjunct_tests")
    assert p["value"] == c.value and p["price_year"] == PM.CMS_PRICE_YEAR
    assert PM.restate({"x": p})["x"]["value"] == pytest.approx(p["value"] * PM.cost_factor(PM.CMS_PRICE_YEAR))
    assert c.is_transfer and c.lower_bound and "not a US price" in p["basis"] and "LOWER BOUND" in p["basis"]
    assert _rng(PM.RANGES, "pcd", "c_adjunct_tests") == (cx.to_usd(27.5, "EUR", 2019, country="CYP", target_year=PM.CMS_PRICE_YEAR).value,
                                                         round(c.value + C["88348O"] + C["30100O"], 2))


def test_one_exacerbation_has_one_admission_share():
    """The cost and the QALY loss of a PCD exacerbation blend the same sourced share, 30 of 264 episodes hospitalized (Lovie-Toon 2019,
    PMID 31409413); before 2026-10-15 the QALY side assumed 15%."""
    h = 30 / 264
    assert _p("pcd", "c_exac")["value"] == pytest.approx(h * C["drg192"] + (1 - h) * (C["99214O"] + C["87070O"]), abs=0.005)
    assert _p("pcd", "q_exac")["value"] == round(h * 0.011 + (1 - h) * 0.0015, 5)
    for k in ("c_exac", "q_exac"):
        assert "31409413" in _p("pcd", k)["basis"] and "30 of 264" in _p("pcd", k)["basis"]
    # the ceiling is the children's-hospital admission (AUD 30,182, 2016) converted, a sensitivity: the base is the US price
    au = cx.to_usd(30_182.0, "AUD", 2016, country="AUS", target_year=PM.CMS_PRICE_YEAR).value
    assert _rng(PM.RANGES, "pcd", "c_exac")[1] == pytest.approx(h * au + (1 - h) * (C["99214O"] + C["87070O"]), abs=0.01)


def test_every_range_is_built_from_sourced_options_and_brackets_its_base():
    want = {
        ("aadc", "c_workup"): ((812.43, 6000.0), (812.43, 3000.0)),
        ("chi", "c_surgery"): ((16_394.70, 64_859.83), (16_394.70, 38_442.16)),
        ("chi", "c_dm_year"): ((11_002.0, 22_472.0), (11_002.0, 22_472.0)),
        ("hht", "cost_sedation"): ((142.24, 580.0), (142.24, 580.0)),
        ("hht", "cost_bavm_treatment"): ((9_702.17, 64_811.0), (9_702.17, 55_591.86)),
        ("gaucher", "c_surv_child"): ((157.04, 1_133.20), (157.04, 255.60)),
        ("alagille", "c_kasai"): ((15_819.18, 57_914.0), (15_819.18, 48_926.0)),
    }
    for (m, k), (ow, ps) in want.items():
        assert _rng(PM.RANGES, m, k) == ow and _rng(PM.PSA_RANGES, m, k) == ps, (m, k)
        assert ow[0] <= ps[0] <= _p(m, k)["value"] <= ps[1] <= ow[1], (m, k)


def test_a_cumulative_cost_no_longer_bounds_an_operation_price():
    """The old Kasai ceiling, USD 283,035, was the 3-year cumulative cost of biliary atresia (PMID 40023994), not an operation price; it
    alone put Alagille's break-even ($115,872 on c_kasai) inside the range. Every sourced Kasai price leaves the full-cost NMB negative."""
    assert 283_035.0 not in _rng(PM.RANGES, "alagille", "c_kasai") + _rng(PM.PSA_RANGES, "alagille", "c_kasai")
    lo, hi = _rng(PM.RANGES, "alagille", "c_kasai")
    assert PM.breakeven("alagille", "c_kasai", lo, hi) is None


def test_a_medicare_price_says_it_is_adult_weighted_where_a_pediatric_study_exists():
    for m, k, study in (("hht", "cost_bavm_treatment", "38788230"), ("alagille", "c_kasai", "29773306"),
                        ("pcd", "c_exac", "32358912"), ("chi", "c_surgery", None)):
        b = _p(m, k)["basis"]
        assert "ADULT-WEIGHTED" in b, (m, k)
        if study:
            assert study in b, (m, k)


def test_the_hht_note_no_longer_calls_a_pulmonary_price_the_brain_floor():
    b = _p("hht", "cost_bavm_treatment")["basis"]
    assert "CORRECTED 2026-10-15" in b and "37242" in b and "inpatient-only" in b
    assert not b.startswith("Neurovascular embolization, radiosurgery or surgery with admission; floor is CMS OPPS CPT 61624")


def test_the_values_already_in_force_are_left_alone():
    """tp53, Gorlin and Marfan counseling and RPE65 administration were replaced by fee-schedule bundles before this research; the
    2024 claims re-pricing agrees, so they keep their values and only RPE65 records the cross-check."""
    assert (_p("tp53", "counselling_cost")["value"], _p("gorlin", "counselling_cost")["value"],
            _p("marfan", "counselling_cost")["value"], _p("rpe65", "c_admin")["value"]) == (177.36, 362.56, 910.32, 10_568.0)
    assert "cross-checked 2026-10-15" in _p("rpe65", "c_admin")["basis"] and "0810T" in _p("rpe65", "c_admin")["basis"]


def test_the_one_full_cost_sign_that_moved_is_dravets_and_is_named():
    """Before/after of 2026-10-15 (full-cost NMB per carrier). First two batches: no sign moved (AADC -590,968 -> -585,839, Gaucher
    -485,714 -> -473,118, PCD -11,328 -> -12,948, HHT -8,705 -> -7,694, Alagille -910 -> -1,012, CHI -1,459 -> -1,219, Dravet 10,060 ->
    11,220, HFI 30 -> 1,945, OTC -4,529 -> -2,107). THIRD batch (round 2): ONE sign moved. Dravet 11,220 -> -9,780, because stiripentol, the
    only Dravet-specific drug labeled across the whole window, costs $25,949 a year at the Medicaid gross price before rebates, against an
    assumed $8,000; the model never said which drug it means (cannabidiol would be $6,581-$13,163), so it is a project decision. The rest keep
    their signs: AADC -589,641, Gaucher -475,870, Gorlin 1,428, HFI 65, neonatal diabetes 4,852, OTC -3,060, PDE 8,296, RPE65 -98,665,
    TSC 1,785, XLH 3,854. The person's value (NMB to the individual) is unchanged for every model. A later sign move: CHI turned
    positive with the 2026-10-30 research (it stays held)."""
    # D-038 (2026 dollars, 2026-11-06): every value re-pinned, no sign moved; 2019-dollar values were aadc -589_641, dravet -8_904, gaucher -222_227, gorlin 1_428, hfi 23_311, neonatal_diabetes 5_433, otc 13_871, pde 8_510, rpe65 -98_665, tsc 1_762, xlh 3_854, alagille -3_393, chi 338, hht -7_043, pcd -12_948
    want = {"aadc": -547_670, "dravet": -6_989,   # decision D-012 (seizure cost restated from 2017 dollars): was -9,763; -9,780 before its confirmation was priced at CY2024 rates (review F17, 2026-10-16)
            "gaucher": -224_030,   # decision D-011 (p_overtreat 0): was -657,985; -538,076 before childhood over-treatment (2026-10-18); -472,736 before the 2026-10-16 research
            "gorlin": 2_015, "hfi": 28_363,   # 16,323 before the 2026-10-30 research (p_present 0.598, p_sev 0.048); 4,072 before the 2026-10-18 timing work, 65 before the 2026-10-16 research
            "neonatal_diabetes": 6_159,   # decision D-012 (DKA cost restated from 2016 dollars): was 4,852
            "otc": 16_672,   # SIGN MOVED, decision D-011 (early_start_male 0): was -2,830; -3,060 before the double genetics visit was removed (review F18, 2026-10-16)
            "pde": 9_888,   # 9,887 before P2.0 (one CPI index: 2003 = 297.075, not 297.1) "rpe65": -91_762, "tsc": 3_027, "xlh": 4_767,   # tsc 1,785 before decision D-018 (QALY gain 2.99)
            "alagille": -3_407,   # decision D-011 (w_kasai 0.43): was -3,081; -1,011 before the 2026-10-30 research (lifelong surveillance, p_nc, lt_decrement)
            "chi": 632,   # decision D-011 (w_causal 0.22): was 2,080; SIGN MOVED 2026-10-30 (rd_ndi 0.333, delay saturation 11 days, mild decrement 0.06): was -281; -1,219 before the 2026-10-16 research; +16 as pushed, corrected 2026-10-18 to the 34-day result
            "hht": -6_824,   # decision D-009 (cost of earlier care 0, like its benefit): was -10,643; -7,694 before the 2026-10-16 research

            "pcd": -14_792}
    before_positive = {"aadc": False, "dravet": True, "gaucher": False, "gorlin": True, "hfi": True, "neonatal_diabetes": True, "otc": False,
                       "pde": True, "rpe65": False, "tsc": True, "xlh": True, "alagille": False, "chi": False, "hht": False, "pcd": False}
    for m, v in want.items():
        q, c, h, _payer = PM.split(m)
        assert round(PM.nmb(q, c)) == v, m
        assert (v > 0) == before_positive[m] or m in ("dravet", "chi", "otc"), m
    q, c, *_ = PM.split("dravet")
    assert PM.nmb(q, c) < 0 < PM.nmb(q, PM.split("dravet")[2]), "Dravet is positive for the person and now negative at full cost"


def test_round2_prices_are_stated_in_their_own_year_and_restated_once():
    f = PM.cost_factor
    assert _p("tsc", "dre_cost_pv")["value"] == pytest.approx(79_879.52 * f(2009), abs=0.01) and _p("tsc", "dre_cost_pv")["price_year"] == PM.COST_YEAR
    assert _p("aadc", "c_odyssey")["value"] == 4_200.0 and _p("aadc", "c_odyssey")["price_year"] == 2013
    assert PM.restate({"x": _p("aadc", "c_odyssey")})["x"]["value"] == pytest.approx(4_200.0 * f(2013))
    assert _p("gaucher", "c_admin_inf")["value"] == 262.56 and _p("gaucher", "c_admin_inf")["price_year"] == 2017
    assert _p("gorlin", "dental_cost_per_year")["price_year"] == 2023 and _p("pde", "c_arg_year")["price_year"] == 2026
    for m, k in ROUND2:
        assert _p(m, k)["tier"] != "assumption" and "Was an assumed" in _p(m, k)["basis"], (m, k)
        lo, hi = _rng(PM.RANGES, m, k)
        assert lo <= _p(m, k)["value"] <= hi, (m, k)


def test_round2_corrects_two_wrong_anchors_and_names_the_dravet_decision():
    assert "CORRECTED 2026-10-15" in _p("hfi", "c_crisis")["basis"] and "respiratory-distress" in _p("hfi", "c_crisis")["basis"]
    d = _p("dravet", "drug_cost_year")["basis"]
    assert "OWNER DECISION" in d and "before manufacturer rebates" in d.lower() and "cannabidiol" in d.lower()
    assert 25_949.20 == _p("dravet", "drug_cost_year")["value"]
    for m, k in (("otc", "cost_crisis_neonatal"), ("pcd", "c_undx_year"), ("hht", "cost_early_mgmt_shift")):
        assert _p(m, k)["tier"] == "assumption" and "searched 2026-10-15" in _p(m, k)["basis"]


def test_each_second_batch_bundle_is_the_sum_of_its_unit_prices():
    b = PM.CMS24_B
    assert PM.MODELS["dravet"][1]["monitoring_cost"]["value"] == pytest.approx(b["95819O"] + b["99204O"] + 2 * b["99214O"], abs=0.005) == 839.75
    assert _p("hht", "cost_confirmation_counselling")["value"] == pytest.approx(b["99205O"] + b["81403O"], abs=0.005) == 398.61
    assert _p("gaucher", "c_confirm")["value"] == pytest.approx(
        b["81251O"] + b["82657O"] + b["82542O"] + 2 * b["81403O"] + b["99205O"], abs=0.005) == 675.07
    vit = b["80076O"] + b["82977O"] + b["82306O"] + b["84446O"] + b["85610O"]
    assert _p("alagille", "c_surv_labs")["value"] == pytest.approx(vit, abs=0.005) == 62.0
    assert _p("alagille", "c_baseline_labs")["value"] == pytest.approx(vit + b["82239O"] + b["84590O"] + b["84597O"] + b["80048O"], abs=0.005)
    for m, k in (("otc", "monitor_cost_year"),):   # hfi.c_follow_year re-specified 2026-10-16 (HFI surveillance, not the OTC bundle)
        assert _p(m, k)["value"] == pytest.approx(b["99214O"] + b["82140O"] + b["82139O"], abs=0.005) == 150.5
    for m, k in (("otc", "counselling_cost"), ("hfi", "c_counsel"), ("alagille", "c_counselling"), ("chi", "c_counsel")):
        assert _p(m, k)["value"] == b["99204O"] == 160.28           # 96041 has no Medicare payment: a new-patient visit
        assert "96041" in _p(m, k)["basis"]


def test_a_bundle_whose_counts_are_assumed_says_so():
    for m, k in BUNDLES:
        b = _p(m, k)["basis"]
        assert "labeled default" in b or "modeler's choice" in b, (m, k)
        assert _p(m, k)["price_year"] == PM.CMS_PRICE_YEAR and _p(m, k)["tier"] == "derived", (m, k)


def test_the_fourth_batch_bundles_are_sums_of_unit_prices():
    d = PM.CMS24_D
    img = lambda y: (d["77080O"] + d["72148O"]) / y
    assert _p("gaucher", "c_surv_adult")["value"] == pytest.approx(d["99214O"] + d["85025O"] + d["82542O"] + img(3), abs=0.005) == 209.0
    assert _rng(PM.RANGES, "gaucher", "c_surv_adult") == (round(d["99214O"] + d["85025O"] + d["82542O"] + img(4), 2),
                                                          round(d["99214O"] + d["85025O"] + d["82542O"] + img(2), 2))
    assert _p("pde", "c_dietitian_year")["value"] == pytest.approx(2 * d["97802O"] + 10 * d["97803O"], abs=0.005) == 329.44
    assert _p("alagille", "c_parents")["value"] == pytest.approx(2 * d["81403O"], abs=0.005) == 369.88
    assert _p("nf2", "cost_incidental")["value"] == pytest.approx(d["70553O"] + d["99214O"], abs=0.005) == 349.69
    for m, k in BATCH_D:
        assert _p(m, k)["tier"] == "derived" and _p(m, k)["price_year"] == PM.CMS_PRICE_YEAR and "labeled default" in _p(m, k)["basis"] or k == "c_parents"
    assert _p("alagille", "c_confirm_child")["tier"] == "assumption" and "unlisted" in _p("alagille", "c_confirm_child")["basis"]
