# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Fixes from the independent review of 2026-10-15 (docs/research/hema/REVIEW_2026-10-15.md): each defect the review found, pinned."""
from __future__ import annotations

import pandas as pd
import pytest

from econ import cost_utility_registry as reg
from econ import currency as cx
from econ import health_economics as he
from econ import pediatric_models as PM
from econ.modeled_total import CPI_MEDICAL_CARE

PM_PHENO = {"phenotype": "Poor Metabolizer (PM)", "confidence": "high"}


def _rows(*genes):
    r = he.analyze_health_economics({"pgx_summary": {g: PM_PHENO for g in genes}}, pd.DataFrame())
    return {x["finding"].split()[0]: x for x in r["findings_with_economics"]}


def test_f1_a_nudt15_only_carrier_books_nothing_on_a_borrowed_effect():
    """NUDT15's effect has never been measured (parameter_fit MISSING). Its production row carried TPMT's 0.89 and booked $9 for a carrier
    with no TPMT sibling to deduplicate against, contradicting the pathway registry and the qualification record."""
    x = _rows("NUDT15")["NUDT15"]
    assert x["outcome_value"] is None and x["qaly_gain"] is None and x["cost_offset_state"] == "NOT_ESTABLISHED"
    assert x["effect_not_measured"] and "not been measured" in x["cost_offset_reason"]


@pytest.mark.parametrize("order", [("TPMT", "NUDT15"), ("NUDT15", "TPMT")])
def test_f1_a_row_whose_effect_is_not_measured_never_displaces_its_sibling(order):
    rows = _rows(*order)
    assert set(rows) == {"TPMT"} and rows["TPMT"]["outcome_value"] == 1


def test_f2_every_inpatient_drg_item_uses_the_total_payment_field():
    """Four older items used Avg_Mdcr_Pymt_Amt (Medicare's own share) beside newer ones on Avg_Tot_Pymt_Amt, 16-32% apart, all under one
    label. Values re-read from data.cms.gov on 2026-10-15."""
    total = {"DRG 280": 14_781.56, "DRG 281": 8_868.56, "DRG 064": 18_832.20, "DRG 377": 16_677.34, "DRG 065": 9_913.60,
             "DRG 558": 8_690.49, "DRG 699": 10_420.45, "DRG 809": 13_282.31}
    seen = {}
    for item in reg.COSTS.values():
        if item.code in total:
            seen[item.code] = item.value
    assert seen == total
    assert "Avg_Tot_Pymt_Amt" in reg._CMS_INPT


def test_f3_the_confirmatory_typing_is_charged_in_expectation():
    """Bought only when abacavir is prescribed, so its price x p_rx, not its full price beside a benefit scaled by p_rx."""
    x = he.analyze_health_economics(
        {"pgx_summary": {"HLA-B*57:01": {"phenotype": "HLA-B*57:01 Positive", "confidence": "high"}}}, pd.DataFrame())["findings_with_economics"][0]
    e = he.PGX_ECONOMICS["HLA-B*57:01"]
    assert x["intervention_cost"] == pytest.approx(e["cost"] * e["p_rx"], abs=0.01) == pytest.approx(3.47, abs=0.01)   # 2026 dollars (D-038): was 3.40; the CY2025 fee $169.90 x1.02149 = $173.55, x p_rx 0.02
    assert x["npv_3year"] > 0 and x["roi"] > 1, "the pathway whose effect gate passes is not loss-making by construction"


def test_f4_slco1b1_is_one_event_in_every_table():
    from econ.pgx_cea_resolution import KEYS
    from econ.value_of_information import PGX_CEA
    e, c, k = he.PGX_ECONOMICS["SLCO1B1"], PGX_CEA["SLCO1B1/simvastatin"], KEYS["SLCO1B1/simvastatin"]
    # 2026 dollars (D-038): the 2024-dollar event cost $401.47 is restated to the price year (x1.05095), $421.93 (was 401.47)
    _cost = cx.usd(401.47, 2024)
    assert (e["adr_cost"], e["qaly_gain"]) == (c["adr_cost"], c["qaly"]) == (k.cost_here, k.qaly_here) == (_cost, 0.01)
    assert k.cost_other_registry == _cost and k.qaly_other_registry == 0.01


def test_f7_ugt1a1_is_hulshofs_own_inputs():
    e = he.PGX_ECONOMICS["UGT1A1"]
    assert (e["p_adr"], e["rrr"]) == (0.24, pytest.approx(1 - 0.065 / 0.24, abs=0.005)) and "34998046" in e["src"]


def test_f15_a_target_year_past_the_index_is_refused_not_silently_unrestated():
    with pytest.raises(ValueError, match="past the price index"):
        cx.to_usd(1000.0, "GBP", 2019, target_year=max(CPI_MEDICAL_CARE) + 1)   # the first year past the one index (2026 under D-038; it was 2024, so 2025 was refused)
    assert cx.to_usd(1000.0, "GBP", 2019).inflator > 1.0


def test_f6_a_2024_bound_on_a_parameter_held_in_an_older_year_is_stored_in_that_year():
    """`restate` multiplies the value by the index of the parameter's price year, and a sensitivity bound is put in `value`, so a CY2024
    floor on a 2013-dollar parameter entered the tornado and PSA 33% high."""
    lo, _hi = next((a, b) for k, a, b in PM.RANGES["aadc"] if k == "c_odyssey")
    assert PM.restate(PM.with_(PM.MODELS["aadc"][1], c_odyssey=lo))["c_odyssey"]["value"] == pytest.approx(4_112.22 * PM.cost_factor(PM.CMS_PRICE_YEAR), abs=0.01)   # the 2024 floor, restated once to the price year (D-038)
    lo, _hi = next((a, b) for k, a, b in PM.RANGES["gaucher"] if k == "c_admin_inf")
    assert PM.restate(PM.with_(PM.MODELS["gaucher"][1], c_admin_inf=lo))["c_admin_inf"]["value"] == pytest.approx(79.91 * PM.cost_factor(PM.CMS_PRICE_YEAR), abs=0.01)


def test_f5_the_dravet_sign_is_shown_against_a_net_price_scenario():
    label = "net of a 30% manufacturer rebate on the Medicaid gross price"
    assert PM.SCENARIOS["dravet"][label] == {"drug_cost_year": pytest.approx(18_164.44, abs=0.01)}
    fn, base, _ = PM.MODELS["dravet"]
    q, c = PM.evaluate("dravet")
    q2, c2 = PM.evaluate("dravet", PM.with_(base, **PM.SCENARIOS["dravet"][label]))
    # a 30% rebate turns the sign: the break-even is a 29% discount since the seizure cost is restated from 2017 dollars (decision D-012;
    # it was a 32% discount, $17,590, and the rebate only narrowed the loss). 2026 dollars (D-038): the break-even is $20,265 in the drug
    # price's own 2024 dollars (was $18,339), a 22% discount: the QALY term x1.18891 and the restated seizure cost raise it, and the drug
    # price is itself restated once from 2024
    assert PM.nmb(q, c) < 0 < PM.nmb(q2, c2)
    assert PM.breakeven("dravet", "drug_cost_year", 1_000.0, 25_949.2) == pytest.approx(20_265, abs=15)


def test_f9_the_lifetime_clopidogrel_band_states_what_the_sign_depends_on():
    from econ import pgx_pathways as pp
    s = pp.clopidogrel_lifetime_scenarios()
    # THE SIGN IS A BAND (2026-10-16, after the ITT act cost, the derived stroke QALY and the 2024 restatement of Limdi's 2016 dollars):
    # +$139 at the base, negative if the added life-years' future costs count or the non-fatal decrement fades, and across the interval.
    # 2026 dollars (D-038): the base is +$698.56 and counting the survivors' future costs no longer turns it negative (-$198.44 -> +$334.02:
    # the QALY term moves x1.18891, the 2023-dollar survivor cost x1.0792); the fading decrement and the upper CI still do
    assert s["base_first_event_hr_0_66"] == pytest.approx(698.56, abs=0.1)
    assert 0 < s["base_counting_survivor_costs"] < s["scenario_cumulative_counting_survivor_costs"]
    assert s["base_counting_survivor_costs"] == pytest.approx(334.02, abs=0.1)
    assert s["base_if_nonfatal_decrement_fades_0_577"] < 0
    assert s["first_event_hr_1_02_upper_ci"] < 0 < s["first_event_hr_0_43_lower_ci"]
    # the 2016 act cost and harm as published (undone alone): +$1,691.00 (+$910.59 in 2019 dollars)
    assert s["base_with_the_2016_act_cost_and_harm_unrestated"] == pytest.approx(1_691.00, abs=0.1)


def test_f10_every_pgx_pathway_input_is_in_2024_dollars_by_the_one_convention():
    """Review F10 (2026-10-16): rows in different price years were summed into one headline. Limdi 2020 (2016 USD), Schackman 2008 (2006 USD,
    not 2008: the paper says so) and Brooks 2022 (2020 USD) are restated by CPI-U medical care; the CMS payments are CY2024 already."""
    from econ import pgx_pathways as pp
    from econ.currency import inflate_usd
    from econ.health_economics import PGX_ECONOMICS
    assert pp.CLOPIDOGREL_ACT_COST_FULL == pytest.approx(inflate_usd(4_200.0, 2016), abs=0.01)
    assert pp.CLOPIDOGREL_SWITCH_HARM_COST == pytest.approx(inflate_usd(16.35, 2016), abs=0.01)
    assert pp.ABACAVIR_EVENT_COST == pytest.approx(inflate_usd(pp.ABACAVIR_EVENT_COST_2006, 2006), abs=0.01)
    assert pp.DPYD_EVENT_COST == pytest.approx(inflate_usd(4_977.0, 2020), abs=0.01)
    # the production table carries the same restated figures (the sync the pathway tests check for NUDT15 and the others)
    by = {p.gene: p for p in pp.DRUG_GENE_PATHWAYS}
    assert PGX_ECONOMICS["HLA-B*57:01"]["adr_cost"] == by["HLA-B*57:01"].event_cost
    assert PGX_ECONOMICS["DPYD"]["adr_cost"] == by["DPYD"].event_cost
    assert PGX_ECONOMICS["DPYD"]["cost"] == pp.DPYD_TEST_FEE


def test_f17_no_model_prices_one_physician_code_at_two_amounts():
    """Review F17 (2026-10-16): Dravet priced CPT 99204 at $177.36 (CY2026 PFS fee) in its confirmation and $160.28 (CY2024 average allowed)
    in its monitoring. One code carries one price within a model. Across models the two measures still coexist (CY2026 fee schedule rows
    in the confirmation bundles, CY2024 average allowed amounts elsewhere); that base choice is the project's."""
    import re
    pat = re.compile(r"\b(99\d{3}|95819|93306|93000|62270)\b \$([\d,]+\.\d\d)")
    for m, (_fn, base, _) in PM.MODELS.items():
        seen: dict[str, set] = {}
        for p in base.values():
            for code, amt in pat.findall(str(p.get("basis", ""))):
                seen.setdefault(code, set()).add(amt)
        assert all(len(a) == 1 for a in seen.values()), (m, seen)


def test_f14_the_abacavir_switch_regimen_decides_the_sign_and_the_base_is_unchanged():
    """F14 (2026-10-19): US prices (CMS NADAC) now exist for the regimens behind Schackman's 2006 $4-a-month gap, and the sign depends on which
    regimen a clinician switches to. The published gap stays the base until the author chooses; the US-priced alternatives are scenarios."""
    from econ import pgx_pathways as pp
    c = next(x for x in pp.DRUG_GENE_PATHWAYS if x.gene == "HLA-B*57:01")
    assert c.act_cost == pp.ABACAVIR_ACT_COST == 760.88                         # the base did not move (2026 dollars, D-038: was 728.75; the CY2025 typing fee x1.02149, the 2006 switch-drug cost 558.85 -> 587.33 x1.05095)
    s = pp.abacavir_switch_scenarios()
    # the like-for-like generic swap (emtricitabine/tenofovir DF against abacavir/lamivudine, Dec 2024 NADAC) is now a saving
    assert s["switch_drug_per_month"]["generic_swap_2024"] == pytest.approx(-33.39, abs=0.01)   # 2026 dollars (D-038): was -31.77, the Dec 2024 NADAC gap restated x1.05095
    assert s["nmb_per_carrier"]["generic_swap_2024"] > s["nmb_per_carrier"]["base_published_2006_restated"] > 0
    # a brand single tablet (Biktarvy for Triumeq) or a brand tenofovir alafenamide backbone (Descovy) turns it negative
    assert s["nmb_per_carrier"]["brand_single_tablet_biktarvy_for_triumeq_2026"] < 0
    assert s["nmb_per_carrier"]["brand_taf_backbone_descovy_for_generic_abc3tc_2026"] < s["nmb_per_carrier"]["brand_single_tablet_biktarvy_for_triumeq_2026"]
    # the break-even sits between the generic swap and the cheapest brand swap
    be = s["breakeven_extra_drug_cost_per_month"]
    assert s["switch_drug_per_month"]["generic_swap_2024"] < be < s["switch_drug_per_month"]["brand_single_tablet_biktarvy_for_triumeq_2026"]
    assert pp.NADAC_2024_12_18["abacavir_lamivudine_600_300_per_day"] == 1.56657
