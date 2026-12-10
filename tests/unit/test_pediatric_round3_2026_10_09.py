# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Round 3 (2026-10-09): the nine researched pediatric models added on 2026-10-07, verified against their sources before they
joined v1.11.

SYNTHETIC TEST FIXTURE -- NOT A REAL PERSON. No genome is read; the engine rows are inspected directly.

What is pinned:
  * rows that do not meet the research standard leave the engine with a written reason, and stay in the research record:
    CHI (assumption-only), PDE (benefit ignores the result turnaround), OTC (X-linked), Gorlin PTCH1 (assumption-only);
  * TP53 is valued for the childhood decision only, at birth only, and the Kunst fallback stays retired;
  * the HHT PSA cannot bring back the epistaxis effect the base case removed;
  * SMAD4 is priced only in a stated clinical context (vascular pathway only);
  * labels move down, never up; price years the sources do not print are removed;
  * the twelve models already in v1.11 keep their base cases to the cent.
"""
from __future__ import annotations

import pytest

from econ import modeled_total as MT
from econ import pediatric_models as PM
from risk import pediatric_registry as pr

RANK = {"assumption": 1, "proxy_published": 2, "derived": 3, "published": 4}


def _calc(rank: int) -> dict:
    return next(c for c in pr.load()["conditions"] if c["original_rank"] == rank)["calculation"]


def _keys() -> set[str]:
    return {cv.key for cv in MT.CARRIER_VALUES}


@pytest.mark.parametrize("rank,key", [(86, "carrier_ped_ped086"), (92, "carrier_ped_ped092"), (91, "carrier_ped_ped091")])
def test_a_held_model_has_no_engine_row_and_says_why(rank, key):
    calc = _calc(rank)
    assert calc["status"] == "modelled_not_wired" and calc["not_wired_reason"]
    assert not {k for k in _keys() if k == key or k.startswith(key + "_")}
    assert calc["outputs"]["incremental_qaly"] is not None          # the research record is kept


def test_pde_is_not_called_dominant():
    calc = _calc(92)
    assert "dominant" not in calc["outputs"]["icer_label"] and "not determined" in calc["outputs"]["icer_label"]
    assert "dominant" not in calc["printed"]


def test_gorlin_prices_sufu_alone():
    calc = _calc(66)
    assert set(calc["gene_not_wired"]) == {"PTCH1"}
    keys = _keys()
    assert "carrier_ped_ped066_sufu" in keys and "carrier_ped_ped066_ptch1" not in keys and "carrier_ped_ped066" not in keys


def test_tp53_is_the_childhood_block_at_birth_and_kunst_stays_retired():
    calc = _calc(11)
    q, c = PM.evaluate("tp53")
    assert q == pytest.approx(PM.tp53(PM.restate(PM.TP53_BASE), adult_block=False)[0])
    assert q < PM.tp53(PM.restate(PM.TP53_BASE), adult_block=True)[0]
    assert calc["outputs"]["incremental_qaly"] == round(q, 4)
    assert not {r[0] for r in PM.RANGES["tp53"] + PM.PSA_RANGES["tp53"]} & set(PM.TP53_ADULT_ONLY)
    (row,) = [cv for cv in MT.CARRIER_VALUES if cv.key == "carrier_ped_ped011"]
    assert row.max_age == 1.0 and "valued for a result at birth" in row.no_value_at_age_reason
    assert "childhood surveillance only" in row.note
    assert "carrier_tp53_child_kunst2022" not in _keys()


def test_the_hht_psa_cannot_bring_back_the_removed_epistaxis_effect():
    assert PM.HHT_BASE["share_recoverable_early_mgmt"]["value"] == 0.0
    assert "share_recoverable_early_mgmt" not in {r[0] for r in PM.PSA_RANGES["hht"]}


def test_smad4_is_priced_only_in_a_stated_context():
    (row,) = [cv for cv in MT.CARRIER_VALUES if cv.key == "carrier_ped_ped018_smad4"]
    assert "juvenile-polyposis care is not priced" in row.conditional_context
    for g in ("eng", "acvrl1"):
        (other,) = [cv for cv in MT.CARRIER_VALUES if cv.key == f"carrier_ped_ped018_{g}"]
        assert other.conditional_context == ""


ROUND3_TIERS = {("tp53", "case_fatality_adult_usual"), ("tp53", "rrr_adult"), ("hht", "p_bavm_eng"), ("hht", "p_bavm_acvrl1"),
                ("hht", "cost_event_pavm"), ("hht", "cost_event_ich"), ("hht", "loss_per_year_severe_ich"),
                ("hht", "share_diagnosed_usual_care"), ("hht", "p_ich_before_dx"), ("hht", "loss_per_year_pavm_survivor"),
                ("hht", "age_ich"), ("aadc", "a_s"), ("aadc", "a_u"), ("pde", "c_id_direct_pv"), ("pde", "p_lrt_u"),
                ("chi", "rd_ndi"), ("chi", "sev_share"), ("chi", "dec_severe")}


@pytest.mark.parametrize("model,name", sorted(ROUND3_TIERS))
def test_a_round3_label_moved_down_and_kept_its_value_and_price_year(model, name):
    if not PM.RESEARCHED_2026_10_16.get(model, {}).get(name, {"searched_only": True}).get("searched_only"):
        pytest.skip("superseded by the 2026-10-16 parameter research (a new sourced value; REPLACED records the newer replacement)")
    later = PM.RESEARCHED_2026_10_30.get(model, {}).get(name)
    if later and later["now"] != later["was"]:
        pytest.skip("superseded by the 2026-10-30 parameter research (a new value; REPLACED records the newer replacement)")
    r = PM.REPLACED[model][name]
    assert RANK[r["tier"]] < RANK[r["was_tier"]] or r["tier"] == r["was_tier"] == "assumption"
    assert r["now"] == r["was"]
    assert PM.MODELS[model][1][name]["tier"] == r["tier"]
    assert PM.MODELS[model][1][name].get("price_year") == PM.PRICE_YEARS.get(model, {}).get(name)


# rpe65 c_admin left this list on 2026-10-12: it is now priced from 2024 Medicare amounts and carries that price year (batch-1 research)
@pytest.mark.parametrize("model,name", [("gorlin", "mri_cost_sedated"), ("gorlin", "mri_cost_unsedated"),
                                        ("rpe65", "price_drug")])
def test_a_price_year_the_source_does_not_print_is_removed(model, name):
    assert "price_year" not in PM.MODELS[model][1][name]
    assert name in PM.PRICE_YEAR_UNSTATED[model] and name not in PM.PRICE_YEARS[model]


def test_the_sufu_survival_gap_range_reaches_the_value_its_own_source_prints():
    for table in (PM.RANGES, PM.PSA_RANGES):
        (lo,) = [a for k, a, _b in table["gorlin"] if k == "os_gap_localised_vs_metastatic"]
        assert lo <= 0.08


#: base cases of the twelve models already in v1.11 at 6eb832f: QALY per carrier, payer cost, NMB to the person, full-cost NMB
V1_11_BASE = {
    "apc": (0.0418, 5133.15, 4974, -160),   # decision D-038, 2026 dollars (the threshold x QALY term x1.18891; costs restated to the price year where they carry a year): was (0.0418, 5142.18, 4183, -959);  decision D-022, the screened arm's prophylactic colectomy paired with usual care's: was (0.0418, 4913.16, 4183, -730); decision D-020, US cancer cost discounted from age 43 and a CY2026 Medicare colonoscopy: was (0.0418, 7200.22, 4183, -3017); was (0.0418, 7242.86, 4183, -3060): batch-3 research 2026-10-12
    "cpvt": (0.0406, 49380.65, 4827, -44554),   # decision D-038, 2026 dollars (the threshold x QALY term x1.18891; costs restated to the price year where they carry a year): was (0.0406, 47004.06, 4060, -42944);  decision D-012, surveillance cost restated from 2020 dollars: was (0.0406, 43284.51, 4060, -39225); was (0.0406, 43421.95, 4060, -39362): batch-3 research 2026-10-12
   
    "ctx": (3.0, 8548971.63, 356674, -8192298),   # decision D-038, 2026 dollars (the threshold x QALY term x1.18891; costs restated to the price year where they carry a year): was (3.0, 8548971.63, 300000, -8248972);  decision D-017, a child's chenodiol by weight (EU label) instead of the adult dose from 5: was (3.0, 11029596.52, 300000, -10729597); 2026-10-30 research, qaly_gain 3.4 -> 3.0 (mortality added): was (3.4, 11029596.52, 340000, -10689597); before that (3.4, 11029895.07, 340000, -10689895): batch-2 research 2026-10-12, counselling_cost
   
    "dravet": (0.1717, 27399.89, 20411, -6989),   # decision D-038, 2026 dollars (the threshold x QALY term x1.18891; costs restated to the price year where they carry a year): was (0.1717, 26071.49, 17168, -8904);  decision D-012, seizure cost restated from 2017 dollars: was (0.1717, 26930.87, 17168, -9763); F17 2026-10-16: confirmation_cost $362.56 (CY2026) -> $345.22 (CY2024, the monitoring bundle's prices); was (0.1717, 26948.21, 17168, -9780)
                  # SIGN MOVED at full cost (round-2 cost research 2026-10-15: drug_cost_year $8,000 -> $25,949.20, stiripentol at the Medicaid gross price; the drug is a project decision); was (0.1717, 5947.65, 17168, 11220): monitoring_cost $2,000 -> $839.75; before that (0.1717, 7107.9, 17168, 10060): 2026-10-15 cost research, monitoring_cost $2,000 -> $839.75; before that (0.1717, 7245.34, 17168, 9923): batch-1 research 2026-10-12, confirmation_cost
    "glut1": (0.2183, 9218.27, 21709, 12491),   # decision D-038, 2026 dollars (the threshold x QALY term x1.18891; costs restated to the price year where they carry a year): was (0.2183, 10074.49, 17585, 7511);  decision D-021, the avoided cost is a Canadian diagnostic cost, converted (2,850 -> 2,440.53 a year): was (0.2183, 8699.79, 17585, 8885); decision D-007, efficacy_share 0.55 -> 0.51 (x 12/13 affected carriers with epilepsy): was (0.2354, 8699.79, 19297, 10598); SIGN MOVED 2026-10-30, efficacy_share 0.25 -> 0.55 (derived; 0.14 at the low end): was (0.107, 8699.79, 6456, -2244); before that (0.107, 8837.23, 6456, -2381): batch-2 research 2026-10-12, counselling_cost
    "long_qt": (0.0508, 35461.93, 6042, -29420),   # decision D-038, 2026 dollars (the threshold x QALY term x1.18891; costs restated to the price year where they carry a year): was (0.0508, 33760.18, 5082, -28678);  decision D-012, surveillance cost restated from 2020 dollars: was (0.0508, 31096.8, 5082, -26015); was (0.0508, 31234.24, 5082, -26152): batch-3 research 2026-10-12
   
    "neonatal_diabetes": (0.0319, -2362.83, 3797, 6159),   # decision D-038, 2026 dollars (the threshold x QALY term x1.18891; costs restated to the price year where they carry a year): was (0.0319, -2239.69, 3193, 5433);  decision D-012, DKA cost restated from 2016 dollars: was (0.0319, -1658.82, 3193, 4852); was (0.0319, -2011.9, 3193, 5205): 2026-10-15 round-2 cost research, monitoring_cost $500 -> $853.08
    "retinoblastoma": (0.9152, 62697.69, 108804, 46107),     # decision D-038, 2026 dollars (the threshold x QALY term x1.18891; costs restated to the price year where they carry a year): was (0.9152, 59675.56, 91516, 31840);  decision D-010, qaly_loss_per_enucleation 2.0 -> 1.07 (0.037 a year, as NF1 and Stickler): was (1.266, 59675.56, 126600, 66924); before that (1.167, 12500.0, 116700, 104200): batch-1 research 2026-10-12
    "tsc": (0.0838, 6938.63, 9965, 3027),   # decision D-038, 2026 dollars (the threshold x QALY term x1.18891; costs restated to the price year where they carry a year): was (0.0838, 6619.81, 8382, 1762);  decision D-018, qaly_per_dre_avoided 3.0 (assumed) -> 2.99 (proxy_published): was (0.0841, 6619.81, 8405, 1785); was (0.0841, 1210.54, 8405, 7195): 2026-10-15 round-2 cost research, dre_cost_pv $180,000 -> $119,909 and vigabatrin_cost $5,000 -> $21,104   # was (0.107, 3561.0, 10695, 7134): batch-2 research 2026-10-12
    "vhl": (0.3437, 4041.89, 40862, 36821),   # decision D-038, 2026 dollars (the threshold x QALY term x1.18891; costs restated to the price year where they carry a year): was (0.3437, 4041.89, 34370, 30328);  2026-10-30 research, morbidity_qaly_loss 1.0 -> 0.92 (derived): was (0.3537, 4041.89, 35372, 31330)
    "wilson": (0.562, 41761.26, 66813, 25052),   # decision D-038, 2026 dollars (the threshold x QALY term x1.18891; no cost term carries a year): was (0.562, 41761.26, 56197, 14436); decision D-025, the avoided transplant discounted from age 21.2: was (0.562, 40585.29, 56197, 15612)
    "xlh": (0.0501, 1189.12, 5956, 4767),   # decision D-038, 2026 dollars (the threshold x QALY term x1.18891; the 2024 drug prices x1.05095): was (0.0501, 1155.71, 5010, 3854); was (0.0501, 1948.04, 5010, 3062): 2026-10-15 round-2 cost research, therapy_cost_year $2,000 -> $905.65
   
}


@pytest.fixture(scope="module")
def results():
    return PM.run()


@pytest.mark.parametrize("name", sorted(V1_11_BASE))
def test_an_existing_model_keeps_its_v1_11_base_case(name, results):
    r = results[name]
    assert (r["qaly_per_carrier"], r["payer_cost"], r["nmb_individual"], r["nmb_per_carrier"]) == V1_11_BASE[name]
