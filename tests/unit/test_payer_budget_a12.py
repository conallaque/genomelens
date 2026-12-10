# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""A12 (2026-11-23; route 07, review L4-06): the Tier 1 panel's budget impact for a health plan, built bottom-up.

`econ/program/payer_budget.py` is a BUDGET analysis: five years, undiscounted, by single year of age, from the published figures of
Guzauskas 2023 (one copy of each, in `econ/program/tier1_panel.py`) and the national age mix (Census Bureau, pinned with its
provenance), with every input replaceable by a plan. These tests recompute its arithmetic independently: a case small enough to do
by hand, the review's year-1 invariant, the published arithmetic, the churn and coverage mechanics, the increment-over-the-average-risk
-schedule rules, the break-even identities, and that it never reads a discounted or lifetime figure. Synthetic inputs and the public
national age table only; no genome is read.
"""
from __future__ import annotations

import ast
import csv
import hashlib
import io
import json
import re
from html.parser import HTMLParser
from pathlib import Path

import pytest

from econ.partner import partner_summary as ps
from econ.program import payer_budget as pb
from econ.program import tier1_panel as tp
from report.program_budget import render_program_budget

ROOT = Path(__file__).resolve().parents[2]
POP = json.loads((ROOT / "data/econ/population/us_resident_population_by_age_2025.json").read_text(encoding="utf-8"))["by_age"]
PROV = json.loads((ROOT / "data/econ/population/us_resident_population_by_age_2025.provenance.json").read_text(encoding="utf-8"))
K = tp.factor()                                  # USD 2020 to the price year, by the index alone
ZERO_COSTS = {k: 0.0 for k in ("cost_mri", "cost_mammography", "cost_rrm", "cost_rrso", "cost_colonoscopy", "cost_statin")}


def pv(key: str) -> float:
    return tp.printed_value(key)


def eligible(age: int, n: float = 1_000_000) -> float:
    return n * POP[str(age)]["total"] / sum(v["total"] for v in POP.values())


def female(age: int) -> float:
    return POP[str(age)]["female"] / POP[str(age)]["total"]


def one_age_case(**more) -> dict:
    """A plan of 100,000, one age, nobody leaving, everyone eligible tested in each year, no management cost: small enough to do by hand."""
    return {"age_from": 30, "age_to": 30, "plan_members": 100_000.0, "churn_per_year": 0.0,
            "uptake_coverage_by_year": (1, 1, 1, 1, 1), **ZERO_COSTS, **more}


# ── the arithmetic, by hand ─────────────────────────────────────────────────────────────────────────────────────────
def test_a_case_small_enough_to_do_by_hand():
    r = pb.run(one_age_case())
    e, f = eligible(30, 100_000), female(30)
    h, l_, fh = pv("in.prevalence_hboc"), pv("in.prevalence_ls"), pv("in.prevalence_fh")
    probands = e * (h * (1 - pv("in.prior_hboc") * f) + l_ * (1 - pv("in.prior_ls")) + fh * (1 - pv("in.prior_fh")))
    price, fu = pv("in.assay") * K, pv("in.followup") * K
    cas_tests = probands * 4.0 * pv("in.inform") * pv("in.relatives_tested")
    for y in r["years"]:                      # one age band, nobody stays in it, so every year starts from the same members
        c = y["costs"]
        assert y["tests"] == pytest.approx(e, rel=1e-12)
        assert c["assay"] == pytest.approx(e * price, rel=1e-12)
        assert c["followup"] == pytest.approx(probands * fu, rel=1e-12)
        assert c["cascade_assay"] == pytest.approx(cas_tests * price, rel=1e-12)
        assert c["cascade_followup"] == pytest.approx(cas_tests * pv("in.relatives_carriers") * fu, rel=1e-12)
        assert sum(v for k, v in c.items() if k not in ("assay", "followup", "cascade_assay", "cascade_followup")) == 0.0


def test_year_one_testing_spend_is_tested_times_assay_plus_follow_up_on_the_newly_identified():
    """The review's invariant (L4-06), by age with the plan's age mix: tested x (assay + follow-up x prevalence x (1 - prior
    knowledge)), where HBOC prior knowledge is the women's (0.17 of the women, never of the men)."""
    r = pb.run()
    price, fu = pv("in.assay") * K, pv("in.followup") * K
    h, l_, fh = pv("in.prevalence_hboc"), pv("in.prevalence_ls"), pv("in.prevalence_fh")
    want = 0.0
    for a in range(20, 44):
        new = 0.2 * eligible(a)
        q = h * (1 - pv("in.prior_hboc") * female(a)) + l_ * (1 - pv("in.prior_ls")) + fh * (1 - pv("in.prior_fh"))
        want += new * (price + fu * q)
    y1 = r["years"][0]
    assert y1["costs"]["assay"] + y1["costs"]["followup"] == pytest.approx(want, rel=1e-12)


def test_the_eligible_members_are_the_plans_size_times_the_ratio_of_sums():
    r = pb.run()
    e = sum(eligible(a) for a in range(20, 44))
    assert r["years"][0]["tests"] == pytest.approx(0.2 * e, rel=1e-12)
    assert 0.39 < e / 1_000_000 < 0.41                    # 39.86% of the under-65 population is aged 20 to 43


def test_a_plan_supplying_its_own_counts_replaces_the_national_mix():
    own = {a: 1000.0 for a in range(20, 44)}
    r = pb.run({"members_by_age": own, "plan_members": 50_000.0})
    assert r["years"][0]["tests"] == pytest.approx(0.2 * 24_000.0)
    assert r["years"][0]["pmpm"] == pytest.approx(r["years"][0]["net"] / (50_000.0 * 12.0))


# ── the published arithmetic ────────────────────────────────────────────────────────────────────────────────────────
def test_the_articles_prior_knowledge_and_cascade_figures_recompute():
    w = next(f for f in tp.figures() if f.key == "recomputed.prior_knowledge")
    assert w.value == pytest.approx(0.0863, abs=1e-4) and round(w.value, 2) == pv("in.prior") == 0.09
    assert pv("in.inform") * pv("in.relatives_tested") == pytest.approx(pv("in.cascade"))
    assert pv("in.prevalence_hboc") + pv("in.prevalence_ls") + pv("in.prevalence_fh") == pytest.approx(pv("in.prevalence_total"))


def test_each_source_figure_has_one_copy_the_table_of_the_article():
    """The default of every published input is the table's value, restated by the index for money, and nothing is typed twice."""
    by = {i.key: i for i in pb.defaults()}
    assert by["assay_price"].value == pytest.approx(pv("in.assay") * K) and by["assay_price"].usd2020 == 250.0
    assert by["cost_rrm"].usd2020 == 22_110.0 and by["cost_colonoscopy"].usd2020 == 1_555.0
    assert by["prevalence_ls"].value == pv("in.prevalence_ls") == 0.0035
    assert by["rrso_cumulative_40"].value == 0.48 and by["rrm_cumulative_30"].value == 0.15
    for i in by.values():
        assert i.tier in ("published", "derived", "assumption") and i.source.strip(), i.key
    assert {i.tier for i in by.values()} == {"published", "derived", "assumption"}


# ── uptake, churn and the coverage target ────────────────────────────────────────────────────────────────────────────
def test_tests_are_the_coverage_target_less_the_members_who_stayed():
    """Two ages, 15% leave: a member tested at 30 in year 1 is 31 in year 2, so year 2's tests at 31 are 40% of the members there
    less the 30-year-olds tested the year before who stayed."""
    over = {"age_from": 30, "age_to": 31, "plan_members": 100_000.0, "churn_per_year": 0.15, **ZERO_COSTS}
    r = pb.run(over)
    e30, e31 = eligible(30, 100_000), eligible(31, 100_000)
    assert r["years"][0]["tests"] == pytest.approx(0.2 * (e30 + e31))
    t2_at_31 = max(0.0, 0.4 * e31 - 0.2 * e30 * 0.85)
    t2_at_30 = 0.4 * e30                                   # the members now 30 were 29 a year ago: none was tested
    assert r["years"][1]["tests"] == pytest.approx(t2_at_30 + t2_at_31)


def test_churn_makes_the_plan_test_the_entrants_again_and_so_costs_more():
    nets = [pb.run({"churn_per_year": c})["net"] for c in (0.0, 0.15, 0.30)]
    tests = [sum(y["tests"] for y in pb.run({"churn_per_year": c})["years"]) for c in (0.0, 0.15, 0.30)]
    assert nets[0] < nets[1] < nets[2] and tests[0] < tests[1] < tests[2]


def test_no_uptake_costs_nothing_and_more_uptake_costs_more():
    zero = pb.run({"uptake_coverage_by_year": (0, 0, 0, 0, 0)})
    assert zero["net"] == 0.0 and zero["neutral_price"]["value"] is None and zero["break_even_offset"]["value"] is None
    assert all(y["per_tested_member_month"] is None for y in zero["years"])
    nets = [pb.run({"uptake_coverage_by_year": tuple(s * (i + 1) for i in range(5))})["net"] for s in (0.05, 0.10, 0.20)]
    assert nets[0] < nets[1] < nets[2]


# ── management: the increment over the average-risk schedule ──────────────────────────────────────────────────────────
def test_an_hboc_woman_is_charged_the_mri_and_the_mammogram_she_would_not_get_anyway():
    P = pb.resolve()
    mri, mam = P["cost_mri"], P["cost_mammography"]
    adh = P["hboc_surveillance_adherence"]
    young, older = pb.per_carrier(P, "hboc", 35), pb.per_carrier(P, "hboc", 45)

    def keep(age):                                                # the share of breasts not yet removed
        return 1 - pb._cumulative(P, "rrm", age)

    assert young["hboc_surveillance"] == pytest.approx(adh * keep(35) * (mri + 1.0 * mam))      # no average-risk mammogram before 40
    assert older["hboc_surveillance"] == pytest.approx(adh * keep(45) * (mri + 0.5 * mam))      # the biennial one from 40 is subtracted
    assert pb.per_carrier(P, "hboc", 27)["hboc_surveillance"] == pytest.approx(adh * keep(27) * mri)   # MRI from 25, mammography from 30


def test_risk_reducing_surgery_follows_the_published_cumulative_curve_by_age():
    P = pb.resolve()
    s31 = pb.per_carrier(P, "hboc", 31)["hboc_surgery"]
    # age 31 is a tenth of the way from the printed age 30 to the printed age 40, so a one-year step is a tenth of each line's rise
    step_rrm, step_rrso = (0.30 - 0.15) / 10, (0.48 - 0.08) / 10
    assert s31 == pytest.approx(step_rrm * P["cost_rrm"] + step_rrso * P["cost_rrso"])
    assert pb._cumulative(P, "rrm", 20) == 0.0 and pb._cumulative(P, "rrm", 30) == 0.15 and pb._cumulative(P, "rrm", 65) == 0.36
    assert pb._cumulative(P, "rrm", 25) == pytest.approx(0.075) and pb._cumulative(P, "rrso", 25) == pytest.approx(0.04)   # from nothing at 20
    assert pb._cumulative(P, "rrso", 35) == pytest.approx((0.08 + 0.48) / 2)
    assert pb.per_carrier(P, "hboc", 61)["hboc_surgery"] == 0.0           # the curve is flat after 60


def test_colonoscopy_and_statins_are_increments_too():
    P = pb.resolve()
    before, after = pb.per_carrier(P, "ls", 44)["ls_colonoscopy"], pb.per_carrier(P, "ls", 46)["ls_colonoscopy"]
    assert before == pytest.approx(0.8 * P["cost_colonoscopy"]) and after == pytest.approx(0.7 * P["cost_colonoscopy"])
    assert pb.per_carrier(P, "fh", 35)["fh_statin"] == pytest.approx(0.30 * P["cost_statin"])


def test_every_hboc_cost_falls_on_women_and_prior_knowledge_is_theirs():
    r = pb.run(one_age_case(cost_mri=1000.0))
    e, f = eligible(30, 100_000), female(30)
    y1 = r["years"][0]
    women_managed = e * pv("in.prevalence_hboc") * f * (1 - pv("in.prior_hboc"))
    cas_women = e * pv("in.prevalence_hboc") * (1 - pv("in.prior_hboc") * f) * 4.0 * 0.14 * 0.5 * f
    want = pb.per_carrier(pb.resolve(one_age_case(cost_mri=1000.0)), "hboc", 30)["hboc_surveillance"] * (women_managed + cas_women)
    assert y1["costs"]["hboc_surveillance"] == pytest.approx(want, rel=1e-9)
    # the men with a variant are identified and counseled (the follow-up) but not managed: the proband count includes them
    assert y1["newly_identified"] > women_managed + e * (pv("in.prevalence_ls") * 0.87 + pv("in.prevalence_fh") * 0.95)


def test_a_carrier_who_already_knew_costs_nothing_extra():
    base = pb.run(one_age_case(cost_colonoscopy=1000.0))
    known = pb.run(one_age_case(cost_colonoscopy=1000.0, prior_ls=1.0))
    assert known["years"][0]["costs"]["ls_colonoscopy"] == 0.0 < base["years"][0]["costs"]["ls_colonoscopy"]
    assert known["years"][0]["already_known"] > base["years"][0]["already_known"]


def test_the_catch_up_rule_adds_the_surgeries_a_woman_found_past_the_curve_would_have_had():
    over = one_age_case(cost_rrm=10_000.0, cost_rrso=4_000.0)
    off, on = pb.run(over), pb.run({**over, "surgery_catch_up": 1.0})
    P = pb.resolve(over)
    new_women = eligible(30, 100_000) * pv("in.prevalence_hboc") * female(30) * 0.83
    cas_women = eligible(30, 100_000) * pv("in.prevalence_hboc") * (1 - 0.17 * female(30)) * 4.0 * 0.14 * 0.5 * female(30)
    extra = (new_women + cas_women) * (0.15 * 10_000.0 + 0.08 * 4_000.0)
    assert on["years"][0]["costs"]["hboc_surgery"] - off["years"][0]["costs"]["hboc_surgery"] == pytest.approx(extra, rel=1e-9)
    assert P["surgery_catch_up"] == 0.0


def test_a_less_sensitive_assay_finds_fewer_carriers_and_still_costs_the_same_assay():
    full, half = pb.run(one_age_case()), pb.run(one_age_case(analytic_sensitivity=0.5))
    assert half["years"][0]["costs"]["assay"] == full["years"][0]["costs"]["assay"]
    assert half["years"][0]["newly_identified"] == pytest.approx(0.5 * full["years"][0]["newly_identified"])


# ── cascade, offsets and the work-up lines ────────────────────────────────────────────────────────────────────────────
def test_cascade_tests_follow_the_proband_count_and_the_plans_coverage_of_relatives():
    r = pb.run(one_age_case())
    y = r["years"][0]
    assert y["cascade_tests"] == pytest.approx(y["newly_identified"] * 4.0 * 0.7 * 0.2)
    assert y["cascade_carriers"] == pytest.approx(0.5 * y["cascade_tests"])
    half = pb.run(one_age_case(relatives_in_plan_share=0.5))["years"][0]
    none = pb.run(one_age_case(p_relative_tested=0.0))["years"][0]
    assert half["cascade_tests"] == pytest.approx(0.5 * y["cascade_tests"]) and none["cascade_tests"] == 0.0


def test_vus_false_positive_and_program_costs_flow_to_their_lines():
    r = pb.run(one_age_case(vus_rate=0.02, vus_workup_cost=100.0, false_positive_rate=0.01, false_positive_workup_cost=300.0,
                            program_cost_first_year=50_000.0, program_cost_per_test=3.0))
    e = eligible(30, 100_000)
    assert r["years"][0]["costs"]["workup"] == pytest.approx(e * (0.02 * 100.0 + 0.01 * 300.0))
    assert r["years"][0]["costs"]["program"] == pytest.approx(50_000.0 + 3.0 * e)
    assert r["years"][1]["costs"]["program"] == pytest.approx(3.0 * e)


def test_the_offset_that_breaks_even_does_break_even_and_offsets_are_linear():
    base = pb.run()
    k = base["break_even_offset"]["value"]
    assert k is not None and k > 0 and base["offsets"] == 0.0
    at = pb.run({"offset_per_carrier_year": k})
    assert at["net"] == pytest.approx(0.0, abs=1.0) and at["offsets"] == pytest.approx(base["net"], rel=1e-9)
    half = pb.run({"offset_per_carrier_year": k / 2})
    assert half["net"] == pytest.approx(base["net"] / 2, rel=1e-9)
    # the break-even is the plan's gross cost per carrier-year, so an offset already assumed does not move it
    assert pb.run({"offset_per_carrier_year": 3_000.0})["break_even_offset"]["value"] == pytest.approx(k, rel=1e-12)


def test_the_budget_neutral_price_is_negative_by_default_and_said_so_and_is_the_price_that_zeroes_the_net_when_positive():
    base = pb.run()
    n = base["neutral_price"]
    assert n["value"] < 0 and n["text"].startswith("No non-negative test price is budget-neutral")
    assert "NOT PRODUCT PRICING ADVICE" in n["label"] and "not the price at which screening is cost-effective" in n["kind"]
    big = pb.run({"offset_per_carrier_year": 200_000.0})            # offsets large enough that a positive price balances them
    p = big["neutral_price"]["value"]
    assert p is not None and p > 0 and big["neutral_price"]["text"].startswith("A test price of about")
    assert pb.run({"offset_per_carrier_year": 200_000.0, "assay_price": p})["net"] == pytest.approx(0.0, abs=1.0)


# ── the identities ──────────────────────────────────────────────────────────────────────────────────────────────────
def test_every_total_is_the_sum_of_its_parts_and_pmpm_is_net_over_member_months():
    r = pb.run({"churn_per_year": 0.2, "offset_per_carrier_year": 500.0})
    cum = 0.0
    for y in r["years"]:
        assert y["net"] == pytest.approx(sum(y["costs"].values()) - y["offsets"], rel=1e-12)
        assert y["pmpm"] == pytest.approx(y["net"] / (1_000_000 * 12))
        assert y["per_tested_member_month"] == pytest.approx(y["net"] / (y["tested_members"] * 12))
        cum += y["net"]
        assert y["cumulative"] == pytest.approx(cum)
    assert r["net"] == pytest.approx(cum) and r["pmpm_average"] == pytest.approx(cum / (1_000_000 * 60))
    assert sum(r["lines"].values()) - r["offsets"] == pytest.approx(r["net"])


def test_the_result_is_stamped_money_payer_modeled_conditional_and_never_discounted():
    r = pb.run()
    s = r["semantics"]
    assert (s["metric_type"], s["beneficiary_scope"], s["realization_state"]) == (ps.MONEY_CONDITIONAL, ps.PAYER, ps.MODELED_CONDITIONAL)
    assert r["discounted"] is False and r["horizon_years"] == 5 and "not an expected value for anyone" in s["qualification"]


def test_it_never_reads_a_discounted_or_lifetime_figure(monkeypatch):
    seen: list[str] = []
    real, real_value = tp.printed, tp.printed_value
    monkeypatch.setattr(tp, "printed", lambda k: (seen.append(k), real(k))[1])
    monkeypatch.setattr(tp, "printed_value", lambda k: (seen.append(k), real_value(k))[1])
    pb.run()
    pb.scenario_definitions()
    assert seen and all(k.startswith("in.") for k in seen), sorted({k for k in seen if not k.startswith("in.")})
    tree = ast.parse((ROOT / "econ/program/payer_budget.py").read_text(encoding="utf-8"))
    imported = {n.module for n in ast.walk(tree) if isinstance(n, ast.ImportFrom) and n.module}
    assert imported <= {"__future__", "collections.abc", "dataclasses", "functools", "pathlib", "typing", "core", "econ.parameters",
                        "econ.partner", "econ.program"}, imported
    names = {n.id for n in ast.walk(tree) if isinstance(n, ast.Name)} | {n.attr for n in ast.walk(tree) if isinstance(n, ast.Attribute)}
    assert not [x for x in names if re.search(r"discount|npv|\bicer\b|qaly|modeled_total|markov", x, re.I)], sorted(names)


# ── refusals ────────────────────────────────────────────────────────────────────────────────────────────────────────
@pytest.mark.parametrize("bad", [
    {"nonsense": 1}, {"assay_price": -1}, {"assay_price": float("nan")}, {"assay_price": "free"}, {"churn_per_year": 1.0},
    {"p_inform": 1.5}, {"plan_members": 0}, {"age_from": 19}, {"age_to": 61}, {"age_from": 40, "age_to": 30},
    {"uptake_coverage_by_year": (0.2, 0.4)}, {"uptake_coverage_by_year": (0.5, 0.4, 0.6, 0.8, 1.0)},
    {"uptake_coverage_by_year": (0.2, 0.4, 0.6, 0.8, 1.2)}, {"rrm_cumulative_50": 0.1}, {"adherence_multiplier": -1},
    {"members_by_age": {20: 10.0}}, {"members_by_age": {a: -1.0 for a in range(20, 44)}}])
def test_an_unknown_key_or_an_out_of_range_value_is_refused(bad):
    with pytest.raises(pb.BudgetInputError):
        pb.run(bad)


def test_medicare_ages_are_out_of_the_commercial_analysis():
    assert pb._defaults_by_key()["age_to"].bounds == (20.0, 60.0)
    with pytest.raises(pb.BudgetInputError, match="age_to"):
        pb.run({"age_to": 65})


# ── the scenarios ───────────────────────────────────────────────────────────────────────────────────────────────────
def test_the_scenario_table_has_the_articles_own_scenarios_and_moves_the_right_way():
    rows = {s["key"]: s for s in pb.scenarios()}
    base = rows["base"]
    assert base["net"] == pytest.approx(pb.run()["net"]) and base["change"] == 0.0
    assert {"price_low", "price_high", "prevalence_low", "prevalence_high", "followup_low", "followup_high", "cascade_none",
            "cascade_high"} <= set(rows)
    assert rows["uptake_5"]["net"] < rows["uptake_10"]["net"] < base["net"]
    assert rows["price_low"]["net"] < base["net"] < rows["price_high"]["net"]
    assert rows["churn_none"]["net"] < base["net"] < rows["churn_high"]["net"]
    assert rows["prevalence_low"]["net"] < base["net"] < rows["prevalence_high"]["net"]
    assert rows["followup_low"]["net"] < base["net"] < rows["followup_high"]["net"]
    assert rows["cascade_none"]["net"] < base["net"] < rows["cascade_high"]["net"]
    assert rows["surgery_catch_up"]["net"] > base["net"] and rows["relatives_half"]["net"] < base["net"]
    for s in rows.values():
        assert s["change"] == pytest.approx(s["net"] - base["net"])


def test_the_scenarios_sit_on_the_plans_own_inputs():
    mine = pb.scenarios({"assay_price": 180.0, "churn_per_year": 0.05})
    assert mine[0]["net"] == pytest.approx(pb.run({"assay_price": 180.0, "churn_per_year": 0.05})["net"])
    assert {s["key"]: s for s in mine}["price_low"]["net"] != {s["key"]: s for s in pb.scenarios()}["price_low"]["net"]


# ── the data it stands on ────────────────────────────────────────────────────────────────────────────────────────────
def test_the_national_age_table_is_what_its_provenance_says_it_is():
    data = (ROOT / "data/econ/population/us_resident_population_by_age_2025.json").read_bytes()
    assert hashlib.sha256(data).hexdigest() == PROV["sha256"]
    assert len(POP) == 65 and sum(v["total"] for v in POP.values()) == PROV["population_under_65"] == 277_167_769
    assert all(v["total"] == v["male"] + v["female"] for v in POP.values())
    assert PROV["source_url"].startswith("https://www2.census.gov/") and PROV["license"].startswith("US Government work")
    assert PROV["population_under_65"] + PROV["population_65_and_over"] == PROV["population_all_ages"]


# ── the page and the CSV: one table ─────────────────────────────────────────────────────────────────────────────────
class _Cells(HTMLParser):
    def __init__(self):
        super().__init__()
        self.cells: dict[tuple[str, str], str] = {}
        self._at, self._buf = None, []

    def handle_starttag(self, tag, attrs):
        a = dict(attrs)
        if tag in ("td", "div") and "data-key" in a:
            self._at, self._buf = (a["data-key"], a["data-col"]), []

    def handle_endtag(self, tag):
        if tag in ("td", "div") and self._at:
            self.cells[self._at] = "".join(self._buf).strip()
            self._at = None

    def handle_data(self, data):
        if self._at:
            self._buf.append(data)


def test_the_page_prints_what_the_csv_holds():
    over = {"churn_per_year": 0.2}
    parser = _Cells()
    parser.feed(render_program_budget(over))
    cells = parser.cells
    rows = list(csv.DictReader(io.StringIO(pb.csv_text(over))))
    r = pb.run(over)
    for row in pb.year_rows(r):
        for y, v in enumerate(row["values"], start=1):
            assert cells[(row["key"], f"y{y}")] == pb.shown_cell(v, row["unit"]), (row["key"], y)
        if row["total"] is not None:
            assert cells[(row["key"], "total")] == pb.shown_cell(row["total"], row["unit"])
    csv_vals = {(c["section"], c["key"], c["year"]): c["value"] for c in rows}
    for row in pb.year_rows(r):
        for y, v in enumerate(row["values"], start=1):
            assert csv_vals[(row["section"], row["key"], str(y))] == ("" if v is None else str(round(v, 4)))
    used = {i["key"]: i for i in pb.input_rows(r)}
    for key, i in used.items():
        assert cells[(key, "used")].startswith(i["shown"]), key
        assert cells[(key, "tier")] == i["tier"]
        raw = csv_vals[("inputs", key, "")]
        assert (raw == "; ".join(f"{x:g}" for x in i["value"])) if isinstance(i["value"], tuple) else (float(raw) == float(i["value"]))
    for s in pb.scenarios(over):
        assert cells[(s["key"] + ".net", "value")] == pb.shown_cell(s["net"], pb.USD)
        assert csv_vals[("scenarios", s["key"] + ".net", "")] == str(round(s["net"], 4))


def test_the_page_says_what_it_is_and_is_not():
    h = render_program_budget()
    text = re.sub(r"\s+", " ", re.sub(r"<[^>]+>", " ", h))
    for must in ("Hypothetical, based on assumptions", "Not product pricing advice", "MODEL-DERIVED BUDGET-NEUTRAL VALUE",
                 "No non-negative test price is budget-neutral", "not the price at which screening is cost-effective",
                 "the maximum impact, not a forecast", "Counting no offset is not counting no induced cost", "Medicare",
                 "managed on the age schedule of the member who was tested",
                 "The inputs, uptake first"):
        assert must in text.replace("&#x27;", "'"), must
    assert h.index("Members tested by the end of each year") < h.index("Assay price, per person tested")      # uptake first


def test_the_page_and_the_csv_pass_the_partner_disclosure_scan():
    from tools.audit import partner_disclosure_scan as pds
    for over in (None, {"churn_per_year": 0.3, "assay_price": 150.0}):
        for artifact in (render_program_budget(over), pb.csv_text(over)):
            assert pds.scan(artifact) == [], [str(x) for x in pds.scan(artifact)]


# ── the writer ──────────────────────────────────────────────────────────────────────────────────────────────────────
def test_the_writer_writes_the_page_and_the_csv_and_a_refusal_writes_nothing(tmp_path, capsys):
    from tools.release import build_tier1_panel_budget as w
    assert w.main(["--out", str(tmp_path / "ok"), "--set", "churn_per_year=0.2", "--set",
                   "uptake_coverage_by_year=0.1,0.2,0.3,0.4,0.5"]) == 0
    page = (tmp_path / "ok" / w.HTML_NAME).read_text(encoding="utf-8")
    assert "20%" in page and (tmp_path / "ok" / w.CSV_NAME).read_text(encoding="utf-8").startswith("section,key,label")
    for bad in (["--set", "nonsense=1"], ["--set", "assay_price=-5"], ["--set", "churn_per_year=lots"], ["--set", "noequals"]):
        with pytest.raises(SystemExit):
            w.main(["--out", str(tmp_path / "refused"), *bad])
    assert not (tmp_path / "refused").exists()
    assert w.main(["--list"]) == 0 and "assay_price" in capsys.readouterr().out


def test_the_budget_module_is_inside_the_programs_boundary():
    """It imports `econ/` and nothing above it, and nothing in `econ/` outside `econ/program/` imports it (the glob in
    tests/structure/test_program_boundary.py covers this module by construction)."""
    from tests.structure import test_program_boundary as b
    assert "econ/program/payer_budget.py" in b.MODULES
