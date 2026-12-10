# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""D1 (the author, 2026-11-28): the newborn-screening model for MSUD and the wider inborn errors, built as asked and honestly: MSUD shows about $0 for a panel, the wider group is shown with its gaps named.

What is held here, apart from the model's own arithmetic (recomputed below from the papers' raw numbers, not from the module's functions):

  - the typed counts recompute the papers' printed figures: Chen's Table 3 (sensitivity, specificity, predictive value, and the Wilson intervals Chen prints), Martens's saving, the sum of its work-up, Bessey's incremental QALYs
    at the paper's own 1.5% from a rebuild out of Table 2 (the check that licenses the rebuild at 3%);
  - the registry copies: the US confirmation bundle is read from the pediatric registry's row, whose own text names the figure; the incidence counts are the ones the row cites;
  - the arms behave as designed: A2 is A0 for MSUD, classic MSUD gains nothing from a panel whatever its sensitivity, a panel after onset loses classic MSUD, the Xle/Phe ratio saves false positives and nothing else;
  - THE ANSWER: for MSUD no break-even price is above zero if MSUD alone carries the panel, at any threshold, and the most it could ever add is cents per birth;
  - the wider group is carried at the break-even price each possible gain would justify, with the smallest gain for a price above zero computed from the formula;
  - every value is flagged and cited (the project's rule of 2026-11-28), every value no paper gives is NEEDED with no number, and each is a named gap;
  - the page and the CSV carry the same figures, and the tool writes two files and nothing else.

No genome is read."""
from __future__ import annotations

import json
import math
from pathlib import Path

import pytest

from econ.lifetime import mortality, survival
from econ.parameters import currency
from econ.program import newborn_iem as nm
from report.newborn_iem_page import render_newborn_iem_page
from tools.release import build_newborn_iem_model as tool

ROOT = Path(__file__).resolve().parents[2]
LAMBDAS = {"base": 118_891.36, "50000": 50_000.0, "100000": 100_000.0, "120000": 120_000.0, "150000": 150_000.0}


# ── the papers' printed numbers, recomputed from the typed counts ───────────────────────────────────────────────
def test_chens_printed_performance_is_recomputed_from_the_typed_counts():
    c = nm.chen_recomputed()
    assert round(c["msms_sensitivity"] * 100, 2) == 91.30 and round(c["msms_specificity"] * 100, 2) == 98.72 and round(c["msms_ppv"] * 100, 2) == 5.29
    assert round(c["panel_sensitivity"] * 100, 2) == 73.91 and round(c["panel_specificity"] * 100, 2) == 99.98 and round(c["panel_ppv"] * 100, 2) == 70.83


def test_the_wilson_interval_reproduces_the_intervals_chen_prints():
    assert [round(x * 100, 2) for x in nm.wilson_interval(17, 23)] == [53.53, 87.45]
    assert [round(x * 100, 2) for x in nm.wilson_interval(21, 23)] == [73.20, 97.58]


def test_chens_groups_add_up_the_way_the_paper_says_they_do():
    tp_m, fn_m = nm.val("group_msms_tp_fn")
    tp_g, fn_g = nm.val("group_panel_tp_fn")
    fp_m, tn_m = nm.val("group_msms_fp_tn")
    fp_g, tn_g = nm.val("group_panel_fp_tn")
    both, m_only, g_only = nm.val("group_joint")
    assert tp_m + fn_m == tp_g + fn_g == nm.val("group_cases") == both + m_only + g_only == 23
    assert tp_m + fn_m + fp_m + tn_m == tp_g + fn_g + fp_g + tn_g == nm.val("group_conclusive") == 29_454
    assert tp_m == both + m_only and tp_g == both + g_only, "MS/MS found the cases both found and those only it found; the panel those both found and those only it found"
    assert (fn_m, fn_g) == (g_only, m_only)
    lost, recruited = nm.val("qc_fail")
    assert (lost, recruited) == (388, 29_989) and round(lost / recruited * 100, 1) == 1.3


def test_martens_saving_is_recomputed_from_the_counts_and_the_work_up_components():
    m = nm.martens_recomputed()
    assert m["avoided_per_year"] == pytest.approx(5.2) and m["workup_eur"] == 2180.0 == 150 + 29 + 2001
    assert round(m["cost_reduction_eur"]) == 11_336, "the paper prints EUR 11,336 a year"
    assert nm.fp_per_n("old") == pytest.approx(17 / (2.5 * 170_000) * 100_000) == pytest.approx(4.0) and round(nm.fp_per_n("new"), 2) == 0.94


def test_the_conversion_is_the_engines_own_and_is_flagged_as_a_transfer():
    fp = currency.to_usd(2180.0, "EUR", 2024, country="NLD")
    assert nm.val("c_fp") == pytest.approx(fp.value) and fp.is_transfer and fp.lower_bound
    flag = next(i for i in nm.inputs() if i.key == "c_fp").flag
    assert "a transfer, not a US price" in flag and "lower bound" in flag.lower() and "2024 is assumed" in flag
    assert nm.val("c_redraw") == pytest.approx(currency.to_usd(179.0, "EUR", 2024, country="NLD").value)


# ── the registry's copies ─────────────────────────────────────────────────────────────────────────────────────
def _registry_row() -> dict:
    return next(r for r in json.loads((ROOT / "data" / "pediatric_registry" / "registry.json").read_text(encoding="utf-8"))["conditions"] if r["id"] == "ped107")


def test_the_us_confirmation_bundle_is_the_registrys_one_copy_and_its_text_names_it():
    param = next(p for p in _registry_row()["calculation"]["parameters"] if p["name"].startswith("confirmation cost per detected child"))
    assert nm.val("c_confirm") == param["range"][1] == 564.63 and "564.63" in param["basis"] and "CY2026" in param["basis"]


def test_the_incidence_counts_are_the_ones_the_registry_row_cites():
    param = next(p for p in _registry_row()["calculation"]["parameters"] if p["name"] == "eligible children per 100,000 births")
    assert f"{nm.val('msud_cases_counted')} MSUD per {nm.val('msud_births_counted'):,} US births" in param["basis"]
    assert f"{nm.val('msud_classic_cases')}/{nm.val('msud_classic_cases') + nm.val('msud_variant_cases')} classic" in param["basis"]
    assert "32915168" in param["sources"] and "38957900" in param["sources"]
    inc = nm.val("msud_cases_counted") / nm.val("msud_births_counted") * 100_000
    assert round(inc, 3) == 0.545 and round(inc * 22 / 33, 2) == 0.36, "the registry's 0.545 and 0.36 per 100,000"


def test_the_willingness_to_pay_and_the_rate_are_the_registrys():
    assert nm.val("wtp") == 118_891.36 and nm.val("discount_rate") == 0.03 and nm.THRESHOLDS == (50_000.0, 100_000.0, 120_000.0, 150_000.0)


# ── the rebuilt outcomes ──────────────────────────────────────────────────────────────────────────────────────
def _life_expectancy(rate: float) -> float:
    total = 0.0
    for sex in ("Male", "Female"):
        c = survival.survival_curve(0, sex)
        total += survival.life_years(c, rate, terminal_ex=mortality.published_ex(sex)[c.terminal_age])
    return total / 2


def test_undiscounted_life_expectancy_is_the_published_one_and_the_discounted_ones_are_below_it():
    assert nm.life_expectancy(0.0) == pytest.approx((75.79 + 81.06) / 2, abs=0.01)
    assert nm.life_expectancy(0.03) == pytest.approx(29.8848, abs=1e-3) and nm.life_expectancy(0.015) == pytest.approx(45.488, abs=1e-3)


def test_the_per_case_outcomes_are_table_2_by_hand():
    u = (1.0, 0.721, 0.503, 0.075)
    classic_early = 0.40 * u[0] + 0.40 * u[1] + 0.175 * u[2] + 0.025 * u[3]
    classic_late = 0.10 * u[0] + 0.50 * u[1] + 0.30 * u[2] + 0.10 * u[3]
    variant_late = 0.35 * u[0] + 0.55 * u[1] + 0.10 * u[2]
    assert (classic_early, classic_late) == (pytest.approx(0.7783), pytest.approx(0.6189)) and variant_late == pytest.approx(0.79685)
    L = _life_expectancy(0.03)
    assert nm.case_qalys("classic", "early") == pytest.approx(L * (1 - 0.08) * classic_early)
    assert nm.case_qalys("classic", "late") == pytest.approx(L * (1 - 0.26) * classic_late)
    assert nm.case_qalys("variant", "early") == pytest.approx(L * 1.0) and nm.case_qalys("variant", "late") == pytest.approx(L * variant_late)
    assert nm.gain("classic") == pytest.approx(7.7118, abs=1e-3) and nm.gain("variant") == pytest.approx(6.0711, abs=1e-3)


def test_the_rebuilt_increment_is_consistent_with_the_papers_and_its_levels_are_reported_as_not_reproduced():
    c = nm.bessey_check()
    assert c["rate"] == 0.015 and c["printed_incremental"] == 10.56 == pytest.approx(24.73 - 14.17)
    assert c["rebuilt_incremental"] == pytest.approx(10.906, abs=2e-3) and abs(c["relative_difference"]) < 0.05
    # the levels are NOT reproduced: 1.5 and 1.8 times the paper's, with different ratios; pinned so that the page and the document keep saying so
    assert c["rebuilt_screened"] == pytest.approx(36.877, abs=5e-3) and c["rebuilt_unscreened"] == pytest.approx(25.971, abs=5e-3)
    assert (c["printed_screened"], c["printed_unscreened"]) == (24.73, 14.17)
    assert c["level_ratio_screened"] == pytest.approx(1.49, abs=0.01) and c["level_ratio_unscreened"] == pytest.approx(1.83, abs=0.01)
    assert "not reproduced" in c["note"] and "not a reproduction" in c["note"]


# ── the arms ──────────────────────────────────────────────────────────────────────────────────────────────────
def _arm(arm: str, s_g: float, in_time: bool = True) -> dict:
    return nm.msud_arm(arm, s_g, in_time)


def test_a0_is_the_baseline_and_a2_is_a0_for_msud_by_construction():
    for s in (0.0, 17 / 23, 1.0):
        a0, a2 = _arm("A0", s), _arm("A2", s)
        assert (a0["delta_early"], a0["delta_qalys"], a0["delta_cost"]) == (0.0, 0.0, 0.0)
        assert (a2["early_classic"], a2["early_variant"], a2["false_positives"], a2["delta_qalys"], a2["delta_cost"]) == (a0["early_classic"], a0["early_variant"], a0["false_positives"], 0.0, 0.0)


def test_classic_msud_gains_nothing_from_a_panel_whatever_its_sensitivity():
    base = _arm("A0", 0.0)["early_classic"]
    for s in (0.0, 17 / 23, 1.0):
        assert _arm("A1", s)["early_classic"] == pytest.approx(base) and _arm("A1", s, in_time=False)["early_classic"] == pytest.approx(base)


def test_a1_never_finds_fewer_than_a0_and_finds_more_only_among_the_variant_cases_ms_ms_misses():
    n_v = 100_000 * (64 / 11_750_876) * 11 / 33
    for s in (0.0, 17 / 23, 1.0):
        a1 = _arm("A1", s)
        assert a1["delta_early"] == pytest.approx(n_v * (2 / 11) * s) and a1["delta_early"] >= 0.0
        assert a1["delta_qalys"] == pytest.approx(a1["delta_early"] * nm.gain("variant"))


def test_a_panel_alone_loses_classic_msud_when_its_result_comes_after_onset_and_never_gains_over_a1():
    late = _arm("A3", 1.0, in_time=False)
    assert late["early_classic"] == 0.0 and late["delta_qalys"] < 0.0
    for s in (0.0, 17 / 23, 1.0):
        assert _arm("A3", s)["delta_qalys"] <= _arm("A1", s)["delta_qalys"] + 1e-12


def test_the_xle_phe_ratio_saves_false_positives_and_changes_nothing_else():
    a0, a0p = _arm("A0", 0.0), _arm("A0p", 0.0)
    assert (a0p["early_classic"], a0p["early_variant"], a0p["delta_qalys"]) == (a0["early_classic"], a0["early_variant"], 0.0)
    saved = (4.0 - 4 / (2.5 * 170_000) * 100_000) * nm.val("c_fp")
    assert a0p["false_positives"] == pytest.approx(4 / (2.5 * 170_000) * 100_000) and a0p["delta_cost"] == pytest.approx(-saved) and nm.val("c_ratio") == 0.0
    assert a0p["thresholds"]["base"]["nmb"] == pytest.approx(saved), "no panel, so its net benefit is the cost it saves at equal QALYs"


def test_the_cost_effectiveness_ratio_has_a_quadrant_for_every_sign_of_the_pair():
    assert nm.cost_effectiveness(2.0, 100.0) == {"value": 50.0, "quadrant": "north-east", "text": "$50 per QALY gained"}
    assert nm.cost_effectiveness(2.0, -100.0)["quadrant"] == "dominant" and nm.cost_effectiveness(2.0, 0.0)["value"] is None
    sw = nm.cost_effectiveness(-2.0, -100.0)
    assert sw["quadrant"] == "south-west" and sw["value"] == 50.0 and sw["text"] == "saves $50 per QALY lost"
    assert nm.cost_effectiveness(-2.0, 100.0)["quadrant"] == "dominated" and nm.cost_effectiveness(-2.0, 0.0)["quadrant"] == "dominated"
    assert nm.cost_effectiveness(0.0, -5.0)["quadrant"] == "dominant" and nm.cost_effectiveness(0.0, 5.0)["quadrant"] == "dominated" and nm.cost_effectiveness(0.0, 0.0)["quadrant"] == "no change"
    assert all(nm.cost_effectiveness(0.0, c)["value"] is None for c in (-5.0, 0.0, 5.0)), "undefined where there is no QALY difference"


def test_the_icer_of_the_msud_best_case_is_the_formula_by_hand_and_far_above_the_willingness_to_pay():
    n_v = 100_000 * (64 / 11_750_876) * 11 / 33
    g_v = _life_expectancy(0.03) * (1 - (0.35 * 1.0 + 0.55 * 0.721 + 0.10 * 0.503))
    d_early = n_v * (2 / 11)
    cost = d_early * 564.63 + 100_000 * (388 / 29_989) * nm.val("c_redraw")
    icer = _arm("A1", 1.0)["icer"]
    assert icer["quadrant"] == "north-east" and icer["value"] == pytest.approx(cost / (d_early * g_v), rel=1e-9) and icer["value"] > 1_000_000 > 118_891.36


def test_the_xle_phe_ratio_dominates_and_a_panel_alone_is_dominated_in_the_msud_slice():
    assert _arm("A0p", 0.0)["icer"]["quadrant"] == "dominant" and _arm("A0", 0.0)["icer"]["quadrant"] == "no change"
    assert _arm("A3", 17 / 23)["icer"]["quadrant"] == "dominated", "it loses cases and, carrying the panel's redraws alone, costs more"
    assert _arm("A1", 0.0)["icer"]["value"] is None, "no QALY difference, no ratio"


def test_at_the_break_even_price_every_arms_icer_equals_the_willingness_to_pay():
    for arm in [_arm("A1", s) for s in (17 / 23, 1.0)] + [nm.group_arm("A1", g, overlap=ov) for g in (1.0, 5.0, nm.gain("classic")) for ov in ("none", "all")]:
        for name, lam in (("120000", 120_000.0), ("150000", 150_000.0), ("base", 118_891.36)):
            price = arm["thresholds"][name]["price"]
            assert nm.icer_at_price(arm, price)["value"] == pytest.approx(lam, rel=1e-9), (arm["arm"], name)
    group = nm.group_arm("A1", nm.gain("classic"))
    assert nm.icer_at_price(group, 0.0)["value"] == pytest.approx((group["delta_cost"] + group["panel_level_cost"]) / group["delta_qalys"])


# ── THE ANSWER: MSUD is about $0 ──────────────────────────────────────────────────────────────────────────────
def test_the_most_msud_could_ever_add_to_a_panels_price_is_cents_per_birth():
    n_v = 100_000 * (64 / 11_750_876) * 11 / 33
    g_v = _life_expectancy(0.03) * (1 - (0.35 * 1.0 + 0.55 * 0.721 + 0.10 * 0.503))
    for name, lam in LAMBDAS.items():
        best = _arm("A1", 1.0)["thresholds"][name]
        d_early = n_v * (2 / 11)
        assert best["ceiling"] == pytest.approx((lam * d_early * g_v - d_early * 564.63) / 100_000, rel=1e-6), "the QALYs the extra cases gain, less the confirmation of each"
        assert 0.0 < best["ceiling"] < 0.5, f"{name}: {best['ceiling']}"


def test_if_msud_alone_had_to_carry_the_panel_no_break_even_price_is_above_zero_at_any_threshold():
    for s in (0.0, 17 / 23, 1.0):
        for in_time in (True, False):
            for arm in ("A1", "A2", "A3"):
                for name in LAMBDAS:
                    price = _arm(arm, s, in_time)["thresholds"][name]["price"]
                    assert price < 0.0, f"{arm} at sensitivity {s}, in time {in_time}, {name}: {price}"


def test_chens_one_msud_case_missed_by_the_panel_leaves_the_panel_nothing_to_add():
    a1 = _arm("A1", 0.0)
    assert a1["delta_early"] == 0.0 and a1["delta_qalys"] == 0.0 and a1["thresholds"]["120000"]["ceiling"] == 0.0
    assert nm.wilson_interval(0, 1)[1] == pytest.approx(0.7935, abs=1e-4), "0 of 1 allows nearly anything: the sensitivity is not estimable"


def test_the_threshold_formula_is_lambda_times_qalys_less_cost_over_births_times_one_plus_the_failure_share():
    t = nm.thresholds_for(2.0, 10_000.0, panel_level_cost=3.0)
    q = 388 / 29_989
    assert t["120000"]["nmb"] == 120_000 * 2.0 - 10_000.0 and t["120000"]["ceiling"] == (240_000 - 10_000) / 100_000
    assert t["120000"]["price"] == pytest.approx((240_000 - 10_000 - 100_000 * 3.0) / (100_000 * (1 + q)))
    assert t["base"]["lambda"] == 118_891.36 and set(t) == set(LAMBDAS)


# ── the wider group ───────────────────────────────────────────────────────────────────────────────────────────
def _group_by_hand() -> dict:
    n_g = 100_000 * 23 / 29_454
    n_u = 100_000 - n_g
    f_m, f_g = 376 / 29_431, 7 / 29_431
    return {"n_g": n_g, "n_u": n_u, "f_m": f_m, "f_g": f_g}


def test_the_group_counts_are_chens_scaled_to_a_hundred_thousand_births():
    h = _group_by_hand()
    a0, a1, a3 = nm.group_arm("A0", 0.0), nm.group_arm("A1", 0.0), nm.group_arm("A3", 0.0)
    assert a0["true_positives"] == pytest.approx(h["n_g"] * 21 / 23) and a0["false_positives"] == pytest.approx(h["n_u"] * h["f_m"])
    assert a1["delta_early"] == pytest.approx(h["n_g"] * 2 / 23) and a1["false_positives"] == pytest.approx(h["n_u"] * (h["f_m"] + h["f_g"]))
    assert nm.group_arm("A1", 0.0, overlap="all")["false_positives"] == pytest.approx(h["n_u"] * h["f_m"])
    assert a3["true_positives"] == pytest.approx(h["n_g"] * 17 / 23) and a3["false_positives"] == pytest.approx(h["n_u"] * h["f_g"])
    both_rule, a0_again = nm.group_arm("A2", 0.0), nm.group_arm("A2", 0.0, critical=True)
    assert both_rule["true_positives"] == pytest.approx(h["n_g"] * 15 / 23) and both_rule["false_positives"] == 0.0
    assert (a0_again["true_positives"], a0_again["false_positives"]) == (pytest.approx(a0["true_positives"]), pytest.approx(a0["false_positives"]))


def test_the_smallest_gain_for_a_price_above_zero_is_the_formula_and_the_price_changes_sign_there():
    h = _group_by_hand()
    d_early = h["n_g"] * 2 / 23
    d_fp = h["n_u"] * h["f_g"]
    slice_cost = d_early * 564.63 + d_fp * nm.val("c_fp")
    panel_level = 100_000 * (388 / 29_989) * nm.val("c_redraw")
    for lam_name in ("120000", "150000"):
        lam = LAMBDAS[lam_name]
        g_star = (slice_cost + panel_level) / (lam * d_early)
        assert nm.breakeven_gain("A1", lam) == pytest.approx(g_star)
        assert nm.group_arm("A1", g_star * 0.99)["thresholds"][lam_name]["price"] < 0.0 < nm.group_arm("A1", g_star * 1.01)["thresholds"][lam_name]["price"]
    assert nm.breakeven_gain("A1", 120_000.0, overlap="all") < nm.breakeven_gain("A1", 120_000.0, overlap="none"), "complete overlap adds no false positive, so a smaller gain is enough"
    assert nm.breakeven_gain("A0", 120_000.0) is None, "A0 finds nothing extra"


def test_a_panel_that_replaces_or_filters_ms_ms_loses_cases_and_is_worth_less_the_more_a_case_is_worth():
    low, high = nm.group_arm("A3", 1.0)["thresholds"]["120000"]["price"], nm.group_arm("A3", 5.0)["thresholds"]["120000"]["price"]
    assert nm.group_arm("A3", 1.0)["delta_early"] < 0.0 and nm.group_arm("A2", 1.0)["delta_early"] < 0.0 and high < low
    assert nm.group_arm("A1", 5.0)["thresholds"]["120000"]["price"] > nm.group_arm("A1", 1.0)["thresholds"]["120000"]["price"], "an arm that adds cases is worth more the more a case is worth"


def test_the_interval_rows_bracket_the_central_group_result():
    lo, hi = nm.wilson_interval(2, 23)
    for g in (1.0, 5.0):
        low, mid, high = (nm.group_arm("A1", g, overlap="all", panel_only=lo), nm.group_arm("A1", g, overlap="none"), nm.group_arm("A1", g, overlap="none", panel_only=hi))
        assert low["thresholds"]["120000"]["price"] < mid["thresholds"]["120000"]["price"] < high["thresholds"]["120000"]["price"]
        assert low["delta_early"] == pytest.approx(78.0879 * lo, rel=1e-3) and high["delta_early"] == pytest.approx(78.0879 * hi, rel=1e-3)


# ── every value flagged and cited; every gap named ───────────────────────────────────────────────────────────
def test_every_uncertain_value_is_flagged_and_every_sourced_value_is_cited():
    for i in nm.inputs():
        assert i.tier in nm.TIERS, i.key
        if i.tier in ("proxy_published", "assumption", "needed"):
            assert i.flag.strip(), f"{i.key} is uncertain and carries no flag"
        if i.tier in ("published", "derived", "proxy_published"):
            assert i.cite.strip(), f"{i.key} carries a value and no paper"


def test_every_citation_names_the_right_paper_by_author_year_and_pmid():
    known = {"37656460": ("Chen T", "2023"), "33233828": ("Bessey A", "2020"), "39449358": ("Martens RC", "2024"), "38957900": ("Mengler K", "2024"), "32915168": ("Sontag MK", "2020"), "20301495": ("GeneReviews", "")}
    seen = set()
    for i in nm.inputs():
        cite = i.cite.format("x") if "{}" in i.cite else i.cite
        for pmid, (author, year) in known.items():
            if f"PMID {pmid}" in cite:
                seen.add(pmid)
                assert author in cite and year in cite, f"{i.key}: {cite}"
        for other in ("PMID 2", "PMID 3", "PMID 1"):
            if other in cite:
                assert any(f"PMID {p}" in cite for p in known), f"{i.key} cites a paper this test does not know: {cite}"
    assert seen == set(known) - {"20301495"} | {"20301495"}, seen


def test_every_value_no_paper_gives_is_needed_with_no_number_and_is_a_named_gap():
    needed = [i for i in nm.inputs() if i.tier == "needed"]
    gap_keys = {g["key"] for g in nm.gaps()}
    scenario_only = {"panel_turnaround"}                       # NEEDED, and the model carries scenarios, not a measured value
    assert {i.key for i in needed} - scenario_only <= gap_keys and {i.key for i in needed} >= {"c_panel", "c_phasing", "case_costs", "fp_disutility", "group_outcomes", "panel_sens_msud", "group_fp_overlap"}
    for i in needed:
        assert i.value is None or i.key in scenario_only, f"{i.key} is NEEDED and carries a number"
    for g in nm.gaps():
        assert g["from"] and g["effect"] and g["gap"]


def test_the_costs_used_for_the_wider_group_are_flagged_as_msuds_standing_in_for_its_other_analytes():
    for key in ("c_fp", "c_confirm"):
        flag = next(i for i in nm.inputs() if i.key == key).flag
        assert "wider group" in flag and "MSUD" in flag and "not priced in any paper in hand" in flag, key
    headline = dict(nm.page_text(nm.run())["headline"])["Filtering or replacing MS/MS trades false positives for cases"]
    assert "priced at MSUD's Dutch work-up for every analyte" in headline and "illustration, not an estimate" in headline
    assert "a work-up cost for the group's other analytes" in next(g for g in nm.gaps() if g["key"] == "fp_us")["gap"]


def test_the_false_positive_overlap_flag_says_what_the_flowchart_implies_and_what_is_only_an_outer_bound():
    """Chen's flowchart (p. 4): 797 followed up = 343 positive on both screens + 454 on the panel alone; Table 2: 343 cases detected by both, 59 only by the panel; the unaffected 395 = 361 + 21 + 7 + 6."""
    assert 343 + 454 == 797 and 454 - 59 == 395 == 361 + 21 + 7 + 6 and 343 - 343 == 0
    flag = next(i for i in nm.inputs() if i.key == "group_fp_overlap").flag
    for needle in ("flowchart (p. 4) implies none", "343", "454", "395", "16 infants were lost to follow-up", "146 MS/MS", "OUTER bound the flowchart does not support"):
        assert needle in flag, needle
    gap = next(g for g in nm.gaps() if g["key"] == "group_fp_overlap")
    assert "implies none" in gap["effect"] and "outer bound the flowchart does not support" in gap["effect"]
    headline = dict(nm.page_text(nm.run())["headline"])["The wider group is where a positive price could come from"]
    assert "outer bound where the two tests' false positives overlap completely, which Chen's flowchart does not support" in headline


def test_the_variant_row_and_the_redraw_and_denominator_flags_carry_the_clauses_an_independent_check_asked_for():
    variant = next(i for i in nm.inputs() if i.key == "msms_missed_variant").flag
    assert "panel-favoring transfer" in variant and "by construction not detectable by MS/MS" in variant and "'other' category has no printed outcome" in variant
    redraw = next(i for i in nm.inputs() if i.key == "c_redraw").flag
    assert "components sum to EUR 273, one euro above its printed total" in redraw and 26 + 3 + 94 + 150 == 273
    assert "6.76 per 100,000" in next(i for i in nm.inputs() if i.key == "group_conclusive").flag and round(100_000 * 2 / 29_601, 2) == 6.76


def test_the_csv_leaves_the_break_even_price_blank_for_an_arm_with_no_panel_and_keeps_its_ceiling():
    import csv
    import io
    rows = list(csv.reader(io.StringIO(nm.csv_text(nm.run()))))
    head = rows[0]
    price_cols = [head.index(c) for c in head if c.startswith("price_alone_")]
    ceiling = head.index("ceiling_per_birth_base_usd")
    for r in rows[1:]:
        if r[0] != "msud":
            continue
        if r[4] in ("A0", "A0p"):
            assert all(r[i] == "" for i in price_cols), r[:5]
        else:
            assert all(r[i] != "" for i in price_cols), r[:5]
    a0p = next(r for r in rows[1:] if r[0] == "msud" and r[4] == "A0p")
    assert float(a0p[ceiling]) == pytest.approx(7_582.64 / 100_000, rel=1e-4), "the saving per birth stays in the ceiling column"


def test_the_wilson_docstring_prints_the_interval_the_function_returns():
    low, high = nm.wilson_interval(2, 23)
    assert (round(low * 100, 1), round(high * 100, 1)) == (2.4, 26.8) and "2 of 23 gives 2.4% to 26.8%" in nm.wilson_interval.__doc__


def test_the_cost_gap_does_not_name_another_branchs_output_as_if_it_were_there():
    effect = next(g for g in nm.gaps() if g["key"] == "case_costs")["effect"]
    assert effect.count("Where carrier-couple rows print") == 1 and "Lane B" not in effect and "family-planning rows that print" not in effect


def test_the_models_own_prices_are_not_in_the_cost_of_any_arm():
    assert nm.val("c_panel") is None and nm.val("c_phasing") is None and nm.val("case_costs") is None and nm.val("fp_disutility") is None
    best = _arm("A1", 1.0)
    n_v = 100_000 * (64 / 11_750_876) * 11 / 33
    assert best["delta_cost"] == pytest.approx(n_v * (2 / 11) * 564.63), "the slice's cost is the confirmation of the extra case found and nothing else: no panel price, no phasing"


# ── the page, the CSV and the tool ────────────────────────────────────────────────────────────────────────────
@pytest.fixture(scope="module")
def page() -> str:
    return render_newborn_iem_page()


def _plain(html: str) -> str:
    import re
    return re.sub(r"\s+", " ", re.sub(r"<style.*?</style>", " ", re.sub(r"<[^>]+>", " ", html), flags=re.S)).replace("&#x27;", "'").replace("&amp;", "&")


def test_the_page_carries_the_label_every_headline_every_flag_and_every_gap(page):
    text = _plain(page)
    r = nm.run()
    assert nm.LABEL in text
    for heading, sentence in nm.page_text(r)["headline"]:
        assert f"{heading}. {sentence}" in text, heading
    for i in nm.inputs():
        if i.flag:
            assert i.flag in text, i.key
    for g in nm.gaps():
        assert g["gap"] in text and g["effect"] in text
    assert text.count("NEEDED") >= len([i for i in nm.inputs() if i.tier == "needed"])
    import re
    assert not re.search(r"\bnan\b|\binf\b|\bNone\b", text), "a number that failed to compute reached the page"


def test_the_page_says_the_increment_is_consistent_and_the_levels_are_not_reproduced(page):
    text = _plain(page)
    assert "consistency check, not a reproduction" in text and "NOT reproduced" in text and "weakens the wider group's row" in text
    assert text.count("per QALY gained") >= 2 and "cost-saving at equal QALYs: dominant" in text and "Cost-effectiveness against A0" in text


def test_the_page_shows_the_citations_in_small_type_and_the_papers_in_full(page):
    assert page.count('<small class="cite">') >= 25
    for pmid in ("37656460", "33233828", "39449358", "38957900", "32915168"):
        assert f"PMID {pmid}" in page
    assert "doi:10.1001/jamanetworkopen.2023.31162" in page and "doi:10.3390/ijns10040070" in page


def test_the_pages_figure_cells_are_the_csvs_rows(page):
    import re
    r = nm.run()
    cells = {(k, c): t for k, c, t in re.findall(r'data-key="([^"]+)" data-col="([^"]+)">(.*?)</td>', page)}
    a = next(x for x in r["msud"][4]["arms"] if x["arm"] == "A1")
    assert cells[("msud.A1.2", "delta_qalys")] == f"{a['delta_qalys']:,.3f}" and cells[("msud.A1.2", "price_120000")] == nm.per_birth(a["thresholds"]["120000"]["price"])
    g = r["group"]["arms"]["A1"]["none"]
    assert cells[("group.A1.none", "delta_early")] == f"{g['delta_early']:,.2f}"
    rows = nm.csv_text(r).splitlines()
    assert rows[0].startswith("slice,scenario") and rows[0].endswith("icer_at_zero_price_usd_per_qaly,icer_quadrant") and len(rows) == 1 + len(r["msud"]) * 5 + len(r["group"]["by_gain"]) * (3 + 2 + 2)
    first = rows[1].split(",")
    assert first[0] == '"msud"' and float(first[7]) == 0.0


def test_the_tool_writes_two_files_and_nothing_else(tmp_path):
    page_path, csv_path = tool.write(tmp_path / "out")
    assert sorted(p.name for p in (tmp_path / "out").iterdir()) == sorted([tool.HTML_NAME, tool.CSV_NAME]) and page_path.name == tool.HTML_NAME and csv_path.name == tool.CSV_NAME
    assert "<!DOCTYPE html>" in page_path.read_text(encoding="utf-8") and csv_path.read_text(encoding="utf-8").count("\n") > 50


def test_no_genome_and_no_person_reaches_the_model_or_the_page(page):
    src = (ROOT / "econ" / "program" / "newborn_iem.py").read_text(encoding="utf-8") + (ROOT / "report" / "newborn_iem_page.py").read_text(encoding="utf-8")
    for word in ("dna_filepath", "tier1_results", "ancestry", "genotype_of", "rsid"):
        assert word not in src, word
    assert math.isfinite(nm.val("wtp")) and "not a finding about any person" in page
