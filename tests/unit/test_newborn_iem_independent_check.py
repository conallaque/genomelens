# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""E45: tests of the independent oracle for the newborn MSUD/IEM model, and the checker that runs a model against it.

The oracle (`tests/unit/_newborn_iem_oracle.py`) was written from the printed numbers of Chen 2023 and Bessey 2020
without reading the model it checks, and imports nothing from the engine. These tests do two jobs.

1. They check the oracle against the papers' own arithmetic, so that its constants are known to be transcribed right:
   every percentage Chen prints in Table 3 follows from the counts beside it, the printed intervals are Wilson score
   intervals, the flowchart's counts add up, and Bessey's per-baby QALY gain follows from its Table 1 inputs.
2. They pin what the printed numbers fix and what they leave open, for the three things a newborn model needs:
   the referral rules (sensitivity and false positives), the per-case outcomes at the engine's 3% discount rate, and the
   threshold price of the panel. A set of known-bad claims, each a small mutation of the oracle's own claims, must be
   flagged on the key that carries the mistake.

To run a model against it, once its branch exists: write the model's declared outputs as a claims JSON (the schema is
`python tests/unit/_newborn_iem_oracle.py --schema`, and `--reference` prints the oracle's own claims for comparison),
then run `python tests/unit/_newborn_iem_oracle.py claims.json`, or
`NEWBORN_IEM_CLAIMS=claims.json pytest tests/unit/test_newborn_iem_independent_check.py -k claims_file`.
"""
from __future__ import annotations

import ast
import copy
import json
import os
import subprocess
import sys
from pathlib import Path

import pytest

from tests.unit import _newborn_iem_oracle as oracle

ORACLE_PATH = Path(oracle.__file__)
ALL_COLUMNS = [(test, group) for test, groups in oracle.CHEN_TABLE3.items() for group in groups]


# --------------------------------------------------------------------------------------------------------------------
# 1. The oracle's constants against the papers' own arithmetic
# --------------------------------------------------------------------------------------------------------------------

@pytest.mark.parametrize(("test", "group"), ALL_COLUMNS)
def test_table3_counts_reproduce_every_printed_rate(test, group):
    column = oracle.CHEN_TABLE3[test][group]
    _inconclusive, tn, tp, fp, fn = column["counts"]
    got = oracle.rates(tp, fp, tn, fn)
    for name, (printed, _lower, _upper) in column["printed"].items():
        assert abs(100 * got[name] - printed) <= 0.0051, (test, group, name, 100 * got[name], printed)


def test_table3_printed_intervals_are_wilson_score_intervals():
    """The intervals reproduce to within the printed rounding, so the counts beside them are the ones the authors used."""
    lower, upper = oracle.wilson_interval(21, 23)
    assert (round(100 * lower, 2), round(100 * upper, 2)) == (73.20, 97.58)       # MS/MS sensitivity, as printed
    worst = 0.0
    for test, group in ALL_COLUMNS:
        column = oracle.CHEN_TABLE3[test][group]
        _inconclusive, tn, tp, fp, fn = column["counts"]
        numbers = {"sensitivity": (tp, tp + fn), "specificity": (tn, tn + fp), "ppv": (tp, tp + fp), "fnr": (fn, tp + fn)}
        for name, (_point, low, high) in column["printed"].items():
            got_low, got_high = oracle.wilson_interval(*numbers[name])
            worst = max(worst, abs(100 * got_low - low), abs(100 * got_high - high))
    assert worst <= 0.0115, f"the largest gap between a printed interval end and the Wilson end is {worst:.4f} points"


def test_both_tests_are_scored_on_the_same_infants():
    """Each pair of columns sums to one denominator, which is how a joint table of the two tests can be built at all."""
    t3 = oracle.CHEN_TABLE3

    def conclusive(test, group):
        _inconclusive, tn, tp, fp, fn = t3[test][group]["counts"]
        return tn + tp + fp + fn

    assert conclusive("biochemical", "aa_oa_fao") == conclusive("genetic", "aa_oa_fao") == oracle.AA_CONCLUSIVE == 29_454
    inconclusive = t3["biochemical"]["aa_oa_fao"]["counts"][0] + t3["genetic"]["aa_oa_fao"]["counts"][0]
    assert oracle.AA_CONCLUSIVE + inconclusive == oracle.CHEN_ELIGIBLE                      # 29,454 + 146 + 1 = 29,601
    for group in ("g6pd_male", "g6pd_female", "g6pd_all"):
        assert conclusive("biochemical", group) == conclusive("genetic", group), group
    for test in ("biochemical", "genetic"):
        assert (conclusive(test, "g6pd_male") + conclusive(test, "g6pd_female") + oracle.CHEN_G6PD_UNKNOWN_SEX_TRUE_NEGATIVES
                == conclusive(test, "g6pd_all") == 26_366)
    g6pd_inconclusive = t3["biochemical"]["g6pd_all"]["counts"][0]
    assert 26_366 + g6pd_inconclusive + oracle.CHEN_G6PD_NOT_TESTED_BIOCHEMICALLY == oracle.CHEN_ELIGIBLE


def test_table2_rows_and_totals_add_up_and_tie_to_table3():
    groups = oracle.CHEN_TABLE2_GROUPS
    for name, (both, no_biochemical, no_panel, total) in groups.items():
        assert both + no_biochemical + no_panel == total, name
    top = ("g6pd", "ch_and_isolated_htt", "aa_oa_fao")
    assert tuple(sum(groups[g][i] for g in top) for i in range(4)) == oracle.CHEN_TABLE2_TOTALS == (343, 20, 82, 445)
    assert tuple(map(sum, zip(*oracle.CHEN_TABLE2_AA_OA_FAO.values(), strict=True))) == groups["aa_oa_fao"]
    for name, row in oracle.CHEN_TABLE2_AA_OA_FAO.items():
        assert row[0] + row[1] + row[2] == row[3], name
    both, no_biochemical, no_panel, total = groups["aa_oa_fao"]
    ms = oracle.CHEN_TABLE3["biochemical"]["aa_oa_fao"]["counts"]
    panel = oracle.CHEN_TABLE3["genetic"]["aa_oa_fao"]["counts"]
    assert (ms[2], ms[4]) == (both + no_panel, no_biochemical) == (21, 2)               # MS/MS: true positives, false negatives
    assert (panel[2], panel[4]) == (both + no_biochemical, no_panel) == (17, 6)         # panel
    assert total == oracle.AA_CASES == 23
    assert oracle.CHEN_TABLE2_AA_OA_FAO["maple syrup urine disease, type II"] == (0, 0, 1, 1)


def test_the_flowchart_adds_up():
    f = oracle.CHEN_FIGURE
    assert oracle.CHEN_RECRUITED - f["excluded_quality_control"] == f["eligible"] == oracle.CHEN_ELIGIBLE
    assert f["panel_positive"] - f["lost_to_follow_up"] == f["followed_up"] == 797
    assert oracle.CHEN_FIRST_PASS_POSITIVE - oracle.CHEN_CIS_CARRIERS == f["panel_positive"] == 813
    assert f["positive_on_both"] + f["positive_on_panel_only"] == f["followed_up"]
    assert f["unaffected"] + f["affected"] == f["followed_up"]
    assert (f["unaffected_g6pd"] + f["unaffected_ch_htt"] + f["unaffected_aa_oa_fao"]
            + f["unaffected_panel_only_disorders"]) == f["unaffected"]
    assert (f["affected_g6pd"] + f["affected_ch_htt"] + f["affected_aa_oa_fao"]
            + f["affected_panel_only_disorders"]) == f["affected"]
    # the Figure and Table 3 give the same panel counts for AA/OA/FAO: 17 true positives and 7 false positives
    panel = oracle.CHEN_TABLE3["genetic"]["aa_oa_fao"]["counts"]
    assert (f["affected_aa_oa_fao"], f["unaffected_aa_oa_fao"]) == (panel[2], panel[3])
    assert abs(oracle.CHEN_QC_FAILURE_RATE - 0.012938) < 1e-6
    assert abs(oracle.CHEN_CIS_CARRIERS / oracle.CHEN_FAMILIES_PHASED - 0.12727) < 1e-5


# --------------------------------------------------------------------------------------------------------------------
# 2a. The referral rules
# --------------------------------------------------------------------------------------------------------------------

def test_flowchart_implies_no_unaffected_infant_was_positive_on_both_tests():
    """DERIVED. Chen does not print the overlap of the two tests' false-positive sets; its flowchart fixes it at zero."""
    chain = oracle.flowchart_chain()
    assert chain["unaffected_positive_on_both"] == 343 - 343 == 0           # link 1: both-positive count equals affected-by-both
    assert chain["affected_panel_only"] == 10 + 8 + 2 + 39 == 59            # affected infants only the panel found
    assert chain["unaffected_panel_only"] == 454 - 59 == 395                # link 2 ...
    assert chain["unaffected_panel_only"] == chain["figure_unaffected"]     # ... equals the Figure's unaffected count
    joint = oracle.derived_joint()
    assert joint.fp_overlap == 0
    low, high = oracle.overlap_bounds(joint)
    assert (low, high) == (0, 7)                                            # Table 3 alone: any overlap from 0 to 7
    assert low <= joint.fp_overlap <= high


def test_the_joint_table_reproduces_both_columns_of_table3():
    j = oracle.derived_joint()
    assert (j.both, j.ms_only, j.panel_only) == (15, 6, 2)
    cells = {"both": j.fp_overlap, "ms_only": j.ms_fp - j.fp_overlap, "panel_only": j.panel_fp - j.fp_overlap}
    cells["neither"] = j.unaffected - sum(cells.values())
    assert min(cells.values()) >= 0 and sum(cells.values()) == j.unaffected == 29_431
    ms = oracle.CHEN_TABLE3["biochemical"]["aa_oa_fao"]["counts"]
    panel = oracle.CHEN_TABLE3["genetic"]["aa_oa_fao"]["counts"]
    assert cells["panel_only"] + cells["neither"] == ms[1]                  # MS/MS true negatives: 29,055
    assert cells["ms_only"] + cells["neither"] == panel[1]                  # panel true negatives: 29,424
    assert j.both + j.ms_only == ms[2] and j.both + j.panel_only == panel[2]


def test_rule_sensitivities_and_false_positives():
    rules = oracle.referral_rules()
    expected = {                        # sensitivity as cases / 23, false positives (derived), Chen's outer bounds
        "msms": (21, 376, (376, 376)),
        "panel": (17, 7, (7, 7)),
        "either": (23, 383, (376, 383)),
        "both": (15, 0, (0, 7)),
    }
    for name, (cases, fp, bounds) in expected.items():
        rule = rules[name]
        assert rule["sensitivity"] == pytest.approx(cases / 23), name
        assert (rule["tp"], rule["fn"]) == (cases, 23 - cases), name
        assert (rule["fp"], rule["fp_bounds"]) == (fp, bounds), name
        assert rule["fp_per_100k"] == pytest.approx(fp / 29_431 * 100_000), name
    assert rules["msms"]["ppv"] == pytest.approx(21 / 397) and rules["panel"]["ppv"] == pytest.approx(17 / 24)


@pytest.mark.parametrize("overlap", range(0, 8))
def test_rule_algebra_holds_for_any_overlap_of_the_false_positive_sets(overlap):
    """The union and intersection rules obey inclusion-exclusion for cases and non-cases, whatever the overlap is."""
    joint = oracle.AaJoint(both=15, ms_only=6, panel_only=2, ms_fp=376, panel_fp=7, fp_overlap=overlap, unaffected=29_431)
    rules = oracle.referral_rules(joint)
    assert rules["either"]["fp"] == 376 + 7 - overlap and rules["both"]["fp"] == overlap
    assert rules["msms"]["fp"] == 376 and rules["panel"]["fp"] == 7
    for key in ("tp", "fp"):
        assert rules["either"][key] + rules["both"][key] == rules["msms"][key] + rules["panel"][key], key
    assert rules["either"]["fp_bounds"] == (376, 383) and rules["both"]["fp_bounds"] == (0, 7)


def test_no_rule_built_from_the_two_results_keeps_ms_ms_sensitivity_with_fewer_false_positives():
    """The brief's promise, a cut from 376 to 7 false positives with sensitivity kept, does not hold under Chen's counts."""
    rules = oracle.referral_rules()
    keeps_sensitivity = [n for n, r in rules.items() if r["sensitivity"] >= 21 / 23 - 1e-12]
    assert sorted(keeps_sensitivity) == ["either", "msms"]
    for name in keeps_sensitivity:
        assert rules[name]["fp_bounds"][0] >= 376, name          # even at the favorable end of the outer bounds
    cheap = [n for n, r in rules.items() if r["fp_bounds"][1] <= 7]
    assert sorted(cheap) == ["both", "panel"]
    assert max(rules[n]["sensitivity"] for n in cheap) == pytest.approx(17 / 23)    # at most 73.9%
    assert oracle.referral_rules()["either"]["fp"] > oracle.referral_rules()["msms"]["fp"]          # false positives rise


def test_the_msud_case_is_found_by_ms_ms_and_missed_by_the_panel():
    msud = oracle.CHEN_MSUD
    row = oracle.CHEN_TABLE2_AA_OA_FAO["maple syrup urine disease, type II"]
    assert (msud["cases"], msud["found_by_ms"], msud["found_by_panel"]) == (1, 1, 0)
    assert row[2] == msud["found_by_ms"] and row[1] == 0 and row[0] == 0            # undetected by the panel only
    caught = {
        "msms": bool(msud["found_by_ms"]), "panel": bool(msud["found_by_panel"]),
        "either": bool(msud["found_by_ms"] or msud["found_by_panel"]),
        "both": bool(msud["found_by_ms"] and msud["found_by_panel"]),
    }
    assert caught == {"msms": True, "panel": False, "either": True, "both": False}


def test_false_positive_rates_are_per_unaffected_infant():
    """True negatives plus false positives is the denominator, 29,431. The printed MS/MS specificity of 98.72 excludes 29,601
    (the cohort, which gives 98.73) but not 29,454 (all conclusive results, which include the 23 cases and give 98.72 too:
    a difference of 0.08%), so the choice between those two is a matter of definition."""
    for test in ("biochemical", "genetic"):
        _inconclusive, tn, _tp, fp, _fn = oracle.CHEN_TABLE3[test]["aa_oa_fao"]["counts"]
        assert tn + fp == oracle.AA_UNAFFECTED == 29_431
    ms_fp = 376
    by_definition = ms_fp / 29_431
    printed = oracle.CHEN_TABLE3["biochemical"]["aa_oa_fao"]["printed"]["specificity"][0]
    assert printed == 98.72
    assert round(100 * (1 - by_definition), 2) == round(100 * (1 - ms_fp / 29_454), 2) == printed
    assert round(100 * (1 - ms_fp / 29_601), 2) == 98.73 != printed
    assert abs(ms_fp / 29_454 - by_definition) / by_definition < 0.001
    assert abs(ms_fp / 29_601 - by_definition) / by_definition < 0.006
    assert oracle.MSMS_REFERRALS_BOUNDS == (397, 543)


def test_incremental_detection_in_the_amino_acid_group_is_two_cases():
    low, high = oracle.poisson_exact_interval(2)
    assert (round(low, 3), round(high, 3)) == (0.242, 7.225)                 # the exact interval for a count of 2
    inc = oracle.aa_incremental_per_100k()
    assert inc["point"] == pytest.approx(2 / 29_601 * 100_000) and round(inc["point"], 2) == 6.76
    assert (round(inc["lower"], 2), round(inc["upper"], 2)) == (0.82, 24.41)
    assert oracle.poisson_exact_interval(0)[0] == 0.0


# --------------------------------------------------------------------------------------------------------------------
# 2b. Bessey's outcomes at the engine's discount rate
# --------------------------------------------------------------------------------------------------------------------

def test_bessey_table2_shares_sum_to_one_and_utilities_fall_with_severity():
    for key, shares in oracle.BESSEY_SHARES.items():
        assert sum(shares) == pytest.approx(1.0), key
    assert list(oracle.BESSEY_UTILITY) == sorted(oracle.BESSEY_UTILITY, reverse=True)
    assert oracle.BESSEY_UTILITY == (1.0, 0.721, 0.503, 0.075)


def test_expected_utilities_and_quality_factors_by_hand():
    # classic, symptomatic: 0.10*1 + 0.50*0.721 + 0.30*0.503 + 0.10*0.075 = 0.6189; screen-detected: 0.7783
    assert oracle.expected_utility("classic", "symptomatic") == pytest.approx(0.6189)
    assert oracle.expected_utility("classic", "screen") == pytest.approx(0.7783)
    assert oracle.expected_utility("intermediate", "symptomatic") == pytest.approx(0.79685)
    assert oracle.expected_utility("intermediate", "screen") == pytest.approx(1.0)
    # first-month survival, 74% and 92% in classic MSUD and 100% in intermediate
    assert oracle.quality_factor("classic", "symptomatic") == pytest.approx(0.74 * 0.6189)
    assert oracle.quality_factor("classic", "screen") == pytest.approx(0.92 * 0.7783)
    assert oracle.delta_quality_factor("classic") == pytest.approx(0.716036 - 0.457986)
    assert oracle.delta_quality_factor("intermediate") == pytest.approx(1.0 - 0.79685)
    assert oracle.delta_quality_factor("classic") > oracle.delta_quality_factor("intermediate") > 0


def test_bessey_per_baby_gain_follows_from_its_table1_inputs():
    """Incidence times sensitivity times the gain per case gives the QALY increment printed in Table 3."""
    base = oracle.per_baby_qaly_gain(oracle.BESSEY_INCIDENCE_SCREEN, oracle.BESSEY_SENSITIVITY,
                                     oracle.BESSEY_DELTA_QALY_CASE_TABLE1)
    uk = oracle.per_baby_qaly_gain(oracle.BESSEY_UK_INCIDENCE_2014_2018, oracle.BESSEY_SENSITIVITY,
                                   oracle.BESSEY_DELTA_QALY_CASE_TABLE1)
    assert round(base, 6) == oracle.BESSEY_PER_BABY_QALY["base"] == 0.000069
    assert round(uk, 6) == oracle.BESSEY_PER_BABY_QALY["uk_incidence"] == 0.000047
    package = oracle.BESSEY_PACKAGE_POUNDS_PER_BABY * oracle.BESSEY_BABIES_PER_YEAR
    assert package == pytest.approx(oracle.BESSEY_PACKAGE_POUNDS_PER_YEAR)


def test_the_life_table_rebuilds_the_published_life_expectancy():
    if not oracle.SSA_CSV.exists():
        pytest.skip("the vendored life table is not in this checkout")
    for sex in ("male", "female"):
        for age in (0, 65):
            got, published = oracle.reconstructed_life_expectancy(sex, age), oracle.published_life_expectancy(sex, age)
            assert abs(got - published) < 0.01, (sex, age, got, published)


def test_discounting_obeys_its_closed_forms():
    if not oracle.SSA_CSV.exists():
        pytest.skip("the vendored life table is not in this checkout")
    for sex in ("male", "female"):
        assert oracle.discounted_life_years(0.0, sex=sex) == pytest.approx(oracle.reconstructed_life_expectancy(sex))
        for rate in (0.015, 0.03):
            start, mid, end = (oracle.discounted_life_years(rate, sex=sex, timing=t) for t in ("start", "mid", "end"))
            assert start == pytest.approx((1 + rate) * end) and start == pytest.approx((1 + rate) ** 0.5 * mid)
    rates = [oracle.discounted_life_years(r) for r in (0.0, 0.015, 0.03, 0.05)]
    assert rates == sorted(rates, reverse=True)
    assert oracle.discounted_life_years(0.03, horizon_years=40) < oracle.discounted_life_years(0.03)
    assert oracle.discounted_life_years(0.03, infancy="after_first_year") >= oracle.discounted_life_years(0.03)
    assert 29.5 < oracle.discounted_life_years(0.03) < 30.3                  # both sexes, mid-year, to the end of the table


def test_per_case_gain_at_three_percent_is_a_band_the_printed_numbers_do_not_narrow():
    """Pinned from the oracle's own run, with the hand check 29.88 * 0.25805 = 7.71 for the middle convention."""
    if not oracle.SSA_CSV.exists():
        pytest.skip("the vendored life table is not in this checkout")
    classic = oracle.delta_q_band("classic", 0.03)
    intermediate = oracle.delta_q_band("intermediate", 0.03)
    assert classic == pytest.approx((5.875, 7.961), abs=0.01)
    assert intermediate == pytest.approx((4.625, 6.267), abs=0.01)
    assert oracle.delta_q_case("classic", 0.03, sex="both", timing="mid", horizon_years=None) == pytest.approx(7.71, abs=0.01)
    # declaring the conventions narrows the band to one value; declaring a lifetime horizon cuts the width by four fifths
    declared = {"sex": "both", "timing": "mid", "horizon_years": None, "infancy": "birth"}
    assert oracle.delta_q_band("classic", 0.03, declared)[0] == oracle.delta_q_band("classic", 0.03, declared)[1]
    lifetime = oracle.delta_q_band("classic", 0.03, {"horizon_years": None})
    assert (lifetime[1] - lifetime[0]) < 0.25 * (classic[1] - classic[0])
    # 3% gives less than 1.5% gives less than no discounting, for every convention
    for c in oracle._conventions(None):
        assert (oracle.delta_q_case("classic", 0.03, **c) < oracle.delta_q_case("classic", 0.015, **c)
                < oracle.delta_q_case("classic", 0.0, **c))


def test_bessey_table1_levels_are_out_of_reach_but_its_increment_is_consistent():
    """Compare increments, never levels. Table 2 and the first-month mortality cannot make Table 1's lifetime QALY levels
    for any mix of classic and intermediate MSUD, so those levels carry a classic/intermediate/other split and costs the
    paper does not print (its supplementary tables); the printed increment of 10.56 sits inside the band they span at 1.5%."""
    if not oracle.SSA_CSV.exists():
        pytest.skip("the vendored life table is not in this checkout")
    lifetime = oracle._conventions({"horizon_years": None})
    shortest = min(oracle.discounted_life_years(oracle.BESSEY_DISCOUNT, **c) for c in lifetime)
    # no screening: Table 1 prints 14.17 with a credibility interval to 15.6; screening: 24.73, to 26.2
    for phenotype_level, printed_upper in (("symptomatic", 15.6), ("screen", 26.2)):
        worst_case = shortest * min(oracle.quality_factor(p, phenotype_level) for p in ("classic", "intermediate"))
        assert worst_case > printed_upper, (phenotype_level, worst_case)
    low, high = oracle.delta_q_band("classic", oracle.BESSEY_DISCOUNT)
    assert low <= oracle.BESSEY_DELTA_QALY_CASE_TABLE1 <= high


# --------------------------------------------------------------------------------------------------------------------
# 2c. The threshold panel price
# --------------------------------------------------------------------------------------------------------------------

def _tb(**over):
    base = {"lam": oracle.WTP_ENGINE, "d_qaly": 40.0, "d_cost_other": 120_000.0, "n": 100_000.0,
            "q_fail": oracle.CHEN_QC_FAILURE_RATE}
    return base | over


@pytest.mark.parametrize("lam", oracle.WTP_NAMED)
@pytest.mark.parametrize("q_fail", [0.0, oracle.CHEN_QC_FAILURE_RATE])
@pytest.mark.parametrize(("repeat_share", "redraw_other"), [(1.0, 0.0), (0.0, 25.0), (1.0, 25.0)])
def test_net_benefit_is_zero_at_the_threshold_price(lam, q_fail, repeat_share, redraw_other):
    for d_qaly, d_cost in ((40.0, 120_000.0), (0.0, 4_000.0), (12.5, -80_000.0)):
        kw = _tb(lam=lam, q_fail=q_fail, repeat_share=repeat_share, redraw_other=redraw_other, d_qaly=d_qaly,
                 d_cost_other=d_cost)
        price = oracle.threshold_price(**kw)
        assert abs(oracle.nmb_of_panel(price, **kw)) < 1e-6 * (abs(lam * d_qaly) + abs(d_cost) + 1.0)
        assert oracle.nmb_of_panel(price - 1.0, **kw) > 0 > oracle.nmb_of_panel(price + 1.0, **kw)    # pays up to it


def test_threshold_price_moves_the_right_way():
    base = oracle.threshold_price(**_tb())
    assert oracle.threshold_price(**_tb(lam=150_000.0)) > base
    assert oracle.threshold_price(**_tb(d_qaly=50.0)) > base
    assert oracle.threshold_price(**_tb(d_cost_other=200_000.0)) < base
    assert oracle.threshold_price(**_tb(q_fail=0.05)) < base
    assert oracle.threshold_price(**_tb(d_qaly=0.0, d_cost_other=0.0)) == 0.0
    scaled = oracle.threshold_price(**_tb(d_qaly=400.0, d_cost_other=1_200_000.0, n=1_000_000.0))
    assert scaled == pytest.approx(base)                           # totals and the cohort scale together: a price per infant


def test_the_two_redraw_conventions_agree():
    """A failed sample is redrawn and run again: the panel price is paid (1 + q) times per infant. A model that writes the
    cost as price + q * (redraw cost) and a threshold that divides by (1 + q) agree when the redraw costs the price."""
    q, price = oracle.CHEN_QC_FAILURE_RATE, 150.0
    kw = _tb()
    as_division = oracle.nmb_of_panel(price, **kw, repeat_share=1.0, redraw_other=0.0)
    as_cost_line = oracle.nmb_of_panel(price, **kw, repeat_share=0.0, redraw_other=price)
    assert as_division == pytest.approx(as_cost_line)
    # a second failure compounds: 1/(1 - q) runs per infant instead of 1 + q, a difference of q**2
    assert abs(1 / (1 - q) - (1 + q)) == pytest.approx(q * q / (1 - q))
    assert q * q / (1 - q) < 2e-4


@pytest.mark.parametrize("lam", oracle.WTP_NAMED)
@pytest.mark.parametrize("q_fail", [0.0, oracle.CHEN_QC_FAILURE_RATE])
def test_a_panel_that_finds_no_msud_case_beyond_ms_ms_has_no_positive_threshold_price(lam, q_fail):
    """Chen's one MSUD case was found by MS/MS and missed by the panel, so the panel-only share is 0 and the QALY term is
    0. With other costs at or above zero the price is at most $0, at every threshold and with or without redraws."""
    for d_cost in (0.0, 500.0, 40_000.0):
        assert oracle.threshold_price(lam=lam, d_qaly=0.0, d_cost_other=d_cost, n=100_000, q_fail=q_fail) <= 0.0


def test_a_proxy_share_for_msud_still_supports_under_a_dollar_per_infant():
    """Even if the group's panel-only share (2 of 23) were carried to MSUD, on Bessey's incidence and the largest per-case
    gain of classic MSUD, the QALY term supports less than $1 per infant at every threshold the brief and papers name."""
    if not oracle.SSA_CSV.exists():
        pytest.skip("the vendored life table is not in this checkout")
    share = 2 / 23
    top_gain = oracle.delta_q_band("classic", 0.03)[1]
    for lam in oracle.WTP_NAMED:
        ceiling = oracle.qaly_term_price_ceiling(lam=lam, incremental_per_infant=oracle.BESSEY_INCIDENCE_SCREEN / 100_000 * share,
                                                 qaly_per_case=top_gain)
        assert 0 < ceiling < 1.0, (lam, ceiling)


def test_the_amino_acid_slice_is_capped_by_chens_two_cases():
    """No lifetime cost offsets: none is printed at 3%. The QALY term of the slice is the 2 incremental cases per 29,601
    infants times the QALYs each can gain, which a whole discounted life caps."""
    if not oracle.SSA_CSV.exists():
        pytest.skip("the vendored life table is not in this checkout")
    inc = oracle.aa_incremental_per_100k()
    per_infant = inc["point"] / 100_000
    longest = oracle.life_years_max(0.03)
    assert 30.5 < longest < 31.2
    engine = oracle.WTP_ENGINE
    per_qaly = oracle.qaly_term_price_ceiling(lam=engine, incremental_per_infant=per_infant, qaly_per_case=1.0)
    assert per_qaly == pytest.approx(7.93, abs=0.01)                # dollars per infant for each QALY of gain per case
    assert oracle.qaly_term_price_ceiling(lam=engine, incremental_per_infant=per_infant, qaly_per_case=longest) < 250
    assert oracle.qaly_term_price_ceiling(lam=150_000.0, incremental_per_infant=per_infant, qaly_per_case=longest) < 310
    assert oracle.qaly_term_price_ceiling(lam=engine, incremental_per_infant=inc["upper"] / 100_000, qaly_per_case=longest) < 900
    # a price of $100 per infant would need each incremental case to gain more than classic MSUD's whole early-detection gain
    needed = 100.0 * oracle.panel_runs_per_infant(oracle.CHEN_QC_FAILURE_RATE) / (engine * per_infant)
    assert 12.0 < needed < 13.2 and needed > oracle.delta_q_band("classic", 0.03)[1]


def test_the_engines_willingness_to_pay_is_the_literal_the_oracle_uses():
    try:
        from econ.parameters.params import value
    except ImportError:
        pytest.skip("the engine's parameters are not importable here")
    assert value("wtp_per_qaly") == oracle.WTP_ENGINE


# --------------------------------------------------------------------------------------------------------------------
# 3. Checking a model's claims
# --------------------------------------------------------------------------------------------------------------------

def _set(claims, path, value):
    node = claims
    for key in path[:-1]:
        node = node[key]
    node[path[-1]] = value


def _reprice(claims, *path, **over):
    block = claims
    for key in path:
        block = block[key]
    block.update(over)
    block["c_star"] = round(oracle.threshold_price(**{k: block[k] for k in (
        "lam", "d_qaly", "d_cost_other", "n", "q_fail", "repeat_share", "redraw_other") if k in block}), 4)


def _verdicts(claims):
    return {f.key: f for f in oracle.compare(claims)}


def test_the_oracles_own_claims_pass_and_cover_every_part():
    if not oracle.SSA_CSV.exists():
        pytest.skip("the vendored life table is not in this checkout")
    found = oracle.compare(oracle.reference_claims())
    assert all(f.passes for f in found), oracle.render(found)
    keys = {f.key for f in found}
    for key in ("rules.msms.sensitivity", "rules.either.false_positives_per_100k", "rules.both.false_positives_per_100k",
                "bessey.classic.delta_q_case", "bessey.intermediate.quality_factor_late", "msud.panel_only_share",
                "msud.threshold.c_star", "iem_slice.incremental_cases_per_100k", "iem_slice.threshold.c_star"):
        assert key in keys, key
    assert _verdicts(oracle.reference_claims())["rules.either.sensitivity"].verdict == oracle.MATCH
    assert "not an absolute sensitivity" in _verdicts(oracle.reference_claims())["rules.either.sensitivity"].detail


def _mut_either_fp_is_ms_ms_only(c):
    _set(c, ("rules", "either", "false_positives_per_100k"), c["rules"]["msms"]["false_positives_per_100k"])


def _mut_brief_promise(c):
    _set(c, ("rules", "either", "false_positives_per_100k"), c["rules"]["panel"]["false_positives_per_100k"])


def _mut_1_5_percent_under_a_3_percent_claim(c):
    gain = oracle.delta_q_case("classic", 0.015, sex="both", timing="mid", horizon_years=None, infancy="birth")
    _set(c, ("bessey", "classic", "delta_q_case"), round(gain, 6))


def _mut_msud_positive_qalys_with_no_share(c):
    _reprice(c, "msud", "threshold", d_qaly=5.0)


def _mut_msud_positive_price_from_a_saved_run(c):
    _reprice(c, "msud", "threshold", d_qaly=0.0, d_cost_other=-50_000.0)


def _mut_msud_lost_qalys_with_false_positive_savings(c):
    _reprice(c, "msud", "threshold", d_qaly=-0.5, d_cost_other=-500_000.0)


def _mut_redraw_runs_omitted(c):
    tb = c["iem_slice"]["threshold"]
    _set(c, ("iem_slice", "threshold", "c_star"), round(oracle.threshold_price(**{**{k: tb[k] for k in (
        "lam", "d_qaly", "d_cost_other", "n")}, "q_fail": 0.0}), 4))


def _mut_more_qalys_than_a_whole_life(c):
    _reprice(c, "iem_slice", "threshold", d_qaly=10 * 100_000 * c["iem_slice"]["incremental_cases_per_100k"] / 100_000 * 31.0)


def _mut_tiered_point_value(c):
    c["rules"]["tiered"] = {"sensitivity": 1.0, "false_positives_per_100k": 23.78}


KNOWN_BAD = [
    # (name, mutation, key that must be flagged, verdict it must get)
    ("either-rule false positives of 376 (the panel adds none)", _mut_either_fp_is_ms_ms_only,
     "rules.either.false_positives_per_100k", oracle.OFF_DERIVED),
    ("the brief's promise: either rule, sensitivity kept, false positives cut to 7", _mut_brief_promise,
     "rules.either.false_positives_per_100k", oracle.VIOLATES_BOUND),
    ("the either rule less sensitive than MS/MS alone", lambda c: _set(c, ("rules", "either", "sensitivity"), 0.8),
     "rules.either.sensitivity", oracle.VIOLATES_BOUND),
    ("a sensitivity above 1", lambda c: _set(c, ("rules", "panel", "sensitivity"), 1.2),
     "rules.panel.sensitivity", oracle.VIOLATES_BOUND),
    ("panel sensitivity taken from MS/MS", lambda c: _set(c, ("rules", "panel", "sensitivity"), 21 / 23),
     "rules.panel.sensitivity", oracle.MISMATCH),
    ("both-positive rule with the panel's 7 false positives", lambda c: _set(
        c, ("rules", "both", "false_positives_per_100k"), c["rules"]["panel"]["false_positives_per_100k"]),
     "rules.both.false_positives_per_100k", oracle.OFF_DERIVED),
    ("false-positive rate over 29,454", lambda c: _set(c, ("rules", "msms", "fp_denominator"), 29_454),
     "rules.msms.fp_denominator", oracle.MISMATCH),
    ("a point value for the tiered rule", _mut_tiered_point_value, "rules.tiered.sensitivity", oracle.UNSUPPORTED),
    ("state shares claimed for 'Other' MSUD, which Table 2 does not print",
     lambda c: _set(c, ("bessey", "other"), {"delta_q_case": 5.0}), "bessey.other", oracle.UNSUPPORTED),
    ("a classic share with no stated basis", lambda c: _set(c, ("bessey", "classic_share"), 0.667),
     "bessey.classic_share", oracle.UNSUPPORTED),
    ("Table 1's lifetime levels used at 3%", lambda c: _set(c, ("bessey", "uses_table1_lifetime_levels"), True),
     "bessey.uses_table1_lifetime_levels", oracle.VIOLATES_BOUND),
    ("a 3% claim carrying the 1.5% gain", _mut_1_5_percent_under_a_3_percent_claim,
     "bessey.classic.delta_q_case", oracle.OUTSIDE_BAND),
    ("deaths ignored in the screen-detected quality factor",
     lambda c: _set(c, ("bessey", "classic", "quality_factor_early"), 0.7783),
     "bessey.classic.quality_factor_early", oracle.MISMATCH),
    ("the engine's rate declared as Bessey's 1.5%", lambda c: _set(c, ("conventions", "discount_rate"), 0.015),
     "conventions.discount_rate", oracle.MISMATCH),
    ("a positive MSUD price with no QALY term and costs at or above zero",
     lambda c: _set(c, ("msud", "threshold", "c_star"), 5.0), "msud.threshold", oracle.VIOLATES_BOUND),
    ("a positive MSUD price with the cost difference left out",
     lambda c: (c["msud"]["threshold"].pop("d_cost_other"), _set(c, ("msud", "threshold", "c_star"), 5.0)),
     "msud.threshold", oracle.VIOLATES_BOUND),
    ("positive MSUD QALYs with a panel-only share of 0", _mut_msud_positive_qalys_with_no_share,
     "msud.threshold", oracle.UNSUPPORTED),
    ("a positive MSUD price resting on a saved run (other costs negative)", _mut_msud_positive_price_from_a_saved_run,
     "msud.threshold", oracle.UNSUPPORTED),
    ("MSUD QALYs lost to a filter, a positive price from false-positive savings",
     _mut_msud_lost_qalys_with_false_positive_savings, "msud.threshold", oracle.UNSUPPORTED),
    ("a threshold price that leaves out the redraw runs", _mut_redraw_runs_omitted,
     "iem_slice.threshold.c_star", oracle.MISMATCH),
    ("more QALYs than every incremental case gaining a whole life", _mut_more_qalys_than_a_whole_life,
     "iem_slice.threshold.d_qaly", oracle.VIOLATES_BOUND),
    ("a willingness to pay that no one named", lambda c: _reprice(c, "iem_slice", "threshold", lam=100_001.0),
     "iem_slice.threshold.lam", oracle.MISMATCH),
    ("incremental cases 12% below Chen's with no transfer stated", lambda c: _set(c, ("iem_slice", "incremental_cases_per_100k"), 5.95),
     "iem_slice.incremental_cases_per_100k", oracle.OFF_DERIVED),
    ("more incremental cases than Chen's interval allows",
     lambda c: _set(c, ("iem_slice", "incremental_cases_per_100k"), 30.0),
     "iem_slice.incremental_cases_per_100k", oracle.VIOLATES_BOUND),
    ("a threshold block without its inputs", lambda c: c["msud"]["threshold"].pop("n"), "msud.threshold", oracle.INCOMPLETE),
]


@pytest.mark.parametrize(("name", "mutate", "key", "verdict"), KNOWN_BAD, ids=[k[0] for k in KNOWN_BAD])
def test_a_known_bad_claim_is_flagged_on_the_key_that_carries_the_mistake(name, mutate, key, verdict):
    if not oracle.SSA_CSV.exists():
        pytest.skip("the vendored life table is not in this checkout")
    claims = copy.deepcopy(oracle.reference_claims())
    assert all(f.passes for f in oracle.compare(claims)), "the unmutated claims must pass"
    mutate(claims)
    found = _verdicts(claims)
    assert key in found, f"{name}: no finding on {key}; got {sorted(found)}"
    assert found[key].verdict == verdict, f"{name}: {found[key]}"
    assert not found[key].passes
    assert found[key].detail, "a finding says why"


def test_a_proxy_share_for_msud_is_reported_as_a_proxy_with_its_ceiling():
    if not oracle.SSA_CSV.exists():
        pytest.skip("the vendored life table is not in this checkout")
    claims = copy.deepcopy(oracle.reference_claims())
    claims["msud"].update({"panel_only_share": 2 / 23, "share_basis": "the group's 2 of 23", "incidence_per_100k": 0.74,
                           "delta_q_case": 7.0})
    found = _verdicts(claims)["msud.panel_only_share"]
    assert found.verdict == oracle.PROXY and found.passes
    assert "the group's 2 of 23" in found.detail and "0 of 1" in found.detail and "supports at most $" in found.detail


def test_a_declared_classic_share_is_a_proxy():
    claims = copy.deepcopy(oracle.reference_claims())
    claims["bessey"].update({"classic_share": 22 / 33, "classic_share_basis": "a registry count, 22 of 33"})
    found = _verdicts(claims)["bessey.classic_share"]
    assert found.verdict == oracle.PROXY and found.passes and "22 of 33" in found.detail


def test_a_declared_assumption_for_the_tiered_rule_is_a_proxy_not_an_error():
    claims = copy.deepcopy(oracle.reference_claims())
    claims["rules"]["tiered"] = {"sensitivity": 0.95, "false_positives_per_100k": 400.0, "basis": "assumption"}
    found = _verdicts(claims)
    assert found["rules.tiered.sensitivity"].verdict == oracle.PROXY
    claims["rules"]["tiered"] = {"sensitivity": 0.5, "false_positives_per_100k": 400.0, "basis": "assumption"}
    assert _verdicts(claims)["rules.tiered.sensitivity"].verdict == oracle.VIOLATES_BOUND      # below the both-positive rule


def test_undeclared_conventions_give_a_band_and_declared_ones_give_a_point():
    if not oracle.SSA_CSV.exists():
        pytest.skip("the vendored life table is not in this checkout")
    claims = copy.deepcopy(oracle.reference_claims())
    for k in ("sex", "timing", "horizon_years", "infancy"):
        claims["conventions"].pop(k)
    _set(claims, ("bessey", "classic", "delta_q_case"), 6.5)                    # inside 5.9 to 8.0, but not a declared value
    assert _verdicts(claims)["bessey.classic.delta_q_case"].verdict == oracle.WITHIN_BAND
    claims["conventions"].update({"sex": "both", "timing": "mid", "horizon_years": None, "infancy": "birth"})
    assert _verdicts(claims)["bessey.classic.delta_q_case"].verdict == oracle.OUTSIDE_BAND     # declared: 6.5 is not 7.71


def test_declared_conventions_tell_a_start_of_year_gain_from_a_mid_year_one():
    """The two timings are 1.5% apart, so the exact check must be tighter than the band's margin."""
    if not oracle.SSA_CSV.exists():
        pytest.skip("the vendored life table is not in this checkout")
    claims = copy.deepcopy(oracle.reference_claims())
    start = oracle.delta_q_case("classic", 0.03, sex="both", timing="start", horizon_years=None, infancy="birth")
    _set(claims, ("bessey", "classic", "delta_q_case"), round(start, 6))
    assert _verdicts(claims)["bessey.classic.delta_q_case"].verdict == oracle.OUTSIDE_BAND
    near = oracle.delta_q_case("classic", 0.03, sex="both", timing="mid", horizon_years=None, infancy="birth") * 1.0002   # the engine's own life years differ by 0.014%
    _set(claims, ("bessey", "classic", "delta_q_case"), round(near, 6))
    assert _verdicts(claims)["bessey.classic.delta_q_case"].verdict == oracle.MATCH


def test_the_oracle_imports_nothing_from_the_engine():
    """An oracle that shared the model's code would agree with it by construction."""
    tree = ast.parse(ORACLE_PATH.read_text(encoding="utf-8"))
    modules = {n.names[0].name.split(".")[0] for n in ast.walk(tree) if isinstance(n, ast.Import)}
    modules |= {n.module.split(".")[0] for n in ast.walk(tree) if isinstance(n, ast.ImportFrom) and n.module}
    assert modules <= set(sys.stdlib_module_names), sorted(modules - set(sys.stdlib_module_names))


def test_claims_file_from_the_model():
    """Runs when `NEWBORN_IEM_CLAIMS` names a claims JSON written from the model's outputs; skipped otherwise."""
    path = os.environ.get("NEWBORN_IEM_CLAIMS")
    if not path:
        pytest.skip("set NEWBORN_IEM_CLAIMS to a claims JSON file (schema: python tests/unit/_newborn_iem_oracle.py --schema)")
    found = oracle.compare(json.loads(Path(path).read_text(encoding="utf-8")))
    assert found, "the claims file holds no key the oracle checks"
    assert all(f.passes for f in found), "\n" + oracle.render(found)


def test_the_command_line_checks_a_claims_file(tmp_path):
    if not oracle.SSA_CSV.exists():
        pytest.skip("the vendored life table is not in this checkout")

    def run(*args):
        return subprocess.run([sys.executable, "-I", str(ORACLE_PATH), *args], capture_output=True, text=True, timeout=120)

    reference = run("--reference")
    assert reference.returncode == 0
    good = tmp_path / "good.json"
    good.write_text(reference.stdout, encoding="utf-8")
    assert run(str(good)).returncode == 0
    bad_claims = json.loads(reference.stdout)
    bad_claims["rules"]["either"]["false_positives_per_100k"] = 23.78
    bad = tmp_path / "bad.json"
    bad.write_text(json.dumps(bad_claims), encoding="utf-8")
    result = run(str(bad))
    assert result.returncode == 1 and "violates_bound" in result.stdout and "need attention" in result.stdout
    assert "threshold" in run("--schema").stdout.lower()
