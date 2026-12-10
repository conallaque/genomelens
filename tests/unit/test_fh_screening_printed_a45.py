# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""A45 (2026-11-28): the printed arithmetic of a US population genomic screening evaluation for familial hypercholesterolemia (`econ/audit/fh_screening_printed.py`).

Spencer et al., J Clin Lipidol 2022;16(5):667-675 (PMID 35961838). The model is not rebuilt (its structure, its Framingham-derived probabilities and its calibration are not printed); what is held here is that the figures the paper PRINTS agree
with each other. The checks were written down before they were run (`lane-a.md`, A45): the totals subtract to the printed increments, each printed ICER lies inside the range the rounding of its printed incremental cost and QALYs
allows, the incremental cost is the test price times the cohort, and the break-even test price those figures imply (not printed) is consistent with the printed scenarios at USD 100. The paper's two misprints are recorded as found. A pass is
a source's numbers agreeing with each other, not a reproduction of its model (D-031). Printed figures only; no genome."""
from __future__ import annotations

import copy

import pytest

from econ.audit import fh_screening_printed as fh

# the numbers as read from the paper's Table 2 and text on 2026-11-28, typed apart from the module
PRINTED_TABLE_2 = {
    20: ("2,449,000,000", "2,616,492", "2,711,663", "2,429,000,000", "2,616,381", "2,711,594", "20,000,000", "111", "69", "181,000"),
    35: ("3,378,000,000", "2,224,944", "2,343,758", "3,358,000,000", "2,224,860", "2,343,704", "20,000,000", "84", "54", "234,000"),
}


def _n(s: str) -> int:
    return int(s.replace(",", ""))


def test_the_module_holds_the_numbers_the_paper_prints():
    for age, row in PRINTED_TABLE_2.items():
        t = fh.TABLE_2[age]
        assert t["test"] == tuple(_n(x) for x in row[0:3]) and t["no_test"] == tuple(_n(x) for x in row[3:6])
        assert t["incremental"] == {"cost": _n(row[6]), "qalys": _n(row[7]), "life_years": _n(row[8]), "icer": _n(row[9])}
    assert fh.TABLE_2[20]["cr95"]["icer"] == (61_000, 242_000) and fh.TABLE_2[35]["cr95"]["icer"] == (79_000, 324_000)
    assert {k: (s["age"], s["icer"]) for k, s in fh.SCENARIOS.items()} == {
        "price_150_age20": (20, 136_000), "price_150_age35": (35, 174_000), "price_100_age20": (20, 91_000), "price_100_age35": (35, 115_000),
        "pcsk9_age20": (20, 171_000), "pcsk9_age35": (35, 192_000), "societal_age20": (20, 113_000), "societal_age35": (35, 169_000)}
    assert fh.PROBABILITY_COST_EFFECTIVE == {20: {50_000: 0.01, 100_000: 0.38, 150_000: 0.81}, 35: {50_000: 0.0, 100_000: 0.14, 150_000: 0.57}}
    assert fh.COHORT == 100_000 and fh.THRESHOLD == 100_000.0 and fh.TEST_PRICE == 200.0


def test_check_0_the_printed_totals_subtract_to_the_printed_increments_exactly():
    got = fh.totals_subtract_to_the_printed_increments()
    assert all(all(v.values()) for v in got.values()) and set(got) == {20, 35}


def test_check_1_each_cohorts_printed_icer_is_inside_the_range_the_rounding_allows():
    got = fh.base_icer_checks()
    assert got[20]["inside"] and got[35]["inside"]
    assert [round(x) for x in got[20]["range"]] == [174888, 185520] and [round(x) for x in got[35]["range"]] == [230769, 245509]
    assert round(got[20]["point"]) == 180180 and round(got[35]["point"]) == 238095           # the unrounded quotient is not the printed ICER, and does not have to be


def test_check_2_every_printed_scenario_icer_is_inside_the_range_its_figures_allow():
    got = fh.scenario_icer_checks()
    assert set(got) == set(fh.SCENARIOS) and all(r["inside"] for r in got.values())
    assert got["societal_age20"]["cost"] == 12_500_000 and got["societal_age35"]["cost"] == 14_200_000       # the decreases of 7.5 and 5.8 million taken off the base case
    assert got["pcsk9_age20"]["qalys"] == 134 and got["price_100_age20"]["qalys"] == 111                      # printed QALYs where given, the base case's where not


def test_check_3_the_printed_incremental_cost_is_the_test_price_times_the_cohort():
    got = fh.downstream_net_cost()
    assert all(v["downstream"] == 0.0 and v["zero_is_inside"] for v in got.values())


def test_check_4_the_break_even_test_price_is_derived_and_consistent_with_the_printed_scenarios_at_100():
    p20, p35 = fh.break_even_test_price(20), fh.break_even_test_price(35)
    assert (p20["point"], p20["low"], p20["high"]) == (111.0, 105.5, 116.5) and (p35["point"], p35["low"], p35["high"]) == (84.0, 78.5, 89.5)
    # the 20-year-old cohort at USD 100 is below the whole break-even range, so its ICER is below the threshold, as printed (USD 91,000, 94 percent probability cost-effective);
    # the 35-year-old cohort at USD 100 is above its whole range, so its ICER is above the threshold, as printed (USD 115,000)
    assert p20["low"] > 100.0 and fh.SCENARIOS["price_100_age20"]["icer"] < fh.THRESHOLD and fh.PROBABILITY_AT_PRICE_100 > 0.5
    assert p35["high"] < 100.0 and fh.SCENARIOS["price_100_age35"]["icer"] > fh.THRESHOLD
    # and the printed prices above the range have ICERs above the threshold: USD 150 and USD 200 for both cohorts
    for age, key150 in ((20, "price_150_age20"), (35, "price_150_age35")):
        assert fh.break_even_test_price(age)["high"] < 150.0 and fh.SCENARIOS[key150]["icer"] > fh.THRESHOLD and fh.TABLE_2[age]["incremental"]["icer"] > fh.THRESHOLD


def test_the_probabilities_cost_effective_are_ordered_as_a_threshold_that_rises_and_a_cohort_that_ages_should_order_them():
    for p in fh.PROBABILITY_COST_EFFECTIVE.values():
        assert p[50_000] <= p[100_000] <= p[150_000]
    for w in (50_000, 100_000, 150_000):
        assert fh.PROBABILITY_COST_EFFECTIVE[20][w] >= fh.PROBABILITY_COST_EFFECTIVE[35][w]               # the younger cohort is at least as likely to be cost-effective, as the paper says
    assert fh.TABLE_2[20]["incremental"]["icer"] < fh.TABLE_2[35]["incremental"]["icer"]


def test_the_papers_two_misprints_are_recorded_and_are_misprints_by_the_papers_own_numbers():
    defects = fh.printed_defects()
    assert {(d["cohort_age"], d["row"]) for d in defects} == {(35, "Test, cost"), (20, "Test, QALYs")}
    # the 35-year-olds' test cost: a range whose bounds are equal and below the printed estimate cannot be a 95% range around it
    lo = hi = 2_696_000_000
    assert lo == hi and hi < fh.TABLE_2[35]["test"][0]
    # the 20-year-olds' QALY range ends in a dollar figure: the same text as the cost row's upper bound beside it
    assert "$2,957,000,000" in defects[1]["printed"] and "2,957,000,000" in "($1,957,000,000 to $2,957,000,000)"


def test_icer_range_is_the_cost_over_the_qalys_at_their_extremes():
    assert fh.icer_range(20_000_000, 111) == pytest.approx((19_500_000 / 111.5, 20_500_000 / 110.5))
    lo, hi = fh.icer_range(10.0, 5.0, cost_slack=1.0, qaly_slack=1.0)
    assert (lo, hi) == (9.0 / 6.0, 11.0 / 4.0)


def test_the_checks_are_not_vacuous_a_wrong_printed_figure_fails_them(monkeypatch):
    broken = copy.deepcopy(fh.TABLE_2)
    broken[20]["incremental"]["icer"] = 150_000                                   # not inside [174,888, 185,520]
    monkeypatch.setattr(fh, "TABLE_2", broken)
    assert fh.base_icer_checks()[20]["inside"] is False and fh.base_icer_checks()[35]["inside"] is True
    broken2 = copy.deepcopy(broken)
    broken2[35]["test"] = (3_378_000_000, 2_224_944, 2_343_759)                   # a life-years total that no longer subtracts to the increment
    broken2[20]["test"] = (2_450_000_000, 2_616_500, 2_711_663)                   # a cost total and a QALY total that no longer subtract to theirs
    monkeypatch.setattr(fh, "TABLE_2", broken2)
    got = fh.totals_subtract_to_the_printed_increments()
    assert got[35]["life_years"] is False and got[35]["cost"] and got[35]["qalys"]
    assert got[20]["cost"] is False and got[20]["qalys"] is False and got[20]["life_years"]
    monkeypatch.setattr(fh, "TEST_PRICE", 150.0)                                  # a different price: the printed cost is no longer the test cost times the cohort
    assert fh.downstream_net_cost()[20]["zero_is_inside"] is False
    scen = copy.deepcopy(fh.SCENARIOS)
    scen["pcsk9_age20"]["icer"] = 120_000
    monkeypatch.setattr(fh, "SCENARIOS", scen)
    assert fh.scenario_icer_checks()["pcsk9_age20"]["inside"] is False


# ── E-378: the module reaches every report as an entry of the model-audit appendix ────────────────────────────────────────────
# `tests/structure/test_econ_reach_coverage.py` holds that every module of `econ/audit/` is named by an adapter (the project's Phase 9 rule: each reaches the reports). The entry says how many of the paper's printed
# checks pass and how many misprints are recorded, in counts only: an appendix cell holds no dollar, and a pass is the consistency of a source's own figures, never a reproduction of its model.

def _entry():
    from econ.adapters import audit_models
    (e,) = audit_models._fh_printed(None, None)
    return e


def test_the_module_is_named_by_one_adapter_of_the_model_audit_family():
    from econ.adapters import audit_models
    (a,) = [x for x in audit_models.ADAPTERS if x.key == "audit.fh_screening_printed"]
    assert a.tier == "audit" and a.modules == ("econ.audit.fh_screening_printed",) and "econ.audit.fh_screening_printed" in audit_models.MODULES


def test_the_entry_counts_every_check_the_module_makes_and_the_misprints_it_records():
    e = _entry()
    checks = (sum(len(d) for d in fh.totals_subtract_to_the_printed_increments().values()) + len(fh.base_icer_checks()) + len(fh.scenario_icer_checks())
              + len(fh.downstream_net_cost()))
    assert len(e.table.rows) == checks == 18
    figures = {f.label: f.value for f in e.figures}
    assert figures == {"checks of the printed arithmetic": 18, "checks passing": 18, "checks not passing": 0, "misprints recorded in the source's Table 2": len(fh.printed_defects())}
    assert len(fh.printed_defects()) == 2
    assert e.summary.startswith("18 of 18 checks of the arithmetic printed in a US evaluation") and "2 misprints in the source's Table 2 are recorded as found" in e.summary


def test_the_entry_says_a_pass_is_not_a_reproduction_and_prints_no_dollar():
    e = _entry()
    assert "not a reproduction of its model and not a validation" in e.summary
    text = " ".join([e.summary, e.title, *(c for r in e.table.rows for c in r), *e.table.columns, e.table.caption, *(f.label for f in e.figures)])
    assert "$" not in text and "USD" not in text


def test_a_check_that_fails_shows_as_no_and_the_counts_follow(monkeypatch):
    """Non-vacuity: break the printed ICER of the 20-year-old cohort and one row reads no, the entry counts 17 of 18, and nothing else changes."""
    broken = copy.deepcopy(fh.TABLE_2)
    broken[20]["incremental"]["icer"] = 999_999
    monkeypatch.setattr(fh, "TABLE_2", broken)
    e = _entry()
    assert [r for r in e.table.rows if r[1] == "no"] == [("Age 20 cohort: the printed cost-effectiveness ratio lies inside the range its rounded cost and QALYs allow", "no")]
    figures = {f.label: f.value for f in e.figures}
    assert figures["checks passing"] == 17 and figures["checks not passing"] == 1 and e.summary.startswith("17 of 18 checks")
