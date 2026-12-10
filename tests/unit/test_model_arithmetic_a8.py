# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""A8 (2026-11-23): the model arithmetic, verified three ways.

1. ARITHMETIC MUTANTS. `tools/dev/mutation_gate.py` breaks each piece of arithmetic below in place and runs this file,
   which must fail: the mid-horizon discount taken at the full horizon, a 95% interval read as one standard error each
   side, the net monetary benefit's sign flipped, clopidogrel's QALY and cost drawn apart, a hazard used as a probability, excess mortality applied to the probability, discounting from the end of the
   first year, the price index inverted, the break-even spread over everyone eligible, the ICER inverted, and each cohort
   model's end-point weights. Each test names the arithmetic it guards. (A barred row admitted to an additivity subtotal
   is killed by `tests/unit/test_additivity_guard_2026_10_08.py`, which builds the rows.)
2. WORKED EXAMPLES. Six worked examples of `docs/reference/models/engine-and-decisions.md`, recomputed from the code and
   pinned in 2026 dollars (decision D-038): where the doc printed a figure at USD 100,000 per QALY or a USD 300 test, the
   pin is today's figure and the doc now prints it.
3. BLACK-BOX CHECKS. Extreme inputs, monotonicity, and a zero effect giving zero value.

Synthetic inputs and registry defaults only; no genome is read.
"""
from __future__ import annotations

import itertools
import math
import random

import pytest

from econ.lifecourse import population as pop
from econ.methods import decision as D
from econ.methods import engine as E
from econ.methods import frontier as F
from econ.methods import markov as M
from econ.methods import modeled_uncertainty as MU
from econ.parameters import params as ep
from econ.totals import modeled_total as MT

WTP = ep.value("wtp_per_qaly")


# ── 1. the arithmetic each mutant breaks ────────────────────────────────────────────────────────────────────────────
def test_the_monogenic_value_is_discounted_to_the_middle_of_its_horizon():
    """`wgs_marginal_value`: one finding's value is discounted to year 15 of its 30-year horizon, not year 30."""
    p = ep.value("brca2_penetrance_population") * ep.value("ascertainment_shrinkage")
    coi = ep.restated("coi_pathogenic_generic") * ep.value("marginal_cost_fraction")
    disc = 1.0 / (1.0 + ep.value("discount_rate")) ** 15.0
    v = p * 0.45 * coi * disc + p * 0.45 * ep.value("qaly_loss_pathogenic_generic") * WTP * disc \
        - ep.restated("intervention_cost_monogenic")
    assert D.wgs_marginal_value()["value_per_finding"] == round(v)


def test_a_range_is_read_as_a_95_interval_of_3_92_standard_errors():
    """`params.draw`: low 60 and high 140 with no stated error give a standard error of 80 / 3.92, not 80 / 1.96."""
    base = next(p for p in ep._REGISTRY if p.dist == "gamma")
    prm = type(base)(**{**base.__dict__, "value": 100.0, "low": 60.0, "high": 140.0, "se": None})
    rng = random.Random(20261123)
    xs = [ep.draw(rng, prm) for _ in range(40_000)]
    m = sum(xs) / len(xs)
    sd = math.sqrt(sum((x - m) ** 2 for x in xs) / (len(xs) - 1))
    assert sd == pytest.approx(80.0 / 3.92, rel=0.03)


def test_net_monetary_benefit_is_qalys_times_the_threshold_less_the_cost():
    r = E.CEAResult(strategy="s", inc_cost=100.0, inc_qaly=0.002, wtp=100_000.0)
    assert r.inmb == pytest.approx(100.0)
    assert E.CEAResult(strategy="s", inc_cost=-50.0, inc_qaly=0.001, wtp=100_000.0).inmb == pytest.approx(150.0)


def test_the_icer_is_the_cost_over_the_qalys():
    assert E.CEAResult(strategy="s", inc_cost=300.0, inc_qaly=0.004, wtp=WTP).icer == pytest.approx(75_000.0)


def _clopidogrel_rows():
    base = {"label": "CYP2C19-guided antiplatelet therapy after an acute coronary syndrome", "status": "EXPECTED / MODELED",
            "exposure": 0.0123, "inputs": [{"name": "marginal-cost fraction applied to the averted event cost", "value": 0.6}]}
    return [dict(base, decision="clopidogrel", nmb=40.0)]


def test_clopidogrels_qaly_and_cost_share_one_quantile():
    """`modeled_uncertainty.summarize`: with the shared quantile the clopidogrel row's draws differ from the draws it gets
    when its QALY and cost are drawn apart, so the coupling is live, not just declared."""
    kw = {"wtp": WTP, "evidence": MT.EVIDENCE_SUPPORTED, "research": MT.RESEARCH, "n": 1500}
    coupled = MU.summarize(_clopidogrel_rows(), **kw)["rows"]["clopidogrel"]
    saved = MU._CORRELATED
    try:
        MU._CORRELATED = frozenset()
        apart = MU.summarize(_clopidogrel_rows(), **kw)["rows"]["clopidogrel"]
    finally:
        MU._CORRELATED = saved
    assert (coupled["p05"], coupled["p95"]) != (apart["p05"], apart["p95"])


def _one_cycle(**kw):
    return E.run_markov(start_age=50, coi_cost=0.0, disutility=0.2, max_age=52, rate=0.03, **kw)


def test_background_death_is_the_probability_of_the_life_table_hazard():
    mx = E.life_table()[50]
    r = _one_cycle(annual_incidence=0.0, excess_mortality_rr=1.0)
    assert r.trace[1][2] == pytest.approx(1.0 - math.exp(-mx), rel=1e-12)


def test_excess_mortality_multiplies_the_hazard_not_the_probability():
    lt = E.life_table()
    r = _one_cycle(annual_incidence=1.0, excess_mortality_rr=3.0)
    p50, p51_sick = 1.0 - math.exp(-lt[50]), 1.0 - math.exp(-lt[51] * 3.0)
    assert r.trace[2][2] == pytest.approx(p50 + (1.0 - p50) * p51_sick, rel=1e-12)


def test_discounting_starts_at_one_for_the_first_point():
    assert E.discount_weights(3, 0.03) == pytest.approx([1.0, 1 / 1.03, 1 / 1.03 ** 2, 1 / 1.03 ** 3])


def test_the_price_index_restates_older_dollars_upward():
    cpi = MT.CPI_MEDICAL_CARE
    assert MT.price_factor(2019) == pytest.approx(cpi[MT.PRICE_YEAR] / cpi[2019]) and MT.price_factor(2019) > 1.0


def test_the_break_even_test_price_spreads_the_net_value_over_those_tested():
    inp = pop.ProgramInputs(eligible_population=1000, uptake=0.5, test_cost=0.0, actionable_yield=0.1,
                            value_per_actionable=1000.0)
    assert pop.max_justifiable_test_price(inp)["break_even_test_price"] == pytest.approx(100.0)


def test_the_engines_simpson_vector_keeps_its_one_third_end_points():
    assert E.simpson_weights(4) == pytest.approx([1 / 3, 2 / 3, 4 / 3, 2 / 3, 1 / 3])


def test_the_legacy_model_halves_its_first_and_last_points():
    r = M.run_markov(start_age=40, cycles=3, incidence_rate=0.0, excess_mortality_rate=0.0, discount_rate=0.0)
    alive = [row["well"] + row["disease"] for row in r["trace"]]
    assert r["total_life_years_exact"] == pytest.approx(0.5 * alive[0] + alive[1] + 0.5 * alive[2], abs=2e-5)


# ── 2. worked examples, pinned in 2026 dollars ──────────────────────────────────────────────────────────────────────
def test_worked_example_net_monetary_benefit_across_the_thresholds():
    """engine-and-decisions.md, "Net monetary benefit across thresholds": dC 300, dQ 0.004."""
    r = E.nmb_at_thresholds(300.0, 0.004)
    assert [t["nmb_rounded"] for t in r["thresholds"]] == [-57.46, 175.57, 300.0, 693.93]
    assert r["sign_changes"] is True and pytest.approx(75_000.0) == 300.0 / 0.004     # the doc's break-even w*


def test_worked_example_the_efficiency_frontier():
    r = D.efficiency_frontier([{"name": "no test", "cost": 0, "qaly": 20.00}, {"name": "chip", "cost": 200, "qaly": 20.06},
                               {"name": "panel", "cost": 900, "qaly": 20.09}, {"name": "WGS", "cost": 600, "qaly": 20.12}])
    by = {s["name"]: s for s in r["strategies"]}
    assert (by["chip"]["icer"], by["WGS"]["icer"], by["panel"]["status"]) == (3333, 6667, "dominated")
    assert r["recommended"] == "WGS"


def test_worked_example_the_atkinson_equally_distributed_equivalent():
    r = D.distributional_cea({"a": 12, "b": 8, "c": 4}, {"a": 0.02, "b": 0.03, "c": 0.01}, inequality_aversion=11)
    assert pytest.approx(4.46405, abs=1e-5) == ((12 ** -10 + 8 ** -10 + 4 ** -10) / 3) ** (-1 / 10)
    assert (r["ede_before"], r["ede_after"], r["gini_before"], r["gini_after"]) == (4.464, 4.4752, 0.2222, 0.2219)
    assert r["reduces_inequality"] is True


def test_worked_example_the_legacy_markov_model_at_its_defaults():
    """The doc printed NMB 45,078.15 at USD 100,000 per QALY; at the registry's 2026 threshold it is 53,107.93."""
    r = M.markov_cost_effectiveness()
    assert (r["incremental_cost"], r["incremental_qaly"]) == (-2573.11, 0.4251)
    assert r["nmb_at_wtp"] == pytest.approx(0.42505 * WTP + 2573.11, abs=0.5) and r["nmb_at_wtp"] == 53_107.93
    assert r["icer"] is None and r["dominant"] is True


def test_worked_example_the_value_based_price():
    """The doc printed 12,800 at USD 100,000 per QALY; at the 2026 threshold it is 0.12 x 118,891.36 + 800."""
    r = F.value_based_price(0.12, 800.0)
    assert r["value_based_price"] == round(0.12 * WTP + 800.0) == 15_067


def test_worked_example_the_cyp2c19_face_validity_icer():
    icer, dc, dq = F._pgx_icer(100, 0.13, 0.25, 30_000, 3.0, benefiting_fraction=0.30, added_treatment_cost=900)
    assert (round(icer), dc, dq) == (24_188, pytest.approx(707.5), pytest.approx(0.02925))


def test_worked_example_the_budget_impact_first_year():
    """The doc printed a USD 300 test; the default is now the registry's `cost_wgs` (USD 599): 4,000 x 599 + 800 x 250."""
    r = M.budget_impact()
    y1 = r["rows"][0]
    assert r["test_cost"] == ep.value("cost_wgs") == 599
    assert (y1["tested_cumulative"], y1["actionable_cumulative"], y1["net_budget_impact"], y1["pmpm"]) == \
        (4000, 800, 4000 * 599 + 800 * 250, round(2_596_000 / 12_000_000, 4))
    assert [y["net_budget_impact"] for y in r["rows"]] == [2_596_000, 2_970_400, 1_753_600, 921_600, -285_600]


# ── 3. black-box checks ─────────────────────────────────────────────────────────────────────────────────────────────
@pytest.mark.parametrize("incidence", [0.0, 0.001, 0.01, 0.1, 1.0])
def test_the_engine_cohort_stays_a_cohort_at_every_incidence(incidence):
    r = E.run_markov(start_age=30, annual_incidence=incidence, coi_cost=10_000.0, disutility=0.3, excess_mortality_rr=2.0,
                     max_age=100, rate=0.03)
    assert all(abs(sum(s) - 1.0) < 1e-9 and min(s) >= 0.0 for s in r.trace)
    assert all(math.isfinite(x) for x in (r.cost, r.qaly, r.life_years))


def test_more_incidence_means_fewer_qalys_and_more_cost():
    runs = [E.run_markov(start_age=40, annual_incidence=i, coi_cost=20_000.0, disutility=0.2, excess_mortality_rr=1.5,
                         max_age=100, rate=0.03) for i in (0.0, 0.005, 0.01, 0.02, 0.05)]
    assert all(a.qaly > b.qaly and a.cost < b.cost and a.life_years > b.life_years for a, b in itertools.pairwise(runs))


def test_a_zero_effect_gives_zero_value():
    kw = dict(start_age=40, annual_incidence=0.01, coi_cost=20_000.0, disutility=0.2, excess_mortality_rr=1.5, max_age=100,
              rate=0.03)
    base, act = E.run_markov(rrr=0.0, **kw), E.run_markov(rrr=0.0, annual_intervention_cost=0.0, **kw)
    assert (act.qaly - base.qaly, act.cost - base.cost, act.life_years - base.life_years) == (0.0, 0.0, 0.0)
    leg = M.markov_cost_effectiveness(rrr_intervention=0.0, cost_intervention_annual=0.0)
    assert (leg["incremental_cost"], leg["incremental_qaly"], leg["nmb_at_wtp"]) == (0.0, 0.0, 0.0)
    nil = pop.program_value(pop.ProgramInputs(eligible_population=1000, uptake=0.5, test_cost=0.0, actionable_yield=0.0,
                                              value_per_actionable=1000.0))
    assert nil["net_value"] == 0.0


def test_a_larger_effect_is_worth_more_and_a_dearer_test_less():
    kw = dict(start_age=40, annual_incidence=0.01, coi_cost=20_000.0, disutility=0.2, excess_mortality_rr=1.5, max_age=100,
              rate=0.03)
    base = E.run_markov(**kw)
    nmb = [E.CEAResult("s", E.run_markov(rrr=r, **kw).cost - base.cost, E.run_markov(rrr=r, **kw).qaly - base.qaly,
                       WTP).inmb for r in (0.1, 0.3, 0.5)]
    assert nmb[0] < nmb[1] < nmb[2]
    net = [pop.program_value(pop.ProgramInputs(eligible_population=1000, uptake=0.5, test_cost=c, actionable_yield=0.02,
                                               value_per_actionable=5000.0))["net_value"] for c in (0.0, 100.0, 300.0)]
    assert net[0] > net[1] > net[2]


def test_the_net_benefit_rises_with_the_threshold_for_a_health_gain():
    r = E.nmb_at_thresholds(300.0, 0.004)
    xs = [t["nmb"] for t in r["thresholds"]]
    assert xs == sorted(xs)
