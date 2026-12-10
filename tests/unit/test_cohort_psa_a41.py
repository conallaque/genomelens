# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""A41 (2026-11-27): probabilistic sensitivity analysis over the general cohort solver, drawing from the parameter registry (`econ/methods/cohort_psa.py`).

What is checked, and against what. The draws are the registry's own (`params.draw`, the same stream as `params.sample_all`, the same rule for what varies); a model that is linear in its costs has a mean and a standard deviation
that can be written down without the module (the expected cycles in each state, from the solver's own deterministic solve, times the mean and the standard deviation of each cost); one draw serves every strategy (common random
numbers: a constant difference between two strategies has no spread); the acceptability curve is 0/1 at the extreme thresholds and sums to 1 everywhere; the expected value of perfect information equals an independent
formula, is zero when one strategy wins every draw, and is never negative; the draws hand to `evppi.from_psa_draws` and the parameter that drives the decision ranks first; and the module imports only the standard library, numpy
and the engine. SYNTHETIC models only.
"""
from __future__ import annotations

import ast
import math
import random
import subprocess
import sys
from pathlib import Path

import numpy as np
import pytest

from econ.methods import cohort_psa as psa
from econ.methods import cohort_solver as cs
from econ.methods import evppi
from econ.parameters import params as ep

ROOT = Path(__file__).resolve().parents[2]


def P(key, value, dist="", se=None, low=None, high=None, tier="published", citation="PMID 1"):
    """A parameter that is not registered: a published model's input, with its own distribution."""
    return ep.Param(key, value, "units", tier, citation=citation, source="a synthetic source", dist=dist, se=se, low=low, high=high)


# ── a four-state model through the real solver ─────────────────────────────────────────────────────────────────────

STATES = ("H", "S1", "S2", "D")
MATRIX = [[0.90, 0.07, 0.00, 0.03], [0.20, 0.60, 0.15, 0.05], [0.00, 0.00, 0.85, 0.15], [0.0, 0.0, 0.0, 1.0]]
N_CYCLES = 30
PARAMS = (P("c_S1", 4000.0, "gamma", se=800.0), P("c_S2", 15000.0, "gamma", se=3000.0), P("u_S1", 0.75, "beta", se=0.04),
          P("u_S2", 0.50, "beta", se=0.05), P("c_new", 6000.0, "gamma", se=600.0), P("du_new", 0.04, "beta", se=0.01),
          P("c_H", 2000.0))                                               # c_H does not vary: no distribution


def _solve(draw, strategy):
    cost_s = [draw["c_H"], draw["c_S1"], draw["c_S2"], 0.0]
    qaly_s = [1.0, draw["u_S1"], draw["u_S2"], 0.0]
    if strategy == "new":
        cost_s = [c + (draw["c_new"] if i < 3 else 0.0) for i, c in enumerate(cost_s)]
        qaly_s = [q + (draw["du_new"] if 0 < i < 3 else 0.0) for i, q in enumerate(qaly_s)]
    cohort = cs.Cohort(STATES, [1.0, 0.0, 0.0, 0.0], MATRIX, N_CYCLES, absorbing=("D",))
    sol = cs.solve(cohort, [cs.Outcome("cost", cost_s, discount_rate=0.03, within_cycle="half"),
                            cs.Outcome("qaly", qaly_s, discount_rate=0.03, within_cycle="half")])
    return sol.totals["cost"], sol.totals["qaly"]


def model(draw):
    return {s: _solve(draw, s) for s in ("usual", "new")}


def _occupancy():
    """Discounted, half-cycle-corrected expected years in each state, from a unit reward on each (the solver's own deterministic solve)."""
    cohort = cs.Cohort(STATES, [1.0, 0.0, 0.0, 0.0], MATRIX, N_CYCLES, absorbing=("D",))
    return {s: cs.solve(cohort, [cs.Outcome("x", [1.0 if j == i else 0.0 for j in range(4)], discount_rate=0.03, within_cycle="half")]).totals["x"]
            for i, s in enumerate(STATES)}


# ── the registry's draws ────────────────────────────────────────────────────────────────────────────────────────────

def test_the_rule_for_what_varies_is_the_registrys_on_every_registered_parameter():
    mine = {p.key for p in ep.PARAMS.values() if psa.varies(p)}
    assert mine == {p.key for p in ep.sampleable()} and mine, "the premise: the registry has parameters that vary"


def test_the_draws_are_the_registrys_stream_exactly():
    keys = [p.key for p in ep.sampleable()][:4]
    got = psa.draw_parameters(psa.registry_parameters(keys), 6, seed=11)
    rng = random.Random(11)
    assert got == [ep.sample_all(rng, keys) for _ in range(6)]
    assert len({d[keys[0]] for d in got}) > 1                                        # and they do vary


def test_a_parameter_that_does_not_vary_is_held_at_its_value_listed_and_does_not_disturb_the_stream():
    a, b, fixed = PARAMS[0], PARAMS[1], PARAMS[-1]
    two = psa.draw_parameters([a, b], 5, seed=3)
    three = psa.draw_parameters([a, fixed, b], 5, seed=3)
    assert [{k: v for k, v in d.items() if k != "c_H"} for d in three] == two
    assert all(d["c_H"] == 2000.0 for d in three)
    result = psa.run_psa(model, PARAMS, n=20, seed=1)
    assert result.held_fixed == ("c_H",)
    unsampled = next(p for p in ep.PARAMS.values() if not psa.varies(p) and p.dist == "")
    assert psa.draw_parameters([unsampled], 3)[0] == {unsampled.key: float(unsampled.value)}


def test_a_distribution_with_no_standard_error_and_no_range_is_held_and_a_range_alone_lets_it_vary():
    no_spread = P("no_spread", 5.0, "gamma")                                                  # a distribution with nothing to fit it to
    ranged = P("ranged", 5.0, "gamma", low=3.0, high=7.0)                                    # read as a 95% interval: se = (7 - 3) / 3.92
    assert not psa.varies(no_spread) and psa.varies(ranged) and not psa.varies(P("fixed", 5.0, "fixed"))
    draws = psa.draw_parameters([no_spread, ranged], 400, seed=2)
    assert {d["no_spread"] for d in draws} == {5.0} and len({d["ranged"] for d in draws}) > 300
    sd = float(np.std([d["ranged"] for d in draws], ddof=1))
    assert sd == pytest.approx((7.0 - 3.0) / 3.92, rel=0.12)
    assert psa.run_psa(lambda d: {"a": (d["ranged"], 1.0), "b": (0.0, 0.0)}, [no_spread, ranged], n=5).held_fixed == ("no_spread",)


def test_the_seed_decides_the_draws_and_the_default_is_the_registrys():
    one, two = psa.run_psa(model, PARAMS, n=30, seed=5), psa.run_psa(model, PARAMS, n=30, seed=5)
    other = psa.run_psa(model, PARAMS, n=30, seed=6)
    assert np.array_equal(one.cost, two.cost) and one.draws == two.draws
    assert not np.array_equal(one.cost, other.cost)
    assert psa.run_psa(model, PARAMS, n=10).seed == psa.DEFAULT_SEED == ep.DEFAULT_SEED


# ── what the draws say, against closed forms ───────────────────────────────────────────────────────────────────────

def test_a_model_linear_in_its_costs_has_the_mean_and_spread_the_expected_years_give():
    occ = _occupancy()
    result = psa.run_psa(model, PARAMS, n=4000, seed=20260827)
    mean_cost = 2000.0 * occ["H"] + 4000.0 * occ["S1"] + 15000.0 * occ["S2"]
    sd_cost = math.sqrt((800.0 * occ["S1"]) ** 2 + (3000.0 * occ["S2"]) ** 2)
    s = result.summary()["usual"]
    assert abs(s["cost_mean"] - mean_cost) < 4 * s["cost_mc_se"]
    assert s["cost_sd"] == pytest.approx(sd_cost, rel=0.05)
    assert s["cost_mc_se"] == pytest.approx(s["cost_sd"] / math.sqrt(4000))
    assert s["cost_lo"] < s["cost_mean"] < s["cost_hi"]


def test_the_spread_is_the_sample_standard_deviation():
    two = psa.run_psa(lambda d: {"a": (d["x"], 1.0), "b": (0.0, 0.0)}, [P("x", 10.0, "gamma", se=4.0)], n=2, seed=1)
    x = two.cost[:, 0]
    assert two.summary()["a"]["cost_sd"] == pytest.approx(abs(x[0] - x[1]) / math.sqrt(2))      # ddof = 1


def test_with_every_parameter_held_the_analysis_is_the_deterministic_solve_and_has_no_spread():
    fixed = tuple(P(p.key, p.value) for p in PARAMS)
    result = psa.run_psa(model, fixed, n=10, seed=1)
    det = model({p.key: p.value for p in fixed})
    for s in ("usual", "new"):
        assert np.allclose(result.cost[:, result.strategies.index(s)], det[s][0]) and np.allclose(result.effect[:, result.strategies.index(s)], det[s][1])
        assert result.summary()[s]["cost_sd"] == 0.0
    assert set(result.held_fixed) == {p.key for p in fixed}
    assert result.evpi(100000.0)["evpi"] == 0.0


def test_one_draw_serves_every_strategy():
    """Common random numbers: the new strategy costs `c_new` per living cycle more, and `c_new` is drawn once per iteration for BOTH strategies, so the difference is exactly c_new times the occupancy of the living states."""
    seen = []

    def spy(draw):
        seen.append(dict(draw))
        return model(draw)

    result = psa.run_psa(spy, PARAMS, n=50, seed=9)
    assert len(seen) == 50 and seen == [dict(d) for d in result.draws]
    occ = _occupancy()
    inc = result.cost[:, 1] - result.cost[:, 0]
    expected = np.array([d["c_new"] * (occ["H"] + occ["S1"] + occ["S2"]) for d in result.draws])
    assert np.allclose(inc, expected, rtol=1e-9)
    constant = psa.run_psa(lambda d: {"usual": model(d)["usual"], "new": (model(d)["usual"][0] + 500.0, model(d)["usual"][1] + 0.01)}, PARAMS, n=50, seed=9)
    assert np.allclose(constant.cost[:, 1] - constant.cost[:, 0], 500.0) and np.allclose(constant.effect[:, 1] - constant.effect[:, 0], 0.01)


def test_every_row_of_the_result_is_what_the_model_gives_for_the_draw_that_made_it():
    result = psa.run_psa(model, PARAMS, n=25, seed=4)
    for i in (0, 7, 24):
        want = model(result.draws[i])
        for j, s in enumerate(result.strategies):
            assert (result.cost[i, j], result.effect[i, j]) == want[s]


# ── the acceptability curve ──────────────────────────────────────────────────────────────────────────────────────────

def test_the_acceptability_curve_is_zero_or_one_at_the_extremes_and_sums_to_one_everywhere():
    result = psa.run_psa(model, PARAMS, n=400, seed=2)
    grid = [0.0, 20000.0, 50000.0, 100000.0, 200000.0, 1e9]
    rows = result.ceac(grid)
    assert [r["wtp"] for r in rows] == grid
    for r in rows:
        assert sum(r["probability"].values()) == pytest.approx(1.0) and r["best_expected"] in result.strategies
    assert rows[0]["probability"]["usual"] == 1.0 and rows[0]["best_expected"] == "usual"          # at no willingness to pay the cheaper strategy wins every draw
    assert rows[-1]["probability"]["new"] == 1.0 and rows[-1]["best_expected"] == "new"           # at a huge one the one with more effect does
    assert rows[1]["probability"]["new"] <= rows[3]["probability"]["new"] <= rows[4]["probability"]["new"]


def test_a_tie_shares_the_draw_equally():
    tied = psa.run_psa(lambda d: {"a": (100.0, 1.0), "b": (100.0, 1.0), "c": (900.0, 0.0)}, [P("x", 1.0, "gamma", se=0.1)], n=10, seed=1)
    (row,) = tied.ceac([50000.0])
    assert row["probability"] == {"a": 0.5, "b": 0.5, "c": 0.0}


# ── the expected value of perfect information ─────────────────────────────────────────────────────────────────────────

def test_evpi_is_the_independent_formula_and_never_negative():
    result = psa.run_psa(model, PARAMS, n=600, seed=8)
    break_even = (result.cost[:, 1].mean() - result.cost[:, 0].mean()) / (result.effect[:, 1].mean() - result.effect[:, 0].mean())    # where the two strategies tie on average
    assert result.evpi(break_even)["evpi"] > 0 and result.evpi(break_even)["se"] > 0, "the premise: at the break-even the winner changes between draws"
    for wtp in (0.0, 30000.0, break_even, 2 * break_even):
        nmb = wtp * result.effect - result.cost
        want = nmb.max(axis=1).mean() - nmb.mean(axis=0).max()
        got = result.evpi(wtp)
        assert got["evpi"] == pytest.approx(want, abs=1e-6) and got["evpi"] >= 0.0
        assert got["best_expected"] == result.strategies[int(nmb.mean(axis=0).argmax())]
        gain = nmb.max(axis=1) - nmb[:, int(nmb.mean(axis=0).argmax())]
        assert got["se"] == pytest.approx(gain.std(ddof=1) / math.sqrt(600))                # the standard error of the mean gain


def test_evpi_is_zero_when_one_strategy_wins_every_draw_and_positive_when_the_winner_changes():
    dominated = psa.run_psa(lambda d: {"old": (200.0 + d["x"], 1.0), "new": (100.0 + d["x"], 1.5)}, [P("x", 10.0, "gamma", se=3.0)], n=300, seed=1)
    got = dominated.evpi(50000.0)
    assert got["evpi"] == 0.0 and got["share_of_draws_where_it_is_not_best"] == 0.0 and got["best_expected"] == "new"
    flips = psa.run_psa(lambda d: {"old": (0.0, 0.0), "new": (d["x"], 1.0)}, [P("x", 50000.0, "gamma", se=20000.0)], n=2000, seed=1)
    assert flips.evpi(50000.0)["evpi"] > 1000.0                          # the threshold sits at the mean cost: the sign of the net benefit is the uncertainty
    assert flips.evpi(50000.0)["evpi"] > flips.evpi(300000.0)["evpi"]    # far above the cost the decision is no longer uncertain


# ── the draws hand on to EVPPI ───────────────────────────────────────────────────────────────────────────────────────────

def test_the_draws_feed_evppi_and_the_parameter_that_drives_the_decision_ranks_first():
    drivers = [P("drives", 50000.0, "gamma", se=15000.0), P("inert", 1.0, "gamma", se=0.2)]
    result = psa.run_psa(lambda d: {"old": (0.0, 0.0), "new": (d["drives"], 1.0)}, drivers, n=1500, seed=3)
    draws = result.evppi_draws("old", "new")
    assert set(draws) == {"cost", "qaly", "params"} and len(draws["cost"]) == len(draws["qaly"]) == len(draws["params"]) == 1500
    assert draws["cost"][0] == pytest.approx(result.draws[0]["drives"]) and draws["qaly"][0] == pytest.approx(1.0)
    out = evppi.from_psa_draws(draws, wtp=50000.0, n_bootstrap=0)
    rows = {r["parameter"]: r for r in out["rows"]}
    assert out["rows"][0]["parameter"] == "drives"
    assert rows["drives"]["evppi_per_person_exact"] > 20 * max(rows["inert"]["evppi_per_person_exact"], 1.0)
    assert rows["drives"]["evppi_per_person_exact"] == pytest.approx(result.evpi(50000.0)["evpi"], rel=0.15)      # one parameter carries the whole decision


# ── provenance, the frontier, the refusals ───────────────────────────────────────────────────────────────────────────────

def test_the_result_carries_each_parameters_tier_and_citation_and_whether_it_varied():
    keys = [p.key for p in ep.sampleable()][:2]
    result = psa.run_psa(lambda d: {"a": (sum(d.values()), 1.0), "b": (0.0, 0.5)}, (*psa.registry_parameters(keys), P("fixed", 3.0)), n=5, seed=1)
    prov = result.provenance()
    assert set(prov) == set(keys) | {"fixed"}
    for k in keys:
        reg = ep.get(k)
        assert prov[k]["tier"] == reg.tier and prov[k]["citation"] == reg.citation and prov[k]["varied"] is True
    assert prov["fixed"] == {"tier": "published", "citation": "PMID 1", "dist": "", "value": 3.0, "se": None, "low": None, "high": None, "varied": False}


def test_the_frontier_is_the_engines_on_the_mean_cost_and_effect():
    result = psa.run_psa(model, PARAMS, n=300, seed=5)
    means = result.summary()
    fr = result.frontier(100000.0)
    assert [s["name"] for s in fr["frontier"]] == ["usual", "new"]
    inc_cost = means["new"]["cost_mean"] - means["usual"]["cost_mean"]
    inc_eff = means["new"]["effect_mean"] - means["usual"]["effect_mean"]
    assert fr["frontier"][1]["icer_vs_previous"] == pytest.approx(inc_cost / inc_eff, abs=1.0)          # the engine rounds the ratio to the dollar


def test_what_cannot_be_run_is_refused_with_the_reason():
    one = [P("x", 1.0, "gamma", se=0.1)]
    with pytest.raises(psa.PsaError, match="at least 2 draws"):
        psa.run_psa(lambda d: {"a": (1.0, 1.0), "b": (2.0, 2.0)}, one, n=1)
    with pytest.raises(psa.PsaError, match="named twice"):
        psa.run_psa(lambda d: {"a": (1.0, 1.0), "b": (2.0, 2.0)}, one + one, n=5)
    with pytest.raises(psa.PsaError, match="at least two strategies"):
        psa.run_psa(lambda d: {"a": (1.0, 1.0)}, one, n=5)
    state = {"i": 0}

    def drifting(d):
        state["i"] += 1
        return {"a": (1.0, 1.0), "b": (2.0, 2.0)} if state["i"] < 3 else {"a": (1.0, 1.0), "c": (2.0, 2.0)}

    with pytest.raises(psa.PsaError, match="iteration 2 named strategies"):
        psa.run_psa(drifting, one, n=5)
    with pytest.raises(psa.PsaError, match="must be finite"):
        psa.run_psa(lambda d: {"a": (1.0, 1.0), "b": (float("nan"), 2.0)}, one, n=5)
    ok = psa.run_psa(lambda d: {"a": (1.0, 1.0), "b": (2.0, 2.0)}, one, n=5)
    for bad in (-1.0, float("inf"), float("nan")):
        with pytest.raises(psa.PsaError, match="willingness to pay"):
            ok.evpi(bad)
    with pytest.raises(KeyError):
        psa.registry_parameters(["no_such_parameter_key"])


# ── the engine boundary ──────────────────────────────────────────────────────────────────────────────────────────────────

def test_the_module_imports_only_the_standard_library_numpy_and_the_engine():
    tree = ast.parse((ROOT / "econ/methods/cohort_psa.py").read_text())
    tops = set()
    for node in ast.walk(tree):
        if isinstance(node, ast.Import):
            tops |= {a.name for a in node.names}
        elif isinstance(node, ast.ImportFrom):
            tops.add(("." * node.level) + (node.module or ""))
    engine = {t for t in tops if t.startswith("econ.")}
    assert engine == {"econ.methods.frontier", "econ.parameters"}, engine
    assert {t.split(".")[0] for t in tops if not t.startswith("econ.")} <= {"__future__", "math", "random", "collections", "dataclasses", "typing", "numpy"}


def test_importing_it_loads_no_product_module():
    code = ("import sys; import econ.methods.cohort_psa; "
            "bad = sorted(m for m in sys.modules if m.split('.')[0] in ('core', 'risk', 'pipeline', 'report', 'wellness', 'ancestry', 'interpret')); "
            "print(','.join(bad)); sys.exit(1 if bad else 0)")
    done = subprocess.run([sys.executable, "-c", code], cwd=ROOT, env={"PYTHONPATH": str(ROOT), "PATH": "/usr/bin:/bin"}, capture_output=True, text=True)
    assert done.returncode == 0, done.stdout + done.stderr
