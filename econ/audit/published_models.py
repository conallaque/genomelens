# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Published decision models rebuilt from their printed inputs through the engine's cohort solver (A16, 2026-11-23; route 08).

Layer: L2 audit. A model the engine can run, and a number a source printed, are two things; this module holds the first for each
published model so `outcome_targets` (the ledger) can compare them. Each function takes the source's inputs (as printed in its
tables and code) and returns what the model gives, UNROUNDED, with the incremental analysis the source reports. Nothing here
chooses an input to make an output match: the inputs are the source's, a disagreement inside a source is named where it sits,
and the comparison with the printed outputs, and its result, are the ledger's.

What a reproduction is worth (decision D-031): it verifies that this engine's solver, within-cycle correction, discounting and
incremental analysis compute what the source's code computes. It says nothing about the source's parameters, and it is not an
external validation of anything.
"""
from __future__ import annotations

import itertools
import math
from typing import Any

import numpy as np

from econ.methods import cohort_solver as cs
from econ.methods.frontier import cost_effectiveness_frontier

# ── DARTH Sick-Sicker, time-independent (the introductory tutorial) ───────────────────────────────────────────────────────
#: Alarid-Escudero F et al., An Introductory Tutorial on Cohort State-Transition Models in R Using a Cost-Effectiveness Analysis
#: Example. Med Decis Making 2023;43(1):3-20. PMID 35770931, doi 10.1177/0272989X221103163, PMC9742144: Table 2 and the code.
SICK_SICKER_INTRO_SOURCE = "Alarid-Escudero et al., Med Decis Making 2023;43(1):3-20 (PMID 35770931), Table 2 and the paper's code"
SICK_SICKER_STATES = ("H", "S1", "S2", "D")
SICK_SICKER_STRATEGIES = ("Standard of care", "Strategy A", "Strategy B", "Strategy AB")
SICK_SICKER_INTRO_INPUTS: dict[str, float] = {
    "r_HS1": 0.15, "r_S1H": 0.5, "r_S1S2": 0.105, "r_HD": 0.002, "hr_S1": 3.0, "hr_S2": 10.0, "hr_S1S2_trtB": 0.6,
    "c_H": 2000.0, "c_S1": 4000.0, "c_S2": 15000.0, "c_D": 0.0, "c_trtA": 12000.0,
    # Table 2 prints $12,000 for treatment B and the paper's prose and code say $13,000: the caller names the reading.
    "c_trtB": 13000.0,
    "u_H": 1.0, "u_S1": 0.75, "u_S2": 0.5, "u_D": 0.0, "u_trtA": 0.95,
    "discount_costs": 0.03, "discount_effects": 0.03,
}
SICK_SICKER_INTRO_CYCLES = 75          # ages 25 to 100, annual cycles


def _prob(rate: float) -> float:
    return cs.probability_from_rate(rate, 1.0)


def _sick_sicker_matrix(p: dict[str, float], p_s1s2: float) -> list[list[float]]:
    """The 4 x 4 matrix the paper's code builds: every transition between living states is conditional on surviving the cycle."""
    p_hs1, p_s1h = _prob(p["r_HS1"]), _prob(p["r_S1H"])
    p_hd, p_s1d, p_s2d = _prob(p["r_HD"]), _prob(p["r_HD"] * p["hr_S1"]), _prob(p["r_HD"] * p["hr_S2"])
    return [[(1 - p_hd) * (1 - p_hs1), (1 - p_hd) * p_hs1, 0.0, p_hd],
            [(1 - p_s1d) * p_s1h, (1 - p_s1d) * (1 - (p_s1h + p_s1s2)), (1 - p_s1d) * p_s1s2, p_s1d],
            [0.0, 0.0, 1 - p_s2d, p_s2d],
            [0.0, 0.0, 0.0, 1.0]]


def sick_sicker_intro(**overrides: float) -> dict[str, Any]:
    """The four strategies' discounted, within-cycle-corrected costs and QALYs, their traces, and the incremental analysis.

    `overrides` replace inputs by their names in `SICK_SICKER_INTRO_INPUTS` (`c_trtB` is the one a source disagrees with itself
    about); an unknown name is refused."""
    unknown = sorted(set(overrides) - set(SICK_SICKER_INTRO_INPUTS))
    if unknown:
        raise ValueError(f"unknown Sick-Sicker input(s) {unknown}")
    p = {**SICK_SICKER_INTRO_INPUTS, **overrides}
    p_s1s2 = _prob(p["r_S1S2"])
    p_s1s2_b = _prob(p["r_S1S2"] * p["hr_S1S2_trtB"])
    trt_a, trt_b = p["c_trtA"], p["c_trtB"]
    base_cost = [p["c_H"], p["c_S1"], p["c_S2"], p["c_D"]]
    base_util = [p["u_H"], p["u_S1"], p["u_S2"], p["u_D"]]
    util_a = [p["u_H"], p["u_trtA"], p["u_S2"], p["u_D"]]
    on = [0.0, 1.0, 1.0, 0.0]                                   # treatment is paid in S1 and S2 (the two are not told apart)
    arms = {
        "Standard of care": (p_s1s2, base_cost, base_util),
        "Strategy A": (p_s1s2, [c + trt_a * o for c, o in zip(base_cost, on, strict=True)], util_a),
        "Strategy B": (p_s1s2_b, [c + trt_b * o for c, o in zip(base_cost, on, strict=True)], base_util),
        "Strategy AB": (p_s1s2_b, [c + (trt_a + trt_b) * o for c, o in zip(base_cost, on, strict=True)], util_a),
    }
    out: dict[str, Any] = {"strategies": {}, "traces": {}, "inputs": p}
    for name, (p12, costs, utils) in arms.items():
        cohort = cs.Cohort(SICK_SICKER_STATES, [1.0, 0.0, 0.0, 0.0], _sick_sicker_matrix(p, p12), SICK_SICKER_INTRO_CYCLES,
                           absorbing=("D",))
        sol = cs.solve(cohort, [cs.Outcome("cost", costs, discount_rate=p["discount_costs"], within_cycle="simpson"),
                                cs.Outcome("qaly", utils, discount_rate=p["discount_effects"], within_cycle="simpson")])
        out["strategies"][name] = {"cost": sol.totals["cost"], "qaly": sol.totals["qaly"]}
        out["traces"][name] = sol.trace
        out["conservation_error"] = max(out.get("conservation_error", 0.0), sol.conservation_error)
    out["incremental"] = incremental_analysis(out["strategies"])
    return out


# ── DARTH Sick-Sicker, simulation-time dependent (the second tutorial) ────────────────────────────────────────────────────
#: Alarid-Escudero F et al., A Tutorial on Time-Dependent Cohort State-Transition Models in R using a Cost-Effectiveness Analysis
#: Example. Med Decis Making 2023;43(1):21-41. PMID 36112849, doi 10.1177/0272989X221121747, PMC9844995: Table 2 and the code.
SICK_SICKER_TIMEDEP_SOURCE = "Alarid-Escudero et al., Med Decis Making 2023;43(1):21-41 (PMID 36112849), Table 2 and the paper's code"
SICK_SICKER_TIMEDEP_INPUTS: dict[str, float] = {
    **{k: v for k, v in SICK_SICKER_INTRO_INPUTS.items() if k != "r_HD"},
    "du_HS1": 0.01, "ic_HS1": 1000.0, "ic_D": 2000.0, "age_start": 25.0,
}


def sick_sicker_time_dependent(*, read_rates_as_probabilities: bool = False, **overrides: float) -> dict[str, Any]:
    """The simulation-time-dependent Sick-Sicker model of the second tutorial: background mortality by age from the repository's
    US 2015 life table (column Total, one rate per annual cycle, ages 25 to 99), the Sick and Sicker rates that rate times a
    hazard ratio, and transition rewards (a utility decrement and a cost on moving from H to S1, and a cost on dying). Rewards are
    those of the arrival row, as the paper's transition-dynamics array applies them. `overrides` name inputs of
    `SICK_SICKER_TIMEDEP_INPUTS` (`c_trtB` is the one the source disagrees with itself about); an unknown name is refused.
    `read_rates_as_probabilities` is a DIAGNOSTIC and is never the model: it takes the annual onset, recovery and progression rates
    (0.15, 0.5, 0.105) as if they were per-cycle probabilities, to show which of the paper's printed numbers that reading produces."""
    from econ.methods.engine import life_table
    unknown = sorted(set(overrides) - set(SICK_SICKER_TIMEDEP_INPUTS))
    if unknown:
        raise ValueError(f"unknown Sick-Sicker input(s) {unknown}")
    p = {**SICK_SICKER_TIMEDEP_INPUTS, **overrides}
    lt = life_table("Total")
    a0 = int(p["age_start"])
    conv = (lambda r: r) if read_rates_as_probabilities else _prob
    p_hs1, p_s1h = conv(p["r_HS1"]), conv(p["r_S1H"])
    p_s1s2, p_s1s2_b = conv(p["r_S1S2"]), conv(p["r_S1S2"] * p["hr_S1S2_trtB"])

    def matrix(t: int, progression: float) -> list[list[float]]:
        mu = lt[a0 + t]
        p_hd, p_s1d, p_s2d = _prob(mu), _prob(mu * p["hr_S1"]), _prob(mu * p["hr_S2"])
        return [[(1 - p_hd) * (1 - p_hs1), (1 - p_hd) * p_hs1, 0.0, p_hd],
                [(1 - p_s1d) * p_s1h, (1 - p_s1d) * (1 - (p_s1h + progression)), (1 - p_s1d) * progression, p_s1d],
                [0.0, 0.0, 1 - p_s2d, p_s2d],
                [0.0, 0.0, 0.0, 1.0]]

    on = [0.0, 1.0, 1.0, 0.0]
    base_cost = [p["c_H"], p["c_S1"], p["c_S2"], p["c_D"]]
    base_util = [p["u_H"], p["u_S1"], p["u_S2"], p["u_D"]]
    util_a = [p["u_H"], p["u_trtA"], p["u_S2"], p["u_D"]]
    cost_moves = [[0.0, p["ic_HS1"], 0.0, p["ic_D"]], [0.0, 0.0, 0.0, p["ic_D"]], [0.0, 0.0, 0.0, p["ic_D"]], [0.0] * 4]
    util_moves = [[0.0, -p["du_HS1"], 0.0, 0.0], [0.0] * 4, [0.0] * 4, [0.0] * 4]
    arms = {
        "Standard of care": (p_s1s2, base_cost, base_util),
        "Strategy A": (p_s1s2, [c + p["c_trtA"] * o for c, o in zip(base_cost, on, strict=True)], util_a),
        "Strategy B": (p_s1s2_b, [c + p["c_trtB"] * o for c, o in zip(base_cost, on, strict=True)], base_util),
        "Strategy AB": (p_s1s2_b, [c + (p["c_trtA"] + p["c_trtB"]) * o for c, o in zip(base_cost, on, strict=True)], util_a),
    }
    out: dict[str, Any] = {"strategies": {}, "traces": {}, "inputs": p, "conservation_error": 0.0}
    for name, (progression, costs, utils) in arms.items():
        cohort = cs.Cohort(SICK_SICKER_STATES, [1.0, 0.0, 0.0, 0.0], lambda t, g=progression: matrix(t, g),
                           SICK_SICKER_INTRO_CYCLES, absorbing=("D",))
        sol = cs.solve(cohort, [
            cs.Outcome("cost", costs, transition_rewards=cost_moves, discount_rate=p["discount_costs"], within_cycle="simpson"),
            cs.Outcome("qaly", utils, transition_rewards=util_moves, discount_rate=p["discount_effects"], within_cycle="simpson")])
        out["strategies"][name] = {"cost": sol.totals["cost"], "qaly": sol.totals["qaly"]}
        out["traces"][name] = sol.trace
        out["conservation_error"] = max(out["conservation_error"], sol.conservation_error)
    out["first_matrix_soc"] = np.array(matrix(0, p_s1s2))
    out["incremental"] = incremental_analysis(out["strategies"])
    return out


def incremental_analysis(strategies: dict[str, dict[str, float]]) -> dict[str, Any]:
    """Dominance, extended dominance and the ICERs along the efficiency frontier, from the engine's own frontier function, with
    each increment (cost, QALYs, ICER) unrounded against the previous efficient strategy."""
    res = cost_effectiveness_frontier([{"name": n, "cost": v["cost"], "qaly": v["qaly"]} for n, v in strategies.items()])
    status = {x["name"]: ("ND" if x.get("status") == "efficient" else "D") for x in res["all_strategies"]}
    frontier = [x["name"] for x in res["frontier"]]
    rows = []
    for prev, cur in itertools.pairwise(frontier):
        d_cost = strategies[cur]["cost"] - strategies[prev]["cost"]
        d_qaly = strategies[cur]["qaly"] - strategies[prev]["qaly"]
        rows.append({"strategy": cur, "vs": prev, "cost": d_cost, "qaly": d_qaly,
                     "icer": d_cost / d_qaly if abs(d_qaly) > 1e-12 else math.nan})
    return {"status": status, "frontier": frontier, "increments": rows}


def round_to(x: float, places: int) -> float:
    """Round half away from zero at `places` decimals, the way a printed table rounds (not the banker's rounding of `round`)."""
    q = 10.0 ** places
    return float(math.floor(abs(x) * q + 0.5) / q * (1.0 if x >= 0 else -1.0))


def as_rows(trace: np.ndarray, n: int) -> list[list[float]]:
    return [[float(v) for v in row] for row in trace[:n]]


# ── DARTH Sick-Sicker, the probabilistic analysis of the introductory tutorial (A42, 2026-11-27) ──────────────────────────
#: Table 2's distributions, as printed: (input, family, the two parameters). `gamma_rate` is gamma(shape, rate) (the four annual rates),
#: `gamma_scale` is gamma(shape, scale) (the costs), `lognormal` is lognormal(meanlog, sdlog), `beta` is beta(shape1, shape2). c_D and u_D are
#: 0 and not drawn. The paper's PSA draws 1,000 parameter sets, each parameter independently. c_trtB's gamma(86.2, 150.8) has a mean of
#: $12,999, which is the paper's $13,000 and not Table 2's printed base case of $12,000.
SICK_SICKER_PSA_TABLE2: tuple[tuple[str, str, float, float], ...] = (
    ("r_HS1", "gamma_rate", 30.0, 200.0), ("r_S1H", "gamma_rate", 60.0, 120.0), ("r_S1S2", "gamma_rate", 84.0, 800.0),
    ("r_HD", "gamma_rate", 20.0, 10000.0),
    ("hr_S1", "lognormal", math.log(3.0), 0.01), ("hr_S2", "lognormal", math.log(10.0), 0.02),
    ("c_H", "gamma_scale", 100.0, 20.0), ("c_S1", "gamma_scale", 177.8, 22.5), ("c_S2", "gamma_scale", 225.0, 66.7),
    ("c_trtA", "gamma_scale", 73.5, 163.3),
    ("u_H", "beta", 200.0, 3.0), ("u_S1", "beta", 130.0, 45.0), ("u_S2", "beta", 230.0, 230.0), ("u_trtA", "beta", 300.0, 15.0),
    ("c_trtB", "gamma_scale", 86.2, 150.8), ("hr_S1S2_trtB", "lognormal", math.log(0.6), 0.02),
)
SICK_SICKER_PSA_DRAWS = 1000          # the paper's K (n_sim)


def printed_distribution_moments(family: str, a: float, b: float) -> tuple[float, float]:
    """The mean and standard deviation of one printed distribution, from its parameters (the formulas of the family, nothing fitted)."""
    if family == "gamma_rate":
        return a / b, math.sqrt(a) / b
    if family == "gamma_scale":
        return a * b, math.sqrt(a) * b
    if family == "beta":
        return a / (a + b), math.sqrt(a * b / ((a + b) ** 2 * (a + b + 1.0)))
    if family == "lognormal":                                  # meanlog a, sdlog b: the registry's convention, median exp(a)
        median = math.exp(a)
        return median * math.exp(b * b / 2.0), median * math.sqrt((math.exp(b * b) - 1.0) * math.exp(b * b))
    raise ValueError(f"unknown family {family!r}")


def sick_sicker_psa_parameters():
    """Table 2's inputs as registry `Param` records, each written as the value and standard error that give the printed shape through
    `params.draw` (gamma: shape (value / se)^2 and scale value / shape; beta: the shape pair whose mean and variance these are; lognormal:
    median `value`, sdlog se / value), so the registry's own drawing reproduces the paper's distributions."""
    from econ.parameters import params as ep
    cite = "PMID 35770931"
    out = []
    for key, family, a, b in SICK_SICKER_PSA_TABLE2:
        if family == "gamma_rate":
            value, se, dist = a / b, math.sqrt(a) / b, "gamma"
        elif family == "gamma_scale":
            value, se, dist = a * b, math.sqrt(a) * b, "gamma"
        elif family == "beta":
            value, se, dist = a / (a + b), math.sqrt(a * b / ((a + b) ** 2 * (a + b + 1.0))), "beta"
        else:
            value, se, dist = math.exp(a), b * math.exp(a), "lognormal"
        out.append(ep.Param(key, value, "per year" if key.startswith("r_") else "model input", "published", citation=cite,
                            source="Alarid-Escudero et al. 2023, Table 2", dist=dist, se=se))
    return tuple(out)


def sick_sicker_intro_psa(n: int = SICK_SICKER_PSA_DRAWS, seed: int | None = None):
    """The introductory tutorial's probabilistic analysis: `n` draws of Table 2's distributions, the four strategies' cost and QALYs on each
    (`sick_sicker_intro`, treatment B's cost drawn from its own gamma), as a `cohort_psa.PsaResult`."""
    from econ.methods import cohort_psa as psa

    def model(draw):
        return {name: (v["cost"], v["qaly"]) for name, v in sick_sicker_intro(**draw)["strategies"].items()}

    return psa.run_psa(model, sick_sicker_psa_parameters(), n=n, seed=seed)


def sick_sicker_psa_regions(result, grid) -> list[dict[str, Any]]:
    """For each willingness to pay of `grid`: the strategy with the highest probability of being cost-effective and the one with the highest
    expected net monetary benefit (the two readings the paper's Figure 5 text states)."""
    rows = []
    for row in result.ceac(grid):
        prob = row["probability"]
        rows.append({"wtp": row["wtp"], "highest_probability": max(prob, key=prob.get), "highest_expected_nmb": row["best_expected"]})
    return rows
