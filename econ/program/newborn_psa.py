# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Probabilistic sensitivity analysis and the value of information for the eight newborn-screening models (P2.4, 2026-12-01).

Status: used by tools only; not on the production path (`validation/production_reachability.json`).

Layer: L2 economics, program level, beside the eight models it draws (`newborn_mcad`, `newborn_sma`, `newborn_pompe`, `newborn_krabbe`,
`newborn_xald`, `newborn_pku`, `newborn_cf`, `newborn_scid`). The distributions live in `newborn_psa_inputs`; this module samples them, runs
each model's arms and reads the decision quantities from the draws. The MSUD model (`newborn_iem`) has no PSA of its own, so the machinery
reused is the engine's: the two-option EVPI of `econ.methods.decision.evpi` and single-parameter EVPPI by regression on the draws
(`econ.methods.evppi.single`, Strong and Oakley 2013 with the 2014 spline smoother and a bootstrap standard error).

ONE DRAW, EVERY ARM. Iteration i draws one value of every sampled input, p_i, and runs all four arms on it (common random numbers), so a
difference between arms carries only the uncertainty that differs between them.

THE SCREENING DECISION is A1 (today's screen) against A0 (no screening), two options, at the engine's lambda (registry `wtp_per_qaly`, D-038):
    INMB_i = (lambda x DQ_i - DC_i) / N                         per birth, N = 100,000
    P(cost-effective) = share of draws with INMB_i > 0           (also at the project's four thresholds)
    EVPI = mean(max(0, INMB_i)) - max(0, mean(INMB_i))           per birth; x 3,628,934 US births (2024) per annual cohort
    EVPPI(phi) = mean(max(0, g(phi_i))) - max(0, mean(g(phi_i)))  g = E[INMB | phi], the spline fit on phi's sorted draws
A per-cohort EVPI is one year's births, undiscounted, and is an upper bound on what research resolving every input could be worth for that year.

THE GENOME DECISIONS (A2 in place of the screen, A3 added to it, each against A1) are not priced: the genome's price is never charged, so the
draws give the distribution of its break-even price per birth, B_i = INMB_i(A vs A1). Its EVPI and EVPPI are read at a genome price equal to the
mean break-even, where the decision is closest to even (INMB_i - mean(B)); at any other price the expected loss is smaller.

NOT HERE. Correlations between inputs that share a source are not drawn (each input is independent, as in the engine's pediatric PSA), so a
group EVPPI is not computed (`econ.methods.evppi` says why). Inputs held fixed are listed with their reason, never as $0.
"""
from __future__ import annotations

import importlib
from functools import cache
from typing import Any

import numpy as np

from econ.methods import evppi as _evppi
from econ.program import newborn_fp as _fp
from econ.program import newborn_psa_inputs as _dists

LABEL = "Research model: probabilistic sensitivity analysis over the newborn models' inputs; not a finding about any person"
MODELS = ("mcad", "sma", "pompe", "krabbe", "xald", "pku", "cf", "scid")
NAMES = {"mcad": "MCAD deficiency", "sma": "Spinal muscular atrophy", "pompe": "Pompe disease (infantile onset)", "krabbe": "Krabbe disease (infantile)",
         "xald": "X-linked adrenoleukodystrophy", "pku": "Phenylketonuria", "cf": "Cystic fibrosis", "scid": "Severe combined immunodeficiency"}
US_BIRTHS = 3_628_934
US_BIRTHS_CITE = "CDC NCHS Data Brief 535 (2025), Births in the United States, 2024: 3,628,934 births (registry citation web:cdc-nchs-births-2024)"
N_DRAWS = 10_000
SEED = 20261201
N_BOOTSTRAP = 200
GENOME = (("A2_vs_A1", "A2", "A1"), ("A3_vs_A1", "A3", "A1"))


def module(model: str) -> Any:
    return importlib.import_module(f"econ.program.newborn_{model}")


def draw_inputs(model: str, n: int, seed: int) -> tuple[list[dict[str, Any]], dict[str, np.ndarray], list[dict[str, str]], list[dict[str, str]]]:
    """n override dicts (one per iteration), the scalar summary of each sampled input per draw (for EVPPI), and the sampled and fixed rows."""
    mod = module(model)
    table = _dists.table(model)
    rng = np.random.default_rng(seed)
    overrides: list[dict[str, Any]] = [{} for _ in range(n)]
    columns: dict[str, np.ndarray] = {}
    sampled, fixed = [], []
    for inp in mod.inputs():
        d = table.get(inp.key)
        if d is None or d.kind == "fixed":
            fixed.append({"key": inp.key, "label": inp.label, "reason": d.basis if d is not None else "not listed"})
            continue
        values, summaries = d.draw(inp.value, rng, n, inp.key)
        for i, v in enumerate(values):
            overrides[i][inp.key] = v
        columns.update(summaries)
        sampled.append({"key": inp.key, "label": inp.label, "kind": d.describe(), "provenance": d.provenance, "basis": d.basis})
    return overrides, columns, sampled, fixed


def _summary(x: np.ndarray, deterministic: float) -> dict[str, float]:
    return {"deterministic": deterministic, "mean": float(x.mean()), "median": float(np.median(x)), "p2_5": float(np.percentile(x, 2.5)),
            "p97_5": float(np.percentile(x, 97.5))}


def _evpi_se(y: np.ndarray, counts: np.ndarray | None) -> float | None:
    if counts is None:
        return None
    n = len(y)
    pos = (counts * np.maximum(y, 0.0)).sum(axis=1) / n
    mean = (counts * y).sum(axis=1) / n
    return float((pos - np.maximum(mean, 0.0)).std(ddof=1))


def _evppi_rows(columns: dict[str, np.ndarray], y: np.ndarray, counts: np.ndarray | None, evpi: float) -> list[dict[str, Any]]:
    rows = []
    for name, x in columns.items():
        r = _evppi.single(x, y, counts=counts)
        rows.append({"input": name, "evppi_per_birth": r["evppi"], "se": r["se"], "share_of_evpi": (r["evppi"] / evpi) if evpi > 0 else None,
                     "evppi_us_cohort": r["evppi"] * US_BIRTHS, "varies": r["varies"], "edf": r["edf"]})
    rows.sort(key=lambda r: -r["evppi_per_birth"])
    return rows


def _decision(y: np.ndarray, deterministic: float, columns: dict[str, np.ndarray], counts: np.ndarray | None) -> dict[str, Any]:
    evpi = float(np.maximum(y, 0.0).mean() - max(0.0, float(y.mean())))
    return {"inmb_per_birth": _summary(y, deterministic), "prob_positive": float((y > 0).mean()), "evpi_per_birth": evpi, "evpi_se": _evpi_se(y, counts),
            "evpi_us_cohort": evpi * US_BIRTHS, "expected_loss": {"act": float(np.maximum(-y, 0.0).mean()), "not_act": float(np.maximum(y, 0.0).mean())},
            "evppi": _evppi_rows(columns, y, counts, evpi)}


FP_COLUMN = "fp_per_parent"
FP_DIST = _dists.gamma_range(0.0, _fp.PER_PARENT_HIGH, _dists.E, "QALY loss per false positive, one parent: base 0.0005 (" + _fp.CITE + "); range 0 to 0.0075 read as a 95% interval; " + _fp.FLAG)


def draw_fp(n: int, seed: int) -> np.ndarray:
    """The value per false positive for each draw: Gamma, mean 0.0005, SD (0.0075 - 0) / 3.92 (its own stream, so no other input's draws move)."""
    values, _ = FP_DIST.draw(_fp.PER_PARENT, np.random.default_rng(seed + 2), n, FP_COLUMN)
    return np.asarray(values, dtype=float)


@cache
def run(model: str, n: int = N_DRAWS, seed: int = SEED, n_bootstrap: int = N_BOOTSTRAP) -> dict[str, Any]:
    """The PSA of one model: the screening decision (A1 vs A0) and the genome's break-even price (A2 and A3 vs A1), per birth and per US cohort."""
    mod = module(model)
    overrides, columns, sampled, fixed = draw_inputs(model, n, seed)
    wtp = float(mod.val("wtp"))
    N = float(mod.N)
    arms = list(mod.ARMS)
    q = np.empty((n, len(arms)))
    c = np.empty((n, len(arms)))
    fpv = draw_fp(n, seed)
    columns[FP_COLUMN] = fpv
    sampled.append({"key": FP_COLUMN, "label": "QALY loss per false positive (parents), P2.6", "kind": FP_DIST.describe(), "provenance": FP_DIST.provenance,
                    "basis": FP_DIST.basis})
    for i, p in enumerate(overrides):
        for j, a in enumerate(arms):
            r = mod.arm(a, p)
            q[i, j], c[i, j] = r["qalys"] - _fp.extra_qalys(model, r, float(fpv[i]), 1, p), r["cost"]
    base = {a: {**mod.arm(a), "qalys": mod.arm(a)["qalys"] - _fp.extra_qalys(model, mod.arm(a))} for a in arms}
    ix = {a: j for j, a in enumerate(arms)}

    def inmb(a: str, b: str, lam: float = wtp) -> np.ndarray:
        out: np.ndarray = (lam * (q[:, ix[a]] - q[:, ix[b]]) - (c[:, ix[a]] - c[:, ix[b]])) / N
        return out

    def det(a: str, b: str, lam: float = wtp) -> float:
        return float((lam * (base[a]["qalys"] - base[b]["qalys"]) - (base[a]["cost"] - base[b]["cost"])) / N)

    rng = np.random.default_rng(seed + 1)
    counts = rng.multinomial(n, np.full(n, 1.0 / n), size=n_bootstrap).astype(float) if n_bootstrap > 1 else None
    screen = _decision(inmb("A1", "A0"), det("A1", "A0"), columns, counts)
    screen["comparison"] = "A1_vs_A0"
    screen["prob_ce_at"] = {f"{int(t):d}": float((inmb("A1", "A0", t) > 0).mean()) for t in mod.THRESHOLDS}
    dq = (q[:, ix["A1"]] - q[:, ix["A0"]]) / N
    dc = (c[:, ix["A1"]] - c[:, ix["A0"]]) / N
    screen["delta_qalys_per_birth"] = _summary(dq, float((base["A1"]["qalys"] - base["A0"]["qalys"]) / N))
    screen["delta_cost_per_birth"] = _summary(dc, float((base["A1"]["cost"] - base["A0"]["cost"]) / N))
    genome = {}
    for name, a, b in GENOME:
        y = inmb(a, b)
        at_mean = _decision(y - float(y.mean()), det(a, b) - float(y.mean()), columns, counts)
        genome[name] = {"breakeven_per_birth": _summary(y, det(a, b)), "prob_breakeven_positive": float((y > 0).mean()),
                        "at_price": float(y.mean()), "evpi_per_birth": at_mean["evpi_per_birth"], "evpi_se": at_mean["evpi_se"],
                        "evpi_us_cohort": at_mean["evpi_us_cohort"], "evppi": at_mean["evppi"]}
    return {"label": LABEL, "model": model, "name": NAMES[model], "n_draws": n, "seed": seed, "n_bootstrap": n_bootstrap, "wtp": wtp, "thresholds": mod.THRESHOLDS,
            "us_births": US_BIRTHS, "us_births_cite": US_BIRTHS_CITE, "sampled": sampled, "fixed": fixed, "screen": screen, "genome": genome,
            "method": _evppi.METHOD, "source": _evppi.SOURCE,
            "false_positive_burden": {"per_parent_base": _fp.PER_PARENT, "cite": _fp.CITE, "flag": _fp.FLAG,
                                      "referrals_per_100k": {a: _fp.arms(model)[a]["fp_referrals_per_100k"] for a in arms},
                                      "breakeven_per_family_a1_vs_a0": _fp.breakeven_per_parent(model, "A1", "A0")},
            "independence": "inputs are drawn independently; inputs sharing a source are not correlated, and no group EVPPI is computed"}


def run_all(n: int = N_DRAWS, seed: int = SEED) -> dict[str, dict[str, Any]]:
    return {m: run(m, n, seed) for m in MODELS}


__all__ = ["GENOME", "LABEL", "MODELS", "NAMES", "N_BOOTSTRAP", "N_DRAWS", "SEED", "US_BIRTHS", "US_BIRTHS_CITE", "draw_inputs", "module", "run", "run_all"]
