# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Probabilistic sensitivity analysis over the general cohort solver, drawing from the parameter registry (A41, 2026-11-27).

Layer: L2 engine (`econ/methods/`). `cohort_solver.solve` runs one cohort model on one set of inputs. A decision needs the
answer to "how sure are we?": the inputs are uncertain, so this module draws them, runs every strategy on each draw, and
reports what the draws say: the spread of each strategy's cost and effect, the acceptability curve, the expected value of
perfect information and the draws in the form `evppi.from_psa_draws` reads.

WHERE THE UNCERTAINTY COMES FROM. A parameter is a `econ.parameters.params.Param`: a registered one (`params.get(key)`) or
one a published model supplies (a `Param` that is not registered, with its own distribution). Each is drawn by the registry's
own `params.draw`, so the conventions are the registry's: beta for a probability or a utility, gamma for a cost, lognormal for
a ratio, the standard error read from `se` or from `(high - low) / 3.92`, no clamp. A parameter the registry would hold fixed
(no distribution, or a distribution with no `se` and no range: `params.sampleable`) is held fixed here too and listed in
`held_fixed`: a fixed value is not an uncertain one, and the result says which inputs did not vary. Every drawn parameter's tier
and citation travel with the result (`provenance`), so a PSA over a model says which of its inputs were sourced.

COMMON RANDOM NUMBERS. One draw of the parameters is made per iteration and every strategy is run on it, so the strategies are
compared on the same state of the world; the incremental figures are not inflated by independent noise. The stream is
`random.Random(seed)`, drawn in the order the parameters are given, exactly as `params.sample_all` draws it.

WHAT IT DOES NOT DO. It does not choose the model: the caller's function maps one draw to each strategy's discounted cost and
effect (typically `cohort_solver.solve`). It does not correlate parameters (the registry draws them independently), and it does
not decide the willingness to pay, which is the decision-maker's: the acceptability curve varies it. EVPPI for groups of
parameters is not computed; `evppi_draws` hands the draws of a pair of strategies to `econ.methods.evppi`, which scores each
parameter alone.

The expected value of perfect information is computed without a regression, as `mean(max_s NMB_s) - max_s mean(NMB_s)` over the
same draws, which is never negative in the draws themselves; its Monte Carlo standard error is the standard error of the mean of
the per-draw gain over the strategy that is best on average.
"""
from __future__ import annotations

import math
import random
from collections.abc import Callable, Mapping, Sequence
from dataclasses import dataclass, field
from typing import Any

import numpy as np

from econ.methods.frontier import cost_effectiveness_frontier
from econ.parameters import params as ep

DEFAULT_SEED = ep.DEFAULT_SEED

#: One draw of the parameters in, each strategy's (discounted cost, discounted effect) out.
Model = Callable[[Mapping[str, float]], Mapping[str, tuple[float, float]]]


class PsaError(ValueError):
    """A probabilistic analysis that cannot be run, or a model that did not answer as it must."""


def varies(param: ep.Param) -> bool:
    """Whether the registry's rule lets this parameter vary: a distribution it can draw from, with an `se` or a range.

    The same predicate as `params.sampleable`, for a parameter that is not registered; a test holds the two equal on every
    registered parameter."""
    return (param.dist in ("beta", "gamma", "lognormal")
            and (param.se is not None or (param.low is not None and param.high is not None)))


def registry_parameters(keys: Sequence[str]) -> tuple[ep.Param, ...]:
    """The registered parameters named by `keys`, in that order; an unknown key is refused by the registry."""
    return tuple(ep.get(k) for k in keys)


def draw_parameters(parameters: Sequence[ep.Param], n: int, seed: int | None = None) -> list[dict[str, float]]:
    """`n` joint draws, one dict per iteration, by the registry's `params.draw` from `random.Random(seed)`.

    A parameter that does not vary is returned at its value (`params.draw` returns it without using the stream)."""
    if n < 2:
        raise PsaError("a probabilistic analysis needs at least 2 draws")
    keys = [p.key for p in parameters]
    if len(set(keys)) != len(keys):
        raise PsaError(f"a parameter is named twice: {sorted({k for k in keys if keys.count(k) > 1})}")
    rng = random.Random(DEFAULT_SEED if seed is None else seed)
    return [{p.key: ep.draw(rng, p) for p in parameters} for _ in range(n)]


@dataclass(frozen=True)
class PsaResult:
    """The draws and what they say. `cost` and `effect` are (n draws, n strategies); `draws[i]` made row i."""

    strategies: tuple[str, ...]
    n: int
    seed: int
    cost: np.ndarray
    effect: np.ndarray
    draws: tuple[dict[str, float], ...]
    parameters: tuple[ep.Param, ...]
    held_fixed: tuple[str, ...]
    _index: dict[str, int] = field(default_factory=dict, init=False, repr=False, compare=False)

    def __post_init__(self) -> None:
        object.__setattr__(self, "_index", {s: i for i, s in enumerate(self.strategies)})

    # ── what the parameters were ───────────────────────────────────────────────�
    def provenance(self) -> dict[str, dict[str, Any]]:
        """Each parameter's tier, citation, distribution and whether it varied, as the registry holds it."""
        return {p.key: {"tier": p.tier, "citation": p.citation, "dist": p.dist, "value": p.value, "se": p.se, "low": p.low,
                        "high": p.high, "varied": p.key not in self.held_fixed} for p in self.parameters}

    # ── the draws ───────────────────────────────────────────────────────────────
    def nmb(self, wtp: float) -> np.ndarray:
        """Net monetary benefit per draw and strategy: `wtp * effect - cost`, in the units of the model."""
        if not math.isfinite(wtp) or wtp < 0:
            raise PsaError("the willingness to pay must be a finite number that is not negative")
        return wtp * self.effect - self.cost

    def summary(self) -> dict[str, dict[str, float]]:
        """Mean, standard deviation, 95% interval of the draws and the Monte Carlo standard error of the mean, per strategy."""
        out: dict[str, dict[str, float]] = {}
        for s, i in self._index.items():
            row: dict[str, float] = {}
            for name, x in (("cost", self.cost[:, i]), ("effect", self.effect[:, i])):
                sd = float(x.std(ddof=1))
                row.update({f"{name}_mean": float(x.mean()), f"{name}_sd": sd, f"{name}_lo": float(np.percentile(x, 2.5)),
                            f"{name}_hi": float(np.percentile(x, 97.5)), f"{name}_mc_se": sd / math.sqrt(self.n)})
            out[s] = row
        return out

    def frontier(self, wtp: float) -> dict:
        """The efficient frontier and the incremental ratios on the strategies' MEAN cost and effect (dominance as the engine rules it)."""
        means = self.summary()
        return cost_effectiveness_frontier(
            [{"name": s, "cost": means[s]["cost_mean"], "qaly": means[s]["effect_mean"]} for s in self.strategies], wtp=wtp)

    def ceac(self, wtp_grid: Sequence[float]) -> list[dict[str, Any]]:
        """For each willingness to pay: the share of draws in which each strategy has the highest net benefit.

        A tie shares the draw equally among the tied strategies, so the probabilities sum to 1 at every threshold. `best_expected`
        is the strategy with the highest expected net benefit there (the acceptability frontier)."""
        rows = []
        for w in wtp_grid:
            nmb = self.nmb(w)
            top = nmb == nmb.max(axis=1, keepdims=True)
            share = (top / top.sum(axis=1, keepdims=True)).mean(axis=0)
            rows.append({"wtp": float(w), "probability": {s: float(share[i]) for s, i in self._index.items()},
                         "best_expected": self.strategies[int(nmb.mean(axis=0).argmax())]})
        return rows

    def evpi(self, wtp: float) -> dict[str, Any]:
        """The expected value of perfect information per person at `wtp`: `mean(max_s NMB) - max_s mean(NMB)`, with its standard error."""
        nmb = self.nmb(wtp)
        best = int(nmb.mean(axis=0).argmax())
        gain = nmb.max(axis=1) - nmb[:, best]
        return {"wtp": float(wtp), "evpi": float(gain.mean()), "se": float(gain.std(ddof=1)) / math.sqrt(self.n),
                "best_expected": self.strategies[best], "share_of_draws_where_it_is_not_best": float((gain > 0).mean())}

    def evppi_draws(self, reference: str, comparator: str) -> dict[str, list]:
        """The draws of a pair of strategies in the form `econ.methods.evppi.from_psa_draws` reads: the comparator's cost and effect
        over the reference's, per iteration, with the parameter values that made it."""
        r, c = self._index[reference], self._index[comparator]
        return {"cost": (self.cost[:, c] - self.cost[:, r]).tolist(), "qaly": (self.effect[:, c] - self.effect[:, r]).tolist(),
                "params": [dict(d) for d in self.draws]}


def run_psa(model: Model, parameters: Sequence[ep.Param], *, n: int = 1000, seed: int | None = None) -> PsaResult:
    """Draw the parameters `n` times, run `model` on each draw, and return the draws and their summaries.

    `model(draw)` returns `{strategy: (cost, effect)}` for one draw (a dict of parameter key to value) and must name the same
    strategies every time with finite numbers; anything else is refused with the iteration. The first iteration fixes the order of
    the strategies."""
    seed_used = DEFAULT_SEED if seed is None else int(seed)
    draws = draw_parameters(parameters, n, seed_used)
    rows: list[Mapping[str, tuple[float, float]]] = []
    names: tuple[str, ...] = ()
    for i, d in enumerate(draws):
        out = model(d)
        if i == 0:
            names = tuple(out)
            if len(names) < 2:
                raise PsaError("a decision needs at least two strategies")
        elif set(out) != set(names):
            raise PsaError(f"iteration {i} named strategies {sorted(out)}, not {sorted(names)}")
        for s in names:
            c, e = out[s]
            if not (math.isfinite(c) and math.isfinite(e)):
                raise PsaError(f"iteration {i}, strategy {s!r}: cost {c!r} and effect {e!r} must be finite")
        rows.append(out)
    cost = np.array([[row[s][0] for s in names] for row in rows], dtype=float)
    effect = np.array([[row[s][1] for s in names] for row in rows], dtype=float)
    return PsaResult(strategies=names, n=n, seed=seed_used, cost=cost, effect=effect, draws=tuple(draws),
                     parameters=tuple(parameters), held_fixed=tuple(p.key for p in parameters if not varies(p)))
