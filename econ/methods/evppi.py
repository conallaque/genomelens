# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""EVPPI by regression on the PSA's own draws: what resolving one sampled parameter would be worth (L1-04, 2026-11-19).

Layer: L1 economics (methods). Input: the draws `econ.methods.engine.run_psa` keeps (`keep_draws=True`), each iteration's
incremental cost and QALYs and the parameter values it sampled. Consumer: `econ.methods.decision.analyze_decision_layer`.

METHOD. Strong and Oakley's one-level estimator of single-parameter EVPPI (Med Decis Making 2013;33(6):755-766, PMID
23275450): sort the PSA draws by the parameter of interest, estimate the expected incremental net monetary benefit
(INMB) along that order, g(phi) = E[INMB | phi], and take, for the two-option decision of acting versus not (the
comparator's net benefit is zero in every draw),

    EVPPI(phi) = mean(max(0, g_hat)) - max(0, mean(g_hat)).

The 2013 paper averages blocks of adjacent sorted draws. Here the smoother is a penalized cubic regression spline on the
draws' ranks (equally spaced knots, a second-difference penalty), its smoothness chosen by generalized cross-validation:
the one-parameter case of the generalized additive model of Strong, Oakley and Brennan (Med Decis Making
2014;34(3):311-326, PMID 24246566). It needs no block count, and a parameter that does not move INMB gets a near-straight
fit through noise, so its EVPPI is near zero rather than the positive floor that block maxima of noise leave. The rank is
one-to-one with the parameter, so conditioning on one is conditioning on the other.

ONE ACCOUNT. EVPI is computed from the same INMB draws (`econ.methods.decision.evpi`, basis "psa_draws"), and mean(g_hat)
equals the draws' mean (constants are unpenalized), so EVPPI <= EVPI up to the smoother's error. That is checked against
the bootstrap standard error, never clamped.

STANDARD ERROR. A nonparametric bootstrap of the PSA iterations, resampled with replacement and refitted at the
smoothness the full sample chose. It measures Monte Carlo and regression noise, not structural uncertainty.

NOT HERE. Parameters the PSA holds fixed (`dist="fixed"`: the discount rate, the horizon, the list prices) have no draws
to regress on: `not_sampled` lists them as not sampled, never as $0, and points to the register's scenarios where one
varies them. Multi-parameter EVPPI for the groups that share a citation (`uncertainty_register.correlation_groups`) is
not computed: the largest group has 13 parameters, which needs Strong 2014's GAM with interaction terms or a Gaussian
process, and an additive spline-plus-ridge stand-in would drop the interactions through which such parameters act
(risk x effect x cost), understating the group's value.
"""
from __future__ import annotations

import logging
from collections.abc import Sequence

import numpy as np

from econ.parameters import params as ep
from econ.parameters.params import DEFAULT_SEED

__all__ = ["N_BOOTSTRAP", "SOURCE", "from_psa_draws", "not_sampled", "single"]

SOURCE = ("Strong M, Oakley JE. An efficient method for computing single-parameter partial expected value of perfect "
          "information. Med Decis Making 2013;33(6):755-766 (PMID 23275450); smoother: Strong M, Oakley JE, Brennan A, "
          "Med Decis Making 2014;34(3):311-326 (PMID 24246566)")
METHOD = ("single-parameter EVPPI by regression on the PSA's own draws: INMB smoothed along each parameter's sorted draws "
          "(penalized cubic regression spline on the ranks, smoothness by generalized cross-validation); standard error "
          "from a bootstrap of the draws")

#: Bootstrap resamples for the standard error.
N_BOOTSTRAP = 200
#: Equal segments of the rank scale: 13 cubic B-splines, as many as a GAM smooth's default basis.
N_SEGMENTS = 10
#: The smoothing grid, as powers of ten around the scale where penalty and fit weigh the same.
_LOG_LAMBDA = np.linspace(-6.0, 8.0, 57)
#: Fewer distinct draws than this cannot carry a smooth, so the parameter is reported as not varying.
_MIN_DISTINCT = 8

_log = logging.getLogger(__name__)


def _inmb(cost: Sequence[float], qaly: Sequence[float], wtp: float) -> np.ndarray:
    out: np.ndarray = np.asarray(qaly, dtype=float) * float(wtp) - np.asarray(cost, dtype=float)
    return out


def _evpi(y: np.ndarray) -> float:
    return float(np.maximum(y, 0.0).mean() - max(0.0, float(y.mean())))


def _basis(x: np.ndarray) -> np.ndarray:
    """Cubic B-splines on the draws' ranks: equally spaced knots extended past [0, 1], so the basis sums to one there."""
    from scipy.interpolate import BSpline
    from scipy.stats import rankdata
    u = (rankdata(x, method="average") - 0.5) / len(x)
    t = np.arange(-3, N_SEGMENTS + 4) / N_SEGMENTS
    out: np.ndarray = BSpline.design_matrix(u, t, 3).toarray()
    return out


def single(x_draws: Sequence[float] | np.ndarray, inmb: Sequence[float] | np.ndarray, *,
           counts: np.ndarray | None = None) -> dict:
    """EVPPI of one parameter from its draws and the INMB draws of the same iterations.

    `counts`: bootstrap resamples as an (n_boot, n) matrix of how often each iteration is drawn (None: no standard error).
    Returns {"evppi", "se", "edf", "varies"}; `edf` is the smoother's effective degrees of freedom (2 is a straight line)."""
    x, y = np.asarray(x_draws, dtype=float), np.asarray(inmb, dtype=float)
    n = len(y)
    if len(np.unique(x)) < _MIN_DISTINCT:
        return {"evppi": 0.0, "se": 0.0, "edf": None, "varies": False}
    B = _basis(x)
    k = B.shape[1]
    D = np.diff(np.eye(k), n=2, axis=0)
    P = D.T @ D                      # second differences: constants and straight lines are unpenalized
    BtB, Bty, yty = B.T @ B, B.T @ y, float(y @ y)
    scale = np.trace(BtB) / np.trace(P)
    best: tuple | None = None
    for lam in scale * 10.0 ** _LOG_LAMBDA:
        A = BtB + lam * P
        try:
            beta = np.linalg.solve(A, Bty)
            edf = float(np.trace(np.linalg.solve(A, BtB)))
        except np.linalg.LinAlgError:
            continue
        rss = max(0.0, yty - 2.0 * float(beta @ Bty) + float(beta @ BtB @ beta))
        gcv = n * rss / max(1e-12, (n - edf)) ** 2
        if best is None or gcv < best[0]:
            best = (gcv, lam, beta, edf)
    if best is None:
        return {"evppi": 0.0, "se": None, "edf": None, "varies": True}
    _gcv, lam, beta, edf = best
    g = B @ beta
    out = {"evppi": float(np.maximum(g, 0.0).mean() - max(0.0, float(g.mean()))), "se": None, "edf": round(edf, 2),
           "varies": True}
    if counts is not None and len(counts):
        W = np.asarray(counts, dtype=float)
        BtWB = np.einsum("bn,ni,nj->bij", W, B, B, optimize=True)
        BtWy = W @ (B * y[:, None])
        betas = np.linalg.solve(BtWB + lam * P, BtWy[..., None])[..., 0]
        G = betas @ B.T
        ev_b = (W * np.maximum(G, 0.0)).sum(axis=1) / n - np.maximum((W * G).sum(axis=1) / n, 0.0)
        out["se"] = float(ev_b.std(ddof=1)) if len(ev_b) > 1 else None
    return out


def from_psa_draws(draws: dict | None, *, wtp: float, parameters: Sequence[str] | None = None,
                   n_bootstrap: int = N_BOOTSTRAP, seed: int | None = None) -> dict:
    """Single-parameter EVPPI for each sampled parameter, read from the PSA's own draws.

    `draws`: run_psa's kept draws, {"cost", "qaly", "params"}; `parameters`: the keys to score (default: every key the first
    iteration's draw carries). Rows are sorted by EVPPI, each with its bootstrap standard error, its share of the EVPI of the
    same draws (unclamped) and whether it is within that EVPI plus one standard error."""
    params = list((draws or {}).get("params") or [])
    cost, qaly = list((draws or {}).get("cost") or []), list((draws or {}).get("qaly") or [])
    if not params or len(params) != len(cost) or len(cost) != len(qaly):
        return {"available": False, "reason": "no PSA draws with their sampled parameter values"}
    y = _inmb(cost, qaly, wtp)
    n = len(y)
    evpi = _evpi(y)
    rng = np.random.default_rng(DEFAULT_SEED if seed is None else seed)
    counts = (rng.multinomial(n, np.full(n, 1.0 / n), size=int(n_bootstrap)).astype(float)
              if n_bootstrap and n_bootstrap > 1 else None)
    keys = list(parameters) if parameters is not None else list(params[0])
    rows = []
    for key in keys:
        if not all(key in p for p in params):
            continue
        r = single([float(p[key]) for p in params], y, counts=counts)
        par = ep.PARAMS.get(key)
        se = r["se"]
        rows.append({
            "parameter": key, "tier": getattr(par, "tier", ""), "units": getattr(par, "units", ""), "sampled": True,
            "evppi_per_person": round(r["evppi"]), "evppi_per_person_exact": r["evppi"],
            "se": None if se is None else round(se, 2),
            # UNCLAMPED (L1-04): an estimate above EVPI is reported as one, and the bound below says whether it is noise
            "share_of_evpi": round(r["evppi"] / evpi, 3) if evpi > 0 else None,
            "within_evpi": bool(r["evppi"] <= evpi + (se or 0.0) + 1e-9),
            "edf": r["edf"], "varies_in_draws": r["varies"]})
    rows.sort(key=lambda r: -r["evppi_per_person_exact"])
    return {"available": True, "method": METHOD, "source": SOURCE, "n_draws": n,
            "n_bootstrap": int(n_bootstrap) if counts is not None else 0,
            "evpi_per_person_exact": evpi, "rows": rows,
            "bound_holds": all(r["within_evpi"] for r in rows),
            "groups": ("not computed: groups of parameters that share a citation need a multi-parameter regression with "
                       "interaction terms (Strong 2014's GAM or a Gaussian process); see econ.methods.evppi")}


def not_sampled(sampled: Sequence[str]) -> list[dict]:
    """The registry parameters with a range that the PSA holds fixed, listed as not sampled (never $0).

    The willingness-to-pay threshold is left out: it is the decision-maker's own, not an uncertain fact a study could
    resolve, and the acceptability curve varies it. Each row names the register's scenarios that vary it, if any."""
    from econ.methods import uncertainty_register as _ureg
    try:
        scen = _ureg.scenarios(_ureg.load())
    except Exception as e:      # the register is optional here: without it no scenario is named, and the log says why
        _log.warning("EVPPI not-sampled list: the uncertainty register could not be read (%r); no scenario is named", e)
        scen = []
    done = set(sampled)
    out = []
    for p in ep.PARAMS.values():
        if (p.key in done or p.key == "wtp_per_qaly" or p.low is None or p.high is None
                or float(p.low) == float(p.high)):
            continue
        ids = [s["id"] for s in scen if p.key in (s.get("overrides") or {})]
        out.append({"parameter": p.key, "tier": p.tier, "units": p.units, "sampled": False,
                    "evppi_per_person": None, "scenarios": ids,
                    "status": "not sampled: see the scenarios" if ids else "not sampled: held at its point"})
    return out
