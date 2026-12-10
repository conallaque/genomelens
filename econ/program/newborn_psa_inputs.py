# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The distribution of every uncertain input of the eight newborn-screening models, labeled, with its basis (P2.4, 2026-12-01).

Status: used by tools only; not on the production path (`validation/production_reachability.json`).

Layer: L2 economics, program level; read by `newborn_psa`. Every distribution is centered on the model's own base value (a restated cost keeps
its 2026 dollars; a printed range is rescaled by the model's value over the paper's), so a PSA's mean moves from the deterministic value only
through the models' own nonlinearity.

THE RULES, one per kind of evidence, each row saying which it used:
  a source prints a distribution        that distribution, re-centered on the base value             label: Published
  a source prints a range or a 95% CI   Beta (probabilities, utilities) or Gamma (costs, years) with
                                        mean = base and SD = (high - low) / 3.92                     label: Derived from published
  a source prints counts (k of n)       Beta(k + 1/2, n - k + 1/2), Jeffreys, re-centered on the
                                        base; Dirichlet on counts                                     label: Calculated from published data
  a source prints a point value only    ESTIMATED: Gamma with a coefficient of variation of 25% for a cost or a span of years
                                        (40% for a cost transferred from another country's system); Beta with an effective
                                        sample size of 100 for a published probability, 30 for an estimated one;
                                        Gamma with a coefficient of variation of 25% for a rare per-birth rate;
                                        Dirichlet with a concentration of 100 (published) or 30 (estimated) for shares;
                                        a common Gamma multiplier for a tuple of costs                label: Estimated
  a convention, a project's choice, a list price or a scenario switch: FIXED, with its reason.
A probability at exactly 0 or 1 cannot be drawn from a Beta centered on it and is fixed (its alternative is a scenario).
"""
from __future__ import annotations

from collections.abc import Callable
from dataclasses import dataclass, field
from typing import Any

import numpy as np

from core import provenance_labels as pl

P, D, C, E = pl.PUBLISHED, pl.DERIVED_FROM_PUBLISHED, pl.CALCULATED_FROM_PUBLISHED, pl.ESTIMATED
Z95 = 3.92                       # a 95% interval spans 2 x 1.96 standard deviations
CV_COST, CV_COST_TRANSFER, CV_YEARS, CV_RATE = 0.25, 0.40, 0.25, 0.25
ESS_PUBLISHED, ESS_ESTIMATED = 100.0, 30.0
CONVENTIONS = {
    "range": "Beta or Gamma with mean = base and SD = (high - low) / 3.92 (the range read as a 95% interval)",
    "counts": "Beta(k + 1/2, n - k + 1/2) (Jeffreys) on the printed counts, its relative spread re-centered on the base",
    "cost": f"Gamma, mean = base, coefficient of variation {CV_COST:.0%} (a US cost with no printed range)",
    "transfer": f"Gamma, mean = base, coefficient of variation {CV_COST_TRANSFER:.0%} (a cost transferred from another country's system)",
    "years": f"Gamma, mean = base, coefficient of variation {CV_YEARS:.0%} (a span of years with no printed range)",
    "rate": f"Gamma, mean = base, coefficient of variation {CV_RATE:.0%} (a rare per-birth rate with no printed range or counts)",
    "prob_published": f"Beta, mean = base, effective sample size {ESS_PUBLISHED:.0f} (a published point value)",
    "prob_estimated": f"Beta, mean = base, effective sample size {ESS_ESTIMATED:.0f} (an estimate)",
}

Draw = Callable[[Any, np.random.Generator, int, str], tuple[list[Any], dict[str, np.ndarray]]]


@dataclass(frozen=True)
class Dist:
    """One input's distribution: how it is drawn, its provenance label and its basis in words (with the paper)."""
    kind: str
    provenance: str
    basis: str
    fn: Draw | None = None
    detail: str = ""
    key: str = field(default="", compare=False)

    def draw(self, base: Any, rng: np.random.Generator, n: int, key: str = "") -> tuple[list[Any], dict[str, np.ndarray]]:
        assert self.fn is not None, self.kind
        return self.fn(base, rng, n, key or self.key)

    def describe(self) -> str:
        return f"{self.kind}: {self.detail}" if self.detail else self.kind


# ── the scalar samplers ───────────────────────────────────────────────────────────────────────────────────────────────────────────────────

def _beta_draw(m: float, sd: float, rng: np.random.Generator, n: int) -> np.ndarray:
    var = min(sd * sd, 0.95 * m * (1.0 - m))
    k = m * (1.0 - m) / var - 1.0
    return rng.beta(m * k, (1.0 - m) * k, n)


def _gamma_draw(m: float, sd: float, rng: np.random.Generator, n: int) -> np.ndarray:
    if m == 0 or sd == 0:
        return np.full(n, float(m))
    return rng.gamma((m / sd) ** 2, sd * sd / m, n)


def _scalar(sampler: Callable[[float, np.random.Generator, int], np.ndarray]) -> Draw:
    def fn(base: Any, rng: np.random.Generator, n: int, key: str) -> tuple[list[Any], dict[str, np.ndarray]]:
        x = sampler(float(base), rng, n)
        return [float(v) for v in x], {key: x}
    return fn


def fixed(basis: str) -> Dist:
    return Dist("fixed", "", basis)


def beta_range(lo: float, hi: float, prov: str, basis: str, *, paper_base: float | None = None) -> Dist:
    """Beta, mean = the model's base, SD from a printed range (rescaled by base / paper_base when the model's value differs from the paper's)."""
    def s(b: float, rng: np.random.Generator, n: int) -> np.ndarray:
        k = b / paper_base if paper_base else 1.0
        return _beta_draw(b, (hi - lo) * k / Z95, rng, n)
    return Dist("Beta", prov, basis, _scalar(s), f"mean = base, SD = ({hi:g} - {lo:g}) / 3.92" + (f" x base / {paper_base:g}" if paper_base else ""))


def beta_ess(ess: float, prov: str, basis: str) -> Dist:
    def s(b: float, rng: np.random.Generator, n: int) -> np.ndarray:
        return rng.beta(b * ess, (1.0 - b) * ess, n)
    return Dist("Beta", prov, basis, _scalar(s), f"mean = base, effective sample size {ess:g}")


def beta_counts(k: float, total: float, prov: str, basis: str) -> Dist:
    """A rate or a share from printed counts: the Jeffreys Beta(k + 1/2, total - k + 1/2)'s relative spread, re-centered on the base value
    (with few events the Jeffreys mean sits above k / total; the base stays the model's)."""
    def s(b: float, rng: np.random.Generator, n: int) -> np.ndarray:
        x = rng.beta(k + 0.5, total - k + 0.5, n)
        return np.asarray(np.clip(b * x / ((k + 0.5) / (total + 1.0)), 0.0, 1.0))
    return Dist("Beta (counts)", prov, basis, _scalar(s), f"base x Beta({k:g} + 1/2, {total - k:g} + 1/2) / its mean (Jeffreys, re-centered), on {k:g} of {total:g}")


beta_counts_scaled = beta_counts


def gamma_range(lo: float, hi: float, prov: str, basis: str, *, paper_base: float | None = None) -> Dist:
    def s(b: float, rng: np.random.Generator, n: int) -> np.ndarray:
        k = b / paper_base if paper_base else 1.0
        return _gamma_draw(b, (hi - lo) * k / Z95, rng, n)
    return Dist("Gamma", prov, basis, _scalar(s), f"mean = base, SD = ({hi:g} - {lo:g}) / 3.92" + (f" x base / {paper_base:g}" if paper_base else ""))


def gamma_cv(cv: float, prov: str, basis: str) -> Dist:
    def s(b: float, rng: np.random.Generator, n: int) -> np.ndarray:
        return _gamma_draw(b, abs(b) * cv, rng, n)
    return Dist("Gamma", prov, basis, _scalar(s), f"mean = base, coefficient of variation {cv:.0%}")


def gamma_sd(sd: float, prov: str, basis: str) -> Dist:
    def s(b: float, rng: np.random.Generator, n: int) -> np.ndarray:
        return _gamma_draw(b, sd, rng, n)
    return Dist("Gamma", prov, basis, _scalar(s), f"mean = base, SD {sd:g}")


def complement(d: Dist) -> Dist:
    """`d` drawn on 1 - value (a specificity drawn through its false-positive rate)."""
    def fn(base: Any, rng: np.random.Generator, n: int, key: str) -> tuple[list[Any], dict[str, np.ndarray]]:
        vals, _cols = d.draw(1.0 - float(base), rng, n, key)
        x = 1.0 - np.asarray(vals, dtype=float)
        return [float(v) for v in x], {key: x}
    return Dist(d.kind + " on 1 - value", d.provenance, d.basis, fn, d.detail)


# ── vectors ───────────────────────────────────────────────────────────────────────────────────────────────────────────────────────────────

def dirichlet(alpha: tuple[float, ...] | None, prov: str, basis: str, *, concentration: float | None = None) -> Dist:
    """Shares: Dirichlet(alpha) re-centered on the base shares (alpha's total kept), or Dirichlet(base x concentration); a zero share stays zero."""
    def fn(base: Any, rng: np.random.Generator, n: int, key: str) -> tuple[list[Any], dict[str, np.ndarray]]:
        b = np.asarray(base, dtype=float)
        b = b / b.sum()
        total = float(sum(alpha)) if alpha else float(concentration or 0.0)
        pos = b > 0
        x = np.zeros((n, len(b)))
        x[:, pos] = rng.dirichlet(b[pos] * total, n)
        cols = {f"{key}[{j}]": x[:, j] for j in range(len(b)) if pos[j] and pos.sum() > 1}
        return [tuple(float(v) for v in row) for row in x], cols
    det = (f"re-centered on the base, total concentration {sum(alpha):g} (printed Dirichlet{tuple(alpha)!r})" if alpha
           else f"Dirichlet(base x {concentration:g})")
    return Dist("Dirichlet", prov, basis, fn, det)


def scale(cv: float, prov: str, basis: str) -> Dist:
    """One Gamma multiplier (mean 1) on every number in a tuple or a dict: the components move together."""
    def fn(base: Any, rng: np.random.Generator, n: int, key: str) -> tuple[list[Any], dict[str, np.ndarray]]:
        m = _gamma_draw(1.0, cv, rng, n)
        return [_times(base, float(k)) for k in m], {f"{key} (common multiplier)": m}
    return Dist("Gamma multiplier", prov, basis, fn, f"one multiplier, mean 1, coefficient of variation {cv:.0%}, on every component")


def _times(v: Any, k: float) -> Any:
    if isinstance(v, bool):
        return v
    if isinstance(v, int | float):
        return v * k
    if isinstance(v, tuple):
        return tuple(_times(x, k) for x in v)
    if isinstance(v, dict):
        return {a: _times(x, k) for a, x in v.items()}
    return v


def each(*parts: Dist | None, prov: str, basis: str, after: Callable[[tuple[Any, ...]], tuple[Any, ...]] | None = None, note: str = "") -> Dist:
    """A tuple drawn component by component (None keeps a component at its base); `after` restores an ordering the model needs."""
    def fn(base: Any, rng: np.random.Generator, n: int, key: str) -> tuple[list[Any], dict[str, np.ndarray]]:
        cols_out: dict[str, np.ndarray] = {}
        comps = []
        for j, (b, d) in enumerate(zip(base, parts, strict=True)):
            if d is None:
                comps.append([b] * n)
                continue
            vals, cols = d.draw(b, rng, n, f"{key}[{j}]")
            comps.append(vals)
            cols_out.update(cols)
        rows = [tuple(c[i] for c in comps) for i in range(n)]
        if after is not None:
            rows = [after(r) for r in rows]
        return rows, cols_out
    det = "component by component: " + "; ".join(f"[{j}] {d.describe()}" if d else f"[{j}] fixed" for j, d in enumerate(parts))
    return Dist("By component", prov, basis, fn, det + (f"; {note}" if note else ""))


def by_key(parts: dict[Any, Dist], prov: str, basis: str) -> Dist:
    """A dict drawn entry by entry (entries not listed stay at their base)."""
    def fn(base: Any, rng: np.random.Generator, n: int, key: str) -> tuple[list[Any], dict[str, np.ndarray]]:
        out = [dict(base) for _ in range(n)]
        cols: dict[str, np.ndarray] = {}
        for k, d in parts.items():
            vals, c = d.draw(base[k], rng, n, f"{key}[{k}]")
            cols.update(c)
            for i in range(n):
                out[i][k] = vals[i]
        return out, cols
    return Dist("By entry", prov, basis, fn, "entry by entry: " + "; ".join(f"[{k}] {d.describe()}" for k, d in parts.items()))


def descending(row: tuple[Any, ...]) -> tuple[Any, ...]:
    """Utilities that must not rise with severity: each component capped at the one before it."""
    out = [row[0]]
    for v in row[1:]:
        out.append(min(v, out[-1]))
    return tuple(out)


# ── the estimated defaults, named once ────────────────────────────────────────────────────────────────────────────────────────────────────

def est_cost(basis: str = "") -> Dist:
    return gamma_cv(CV_COST, E, CONVENTIONS["cost"] + (f"; {basis}" if basis else ""))


def est_transfer(basis: str = "") -> Dist:
    return gamma_cv(CV_COST_TRANSFER, E, CONVENTIONS["transfer"] + (f"; {basis}" if basis else ""))


def est_years(basis: str = "") -> Dist:
    return gamma_cv(CV_YEARS, E, CONVENTIONS["years"] + (f"; {basis}" if basis else ""))


def est_rate(basis: str = "") -> Dist:
    return gamma_cv(CV_RATE, E, CONVENTIONS["rate"] + (f"; {basis}" if basis else ""))


def est_prob(published: bool, basis: str = "") -> Dist:
    ess = ESS_PUBLISHED if published else ESS_ESTIMATED
    return beta_ess(ess, E, CONVENTIONS["prob_published" if published else "prob_estimated"] + (f"; {basis}" if basis else ""))


FRAME = {"births": fixed("a convention: every count is per 100,000 births and the model is linear in it"),
         "wtp": fixed("the engine's lambda (registry wtp_per_qaly, D-038); the owner's four thresholds are reported beside it"),
         "discount_rate": fixed("the registry's discount rate, a convention; varied in the models' scenarios, not drawn")}


def table(model: str) -> dict[str, Dist]:
    from econ.program import newborn_psa_tables as _t
    return {**FRAME, **_t.TABLES[model]}


__all__ = ["CONVENTIONS", "FRAME", "Dist", "beta_counts", "beta_counts_scaled", "beta_ess", "beta_range", "by_key", "complement", "descending", "dirichlet", "each",
           "est_cost", "est_prob", "est_rate", "est_transfer", "est_years", "fixed", "gamma_cv", "gamma_range", "gamma_sd", "scale", "table"]
