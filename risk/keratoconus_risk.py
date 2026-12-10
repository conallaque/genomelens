# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Keratoconus lifetime risk from a polygenic-score percentile: the liability model, calibrated to the published
prevalence and odds ratio per standard deviation.

Layer: risk. Moved out of `econ/pathways/eye/keratoconus_wgs.py` on 2026-11-15 so that `risk.pgs_catalog` can read a
person's absolute risk without importing `econ`. The economics (program cost, cross-linking value) stay in
`keratoconus_wgs`, which re-imports these names, so `keratoconus_wgs.INPUTS["prevalence"]`, `calibrate`, `tier_risks` and
`risk_at_percentile` are the same objects as before.
"""
from __future__ import annotations

import math
from dataclasses import dataclass
from statistics import NormalDist

ND = NormalDist()


@dataclass(frozen=True)
class Input:
    value: float
    low: float
    high: float
    tier: str
    source: str
    basis: str


#: The two epidemiological inputs of the risk model. `keratoconus_wgs.INPUTS` holds these same objects first, then
#: its economic inputs.
INPUTS: dict[str, Input] = {
    "prevalence": Input(
        0.00138, 0.000545, 0.00265, "published",
        "PMID 31498247; PMID 3513592; PMID 28039037",
        "lifetime prevalence of keratoconus: pooled 1.38 per 1,000 over 29 studies (Hashemi 2020, 95% CI 1.14-1.62); Rochester MN 54.5 per 100,000 "
        "(Kennedy 1986) is the low end and the Dutch modeled 265 per 100,000 (Godefrooij 2017, derived from incidence, age at diagnosis and life "
        "expectancy) the high end; the sources conflict by a factor of five and the pooled figure is a mix of clinical and topographic definitions"),
    "or_per_sd": Input(
        2.28, 2.14, 2.86, "published",
        "PMID 39535071; PMID 35446358; PMID 33649486",
        "odds ratio per standard deviation of the polygenic score, Estonian Biobank, 375 cases and 17,902 controls (He 2025); low and high are the "
        "published AUC range 0.705 (PMID 35446358) to 0.771 (upper bound of Hardcastle's 0.737, SE 0.017, PMID 33649486) converted by the binormal "
        "relation d = sqrt(2) x probit(AUC), OR = exp(d): derived"),
}


#: What the model's baseline is (D-A-320). Printed beside every keratoconus figure built on it.
ESTIMAND_NOTE = ("The model is calibrated to the population prevalence (1.38 per 1,000, Hashemi 2020, PMID 31498247): the share of people "
                 "who have keratoconus when surveyed. A lifetime risk would be higher; the one lifetime figure the sources give is the Dutch "
                 "modeled 2.65 per 1,000 (Godefrooij 2017, PMID 28039037), the top of the published range.")


# ── the polygenic model ──────────────────────────────────────────────────────────────────────────────────────────────────
def _expit(x: float) -> float:
    return 1.0 / (1.0 + math.exp(-x)) if x >= 0 else math.exp(x) / (1.0 + math.exp(x))


def _grid(n: int = 4001, lim: float = 8.0):
    h = 2.0 * lim / (n - 1)
    return [(-lim + i * h, h) for i in range(n)]


def calibrate(prevalence: float, or_per_sd: float) -> float:
    """Intercept a such that the mean of expit(a + b z) over z ~ N(0,1) equals `prevalence`, b = ln(or_per_sd)."""
    b = math.log(or_per_sd)
    pts = [(z, h * ND.pdf(z)) for z, h in _grid()]
    lo, hi = -25.0, 5.0
    for _ in range(80):
        mid = 0.5 * (lo + hi)
        m = sum(w * _expit(mid + b * z) for z, w in pts)
        lo, hi = (mid, hi) if m < prevalence else (lo, mid)
    return 0.5 * (lo + hi)


def tier_risks(prevalence: float, or_per_sd: float, tops=(0.01, 0.05, 0.10)) -> dict:
    """Mean lifetime risk in the top `f` of the score for each f, in the rest, and the model's own consistency numbers."""
    a, b = calibrate(prevalence, or_per_sd), math.log(or_per_sd)
    pts = [(z, h * ND.pdf(z)) for z, h in _grid()]
    out = {"intercept": a, "slope": b, "mean_risk": sum(w * _expit(a + b * z) for z, w in pts)}
    for f in tops:
        zc = ND.inv_cdf(1.0 - f)
        num = sum(w * _expit(a + b * z) for z, w in pts if z >= zc)
        den = sum(w for z, w in pts if z >= zc)
        top = num / den
        rest = (out["mean_risk"] - f * top) / (1.0 - f)
        out[f"top_{round(f * 100)}pct"] = {"fraction": f, "risk": top, "rest_risk": rest, "relative_risk": top / out["mean_risk"],
                                           "odds_ratio_vs_rest": (top / (1 - top)) / (rest / (1 - rest))}
    # AUC: P(score of a case > score of a control)
    f1 = [(z, w * _expit(a + b * z) / out["mean_risk"]) for z, w in pts]
    f0 = [(z, w * (1 - _expit(a + b * z)) / (1 - out["mean_risk"])) for z, w in pts]
    cum, auc = 0.0, 0.0
    for (z, w1), (_, w0) in zip(f1, f0):
        auc += w1 * (cum + 0.5 * w0)
        cum += w0
    out["implied_auc"] = auc
    return out


def risk_at_percentile(percentile: float, prevalence: float | None = None, or_per_sd: float | None = None) -> dict:
    """Lifetime keratoconus risk of a person at the given percentile (0-100, higher = more risk alleles) of the European polygenic score."""
    if not 0.0 < percentile < 100.0:
        raise ValueError("percentile must be strictly between 0 and 100")
    prev = INPUTS["prevalence"].value if prevalence is None else prevalence
    orsd = INPUTS["or_per_sd"].value if or_per_sd is None else or_per_sd
    a, b = calibrate(prev, orsd), math.log(orsd)
    z = ND.inv_cdf(percentile / 100.0)
    r = _expit(a + b * z)
    return {"percentile": percentile, "z": z, "lifetime_risk": r, "one_in": 1.0 / r, "relative_to_average": r / prev}
