# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The second-tier test optimizer: which marker and cutoff to add to a first-tier newborn screen so that false positives fall without
missing cases, valued against the cases it would miss; MSUD in the Dutch program is the worked example (P2.5, 2026-12-01).

Status: used by tools only; not on the production path (`validation/production_reachability.json`).

Layer: L2 economics, program level, beside the newborn models. Generic in the marker and its cutoffs; MSUD is data: the Dutch program's
2007-2017 counts and the patients' marker values (Stroek 2020), the false-positive work-up cost and the per-case gains of the MSUD model
(`newborn_iem`), and the Dutch program's observed change after it adopted Xle/Phe >= 5 in 2021 (Martens 2024) as the out-of-sample check.

THE DECISION. Tier 1 refers a newborn when Xle and Val are both >= 400 umol/L (the Netherlands, 2007-2017). A second tier adds a condition
on one more marker m at a cutoff c, computed on the same blood spot at no added cost. Per 100,000 births, against tier 1 alone:
    FP(m, c)     = FP0 x r(m, c)                    r: the share of tier-1 false positives at or above c (Stroek, Table 2, Published)
    misses(m, c) = SUM_k n_k x P_miss,k(m, c)       n_k: tier-1-positive cases of phenotype k; P_miss: the chance a case's marker < c
    dNMB(m, c)   = (c_fp + lambda x v) x (FP0 - FP(m, c)) - lambda x SUM_k n_k x P_miss,k(m, c) x G(k)
v is the parents' QALY loss per false positive (P2.6, 0.0005 base, `newborn_fp`; the MSUD model charges none). G(k) is the QALYs a case gains by being found by screening rather than by symptoms (`newborn_iem.gain`). A missed case's added costs
(crisis admission, lifetime care) are a NAMED GAP in the MSUD model, so they are left out: a miss looks cheaper than it is, and the
optimum leans toward higher cutoffs than a full costing would choose. The constraint form answers the plan's literal ask ("cut false
positives without missing cases"): the highest cutoff whose expected share of tier-1 cases missed is at or below a target.

P_miss. The marker's value in a case of phenotype k is lognormal; log values x_1..x_n of the published patients who would be tier-1
positive (Xle >= the tier-1 cutoff; Val is mostly unprinted, so the AND rule is checked on Xle only, a flag) give the standard
noninformative posterior, sigma^2 ~ (n - 1) s^2 / chi^2(n - 1) and mu | sigma ~ Normal(mean(x), sigma^2 / n), and
P_miss,k(c) = Phi((ln c - mu) / sigma), drawn so the cutoff's uncertainty is carried: the probability each cutoff is the best is
reported. The base shares ONE sigma across the phenotypes (`pooled_posterior_miss`; their log SDs are alike), each phenotype its own
mean; separate sigmas are a scenario (a group of two then has a one-degree-of-freedom posterior). The empirical share below c and the
posterior median are shown beside the mean (with three patients the mean of P_miss is pulled up by sigma's long tail). Variant MSUD
rests on three tier-1-positive literature patients.

FRAME. Dutch cutoffs, sampling at 72 to 168 hours and the Dutch false-positive rate (a US MSUD false-positive rate is a named gap in
`newborn_iem`); incidence the Dutch 4 in 1,963,465 split by the screen-detected case mix (Mengler 2024: 22 classic, 11 variant); the US
incidence is a scenario.
"""
from __future__ import annotations

import math
from functools import cache
from typing import Any

import numpy as np

from core import provenance_labels as pl
from econ.program import newborn_fp as _fp
from econ.program import newborn_iem as _iem

LABEL = "Research model: a second-tier cutoff optimizer on published screening data; not a finding about any person"
N = 100_000
STROEK = "Stroek K et al., JIMD Rep 2020;54(1):68-78, {}, PMID 32685353 (PMC7358668)"
MARTENS = "Martens RC et al., Int J Neonatal Screen 2024;10(4):70, {}, PMID 39449358"
PAPERS = ("Stroek K, Boelen A, Bouva MJ, et al. Evaluation of 11 years of newborn screening for maple syrup urine disease in the Netherlands and a "
          "systematic review of the literature: strategies for optimization. JIMD Rep 2020;54(1):68-78. doi:10.1002/jmd2.12124. PMID 32685353.",
          _iem.PAPERS[2])

#: the Dutch program, 2007-2017 (Stroek, section 3.1.1)
SCREENED, CASES, FALSE_POSITIVES = 1_963_465, 4, 118
TIER1 = {"Xle": 400.0, "Val": 400.0}

#: Stroek Table 2: false positives of the 118 still at or above each cutoff, the second condition added to tier 1 (no patient missed in any row)
FP_REMAINING: dict[str, dict[float, int]] = {
    "Xle/Phe": {4.0: 50, 4.5: 25, 5.0: 17, 6.0: 5, 7.0: 2, 8.0: 1, 9.0: 1, 10.0: 1},
    "(Xle+Val)/(Phe+Tyr)": {4.0: 24, 5.0: 16, 6.0: 7},
    "Xle/Tyr": {4.0: 32, 5.0: 27, 6.0: 23},
    "Val/Phe": {4.0: 59, 5.0: 24, 6.0: 6, 7.0: 1},
}

#: the patients' marker values: (phenotype, Xle, marker value, source). Dutch patients' phenotypes are not printed: classic is an assumption
#: (a scenario treats them as variant); a value printed as ">x" is used as x (a lower bound, which only matters for cutoffs above it)
_DUTCH = ((">1200", 20.34, 9.2, 17.09, 27.91), (">1200", 31.58, 12.29, 18.32, 22.64), ("947", 16.61, 9.61, 11.59, 13.15), ("697", 11.43, 7.05, 6.55, 6.28))
DUTCH_PATIENTS = tuple({"phenotype": "classic", "xle": float(x.lstrip(">")), "Xle/Phe": a, "Val/Phe": b, "(Xle+Val)/(Phe+Tyr)": c, "Xle/Tyr": d,
                        "source": STROEK.format("Table 1"), "assumed_phenotype": True} for x, a, b, c, d in _DUTCH)
#: literature patients sampled after 72 hours with a printed Xle/Phe (Stroek section 3.2.5, citing Fingerhut and Puckett)
LITERATURE_PATIENTS = tuple({"phenotype": ph, "xle": x, "Xle/Phe": r, "source": STROEK.format("section 3.2.5"), "assumed_phenotype": False}
                            for ph, x, r in (("classic", 524.0, 7.5), ("classic", 2183.0, 28.6), ("variant", 295.0, 4.1), ("variant", 405.0, 4.4),
                                             ("variant", 288.0, 4.5), ("variant", 586.0, 7.2), ("variant", 642.0, 13.2)))
CASE_MIX = {"classic": 22.0, "variant": 11.0}         # Mengler 2024, screen-detected (newborn_iem inputs)
N_POSTERIOR = 20_000
SEED = 20261201
TARGETS = (0.001, 0.01, 0.05)                          # expected share of tier-1 cases missed


def inputs() -> dict[str, dict[str, Any]]:
    """The economic inputs, each with its label and source (from the MSUD model where it has them)."""
    P, D, C, E = pl.PUBLISHED, pl.DERIVED_FROM_PUBLISHED, pl.CALCULATED_FROM_PUBLISHED, pl.ESTIMATED
    g = _iem.subtype_gains()
    return {
        "wtp": {"value": float(_iem.val("wtp")), "label": D, "source": "registry wtp_per_qaly, D-038"},
        "c_fp": {"value": float(_iem.val("c_fp")), "label": D, "source": MARTENS.format("Table 5, p. 7") + ": EUR 2,180, converted (newborn_iem `c_fp`)"},
        "fp0": {"value": FALSE_POSITIVES / SCREENED * N, "label": C, "source": STROEK.format("section 3.1.1") + ": 118 false positives in 1,963,465 screened"},
        "incidence": {"value": CASES / SCREENED, "label": C, "source": STROEK.format("section 3.1.1") + ": 4 in 1,963,465 (1 in 491,000)",
                      "flag": "four cases: the Dutch incidence is itself uncertain; the US 0.545 per 100,000 (Sontag 2020) is a scenario"},
        "case_mix": {"value": dict(CASE_MIX), "label": P, "source": "Mengler 2024 via newborn_iem: 22 classic and 11 variant among screen-detected cases"},
        "gain_classic": {"value": g["classic"], "label": C, "source": "newborn_iem.gain('classic'): Bessey 2020's outcome shares rebuilt at 3%"},
        "gain_variant": {"value": g["variant"], "label": C, "source": "newborn_iem.gain('variant')"},
        "missed_case_cost": {"value": None, "label": E, "source": "NAMED GAP in newborn_iem (`case_costs`): left out, so a miss is undervalued"},
    }


def patients(marker: str, phenotype: str, tier1_xle: float = TIER1["Xle"], dutch_as: str = "classic") -> list[float]:
    """The marker values of the published patients of a phenotype who would be tier-1 positive on Xle."""
    rows = [dict(p, phenotype=dutch_as) for p in DUTCH_PATIENTS] + list(LITERATURE_PATIENTS)
    return [p[marker] for p in rows if p["phenotype"] == phenotype and marker in p and p["xle"] >= tier1_xle]


def posterior_miss(values: list[float], cutoffs: list[float], n: int = N_POSTERIOR, seed: int = SEED) -> np.ndarray:
    """Draws of P(marker < c) for each cutoff under the lognormal's noninformative posterior; shape (n, len(cutoffs))."""
    x = np.log(np.asarray(values, dtype=float))
    k = len(x)
    if k < 2:
        raise ValueError("a lognormal posterior needs at least two patients")
    rng = np.random.default_rng(seed)
    s2 = float(x.var(ddof=1))
    sigma = np.sqrt((k - 1) * s2 / rng.chisquare(k - 1, n))
    mu = rng.normal(float(x.mean()), sigma / math.sqrt(k))
    from scipy.stats import norm
    lc = np.log(np.asarray(cutoffs, dtype=float))
    return np.asarray(norm.cdf((lc[None, :] - mu[:, None]) / sigma[:, None]))


def pooled_posterior_miss(groups: dict[str, list[float]], cutoffs: list[float], n: int = N_POSTERIOR, seed: int = SEED) -> dict[str, np.ndarray]:
    """P(marker < c) per group with ONE log-scale sigma shared by the groups (each its own mean): sigma^2 ~ df s_p^2 / chi^2(df), df = SUM (n_k - 1),
    mu_k | sigma ~ Normal(mean_k, sigma^2 / n_k). The within-group log SDs of the published patients are alike (about 0.55 for both MSUD
    phenotypes), and sharing sigma keeps a group of two from carrying a one-degree-of-freedom posterior."""
    from scipy.stats import norm
    xs = {k: np.log(np.asarray(v, dtype=float)) for k, v in groups.items() if len(v)}
    df = sum(len(x) - 1 for x in xs.values())
    if df < 1:
        raise ValueError("a pooled posterior needs at least one degree of freedom")
    ss = sum(float(((x - x.mean()) ** 2).sum()) for x in xs.values())
    rng = np.random.default_rng(seed)
    sigma = np.sqrt(ss / rng.chisquare(df, n))
    lc = np.log(np.asarray(cutoffs, dtype=float))
    out = {}
    for k, x in xs.items():
        mu = rng.normal(float(x.mean()), sigma / math.sqrt(len(x)))
        out[k] = np.asarray(norm.cdf((lc[None, :] - mu[:, None]) / sigma[:, None]))
    return out


def upper95(k: int, n: int) -> float:
    """The one-sided 95% Clopper-Pearson upper bound on a share from k of n (0 of n gives 1 - 0.05^(1/n): 0 of 9 is 28%)."""
    from scipy.stats import beta
    return 1.0 if k >= n else float(beta.ppf(0.95, k + 1, n - k))


def empirical_miss(values: list[float], c: float) -> float:
    return sum(v < c for v in values) / len(values) if values else float("nan")


@cache
def optimize(marker: str = "Xle/Phe", tier1_xle: float = TIER1["Xle"], dutch_as: str = "classic", incidence: float | None = None,
             n: int = N_POSTERIOR, seed: int = SEED, pooled: bool = True, fp_qaly: float | None = None) -> dict[str, Any]:
    """Every cutoff of `marker` against tier 1 alone: false positives, expected misses, dNMB per 100,000 births, and the best cutoff."""
    ins = inputs()
    lam, c_fp, fp0 = ins["wtp"]["value"], ins["c_fp"]["value"], ins["fp0"]["value"]
    inc = ins["incidence"]["value"] if incidence is None else incidence
    # P2.6: each false positive also costs the parents a QALY loss (the MSUD model charges none, so nothing is counted twice); 0 turns it off
    fpq = _fp.PER_PARENT if fp_qaly is None else float(fp_qaly)
    c_fp_all = c_fp + lam * fpq
    mix = ins["case_mix"]["value"]
    n_k = {k: N * inc * mix[k] / sum(mix.values()) for k in mix}
    gain = {"classic": ins["gain_classic"]["value"], "variant": ins["gain_variant"]["value"]}
    cut = sorted(FP_REMAINING[marker])
    fp = np.array([fp0 * FP_REMAINING[marker][c] / FALSE_POSITIVES for c in cut])
    miss_draws: dict[str, np.ndarray] = {}
    evidence = {}
    for k in mix:
        evidence[k] = patients(marker, k, tier1_xle, dutch_as)
    if pooled:
        miss_draws = pooled_posterior_miss(evidence, cut, n, seed)
    else:
        for k in mix:
            miss_draws[k] = posterior_miss(evidence[k], cut, n, seed + (k == "variant"))
    misses = sum(n_k[k] * miss_draws[k] for k in mix)                          # (n, cutoffs) per 100,000 births
    loss_k = {k: n_k[k] * gain[k] * miss_draws[k] * lam for k in mix}
    loss = sum(loss_k.values())
    dnmb = c_fp_all * (fp0 - fp)[None, :] - loss
    best = np.argmax(dnmb, axis=1)
    keep_none = dnmb.max(axis=1) <= 0.0                                         # tier 1 alone beats every cutoff
    n_tier1 = sum(n_k.values())
    rows = []
    for j, c in enumerate(cut):
        rows.append({"cutoff": c, "fp_remaining_of_118": FP_REMAINING[marker][c], "fp_per_100k": float(fp[j]), "fp_avoided_per_100k": float(fp0 - fp[j]),
                     "p_miss": {k: {"mean": float(miss_draws[k][:, j].mean()), "median": float(np.median(miss_draws[k][:, j])),
                                    "p95": float(np.percentile(miss_draws[k][:, j], 95)), "loss_per_100k": float(loss_k[k][:, j].mean()),
                                    "empirical": empirical_miss(evidence[k], c), "n": len(evidence[k])} for k in mix},
                     "misses_per_100k": float(misses[:, j].mean()), "share_missed": float(misses[:, j].mean() / n_tier1),
                     "dnmb_per_100k": {"mean": float(dnmb[:, j].mean()), "p2_5": float(np.percentile(dnmb[:, j], 2.5)), "p97_5": float(np.percentile(dnmb[:, j], 97.5))},
                     "prob_best": float(((best == j) & ~keep_none).mean()),
                     "patients_below": sum(v < c for k in mix for v in evidence[k]), "patients": sum(len(evidence[k]) for k in mix),
                     "upper95_share_missed": upper95(sum(v < c for k in mix for v in evidence[k]), sum(len(evidence[k]) for k in mix))})
    by_mean = max(rows, key=lambda r: r["dnmb_per_100k"]["mean"])
    constrained = {}
    for t in TARGETS:
        ok = [r for r in rows if r["share_missed"] <= t]
        ok95 = [r for j, r in enumerate(rows) if float(np.percentile(misses[:, j], 95)) / n_tier1 <= t]
        constrained[f"{t:g}"] = {"cutoff_mean": max(ok, key=lambda r: r["cutoff"])["cutoff"] if ok else None,
                                 "cutoff_95": max(ok95, key=lambda r: r["cutoff"])["cutoff"] if ok95 else None}
    exact = [r["cutoff"] for r in rows if r["upper95_share_missed"] <= max(TARGETS)]
    return {"label": LABEL, "marker": marker, "tier1": {"Xle": tier1_xle, "Val": TIER1["Val"]}, "dutch_phenotype": dutch_as, "n_per_100k": n_k, "inputs": ins,
            "rows": rows, "best_by_expected_value": by_mean["cutoff"] if by_mean["dnmb_per_100k"]["mean"] > 0 else None,
            "prob_tier1_alone_best": float(keep_none.mean()), "constrained": constrained, "evidence": {k: sorted(v) for k, v in evidence.items()},
            "breakeven_variant_miss": float(c_fp_all * fp0 / (lam * n_k["variant"] * gain["variant"])) if n_k["variant"] else None,
            "exact_cutoffs_within_targets": exact, "fp_qaly_per_false_positive": fpq, "fp_value_each": c_fp_all,
            "fp_qaly_cite": _fp.CITE, "sigma": "pooled across phenotypes" if pooled else "each phenotype its own",
            "small_groups": [k for k, v in evidence.items() if len(v) < 3],
            "missed_case_cost": "left out (a named gap): a miss is undervalued, so the optimum leans toward higher cutoffs"}


def martens_check() -> dict[str, Any]:
    """Out of sample: the Dutch program adopted Xle/Phe >= 5 in October 2021 (tier 1 then Xle and Val >= 340); its false positives fell from 17 to 4
    over 2.5 years each (Martens), a remaining share of 4/17 = 23.5%, against Stroek's projection for >= 5 at the 400 cutoff, 17/118 = 14.4%."""
    return {"observed_remaining": 4 / 17, "projected_remaining": FP_REMAINING["Xle/Phe"][5.0] / FALSE_POSITIVES,
            "observed_counts": (17, 4), "years": 2.5, "expected_cases_in_window": 2.5 * 170_000 * CASES / SCREENED,
            "note": ("the tier-1 cutoff had moved from 400 to 340 (a 2019 kit change), so the populations differ; 'no added false negatives' covers about "
                     "2.5 years in which about one case was expected, so it cannot rule out a missed variant case")}


def marker_comparison() -> list[dict[str, Any]]:
    """Every marker at its cutoffs: false positives remaining, and the patients behind its sensitivity. Only Xle/Phe has values beyond the four
    Dutch patients, so the other markers' sensitivity rests on n = 4 (phenotype not printed) and they are not ranked against it."""
    out = []
    for m, cuts in FP_REMAINING.items():
        vals = [p[m] for p in DUTCH_PATIENTS] + ([p[m] for p in LITERATURE_PATIENTS if p["xle"] >= TIER1["Xle"]] if m == "Xle/Phe" else [])
        out.append({"marker": m, "patients": len(vals), "lowest_patient_value": min(vals),
                    "cutoffs": {c: {"fp_remaining_of_118": k, "patients_below": sum(v < c for v in vals)} for c, k in sorted(cuts.items())},
                    "evidence": "the four Dutch patients and the literature patients sampled after 72 hours" if m == "Xle/Phe" else "the four Dutch patients only"})
    return out


@cache
def run() -> dict[str, Any]:
    us = _iem.val("msud_cases_counted") / _iem.val("msud_births_counted")
    return {"label": LABEL, "base": optimize(), "scenarios": {
        "each phenotype its own sigma": optimize(pooled=False),
        "Dutch patients as variant": optimize(dutch_as="variant"),
        "tier 1 at Xle 340 (the 2019 kit)": optimize(tier1_xle=340.0),
        "US incidence (Sontag 2020)": optimize(incidence=us)},
        "martens": martens_check(), "markers": marker_comparison(), "papers": PAPERS}


__all__ = [
    "CASE_MIX",
    "DUTCH_PATIENTS",
    "FP_REMAINING",
    "LABEL",
    "LITERATURE_PATIENTS",
    "PAPERS",
    "TARGETS",
    "TIER1",
    "N",
    "empirical_miss",
    "inputs",
    "marker_comparison",
    "martens_check",
    "optimize",
    "patients",
    "posterior_miss",
    "run",
    "upper95",
]
