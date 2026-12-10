# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Ancestry calibration of a polygenic score's percentile: rank the person among the reference people closest to them in ancestry (X1, 2026-11-27).

Layer: risk. Reads the reference panel's polygenic arrays and the people's principal-component coordinates (`ancestry/pc_panel.py`, `ancestry/pc_model.py`, `ancestry/pc_projection.py`); writes nothing. `risk/prs.py` calls it when
both exist.

THE PROBLEM (the scope of 2026-11-09; the decisions D-043 on approved as recommended on 2026-11-27). Each curated panel's z-score and percentile are read against a European Hardy-Weinberg model: the score's expectation is the sum
of 2 x log OR x the European allele frequency, and its spread is the sum of the variances with every variant independent. The published effect sizes behind the panels were estimated with ancestry components as covariates, so the
part of a score that goes with ancestry is not part of what they measure; and a person whose ancestry is not European sits somewhere else on that European curve for that reason alone. The held-out test measured how far: of
the people of one ancestry, anywhere from 0% to 69% were put at or above the 80th percentile by the old method, where 20% belong (`docs/evidence/PRS-ANCESTRY-CALIBRATION.md`).

THE METHOD, chosen by that test among three: a person's percentile is their rank among the `NEIGHBORS` reference people closest to them in the first `NEIGHBOR_PCS` principal components, on the variants their own score used.
  * The reference's own score is computed on exactly those variants (so a missing variant leaves both sides), for each unrelated reference sample.
  * The `NEIGHBORS` nearest samples to the person in component space (their coordinates are corrected for the shrinkage of a projection onto a basis fit without them) are taken, and the person is ranked among their scores, counting
    half of any equal scores (the middle of the step, as the existing percentile is read).
  * Nothing is assumed about the shape of the score's distribution, which matters because a score of three to fifteen variants is lumpy and its shape differs by ancestry: the rank among close relatives in ancestry is read
    directly. The two parametric methods tried (a score regressed on the components, with and without a variance model, Khera 2019 and Khan 2022, the "Z_norm1" and "Z_norm2" of `pgsc_calc`) leave shares of 4% to 7% at the 80th
    and 95th percentiles in some groups where the neighbors method leaves them within sampling error everywhere. The regression's z is still computed and returned beside it as a cross-check.

WHAT IT REFUSES. A person whose k-th nearest reference neighbor is further away than all but 0.5% of the reference's own people are from theirs is outside what the reference can calibrate (nobody near them): no percentile is
given, and the caller keeps the old one, labeled. A score whose variants the reference does not all hold on the same alleles is not calibrated either (the two scores would be of different variants). Nothing here changes a score.
"""
from __future__ import annotations

from collections import Counter
from dataclasses import dataclass
from math import erf, sqrt

import numpy as np

#: the neighbors a person is ranked among, and the components their distance is measured in: the held-out test chose both (`docs/evidence/PRS-ANCESTRY-CALIBRATION.md`)
NEIGHBORS = 100
NEIGHBOR_PCS = 6
#: components of the regression cross-check
REGRESSION_PCS = 6
#: ridge on the variance model's coefficients (not on the intercept), in units of the squared standardized components
VARIANCE_RIDGE = 1.0
#: a person whose k-th neighbor is further than this share of the reference's own k-th-neighbor distances is outside what the reference can calibrate
LEVERAGE_QUANTILE = 0.995


def _phi(z: float) -> float:
    return 0.5 * (1.0 + erf(z / sqrt(2.0)))


# ── the neighbors method ─────────────────────────────────────────────────────────────────────────────────────────────

@dataclass(frozen=True)
class Reference:
    """The reference as the calibration reads it."""
    pcs: np.ndarray                                  # (n, P) the reference samples' own coordinates
    labels: np.ndarray                               # (n,) superpopulation of each
    samples: np.ndarray                              # (n,) sample IDs
    k: int
    kth_distance_limit: float                        # the k-th neighbor distance beyond which a person is outside the reference

    @property
    def n_pcs(self) -> int:
        return int(self.pcs.shape[1])


def make_reference(ref_pcs: np.ndarray, labels, samples, k: int = NEIGHBORS, n_pcs: int = NEIGHBOR_PCS) -> Reference:
    """Prepare the reference: the first `n_pcs` coordinates, and the distance limit from each reference sample's distance to its k-th nearest OTHER sample."""
    x = np.asarray(ref_pcs, dtype=np.float64)[:, :n_pcs]
    d2 = ((x[:, None, :] - x[None, :, :]) ** 2).sum(axis=2)
    np.fill_diagonal(d2, np.inf)
    kth = np.sqrt(np.partition(d2, k - 1, axis=1)[:, k - 1])
    return Reference(pcs=x, labels=np.asarray(labels), samples=np.asarray(samples), k=k, kth_distance_limit=float(np.quantile(kth, LEVERAGE_QUANTILE)))


def neighbors_of(ref: Reference, pcs: np.ndarray, exclude: set[str] | None = None) -> tuple[np.ndarray, float]:
    """Indices of the person's `k` nearest reference samples and the distance to the k-th. `exclude` names reference samples to leave out (the person's own, when they are in the reference)."""
    d = np.sqrt(((ref.pcs - np.asarray(pcs, dtype=np.float64)[: ref.n_pcs]) ** 2).sum(axis=1))
    if exclude:
        d = np.where(np.isin(ref.samples, list(exclude)), np.inf, d)
    idx = np.argsort(d)[: ref.k]
    return idx, float(d[idx[-1]])


def rank_among(scores: np.ndarray, score: float) -> float:
    """The rank of `score` among `scores`, as a percentage, counting half of any equal values (the middle of the step)."""
    s = np.asarray(scores)
    return 100.0 * (float((s < score).sum()) + 0.5 * float((s == score).sum())) / len(s)


def neighbor_percentile(ref: Reference, ref_scores: np.ndarray, pcs: np.ndarray, score: float, exclude: set[str] | None = None) -> dict:
    """The person's percentile among their nearest reference samples, or the reason there is none."""
    idx, far = neighbors_of(ref, pcs, exclude)
    if far > ref.kth_distance_limit:
        return {"applied": False, "reason": f"the person's {ref.k}th nearest reference neighbor is {far:.1f} away in ancestry space, further than {100 * LEVERAGE_QUANTILE:g}% of the reference's own people are from theirs "
                                            f"(limit {ref.kth_distance_limit:.1f}): nobody in the reference is close enough to calibrate against", "kth_neighbor_distance": round(far, 2)}
    s = np.asarray(ref_scores)[idx]
    sd = float(s.std())
    z = float((score - s.mean()) / sd) if sd > 0 else 0.0
    return {"applied": True, "percentile": float(rank_among(s, score)), "z": z, "predicted_mean": float(s.mean()), "predicted_sd": sd, "neighbors": len(idx),
            "neighbor_groups": dict(Counter(str(x) for x in ref.labels[idx]).most_common()), "kth_neighbor_distance": round(far, 2)}


# ── the regression cross-check ───────────────────────────────────────────────────────────────────────────────────────

@dataclass(frozen=True)
class ScoreModel:
    """The fitted mean and variance models of one score on the components, and the reference's standardized residuals."""
    n_pcs: int
    mean_coef: np.ndarray                           # (K+1,) intercept then components
    var_coef: np.ndarray                            # (K+1,)
    kappa: float                                    # smearing: makes the fitted variance average to the residuals' own
    z_ref: np.ndarray                               # sorted standardized residuals of the reference
    n_ref: int

    def predict_mean(self, pcs: np.ndarray) -> float:
        return float(self.mean_coef[0] + np.asarray(pcs, dtype=np.float64)[: self.n_pcs] @ self.mean_coef[1:])

    def predict_sd(self, pcs: np.ndarray) -> float:
        v = float(self.var_coef[0] + np.asarray(pcs, dtype=np.float64)[: self.n_pcs] @ self.var_coef[1:])
        return float(sqrt(self.kappa * np.exp(np.clip(v, -30.0, 30.0))))


def fit_score_model(scores: np.ndarray, pcs: np.ndarray, n_pcs: int = REGRESSION_PCS) -> ScoreModel:
    """Fit the mean and variance of `scores` (n,) on the first `n_pcs` columns of `pcs` (n, >= n_pcs): the mean by least squares, the variance on the log scale with a ridge and a smearing factor."""
    s = np.asarray(scores, dtype=np.float64)
    x = np.asarray(pcs, dtype=np.float64)[:, :n_pcs]
    n = len(s)
    design = np.hstack([np.ones((n, 1)), x])
    mean_coef, *_ = np.linalg.lstsq(design, s, rcond=None)
    resid = s - design @ mean_coef
    r2 = resid * resid
    floor = max(float(r2.mean()) * 1e-3, 1e-12)
    sd_x = x.std(axis=0)
    sd_x = np.where(sd_x > 0, sd_x, 1.0)
    zd = np.hstack([np.ones((n, 1)), x / sd_x])
    penalty = np.diag([0.0] + [VARIANCE_RIDGE] * n_pcs)
    coef_z = np.linalg.solve(zd.T @ zd + penalty, zd.T @ np.log(r2 + floor))
    var_coef = np.concatenate([[coef_z[0]], coef_z[1:] / sd_x])           # z is x scaled, not centered, so the intercept is the same for x
    fitted = design @ var_coef
    kappa = float(np.mean(r2 / np.exp(fitted)))
    sd = np.sqrt(kappa * np.exp(fitted))
    return ScoreModel(n_pcs=n_pcs, mean_coef=mean_coef, var_coef=var_coef, kappa=kappa, z_ref=np.sort(resid / sd), n_ref=n)


def percentile_in(z_ref: np.ndarray, z: float) -> float:
    """The rank of `z` among the sorted reference values, as a percentage, counting half of any equal values."""
    lo = int(np.searchsorted(z_ref, z, side="left"))
    hi = int(np.searchsorted(z_ref, z, side="right"))
    return 100.0 * (lo + 0.5 * (hi - lo)) / len(z_ref)


def apply(model: ScoreModel, score: float, pcs: np.ndarray) -> dict:
    """The regression's calibrated z and percentile for one person."""
    mean, sd = model.predict_mean(pcs), model.predict_sd(pcs)
    z = (score - mean) / sd
    return {"z": float(z), "percentile": float(percentile_in(model.z_ref, z)), "percentile_normal": float(_phi(z) * 100.0), "predicted_mean": float(mean), "predicted_sd": float(sd)}


# ── the reference's score on a set of variants ───────────────────────────────────────────────────────────────────────

def reference_dosages(prs: dict, variants: list[dict]) -> tuple[np.ndarray, list[dict], list[dict]]:
    """Effect-allele dosage of every reference sample at each variant ({rsid, effect_allele, ...}): (n by m matrix, the variants it holds, the variants left out with the reason).

    The panel stores ALT counts at the SNPs of the polygenic panels with their alleles. A variant whose effect allele is the ALT allele takes the count; one whose effect allele is the REF allele takes 2 - count; one whose
    effect allele is neither, or that the reference does not hold, is left out and named."""
    index = {str(r): i for i, r in enumerate(prs.get("rsid", []))}
    cols, kept, left = [], [], []
    g = prs["genotypes"]
    for v in variants:
        i = index.get(v["rsid"])
        if i is None:
            left.append({"rsid": v["rsid"], "reason": "not in the reference"})
            continue
        eff = str(v["effect_allele"]).upper()
        ref, alt = str(prs["ref"][i]), str(prs["alt"][i])
        col = g[:, i].astype(np.float64)
        if (col < 0).any():
            left.append({"rsid": v["rsid"], "reason": "missing genotypes in the reference"})
            continue
        if eff == alt:
            cols.append(col)
        elif eff == ref:
            cols.append(2.0 - col)
        else:
            left.append({"rsid": v["rsid"], "reason": f"effect allele {eff} is neither of the reference's alleles ({ref}/{alt})"})
            continue
        kept.append(v)
    mat = np.column_stack(cols) if cols else np.zeros((g.shape[0], 0))
    return mat, kept, left


def reference_scores(prs: dict, variants: list[dict]) -> tuple[np.ndarray, list[dict], list[dict]]:
    """Each reference sample's score on `variants` (sum of log OR x dosage): (scores, the variants used, the variants left out)."""
    mat, kept, left = reference_dosages(prs, variants)
    beta = np.array([v["log_or"] for v in kept], dtype=np.float64)
    return mat @ beta if len(kept) else np.zeros(mat.shape[0]), kept, left


def calibrate_score(prs: dict, ref: Reference, used: list[dict], score: float, pcs: np.ndarray, exclude: set[str] | None = None, regression_pcs: np.ndarray | None = None) -> dict:
    """Calibrate one person's score on the variants `used` ({rsid, effect_allele, log_or, ...}) against the reference.

    `ref` is `make_reference(...)` of the reference's coordinates in the same sample order as `prs["genotypes"]`; `pcs` are the person's coordinates (shrinkage already corrected). `regression_pcs` is the reference's own
    coordinates for the cross-check (as many components as `REGRESSION_PCS`); without it the cross-check is not made. When some of the variants the person's score used are not in the reference the result says so and is not applied."""
    base = {"method": f"rank among the {ref.k} nearest reference people in ancestry (1000 Genomes unrelated samples, first {ref.n_pcs} principal components)", "n_pcs": ref.n_pcs, "n_ref": len(ref.labels),
            "n_variants": len(used)}
    ref_scores, kept, left = reference_scores(prs, used)
    if left or not kept:
        why = ("the reference does not hold every variant of this score on the same alleles: " + "; ".join(f"{x['rsid']} ({x['reason']})" for x in left)) if left else "no variant of this score is in the reference"
        return {**base, "applied": False, "reason": why, "variants_left_out": left}
    out = {**base, **neighbor_percentile(ref, ref_scores, pcs, score, exclude)}
    if out.get("applied") and regression_pcs is not None:
        try:
            keep = ~np.isin(ref.samples, list(exclude)) if exclude else np.ones(len(ref_scores), dtype=bool)
            reg = apply(fit_score_model(ref_scores[keep], regression_pcs[keep], REGRESSION_PCS), score, pcs)
            out["regression_check"] = {"percentile": round(reg["percentile"], 1), "z": round(reg["z"], 3), "agrees_within_15_points": abs(reg["percentile"] - out["percentile"]) <= 15.0}
        except np.linalg.LinAlgError:
            pass
    return out
