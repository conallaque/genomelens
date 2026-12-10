# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The principal-component model of ancestry: fit on a reference genotype matrix, project one person onto it, classify the projection (X1, 2026-11-27).

Layer: ancestry (pure numpy, no sklearn, no I/O). `ancestry/pc_panel.py` reads and writes the reference file this model is fit on; `tools/benchmark/ancestry_pca_validation.py` holds the
held-out tests; `risk/prs_calibration.py` consumes the coordinates.

WHY ITS OWN MODULE. The program's ancestry path (`ancestry/pca.py`) fits a 4-component PCA of whatever markers a person has, on every run, from a matrix of a few hundred markers it has never had, and falls back
to twelve typed frequencies that make no call. A model fit once, offline, on tens of thousands of common SNPs of the 1000 Genomes unrelated samples, and projected onto, is the standard way to read an individual's
ancestry and is the thing the polygenic percentile's ancestry calibration (`risk/prs_calibration.py`) needs: the percentile of a score depends on where the person sits among the reference, not on a label.

THE MODEL.
  * A SNP is read as the count of its ALT allele (0, 1, 2) and standardized by the reference's ALT frequency p: y = (g - 2p) / sqrt(2p(1-p)) (Patterson 2006). A missing call stays missing; it is never replaced by a reference
    genotype, because that would pull every person toward the reference's average.
  * The reference matrix Y (samples by SNPs, standardized) is decomposed Y = U S V'. The reference's coordinates are U S, the SNP loadings are V (orthonormal columns).
  * A person is projected by least squares on the SNPs that were read, z = argmin ||y_O - V_O z||, which is V' y when every SNP was read and still answers when some were not. A small ridge keeps the normal
    equations solvable when a few SNPs carry most of what was read.
  * A projection onto a basis fit WITHOUT the person is shrunk toward the origin (the basis was not fit with them): the shrinkage is largest for the weakest components. `shrinkage_factors` measures it by leaving each
    reference sample out of the basis (a held-out fold) and the projection can divide it out (`project(..., unshrink=...)`); whether to is decided by the held-out test, not assumed.
  * The classifier is a linear discriminant on the first K components: group means, one pooled covariance, equal priors. Its log posteriors give a margin between the best group and the next, in nats: the quantity
    the earlier panel experiment (D20, `docs/evidence/ANCESTRY-PANEL-EXPERIMENT.md`) used to say when a call is earned.
"""
from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np

#: the components a call reads, unless a model says otherwise: the held-out test chose it (`docs/evidence/ANCESTRY-PCA-REFERENCE.md`)
DEFAULT_PCS = 8
#: ridge on the projection's normal equations, relative to their mean diagonal: negligible unless the read SNPs are few or collinear
RIDGE = 1e-6


def standardize(dosage: np.ndarray, alt_freq: np.ndarray) -> np.ndarray:
    """`(g - 2p) / sqrt(2p(1-p))`, NaN where `g` is NaN. `dosage` is (n, m) or (m,); `alt_freq` is (m,), strictly between 0 and 1."""
    p = np.asarray(alt_freq, dtype=np.float64)
    return (np.asarray(dosage, dtype=np.float64) - 2.0 * p) / np.sqrt(2.0 * p * (1.0 - p))


@dataclass
class PcModel:
    """A fit: the reference's ALT frequencies, the loadings, the singular values and the reference's own coordinates."""
    alt_freq: np.ndarray                          # (m,) in the reference
    loadings: np.ndarray                          # (m, K), orthonormal columns
    singular_values: np.ndarray                   # (K,)
    ref_pcs: np.ndarray                           # (n, K): the reference samples' coordinates, U S
    labels: np.ndarray                            # (n,) the group of each reference sample (the superpopulation)
    n_samples: int = 0
    shrinkage: np.ndarray | None = field(default=None)      # (K,) factors a held-out projection is shrunk by, if measured (<= 1)

    @property
    def n_pcs(self) -> int:
        return int(self.loadings.shape[1])


def fit(dosage: np.ndarray, labels, n_pcs: int = 20, alt_freq: np.ndarray | None = None) -> PcModel:
    """Fit the model on a reference matrix `dosage` (n samples by m SNPs, ALT counts 0 to 2, NaN allowed: a missing call is set to the SNP's own mean, which is zero after standardizing).

    The decomposition goes through the n-by-n Gram matrix, which is exact and fast when m is much larger than n. `alt_freq` is computed from the matrix when it is not given."""
    g = np.asarray(dosage, dtype=np.float64)
    n, m = g.shape
    p = np.nanmean(g, axis=0) / 2.0 if alt_freq is None else np.asarray(alt_freq, dtype=np.float64)
    if np.any((p <= 0) | (p >= 1)):
        raise ValueError("a SNP with an ALT frequency of 0 or 1 carries nothing: the panel selection must have removed it")
    y = standardize(g, p)
    y[np.isnan(y)] = 0.0
    k = min(int(n_pcs), n - 1)
    gram = y @ y.T
    w, u = np.linalg.eigh(gram)
    order = np.argsort(w)[::-1][:k]
    w, u = w[order], u[:, order]
    s = np.sqrt(np.clip(w, 0.0, None))
    v = (y.T @ u) / np.where(s > 0, s, 1.0)
    return PcModel(alt_freq=p, loadings=v, singular_values=s, ref_pcs=u * s, labels=np.asarray(labels), n_samples=n)


@dataclass
class Projection:
    """One person's coordinates and what they were read from."""
    pcs: np.ndarray                                # (K,)
    n_used: int                                    # SNPs read
    n_panel: int                                   # SNPs in the panel
    coverage: float                                # n_used / n_panel


def project(model: PcModel, dosage: np.ndarray, n_pcs: int | None = None, unshrink: bool = False) -> Projection:
    """Project one person (`dosage`: ALT counts per panel SNP, NaN where not read) onto the first `n_pcs` components by least squares on the SNPs that were read."""
    k = model.n_pcs if n_pcs is None else min(int(n_pcs), model.n_pcs)
    y = standardize(np.asarray(dosage, dtype=np.float64), model.alt_freq)
    obs = ~np.isnan(y)
    n_used = int(obs.sum())
    if n_used < max(k * 20, 100):
        raise ValueError(f"{n_used} panel SNPs were read; the projection needs at least {max(k * 20, 100)} for {k} components")
    v = model.loadings[obs, :k]
    a = v.T @ v
    a += RIDGE * np.trace(a) / k * np.eye(k)
    z = np.linalg.solve(a, v.T @ y[obs])
    if unshrink and model.shrinkage is not None:
        z = z / model.shrinkage[:k]
    return Projection(pcs=z, n_used=n_used, n_panel=len(y), coverage=n_used / len(y))


def project_many(model: PcModel, dosage: np.ndarray, n_pcs: int | None = None, unshrink: bool = False) -> np.ndarray:
    """`project` for each row of an (n, m) matrix with no missing calls: the coordinates (n, K). Used by the held-out tests, where the read set is the whole panel."""
    k = model.n_pcs if n_pcs is None else min(int(n_pcs), model.n_pcs)
    y = standardize(np.asarray(dosage, dtype=np.float64), model.alt_freq)
    y[np.isnan(y)] = 0.0
    z = y @ model.loadings[:, :k]
    if unshrink and model.shrinkage is not None:
        z = z / model.shrinkage[:k]
    return z


@dataclass
class Discriminant:
    """A linear discriminant over the first K components: equal priors, one pooled covariance."""
    groups: list[str]
    means: np.ndarray                              # (G, K)
    precision: np.ndarray                          # (K, K) inverse of the pooled covariance
    n_pcs: int


def fit_discriminant(coords: np.ndarray, labels, n_pcs: int) -> Discriminant:
    labels = np.asarray(labels)
    groups = sorted({str(x) for x in labels})
    x = coords[:, :n_pcs]
    means = np.vstack([x[labels == g].mean(axis=0) for g in groups])
    centered = np.vstack([x[labels == g] - means[i] for i, g in enumerate(groups)])
    cov = centered.T @ centered / max(len(centered) - len(groups), 1)
    cov += 1e-9 * np.trace(cov) / n_pcs * np.eye(n_pcs)
    return Discriminant(groups=groups, means=means, precision=np.linalg.inv(cov), n_pcs=n_pcs)


def log_posteriors(disc: Discriminant, pcs: np.ndarray) -> dict[str, float]:
    """Log posterior of each group for one person (equal priors), normalized to sum to one in probability."""
    x = np.asarray(pcs, dtype=np.float64)[: disc.n_pcs]
    d = disc.means - x
    score = -0.5 * np.einsum("gi,ij,gj->g", d, disc.precision, d)
    score -= score.max()
    logp = score - np.log(np.exp(score).sum())
    return {g: float(v) for g, v in zip(disc.groups, logp, strict=True)}


def call(disc: Discriminant, pcs: np.ndarray) -> dict:
    """The best group, the runner-up and the margin between their log posteriors in nats (0 when only one group)."""
    lp = log_posteriors(disc, pcs)
    ranked = sorted(lp.items(), key=lambda kv: -kv[1])
    margin = ranked[0][1] - ranked[1][1] if len(ranked) > 1 else 0.0
    return {"best": ranked[0][0], "runner_up": ranked[1][0] if len(ranked) > 1 else None, "margin_nats": float(margin),
            "posteriors": {g: float(np.exp(v)) for g, v in lp.items()}}


def shrinkage_factors(dosage: np.ndarray, labels, n_pcs: int, n_folds: int = 10, seed: int = 0) -> np.ndarray:
    """How much a projection onto a basis fit without the person is shrunk, per component (<= 1): across `n_folds`, fit on the other folds and project the held-out ones, and regress the held-out coordinates on
    the coordinates the same people have in a basis that includes them (rotated onto the held-out fit by orthogonal Procrustes per fold, because a component's sign and a near-tie's order are not fixed)."""
    rng = np.random.default_rng(seed)
    n = dosage.shape[0]
    folds = rng.permutation(n) % n_folds
    full = fit(dosage, labels, n_pcs=n_pcs)
    num = np.zeros(n_pcs)
    den = np.zeros(n_pcs)
    for f in range(n_folds):
        train, test = folds != f, folds == f
        m = fit(dosage[train], np.asarray(labels)[train], n_pcs=n_pcs)
        held = project_many(m, dosage[test], n_pcs)
        inc = full.ref_pcs[test]
        # rotate the full-fit coordinates of the held-out people onto the held-out fit's axes through the training people's coordinates under both bases
        a, b = full.ref_pcs[train], m.ref_pcs
        u, _, vt = np.linalg.svd(a.T @ b)
        rot = u @ vt
        inc_rot = inc @ rot
        num += (held * inc_rot).sum(axis=0)
        den += (inc_rot * inc_rot).sum(axis=0)
    return np.clip(num / np.where(den > 0, den, 1.0), 1e-3, 1.5)
