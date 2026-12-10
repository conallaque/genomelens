# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The held-out test of the principal-component model (`tools/benchmark/ancestry_pca_validation.py`, X1) on a SYNTHETIC panel: three populations from one ancestral frequency (Fst 0.05), NOT REAL PEOPLE."""
from __future__ import annotations

import numpy as np

from tools.benchmark import ancestry_pca_validation as V


def _world(n_per=60, m=2500, seed=4):
    rng = np.random.default_rng(seed)
    anc = rng.uniform(0.1, 0.9, m)
    groups = ("AAA", "BBB", "CCC")
    pops = {g: rng.beta(anc * 0.95 / 0.05, (1 - anc) * 0.95 / 0.05) for g in groups}
    x = np.vstack([rng.binomial(2, pops[g], size=(n_per, m)).astype(float) for g in groups])
    labels = np.repeat(groups, n_per)
    sub = np.array([f"{g}{i % 2}" for g in groups for i in range(n_per)])
    return x, labels, sub


def test_a_held_out_test_on_three_populations_calls_almost_everyone_right_and_reports_what_it_measured():
    x, labels, sub = _world()
    res = V.cross_validate(x, labels, sub, n_folds=5, seed=1, pcs=(2, 4), coverage=(1.0, 0.5))
    assert res["n_samples"] == 180 and res["n_snps"] == 2500 and res["folds"] == 5 and res["groups"] == ["AAA", "BBB", "CCC"]
    full = next(r for r in res["results"] if r["coverage"] == 1.0 and r["n_pcs"] == 2)
    assert full["accuracy"] > 0.95 and all(v["recall"] > 0.9 for v in full["per_group"].values())
    assert sum(sum(row.values()) for row in full["confusion"].values()) == 180, "every sample is called exactly once"
    half = next(r for r in res["results"] if r["coverage"] == 0.5 and r["n_pcs"] == 2)
    assert half["accuracy"] > 0.9, "half the SNPs read still lands with the group"
    assert len(res["shrinkage_by_component"]) == 4 and all(0 < f <= 2 for f in res["shrinkage_by_component"])


def test_a_larger_margin_is_a_surer_call_and_the_bands_cover_every_sample():
    x, labels, sub = _world(seed=9)
    res = V.cross_validate(x, labels, None, n_folds=5, seed=2, pcs=(2,), coverage=(1.0,))
    bands = res["results"][0]["margin_bands"]
    assert sum(b["n"] for b in bands) == 180
    top = bands[-1]
    assert top["n"] > 100 and top["accuracy"] >= 0.97


def test_the_report_is_markdown_with_one_row_per_setting_and_no_sample_names():
    x, labels, sub = _world(n_per=40, m=1500)
    res = V.cross_validate(x, labels, sub, n_folds=4, seed=3, pcs=(2, 4), coverage=(1.0,))
    md = V.render_markdown(res, {"source": {"genotypes": "synthetic", "sha256": "abc"}})
    assert md.startswith("# Ancestry principal-component model") and "synthetic" in md and md.count("| 100% |") == 2 and "S000" not in md
