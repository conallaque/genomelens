#!/usr/bin/env python3
# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Held-out test of the principal-component model of ancestry on the reference panel (X1, 2026-11-27).

Layer: outside the product (benchmark tooling). It reads the panel (`ancestry/pc_panel.py`, the file `tools/builders/build_kgp_pca_panel.py` writes) and answers: when a person is NOT in the reference, does their
projection land with their own group, how confident is a call of a given margin, and how much does it matter how many SNPs were read?

THE TEST. The reference's unrelated samples are split into `--folds` folds (ten by default, seeded). For each fold the model is fit on the other folds (the decomposition, the discriminant) and the held-out samples
are projected exactly as a person would be: by least squares on the SNPs that were read, onto a basis that was fit without them. A sample is `right` when the discriminant's best group is its recorded superpopulation.
The same is repeated at several numbers of components, and with a random share of each sample's SNPs masked (`--coverage`), to answer what a chip or a thin sequence does to the call.

WHAT IT REPORTS (aggregate only; no sample is named): accuracy overall and per superpopulation; the confusion counts; accuracy by margin band (the margin is the gap in log posterior, in nats, between the best group and the next:
the quantity the call's confidence is read from); the population-level accuracy (26 populations); and the shrinkage of a held-out projection per component (`pc_model.shrinkage_factors`).

Run:  python3 -m tools.benchmark.ancestry_pca_validation --panel PATH [--folds 10] [--pcs 2,4,6,8,10,12,16] [--coverage 1.0,0.5,0.1,0.02] [--json OUT.json] [--md OUT.md]
"""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parent.parent.parent
sys.path.insert(0, str(ROOT))

from ancestry import pc_model as M  # noqa: E402
from ancestry import pc_panel  # noqa: E402

MARGIN_BANDS = ((0.0, 1.0), (1.0, 2.3), (2.3, 5.0), (5.0, float("inf")))


def _genotypes(panel: pc_panel.PcPanel) -> np.ndarray:
    g = panel.genotypes.astype(np.float64)
    g[panel.genotypes < 0] = np.nan
    return g


def folds_of(n: int, n_folds: int, seed: int) -> np.ndarray:
    return np.random.default_rng(seed).permutation(n) % n_folds


def cross_validate(genotypes: np.ndarray, labels, pops=None, n_folds: int = 10, seed: int = 0, pcs=(2, 4, 8, 12), coverage=(1.0,), n_fit_pcs: int = 20) -> dict:
    """The held-out test on a genotype matrix (samples by SNPs, ALT counts, NaN missing)."""
    labels = np.asarray(labels)
    groups = sorted({str(x) for x in labels})
    n, m = genotypes.shape
    fold = folds_of(n, n_folds, seed)
    max_k = max(pcs)
    rng = np.random.default_rng(seed + 1)
    rows: dict = {}
    pop_rows: dict = {}
    for cov in coverage:
        for k in pcs:
            rows[(cov, k)] = {"right": np.zeros(n, dtype=bool), "margin": np.zeros(n), "called": np.empty(n, dtype=object)}
            pop_rows[(cov, k)] = np.zeros(n, dtype=bool)
    shrink_num = np.zeros(max_k)
    shrink_den = np.zeros(max_k)
    inc = M.fit(genotypes, labels, n_pcs=max_k)                       # the basis that includes everyone: what a held-out projection is compared with
    for f in range(n_folds):
        train, test = fold != f, fold == f
        model = M.fit(genotypes[train], labels[train], n_pcs=max(n_fit_pcs, max_k))
        discs = {k: M.fit_discriminant(model.ref_pcs, labels[train], k) for k in pcs}
        pop_discs = {k: M.fit_discriminant(model.ref_pcs, np.asarray(pops)[train], k) for k in pcs} if pops is not None else {}
        test_idx = np.flatnonzero(test)
        full = M.project_many(model, genotypes[test], max_k)
        for cov in coverage:
            if cov >= 1.0:
                proj = {k: full[:, :k] for k in pcs}
            else:
                proj = {k: np.zeros((len(test_idx), k)) for k in pcs}
                for r, i in enumerate(test_idx):
                    row = genotypes[i].copy()
                    row[rng.random(m) >= cov] = np.nan
                    for k in pcs:
                        proj[k][r] = M.project(model, row, k).pcs
            for k in pcs:
                for r, i in enumerate(test_idx):
                    c = M.call(discs[k], proj[k][r])
                    rows[(cov, k)]["right"][i] = c["best"] == str(labels[i])
                    rows[(cov, k)]["margin"][i] = c["margin_nats"]
                    rows[(cov, k)]["called"][i] = c["best"]
                    if pops is not None:
                        pop_rows[(cov, k)][i] = M.call(pop_discs[k], proj[k][r])["best"] == str(pops[i])
        # shrinkage: held-out projection against the coordinates the same people have in a basis that includes them
        a, b = inc.ref_pcs[train], model.ref_pcs[:, :max_k]
        u, _, vt = np.linalg.svd(a.T @ b)
        inc_rot = inc.ref_pcs[test] @ (u @ vt)
        shrink_num += (full[:, :max_k] * inc_rot).sum(axis=0)
        shrink_den += (inc_rot * inc_rot).sum(axis=0)
    out: dict = {"n_samples": int(n), "n_snps": int(m), "folds": n_folds, "groups": groups, "group_sizes": {g: int((labels == g).sum()) for g in groups}, "results": [],
                 "shrinkage_by_component": [round(float(x), 4) for x in np.clip(shrink_num / np.where(shrink_den > 0, shrink_den, 1.0), 0, 2)]}
    for (cov, k), r in rows.items():
        per = {g: {"n": int((labels == g).sum()), "recall": round(float(r["right"][labels == g].mean()), 4)} for g in groups}
        conf = {g: {h: int(((labels == g) & (r["called"] == h)).sum()) for h in groups} for g in groups}
        bands = []
        for lo, hi in MARGIN_BANDS:
            sel = (r["margin"] >= lo) & (r["margin"] < hi)
            bands.append({"from_nats": lo, "to_nats": None if hi == float("inf") else hi, "n": int(sel.sum()), "accuracy": round(float(r["right"][sel].mean()), 4) if sel.any() else None})
        row = {"coverage": cov, "n_pcs": k, "accuracy": round(float(r["right"].mean()), 4), "per_group": per, "confusion": conf, "margin_bands": bands}
        if pops is not None:
            row["population_accuracy"] = round(float(pop_rows[(cov, k)].mean()), 4)
        out["results"].append(row)
    return out


def render_markdown(res: dict, panel_meta: dict | None = None) -> str:
    lines = ["# Ancestry principal-component model: held-out test", "",
             f"{res['n_samples']:,} unrelated reference samples, {res['n_snps']:,} SNPs, {res['folds']}-fold held-out test: each fold is projected onto a model fit without it. Aggregate numbers only.", ""]
    if panel_meta:
        src = panel_meta.get("source", {})
        lines += [f"Reference: {src.get('genotypes', '?')}; archive SHA-256 `{src.get('sha256', '?')}`.", ""]
    lines += ["| coverage | PCs | superpopulation accuracy | population accuracy | " + " | ".join(f"{g} recall" for g in res["groups"]) + " |", "|---|---|---|---|" + "---|" * len(res["groups"])]
    for r in res["results"]:
        pop = f"{100 * r['population_accuracy']:.1f}%" if "population_accuracy" in r else ""
        lines.append(f"| {r['coverage']:.0%} | {r['n_pcs']} | {r['accuracy']:.1%} | {pop} | " + " | ".join(f"{r['per_group'][g]['recall']:.1%}" for g in res["groups"]) + " |")
    heads = [f"{b['from_nats']:g} to {'above' if b['to_nats'] is None else format(b['to_nats'], 'g')}" for b in res["results"][0]["margin_bands"]]
    lines += ["", "Accuracy by margin band (nats; best group against the runner-up), full coverage:", "", "| PCs | " + " | ".join(heads) + " |", "|---|" + "---|" * 4]
    for r in res["results"]:
        if r["coverage"] >= 1.0:
            lines.append(f"| {r['n_pcs']} | " + " | ".join(f"{b['accuracy']:.1%} (n={b['n']})" if b["accuracy"] is not None else "n=0" for b in r["margin_bands"]) + " |")
    lines += ["", "Shrinkage of a held-out projection per component (1 = none): " + ", ".join(f"PC{i + 1} {x:.2f}" for i, x in enumerate(res["shrinkage_by_component"][:12])), ""]
    return "\n".join(lines)


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--panel", type=Path, default=None)
    ap.add_argument("--folds", type=int, default=10)
    ap.add_argument("--pcs", default="2,4,6,8,10,12,16")
    ap.add_argument("--coverage", default="1.0,0.5,0.1,0.02")
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--json", type=Path)
    ap.add_argument("--md", type=Path)
    args = ap.parse_args(argv)
    panel = pc_panel.load(args.panel)
    if panel is None:
        print("no panel installed")
        return 2
    res = cross_validate(_genotypes(panel), panel.superpop, panel.pop, n_folds=args.folds, seed=args.seed, pcs=tuple(int(x) for x in args.pcs.split(",")),
                         coverage=tuple(float(x) for x in args.coverage.split(",")))
    res["panel_meta"] = {k: panel.meta.get(k) for k in ("name", "built", "n_snps", "n_samples", "source", "chain", "rules", "plink2")}
    if args.json:
        args.json.write_text(json.dumps(res, indent=1, sort_keys=True), encoding="utf-8")
    md = render_markdown(res, panel.meta)
    if args.md:
        args.md.write_text(md, encoding="utf-8")
    print(md)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
