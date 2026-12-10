#!/usr/bin/env python3
# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Held-out test of the ancestry calibration of the polygenic percentiles on the reference panel (X1, 2026-11-27).

Layer: outside the product (benchmark tooling). It reads the panel (`ancestry/pc_panel.py`) and the curated panels (`risk/prs.py::PRS_PANELS`) and answers the question the calibration is for: in a population whose ancestry
differs, what share of people does the program put at or above the 80th and 95th percentiles, where it starts to call a score Elevated and High, and where a finding is priced? If a percentile means what it says, 20% of
any group are at or above the 80th and 5% at or above the 95th.

THE TEST. The reference's unrelated samples are split into folds (ten by default, seeded). For each fold the whole procedure is fit on the other folds: the principal-component model (`ancestry/pc_model.py`), then for each
panel the regression of the score on the components (`risk/prs_calibration.py`). The held-out samples are projected as a person would be (onto a basis fit without them), scored, standardized and ranked against the
training samples' standardized residuals. Per superpopulation it reports the share at or above the 80th and the 95th percentile and the mean and spread of the standardized score, for:
    eur_hwe     what the program does today: the exact rank under the panel's own European Hardy-Weinberg model, read from the curated allele frequencies (`risk.score_distribution.exact_percentile`);
    blind       the rank among the training scores with no regard to ancestry (the empirical distribution of the whole reference);
    K = 2, 4, ...  the calibrated percentile on that many components, with and without the correction for the shrinkage of a projection onto a basis fit without the person.
It also checks each curated allele frequency against the reference's European frequency (a mismatch is an effect-allele or strand error or an out-of-date frequency).

Run:  python3 -m tools.benchmark.prs_calibration_validation --panel PATH [--folds 10] [--pcs 0,2,4,6,8] [--json OUT.json] [--md OUT.md]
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
from risk import prs_calibration as C  # noqa: E402
from risk.score_distribution import exact_percentile  # noqa: E402

TARGETS = (80.0, 95.0)


def allele_check(prs: dict, superpop: np.ndarray, panels: dict) -> list[dict]:
    """Each curated variant's allele frequency against the reference's European frequency of the same allele; a gap of 0.15 or more is listed."""
    index = {str(r): i for i, r in enumerate(prs["rsid"])}
    eur = np.asarray(superpop) == "EUR"
    out = []
    for name, p in panels.items():
        for v in p["variants"]:
            i = index.get(v["rsid"])
            if i is None:
                out.append({"panel": name, "rsid": v["rsid"], "problem": "not in the reference"})
                continue
            eff = v["effect_allele"].upper()
            alt_f = float(prs["genotypes"][eur, i].mean() / 2.0)
            if eff == str(prs["alt"][i]):
                f = alt_f
            elif eff == str(prs["ref"][i]):
                f = 1.0 - alt_f
            else:
                out.append({"panel": name, "rsid": v["rsid"], "problem": f"effect allele {eff} is neither of the reference's alleles ({prs['ref'][i]}/{prs['alt'][i]})"})
                continue
            if abs(f - v["af"]) >= 0.15:
                out.append({"panel": name, "rsid": v["rsid"], "problem": f"curated frequency {v['af']:.2f}, reference European {f:.2f}"})
    return out


def _shares(pct: np.ndarray, z: np.ndarray, groups: np.ndarray, names: list[str]) -> dict:
    """Per group, over the people who were given a percentile (a person the method refuses is left out of the shares and counted in `refused`)."""
    out = {}
    for g in names:
        s = (groups == g) & ~np.isnan(pct)
        out[g] = {"n": int(s.sum()), "ge80": round(float((pct[s] >= 80).mean()), 4), "ge95": round(float((pct[s] >= 95).mean()), 4), "z_mean": round(float(np.nanmean(z[s])), 3), "z_sd": round(float(np.nanstd(z[s])), 3)}
    return out


def validate(genotypes: np.ndarray, labels, prs: dict, panels: dict, n_folds: int = 10, seed: int = 0, pcs=(0, 2, 4, 6, 8), n_fit_pcs: int = 12, knn=(), knn_pcs=(6,)) -> dict:
    """The held-out test. `genotypes` is the panel's matrix (samples by PCA SNPs, NaN missing), `prs` its polygenic arrays."""
    labels = np.asarray(labels)
    names = sorted({str(x) for x in labels})
    n = genotypes.shape[0]
    fold = np.random.default_rng(seed).permutation(n) % n_folds
    ks = [k for k in pcs if k > 0]
    max_k = max([*ks, *knn_pcs] if knn else ks) if (ks or knn) else 0
    # per panel: arrays over all samples of the held-out percentile and z, by method
    prepared = {}
    for pname, p in panels.items():
        mat, kept, left = C.reference_dosages(prs, p["variants"])
        if left or len(kept) < 3:
            prepared[pname] = {"skipped": True, "left_out": left}
            continue
        beta = np.array([v["log_or"] for v in kept])
        scores = mat @ beta
        hwe_pct = np.array([exact_percentile([(v["log_or"], v["af"]) for v in kept], list(mat[i])) for i in range(n)])
        exp = float(sum(v["log_or"] * 2 * v["af"] for v in kept))
        sd = float(np.sqrt(sum(v["log_or"] ** 2 * 2 * v["af"] * (1 - v["af"]) for v in kept)))
        prepared[pname] = {"skipped": False, "scores": scores, "n_variants": len(kept), "hwe_pct": hwe_pct, "hwe_z": (scores - exp) / sd, "out": {}}
        prepared[pname]["out"]["eur_hwe"] = (hwe_pct, prepared[pname]["hwe_z"])
        for k in ks:
            for un in (False, True):
                prepared[pname]["out"][f"K{k}" + ("_unshrunk" if un else "")] = (np.zeros(n), np.zeros(n))
        prepared[pname]["out"]["blind"] = (np.zeros(n), np.zeros(n))
        for kk in knn:
            for pp in knn_pcs:
                prepared[pname]["out"][f"neighbors{kk}_pc{pp}"] = (np.full(n, np.nan), np.full(n, np.nan))
    shrink_cache = {}
    if ks or knn:
        full = M.fit(genotypes, labels, n_pcs=max_k)
    for f in range(n_folds):
        train, test = fold != f, fold == f
        if ks or knn:
            model = M.fit(genotypes[train], labels[train], n_pcs=max(n_fit_pcs, max_k))
            held = M.project_many(model, genotypes[test], max_k)
            a, b = full.ref_pcs[train], model.ref_pcs[:, :max_k]
            u, _, vt = np.linalg.svd(a.T @ b)
            inc = full.ref_pcs[test] @ (u @ vt)
            shrink_cache[f] = np.clip((held * inc).sum(axis=0) / (inc * inc).sum(axis=0), 0.05, 1.5)
        for d in prepared.values():
            if d["skipped"]:
                continue
            s_tr, s_te = d["scores"][train], d["scores"][test]
            zt = (s_te - s_tr.mean()) / s_tr.std()
            ref_sorted = np.sort((s_tr - s_tr.mean()) / s_tr.std())
            d["out"]["blind"][0][test] = [C.percentile_in(ref_sorted, z) for z in zt]
            d["out"]["blind"][1][test] = zt
            for pp in knn_pcs:
                for kk in knn:
                    # the shipped functions: the reference of the training samples, then each held-out person ranked among their nearest (None where the leverage limit refuses them)
                    ref = C.make_reference(model.ref_pcs, labels[train], np.arange(int(train.sum())).astype(str), k=kk, n_pcs=pp)
                    pcs_te = held[:, :pp] / shrink_cache[f][:pp]
                    res = [C.neighbor_percentile(ref, s_tr, pcs_te[i], s_te[i]) for i in range(len(s_te))]
                    d["out"][f"neighbors{kk}_pc{pp}"][0][test] = [r["percentile"] if r["applied"] else np.nan for r in res]
                    d["out"][f"neighbors{kk}_pc{pp}"][1][test] = [r["z"] if r["applied"] else np.nan for r in res]
            for k in ks:
                sm = C.fit_score_model(s_tr, model.ref_pcs[:, :k], k)
                for un in (False, True):
                    pcs_te = held[:, :k] / (shrink_cache[f][:k] if un else 1.0)
                    res = [C.apply(sm, s_te[i], pcs_te[i]) for i in range(len(s_te))]
                    d["out"][f"K{k}" + ("_unshrunk" if un else "")][0][test] = [r["percentile"] for r in res]
                    d["out"][f"K{k}" + ("_unshrunk" if un else "")][1][test] = [r["z"] for r in res]
    results = {}
    for pname, d in prepared.items():
        if d["skipped"]:
            results[pname] = {"skipped": True, "left_out": d["left_out"]}
            continue
        results[pname] = {"n_variants": d["n_variants"], "methods": {m: _shares(pc, z, labels, names) for m, (pc, z) in d["out"].items()},
                          "refused": {m: int(np.isnan(pc).sum()) for m, (pc, _z) in d["out"].items() if np.isnan(pc).any()}}
    # one number per method: the largest gap from 20% and 5% over every panel and group, and how many of the cells are within two binomial errors
    summary = {}
    methods = next(iter(r["methods"] for r in results.values() if not r.get("skipped")), {}).keys()
    for m in methods:
        gaps80, gaps95, within = [], [], 0
        cells = 0
        for r in results.values():
            if r.get("skipped"):
                continue
            for v in r["methods"][m].values():
                se80, se95 = np.sqrt(0.2 * 0.8 / v["n"]), np.sqrt(0.05 * 0.95 / v["n"])
                gaps80.append(abs(v["ge80"] - 0.2))
                gaps95.append(abs(v["ge95"] - 0.05))
                within += int(abs(v["ge80"] - 0.2) <= 2 * se80 and abs(v["ge95"] - 0.05) <= 2 * se95)
                cells += 1
        summary[m] = {"max_gap_ge80": round(float(max(gaps80)), 4), "mean_gap_ge80": round(float(np.mean(gaps80)), 4), "max_gap_ge95": round(float(max(gaps95)), 4),
                      "mean_gap_ge95": round(float(np.mean(gaps95)), 4), "cells_within_2se": within, "cells": cells}
    return {"n_samples": int(n), "folds": n_folds, "groups": names, "panels": results, "summary": summary,
            "shrinkage_by_component": [round(float(np.mean([shrink_cache[f][i] for f in shrink_cache])), 3) for i in range(max_k)] if ks else []}


def render_markdown(res: dict, checks: list[dict] | None = None, panel_meta: dict | None = None) -> str:
    L = ["# Ancestry calibration of the polygenic percentiles: held-out test", "",
         f"{res['n_samples']:,} unrelated reference samples, {res['folds']}-fold: every step is fit without the held-out fold. The share of each superpopulation at or above the 80th and 95th percentile (the target is 20% and 5%). Aggregate numbers only.", ""]
    if panel_meta:
        L += [f"Reference: {panel_meta.get('source', {}).get('genotypes', '?')}; archive SHA-256 `{panel_meta.get('source', {}).get('sha256', '?')}`.", ""]
    L += ["## Across the seven panels and five groups (35 cells per method)", "", "| method | mean gap from 20% | worst gap from 20% | mean gap from 5% | worst gap from 5% | cells within 2 standard errors |", "|---|---|---|---|---|---|"]
    for m, s in res["summary"].items():
        L.append(f"| {m} | {s['mean_gap_ge80']:.1%} | {s['max_gap_ge80']:.1%} | {s['mean_gap_ge95']:.1%} | {s['max_gap_ge95']:.1%} | {s['cells_within_2se']} of {s['cells']} |")
    if res.get("shrinkage_by_component"):
        L += ["", "Shrinkage of a held-out projection per component (1 = none): " + ", ".join(f"PC{i + 1} {x:.2f}" for i, x in enumerate(res["shrinkage_by_component"]))]
    for pname, r in res["panels"].items():
        L += ["", f"### {pname}", ""]
        if r.get("skipped"):
            L += ["Not tested: " + "; ".join(f"{x['rsid']} ({x['reason']})" for x in r["left_out"]), ""]
            continue
        L += [f"{r['n_variants']} variants. Share at or above the 80th / 95th percentile:", "", "| method | " + " | ".join(res["groups"]) + " |", "|---|" + "---|" * len(res["groups"])]
        for m, v in r["methods"].items():
            L.append(f"| {m} | " + " | ".join(f"{v[g]['ge80']:.1%} / {v[g]['ge95']:.1%}" for g in res["groups"]) + " |")
    if checks:
        L += ["", "## Curated allele frequencies against the reference's European frequency (gap of 0.15 or more)", ""] + [f"- {c['panel']}: {c['rsid']}: {c['problem']}" for c in checks]
    return "\n".join(L) + "\n"


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--panel", type=Path, default=None)
    ap.add_argument("--folds", type=int, default=10)
    ap.add_argument("--pcs", default="0,2,4,6,8")
    ap.add_argument("--knn", default="", help="neighbor counts for the nonparametric comparison, e.g. 50,100,200")
    ap.add_argument("--knn-pcs", default="6", help="components the neighbors are found in, e.g. 4,6,8")
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--json", type=Path)
    ap.add_argument("--md", type=Path)
    args = ap.parse_args(argv)
    panel = pc_panel.load(args.panel)
    if panel is None or not panel.prs:
        print("no panel with polygenic arrays installed")
        return 2
    from risk.prs import PRS_PANELS
    g = panel.genotypes.astype(np.float64)
    g[panel.genotypes < 0] = np.nan
    res = validate(g, panel.superpop, panel.prs, PRS_PANELS, n_folds=args.folds, seed=args.seed, pcs=tuple(int(x) for x in args.pcs.split(",")),
                   knn=tuple(int(x) for x in args.knn.split(",") if x), knn_pcs=tuple(int(x) for x in args.knn_pcs.split(",")))
    checks = allele_check(panel.prs, panel.superpop, PRS_PANELS)
    res["allele_check"] = checks
    res["panel_meta"] = {k: panel.meta.get(k) for k in ("name", "built", "n_snps", "n_samples", "source", "chain", "rules")}
    if args.json:
        args.json.write_text(json.dumps(res, indent=1, sort_keys=True, default=float), encoding="utf-8")
    md = render_markdown(res, checks, panel.meta)
    if args.md:
        args.md.write_text(md, encoding="utf-8")
    print(md)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
