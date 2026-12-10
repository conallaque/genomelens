# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Held-out window accuracy of the panel's local-ancestry call (`ancestry/pc_local.py`), leave-one-out over the reference's own people. 2026-12-02 (lane D).

    python3 -m tools.benchmark.validate_local_ancestry_panel [--per-group 100] [--seed 3]

For each sampled person of a non-admixed superpopulation (EUR, AFR, EAS, SAS), the per-group frequencies are recomputed WITHOUT that person, every 5 Mb window is called from the person's own
genotypes, and the call is scored against the recorded superpopulation (every window of a non-admixed person is that group). Prints the accuracy by gap band: the figures `pc_local.BANDS` carries.
AMR is not scored: it is an admixed label, so a window's true group is not the label. Public reference data only.
"""
from __future__ import annotations

import argparse

import numpy as np

from ancestry import pc_local as L
from ancestry import pc_panel


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--per-group", type=int, default=100)
    ap.add_argument("--seed", type=int, default=3)
    args = ap.parse_args(argv)
    panel = pc_panel.load()
    if panel is None:
        print("the ancestry panel is not installed")
        return 2
    rng = np.random.default_rng(args.seed)
    sup = np.asarray(panel.superpop).astype(str)
    chosen = [i for s in ("EUR", "AFR", "EAS", "SAS") for i in rng.choice(np.flatnonzero(sup == s), args.per_group, replace=False)]
    pos = panel.pos38.astype(float) / 1e6
    gaps, right = [], []
    for i in chosen:
        d = panel.genotypes[i].astype(float)
        d[d < 0] = np.nan
        for w in L.window_calls(panel.chrom, pos, d, L.group_frequencies(panel, exclude=d)):
            gaps.append(w["gap"])
            right.append(w["call"] == sup[i])
    gaps, right = np.array(gaps), np.array(right)
    print(f"{len(chosen)} people, {len(gaps):,} windows, accuracy {right.mean():.4f}")
    for lo, hi in [(0, 1), (1, 2.3), (2.3, 5), (5, 10), (10, float("inf"))]:
        m = (gaps >= lo) & (gaps < hi)
        print(f"gap {lo} to {hi}: {int(m.sum()):,} windows, {right[m].mean():.4f}" if m.sum() else f"gap {lo} to {hi}: none")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
