# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Local ancestry from the 1000G panel's 30,000 SNPs: one call per 5 Mb window (RC4b-2 / G5, 2026-12-02).

Layer: ancestry. `ancestry/local.py` calls a window from the curated marker panel and, on a whole genome, called about 2% of windows: a window needs markers and the curated panel has a few hundred. The principal-component panel has
30,000 pruned, common SNPs spread over the autosomes (about 50 per 5 Mb window), each with a per-superpopulation frequency in 2,575 unrelated reference people, and `ancestry/pc_callset.py` reads all of them from a whole-genome file.

THE METHOD, unchanged from `local.py` and stated so it is not mistaken for more: per window, the binomial log-likelihood of the person's genotypes under each superpopulation's frequencies; the best group against the runner-up is the call and the gap
is its evidence. No phase, no linkage between windows, no admixture proportion: a window is one question asked of its own SNPs. RFMix or a phased haplotype copying model would do better and is not claimed.

THE CONFIDENCE IS MEASURED (`tools/benchmark/validate_local_ancestry_panel.py`, leave-one-out over the reference's own people, see `docs/evidence/ANCESTRY-PCA-REFERENCE.md`): a window's label is read from its gap in nats, and the
note prints the held-out window accuracy for that band. The reference's frequencies are the person's own group's only where the person is a member of that group, so an admixed person (AMR, or any mixture) shows windows of several groups: that is the signal.
"""
from __future__ import annotations

import numpy as np

SUPERPOPS = ("EUR", "AFR", "EAS", "SAS", "AMR")
WINDOW_MB = 5.0
#: gap bands (nats, best against runner-up) and the held-out window accuracy measured for each (`validate_local_ancestry_panel`); filled from the measured run
BANDS: list[tuple[float, str, float]] = [(5.0, "high", 99.5), (2.3, "moderate", 92.6), (1.0, "low", 74.0)]      # (lower bound in nats, label, held-out window accuracy %), highest first
#: below the last band a window's call is a coin flip (49.0% in the held-out test, four groups), so it is left unassigned rather than painted
UNASSIGNED_BELOW = 1.0
UNASSIGNED_ACCURACY = 49.0


def group_frequencies(panel, exclude: np.ndarray | None = None) -> np.ndarray:
    """(5, m) ALT frequency of every panel SNP in each superpopulation, with a half-count of pseudo-observation so none is 0 or 1. `exclude` is one person's dosage (leave-one-out)."""
    out = np.zeros((len(SUPERPOPS), panel.n_snps))
    sup = np.asarray(panel.superpop).astype(str)
    g = panel.genotypes
    for k, name in enumerate(SUPERPOPS):
        sub = g[sup == name].astype(float)
        sub[sub < 0] = np.nan
        n = np.sum(~np.isnan(sub), axis=0).astype(float) * 2
        s = np.nansum(sub, axis=0)
        if exclude is not None:
            ok = ~np.isnan(exclude)
            n = n - 2 * ok
            s = s - np.where(ok, exclude, 0.0)
        out[k] = (s + 0.5) / (n + 1.0)
    return np.clip(out, 0.002, 0.998)


def window_calls(chrom: np.ndarray, pos_mb: np.ndarray, dosage: np.ndarray, freq: np.ndarray, window_mb: float = WINDOW_MB) -> list[dict]:
    """One dict per (chromosome, window) holding at least one read SNP: best group, runner-up, gap in nats, SNP count."""
    ok = ~np.isnan(dosage)
    idx = np.flatnonzero(ok)
    d = dosage[idx]
    f = freq[:, idx]
    ll = d * np.log(f) + (2 - d) * np.log1p(-f)               # (5, n); the binomial coefficient is the same for every group
    key = chrom[idx].astype(int) * 10_000 + np.floor(pos_mb[idx] / window_mb).astype(int)
    out = []
    for k in np.unique(key):
        sel = key == k
        tot = ll[:, sel].sum(axis=1)
        order = np.argsort(-tot)
        out.append({"chrom": str(int(k // 10_000)), "w": int(k % 10_000), "n_snps": int(sel.sum()), "call": SUPERPOPS[int(order[0])],
                    "runner_up": SUPERPOPS[int(order[1])], "gap": float(tot[order[0]] - tot[order[1]]), "log_liks": {s: float(v) for s, v in zip(SUPERPOPS, tot, strict=True)}})
    return out


def confidence_label(gap: float) -> tuple[str, float | None]:
    """(label, held-out window accuracy percent) for a gap. `BANDS` is the measured table; an empty table says 'unmeasured'."""
    for lower, label, acc in BANDS:
        if gap >= lower:
            return label, acc
    return "low", None


def analyze_from_panel(snps_df, window_mb: float = WINDOW_MB) -> dict | None:
    """`ancestry/local.py`'s result shape, from the panel's SNPs as read for this person (`ancestry/pc_projection.person_pcs`); None when the panel cannot place the person."""
    from ancestry import pc_projection
    from ancestry.local import CHROM_LENGTHS_MB, _annotate_genes
    proj = pc_projection.person_pcs(snps_df)
    if not proj.available or proj.panel is None or proj.dosage is None:
        return None
    panel = proj.panel
    pos_mb = (panel.pos37 if proj.build == "grch37" else panel.pos38).astype(float) / 1e6
    calls = {(w["chrom"], w["w"]): w for w in window_calls(panel.chrom, pos_mb, proj.dosage, group_frequencies(panel), window_mb)}
    windows = []
    for chrom, length in CHROM_LENGTHS_MB.items():
        for w in range(max(1, int(np.ceil(length / window_mb)))):
            c = calls.get((chrom, w))
            win = {"chrom": chrom, "start_mb": w * window_mb, "end_mb": min((w + 1) * window_mb, length), "n_aims": c["n_snps"] if c else 0, "call": "UNK", "confidence": "n/a",
                   "log_liks": {s: 0.0 for s in SUPERPOPS}}
            if c:
                win["log_liks"] = {s: round(v, 2) for s, v in c["log_liks"].items()}
                win["gap"] = round(c["gap"], 2)
                if c["gap"] >= UNASSIGNED_BELOW:
                    label, acc = confidence_label(c["gap"])
                    win.update({"call": c["call"], "confidence": label, "held_out_accuracy_pct": acc})
                else:
                    win["held_out_accuracy_pct"] = UNASSIGNED_ACCURACY
            windows.append(win)
    by_call: dict[str, int] = {}
    for w in windows:
        if w["call"] != "UNK":
            by_call[w["call"]] = by_call.get(w["call"], 0) + 1
    mode = max(by_call.items(), key=lambda kv: kv[1])[0] if by_call else None
    deviant = [{**w, "genes": _annotate_genes(w["chrom"], w["start_mb"], w["end_mb"])} for w in windows
               if w["call"] not in ("UNK", mode) and w["confidence"] in ("high", "moderate")]
    return {
        "available": True, "method": "Per-window likelihood over the 1000 Genomes principal-component panel's SNPs", "window_mb": window_mb, "windows": windows,
        "n_windows_called": sum(by_call.values()), "n_windows_total": len(windows), "by_call": by_call, "mode_population": mode, "deviant_segments": deviant, "n_deviant": len(deviant),
        "n_snps_read": proj.n_used, "build": proj.build,
        "aim_coverage": {"panel": "kgp_pca_panel", "n_snps_in_panel": proj.n_panel, "n_snps_read": proj.n_used, "variant_only_callset": False},
        "limitations": (f"One call per {window_mb:g} Mb window from about {proj.n_used // max(1, len(calls)) if calls else 0} reference SNPs each, by likelihood against five superpopulations' frequencies. "
                        "In a leave-one-out test on the reference's own people a window with a gap of 5 nats or more matched the person's group 99.5% of the time, 2.3 to 5 nats 92.6%, 1 to 2.3 nats 74.0%; "
                        "below 1 nat the call was a coin flip (49.0%) and the window is left unassigned. No phase, so maternal and paternal copies are not separated, and no linkage between windows: "
                        "for research-grade local ancestry use RFMix against a phased reference."),
    }
