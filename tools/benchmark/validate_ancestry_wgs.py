# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Validate the whole-genome ancestry read (`ancestry/pc_callset.py`) and call (`ancestry/pc_call.py`) on PUBLIC 1000 Genomes genomes, 2026-12-02 (lane D).

    python3 -m tools.benchmark.validate_ancestry_wgs --samples SAMPLES.tsv --out DIR [--min-free-gb 15]

SAMPLES.tsv holds `sample<TAB>population<TAB>superpopulation`, drawn from the 1000 Genomes samples that are NOT among the panel's 2,575 unrelated reference people (so a call is held out, not a
sample the panel was built from). Each sample's DRAGEN 3.7.6 gVCF (the AWS open-data reanalysis of the NYGC 30x data, hg38) is fetched, the panel's SNPs are read from it exactly as a run does (reference blocks
as hom-ref), the call is scored against the 1000 Genomes superpopulation label, and the 3.4 GB file is deleted. Only the 30,000-value dosage vector, the call and the counts are kept.

PUBLIC DATA ONLY. No person's genome is read here. The disk is checked before each download.
"""
from __future__ import annotations

import argparse
import json
import shutil
import subprocess
import sys
import time
from pathlib import Path

import numpy as np

from ancestry import pc_call, pc_callset, pc_panel
from ancestry import pc_model as M

BASE = "https://1000genomes-dragen.s3.amazonaws.com/data/dragen-3.7.6/hg38-graph-based"


def _fetch(sample: str, work: Path) -> Path:
    out = work / f"{sample}.hard-filtered.gvcf.gz"
    for suffix in ("", ".tbi"):
        url = f"{BASE}/{sample}/{sample}.hard-filtered.gvcf.gz{suffix}"
        subprocess.run(["curl", "-sS", "-f", "--retry", "5", "--retry-delay", "10", "-C", "-", "-o", f"{out}{suffix}", url], check=True)
    return out


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--samples", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--min-free-gb", type=float, default=15.0)
    args = ap.parse_args(argv)
    out = Path(args.out)
    out.mkdir(parents=True, exist_ok=True)
    work = out / "work"
    work.mkdir(exist_ok=True)
    panel = pc_panel.load()
    if panel is None:
        print("the ancestry panel is not installed", file=sys.stderr)
        return 2
    disc = pc_call._discriminant(panel, pc_call.N_PCS)
    rows = [ln.split("\t") for ln in Path(args.samples).read_text().splitlines() if ln.strip()]
    results = []
    for sample, pop, sup in rows:
        if shutil.disk_usage(work).free / 1e9 < args.min_free_gb:
            print(f"{sample}: less than {args.min_free_gb} GB free, stopping", file=sys.stderr)
            break
        t0 = time.time()
        path = _fetch(sample, work)
        t1 = time.time()
        r = pc_callset.callset_dosage(panel, str(path))
        rec = {"sample": sample, "population": pop, "superpopulation": sup, "download_s": round(t1 - t0), "read_s": round(time.time() - t1), **r.as_dict()}
        if r.usable:
            proj = M.project(panel.model(), r.dosage, pc_call.N_PCS, unshrink=True)
            res = M.call(disc, proj.pcs)
            rec.update({"call": res["best"], "runner_up": res["runner_up"], "margin_nats": round(res["margin_nats"], 2), "match": res["best"] == sup})
        else:
            rec.update({"call": None, "match": None})
        results.append(rec)
        print(json.dumps(rec), flush=True)
        for f in work.glob(f"{sample}.*"):
            f.unlink()
        (out / "results.json").write_text(json.dumps(results, indent=1))
    scored = [r for r in results if r["match"] is not None]
    print(f"ANCESTRY WGS: {sum(r['match'] for r in scored)}/{len(scored)} held-out genomes called as their recorded superpopulation; "
          f"{len(results) - len(scored)} not usable", flush=True)
    np.save(out / "n_done.npy", np.array([len(results)]))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
