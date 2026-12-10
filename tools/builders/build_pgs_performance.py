#!/usr/bin/env python3
# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Fetch each scored PGS's validated performance from the PGS Catalog REST API into data/provenance/pgs_performance.json (RC7 D-A-406).

A score's confidence is not its coverage alone: a 15-variant 2013 score fully typed is not a validated predictor. This records, per
score, the Catalog's performance evaluations in European-ancestry samples: the median discrimination (AUROC or C-index) and the median
effect per standard deviation (OR or HR), with how many evaluations each rests on. Public metadata only; nothing about a person is sent.

    python3 -m tools.builders.build_pgs_performance            # writes the file
    python3 -m tools.builders.build_pgs_performance --check    # exit 1 if the committed file would change (network)
"""
from __future__ import annotations

import argparse
import datetime as _dt
import json
import statistics
import sys
import time
import urllib.request
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "data" / "provenance" / "pgs_performance.json"
API = "https://www.pgscatalog.org/rest/performance/search?pgs_id={}"


def summarize(results: list[dict]) -> dict:
    disc, eff, n_eur = [], [], 0
    for r in results:
        anc = " ".join(str(s.get("ancestry_broad") or "") for s in (r.get("sampleset") or {}).get("samples", []))
        if "European" not in anc:
            continue
        n_eur += 1
        pm = r.get("performance_metrics") or {}
        for m in pm.get("class_acc", []) + pm.get("effect_sizes", []):
            name, est = m.get("name_short"), m.get("estimate")
            if est is None:
                continue
            if name in ("AUROC", "AUC", "C-index"):
                disc.append(float(est))
            elif name in ("OR", "HR") and float(est) > 0:
                eff.append(float(est))
    return {"evaluations": len(results), "european_evaluations": n_eur,
            "discrimination_median": round(statistics.median(disc), 3) if disc else None, "discrimination_n": len(disc),
            "effect_per_sd_median": round(statistics.median(eff), 3) if eff else None, "effect_per_sd_n": len(eff)}


def build(ids: list[str]) -> dict:
    out = {}
    for pid in ids:
        with urllib.request.urlopen(API.format(pid), timeout=60) as f:
            out[pid] = summarize(json.load(f).get("results", []))
        time.sleep(0.5)
    return {"source": "PGS Catalog REST API /rest/performance/search", "retrieved": _dt.date.today().isoformat(),
            "rule": "European-ancestry evaluations only; medians of AUROC/AUC/C-index and of OR/HR (per SD as the Catalog reports them)",
            "scores": out}


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--check", action="store_true")
    a = ap.parse_args(argv)
    from risk.pgs_catalog import CONDITIONS
    doc = build(sorted({c["pgs_id"] for c in CONDITIONS.values()}))
    if a.check:
        old = json.loads(OUT.read_text()) if OUT.exists() else {}
        same = old.get("scores") == doc["scores"]
        print("current" if same else "stale")
        return 0 if same else 1
    OUT.write_text(json.dumps(doc, indent=1, sort_keys=True) + "\n")
    print(f"wrote {OUT}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
