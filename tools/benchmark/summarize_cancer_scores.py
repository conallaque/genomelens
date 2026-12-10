# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Summarize the RC8 cancer panels scored on one PUBLIC genome into `validation/cancer_scores_<sample>_<date>.json` (RC8 batch 2, 2026-12-03). PUBLIC DATA ONLY.

    python3 -m tools.benchmark.summarize_cancer_scores RAW.json SAMPLE

RAW.json is the dict of panel results `risk.pgs_catalog.analyze_expanded_pgs` returns for the cancer slugs, scored by coordinate against a public 1000 Genomes DRAGEN 30x gVCF (build GRCh38). The file records, per cancer, what the program prints: status, z-score,
percentile, confidence, validation level, callable share, carried-dose ratio, and the labeled absolute risk and first-year cost where they exist.
"""
from __future__ import annotations

import datetime as _dt
import json
import sys
from pathlib import Path

from risk.pgs_cancers import CANCER_CONDITIONS, absolute_lifetime_risk, priced_exposure

ROOT = Path(__file__).resolve().parents[2]


def summarize(raw: dict, sample: str) -> dict:
    out = {}
    for slug in CANCER_CONDITIONS:
        r = (raw.get(slug) or {}).get("result") or {}
        z = r.get("z_score")
        ok = r.get("status") == "computed" and z is not None
        ab = absolute_lifetime_risk(slug, float(z)) if ok else None
        pe = priced_exposure(slug, float(z)) if ok else None
        out[slug] = {"pgs_id": CANCER_CONDITIONS[slug]["pgs_id"], "status": r.get("status"), "z": z, "percentile": r.get("percentile"), "confidence": r.get("confidence"),
                     "validation_level": (r.get("validation") or {}).get("level"), "pct_callable": (r.get("coverage") or {}).get("pct_callable"), "n_hom_reference": r.get("n_hom_reference"),
                     "dose_ratio": r.get("dose_ratio"), "absolute_lifetime_risk": ab and ab["lifetime_risk"], "expected_first_year_cost_usd": pe and pe["expected_first_year_cost_usd"]}
    return {"sample": sample, "build": "GRCh38", "input": "1000 Genomes DRAGEN 3.7.6 30x gVCF (public), scored by coordinate with reference blocks read", "date": _dt.date.today().isoformat(), "panels": out}


if __name__ == "__main__":
    raw = json.loads(Path(sys.argv[1]).read_text())["raw"]
    doc = summarize(raw, sys.argv[2])
    dest = ROOT / "validation" / f"cancer_scores_{sys.argv[2]}_{doc['date']}.json"
    dest.write_text(json.dumps(doc, indent=1, sort_keys=True) + "\n")
    print("wrote", dest.name)
