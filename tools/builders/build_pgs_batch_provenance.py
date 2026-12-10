#!/usr/bin/env python3
# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Fetch one RC8 batch's PGS Catalog license text, trait, publication and validated performance into that batch's own provenance files (2026-12-03).

    python3 -m tools.builders.build_pgs_batch_provenance cancers

Reads the scores named by `risk/pgs_<batch>.py` (`CANCER_CONDITIONS` for `cancers`) and writes `data/provenance/pgs_licenses_<batch>.json` and `data/provenance/pgs_performance_<batch>.json`, in the shapes
`pgs_licenses.json` and `pgs_performance.json` have, so `core.pgs_policy` and `risk.pgs_quality` merge them. Public metadata only; each batch has its own files so two lanes never edit the same JSON.
"""
from __future__ import annotations

import datetime as _dt
import importlib
import json
import sys
import time
import urllib.request
from pathlib import Path

from tools.builders.build_pgs_performance import API, summarize

ROOT = Path(__file__).resolve().parents[2]
SCORE_API = "https://www.pgscatalog.org/rest/score/{}"
BATCHES = {"cancers": ("risk.pgs_cancers", "CANCER_CONDITIONS", "CANCER_TRAIT_SYNONYMS"),
           "cardiometabolic": ("risk.pgs_cardiometabolic", "CARDIOMETABOLIC_CONDITIONS", "CARDIOMETABOLIC_TRAIT_SYNONYMS")}   # a batch adds one row here: its conditions, and the words that make a card label its Catalog trait


def _get(url: str) -> dict:
    with urllib.request.urlopen(url, timeout=60) as f:
        return json.load(f)


def build(batch: str) -> None:
    mod, attr, syn_attr = BATCHES[batch]
    m = importlib.import_module(mod)
    ids = sorted({c["pgs_id"] for c in getattr(m, attr).values()})
    synonyms = getattr(m, syn_attr)
    today = _dt.date.today().isoformat()
    lic, perf = {}, {}
    for pid in ids:
        s = _get(SCORE_API.format(pid))
        pub = s.get("publication") or {}
        text = s.get("license") or ""
        lic[pid] = {"pgs_id": pid, "name": s.get("name"), "trait": s.get("trait_reported"), "publication": f"{pub.get('firstauthor')} {pub.get('journal')} {(pub.get('date_publication') or '')[:4]}", "pmid": pub.get("PMID"),
                    "doi": pub.get("doi"), "variants_number": s.get("variants_number"), "license_text": text, "license_source": SCORE_API.format(pid), "retrieval_date": today, "bundled_by_genomelens": False,
                    "user_supplied_allowed": True, "academic_research_use": "allowed", "commercial_use": "unreviewed", "commercial_contact": None, "redistribution": "not_performed",
                    "attribution": "Cite the PGS Catalog and the original publication.", "build_policy": {"research": "USER_SUPPLIED_ALLOWED", "commercial": "LICENSE_UNREVIEWED"}, "reason_code_commercial": "LICENSE_UNREVIEWED"}
        lic[pid]["label_words"] = sorted({w for k, ws in synonyms.items() if k in str(s.get("trait_reported") or "").lower() for w in ws})
        perf[pid] = summarize(_get(API.format(pid)).get("results", []))
        time.sleep(0.5)
    base = ROOT / "data" / "provenance"
    (base / f"pgs_licenses_{batch}.json").write_text(json.dumps({"schema": "genomelens-pgs-license-registry-1.0", "updated_utc": today, "note": f"RC8 batch {batch}: see pgs_licenses.json for the policy; the Catalog default license defers to the authors, so commercial use is UNREVIEWED and fails closed.", "scores": lic}, indent=1, sort_keys=True) + "\n")
    (base / f"pgs_performance_{batch}.json").write_text(json.dumps({"source": "PGS Catalog REST API /rest/performance/search", "retrieved": today, "rule": "European-ancestry evaluations only; medians of AUROC/AUC/C-index and of OR/HR (per SD as the Catalog reports them)", "scores": perf}, indent=1, sort_keys=True) + "\n")
    print(f"wrote {len(ids)} scores for {batch}")


if __name__ == "__main__":
    build(sys.argv[1] if len(sys.argv) > 1 else "cancers")
