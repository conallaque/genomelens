#!/usr/bin/env python3
# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Build data/hla_tag_performance.json: how well four HLA tag SNPs find their allele, by ancestry, measured against public truth (RC9, 2026-12-04).

    python3 -m tools.builders.build_hla_tag_performance --table TABLE.json [--write]

TABLE.json is `python3 -m tools.benchmark.public_truth_hla --score ... --out TABLE.json`: for each allele and each 1000 Genomes superpopulation, the counts of true positives, false positives, false negatives and true negatives of the
program's tag call against the 1000 Genomes HLA types (Abi-Rached et al. 2018; computed by PolyPheMe from exomes, not laboratory-typed). Only the four alleles whose tag does not transfer across ancestry or does not reach a usable
positive predictive value are kept (DQB1*06:02, DRB1*15:01, B*27, B*51), each with the plain-words label the report prints beside the measured numbers. The numbers are the measurement's, never typed by hand.
"""
from __future__ import annotations

import argparse
import datetime as _dt
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "data" / "hla_tag_performance.json"
LABELS = {
    "HLA-DRB1*15:01": "Tag validated in European ancestry; a negative does not rule out carriage in East or South Asian ancestry.",
    "HLA-DQB1*06:02": "A positive is a screen, not a typing: the tag also marks some people who do not carry the allele, more often in some ancestries than in others.",
    "HLA-B*27": "Most positive calls are not B*27 carriers; read a positive as a screen, not a result.",
    "HLA-B*51": "A negative does not rule out carriage in African ancestry, where the tag finds few carriers.",
}
TRUTH = "1000 Genomes HLA types (Abi-Rached 2018), computed by PolyPheMe from exomes, not laboratory-typed"


def build(table: dict) -> dict:
    out = {}
    for allele, label in LABELS.items():
        rows = (table.get("by_allele") or {}).get(allele)
        if not rows:
            raise SystemExit(f"{allele} is not in the table")
        out[allele] = {"label": label, "by_ancestry": {g: {k: r[k] for k in ("tp", "fp", "fn", "tn", "sensitivity", "ppv")} for g, r in sorted(rows.items())}}
    return {"measured_on": _dt.date.today().isoformat(), "truth": TRUTH, "people_scored": table.get("samples_scored"), "alleles": out}


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--table", type=Path, required=True)
    ap.add_argument("--write", action="store_true")
    a = ap.parse_args(argv)
    doc = build(json.loads(a.table.read_text()))
    if a.write:
        OUT.write_text(json.dumps(doc, indent=1, sort_keys=True) + "\n")
        print("wrote", OUT.name)
    else:
        print(json.dumps({k: v["by_ancestry"]["ALL"] for k, v in doc["alleles"].items()}, indent=1))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
