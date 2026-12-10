#!/usr/bin/env python3
# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Refresh cpic_data/ and data/drug_database.json from a new ClinPGx export.

    python scripts/refresh_cpic.py EXPORT_DIR [--apply]

EXPORT_DIR holds the unzipped ClinPGx bulk files (guideline annotation JSONs
plus CREATED_*.txt, clinicalVariants.tsv, drugs.tsv). Without --apply the
script only prints what would change.

A drug entry's text is replaced only where it still equals the OLD guideline
summary, so a hand-written entry is never overwritten silently; those are
listed for review instead. Drugs new to the export get markers copied from an
existing entry for the same gene. Retired guidelines are reported, not deleted.
"""
from __future__ import annotations

import datetime as _dt
import html
import json
import pathlib
import re
import shutil
import sys

ROOT = pathlib.Path(__file__).resolve().parent.parent
CPIC = ROOT / "cpic_data"
DB = ROOT / "data" / "drug_database.json"

#: Genes with no existing drug entry to copy markers from. ACKR1: the
#: Duffy-null variant rs2814778 (-67T>C), the allele the clozapine guidance
#: keys on.
EXTRA_MARKERS = {"ACKR1": ["rs2814778"]}


def _text(g: dict) -> str:
    s = ((g.get("summaryMarkdown") or {}).get("html") or "")
    s = html.unescape(re.sub(r"<[^>]+>", " ", s))
    return " ".join(s.split())


def _guidelines(d: pathlib.Path) -> dict[str, dict]:
    out = {}
    for p in sorted(d.glob("PA*.json")):
        out[p.name] = json.loads(p.read_text())["guideline"]
    return out


def _by_drug(gs: dict[str, dict]) -> dict[tuple[str, str], dict]:
    out = {}
    for g in gs.values():
        for c in g.get("relatedChemicals") or []:
            for gene in g.get("relatedGenes") or []:
                out[(c.get("name", "").lower(), gene.get("symbol", ""))] = g
    return out


def plan(export: pathlib.Path) -> dict:
    old, new = _guidelines(CPIC), _guidelines(export)
    ob, nb = _by_drug(old), _by_drug(new)
    db = json.loads(DB.read_text())
    updated, review = [], []
    for e in db["drugs"]:
        name = e["drug_name"].lower()
        for gene in e.get("genes") or []:
            o, n = ob.get((name, gene)), nb.get((name, gene))
            if not o or not n or _text(o) == _text(n):
                continue
            if " ".join(e["dosing_recommendation"].split()) == _text(o):
                updated.append((e["drug_name"], gene, _text(n)))
            else:
                review.append((e["drug_name"], gene, _text(n)))
    have = {(e["drug_name"].lower(), g) for e in db["drugs"] for g in e["genes"]}
    markers = {}
    for e in db["drugs"]:
        for g in e["genes"]:
            markers.setdefault(g, e["snp_markers"])
    for g, mk in EXTRA_MARKERS.items():
        markers.setdefault(g, mk)
    added = []
    for (drug, gene), g in sorted(nb.items()):
        if (drug, gene) not in have and (drug, gene) not in ob:
            added.append((drug, gene, markers.get(gene), _text(g), g.get("source")))
    retired = sorted({k for k in ob if k not in nb})
    return {"updated": updated, "review": review, "added": added,
            "retired": retired, "db": db}


def apply(export: pathlib.Path, p: dict) -> None:
    db = p["db"]
    idx = {e["drug_name"]: e for e in db["drugs"]}
    for drug, _gene, text in p["updated"]:
        idx[drug]["dosing_recommendation"] = text
    for drug, gene, mk, text, _src in p["added"]:
        if not mk:
            continue            # no genotype the pipeline can read for this gene
        db["drugs"].append({"drug_name": drug, "genes": [gene],
                            "snp_markers": list(mk),
                            "dosing_recommendation": text, "phenotypes": []})
    created = sorted(export.glob("CREATED_*.txt"))
    stamp = None
    if created:
        m = re.search(r"(\d\d)/(\d\d)/(\d{4})", created[-1].read_text())
        if m:
            stamp = f"{m.group(3)}-{m.group(1)}-{m.group(2)}"
    for f in CPIC.glob("PA*.json"):
        f.unlink()
    for f in CPIC.glob("CREATED_*.txt"):
        f.unlink()
    for f in export.iterdir():
        if f.suffix in (".json", ".txt", ".tsv") and not f.name.startswith("."):
            shutil.copy2(f, CPIC / f.name)
    prov = db.setdefault("provenance", {})
    if stamp:
        prov["cpic_snapshot_date"] = prov["cpic_oldest_component"] = stamp
        prov["snapshot_source_file"] = f"cpic_data/CREATED_{stamp}.txt"
    prov["n_drugs"] = len(db["drugs"])
    prov["last_refreshed"] = _dt.date.today().isoformat()
    prov["retired_guidelines_kept"] = [f"{d} / {g}" for d, g in p["retired"]]
    DB.write_text(json.dumps(db, indent=2, ensure_ascii=False) + "\n")


def main() -> int:
    export = pathlib.Path(sys.argv[1])
    p = plan(export)
    for k in ("updated", "review", "added", "retired"):
        print(f"{k}: {len(p[k])}")
        for row in p[k]:
            print("   ", row[:3] if k != "added" else row[:3] + (row[4],))
    if "--apply" in sys.argv:
        apply(export, p)
        print("applied")
    return 0


if __name__ == "__main__":
    sys.exit(main())
