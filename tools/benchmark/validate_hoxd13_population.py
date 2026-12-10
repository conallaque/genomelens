# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The HOXD13 alanine tract in healthy PUBLIC genomes: does the pinned tool size the reference allele as 15, and does anyone carry 22 or more? 2026-11-29 (E-176).

    python3 -m tools.benchmark.validate_hoxd13_population --ref GRCh38_full_analysis_set_plus_decoy_hla.fa --out DIR [--n 24] [--eh-ref GRCh38.fa]

PUBLIC DATA ONLY. Each sample's NYGC 30x CRAM is read remotely from the 1000 Genomes AWS mirror, ONE region (the HOXD13 tract and 2 kb either side); nothing else of the genome is fetched, and no person's genome is read here.
The samples are the first N founders (no parents in the pedigree) of `g1k_3202_ped.txt` that have a CRAM URL, spread over the file so the populations mix. The rule in `data/repeat/repeat_rules.json` is checked the way the builder checks every
rule (`tools/builders/build_repeat_rules.population_check`): the median confident allele must lie in the normal band (15 alanines), and no confident allele may lie in a pathogenic or full-mutation band; a confident
allele at 22 (the incompletely penetrant size) is listed, not held against the rule. The result goes to `OUT/scans.jsonl` (one row per sample) and `OUT/summary.json`.
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path

from core.repeat_calls import RepeatCallStatus
from core.repeat_eh import call_repeats
from tools.benchmark.validate_read_scans import PUBLIC, pedigree, scan_row
from tools.builders.build_repeat_rules import population_check


def founders(ped: dict, urls: dict) -> list[str]:
    return [s for s, r in ped.items() if s in urls and r["FatherID"] == "0" and r["MotherID"] == "0"]


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--ref", required=True, help="the FASTA the 1000 Genomes CRAMs were written against (decodes the CRAM)")
    ap.add_argument("--eh-ref", default="", help="GRCh38 FASTA ExpansionHunter reads flanks from (default: reference/genome/GRCh38.fa)")
    ap.add_argument("--out", required=True)
    ap.add_argument("--n", type=int, default=24)
    a = ap.parse_args(argv)
    urls = json.loads((PUBLIC / "cram_urls.json").read_text())
    ped = pedigree(PUBLIC / "g1k_3202_ped.txt")
    pool = founders(ped, urls)
    samples = pool[:: max(1, len(pool) // max(1, a.n))][: a.n]
    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=True)
    cache = out / "scans.jsonl"
    done = {r["sample"]: r for r in map(json.loads, cache.read_text().splitlines())} if cache.is_file() else {}
    work = Path(__import__("os").environ.get("GENOMELENS_PUBLIC_DATA", "~/genomelens-public-data")).expanduser() / "eh-public-work"
    for s in samples:
        if s in done:
            continue
        sex = {"1": "male", "2": "female"}.get(ped[s]["Sex"])
        scan = call_repeats(urls[s], work, sex=sex, slice_reference=a.ref, reference=a.eh_ref or None, only=("HOXD13",))
        row = {"sample": s, "pedigree_sex": sex, **scan_row(scan)}
        done[s] = row
        with open(cache, "a") as f:
            f.write(json.dumps(row) + "\n")
        c = (row["loci"] or {}).get("HOXD13") or {}
        print(json.dumps({"sample": s, "status": scan.status, "reason": scan.reason[:80], "hoxd13": c.get("status"), "alleles": c.get("alleles")}), flush=True)
    rules = json.loads((Path(__file__).resolve().parents[2] / "data" / "repeat" / "repeat_rules.json").read_text())["rules"]
    bands = [tuple(b) for b in rules["HOXD13"]["bands"]]
    rows = [done[s] for s in samples if s in done]
    chk = population_check("HOXD13", bands, rows)
    by_status: dict[str, int] = {}
    for r in rows:
        k = ((r.get("loci") or {}).get("HOXD13") or {}).get("status", r.get("status", "missing"))
        by_status[k] = by_status.get(k, 0) + 1
    confident = [(r["sample"], r["loci"]["HOXD13"]["alleles"]) for r in rows
                 if ((r.get("loci") or {}).get("HOXD13") or {}).get("status") == RepeatCallStatus.DIRECT_REPEAT_CALL.value]
    summary = {"samples": len(rows), "by_status": by_status, "population_check": chk,
               "at_or_above_22": [(s, al) for s, al in confident if max(al) >= 22], "confident_calls": confident}
    (out / "summary.json").write_text(json.dumps(summary, indent=1))
    print(json.dumps({k: summary[k] for k in ("samples", "by_status", "population_check", "at_or_above_22")}))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
