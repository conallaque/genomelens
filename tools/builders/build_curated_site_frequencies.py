#!/usr/bin/env python3
# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Regenerate data/curated_site_frequencies.tsv: 1000 Genomes phase 3 allele frequencies, per plus-strand letter, at every site of the curated table.

WHY IT EXISTS (E-182, 2026-11-29; the author: "show the estimated value and put calculated value instead of refused"). Where tier 1 cannot confirm the strand of a curated row or of a file at a site, it returns an EXPECTED
risk-allele count instead of a refusal, weighting the two readings by how probable each is (`core.tier1.strand_estimate`). That probability comes from the site's population allele frequencies under Hardy-Weinberg, so
the frequencies must be committed: a run never reaches a network, and a bare run (no reference data) must give the same answer as a full one.

WHAT IT HOLDS. One line per curated rsID that dbSNP places at a one-letter site: the 1000 Genomes phase 3 frequency of each plus-strand letter in all 2,504 people (`ALL`) and in the 503 Europeans (`EUR`), as Ensembl's
REST variation endpoint reports them (GRCh38 plus strand), with `complete` = 1 when the listed letters of `ALL` sum to 1 within 0.01. A site whose listing is incomplete (Ensembl lists only one letter for some sites:
CYP1B1 rs1056836 is one, and its single figure disagrees with gnomAD) is kept with complete = 0, and tier 1 treats it as no frequency evidence. Public aggregate data only; no person's genotype.

    python3 -m tools.builders.build_curated_site_frequencies          # fetch and rewrite the table (network: rest.ensembl.org, about 4 requests)
"""
from __future__ import annotations

import csv
import datetime as _dt
import json
import sys
import time
import urllib.request
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "data" / "curated_site_frequencies.tsv"
SERVER = "https://rest.ensembl.org"
POPS = ("ALL", "EUR")
LETTERS = "ACGT"


def _post(ids: list[str]) -> dict:
    body = json.dumps({"ids": ids}).encode()
    for attempt in range(5):
        req = urllib.request.Request(SERVER + "/variation/homo_sapiens?pops=1", data=body, method="POST",
                                     headers={"Content-Type": "application/json", "Accept": "application/json", "User-Agent": "genomelens-builder"})
        try:
            with urllib.request.urlopen(req, timeout=180) as r:
                return json.load(r)
        except Exception:                      # a rate limit or a dropped connection: wait and try again
            time.sleep(5 * (attempt + 1))
    raise SystemExit("Ensembl REST did not answer after five tries")


#: (source label, the population name of everyone, the population name of the Europeans), tried in order: 1000 Genomes first, gnomAD where 1000 Genomes has no listing (a rare variant, or a merged rsID)
SOURCES = (("1000 Genomes phase 3", "1000GENOMES:phase_3:ALL", "1000GENOMES:phase_3:EUR"),
           ("gnomAD genomes", "gnomADg:ALL", "gnomADg:nfe"),
           ("gnomAD exomes", "gnomADe:ALL", "gnomADe:nfe"))


def _frequencies(rsid: str, v: dict) -> dict | None:
    listed: dict[str, dict[str, float]] = {}
    for p in v.get("populations", []):
        if p.get("allele") in LETTERS:
            listed.setdefault(p.get("population", ""), {})[p["allele"]] = float(p["frequency"])
    for label, everyone, europeans in SOURCES:
        if listed.get(everyone):
            row = {"rsid": rsid, "source": label}
            for pop, name in (("ALL", everyone), ("EUR", europeans)):
                for a in LETTERS:
                    row[f"{pop}_{a}"] = f"{listed.get(name, {}).get(a, 0.0):.6f}"
            row["complete"] = "1" if abs(sum(listed[everyone].values()) - 1.0) <= 0.01 else "0"
            return row
    return None


def main() -> int:
    sys.path.insert(0, str(ROOT))
    from core.tier1 import _site_alleles, load_snp_database
    rsids = sorted(r for r in load_snp_database() if _site_alleles(r)[0])
    rows = []
    for i in range(0, len(rsids), 150):
        batch = rsids[i:i + 150]
        got = _post(batch)
        by_name = {}
        for key, v in got.items():                     # a merged rsID comes back under its current name, with the requested one among its synonyms
            for name in [key, v.get("name", ""), *v.get("synonyms", [])]:
                by_name.setdefault(name, v)
        for rsid in batch:
            v = by_name.get(rsid) or {}
            row = _frequencies(rsid, v)
            if row:
                rows.append(row)
        time.sleep(1)
    with open(OUT, "w", newline="") as f:
        f.write(f"# Allele frequencies per GRCh38 plus-strand letter at the curated table's sites: 1000 Genomes phase 3 (ALL: 2,504 people; EUR: 503), or gnomAD (ALL; EUR = non-Finnish European) where 1000 Genomes lists none (the source column says which), from Ensembl REST "
                f"/variation/homo_sapiens?pops=1 on {_dt.date.today().isoformat()}. complete = 1 when the ALL letters sum to 1 within 0.01. Written by tools/builders/build_curated_site_frequencies.py. Public data only.\n")
        w = csv.DictWriter(f, fieldnames=list(rows[0].keys()), delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
    print(f"wrote {OUT.relative_to(ROOT)}: {len(rows)} sites of {len(rsids)} placed curated rsIDs; incomplete listings: {sum(r['complete'] == '0' for r in rows)}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
