# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Phenotype calls for G6PD, CYP2B6, NAT2 and ABCG2 on PUBLIC 1000 Genomes gVCFs, with the count of drug rows each call resolves (RC7 D-A-308, 2026-12-02, lane D).

    python3 -m tools.benchmark.validate_drug_phenotypes_wgs --out DIR [--samples SAMPLES.tsv] [--local PATH.gvcf.gz ...]

For each gVCF (the DRAGEN 3.7.6 reanalysis on the AWS open-data bucket, hg38; or a local file) the four genes are called with `pgx/drug_phenotypes.call_all`; the file is deleted after a downloaded sample. Printed per sample: each gene's
phenotype, diplotype and the number of defining positions read, and, over CPIC's drug table, how many drugs name each gene (a drug row without a call has no "Your call" line: BEFORE, every one of them; AFTER, those whose genes were called).
PUBLIC DATA ONLY. No person's genome is read here.
"""
from __future__ import annotations

import argparse
import json
import shutil
import subprocess
from pathlib import Path

from core.evidence import EvidenceReader
from pgx import drug_phenotypes as D

BASE = "https://1000genomes-dragen.s3.amazonaws.com/data/dragen-3.7.6/hg38-graph-based"
ROOT = Path(__file__).resolve().parents[2]


def drug_counts() -> dict[str, int]:
    drugs = json.loads((ROOT / "data/cpic_cc0/drug_table.json").read_text())["drugs"]
    out = {g: 0 for g in D.GENES}
    for d in drugs:
        genes = {p.split(" ")[0] for r in d.get("recommendations", []) for ph in r.get("phenotypes", []) for p in [ph]}
        for g in D.GENES:
            out[g] += g in genes
    return out


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", required=True)
    ap.add_argument("--samples")
    ap.add_argument("--local", nargs="*", default=[])
    ap.add_argument("--min-free-gb", type=float, default=15.0)
    args = ap.parse_args(argv)
    out = Path(args.out)
    work = out / "work"
    work.mkdir(parents=True, exist_ok=True)
    jobs = [(Path(p).name.split(".")[0], "", "", Path(p), False) for p in args.local]
    if args.samples:
        for ln in Path(args.samples).read_text().splitlines():
            if ln.strip():
                s, pop, sup = ln.split("\t")
                jobs.append((s, pop, sup, work / f"{s}.hard-filtered.gvcf.gz", True))
    counts = drug_counts()
    results = []
    for sample, pop, sup, path, fetch in jobs:
        if fetch:
            if shutil.disk_usage(work).free / 1e9 < args.min_free_gb:
                break
            for suffix in ("", ".tbi"):
                subprocess.run(["curl", "-sS", "-f", "--retry", "5", "--retry-delay", "10", "-C", "-", "-o", f"{path}{suffix}", f"{BASE}/{sample}/{sample}.hard-filtered.gvcf.gz{suffix}"], check=True)
        reader = EvidenceReader(str(path), "GRCh38")
        calls = D.call_all(None, reader)
        reader.close()
        rec = {"sample": sample, "population": pop, "superpopulation": sup,
               "calls": {g: {k: c.get(k) for k in ("phenotype", "diplotype", "n_positions_read", "n_positions", "alleles_excluded_unread", "reason")} for g, c in calls.items()},
               "genes_called": sorted(g for g, c in calls.items() if c.get("phenotype_code") != "IND"),
               "drug_rows_resolved": {g: counts[g] for g, c in calls.items() if c.get("phenotype_code") != "IND"}}
        results.append(rec)
        print(json.dumps(rec), flush=True)
        if fetch:
            for f in work.glob(f"{sample}.*"):
                f.unlink()
        (out / "results.json").write_text(json.dumps({"drugs_naming_each_gene": counts, "samples": results}, indent=1))
    print(f"DRUG PHENOTYPES: {sum(len(r['genes_called']) for r in results)} gene calls of {4 * len(results)} over {len(results)} genomes; before this change every one of those was no call", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
