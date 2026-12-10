# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The program's HLA tag-SNP calls against the 1000 Genomes HLA types (lane E, T1, 2026-12-04).

    python3 -m tools.benchmark.public_truth_hla --run --truth HLA_TYPES.txt --cache DIR [--shard K/N]
    python3 -m tools.benchmark.public_truth_hla --score --truth HLA_TYPES.txt --cache DIR [--out TABLE.json]

WHAT IS SCORED. The program types HLA class I from reads (T1K, scored by `tools/benchmark/validate_hard_genes.py`) but does NOT type class II
(DRB1, DQ) from reads: its class II output, and its whole output on an array or a VCF without reads, is the tag-SNP path `pgx.hla.analyze_hla`.
This scores that path: for each of its tags, whether the person carries the allele, against the 1000 Genomes HLA types.

TRUTH, AND ITS LIMIT. `20181129_HLA_types_full_1000_Genomes_Project_panel.txt` (Abi-Rached et al. 2018; IGSR open data) gives two-field
A, B, C, DQB1 and DRB1 types. They were COMPUTED (PolyPheMe v1.2 on exome data, IMGT/HLA 3.28), not laboratory-typed, so a disagreement is
"disagrees with PolyPheMe", not by itself a program error. The file has no DQA1, so DQ2.5 (DQA1*05:01-DQB1*02:01) and DQ8 (DQA1*03:01-
DQB1*03:02) are scored by their DQB1 half only, which is necessary but not sufficient: a "carrier" truth there means DQB1*02:01 or *03:02.

PUBLIC DATA ONLY. Each sample's DRAGEN 3.7.6 hg38 gVCF is read remotely at the tag positions only (a few hundred bases each); the slice
is run through the production path (`core.genome_input.enrich_and_profile_vcf`, then `pgx.hla.analyze_hla`) and deleted.
"""
from __future__ import annotations

import argparse
import csv
import json
import subprocess
import sys
from collections import Counter, defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
DRAGEN = "https://1000genomes-dragen.s3.amazonaws.com/data/dragen-3.7.6/hg38-graph-based"
PAD = 300

#: tag allele -> (truth locus, two-field alleles that count as carrying it). Group-level tags (B*27, B*51) count any allele of the group.
TRUTH_OF = {
    "HLA-B*57:01": ("B", ("57:01",)), "HLA-B*27": ("B", ("27:",)), "HLA-B*58:01": ("B", ("58:01",)), "HLA-A*31:01": ("A", ("31:01",)),
    "HLA-B*15:02": ("B", ("15:02",)), "HLA-DRB1*15:01": ("DRB1", ("15:01",)), "HLA-DQ2.5 (DQA1*05:01 / DQB1*02:01)": ("DQB1", ("02:01",)),
    "HLA-DQ8 (DQA1*03:01 / DQB1*03:02)": ("DQB1", ("03:02",)), "HLA-DQB1*06:02": ("DQB1", ("06:02",)), "HLA-C*06:02": ("C", ("06:02",)),
    "HLA-B*51": ("B", ("51:",)),
}


def tag_sites() -> list[tuple[str, int]]:
    from pgx import hla
    coords = {}
    with (ROOT / "data" / "rsid_grch38_coordinates.tsv").open(encoding="utf-8") as h:
        for r in csv.DictReader(h, delimiter="\t"):
            if r["pos_grch38"]:
                coords[r["rsid"]] = (r["chrom"], int(r["pos_grch38"]))
    return sorted({coords[t["rsid"]] for a in hla.HLA_TAGS for t in (a.get("tags") or []) if t.get("rsid") in coords})


def load_truth(path: Path) -> dict[str, dict]:
    out = {}
    with path.open(encoding="utf-8") as h:
        for r in csv.DictReader(h, delimiter="\t"):
            types = {loc: [r.get(f"HLA-{loc} 1", "").strip(), r.get(f"HLA-{loc} 2", "").strip()] for loc in ("A", "B", "C", "DQB1", "DRB1")}
            out[r["Sample ID"]] = {"region": r["Region"], "population": r["Population"], "types": types}
    return out


def carries(types: dict, locus: str, wanted: tuple[str, ...]) -> bool | None:
    alleles = [a.replace("*", "").strip() for a in types.get(locus, []) if a and a.strip() not in ("", "-", "NA")]
    if len(alleles) < 2:
        return None
    return any(a == w or (w.endswith(":") and a.startswith(w)) for a in alleles for w in wanted)


def run_program(gvcf: Path) -> dict:
    import pandas as pd

    from core.genome_input import enrich_and_profile_vcf
    from pgx import hla
    empty = pd.DataFrame(columns=["chrom", "pos", "genotype"]).set_index(pd.Index([], name="rsid"))
    snps_df, _ = enrich_and_profile_vcf(empty, str(gvcf), "grch38")
    snps_df.attrs["build"] = "grch38"
    res = hla.analyze_hla(snps_df)
    rows = next((v for v in res.values() if isinstance(v, list) and v and isinstance(v[0], dict) and "allele" in v[0]), [])
    return {r["allele"]: {"status": r.get("status"), "dosage": r.get("dosage")} for r in rows}


def run(truth_path: Path, cache: Path, shard: tuple[int, int], stride: int = 1) -> int:
    truth = load_truth(truth_path)
    samples = sorted(s for s, t in truth.items() if carries(t["types"], "DRB1", ("x",)) is not None)[::stride]   # sample IDs cluster by population, so a stride keeps the mix
    k, n = shard
    out_dir = cache / "hla"
    work = out_dir / f"work{k}"
    work.mkdir(parents=True, exist_ok=True)
    bed = out_dir / "hla_tags.bed"
    if not bed.exists():
        bed.write_text("".join(f"chr{c}\t{p - PAD}\t{p + PAD}\n" for c, p in tag_sites()))
    out = out_dir / f"calls.{k}.jsonl"
    done = {json.loads(line)["sample"] for line in out.read_text().splitlines() if line.strip()} if out.exists() else set()
    for i, sample in enumerate(samples):
        if i % n != k or sample in done:
            continue
        gvcf = work / f"{sample}.hla.gvcf.gz"
        try:
            subprocess.run(["bcftools", "view", "-R", str(bed), "--regions-overlap", "1", "-Oz", "-o", str(gvcf),
                            f"{DRAGEN}/{sample}/{sample}.hard-filtered.gvcf.gz"], check=True, capture_output=True, cwd=work)
            rec = {"calls": run_program(gvcf)}
        except subprocess.CalledProcessError as e:
            rec = {"error": "fetch: " + (e.stderr.decode(errors="replace")[-200:] if e.stderr else str(e))}
        except Exception as e:  # one sample's failure is recorded and does not stop the others
            rec = {"error": f"{type(e).__name__}: {e}"[:200]}
        with out.open("a", encoding="utf-8") as h:
            h.write(json.dumps({"sample": sample, **rec}, default=str) + "\n")
        for f in set(work.glob(f"{sample}.*")) | set(work.glob("*.hard-filtered.gvcf.gz.tbi")):
            f.unlink(missing_ok=True)
    return 0


def score(truth_path: Path, cache: Path) -> dict:
    truth = load_truth(truth_path)
    calls = {}
    errors = 0
    for f in sorted((cache / "hla").glob("calls.*.jsonl")):
        for line in f.read_text().splitlines():
            if line.strip():
                r = json.loads(line)
                if "error" in r:
                    errors += 1
                else:
                    calls[r["sample"]] = r["calls"]
    table: dict[str, dict[str, Counter]] = defaultdict(lambda: defaultdict(Counter))
    for sample, c in calls.items():
        t = truth.get(sample)
        if not t:
            continue
        for allele, (locus, wanted) in TRUTH_OF.items():
            call = c.get(allele)
            truth_carrier = carries(t["types"], locus, wanted)
            if call is None or truth_carrier is None:
                continue
            status = call["status"]
            if status in ("carrier (heterozygous)", "homozygous"):
                called = True
            elif status in ("not detected", "non-carrier", "noncarrier", "absent") or call.get("dosage") == 0:
                called = False
            else:
                table[allele][t["region"]]["no_call"] += 1
                continue
            key = {(True, True): "tp", (True, False): "fp", (False, True): "fn", (False, False): "tn"}[(called, truth_carrier)]
            table[allele][t["region"]][key] += 1
    out = {}
    for allele, by_region in table.items():
        rows = {}
        total = Counter()
        for region, c in sorted(by_region.items()):
            total.update(c)
            rows[region] = metrics(c)
        rows["ALL"] = metrics(total)
        out[allele] = rows
    return {"samples_scored": len(calls), "errors": errors, "by_allele": out}


def metrics(c: Counter) -> dict:
    tp, fp, fn, tn = c["tp"], c["fp"], c["fn"], c["tn"]
    return {**{k: c[k] for k in ("tp", "fp", "fn", "tn", "no_call")},
            "sensitivity": round(tp / (tp + fn), 4) if tp + fn else None, "ppv": round(tp / (tp + fp), 4) if tp + fp else None,
            "specificity": round(tn / (tn + fp), 4) if tn + fp else None}


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--truth", type=Path, required=True)
    ap.add_argument("--cache", type=Path, required=True)
    ap.add_argument("--run", action="store_true")
    ap.add_argument("--score", action="store_true", help="score the cache (what happens when --run is absent)")
    ap.add_argument("--shard", default="0/1")
    ap.add_argument("--stride", type=int, default=1, help="take every Nth sample of the sorted list (a population-proportional subset)")
    ap.add_argument("--out", type=Path)
    args = ap.parse_args(argv)
    if args.run:
        k, n = (int(x) for x in args.shard.split("/"))
        return run(args.truth, args.cache, (k, n), args.stride)
    s = score(args.truth, args.cache)
    if args.out:
        args.out.write_text(json.dumps(s, indent=1) + "\n")
    print(json.dumps({a: v["ALL"] for a, v in s["by_allele"].items()}, indent=1), "scored", s["samples_scored"], "errors", s["errors"])
    return 0


if __name__ == "__main__":
    sys.exit(main())
