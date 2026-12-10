# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The GRCh38 (whole-genome) Y path against the published 1000 Genomes Y haplogroups (lane E, T1, 2026-12-04).

    python3 -m tools.benchmark.public_truth_y --run --published 1000Y...ver5.txt --cache DIR [--shard K/N]
    python3 -m tools.benchmark.public_truth_y --score --published 1000Y...ver5.txt --cache DIR [--out TABLE.json]

PUBLIC DATA ONLY. `docs/evidence/Y-VS-PUBLISHED.md` (D27) scores the GRCh37 path, called from the phase 3 genotypes. A whole-genome customer is
called on GRCh38 from a gVCF, so this scores THAT path: for each man of the published table, the chrY region of his DRAGEN 3.7.6 hg38 gVCF
is read remotely (`bcftools view -r chrY`), called by the engine's own reader and Y caller (`tools.benchmark.validate_y_grch37.call`, the D8c
path, unmodified), and the slice deleted. One JSON line per man in `<cache>/y/calls.<K>.jsonl`; a man already there is skipped.

THE COMPARISON is D27's own (`tools.benchmark.y_vs_published.classify`): by the published man's most derived SNP, not by clade names.
"""
from __future__ import annotations

import argparse
import json
import subprocess
import sys
from pathlib import Path

DRAGEN = "https://1000genomes-dragen.s3.amazonaws.com/data/dragen-3.7.6/hg38-graph-based"


def run(published: Path, cache: Path, shard: tuple[int, int]) -> int:
    from tools.benchmark import validate_y_grch37 as V
    from tools.benchmark import y_vs_published as P
    men = sorted(P.parse_published(published))
    k, n = shard
    mine = [m for i, m in enumerate(men) if i % n == k]
    out_dir = cache / "y"
    work = out_dir / f"work{k}"
    work.mkdir(parents=True, exist_ok=True)
    out = out_dir / f"calls.{k}.jsonl"
    done = {json.loads(line)["sample"] for line in out.read_text().splitlines() if line.strip()} if out.exists() else set()
    for man in mine:
        if man in done:
            continue
        gvcf = work / f"{man}.chrY.gvcf.gz"
        try:
            subprocess.run(["bcftools", "view", "-r", "chrY", "-Oz", "-o", str(gvcf), f"{DRAGEN}/{man}/{man}.hard-filtered.gvcf.gz"],
                           check=True, capture_output=True, cwd=work)
            rec = V.call(gvcf, "grch38")
        except subprocess.CalledProcessError as e:
            rec = {"error": "fetch: " + (e.stderr.decode(errors="replace")[-200:] if e.stderr else str(e))}
        except Exception as e:  # one man's failure must not stop the others; it is recorded
            rec = {"error": f"{type(e).__name__}: {e}"[:200]}
        with out.open("a", encoding="utf-8") as h:
            h.write(json.dumps({"sample": man, **rec}, default=str) + "\n")
        for f in work.glob(f"{man}.*"):
            f.unlink()
        for f in work.glob("*.hard-filtered.gvcf.gz.tbi"):
            f.unlink()
    return 0


def score(published: Path, cache: Path) -> dict:
    from tools.benchmark import y_vs_published as P
    calls = [json.loads(line) for f in sorted((cache / "y").glob("calls.*.jsonl")) for line in f.read_text().splitlines() if line.strip()]
    pub = P.parse_published(published)
    rows = P.classify([c for c in calls if "error" not in c], pub, P.engine_index())
    errors = [c for c in calls if "error" in c]
    return {"summary": P.summarize(rows), "errors": len(errors), "error_samples": [c["sample"] for c in errors][:50], "rows": rows}


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--published", type=Path, required=True)
    ap.add_argument("--cache", type=Path, required=True)
    ap.add_argument("--run", action="store_true")
    ap.add_argument("--score", action="store_true")
    ap.add_argument("--shard", default="0/1")
    ap.add_argument("--out", type=Path)
    args = ap.parse_args(argv)
    if args.run:
        k, n = (int(x) for x in args.shard.split("/"))
        return run(args.published, args.cache, (k, n))
    s = score(args.published, args.cache)
    if args.out:
        args.out.write_text(json.dumps(s, indent=1, default=str) + "\n")
    print(json.dumps(s["summary"], indent=1), "errors", s["errors"])
    return 0


if __name__ == "__main__":
    sys.exit(main())
