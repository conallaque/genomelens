# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The program's read-based CYP2D6 call (Cyrius) on the GeT-RM CYP2D6 reference genomes in 1000 Genomes 30x (lane E, T1, 2026-12-04).

    python3 -m tools.benchmark.public_truth_cyp2d6 --run --ref GRCh38.fa --cram-urls cram_urls.json --cache DIR [--shard K/N]
    python3 -m tools.benchmark.public_truth_cyp2d6 --score --cache DIR [--out TABLE.json]

PUBLIC DATA ONLY. Each sample's NYGC 30x CRAM is read remotely, only the CYP2D6 regions, by the production adapter `core.cyp2d6_cyrius.call_cyp2d6`
(pinned Cyrius), as `tools/benchmark/validate_hard_genes.py` does for its 12 samples. One JSON per sample in `<cache>/cyp2d6/`; a finished sample is
skipped on a restart.

TRUTH. `validation/public_truth/getrm_pgx.tsv`, CYP2D6 rows (GeT-RM consensus, Gaedigk et al.). SCORED, order-free (the two haplotypes, and the copies of
a tandem haplotype, are unordered): `exact` the same diplotype; `exact_optional` the same once GeT-RM's parenthesized allele ("(*68)": inferred, not
observed) is allowed to be present or absent; `structure_only` the same count and kind of structural haplotypes (deletion, duplication, hybrid) but a
different allele; `mismatch`; `no_call` Cyrius made no call or listed several equally likely diplotypes none of which is the consensus.
"""
from __future__ import annotations

import argparse
import csv
import json
import re
import sys
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
TRUTH = ROOT / "validation" / "public_truth" / "getrm_pgx.tsv"


def truth_rows() -> dict[str, str]:
    with TRUTH.open(encoding="utf-8") as h:
        return {r["sample"]: r["getrm_consensus"] for r in csv.DictReader((ln for ln in h if not ln.startswith("#")), delimiter="\t") if r["gene"] == "CYP2D6"}


def norm(d: str) -> str:
    """Order-free diplotype: haplotypes sorted, the copies inside a tandem haplotype sorted."""
    return "/".join(sorted("+".join(sorted(p.strip() for p in h.split("+"))) for h in str(d).split("/")))


def variants_of(consensus: str) -> set[str]:
    """Every spelling of a consensus where a parenthesized allele may be present or absent."""
    text = consensus.replace(" ", "")
    opts = {text}
    alt = re.search(r"(\*\w+)\((\*\w+)\)", text)
    while alt:                                                      # "*2 (*35)": GeT-RM cannot tell the two apart, so either name is the consensus
        opts = {o.replace(alt.group(0), a, 1) for o in opts for a in (alt.group(1), alt.group(2))}
        text = text.replace(alt.group(0), alt.group(1), 1)
        alt = re.search(r"(\*\w+)\((\*\w+)\)", text)
    for m in re.finditer(r"\((\*\w+)\)", text):
        allele = m.group(1)
        opts = {o for s in opts for o in (s.replace(f"({allele})", allele), re.sub(r"\+?" + re.escape(f"({allele})") + r"\+?", lambda mm: "+" if mm.group(0).startswith("+") and mm.group(0).endswith("+") else "", s))}
    return {norm(o) for o in opts if "/" in o and all(o.split("/"))}


STRUCTURE = re.compile(r"\*5\b|\*13\b|\*36\b|\*68\b|\*61\b|\*63\b|x\d")


def structure_signature(d: str) -> tuple:
    return tuple(sorted(sorted(STRUCTURE.findall(h)) for h in d.split("/")))


def score_one(consensus: str, call: dict) -> dict:
    if call.get("status") != "called" or not call.get("diplotype"):
        return {"bucket": "no_call", "detail": call.get("reason") or call.get("status")}
    opts = {norm(x) for x in str(call["diplotype"]).split(";") if x.strip()}
    exact = {norm(consensus.replace(" ", ""))}
    if opts <= exact and opts:
        return {"bucket": "exact"}
    if opts & variants_of(consensus):
        return {"bucket": "exact_optional" if len(opts) == 1 else "no_call", "called": sorted(opts)}
    if len(opts) > 1:
        return {"bucket": "no_call", "detail": "several equally likely diplotypes, none the consensus", "called": sorted(opts)}
    c = next(iter(opts))
    if structure_signature(c) == structure_signature(norm(consensus.replace(" ", "").replace("(", "").replace(")", ""))):
        return {"bucket": "structure_only", "called": c}
    return {"bucket": "mismatch", "called": c}


def run(ref: str, urls: dict, cache: Path, shard: tuple[int, int], reverse: bool = False) -> int:
    from core.cyp2d6_cyrius import call_cyp2d6
    out = cache / "cyp2d6"
    out.mkdir(parents=True, exist_ok=True)
    k, n = shard
    ordered = sorted(truth_rows())
    spread = [ordered[i] for r in range(7) for i in range(r, len(ordered), 7)]       # any prefix of the run is a mix of populations (IDs cluster by population)
    for i, sample in enumerate(spread[::-1] if reverse else spread):
        done = out / f"{sample}.json"
        if i % n != k or done.exists() or sample not in urls:
            continue
        c = call_cyp2d6(urls[sample], cache / "cyp2d6-work" / sample, reference=ref, slice_workers=4)
        done.write_text(json.dumps({"sample": sample, "source": urls[sample], "status": c.status, "diplotype": c.diplotype, "filter": c.filter,
                                    "reason": c.reason}, indent=1))
        print(sample, c.status, c.diplotype, flush=True)
    return 0


def score(cache: Path) -> dict:
    truth = truth_rows()
    rows = []
    for sample, consensus in sorted(truth.items()):
        path = cache / "cyp2d6" / f"{sample}.json"
        if not path.exists():
            continue
        rows.append({"sample": sample, "getrm": consensus, **score_one(consensus, json.loads(path.read_text()))})
    counts = Counter(r["bucket"] for r in rows)
    return {"n": len(rows), "buckets": dict(counts), "rows": rows}


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--ref")
    ap.add_argument("--cram-urls", type=Path)
    ap.add_argument("--cache", type=Path, required=True)
    ap.add_argument("--run", action="store_true")
    ap.add_argument("--score", action="store_true", help="score the cache (what happens when --run is absent)")
    ap.add_argument("--shard", default="0/1")
    ap.add_argument("--reverse", action="store_true", help="walk the spread list from its end (a second pair of workers meets the first in the middle)")
    ap.add_argument("--out", type=Path)
    args = ap.parse_args(argv)
    if args.run:
        k, n = (int(x) for x in args.shard.split("/"))
        return run(args.ref, json.loads(args.cram_urls.read_text()), args.cache, (k, n), args.reverse)
    s = score(args.cache)
    if args.out:
        args.out.write_text(json.dumps(s, indent=1) + "\n")
    print(json.dumps({"n": s["n"], "buckets": s["buckets"]}))
    return 0


if __name__ == "__main__":
    sys.exit(main())
