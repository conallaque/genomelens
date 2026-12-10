# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Does the GRCh37 Y path, through the lifted table, call the same lineage as the GRCh38 path for the same man? (D8d, 2026-11-25)

Layer: outside the product (benchmark tooling). It reads public 1000 Genomes files only: the phase 3 chrY genotypes (GRCh37, 1,233 men, one VCF) and the chrY region of each man's DRAGEN gVCF
(GRCh38, as text). For each man it builds the GRCh37 file two ways and calls all three through the engine's own reader and Y caller, so what is measured is the program and not a reimplementation:

  grch37_alt_only              only the records where the man carries the ALT allele: what a variant-only callset looks like (a PGP VCF, most array-derived VCFs)
  grch37_with_reference_calls  also the records where he carries the reference allele, which the phase 3 file keeps for every site that varies in the cohort: closer to a whole-genome callset
  grch38_gvcf                  his DRAGEN gVCF's chrY region read by the D8c path, the call the GRCh37 call is compared with

THE COMPARISON of two calls is one of: `same` terminal clade; `a_deeper` or `b_deeper` where one terminal lies on the other's path (the shallower call is an ancestor of the deeper: no
disagreement, different reach); `diverge` where the two paths split (a disagreement: the lift or the table is wrong somewhere, or the data are); `no_call` where either side made no call.
A call that says "Unresolved", "Insufficient" or "A or B" is a no call here unless both sides say the same.

    python -m tools.benchmark.validate_y_grch37 --phase3 PHASE3.vcf.gz --dragen DIR --samples HG00096 HG00101 ... [--out DIR]

where DIR holds `<sample>/<sample>.chrY.gvcf` for each sample. Synthetic files only in the tests; the numbers are in `docs/evidence/Y-GRCH37-LIFT.md`.
"""
from __future__ import annotations

import argparse
import json
import sys
import tempfile
from collections import Counter
from pathlib import Path

HEADER = ["##fileformat=VCFv4.2", "##contig=<ID=Y,length=59373566>", '##FORMAT=<ID=GT,Number=1,Type=String,Description="gt">',
          "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1"]


def phase3_records(vcf: Path, sample: str) -> tuple[list[str], list[str]]:
    """(alt-only lines, lines with reference calls too) of one man's column of a multi-sample haploid VCF: single-base SNVs with a called allele only."""
    import pysam
    alt: list[str] = []
    full: list[str] = []
    for rec in pysam.VariantFile(str(vcf)):
        gt = rec.samples[sample]["GT"]
        if not gt or gt[0] is None or len(rec.ref) != 1 or len(rec.alts or ()) != 1 or len(rec.alts[0]) != 1:
            continue
        if gt[0] == 1:
            line = f"Y\t{rec.pos}\t.\t{rec.ref}\t{rec.alts[0]}\t50\tPASS\t.\tGT:DP\t1:30"
            alt.append(line)
            full.append(line)
        elif gt[0] == 0:
            full.append(f"Y\t{rec.pos}\t.\t{rec.ref}\t{rec.alts[0]}\t50\tPASS\t.\tGT:DP\t0:30")
    return alt, full


def call(path: Path, build: str) -> dict:
    """The engine's own reader and Y caller on one VCF."""
    import pandas as pd

    from ancestry import y_haplogroup as Y
    from core import assay, genome_input
    empty = pd.DataFrame(columns=["chrom", "pos", "genotype"]).set_index(pd.Index([], name="rsid"))
    snps, profile = genome_input.enrich_and_profile_vcf(empty, str(path), build, log=lambda *a, **k: None)
    assay.stamp(snps, assay.WGS)
    snps.attrs["build"] = build
    r = Y.analyze_y_haplogroup(snps)
    return {"terminal": r.get("terminal_haplogroup"), "path": r.get("haplogroup_path"), "status": r.get("status"), "confidence": r.get("confidence"),
            "confirmed": r.get("n_markers_confirmed"), "on_path": r.get("n_markers_on_path"), "contradictions": r.get("contradictions"),
            "withheld": profile.get("y_tree_withheld")}


def lineage(c: dict | None) -> list[str] | None:
    """The clades of a call from the root to its terminal, or None where it made no call."""
    if not c or c.get("status") not in ("resolved", "under_resolved") or not c.get("path"):
        return None
    return [x.strip() for x in str(c["path"]).split(">")]


def compare(a: dict | None, b: dict | None) -> str:
    """`same`, `a_deeper`, `b_deeper`, `diverge` or `no_call`, for the lineages of two calls."""
    la, lb = lineage(a), lineage(b)
    if la is None or lb is None:
        return "same" if (a and b and a.get("terminal") == b.get("terminal") and a.get("status") == b.get("status")) else "no_call"
    if la == lb:
        return "same"
    if lb == la[:len(lb)]:
        return "a_deeper"
    if la == lb[:len(la)]:
        return "b_deeper"
    return "diverge"


def summarize(men: list[dict]) -> dict:
    out = {"men": len(men)}
    for key in ("grch37_alt_only", "grch37_with_reference_calls"):
        out[key] = dict(Counter(m[f"vs_grch38_{key}"] for m in men))
    return out


def run(phase3: Path, dragen: Path, samples: list[str]) -> list[dict]:
    rows = []
    for s in samples:
        alt, full = phase3_records(phase3, s)
        with tempfile.TemporaryDirectory() as tmp:
            calls = {}
            for key, lines in (("grch37_alt_only", alt), ("grch37_with_reference_calls", full)):
                p = Path(tmp) / f"{key}.vcf"
                p.write_text("\n".join(HEADER + lines) + "\n")
                calls[key] = call(p, "grch37")
        g38 = dragen / s / f"{s}.chrY.gvcf"
        calls["grch38_gvcf"] = call(g38, "grch38") if g38.exists() else None
        rows.append({"sample": s, "alt_records": len(alt), "reference_records": len(full) - len(alt), **calls,
                     "vs_grch38_grch37_alt_only": compare(calls["grch37_alt_only"], calls["grch38_gvcf"]),
                     "vs_grch38_grch37_with_reference_calls": compare(calls["grch37_with_reference_calls"], calls["grch38_gvcf"])})
    return rows


def render_markdown(rows: list[dict]) -> str:
    s = summarize(rows)
    lines = ["| Man | Alt records | GRCh37, alt only | GRCh37, with reference calls | GRCh38 gVCF | With reference calls versus GRCh38 |", "|---|---|---|---|---|---|"]
    for r in rows:
        def t(c):
            return "-" if not c else (c["terminal"] if lineage(c) else f"({c['status']})")
        lines.append(f"| {r['sample']} | {r['alt_records']} | {t(r['grch37_alt_only'])} | {t(r['grch37_with_reference_calls'])} | {t(r['grch38_gvcf'])} | {r['vs_grch38_grch37_with_reference_calls']} |")
    lines += ["", f"{s['men']} men. GRCh37 with reference calls versus GRCh38: " + ", ".join(f"{k} {v}" for k, v in sorted(s["grch37_with_reference_calls"].items())) + ".",
              "GRCh37 alt only versus GRCh38: " + ", ".join(f"{k} {v}" for k, v in sorted(s["grch37_alt_only"].items())) + "."]
    return "\n".join(lines) + "\n"


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--phase3", type=Path, required=True, help="the 1000 Genomes phase 3 chrY genotype VCF (GRCh37)")
    ap.add_argument("--dragen", type=Path, required=True, help="a folder with <sample>/<sample>.chrY.gvcf for each sample")
    ap.add_argument("--samples", nargs="+", required=True)
    ap.add_argument("--out", type=Path, default=None)
    args = ap.parse_args(argv)
    rows = run(args.phase3, args.dragen, args.samples)
    text = render_markdown(rows)
    print(text)
    if args.out:
        args.out.mkdir(parents=True, exist_ok=True)
        (args.out / "y_grch37_men.json").write_text(json.dumps({"rows": rows, "summary": summarize(rows)}, indent=1, default=str), encoding="utf-8")
        (args.out / "y_grch37_men.md").write_text(text, encoding="utf-8")
    return 0


if __name__ == "__main__":
    sys.exit(main())
