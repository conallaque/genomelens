#!/usr/bin/env python3
# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Find the registry rows that sit in a segment whose strand is flipped between GRCh37 and GRCh38 and add them to data/grch37_positions.json (RC9, 2026-12-05, ledger E-799).

    python3 -m tools.builders.scan_inverted_segments --fasta37 hs37d5.fa --fasta38 GRCh38.fa [--write]

WHY. A few segments of the genome are assembled on opposite strands in GRCh37 and GRCh38. A SNV there has the complement alleles on the plus strand of the other build: MSMB rs10993994 is A/G on GRCh38 and T/C on GRCh37, so a GRCh37 callset's "TT" counted zero copies
of the curated risk allele A where the same person on GRCh38 ("AA") counts two. A GRCh37 VCF or array file always states its alleles on the GRCh37 plus strand.

HOW. For every registry SNV that has both a GRCh38 position and the GRCh37 position its source recorded (`data/rsid_grch38_coordinates.tsv`: `pos_grch38`, `original_pos`), the 21 bases around the site on GRCh37 are compared with the 21 around it on GRCh38. The site is
INVERTED when the GRCh37 bases are the reverse complement of the GRCh38 ones (every base, so the whole window and not one letter; an inverted site always has a different reference letter, since a base is never its own complement). A site whose reference letter
merely differs with equal flanks is not inverted (the assemblies carry a different allele there: `data/grch37_reference_bases.json`, "differs"); those are recorded under `snv_ref_differs` with both bases, so the position resolver can serve them. Rows with no recorded GRCh37 position cannot be scanned and are counted. Indel, gene-span and marker lifts need a mapping on
the same strand (`build_grch37_positions.py` requires strand 1), so an inverted one shows up there as unmapped, and there are none.
"""
from __future__ import annotations

import argparse
import csv
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
TSV = ROOT / "data" / "rsid_grch38_coordinates.tsv"
OUT = ROOT / "data" / "grch37_positions.json"
K = 10
_RC = str.maketrans("ACGT", "TGCA")


def revcomp(s: str) -> str:
    return s.translate(_RC)[::-1]


def scan(f37, f38) -> dict:
    def win(f, chrom, pos):
        name = chrom if chrom in f.references else "chr" + chrom
        return f.fetch(name, pos - 1 - K, pos + K).upper()
    inverted, ref_differs, unscanned, scanned = {}, {}, 0, 0
    with open(TSV) as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))
    for r in rows:
        if str(r.get("chrom")) in ("MT", "M", "chrM") or len(str(r.get("ref") or "")) != 1 or not str(r.get("original_pos") or "").isdigit() or r.get("original_build") != "GRCh37" or not str(r.get("pos_grch38") or "").isdigit():
            unscanned += 1
            continue
        scanned += 1
        a, b = win(f38, r["chrom"], int(r["pos_grch38"])), win(f37, r["original_chrom"] or r["chrom"], int(r["original_pos"]))
        if set(a) <= set("ACGT") and set(b) <= set("ACGT") and b == revcomp(a):
            inverted[r["rsid"]] = {"chrom": r["chrom"], "pos38": int(r["pos_grch38"]), "pos37": int(r["original_pos"]), "ref38": a[K], "ref37": b[K]}
        elif set(a) <= set("ACGT") and set(b) <= set("ACGT") and a[K] != b[K] and a[:K] + a[K + 1:] == b[:K] + b[K + 1:]:
            # the 20 bases around the site are the same on the same strand, the site's own base differs: the GRCh37 assembly carries the other allele there (CYP3A5 rs776746 and 10 more)
            ref_differs[r["rsid"]] = {"chrom": r["chrom"], "pos38": int(r["pos_grch38"]), "pos37": int(r["original_pos"]), "ref38": a[K], "ref37": b[K]}
    return {"inverted": inverted, "ref_differs": ref_differs, "scanned": scanned, "unscanned": unscanned}


def main(argv=None) -> int:
    import pysam
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--fasta37", required=True)
    ap.add_argument("--fasta38", required=True)
    ap.add_argument("--write", action="store_true")
    a = ap.parse_args(argv)
    res = scan(pysam.FastaFile(a.fasta37), pysam.FastaFile(a.fasta38))
    print(json.dumps(res, indent=1, sort_keys=True))
    if a.write:
        doc = json.loads(OUT.read_text())
        doc["inverted_segments"] = res["inverted"]
        doc["snv_ref_differs"] = res["ref_differs"]
        doc["inverted_scan"] = {"scanned": res["scanned"], "unscanned": res["unscanned"]}
        OUT.write_text(json.dumps(doc, indent=1, sort_keys=True) + "\n")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
