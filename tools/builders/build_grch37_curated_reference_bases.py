#!/usr/bin/env python3
# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Build data/grch37_reference_bases.json: which GRCh37 reference bases differ from GRCh38's at the program's single-base sites (RC9, 2026-12-04, ledger E-716).

    python3 -m tools.builders.build_grch37_curated_reference_bases --fasta37 hs37d5.fa [--write]

For each single-base row of `data/rsid_grch38_coordinates.tsv` (GRCh38 reference base `ref`, its dbSNP GRCh37 placement `original_chrom`/`original_pos`), the hs37d5 base at that placement is read. Equal -> `same_as_grch38`;
different but one of the row's own alleles -> `differs` with both bases; a base that is none of the row's alleles -> `unplaceable` (never guessed). `core.grch37_reference` reads the result. Not the P-06 builder (`build_grch37_reference_bases.py`),
which writes the registry's GRCh37 bases for the match-only rows; this one records the GRCh37 base for the dose of a reference block.
"""
from __future__ import annotations

import argparse
import csv
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
TABLE = ROOT / "data" / "rsid_grch38_coordinates.tsv"
OUT = ROOT / "data" / "grch37_reference_bases.json"


def build(fasta37: Path) -> dict:
    import pysam
    fa = pysam.FastaFile(str(fasta37))
    same: list[str] = []
    differs: dict[str, dict] = {}
    unplaceable: list[dict] = []
    for r in csv.DictReader((ln for ln in TABLE.read_text().splitlines() if not ln.startswith("#")), delimiter="\t"):
        alts = [a for a in r["alt"].split(",") if a]
        if len(r["ref"]) != 1 or any(len(a) != 1 for a in alts) or r["original_build"] != "GRCh37" or not r["original_pos"]:
            continue
        if r["original_chrom"] not in fa.references:
            continue                                   # an alternate-locus placement: no hs37d5 base to read
        alleles = {r["ref"].upper(), *(a.upper() for a in alts)}
        base = fa.fetch(r["original_chrom"], int(r["original_pos"]) - 1, int(r["original_pos"])).upper()
        if base == r["ref"].upper():
            same.append(r["rsid"])
        elif base in alleles:
            differs[r["rsid"]] = {"chrom": r["original_chrom"], "pos_grch37": int(r["original_pos"]), "ref_grch37": base, "ref_grch38": r["ref"].upper()}
        else:
            unplaceable.append({"rsid": r["rsid"], "why": f"hs37d5.fa has {base} at the recorded GRCh37 position, which is not one of the row's alleles {sorted(alleles)}"})
    return {"source": "hs37d5.fa (1000 Genomes, GRCh37) and GRCh38.fa (Ensembl 112) read at each table row's recorded positions", "same_as_grch38": sorted(set(same)),
            "differs": dict(sorted(differs.items())), "unplaceable": unplaceable}


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--fasta37", type=Path, required=True)
    ap.add_argument("--write", action="store_true")
    a = ap.parse_args(argv)
    doc = build(a.fasta37)
    print(f"{len(doc['same_as_grch38'])} same, {len(doc['differs'])} differ, {len(doc['unplaceable'])} unplaceable")
    if a.write:
        OUT.write_text(json.dumps(doc, indent=1) + "\n")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
