#!/usr/bin/env python3
# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Build data/gba_l444p_window.json: the GBA1 L444P site and its neighbors on GRCh37 (RC9, 2026-12-04, ledger E-718).

    python3 -m tools.builders.build_gba_l444p_window --fasta37 hs37d5.fa --fasta38 GRCh38.fa [--write]

The GBA1-versus-GBAP1 site table (`data/paralog_sites/gba1_gbap1.tsv`) is in GRCh38 coordinates. The 801 bases around c.1448T>C (L444P, GRCh38 chr1:155,235,252) are the same sequence on GRCh37 (chr1:155,205,043), so the sites within
that window move by one constant offset; the offset is accepted only when the two FASTAs hold identical bases across the whole window. Public references only.
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "data" / "gba_l444p_window.json"
SITE38, SITE37, HALF = 155_235_252, 155_205_043, 400


def build(fasta37: Path, fasta38: Path) -> dict:
    import pysam
    a = pysam.FastaFile(str(fasta38)).fetch("1", SITE38 - 1 - HALF, SITE38 + HALF).upper()
    b = pysam.FastaFile(str(fasta37)).fetch("1", SITE37 - 1 - HALF, SITE37 + HALF).upper()
    if a != b:
        raise SystemExit("the 801 bases around L444P differ between the assemblies; no constant offset can be used")
    return {"site": "GBA1 c.1448T>C (L444P), plus-strand A in GBA1 and G in GBAP1", "chrom": "1", "grch38": SITE38, "grch37": SITE37, "offset_grch37_minus_grch38": SITE37 - SITE38, "half_window": HALF,
            "checked": "hs37d5.fa and GRCh38.fa hold identical bases over the whole window"}


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--fasta37", type=Path, required=True)
    ap.add_argument("--fasta38", type=Path, required=True)
    ap.add_argument("--write", action="store_true")
    a = ap.parse_args(argv)
    doc = build(a.fasta37, a.fasta38)
    print(doc)
    if a.write:
        OUT.write_text(json.dumps(doc, indent=1) + "\n")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
