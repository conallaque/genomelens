#!/usr/bin/env python3
# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Add the GRCh37 positions of the ACE I/D Alu breakpoints and the three one-base indel loci to data/grch37_positions.json (RC9, 2026-12-05, ledger E-794).

    python3 -m tools.builders.build_grch37_estimate_loci --fasta37 hs37d5.fa --fasta38 GRCh38.fa [--cache FILE] [--write]

`core/ace_alu.py` reads the two flank junctions of the 287-base Alu in ACE intron 16 and `core/indel_no_call_estimates.py` counts reads at GJB2 35delG, NOD2 1007fs and MMP1 1G/2G, all at GRCh38 positions. Each is lifted the way
`build_grch37_positions.py` lifts everything: through Ensembl's open assembly mapping, kept only when the interval, WITH 40 bases of flank each side, maps in one piece of the same length and the GRCh37 reference bases equal the GRCh38 ones
(so the run the indel sits in, and the 13-base target site the Alu duplicates, are the same sequence on both builds). A locus that fails is listed under `unmapped` and is never read at its GRCh38 position.
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path

from tools.builders.build_grch37_positions import OUT, Lifter

FLANK = 40
ACE_RIGHT38, ACE_LEFT38, ACE_CHROM = 63_488_530, 63_488_543, "17"
#: label -> (rsid, chrom, GRCh38 position, REF, ALT), the rows of `core.indel_no_call_estimates.ESTIMATED_ROWS` that count reads at one site
FRACTION_ROWS = {"GJB2 35delG": ("rs80338939", "13", 20_189_546, "AC", "A"), "NOD2 1007fs": ("rs2066847", "16", 50_729_867, "G", "GC"), "MMP1 1G/2G": ("rs1799750", "11", 102_799_764, "TC", "T")}


def build(L: Lifter) -> dict:
    out: dict = {"ace": None, "indel_estimates": {}}
    hit = L.interval(ACE_CHROM, ACE_RIGHT38 - FLANK, ACE_LEFT38 + FLANK, "ACE Alu junctions")
    if hit:
        right = hit[0] + FLANK
        out["ace"] = {"chrom": ACE_CHROM, "right": right, "left": right + (ACE_LEFT38 - ACE_RIGHT38)}
    for label, (rsid, chrom, pos, ref, alt) in FRACTION_ROWS.items():
        h = L.interval(chrom, pos - FLANK, pos + len(ref) - 1 + FLANK, label)
        if h:
            out["indel_estimates"][label] = {"rsid": rsid, "chrom": chrom, "pos": h[0] + FLANK, "ref": ref, "alt": alt}
    return out


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--fasta37", required=True)
    ap.add_argument("--fasta38", required=True)
    ap.add_argument("--cache")
    ap.add_argument("--write", action="store_true")
    a = ap.parse_args(argv)
    L = Lifter(Path(a.fasta37), Path(a.fasta38), Path(a.cache) if a.cache else None)
    new = build(L)
    L.save()
    print(json.dumps(new, indent=1), "\nunmapped:", L.unmapped)
    if a.write:
        doc = json.loads(OUT.read_text())
        doc["ace"], doc["indel_estimates"] = new["ace"], new["indel_estimates"]
        doc["unmapped"] = [u for u in doc.get("unmapped", []) if u.get("locus") not in ("ACE Alu junctions", *FRACTION_ROWS)] + L.unmapped
        OUT.write_text(json.dumps(doc, indent=1, sort_keys=True) + "\n")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
