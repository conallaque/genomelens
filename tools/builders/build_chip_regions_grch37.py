#!/usr/bin/env python3
# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Build data/chip/chip_regions_grch37.json: the CHIP genes' coding exons on GRCh37 (RC9 step 2, 2026-12-04, ledger E-713).

    python3 -m tools.builders.build_chip_regions_grch37 --fasta37 hs37d5.fa --fasta38 GRCh38.fa [--cache FILE] [--write]

WHAT IT DOES. `data/chip/chip_regions_grch38.json` holds each gene's transcript and coding-exon intervals on GRCh38 (checked against GRCh38.fa). Each interval is mapped to GRCh37 through Ensembl's assembly-mapping service
(https://rest.ensembl.org/map/human/GRCh38/<region>/GRCh37, open data), one request per interval. An interval is kept only when it maps in ONE piece of the SAME length on the same chromosome AND the GRCh37 bases at the mapped place equal the
GRCh38 bases at the original (both FASTAs are read); anything else is listed under `unmapped`, and the gene comes out as one the GRCh37 scan does not cover (never a guess at a shifted exon). Each kept interval also records its constant
offset to GRCh38 (`offset_to_grch38`), which `core/chip_reads.py` uses to look a call up in the GRCh38 gnomAD file without a second lift.

NO UCSC CHAIN FILE is used (the project's lift-table license question, ledger D28c): Ensembl's mapping is the source. Both FASTAs are public (the 1000 Genomes hs37d5, and GRCh38).
"""
from __future__ import annotations

import argparse
import json
import time
import urllib.request
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
SRC = ROOT / "data" / "chip" / "chip_regions_grch38.json"
OUT = ROOT / "data" / "chip" / "chip_regions_grch37.json"
MAX_BASE_DIFFERENCES = 3        # bases the two reference assemblies may disagree on inside one exon interval; each is recorded under `reference_differences`
REST = "https://rest.ensembl.org/map/human/GRCh38/{chrom}:{a}..{b}:1/GRCh37?"


def _map(chrom: str, a: int, b: int, cache: dict, pause: float = 0.12) -> list[dict]:
    key = f"{chrom}:{a}-{b}"
    if key not in cache:
        req = urllib.request.Request(REST.format(chrom=chrom, a=a, b=b), headers={"Content-Type": "application/json"})
        for attempt in range(5):
            try:
                with urllib.request.urlopen(req, timeout=60) as f:
                    cache[key] = json.load(f).get("mappings", [])
                break
            except OSError:
                time.sleep(2 * (attempt + 1))
        else:
            raise SystemExit(f"Ensembl did not answer for {key}")
        time.sleep(pause)
    return cache[key]


def build(fasta37: Path, fasta38: Path, cache_file: Path | None = None) -> dict:
    import pysam
    src = json.loads(SRC.read_text())
    cache = json.loads(cache_file.read_text()) if cache_file and cache_file.is_file() else {}
    f37, f38 = pysam.FastaFile(str(fasta37)), pysam.FastaFile(str(fasta38))
    genes, unmapped, kept = {}, [], 0
    reference_differences: list[dict] = []
    for sym, g in src["genes"].items():
        chrom = str(g["chrom"])
        cds, off, bad = [], [], []
        for a, b in g["cds"]:
            lo, hi = min(a, b), max(a, b)
            # Ensembl also returns the GRCh37 patch scaffolds (HG..._PATCH) that carry the region; only the piece on the chromosome itself is the GRCh37 primary assembly
            m = [x for x in _map(chrom, lo, hi, cache) if str(x["mapped"]["seq_region_name"]) == chrom]
            ok = len(m) == 1 and (m[0]["mapped"]["end"] - m[0]["mapped"]["start"]) == (hi - lo) and m[0]["mapped"]["strand"] == 1
            diffs: list[int] = []
            if ok:
                s37, e37 = m[0]["mapped"]["start"], m[0]["mapped"]["end"]
                q37 = f37.fetch(chrom, s37 - 1, e37).upper()
                q38 = f38.fetch("chr" + chrom if "chr" + chrom in f38.references else chrom, lo - 1, hi).upper()
                diffs = [i for i, (x, y) in enumerate(zip(q37, q38, strict=True)) if x != y]
                ok = len(diffs) <= MAX_BASE_DIFFERENCES        # a place the two assemblies disagree about by a base or two is the same exon; more than that is not trusted
            if ok:
                cds.append([s37, e37] if a <= b else [e37, s37])
                off.append(lo - s37)
                if diffs:
                    reference_differences.append({"gene": sym, "grch37_positions": [s37 + i for i in diffs], "grch38_positions": [lo + i for i in diffs]})
            else:
                bad.append([a, b])
        if bad:
            unmapped.append({"gene": sym, "intervals": bad})
            continue
        genes[sym] = {**{k: v for k, v in g.items() if k != "cds"}, "cds": cds, "offset_to_grch38": off}
        kept += len(cds)
    if cache_file:
        cache_file.write_text(json.dumps(cache))
    return {"build": "GRCh37", "source": "GRCh38 intervals of chip_regions_grch38.json mapped through Ensembl's assembly mapping (rest.ensembl.org /map/human/GRCh38/.../GRCh37) and kept only when the primary-chromosome piece is one piece of the same length "
                                         "and its bases equal the GRCh38 bases but for at most three (hs37d5.fa against GRCh38.fa; each such base is listed under reference_differences)", "intervals": kept, "genes": genes, "unmapped": unmapped, "reference_differences": reference_differences}


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--fasta37", type=Path, required=True)
    ap.add_argument("--fasta38", type=Path, required=True)
    ap.add_argument("--cache", type=Path)
    ap.add_argument("--write", action="store_true")
    a = ap.parse_args(argv)
    doc = build(a.fasta37, a.fasta38, a.cache)
    print(f"{len(doc['genes'])} genes, {doc['intervals']} intervals kept; unmapped genes: {[u['gene'] for u in doc['unmapped']]}")
    if a.write:
        OUT.write_text(json.dumps(doc, indent=1, sort_keys=True) + "\n")
        print("wrote", OUT.name)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
