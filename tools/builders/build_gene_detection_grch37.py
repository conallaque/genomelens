#!/usr/bin/env python3
# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Build data/gene_detection/grch37_lift.json: where each registry gene sits on GRCh37 (ledger E-795, 2026-12-05).

    python3 -m tools.builders.build_gene_detection_grch37 --fasta37 hs37d5.fa --fasta38 GRCh38.fa [--cache FILE] [--write]

The gene-detection registry (`data/gene_detection`: transcripts, exon windows, per-gene ClinVar snapshots) is in GRCh38 coordinates, so on a GRCh37 callset the screen did not run. This does NOT copy
or re-derive any of it for GRCh37. It records, per gene, the stretches of the gene's span where GRCh37 and GRCh38 carry IDENTICAL reference bases at a fixed offset, so every coordinate the registry holds
(exons, coding limits, exon windows, snapshot positions) moves by that offset and the registry's own reference sequence stays valid as it is.

HOW (the approach of E-715, `build_grch37_positions`): each gene's span is mapped through Ensembl's open assembly mapping (rest.ensembl.org, /map/human/GRCh38/<region>/GRCh37; only the piece on the
chromosome itself, one piece of the same length per segment, forward strand). Each mapped segment is compared base by base between hs37d5.fa and GRCh38.fa; the segment is cut at every base that
differs, and what remains are the `runs` [start on GRCh38, end on GRCh38, offset]. No UCSC chain file is used (ledger D28c). Both FASTAs are public.

A gene is LIFTED when every exon of its transcript lies inside one mapped segment (one offset). A base the assemblies spell differently (in an exon or beside it) is recorded under `diffs` and the screen translates a call there to the registry's allele; a window (exon plus flank) is kept as far as the segments of its exons reach. A gene that fails is listed under
`unlifted` with the reason and is not screened on GRCh37: never a guess. A ClinVar snapshot record is lifted when its position and the 15 bases on each side lie inside one run, and is otherwise left out
of the GRCh37 snapshot.
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path

from tools.builders.build_grch37_positions import Lifter

ROOT = Path(__file__).resolve().parents[2]
DATA = ROOT / "data" / "gene_detection"
OUT = DATA / "grch37_lift.json"
FLANK = 15                                    # a snapshot record is lifted only with this many identical bases on each side


def _runs(L: Lifter, chrom: str, lo: int, hi: int, segs: list | None = None, diffs: dict | None = None) -> list[list[int]]:
    """[[start38, end38, offset], ...] over [lo, hi]: mapped, forward-strand, same-length segments cut at every base the two assemblies spell differently."""
    out: list[list[int]] = []
    for m in L._map(chrom, lo, hi):
        o, p = m["original"], m["mapped"]
        if p["strand"] != 1 or p["start"] > p["end"] or o["start"] > o["end"] or (p["end"] - p["start"]) != (o["end"] - o["start"]):
            continue
        a38, b38 = o["start"], o["end"]
        s37 = L._bases(L.f37, chrom, p["start"], p["end"])
        s38 = L._bases(L.f38, chrom, a38, b38)
        shift = p["start"] - a38
        if segs is not None:
            segs.append([a38, b38, shift])
        start = None
        for i, (x, y) in enumerate(zip(s37, s38, strict=True)):
            if x == y:
                if start is None:
                    start = i
            else:
                if diffs is not None:
                    diffs[a38 + i] = x          # the GRCh37 base at this GRCh38 position
                if start is not None:
                    out.append([a38 + start, a38 + i - 1, shift])
                    start = None
        if start is not None:
            out.append([a38 + start, b38, shift])
    return sorted(out)


def build(fasta37: Path, fasta38: Path, cache: Path | None) -> dict:
    L = Lifter(fasta37, fasta38, cache)
    genes = json.loads((DATA / "transcripts.json").read_text())["genes"]
    out: dict[str, dict] = {}
    unlifted: dict[str, str] = {}
    for sym, g in sorted(genes.items()):
        chrom = str(g["chrom"])
        los = [int(w[0]) for w in g["windows"]] + [int(e[0]) for e in g["exons"]]
        his = [int(w[1]) for w in g["windows"]] + [int(e[1]) for e in g["exons"]]
        lo, hi = min(los), max(his)
        # a window the registry reads (exons plus flank) has to sit whole inside one run; the snapshot spans the transcript, so the run list covers [lo, hi]
        segs: list = []
        diffs: dict = {}
        runs = _runs(L, chrom, lo, hi, segs, diffs)

        def seg_of(a: int, b: int, segs=segs):
            return next((r for r in segs if r[0] <= a and b <= r[1]), None)
        # Every exon has to lie inside one mapped segment (one constant offset). A base the assemblies spell differently, in an exon or beside it, does NOT stop the lift: it is recorded in `diffs` (GRCh38
        # position -> GRCh37 base) and the screen reads such a position against GRCh37's own base and translates it to the registry's allele (risk/gene_detection/detect.py).
        bad_exons = [e for e in g["exons"] if seg_of(int(e[0]), int(e[1])) is None]
        if bad_exons:
            unlifted[sym] = (f"{len(bad_exons)} of {len(g['exons'])} exons have no one-piece, same-length mapping to GRCh37 (first: {bad_exons[0][0]}-{bad_exons[0][1]}), "
                             "so the gene's GRCh37 coordinates cannot be fixed by one offset")
            continue
        # a window is exon plus flank, kept as far as the mapped segment of each exon inside it reaches: one piece per segment its exons sit in
        wins: dict[str, list[list[int]]] = {}
        for w in g["windows"]:
            a, b = int(w[0]), int(w[1])
            inside = [e for e in g["exons"] if a <= int(e[0]) and int(e[1]) <= b] or [[a, b]]
            pieces = []
            for e in inside:
                sg = seg_of(int(e[0]), int(e[1]))
                piece = [max(a, sg[0]), min(b, sg[1]), sg[2]]
                if piece not in pieces:
                    pieces.append(piece)
            wins[f"{a}-{b}"] = pieces
        covered = [(p[0], p[1]) for ps in wins.values() for p in ps]
        in_diffs = {str(pos): base for pos, base in sorted(diffs.items()) if any(x <= pos <= y for x, y in covered)}
        out[sym] = {"chrom": chrom, "segments": segs, "runs": runs, "windows": wins, "diffs": in_diffs}
        exon_diffs = sum(1 for k in in_diffs if any(int(e[0]) <= int(k) <= int(e[1]) for e in g["exons"]))
        print(f"{sym}: {len(segs)} segments, {len(in_diffs)} differing bases ({exon_diffs} in exons)", flush=True)
    L.save()
    return {"schema": 1, "from": "GRCh38", "to": "GRCh37", "flank": FLANK, "genes": out, "unlifted": unlifted, "mapping_unmapped": L.unmapped,
            "method": "Ensembl assembly mapping, one piece of the same length, forward strand; segments cut at every base where hs37d5.fa and GRCh38.fa differ"}


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--fasta37", type=Path, required=True)
    ap.add_argument("--fasta38", type=Path, required=True)
    ap.add_argument("--cache", type=Path)
    ap.add_argument("--write", action="store_true")
    a = ap.parse_args()
    doc = build(a.fasta37, a.fasta38, a.cache)
    print(f"{len(doc['genes'])} genes lifted, {len(doc['unlifted'])} not: {doc['unlifted']}")
    if a.write:
        OUT.write_text(json.dumps(doc, indent=1, sort_keys=True) + "\n")
        print("wrote", OUT)


if __name__ == "__main__":
    main()
