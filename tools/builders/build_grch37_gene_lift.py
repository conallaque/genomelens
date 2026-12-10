#!/usr/bin/env python3
# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Build the table that moves a GRCh37 position inside one of the Neurodevelopment section's 38 genes to GRCh38 (D28b, 2026-11-27).

WHY THIS EXISTS. The rare-variant list (`risk/gene_rare_variants.py`) looks a variant up in a GRCh38 frequency table, scores it with a GRCh38 table and names it against GRCh38 transcript models. The user's own files are GRCh37, so each of
their positions is moved to GRCh38 first (`risk/grch37_lift.py`). This builds the part of the UCSC chain between the two assemblies that those 38 genes need: no chain file is read when a report is made.

SOURCE, public and read as data: the UCSC `hg38ToHg19.over.chain.gz`, read the other way (the chain's query is GRCh37, which is what a GRCh37 position is found in). Its size and SHA-256 are written in the header of the output.

THE RULES, each fail-closed (a position that cannot be moved is not in the table, so it is not moved, and the list does not guess):
  * a GRCh37 position inside a gene's span (plus a margin for an indel's anchor) is moved only through a block of a chain whose target is the same chromosome of GRCh38 on the same strand;
  * where chains overlap the one with the highest score is used; chains of equal score that disagree leave the stretch out;
  * where the best chain is on another chromosome or the other strand, the stretch is left out (a reversed stretch would need its alleles complemented, and that is not done here);
  * a position in a gap of its chain (an insertion in one assembly) is in no segment.

The output holds segments: GRCh37 0-based half-open [start, end) and the offset to add to get the GRCh38 0-based position, per chromosome. The reference base at the moved position is checked against GRCh38 when a report is made, not here.

Run:  python3 -m tools.builders.build_grch37_gene_lift --chain hg38ToHg19.over.chain.gz [--out data/intelligence_transcripts/lift_grch37_to_grch38.tsv.gz] [--check]
"""
from __future__ import annotations

import argparse
import datetime
import gzip
import hashlib
import io
import itertools
import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent.parent
sys.path.insert(0, str(ROOT))

from tools.builders.lift_y_positions import (  # noqa: E402  (the repository's one chain reader)
    Block,
    read_blocks,
)

OUT = ROOT / "data" / "intelligence_transcripts" / "lift_grch37_to_grch38.tsv.gz"
MARKERS = ROOT / "data" / "intelligence_markers.json"
#: bases kept either side of a gene's GRCh37 span, for the anchor and the length of an indel at the span's edge
MARGIN = 1_000
COLUMNS = ("contig", "grch37_start", "grch37_end", "offset_to_grch38")
CHAIN_URL = "https://hgdownload.soe.ucsc.edu/goldenPath/hg38/liftOver/hg38ToHg19.over.chain.gz"


def gene_spans(markers_path: Path = MARKERS) -> dict[str, list[tuple[int, int]]]:
    """{contig without 'chr': [(start, end)]} of the genes' GRCh37 spans (1-based, as the markers file holds them), merged where they overlap and widened by MARGIN."""
    by: dict[str, list[tuple[int, int]]] = {}
    for g in json.loads(markers_path.read_text(encoding="utf-8"))["genes"]:
        s = g.get("span_grch37") or {}
        if s:
            by.setdefault(str(s["chrom"]), []).append((max(int(s["start"]) - MARGIN, 1), int(s["end"]) + MARGIN))
    merged: dict[str, list[tuple[int, int]]] = {}
    for c, iv in by.items():
        iv.sort()
        m = [list(iv[0])]
        for a, b in iv[1:]:
            if a <= m[-1][1] + 1:
                m[-1][1] = max(m[-1][1], b)
            else:
                m.append([a, b])
        merged[c] = [(a, b) for a, b in m]
    return merged


def resolve(blocks: list[Block], contig: str, lo: int, hi: int) -> tuple[list[tuple[int, int, int]], dict[str, int]]:
    """The segments of the GRCh37 stretch [lo, hi) (0-based) of `contig` that move to exactly one place on the same chromosome of GRCh38 on the same strand: [(start, end, offset)] sorted and merged, and how many bases were left out and why.
    `blocks` are the chain's blocks whose query is this chromosome of GRCh37."""
    name = "chr" + contig
    near = [b for b in blocks if b.q_name == name and b.q_end > lo and b.q_start < hi]
    cuts = sorted({lo, hi} | {x for b in near for x in (b.q_start, b.q_end) if lo < x < hi})
    segments: list[list[int]] = []
    left_out = {"no_block": 0, "other_contig_or_strand": 0, "ambiguous": 0}
    for x, y in itertools.pairwise(cuts):
        covering = [b for b in near if b.q_start <= x and y <= b.q_end]
        if not covering:
            left_out["no_block"] += y - x
            continue
        best = max(b.score for b in covering)
        top = [b for b in covering if b.score == best]
        if any(b.t_name != name or b.q_strand != "+" for b in top):
            left_out["other_contig_or_strand"] += y - x
            continue
        offsets = {b.t_start - b.q_start for b in top}
        if len(offsets) != 1:
            left_out["ambiguous"] += y - x
            continue
        off = offsets.pop()
        if segments and segments[-1][1] == x and segments[-1][2] == off:
            segments[-1][1] = y
        else:
            segments.append([x, y, off])
    return [(a, b, o) for a, b, o in segments], left_out


def derive(blocks: list[Block], spans: dict[str, list[tuple[int, int]]]) -> tuple[dict[str, list[tuple[int, int, int]]], dict[str, int]]:
    table: dict[str, list[tuple[int, int, int]]] = {}
    counts = {"bases_in_spans": 0, "bases_moved": 0, "no_block": 0, "other_contig_or_strand": 0, "ambiguous": 0}
    by_query: dict[str, list[Block]] = {}
    for b in blocks:
        by_query.setdefault(b.q_name, []).append(b)
    for contig in sorted(spans, key=lambda c: (len(c), c)):
        segs: list[tuple[int, int, int]] = []
        for a, b in spans[contig]:
            s, out = resolve(by_query.get("chr" + contig, []), contig, a - 1, b)
            segs += s
            counts["bases_in_spans"] += b - a + 1
            for k, v in out.items():
                counts[k] += v
        table[contig] = sorted(segs)
        counts["bases_moved"] += sum(e - st for st, e, _ in segs)
    return table, counts


def _sha(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def render(table: dict[str, list[tuple[int, int, int]]], counts: dict[str, int], chain: Path, built: str) -> bytes:
    header = [
        "# GRCh37 to GRCh38 segments for the 38 genes of the Neurodevelopment section (D28b, 2026-11-27). Built by tools/builders/build_grch37_gene_lift.py from the UCSC hg38ToHg19 chain read the other way.",
        f"# Chain: {CHAIN_URL}, {chain.stat().st_size:,} bytes, SHA-256 {_sha(chain)}. Built {built}. Spans: data/intelligence_markers.json span_grch37, widened by {MARGIN:,} bases.",
        "# " + ", ".join(f"{k} {v:,}" for k, v in counts.items()) + ".",
        "# A stretch whose best chain is on another chromosome or the other strand, or where chains of equal score disagree, is not listed. Positions are 0-based half-open on GRCh37; GRCh38 0-based = GRCh37 0-based + offset.",
        "\t".join(COLUMNS),
    ]
    rows = [f"{c}\t{a}\t{b}\t{o}" for c in sorted(table, key=lambda c: (len(c), c)) for a, b, o in table[c]]
    buf = io.BytesIO()
    with gzip.GzipFile(filename="", mode="wb", fileobj=buf, mtime=0) as gz:
        gz.write(("\n".join(header + rows) + "\n").encode("ascii"))
    return buf.getvalue()


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--chain", type=Path, required=True, help="hg38ToHg19.over.chain.gz")
    ap.add_argument("--out", type=Path, default=OUT)
    ap.add_argument("--built", default=datetime.date.today().isoformat(), help="the date written in the header (default today)")
    ap.add_argument("--check", action="store_true", help="compare with the file at --out instead of writing it; exit 1 when they differ")
    args = ap.parse_args(argv)
    table, counts = derive(read_blocks(args.chain, target=None, query=None), gene_spans())
    data = render(table, counts, args.chain, args.built)
    if args.check:
        same = args.out.exists() and args.out.read_bytes() == data
        print("up to date" if same else "differs from the chain", args.out)
        return 0 if same else 1
    args.out.write_bytes(data)
    print(f"wrote {args.out}: " + ", ".join(f"{k} {v:,}" for k, v in counts.items()))
    return 0


if __name__ == "__main__":
    sys.exit(main())
