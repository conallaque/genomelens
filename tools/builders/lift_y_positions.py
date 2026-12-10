#!/usr/bin/env python3
# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Lift the Y tree's marker positions from GRCh38 to GRCh37, and check each one against the GRCh37 sequence (D8d, 2026-11-25).

WHY THIS EXISTS. `data/y_phylogeny.tsv` carries GRCh38 positions only. On a GRCh37 file the caller (`ancestry/y_haplogroup.py`) therefore reads only the hand-written backbone, and since
D1 reads positions in the file's own build, a GRCh37 call stops where the backbone stops (the change audit, 2026-11-25: seven array genomes went from a deep call that rested on positions of
the other build to a shallow one). Lifting the table's positions gives a GRCh37 file the same addresses, and the reference-base sidecar for GRCh37 (`build_y_reference_bases --build grch37`)
lets a GRCh37 gVCF's reference blocks vote the way D8c lets a GRCh38 one.

SOURCES, both public and read as data: the UCSC `hg38ToHg19.over.chain.gz` (the chain between the two assemblies) and the UCSC hg19 `chrY.fa.gz` (the GRCh37 chrY sequence). Their SHA-256 are
written in the header of the output, so a reader can tell what it was made from.

THE RULES, each fail-closed (a position that cannot be lifted is DROPPED and counted, never guessed):
  * the position must lie in a block of a chain whose target is chrY and whose query is chrY on the same strand; where chains overlap the one with the highest score is used;
  * a position in a gap of its chain (an insertion in one assembly) is not mapped;
  * a position that lies in a block of a reversed or other-contig chain is dropped: the table's alleles are written for GRCh38's forward strand and are not complemented here;
  * two GRCh38 positions that lift to one GRCh37 position are both dropped;
  * the GRCh37 base at the lifted position must be an allele of a marker at the position (ancestral or derived). A position where it is neither is dropped: the lift or the table is wrong there.

Run:  python3 -m tools.builders.lift_y_positions --chain hg38ToHg19.over.chain.gz --fasta hg19.chrY.fa.gz [--out data/y_positions_grch37.tsv] [--check]
"""
from __future__ import annotations

import argparse
import bisect
import gzip
import hashlib
import sys
from dataclasses import dataclass
from pathlib import Path

from core import y_phylogeny

OUT = Path(__file__).resolve().parent.parent.parent / "data" / "y_positions_grch37.tsv"
GRCH37_CHRY_LENGTH = 59_373_566
HEADER_COLUMNS = ("grch38_pos", "grch37_pos")


@dataclass(frozen=True)
class Block:
    t_start: int   # 0-based, half-open, in the target (GRCh38)
    t_end: int
    q_start: int   # 0-based, in the query's own forward strand (GRCh37)
    q_end: int
    score: int
    chain_id: str
    q_name: str
    q_strand: str
    t_name: str = ""


def _open(path: Path):
    return gzip.open(path, "rt", encoding="ascii") if str(path).endswith(".gz") else open(path, encoding="ascii")


def read_blocks(chain_path: Path, target: str | None = "chrY", query: str | None = None) -> list[Block]:
    """Every aligned block of every chain whose target contig is `target` (None: any) and whose query contig is `query` (None: any), with the chain's score and contigs. The query's coordinates of a reversed
    chain are converted to its forward strand. The default reads the chains that start on GRCh38 chrY, which is what `Lifter` needs; `InverseLifter` reads `target=None, query="chrY"`."""
    out: list[Block] = []
    active = False
    with _open(chain_path) as fh:
        t = q = 0
        score = 0
        cid = q_name = q_strand = t_name = ""
        q_size = 0
        for line in fh:
            if line.startswith("chain"):
                f = line.split()
                active = (target is None or f[2] == target) and (query is None or f[7] == query)
                if active:
                    score, t_name, t, q_name, q_size, q_strand, q, cid = int(f[1]), f[2], int(f[5]), f[7], int(f[8]), f[9], int(f[10]), f[12]
                continue
            if not active or not line.strip():
                continue
            parts = line.split()
            size = int(parts[0])
            qs, qe = (q, q + size) if q_strand == "+" else (q_size - (q + size), q_size - q)
            out.append(Block(t, t + size, qs, qe, score, cid, q_name, q_strand, t_name))
            if len(parts) == 3:
                t += size + int(parts[1])
                q += size + int(parts[2])
    out.sort(key=lambda b: (b.t_start, -b.score))
    return out


class Lifter:
    """Lift 1-based GRCh38 positions with the blocks of `read_blocks`. Blocks are grouped by chain, because blocks of different chains may overlap and those of one chain never do."""

    def __init__(self, blocks: list[Block]):
        by_chain: dict[str, list[Block]] = {}
        for b in blocks:
            by_chain.setdefault(b.chain_id, []).append(b)
        self._chains = []
        for bl in by_chain.values():
            bl.sort(key=lambda b: b.t_start)
            self._chains.append((bl[0].score, bl[0].t_start, max(b.t_end for b in bl), [b.t_start for b in bl], bl))

    def lift(self, pos: int) -> tuple[int | None, str]:
        """(GRCh37 position or None, why not). Among the chains that cover the position the highest score wins; chains of equal score that disagree make it ambiguous."""
        t0 = pos - 1
        covering: list[Block] = []
        for _score, lo, hi, starts, bl in self._chains:
            if not lo <= t0 < hi:
                continue
            i = bisect.bisect_right(starts, t0) - 1
            if i >= 0 and bl[i].t_start <= t0 < bl[i].t_end:
                covering.append(bl[i])
        if not covering:
            return None, "unmapped"
        best = max(b.score for b in covering)
        top = [b for b in covering if b.score == best]
        if any(b.q_name != "chrY" or b.q_strand != "+" for b in top):
            return None, "other_contig_or_strand"
        mapped = {b.q_start + (t0 - b.t_start) + 1 for b in top}
        if len(mapped) != 1:
            return None, "ambiguous"
        return mapped.pop(), ""


class InverseLifter:
    """Lift 1-based GRCh37 positions to GRCh38 with the same chain read the other way (D8e): the blocks of `read_blocks(chain, target=None, query="chrY")`, found by their GRCh37 (query) range.

    The rules are `Lifter`'s, mirrored, each fail-closed: a position in no block is not mapped; where chains overlap the highest score wins and chains of equal score that disagree make it ambiguous; a block whose
    chain reverses the strand, or whose target is not GRCh38 chrY, is not used (the alleles are not complemented here, and a GRCh37 chrY site that aligns to another contig is not a chrY site on GRCh38)."""

    def __init__(self, blocks: list[Block]):
        by_chain: dict[str, list[Block]] = {}
        for b in blocks:
            by_chain.setdefault(b.chain_id, []).append(b)
        self._chains = []
        for bl in by_chain.values():
            bl.sort(key=lambda b: b.q_start)
            self._chains.append((bl[0].score, bl[0].q_start, max(b.q_end for b in bl), [b.q_start for b in bl], bl))

    def lift(self, pos: int) -> tuple[int | None, str]:
        """(GRCh38 position or None, why not)."""
        q0 = pos - 1
        covering: list[Block] = []
        for _score, lo, hi, starts, bl in self._chains:
            if not lo <= q0 < hi:
                continue
            i = bisect.bisect_right(starts, q0) - 1
            if i >= 0 and bl[i].q_start <= q0 < bl[i].q_end:
                covering.append(bl[i])
        if not covering:
            return None, "unmapped"
        best = max(b.score for b in covering)
        top = [b for b in covering if b.score == best]
        if any(b.t_name != "chrY" or b.q_strand != "+" for b in top):
            return None, "other_contig_or_strand"
        mapped = {b.t_start + (q0 - b.q_start) + 1 for b in top}
        if len(mapped) != 1:
            return None, "ambiguous"
        return mapped.pop(), ""


def read_fasta_sequence(path: Path) -> str:
    """The upper-case sequence of a single-record FASTA (`.gz` allowed)."""
    seq: list[str] = []
    with _open(path) as fh:
        for line in fh:
            if line.startswith(">"):
                if seq:
                    break
                continue
            seq.append(line.strip())
    return "".join(seq).upper()


def _file_sha(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def derive(lifter: Lifter, seq37: str, rows=None) -> tuple[list[tuple[int, int]], dict[str, int]]:
    """([(GRCh38 position, GRCh37 position)] sorted by GRCh38, the counts of what was dropped and why), for the table's positions (`y_phylogeny.position_rows`, or `rows`)."""
    rows = y_phylogeny.position_rows() if rows is None else rows
    at: dict[int, list[tuple[str, str]]] = {}
    for _hg, _marker, pos, anc, der in rows:
        at.setdefault(int(pos), []).append((anc, der))
    counts = {"positions": len(at), "unmapped": 0, "other_contig_or_strand": 0, "ambiguous": 0, "collision": 0, "neither_allele": 0, "no_base": 0, "lifted": 0}
    lifted: dict[int, int] = {}
    for pos in sorted(at):
        pos37, why = lifter.lift(pos)
        if pos37 is None:
            counts[why] += 1
            continue
        base = seq37[pos37 - 1] if 0 < pos37 <= len(seq37) else "N"
        if base not in "ACGT":
            counts["no_base"] += 1
            continue
        if not any(base in (anc, der) for anc, der in at[pos]):
            counts["neither_allele"] += 1
            continue
        lifted[pos] = pos37
    inverse: dict[int, list[int]] = {}
    for p38, p37 in lifted.items():
        inverse.setdefault(p37, []).append(p38)
    out = []
    for p38 in sorted(lifted):
        if len(inverse[lifted[p38]]) > 1:
            counts["collision"] += 1
            continue
        out.append((p38, lifted[p38]))
    counts["lifted"] = len(out)
    return out, counts


def render(pairs: list[tuple[int, int]], counts: dict[str, int], chain: Path, fasta: Path, seq37: str) -> str:
    header = [
        "# The Y table's positions on GRCh37 (D8d, 2026-11-25). Built by tools/builders/lift_y_positions.py: each GRCh38 position of data/y_phylogeny.tsv lifted through the UCSC hg38ToHg19 chain",
        "# and kept only if the hg19 base there is an allele of a marker at the position. A position that does not lift to exactly one GRCh37 position is not listed.",
        f"# Chain: {chain.name}, SHA-256 {_file_sha(chain)}. Sequence: {fasta.name}, SHA-256 of the upper-case chrY {hashlib.sha256(seq37.encode('ascii')).hexdigest()}, {len(seq37):,} bases.",
        "# " + ", ".join(f"{k} {v:,}" for k, v in counts.items()) + ".",
        "# Same state as data/y_phylogeny.tsv (core/data_licence.py, y_phylogeny): a commercial build drops it with the table.",
    ]
    return "\n".join(header + ["\t".join(HEADER_COLUMNS)] + [f"{a}\t{b}" for a, b in pairs]) + "\n"


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--chain", type=Path, required=True, help="hg38ToHg19.over.chain.gz")
    ap.add_argument("--fasta", type=Path, required=True, help="the hg19 chrY FASTA (UCSC chrY.fa.gz)")
    ap.add_argument("--out", type=Path, default=OUT)
    ap.add_argument("--check", action="store_true", help="compare with the file at --out instead of writing it; exit 1 when they differ")
    args = ap.parse_args(argv)
    seq = read_fasta_sequence(args.fasta)
    if len(seq) != GRCH37_CHRY_LENGTH:
        raise SystemExit(f"{args.fasta.name}: chrY is {len(seq):,} bases, not the GRCh37 chrY's {GRCH37_CHRY_LENGTH:,}")
    pairs, counts = derive(Lifter(read_blocks(args.chain)), seq)
    text = render(pairs, counts, args.chain, args.fasta, seq)
    if args.check:
        same = args.out.exists() and args.out.read_text(encoding="utf-8") == text
        print("up to date" if same else "differs from the chain and sequence", args.out)
        return 0 if same else 1
    args.out.write_text(text, encoding="utf-8")
    print(f"wrote {args.out}: " + ", ".join(f"{k} {v:,}" for k, v in counts.items()))
    return 0


if __name__ == "__main__":
    sys.exit(main())
