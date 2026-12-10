#!/usr/bin/env python3
# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Give the Y backbone's markers a GRCh38 coordinate, so a GRCh38 file can read them (D8e, 2026-11-26).

WHY THIS EXISTS. The caller (`ancestry/y_haplogroup.py`) reads a marker in the file's own build. On GRCh38 it finds a marker's position by its rsID (the canonical registry), by its name in `data/y_haplogroup_coordinates.tsv`, or by its name in
the published table. Thirteen of the hand-written backbone's 74 markers have none of the three (M5576 and M5577 at CT, M3690 at CF, M2313 and CTS11667 at NO, M1530 at O, M232 at N, P326, PF5525 and PF5531 at LT, M3242 at G, M155 and M156 at E), so
a GRCh38 file could not read the backbone levels they define: on 18 public men the D8c path stopped at CT, IJ or K2 for six of them where the lifted GRCh37 path reached the clade below (`docs/evidence/Y-GRCH37-LIFT.md`, ledger E-257).

THE SOURCE is the one D8d lifted the table with, read the other way: the UCSC `hg38ToHg19` chain, whose blocks say which GRCh37 chrY position each GRCh38 chrY position is. The marker's GRCh37 coordinate is this project's own (the backbone literal);
nothing is copied from a third-party marker table.

THE RULES, each fail-closed (a marker that cannot be placed is left without a coordinate and reported, never guessed):
  * the GRCh37 position must lie in a block of a chain whose target is GRCh38 chrY on the forward strand; where chains overlap the highest score wins (`lift_y_positions.InverseLifter`);
  * the GRCh38 chrY base at the lifted position must be the marker's ancestral or its derived allele: the markers are written on the forward strand in both builds, so a base that is neither means the lift or the marker is wrong there.

The seven rows that already carry both coordinates (lifted through Ensembl's assembly-mapping endpoint, 2026-09-12) are kept as they are; this builder writes the rows it makes after them, and reproduces them (`--check`).

Run:  python3 -m tools.builders.lift_y_backbone --chain hg38ToHg19.over.chain.gz --fasta GRCh38.fa [--out data/y_haplogroup_coordinates.tsv] [--check]
"""
from __future__ import annotations

import argparse
import sys
from dataclasses import dataclass
from pathlib import Path

from tools.builders.lift_y_positions import InverseLifter, read_blocks

OUT = Path(__file__).resolve().parent.parent.parent / "data" / "y_haplogroup_coordinates.tsv"
COLUMNS = ("marker", "haplogroup", "grch37_pos", "grch38_pos", "ancestral", "derived", "lift_source", "verified_against", "retrieved")
LIFT_SOURCE = "UCSC hg38ToHg19 chain read GRCh37 to GRCh38 (tools/builders/lift_y_backbone.py)"
VERIFIED = "the GRCh38 chrY base at the position is the ancestral or the derived allele"
RETRIEVED = "2026-11-26"           # when the rows were derived; a constant, so `--check` does not depend on the day it runs


@dataclass(frozen=True)
class Marker:
    haplogroup: str
    name: str
    rsid: str
    pos37: int
    ancestral: str
    derived: str


def backbone_markers() -> list[Marker]:
    """Every marker of the hand-written backbone (before the graft), with the node it defines."""
    from ancestry import y_haplogroup as Y
    out = []
    for node in Y._iter_nodes(Y._BACKBONE):
        for name, rsid, pos, anc, der in node.get("markers", []):
            out.append(Marker(node["haplogroup"], name, rsid or "", int(pos), anc.upper(), der.upper()))
    return sorted(out, key=lambda m: (m.haplogroup, m.name))


def has_grch38_address(m: Marker, known: set[str]) -> bool:
    """Whether the Y caller can find this marker on GRCh38: it mirrors the three places `_lookup` looks (the registry's coordinate for its rsID, `known` (the coordinates file's markers), the published table's position by name)."""
    from core import y_phylogeny
    from core.rsid_coordinates import lookup
    return bool((m.rsid and lookup(m.rsid)) or m.name in known or m.name in y_phylogeny.grch38_positions())


def split_existing(path: Path) -> tuple[list[str], set[str]]:
    """(the file's lines that this builder does not write, the markers on them), header first."""
    kept, names = [], set()
    for i, line in enumerate(path.read_text(encoding="utf-8").splitlines()):
        cells = line.split("\t")
        if i == 0 or (len(cells) > 6 and not cells[6].startswith(LIFT_SOURCE)):
            kept.append(line)
            if i:
                names.add(cells[0])
    return kept, names


def derive(lifter: InverseLifter, base_at, markers: list[Marker], known: set[str]) -> tuple[list[tuple], dict[str, str]]:
    """([row of COLUMNS], {marker: why it was left without a coordinate}) for the markers that have no GRCh38 address. `base_at(pos38)` is the GRCh38 chrY base."""
    rows: list[tuple] = []
    dropped: dict[str, str] = {}
    for m in markers:
        if has_grch38_address(m, known):
            continue
        pos38, why = lifter.lift(m.pos37)
        if pos38 is None:
            dropped[m.name] = why
            continue
        base = base_at(pos38)
        if base not in (m.ancestral, m.derived):
            dropped[m.name] = f"the GRCh38 base {base or '?'} is neither {m.ancestral} nor {m.derived}"
            continue
        rows.append((m.name, m.haplogroup, m.pos37, pos38, m.ancestral, m.derived, LIFT_SOURCE, VERIFIED, RETRIEVED))
    return rows, dropped


def render(kept: list[str], rows: list[tuple]) -> str:
    return "\n".join(kept + ["\t".join(str(c) for c in r) for r in rows]) + "\n"


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--chain", type=Path, required=True, help="hg38ToHg19.over.chain.gz")
    ap.add_argument("--fasta", type=Path, required=True, help="the GRCh38 reference FASTA with a .fai beside it")
    ap.add_argument("--out", type=Path, default=OUT)
    ap.add_argument("--check", action="store_true", help="compare with the file at --out instead of writing it; exit 1 when they differ")
    args = ap.parse_args(argv)
    import pysam
    fa = pysam.FastaFile(str(args.fasta))
    contig = next((c for c in ("chrY", "Y") if c in fa.references), None)
    if contig is None:
        raise SystemExit(f"{args.fasta.name}: no chrY or Y contig")

    def base_at(pos: int) -> str:
        return fa.fetch(contig, pos - 1, pos).upper()

    kept, known = split_existing(args.out)
    rows, dropped = derive(InverseLifter(read_blocks(args.chain, target=None, query="chrY")), base_at, backbone_markers(), known)
    text = render(kept, rows)
    for name, why in sorted(dropped.items()):
        print(f"left without a GRCh38 coordinate: {name}: {why}")
    if args.check:
        same = args.out.exists() and args.out.read_text(encoding="utf-8") == text
        print("up to date" if same else "differs from the chain and sequence", args.out)
        return 0 if same else 1
    args.out.write_text(text, encoding="utf-8")
    print(f"wrote {args.out}: {len(rows)} rows made by this builder, {len(kept) - 1} kept, {len(dropped)} left without a coordinate")
    return 0


if __name__ == "__main__":
    sys.exit(main())
