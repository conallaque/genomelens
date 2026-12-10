#!/usr/bin/env python3
# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Build the sidecar of chrY reference bases that differ from the Y table's own ancestral allele, for GRCh38 (D8c, 2026-11-24) or GRCh37 (D8d, 2026-11-25).

WHY THIS EXISTS. A gVCF reference block says "this sample equals the reference here". At a Y marker that is a vote only if the reference's base is known, and the base is
the marker's ANCESTRAL allele at almost every position and its DERIVED allele at the markers of the donor's own line: GRCh38's chrY is one R1b man's, so at M269 the
reference reads C where the table's ancestral allele is T. `core/y_reference.py` states the rule (the base is the ancestral allele of the first row at the position)
and reads this file for the exceptions. Nothing here guesses a base: each exception is read from the reference sequence.

SOURCE. The chrY sequence of a reference FASTA given on the command line: for GRCh38 a multi-contig FASTA with a `.fai` beside it; for GRCh37 (`--build grch37`) the single-record hg19
chrY of UCSC (`chrY.fa.gz`), at the positions `data/y_positions_grch37.tsv` lifted. The sequence's SHA-256 and length are written in the header, so a reader can tell which assembly the
sidecar was made from. The sidecar is only as good as that sequence, so the builder refuses a contig that is not 57,227,415 bases (the GRCh38 chrY) or 59,373,566 (the GRCh37 chrY).

WHAT IS LISTED. A position where the reference base is not the rule's base, with `why`:
  donor_line   the base equals the derived allele of a marker at the position (the donor's own line)
  other_strand the base equals the complement of one of that marker's alleles (the table lists it on the other strand)
  neither      the base matches no allele of any marker there (the table and the reference disagree)
  no_base      the reference is N there (a gap or a masked region): no block can speak, and the position is not offered

Run:  python3 -m tools.builders.build_y_reference_bases --fasta /path/to/GRCh38.fa [--out data/y_reference_bases.tsv] [--check]
      python3 -m tools.builders.build_y_reference_bases --build grch37 --fasta /path/to/hg19.chrY.fa.gz [--out data/y_reference_bases_grch37.tsv] [--check]
"""
from __future__ import annotations

import argparse
import hashlib
import sys
from pathlib import Path

from core import y_reference

GRCH38_CHRY_LENGTH = 57_227_415
GRCH37_CHRY_LENGTH = 59_373_566
_COMP = str.maketrans("ACGT", "TGCA")
HEADER_COLUMNS = ("grch38_pos", "ref", "why", "markers")
HEADER_COLUMNS_GRCH37 = ("grch37_pos", "ref", "why", "markers")


def read_chry(fasta: Path) -> str:
    """The upper-case chrY sequence from a FASTA with a `.fai` beside it (contig `Y` or `chrY`)."""
    fai = Path(str(fasta) + ".fai")
    index: dict[str, tuple[int, int, int, int]] = {}
    for line in fai.read_text(encoding="utf-8").splitlines():
        fields = line.split("\t")
        index[fields[0]] = (int(fields[1]), int(fields[2]), int(fields[3]), int(fields[4]))
    contig = next((c for c in ("Y", "chrY") if c in index), None)
    if contig is None:
        raise SystemExit(f"{fasta.name}: no contig Y or chrY in the index")
    length, offset, linebases, linewidth = index[contig]
    if length != GRCH38_CHRY_LENGTH:
        raise SystemExit(f"{fasta.name}: contig {contig} is {length:,} bases, not the GRCh38 chrY's {GRCH38_CHRY_LENGTH:,}")
    with open(fasta, "rb") as fh:
        fh.seek(offset)
        raw = fh.read((length // linebases + 1) * linewidth)
    return raw.replace(b"\n", b"").replace(b"\r", b"")[:length].upper().decode("ascii")


def read_sequence(fasta: Path, build: str = "grch38") -> str:
    """The chrY sequence for `build`: the indexed multi-contig FASTA for GRCh38, the single-record FASTA (`.gz` allowed) for GRCh37."""
    if build == "grch38":
        return read_chry(fasta)
    from tools.builders.lift_y_positions import read_fasta_sequence
    seq = read_fasta_sequence(fasta)
    if len(seq) != GRCH37_CHRY_LENGTH:
        raise SystemExit(f"{fasta.name}: chrY is {len(seq):,} bases, not the GRCh37 chrY's {GRCH37_CHRY_LENGTH:,}")
    return seq


def _why(ref: str, marker_rows: list[tuple[str, str, str]]) -> str:
    if ref == "N":
        return "no_base"
    if any(ref == der for _m, _anc, der in marker_rows):
        return "donor_line"
    if any(ref in (anc.translate(_COMP), der.translate(_COMP)) for _m, anc, der in marker_rows):
        return "other_strand"
    return "neither"


def derive(seq: str, build: str = "grch38") -> list[dict]:
    """The sidecar rows for a chrY sequence: every table position (in `build`) whose reference base is not the rule's base, sorted by position."""
    rows = y_reference._rows(build)
    rule = y_reference.rule_base(rows)
    pos_column = "grch37_pos" if build == "grch37" else "grch38_pos"
    at: dict[int, list[tuple[str, str, str]]] = {}
    for pos, anc, der, marker in rows:
        at.setdefault(pos, []).append((marker, anc, der))
    out = []
    for pos in sorted(rule):
        ref = seq[pos - 1]
        if ref == rule[pos]:
            continue
        names = [m for m, _a, _d in at[pos]]
        out.append({pos_column: pos, "ref": ref, "why": _why(ref, at[pos]),
                    "markers": ",".join(names[:4]) + (f",+{len(names) - 4}" if len(names) > 4 else "")})
    return out


def render(seq: str, fasta_name: str, build: str = "grch38") -> str:
    rows = derive(seq, build)
    rule = y_reference.rule_base(y_reference._rows(build))
    columns = HEADER_COLUMNS_GRCH37 if build == "grch37" else HEADER_COLUMNS
    why: dict[str, int] = {}
    for r in rows:
        why[r["why"]] = why.get(r["why"], 0) + 1
    label, stamp = ("GRCh37", "D8d, 2026-11-25") if build == "grch37" else ("GRCh38", "D8c, 2026-11-24")
    header = [
        f"# {label} chrY reference bases that differ from the Y table's ancestral allele ({stamp}). Built by tools/builders/build_y_reference_bases.py; core/y_reference.py states the rule.",
        "# The base at a table position is the ancestral allele of the first row there, except where this file lists the position. A listed 'N' means no usable base: the position is not offered.",
        f"# Reference: the chrY of {fasta_name}, {len(seq):,} bases, SHA-256 of the upper-case sequence {hashlib.sha256(seq.encode('ascii')).hexdigest()}.",
        f"# {len(rule):,} distinct positions of the table{' (the ones that lifted)' if build == 'grch37' else ''} and of the backbone's coordinates (D8e); {len(rows)} listed here (" + ", ".join(f"{k} {v}" for k, v in sorted(why.items())) + ").",
        "# Same state as data/y_phylogeny.tsv (core/data_licence.py, y_phylogeny): a commercial build drops it with the table.",
    ]
    lines = ["\t".join(columns)] + ["\t".join(str(r[c]) for c in columns) for r in rows]
    return "\n".join(header + lines) + "\n"


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--build", choices=y_reference.BUILDS, default="grch38")
    ap.add_argument("--fasta", type=Path, required=True, help="for GRCh38 a reference FASTA with a .fai beside it; for GRCh37 the single-record hg19 chrY FASTA (.gz allowed)")
    ap.add_argument("--out", type=Path, default=None, help="default: the build's sidecar in data/")
    ap.add_argument("--check", action="store_true", help="compare with the file at --out instead of writing it; exit 1 when they differ")
    args = ap.parse_args(argv)
    if args.out is None:
        args.out = y_reference.SIDECAR_GRCH37 if args.build == "grch37" else y_reference.SIDECAR
    seq = read_sequence(args.fasta, args.build)
    text = render(seq, args.fasta.name, args.build)
    if args.check:
        same = args.out.exists() and args.out.read_text(encoding="utf-8") == text
        print("up to date" if same else "differs from the sequence", args.out)
        return 0 if same else 1
    args.out.write_text(text, encoding="utf-8")
    print(f"wrote {args.out} ({len(derive(seq, args.build))} exceptions)")
    return 0


if __name__ == "__main__":
    sys.exit(main())
