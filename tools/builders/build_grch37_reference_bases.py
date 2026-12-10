#!/usr/bin/env python3
# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Build the GRCh37 reference base at every GRCh37 coordinate-registry substitution, so a GRCh37 gVCF's reference blocks can type them
(RC7 P-06, 2026-12-02).

WHY THIS EXISTS. `data/rsid_grch38_coordinates.tsv` gives each registry rsID dbSNP's GRCh37 placement (`original_pos`), but its REF is
GRCh38's. A reference block types a position as "homozygous for the reference base", so with no GRCh37 base the intake keeps these rows
match-only (`core.genome_input._CoordRecord37`): on a GRCh37 gVCF every one of them inside a block went unread, the drug-database
markers among them (RC7 P-06: "drug-database matches miss markers a WGS should type"). This sidecar gives each row its GRCh37 base,
read from the sequence. The intake offers a row to block inference only where that base IS the registry's REF (the two assemblies
agree there); where they disagree the row stays match-only and the sidecar says so.

SOURCE. A GRCh37 FASTA with a `.fai` beside it, given on the command line (UCSC hg19, `hg19.fa.gz`, decompressed). Its SHA-256 and chr1
length are written in the header; a FASTA whose chr1 is not 249,250,621 bases (GRCh37) is refused. Mitochondrial rows are left out:
hg19's chrM is the older NC_001807 sequence, not the rCRS GRCh37 uses, so its positions do not line up (and the intake places MT on
both builds from its own table).

Run:  python3 -m tools.builders.build_grch37_reference_bases --fasta /path/to/hg19.fa [--sha256 <of the .fa.gz>] [--out data/...] [--check]
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path

GRCH37_CHR1 = 249_250_621
OUT = Path(__file__).resolve().parents[2] / "data" / "rsid_grch37_reference_bases.tsv"
COLUMNS = ("rsid", "chrom", "grch37_pos", "grch37_base", "registry_ref", "agrees")


def rows(fasta: Path) -> list[tuple]:
    import pysam

    from core.rsid_coordinates import canonical_first
    with pysam.FastaFile(str(fasta)) as fa:
        names = {n.replace("chr", ""): n for n in fa.references}
        if fa.get_reference_length(names["1"]) != GRCH37_CHR1:
            sys.exit(f"{fasta}: chr1 is {fa.get_reference_length(names['1']):,} bases, not GRCh37's {GRCH37_CHR1:,}; refused")
        out = []
        for rs, c in canonical_first():
            if c.original_build != "GRCh37" or not c.original_chrom or not c.original_pos:
                continue
            ref = str(c.ref or "").strip().upper()
            if len(ref) != 1:
                continue                                  # only single-base REF rows can be typed by a block
            chrom = str(c.original_chrom).replace("chr", "")
            if chrom in ("MT", "M"):
                continue                                  # hg19's chrM is not the rCRS GRCh37 uses: its positions do not line up
            name = names.get(chrom)
            if name is None:
                continue
            base = fa.fetch(name, int(c.original_pos) - 1, int(c.original_pos)).upper()
            out.append((rs, chrom, int(c.original_pos), base, ref, "yes" if base == ref else "no"))
    return sorted(out, key=lambda r: (r[1].zfill(3), r[2], r[0]))


def render(rs: list[tuple], fasta: Path, sha256: str) -> str:
    n_yes = sum(1 for r in rs if r[5] == "yes")
    head = ("# GRCh37 reference base at each GRCh37 coordinate-registry substitution (tools/builders/build_grch37_reference_bases.py).\n"
            f"# Source: {fasta.name} (UCSC hg19), SHA-256 of the downloaded archive {sha256 or 'not given'}; chr1 {GRCH37_CHR1:,} bases checked.\n"
            f"# {len(rs)} rows; {n_yes} agree with the registry's REF (offered to reference-block inference), {len(rs) - n_yes} do not "
            "(kept match-only).\n")
    return head + "\t".join(COLUMNS) + "\n" + "".join("\t".join(map(str, r)) + "\n" for r in rs)


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--fasta", type=Path, required=True)
    ap.add_argument("--sha256", default="")
    ap.add_argument("--out", type=Path, default=OUT)
    ap.add_argument("--check", action="store_true", help="exit 1 if the file on disk differs")
    a = ap.parse_args(argv)
    text = render(rows(a.fasta), a.fasta, a.sha256)
    if a.check:
        same = a.out.exists() and a.out.read_text() == text
        print("current" if same else f"stale: {a.out}")
        return 0 if same else 1
    a.out.write_text(text)
    print(f"wrote {a.out} ({text.count(chr(10)) - 4} rows)")
    return 0


if __name__ == "__main__":
    sys.exit(main())
