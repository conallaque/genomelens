#!/usr/bin/env python3
# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Build the GRCh37 score positions whose reference base is not the one read through the variant's GRCh38 position (RC7 R-01, 2026-12-02).

WHY THIS EXISTS. With no GRCh37 FASTA installed, `risk.pgs_catalog.grch37_reference_codes` reads a GRCh37 score position's reference base
at the same variant's GRCh38 position, accepted when it is one of the variant's alleles. Measured against UCSC hg19 at every GRCh37
position of the installed scoring files, that is right at 99.76% of them; the rest are where the reference allele changed between the
assemblies (both bases are the variant's alleles, so the allele check cannot see it), or where no base was found. This sidecar lists
each such position with its hg19 base (or 0 when the hg19 base is not one of the variant's alleles, so no block may type it), and the
reader applies it after the mapping, so a block over these positions takes the GRCh37 base.

SOURCE. UCSC hg19 (`hg19.fa.gz`, decompressed, `.fai` beside it); its chr1 length is checked (249,250,621) and the archive's SHA-256 is
written in the header. Re-run after `setup.py --pgs` refreshes the scoring files: a position the sidecar does not list falls back to
the mapping.

Run:  python3 -m tools.builders.build_pgs_grch37_reference_exceptions --fasta /path/to/hg19.fa [--sha256 <of the .fa.gz>] [--check]
"""
from __future__ import annotations

import argparse
import contextlib
import gzip
import io
import sys
from pathlib import Path

OUT = Path(__file__).resolve().parents[2] / "data" / "pgs_grch37_reference_exceptions.tsv.gz"
GRCH37_CHR1 = 249_250_621


def build(fasta: Path) -> tuple[list[tuple[int, str]], int]:
    import numpy as np
    import pysam

    with contextlib.redirect_stdout(io.StringIO()):
        from risk import pgs_catalog as P
    with pysam.FastaFile(str(fasta)) as fa:
        names = {n.replace("chr", ""): n for n in fa.references}
        if fa.get_reference_length(names["1"]) != GRCH37_CHR1:
            sys.exit(f"{fasta}: chr1 is not GRCh37's {GRCH37_CHR1:,} bases; refused")
    pv = {}
    alleles: dict[int, set] = {}
    with contextlib.redirect_stdout(io.StringIO()):
        for slug, info in P.CONDITIONS.items():
            f = P.PGS_DIR / f"{info['pgs_id']}_hmPOS_GRCh37.txt.gz"
            if f.exists() and P.pgs_file_build(f) == "grch37":
                pv[slug] = P.parse_pgs_scoring_file(f)
                for v in pv[slug]:
                    if v.get("pos"):
                        alleles.setdefault(P._pack(v["chrom"], v["pos"]), set()).update({v["effect_allele"], v["other_allele"]})
        keys = np.array(sorted(set(alleles) - {-1}), dtype=np.int64)
        mapped = P._grch37_mapped_codes(pv, keys, P.REFERENCE_FASTA)
        truth = P.reference_bases(fasta, keys)
    out = []
    for i, k in enumerate(keys.tolist()):
        t = int(truth[i])
        want = t if t and P._CODE_ALLELE.get(t) in alleles[int(k)] else 0
        if want != int(mapped[i]):
            out.append((int(k), P._CODE_ALLELE.get(want, "0")))
    return out, len(keys)


def render(rows: list[tuple[int, str]], n: int, fasta: Path, sha256: str) -> bytes:
    text = (f"# GRCh37 score positions whose reference base is not the one read through the GRCh38 position "
            f"(tools/builders/build_pgs_grch37_reference_exceptions.py).\n"
            f"# Source: {fasta.name} (UCSC hg19), SHA-256 of the archive {sha256 or 'not given'}; chr1 {GRCH37_CHR1:,} checked. "
            f"{len(rows):,} of {n:,} positions; base 0 = no block may type the position.\n"
            "packed_key\tgrch37_base\n" + "".join(f"{k}\t{b}\n" for k, b in rows))
    return gzip.compress(text.encode(), mtime=0)


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--fasta", type=Path, required=True)
    ap.add_argument("--sha256", default="")
    ap.add_argument("--out", type=Path, default=OUT)
    ap.add_argument("--check", action="store_true")
    a = ap.parse_args(argv)
    rows, n = build(a.fasta)
    blob = render(rows, n, a.fasta, a.sha256)
    if a.check:
        same = a.out.exists() and a.out.read_bytes() == blob
        print("current" if same else f"stale: {a.out}")
        return 0 if same else 1
    a.out.write_bytes(blob)
    print(f"wrote {a.out}: {len(rows):,} of {n:,} positions")
    return 0


if __name__ == "__main__":
    sys.exit(main())
