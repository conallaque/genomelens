# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Registry rows in segments whose strand is flipped between GRCh37 and GRCh38 (RC9, 2026-12-05, ledger E-799).

Layer: core. A few genome segments are assembled on opposite strands in the two builds, so a SNV there has the COMPLEMENT alleles on the plus strand of the other build: MSMB rs10993994 is A/G on GRCh38 and T/C on GRCh37. Every curated and registry row states its
alleles on the GRCh38 plus strand, and a GRCh37 callset states its genotypes on the GRCh37 plus strand, so for these rows a GRCh37 genotype letter must be complemented before it is compared with the row's alleles; otherwise a GRCh37 "TT" counts zero copies of the risk allele A
where the same person on GRCh38 ("AA") counts two. The rows come from `tools/builders/scan_inverted_segments.py` (the 21 bases around the site on GRCh37 are the reverse complement of the 21 on GRCh38) and are stored in `data/grch37_positions.json` under `inverted_segments`.

`to_grch38_orientation` is applied once, right after the callset's build is known (pipeline stage vcf), to a frame whose build is GRCh37: it complements the genotype letters of those rows and records that it did (`attrs["strand_segments_normalized"]`) so a second call changes nothing. A GRCh38
frame, or a frame whose build is unknown, is never touched.
"""
from __future__ import annotations

from typing import Any

from core import grch37_positions as G37

_COMP = str.maketrans("ACGTacgt", "TGCAtgca")
FLAG = "strand_segments_normalized"


def inverted_rsids() -> frozenset[str]:
    return frozenset((G37._doc().get("inverted_segments") or {}).keys())


def complement_genotype(gt: Any) -> Any:
    """The genotype with each base letter complemented (`TC` -> `AG`, `T/C` -> `A/G`); a no-call, an indel spelling or anything that is not letters ACGT only is returned unchanged."""
    if not isinstance(gt, str) or not gt:
        return gt
    body = gt.replace("/", "").replace("|", "")
    if not body or set(body.upper()) - set("ACGT"):
        return gt
    return gt.translate(_COMP)


def to_grch38_orientation(snps_df) -> int:
    """Complement the genotype of every inverted-segment row present in a GRCh37 frame; returns how many rows changed. Idempotent."""
    if str(snps_df.attrs.get("build") or "").lower() != "grch37" or snps_df.attrs.get(FLAG):
        return 0
    rs = list(snps_df.index.intersection(sorted(inverted_rsids())))
    n = 0
    for r in rs:
        old = snps_df.at[r, "genotype"]
        new = complement_genotype(old)
        if new != old:
            snps_df.at[r, "genotype"] = new
            n += 1
    snps_df.attrs[FLAG] = True
    return n
