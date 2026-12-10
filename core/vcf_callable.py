# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Small readers the VCF intake (core.genome_input) uses for RC7 G2 (2026-12-02): callable bases from reference blocks (Q-03) and the
GRCh37 reference-base sidecar that lets a GRCh37 block type a coordinate-registry row (P-06).

Layer: L1. Kept apart from core.genome_input only for size.
"""
from __future__ import annotations

from pathlib import Path

_GRCH37_REF_FILE = Path(__file__).resolve().parent.parent / "data" / "rsid_grch37_reference_bases.tsv"
_grch37_ref_cache: dict[str, bool] | None = None


def _grch37_ref_agrees() -> dict[str, bool]:
    """{rsid: True} for the GRCh37 registry rows whose hg19 base is the registry's REF; {} when the sidecar is absent."""
    global _grch37_ref_cache
    if _grch37_ref_cache is None:
        out: dict[str, bool] = {}
        try:
            for line in _GRCH37_REF_FILE.read_text().splitlines():
                f = line.split("\t")
                if line.startswith("#") or len(f) < 6 or f[0] == "rsid":
                    continue
                if f[5] == "yes":
                    out[f[0]] = True
        except OSError:
            out = {}
        _grch37_ref_cache = out
    return _grch37_ref_cache


def _count_block(profile: dict, cols: list[str], chrom: str, pos: int, info_end: int, min_dp: int) -> None:
    """CALLABLE BASES FROM THE BLOCKS THEMSELVES (RC7 Q-03, 2026-12-02). A block is a stretch the caller read as reference; at the
    depth floor every other block reader uses (DEFAULT_MIN_BLOCK_DEPTH, MIN_DP when stated) its bases count as read, under it as
    thin. The QC card's "callability" was the share of RECORDS with a call, 100% for any VCF, printed beside large unread
    stretches."""
    span = (info_end - pos + 1) if info_end >= pos else 1
    from core.genome_input import _block_depth
    bd = _block_depth(cols)
    if _block_gt(cols) and bd is not None and bd >= min_dp:
        profile["block_bases_read"] = profile.get("block_bases_read", 0) + span
    else:
        profile["block_bases_thin"] = profile.get("block_bases_thin", 0) + span


def _count_record(profile: dict, cols: list[str], ref: str) -> None:
    """A called record's bases are read (RC7 Q-03)."""
    if _block_gt(cols):
        profile["called_record_bases"] = profile.get("called_record_bases", 0) + max(1, len(ref))


def _block_gt(cols: list[str]) -> bool:
    """Whether the record's sample has a called genotype (no '.' allele)."""
    if len(cols) < 10:
        return False
    gt = cols[9].split(":", 1)[0].replace("|", "/")
    return bool(gt) and "." not in gt.split("/")
