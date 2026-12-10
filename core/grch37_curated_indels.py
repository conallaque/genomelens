# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The curated tier-1 indels on a GRCh37 callset (RC9, 2026-12-06, ledger E-947).

Layer: core. `core/genome_input.py` back-fills a tier-1 row for every curated registry position the callset speaks to. The 12 curated indels were rows on GRCh38 and absent on GRCh37 (the coordinate-registry placements were match-only there and the reference-aware
indel index was GRCh38-only). Each indel now has a GRCh37 position in the VCF's own spelling (`core.grch37_positions.curated_indels`, REF checked against hs37d5): a block-eligible record at that position, an entry in the registry indel index (normalized against the hs37d5 sequence), a reference-block rule that
types a row hom-reference only when blocks cover EVERY base of its REF, and a marker row, listed as not read on GRCh37, for an indel that did not lift. The functions below are those pieces; `genome_input` calls them."""
from __future__ import annotations

from collections.abc import Iterator
from functools import cache
from typing import Any


@cache
def lifted_indel_rsids() -> frozenset:
    """The rsIDs of the curated tier-1 indels that lifted to GRCh37."""
    from core import grch37_positions as G37
    return frozenset(G37.curated_indels())


class LiftedIndel37:
    """A curated tier-1 indel at its lifted GRCh37 position, in the VCF's own spelling. A reference block types it only when the block (or contiguous blocks) cover EVERY base of its REF, because the event lies on those bases."""

    __slots__ = ("alt", "gene", "ref", "rsid", "vclass")

    def __init__(self, rsid: str, ref: str, alt: str):
        self.rsid, self.gene, self.ref, self.alt, self.vclass = rsid, "", ref, alt, "indel"


def lifted_indel_records() -> dict[tuple[str, int], LiftedIndel37]:
    """{(chrom, GRCh37 position): record} of the curated tier-1 indels that lifted. Block-eligible: the lift kept an indel only where the event's reference sequence is the same on both assemblies."""
    from core import grch37_positions as G37
    from core.genome_input import _norm_chrom
    return {(_norm_chrom(c), int(p)): LiftedIndel37(rs, ref, alt) for rs, (c, p, ref, alt) in G37.curated_indels().items()}


def carrier_indel_positions(carrier_map: dict) -> set:
    """The lifted positions of the carrier-panel indels: a block over one is not read as "no indel" unless the caller is known to reassemble (the GRCh38 rule, same panel)."""
    panel = {getattr(rr, "rsid", None) for rr in carrier_map.values() if len(str(getattr(rr, "ref", "") or "")) != len(str(getattr(rr, "alt", "") or ""))}
    return {k for k, v in lifted_indel_records().items() if v.rsid in panel}


def is_block_start_of_lifted_indel(rec: Any, alt: str, profile: dict) -> bool:
    """A reference block that starts exactly on a lifted indel's anchor, or on dbSNP's own placement of that indel, must not be read as the indel's own record (it would write an unreadable marker over a row the block rule may still type)."""
    return rec is not None and alt in (".", "", "<*>", "<NON_REF>") and (isinstance(rec, LiftedIndel37) or (str(profile.get("build")).lower() == "grch37" and rec.rsid in lifted_indel_rsids()))


def index_entries_grch37() -> Iterator[tuple[Any, str, int, str, list[str]]]:
    """(record, chrom, position, REF, [ALT]) of every lifted curated indel, for the registry indel index: the normalization runs against the hs37d5 sequence at the GRCh37 position, and the registry's GRCh38 spelling is never applied to GRCh37 coordinates."""
    from core import grch37_positions as G37
    from core.genome_input import _CoordOnly, _norm_chrom
    for rs, (chrom, pos, ref, alt) in G37.curated_indels().items():
        yield _CoordOnly(rs, "", ref, alt, "indel"), _norm_chrom(chrom), int(pos), ref.strip().upper(), [alt.strip().upper()]


def defer_lifted_indel(profile: dict, rec, p: int, chrom: str, end: int, depth: int | None) -> None:
    """A reference block covers the first base of a lifted curated indel but stops inside its REF: keep it pending until contiguous blocks reach the last base."""
    profile.setdefault("_pending_lifted_indels", {})[rec.rsid] = {"chrom": chrom, "pos": p, "end": end, "need": p + len(rec.ref) - 1, "depth": depth}


def advance_lifted_indels(profile: dict, new_rows: dict, chrom: str, pos: int, info_end: int, cols: list[str], resolve_kw: dict) -> None:
    """One record of the pass, seen by every pending lifted indel: a contiguous reference block extends it and, once the blocks reach the last base of its REF, the whole span is resolved as one block at the lowest depth seen; a record that starts
    past the pending end, or a variant record inside the event's bases, drops it (nothing is said of the event: an explicit record there is read by the matchers, an absent one stays unread)."""
    from core.genome_input import _block_depth, _resolve_reference_block
    pend = profile.get("_pending_lifted_indels") or {}
    is_block = bool(info_end)
    for rs, st in list(pend.items()):
        if chrom != st["chrom"] or pos > st["end"] + 1 or (not is_block and pos <= st["need"]):
            del pend[rs]
            continue
        if not is_block:
            continue
        bd = _block_depth(cols)
        st["end"] = max(st["end"], info_end)
        st["depth"] = None if (bd is None or st["depth"] is None) else min(st["depth"], bd)
        if st["end"] >= st["need"]:
            del pend[rs]
            merged = ["", str(st["pos"]), ".", "N", "<*>", ".", ".", f"END={st['need']}", "GT:MIN_DP", f"0/0:{st['depth']}" if st["depth"] is not None else "0/0"]
            _resolve_reference_block(merged, chrom, st["pos"], st["need"], profile, new_rows, **resolve_kw)


def mark_indels_not_read(have_rsids: set, new_rows: dict, profile: dict) -> None:
    """A curated tier-1 indel that did not lift to GRCh37 is still a row, an unreadable-record marker, and is listed under `indel_not_read_on_grch37` with its reason.

    The table said nothing at all about these on a GRCh37 callset, so a person without the variant was never told it had not been looked for. The marker is in-band for the reason `genome_input._write_backfill_row` gives: a row at the rsID stops a callable-region
    mask reading the locus as reference. Its source says "wgs_unreconciled" (nothing was read), and the profile carries the reason in words."""
    from core import grch37_positions as G37
    from core.rsid_coordinates import lookup as _lookup_coord
    for item in G37.curated_indels_unmapped():
        rs = str(item.get("rsid") or "")
        if not rs or rs in have_rsids or rs in new_rows:
            continue
        c = _lookup_coord(rs)
        new_rows[rs] = {"chrom": getattr(c, "chrom", "") if c else "", "pos": getattr(c, "original_pos", 0) if c else 0, "genotype": None, "source": "wgs_unreconciled"}
        profile.setdefault("indel_not_read_on_grch37", []).append({"rsid": rs, "why": f"not read on GRCh37: {item.get('why') or 'the indel has no GRCh37 position that keeps its reference sequence'}"})
        profile["unreconciled_records"] = profile.get("unreconciled_records", 0) + 1
