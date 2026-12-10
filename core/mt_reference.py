# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The rCRS reference base at a mitochondrial position, and what it means.

A gVCF reference block over an mtDNA position says "this sample matches the
reference here". Turning that into a phylogenetic vote needs two facts that
live nowhere in the callset:

  1. which base the reference carries at that position, and
  2. whether that base is the marker's ANCESTRAL or DERIVED state.

The second is not a formality. The revised Cambridge Reference Sequence is
itself a haplogroup-H mitochondrion, and H sits deep inside R, so at many
branch points the rCRS carries the DERIVED allele. Five of the eleven
validated positions in this registry are in exactly that state. Assuming
"reference means ancestral" would mark every block-resolved marker ancestral
and collapse a sparse mitochondrial call toward H -- the single failure this
module exists to prevent.

The registry is built by `tools/build_mt_reference.py` from NC_012920.1 and
carries its own provenance. Nothing here reaches the network, and no base is
ever inferred: a position absent from the registry resolves to None, which
callers must treat as unresolved rather than as a quiet reference call.
"""
from __future__ import annotations

import csv
import functools
import pathlib
from dataclasses import dataclass

_REGISTRY = pathlib.Path(__file__).resolve().parents[1] / "data" / "mt_rcrs_reference.tsv"

#: The sample carries the marker's derived state.
DERIVED = "derived"
#: The sample carries the marker's ancestral state.
ANCESTRAL = "ancestral"
#: The reference base matches neither declared allele. No vote may be cast.
UNORIENTED = "unoriented"


@dataclass(frozen=True)
class MTReference:
    """One validated rCRS position."""

    pos: int
    ref_base: str
    accession: str
    used_by: str
    declared_ancestral: str
    declared_derived: str
    rcrs_carries: str
    validation_status: str
    notes: str = ""

    @property
    def is_validated(self) -> bool:
        return self.validation_status == "validated"


@functools.lru_cache(maxsize=1)
def _load() -> dict[int, MTReference]:
    out: dict[int, MTReference] = {}
    if not _REGISTRY.exists():
        return out
    with open(_REGISTRY, newline="") as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            try:
                pos = int(row["pos"])
            except (TypeError, ValueError, KeyError):
                continue
            out[pos] = MTReference(
                pos=pos, ref_base=(row.get("ref_base") or "").upper(),
                accession=row.get("accession", ""), used_by=row.get("used_by", ""),
                declared_ancestral=(row.get("declared_ancestral") or "").upper(),
                declared_derived=(row.get("declared_derived") or "").upper(),
                rcrs_carries=row.get("rcrs_carries", ""),
                validation_status=row.get("validation_status", ""),
                notes=row.get("notes", ""))
    return out


def lookup(pos: int) -> MTReference | None:
    """The registry record at an rCRS position, validated or not."""
    try:
        return _load().get(int(pos))
    except (TypeError, ValueError):
        return None


def reference_base(pos: int) -> str | None:
    """The rCRS base, or None when the position is absent or unvalidated."""
    rec = lookup(pos)
    if rec is None or not rec.is_validated or len(rec.ref_base) != 1:
        return None
    return rec.ref_base


def orient(pos: int, derived: str, ancestral: str) -> tuple[str, str | None]:
    """What a hom-reference block at `pos` means for this marker.

    Returns (state, base). `state` is DERIVED, ANCESTRAL or UNORIENTED, and
    `base` is the rCRS allele the sample therefore carries -- None whenever
    no vote may be cast.

    UNORIENTED covers three genuinely different refusals, all of which must
    stay refusals: the position is not in the registry, the registry row
    failed validation, or the reference carries a base that is neither
    declared allele. The last one means the marker definition and the
    reference disagree, and four markers in this panel are in that state --
    `A4216G` at a position where the rCRS carries T, for instance. Voting
    from a marker whose alleles the reference contradicts would be a
    confident call built on a contradiction.
    """
    base = reference_base(pos)
    if base is None:
        return UNORIENTED, None
    der = (derived or "").upper()
    anc = (ancestral or "").upper()
    if base == der:
        return DERIVED, base
    if base == anc:
        return ANCESTRAL, base
    return UNORIENTED, None


def coverage() -> dict:
    """Registry summary, for the reachability table and QC surfaces."""
    records = _load()
    if not records:
        raise RuntimeError(
            f"mtDNA reference registry is empty or missing at {_REGISTRY}. "
            f"Rebuild it with tools/build_mt_reference.py.")
    validated = [r for r in records.values() if r.is_validated]
    return {
        "positions": len(records),
        "validated": len(validated),
        "unvalidated": len(records) - len(validated),
        "rcrs_carries_derived": sum(1 for r in validated if r.rcrs_carries == DERIVED),
        "rcrs_carries_ancestral": sum(1 for r in validated if r.rcrs_carries == ANCESTRAL),
        "accession": next(iter(records.values())).accession if records else "",
    }
