# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The canonical rsID → GRCh38 coordinate registry. Loaded once, offline.

WHY. A reference block is addressed BY POSITION. Measured before this
existed: 497 rsIDs requested by production modules, 138 with a GRCh38
coordinate anywhere in the repository. The other 359 — including all 50
Y-DNA backbone markers — could not be resolved homozygous-reference at all,
however good the resolver was, because there was no position to look up.

`ancestry/y_haplogroup.py` did carry positions, on GRCh37, with no liftover.
dbSNP confirms rs2032595 at Y:14813991 (GRCh37) and Y:12702062 (GRCh38): the
module's stored number is the GRCh37 one, so every position lookup against a
GRCh38 callset missed.

OFFLINE AT RUN TIME. This module reads a committed TSV and performs no
network access. The TSV is built by `tools/build_rsid_coordinates.py` during
development, which queries dbSNP with public rsIDs and nothing else.

NO COORDINATE IS EVER DERIVED. A gene location, a nearby variant or a
plausible-looking offset are all refused. An rsID without a validated
placement returns `None`, which is a usable answer; a fabricated coordinate
is not.
"""
from __future__ import annotations

import csv
import functools
import json
import pathlib
from dataclasses import dataclass

ROOT = pathlib.Path(__file__).resolve().parent.parent
REGISTRY_PATH = ROOT / "data" / "rsid_grch38_coordinates.tsv"
CURATED_PATH = ROOT / "data" / "snp_database.json"


@dataclass(frozen=True)
class Coordinate:
    """One validated GRCh38 placement, with where it came from."""

    rsid: str
    canonical_rsid: str
    chrom: str
    pos: int
    ref: str
    alt: str
    source: str
    source_accession: str
    transform: str
    original_chrom: str = ""
    original_pos: str = ""
    original_build: str = ""
    notes: str = ""

    @property
    def is_merge(self) -> bool:
        return self.canonical_rsid != self.rsid

    @property
    def alt_alleles(self) -> tuple[str, ...]:
        return tuple(a for a in str(self.alt or "").split(",") if a)

    @property
    def multiallelic(self) -> bool:
        return len(self.alt_alleles) > 1

    def as_dict(self) -> dict:
        return {"rsid": self.rsid, "canonical_rsid": self.canonical_rsid,
                "chrom": self.chrom, "pos_grch38": self.pos,
                "ref": self.ref, "alt": self.alt,
                "multiallelic": self.multiallelic,
                "source": self.source,
                "source_accession": self.source_accession,
                "transform": self.transform,
                "original": (f"{self.original_chrom}:{self.original_pos} "
                             f"({self.original_build})"
                             if self.original_pos else ""),
                "notes": self.notes}


@functools.lru_cache(maxsize=1)
def _load() -> tuple[dict[str, Coordinate], dict[str, str]]:
    """(validated coordinates, unresolved rsid -> reason). Cached."""
    coords: dict[str, Coordinate] = {}
    unresolved: dict[str, str] = {}
    if not REGISTRY_PATH.exists():
        return coords, unresolved
    with REGISTRY_PATH.open(encoding="utf-8") as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            rs = (row.get("rsid") or "").strip()
            if not rs:
                continue
            if (row.get("validation_status") or "") != "validated":
                unresolved[rs] = row.get("notes") or "not validated"
                continue
            try:
                pos = int(row["pos_grch38"])
            except (KeyError, TypeError, ValueError):
                unresolved[rs] = "unparseable position"
                continue
            coords[rs] = Coordinate(
                rsid=rs,
                canonical_rsid=(row.get("canonical_rsid") or rs).strip(),
                chrom=(row.get("chrom") or "").strip(), pos=pos,
                ref=(row.get("ref") or "").strip(),
                alt=(row.get("alt") or "").strip(),
                source=(row.get("source") or "").strip(),
                source_accession=(row.get("source_accession") or "").strip(),
                transform=(row.get("transform") or "").strip(),
                original_chrom=(row.get("original_chrom") or "").strip(),
                original_pos=(row.get("original_pos") or "").strip(),
                original_build=(row.get("original_build") or "").strip(),
                notes=(row.get("notes") or "").strip())
    return coords, unresolved


def lookup(rsid: str) -> Coordinate | None:
    """The validated GRCh38 placement, or None. Never a guess."""
    return _load()[0].get(str(rsid).strip())


@functools.lru_cache(maxsize=1)
def _curated_rsids() -> frozenset[str]:
    """The rsIDs of the curated database (`data/snp_database.json` keys; nothing else is read)."""
    try:
        return frozenset(json.loads(CURATED_PATH.read_text(encoding="utf-8")))
    except (OSError, ValueError):
        return frozenset()


def canonical_first() -> list[tuple[str, Coordinate]]:
    """Every validated (rsid, Coordinate): curated rsIDs first, then current rsIDs before dbSNP merge aliases.

    Two rows can share a position when one rsID was merged into another. A consumer that keys by position with
    `setdefault` keeps whichever row comes first, so the order decides which name a call at that position gets:

    - Curated before not curated. dbSNP merged rs121912747 (SLC4A1, a curated hereditary-spherocytosis row) into
      rs121912745, which no curated row uses. Named rs121912745, a GRCh37 carrier's call matched nothing and the row
      was silently missing; on GRCh38 the carrier table named it rs121912747 and it was found (2026-11-13).
    - Among curated (or among uncurated) rows, current before alias. rs4714 was merged into rs699 (AGT); in file order
      the alias came first, so an AG call at AGT was named rs4714 and rs699 read as absent (GIAB HG002, 2026-11-10).

    Order is otherwise the file's (a stable sort).
    """
    curated = _curated_rsids()
    return sorted(_load()[0].items(), key=lambda kv: (kv[0] not in curated, kv[1].is_merge))


@functools.lru_cache(maxsize=1)
def _by_position() -> dict[tuple[str, int], Coordinate]:
    """(chrom, pos) -> Coordinate, for callers whose authoritative identifier
    is a coordinate rather than an rsID. mtDNA is the motivating case: its
    marker tables are keyed by rCRS position, and their rsIDs cannot be
    trusted to agree with it."""
    out: dict[tuple[str, int], Coordinate] = {}
    for _rs, coord in canonical_first():
        try:
            key = (str(coord.chrom).strip().upper(), int(coord.pos))
        except (TypeError, ValueError):
            continue
        out.setdefault(key, coord)
    return out


def lookup_position(chrom: str, pos: int) -> Coordinate | None:
    """The registry record at a coordinate, or None."""
    try:
        return _by_position().get((str(chrom).strip().upper(), int(pos)))
    except (TypeError, ValueError):
        return None


def unresolved_reason(rsid: str) -> str | None:
    """Why an rsID has no coordinate, when it has none."""
    return _load()[1].get(str(rsid).strip())


def registry_size() -> int:
    return len(_load()[0])


def coverage() -> dict:
    """What the registry holds. Raises if empty rather than reporting a
    clean zero: an empty registry would make every downstream coverage
    figure vacuously complete."""
    coords, unres = _load()
    if not coords and not unres:
        raise RuntimeError(
            f"{REGISTRY_PATH} is missing or empty; rebuild it with "
            f"`python3 -m tools.build_rsid_coordinates`. Returning an empty "
            f"registry silently would make every panel report zero "
            f"coverage as though that were a measurement.")
    merges = {c.rsid: c.canonical_rsid for c in coords.values() if c.is_merge}
    return {"validated": len(coords), "unresolved": len(unres),
            "merged": len(merges), "merges": merges,
            "multiallelic": sum(1 for c in coords.values()
                                if c.multiallelic),
            "path": str(REGISTRY_PATH.relative_to(ROOT))}
