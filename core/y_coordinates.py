# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""GRCh38 coordinates for Y markers that carry no rsID.

WHY THIS EXISTS. `ancestry/y_haplogroup.py` stores GRCh37 positions. Markers
WITH an rsID are rescued by the canonical GRCh38 registry; markers without one
have only their stored position, and against a GRCh38 callset that never
matches. Some clades (T1a1 and T1a1a among them) are composed entirely of
rsID-less markers, so on a whole genome the walk could stop above clades that
a GRCh37 array file resolves.

PROVENANCE, AND WHY IT IS CLEAN. Each GRCh38 position here was obtained by
lifting THIS PROJECT'S OWN GRCh37 coordinate through a public assembly mapping.
Nothing was copied from a third-party marker table. The first seven rows (the
T lineage) went through the Ensembl assembly-mapping endpoint, and the results
were then compared against an independently maintained ISOGG hg38 table and
agreed at every one of the seven positions, which is corroboration rather than
derivation -- the numbers stand on the Ensembl lift alone. THIRTEEN MORE (D8e,
2026-11-26) are the backbone markers that had no GRCh38 address at all, lifted by
`tools/builders/lift_y_backbone.py` through the UCSC hg38-to-hg19 chain read the
other way, each kept only where the GRCh38 chrY base is the marker's ancestral or
derived allele; `data/PROVENANCE.md` has the list.

The chrY offset is NOT constant between builds, which is why these are looked
up rather than computed: +131,959 for the markers near 6.6-8.0 Mb, and around
-2.11 to -2.12 Mb for those above 14 Mb, differing marker to marker.
"""

from __future__ import annotations

import csv
import functools
from dataclasses import dataclass
from pathlib import Path

TABLE = Path(__file__).resolve().parent.parent / "data" / "y_haplogroup_coordinates.tsv"


@dataclass(frozen=True)
class YCoordinate:
    marker: str
    haplogroup: str
    grch37_pos: int
    grch38_pos: int
    ancestral: str
    derived: str
    lift_source: str


@functools.lru_cache(maxsize=1)
def _by_marker() -> dict[str, YCoordinate]:
    out: dict[str, YCoordinate] = {}
    if not TABLE.exists():
        return out
    with open(TABLE, newline="") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            out[r["marker"]] = YCoordinate(
                marker=r["marker"], haplogroup=r["haplogroup"],
                grch37_pos=int(r["grch37_pos"]),
                grch38_pos=int(r["grch38_pos"]),
                ancestral=r["ancestral"].strip().upper(),
                derived=r["derived"].strip().upper(),
                lift_source=r["lift_source"])
    return out


def grch38_for(marker: str) -> int | None:
    rec = _by_marker().get(marker)
    return rec.grch38_pos if rec else None


def record(marker: str) -> YCoordinate | None:
    return _by_marker().get(marker)


def coverage() -> dict:
    recs = _by_marker()
    return {"markers": len(recs),
            "haplogroups": sorted({r.haplogroup for r in recs.values()})}


__all__ = ["YCoordinate", "grch38_for", "record", "coverage", "TABLE"]
