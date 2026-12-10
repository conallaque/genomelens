# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Validated mtDNA haplogroup markers, loaded from a provenance-tracked table.

WHY THIS MODULE EXISTS. The marker definitions used to live as literals inside
`ancestry/mt_haplogroup.py`, and four of them declared allele pairs that do not
occur at their stated position in the rCRS:

    declared A4216G   rCRS carries T    (real marker T4216C)
    declared C4580T   rCRS carries G    (real marker G4580A)
    declared A10400G  rCRS carries C    (real marker C10400T)
    declared T9055A   rCRS carries G

A marker whose ancestral allele is not the reference base cannot match any real
genome, so those branches were silently unreachable. Worse, `A11251G` was
assigned to haplogroup T when PhyloTree defines it for **JT**, and the module
carried no T-defining marker at all -- so a genuine haplogroup-T mitochondrion
could never be called T.

THE RULE THIS ENFORCES. Every marker is checked against the rCRS sequence
fetched from NCBI (`core/mt_reference`). A marker whose declared reference base
disagrees with the sequence is REFUSED -- excluded from voting, with a named
reason -- rather than used and quietly failing to match.

rCRS IS A HAPLOGROUP-H MITOCHONDRION. For H, HV, R and several others the
haplogroup-DEFINING state IS the reference base. `derived` here therefore means
"the state that defines this haplogroup", never "the non-reference allele".
"""

from __future__ import annotations

import csv
import functools
from dataclasses import dataclass
from pathlib import Path

TABLE = Path(__file__).resolve().parent.parent / "data" / "mt_haplogroup_markers.tsv"

USABLE = "usable"
REFUSED_REF_MISMATCH = "refused_reference_mismatch"
REFUSED_UNVERIFIED = "refused_reference_unverified"
REFUSED_OFF_LINEAGE = "refused_rcrs_lineage_violation"

#: The rCRS (NC_012920.1) is a haplogroup H2a2a1 mitochondrion. Its own
#: maternal lineage is therefore fixed, and that gives a free correctness
#: check on every marker in the table:
#:
#:   the rCRS MUST carry the defining state for haplogroups on its lineage,
#:   and MUST NOT carry it for any haplogroup off it.
#:
#: A marker that puts the reference sequence inside a haplogroup it does not
#: belong to is misoriented or mislocated, and every reference-matching genome
#: would vote for that branch. This caught T4529A, whose declared
#: haplogroup-I state is the rCRS base at 4529 -- so every rCRS-matching
#: sample voted for haplogroup I and contradicted R.
RCRS_LINEAGE = frozenset({"mt-MRCA", "L", "L3", "N", "R", "R0", "HV", "H"})


def rcrs_lineage_violation(defines: str, derived: str,
                           rcrs_base: str | None) -> str:
    """Reason string if this marker misplaces the rCRS, else ""."""
    if rcrs_base is None:
        return ""
    carries = (derived == rcrs_base)
    on_lineage = defines in RCRS_LINEAGE
    if carries and not on_lineage:
        return (f"the rCRS base {rcrs_base} at this position IS the declared "
                f"{defines}-defining state, but the rCRS is a haplogroup H "
                f"sequence and does not belong to {defines}; every "
                f"reference-matching genome would vote for {defines}")
    if on_lineage and not carries:
        return (f"{defines} is on the rCRS's own lineage, so the reference "
                f"must carry its defining state, but the base at this "
                f"position is {rcrs_base} and the declared state is {derived}")
    return ""


@dataclass(frozen=True)
class MtMarker:
    marker: str
    pos: int
    rcrs_base: str
    ancestral_allele: str
    derived: str
    defines: str
    level: str
    source: str
    status: str
    reason: str = ""

    @property
    def usable(self) -> bool:
        return self.status == USABLE

    @property
    def ancestral(self) -> str:
        """The non-defining state, taken from the marker's own notation.

        NOT the rCRS base. For H the rCRS base IS the defining state, so
        deriving `ancestral` from it made ancestral == derived and haplogroup H
        could never be EXCLUDED by an ancestral call -- only ever confirmed.
        """
        return self.ancestral_allele

    @property
    def defining_state_is_reference(self) -> bool:
        """True where matching the reference IS the haplogroup-defining call."""
        return self.derived == self.rcrs_base


@functools.lru_cache(maxsize=1)
def load() -> tuple[MtMarker, ...]:
    from core.mt_reference import reference_base

    out: list[MtMarker] = []
    if not TABLE.exists():
        return ()
    with open(TABLE, newline="") as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            pos = int(row["pos"])
            declared = row["rcrs_base"].strip().upper()
            actual = reference_base(pos)
            if actual is None:
                status, reason = REFUSED_UNVERIFIED, (
                    f"position {pos} is not in the validated rCRS table, so "
                    f"the declared reference base {declared} is unchecked")
            elif actual != declared:
                status, reason = REFUSED_REF_MISMATCH, (
                    f"table declares rCRS {declared} at {pos}; the fetched "
                    f"sequence carries {actual}")
            else:
                viol = rcrs_lineage_violation(
                    row["defines"].strip(), row["derived"].strip().upper(),
                    actual)
                if viol:
                    status, reason = REFUSED_OFF_LINEAGE, viol
                else:
                    status, reason = USABLE, ""
            out.append(MtMarker(
                marker=row["marker"], pos=pos, rcrs_base=declared,
                ancestral_allele=row["ancestral"].strip().upper(),
                derived=row["derived"].strip().upper(),
                defines=row["defines"].strip(), level=row["level"].strip(),
                source=row["source"].strip(), status=status, reason=reason))
    return tuple(out)


def usable() -> tuple[MtMarker, ...]:
    return tuple(m for m in load() if m.usable)


def refused() -> tuple[MtMarker, ...]:
    return tuple(m for m in load() if not m.usable)


def for_haplogroup(name: str) -> tuple[MtMarker, ...]:
    return tuple(m for m in usable() if m.defines == name)


def coverage() -> dict:
    all_m = load()
    return {
        "markers": len(all_m),
        "usable": sum(1 for m in all_m if m.usable),
        "refused": sum(1 for m in all_m if not m.usable),
        "haplogroups": sorted({m.defines for m in all_m if m.usable}),
        "defining_state_is_reference": sorted(
            m.marker for m in all_m if m.usable and m.defining_state_is_reference),
    }


__all__ = ["MtMarker", "load", "usable", "refused", "for_haplogroup",
           "coverage", "USABLE", "REFUSED_REF_MISMATCH", "REFUSED_UNVERIFIED",
           "REFUSED_OFF_LINEAGE", "RCRS_LINEAGE", "rcrs_lineage_violation",
           "TABLE"]
