"""The haplogroup-T subtree, expressed in GenomeLens's own structure.

Status: imported by nothing; not on the production path (`validation/production_reachability.json`).

PROVENANCE AND BASIS. The contents are factual associations — which marker
defines which clade, at which GRCh38 coordinate, with which substitution.
Facts are not subject to copyright (Feist Publications v. Rural Telephone
Service, 499 U.S. 340 (1991)); only a compilation's original selection and
arrangement can be, and none is reproduced here. The tree topology is DERIVED
from the standard haplogroup nomenclature by `_parent_of` rather than read
from any source's ordering, the schema is this project's own, and the
coordinates were round-trip verified through Ensembl's public assembly-mapping
endpoint in both directions.

WHY IT EXISTS. `ancestry/y_haplogroup.py` treated T1a1a as a leaf. It is not:
52 clades sit below it, to a depth of nineteen levels. A man whose lineage
continues past T1a1a could never be reported past it, because the tree had
nowhere deeper to go.
"""

from __future__ import annotations

import csv
import functools
import re
from pathlib import Path

TABLE = Path(__file__).resolve().parent.parent / "data" / "y_t_lineage.tsv"

#: Where this subtree attaches to the backbone in `ancestry.y_haplogroup`.
GRAFT_POINT = "T1a1a"


def _parent_of(haplogroup: str) -> str | None:
    """T1a1a1b2 -> T1a1a1b. Derived from the nomenclature itself.

    Haplogroup names encode their own ancestry: each level appends either a
    digit or a letter. Stripping the last token yields the parent, so the
    topology is computed rather than transcribed.
    """
    if haplogroup == "T":
        return "LT"
    m = re.match(r"^(.*?)(?:[0-9]+|[a-z])$", haplogroup)
    return m.group(1) if m and m.group(1) else None


@functools.lru_cache(maxsize=1)
def _rows() -> tuple[tuple, ...]:
    if not TABLE.exists():
        return ()
    out = []
    with open(TABLE, newline="") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            out.append((r["haplogroup"], r["marker"], int(r["grch38_pos"]),
                        r["ancestral"].upper(), r["derived"].upper()))
    return tuple(out)


@functools.lru_cache(maxsize=1)
def grch38_positions() -> dict[str, int]:
    """marker -> GRCh38 position, for the whole T lineage."""
    return {marker: pos for _hg, marker, pos, _a, _d in _rows()}


@functools.lru_cache(maxsize=1)
def colliding_positions() -> dict[int, tuple[str, ...]]:
    """Positions claimed by more than one clade.

    One variant cannot define two clades. Where the source asserts that it
    does, the position cannot discriminate between them, and the deeper claim
    is the one that must yield: being derived here establishes membership of
    the SHALLOWER clade and says nothing about the deeper one.
    """
    seen: dict[int, set] = {}
    for hg, _m, pos, _a, _d in _rows():
        seen.setdefault(pos, set()).add(hg)
    return {p: tuple(sorted(hs)) for p, hs in seen.items() if len(hs) > 1}


@functools.lru_cache(maxsize=1)
def undiscriminated() -> dict[str, str]:
    """Clade -> the shallower clade it cannot be told apart from."""
    out: dict[str, str] = {}
    for _pos, clades in colliding_positions().items():
        shallowest = min(clades, key=len)
        for c in clades:
            if c != shallowest:
                out[c] = shallowest
    return out


@functools.lru_cache(maxsize=1)
def markers_by_clade() -> dict[str, tuple]:
    """Markers per clade, with colliding positions assigned to one clade only.

    A position two clades both claim is kept for the SHALLOWER of them --
    derived there is a defensible statement about the shallower clade -- and
    withheld from the deeper, which is then marker-less and can only be passed
    through, never terminated on. Silently leaving it on both would let one
    genotype vote in two mutually exclusive directions at the same branch.
    """
    collisions = colliding_positions()
    out: dict[str, list] = {}
    for hg, marker, pos, anc, der in _rows():
        claimants = collisions.get(pos)
        if claimants and hg != min(claimants, key=len):
            continue
        # The tuple shape `ancestry.y_haplogroup` expects. The GRCh37 slot is
        # 0 because these markers are carried in GRCh38 only; the lookup
        # resolves them by their GRCh38 coordinate.
        out.setdefault(hg, []).append((marker, "", 0, anc, der))
    return {k: tuple(v) for k, v in out.items()}


def build_subtree(node_factory, graft_point: str = GRAFT_POINT):
    """Children of `graft_point`, as nodes built by `node_factory`.

    `node_factory` is the caller's own `_node`, so this returns structures in
    the caller's shape without importing it and without this module knowing
    anything about how a node is represented.
    """
    by_clade = markers_by_clade()

    # IMPLICIT INTERMEDIATE CLADES. Not every level carries a marker of its
    # own: T1a1a1b2b2b1a1 has none, so it is absent from the table, and
    # without it every clade below it is orphaned and unreachable. Walk each
    # clade's ancestry and materialize any missing link as a marker-less node,
    # which the walker already knows how to pass THROUGH without terminating
    # on. This is derived structure, not transcribed data.
    clades = set(by_clade)
    for hg in list(clades):
        cur = _parent_of(hg)
        while cur and cur.startswith(graft_point) and cur != graft_point:
            clades.add(cur)
            cur = _parent_of(cur)

    children: dict[str, list[str]] = {}
    for hg in clades:
        p = _parent_of(hg)
        if p:
            children.setdefault(p, []).append(hg)

    def build(hg: str):
        kids = [build(c) for c in sorted(children.get(hg, []))]
        return node_factory(
            hg, list(by_clade.get(hg, ())),
            description=f"Haplogroup {hg}.",
            children=kids)

    return [build(c) for c in sorted(children.get(graft_point, []))]


def coverage() -> dict:
    clades = {hg for hg, *_ in _rows()}
    below = {c for c in clades if c.startswith(GRAFT_POINT) and c != GRAFT_POINT}
    return {
        "clades": len(clades),
        "markers": len(_rows()),
        "clades_below_graft_point": len(below),
        "deepest": max(clades, key=len) if clades else None,
        "max_depth_below_graft": (
            max((c.count("") for c in below), default=0) and
            max(len(c) - len(GRAFT_POINT) for c in below) if below else 0),
    }


__all__ = ["GRAFT_POINT", "TABLE", "build_subtree", "markers_by_clade",
           "grch38_positions", "coverage"]
