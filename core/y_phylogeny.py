"""The Y phylogeny, expressed in GenomeLens's own structure.

PROVENANCE AND BASIS. The contents are factual associations — which marker
defines which clade, at which GRCh38 coordinate, with which substitution.
Facts are not subject to copyright (Feist Publications v. Rural Telephone
Service, 499 U.S. 340 (1991)); only a compilation's original selection and
arrangement can be, and none of that is reproduced. The tree topology is
DERIVED from standard haplogroup nomenclature by `parent_of`, the schema is
this project's own, and coordinates are independently verifiable through
Ensembl's public assembly-mapping endpoint (a sample was round-trip verified
in both directions when the table was built).

WHAT IT REPLACES. The hand-written backbone in `ancestry/y_haplogroup.py`
carried 31 nodes and bottomed out at clades like T1a1a, which is not a leaf:
the published phylogeny continues well past it. This table carries the
full tree so a lineage is reported as deep as the evidence supports.

THREE RULES APPLIED WHEN BUILDING NODES, all of them fail-closed:

  COLLIDING POSITIONS. One variant cannot define two clades. Where the source
  says it does, the position is kept for the SHALLOWEST claimant -- derived
  there is a defensible statement about that clade -- and withheld from the
  deeper ones, which become marker-less and can only be passed through.

  IMPLICIT INTERMEDIATES. Not every level carries a marker of its own. A
  missing link is materialized as a marker-less node, or everything beneath
  it is orphaned and unreachable.

  STRAND-AMBIGUOUS MARKERS are left in place and skipped by the caller's
  lookup, which cannot orient a complementary pair from genotype alone. A
  clade defined ONLY by such markers is reported by `unorientable_clades()`.

THE OVERLAY (D8, 2026-11-23). The table is protected data, so its rows are
never edited. `data/y_phylogeny_overlay.tsv` records corrections beside it, each
with its evidence and how strong that evidence is: markers whose vote is
withheld at a clade (`excluded_markers`), and table clades the hand-written
backbone reaches through a route (`routes`). Decided by the coordinator on the
project delegation. Everything here stays the raw table; the overlay is applied
where the tree is assembled (`ancestry/y_haplogroup.py`). The overlay carries
the table's licensing state, and a commercial build drops both.
"""

from __future__ import annotations

import csv
import functools
import re
from pathlib import Path

TABLE = Path(__file__).resolve().parent.parent / "data" / "y_phylogeny.tsv"
OVERLAY = TABLE.with_name("y_phylogeny_overlay.tsv")
LIFT_GRCH37 = TABLE.with_name("y_positions_grch37.tsv")

_COMP = str.maketrans("ACGT", "TGCA")


def parent_of(haplogroup: str) -> str | None:
    """T1a1a1b2 -> T1a1a1b. Derived from the nomenclature itself.

    Haplogroup names encode their own ancestry: each level appends a digit or
    a letter, so stripping the final token yields the parent. The topology is
    computed here rather than transcribed from anyone's ordering.
    """
    hg = haplogroup.rstrip("~")
    if len(hg) <= 1:
        return None
    # Strip ONE trailing token: a run of digits, or a lowercase letter with
    # an optional prime (R1b1a2 -> R1b1a, T1a1a -> T1a1, R0' -> R0).
    # The apostrophe must be OPTIONAL: requiring it made `T1a1a` match
    # nothing, so parent_of returned the clade itself and the graft
    # self-referenced into an unbounded chain of T1a1a nodes.
    stripped = re.sub(r"(?:[0-9]+|[a-z]'?)$", "", hg)
    if not stripped or stripped == hg:
        return None
    return stripped


@functools.lru_cache(maxsize=1)
def _rows() -> tuple[tuple, ...]:
    if not TABLE.exists():
        return ()
    with open(TABLE, newline="") as fh:
        return tuple(
            (r["haplogroup"], r["marker"], int(r["grch38_pos"]),
             r["ancestral"].upper(), r["derived"].upper())
            for r in csv.DictReader(fh, delimiter="\t"))


def position_rows() -> tuple[tuple, ...]:
    """Every table row as (clade, marker, GRCh38 position, ancestral, derived), in file order; () when the table is absent."""
    return _rows()


@functools.lru_cache(maxsize=1)
def grch37_lift() -> dict[int, int]:
    """{GRCh38 position: GRCh37 position} for every table position that lifted to exactly one GRCh37 position whose base is an allele of a marker there (D8d, 2026-11-25;
    `tools/builders/lift_y_positions.py`). {} when the file is absent: a commercial build, which drops it with the table, or a checkout without it, where a GRCh37 file is read as before."""
    if not LIFT_GRCH37.exists():
        return {}
    out: dict[int, int] = {}
    with open(LIFT_GRCH37, encoding="utf-8") as fh:
        for line in fh:
            if line.startswith("#") or line.startswith("grch38_pos"):
                continue
            a, _tab, b = line.rstrip("\n").partition("\t")
            out[int(a)] = int(b)
    return out


@functools.lru_cache(maxsize=1)
def grch37_positions() -> dict[str, int]:
    """{marker name: GRCh37 position} for the table's markers whose position lifted; a marker name that appears at several positions keeps its first."""
    lift = grch37_lift()
    out: dict[str, int] = {}
    for _hg, marker, pos, _a, _d in _rows():
        if pos in lift:
            out.setdefault(marker, lift[pos])
    return out


@functools.lru_cache(maxsize=1)
def colliding_positions() -> dict[int, tuple[str, ...]]:
    seen: dict[int, set] = {}
    for hg, _m, pos, _a, _d in _rows():
        seen.setdefault(pos, set()).add(hg)
    return {p: tuple(sorted(h)) for p, h in seen.items() if len(h) > 1}


@functools.lru_cache(maxsize=1)
def markers_by_clade() -> dict[str, tuple]:
    collisions = colliding_positions()
    lift = grch37_lift()
    out: dict[str, list] = {}
    for hg, marker, pos, anc, der in _rows():
        claimants = collisions.get(pos)
        if claimants and hg != min(claimants, key=len):
            continue
        # The tuple shape `ancestry.y_haplogroup` expects. The GRCh37 slot holds the
        # lifted position (D8d), or 0 where the position did not lift or the lift
        # file is absent: such a marker is carried in GRCh38 only and is resolved
        # by that coordinate, and a GRCh37 file cannot read it.
        out.setdefault(hg, []).append((marker, "", lift.get(pos, 0), anc, der))
    return {k: tuple(v) for k, v in out.items()}


@functools.lru_cache(maxsize=1)
def grch38_positions() -> dict[str, int]:
    return {marker: pos for _hg, marker, pos, _a, _d in _rows()}


@functools.lru_cache(maxsize=1)
def unorientable_clades() -> tuple[str, ...]:
    """Clades whose every marker is a complementary pair.

    A/T and C/G cannot be oriented from a genotype string, so these clades can
    be passed THROUGH toward a confirmed descendant but never terminated on.
    Reported so the limitation is visible rather than looking like absent data.
    """
    out = []
    for hg, markers in markers_by_clade().items():
        if markers and all(a.translate(_COMP) == d for _n, _r, _p, a, d in markers):
            out.append(hg)
    return tuple(sorted(out))


@functools.lru_cache(maxsize=None)
def _children_index() -> dict[str, list[str]]:
    clades = set(markers_by_clade())
    # materialize implicit intermediates
    for hg in list(clades):
        cur = parent_of(hg)
        while cur and len(cur) > 1:
            if cur in clades:
                break
            clades.add(cur)
            cur = parent_of(cur)
    kids: dict[str, list[str]] = {}
    for hg in clades:
        p = parent_of(hg)
        if p:
            kids.setdefault(p, []).append(hg)
    return {k: sorted(v) for k, v in kids.items()}


def build_subtree(node_factory, root: str, max_depth: int = 40):
    """Children of `root`, as nodes built by the caller's own factory."""
    by_clade = markers_by_clade()
    kids = _children_index()

    def build(hg: str, depth: int):
        sub = ([build(c, depth + 1) for c in kids.get(hg, ())]
               if depth < max_depth else [])
        return node_factory(hg, list(by_clade.get(hg, ())),
                            description=f"Haplogroup {hg}.", children=sub)

    return [build(c, 0) for c in kids.get(root, ())]


@functools.lru_cache(maxsize=1)
def overlay_rows() -> tuple[dict, ...]:
    """The overlay's rows (action, clade, marker, parent, strength, evidence), or () when the file is absent."""
    if not OVERLAY.exists():
        return ()
    with open(OVERLAY, newline="") as fh:
        return tuple(dict(r) for r in csv.DictReader(fh, delimiter="\t"))


def excluded_markers() -> dict[tuple[str, str], str]:
    """(clade, marker) -> the evidence for withholding that marker's vote at that clade."""
    return {(r["clade"], r["marker"]): r["evidence"] for r in overlay_rows() if r["action"] == "exclude"}


def routes() -> tuple[tuple[str, str, str], ...]:
    """(backbone parent, table clade, why) for each table clade the backbone reaches through the overlay."""
    return tuple((r["parent"], r["clade"], r["evidence"]) for r in overlay_rows() if r["action"] == "route")


def coverage() -> dict:
    by = markers_by_clade()
    return {
        "clades": len(_children_index()) and len(
            set(by) | {p for p in _children_index()}),
        "clades_with_markers": len(by),
        "markers": len(_rows()),
        "colliding_positions": len(colliding_positions()),
        "unorientable_clades": len(unorientable_clades()),
        "roots": sorted({hg[0] for hg in by}),
    }


__all__ = ["TABLE", "OVERLAY", "LIFT_GRCH37", "grch37_lift", "grch37_positions", "parent_of", "markers_by_clade", "grch38_positions", "position_rows",
           "colliding_positions", "unorientable_clades", "build_subtree",
           "coverage", "overlay_rows", "excluded_markers", "routes"]
