# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Where the Y tree's markers sit on GRCh38, and the reference base at each, so a gVCF's reference blocks can vote at markers that carry no rsID (D8c, 2026-11-24).

WHY THIS EXISTS. `ancestry/y_haplogroup.py` reads a marker by its rsID, or, when it has none, by its GRCh38 position. The VCF reader (`core/genome_input.py`) used to carry
into the frame only the curated registry's positions (about 50 on chrY), so on a whole-genome file almost every table marker had no row to read: its explicit call was
dropped, and a reference block over it said nothing because no row recorded it. A gVCF speaks about almost every Y position. Passing the table's positions to the reader
needs two things this module holds:

  * THE POSITIONS, keyed `Y:<GRCh38 position>` (`y_key`), because most of the table's markers have no rsID and several markers can share one position.
  * THE REFERENCE BASE at each position, because a reference block says "this sample equals the reference here", and whether that is the ancestral or the DERIVED allele
    depends on the reference's base. The GRCh38 chrY is one R1b man's, so at the markers of his own line the reference carries the derived allele: M269 reads C on the
    reference and the table's ancestral allele there is T. Treating every block as ancestral would call that man's own lineage ancestral.

THE RULE FOR THE BASE (`reference_base`): the ancestral allele of the first row at that position (the table, then the rsID-less backbone's coordinates), except where
`data/y_reference_bases.tsv` lists the position. The sidecar holds the exceptions only: of 72,417 positions (the table's 72,407 and ten more that only the backbone's coordinates name, D8e), 457 (the donor's line, 22 markers the table lists on the
other strand, and four that match neither allele). It is derived from the GRCh38 chrY sequence by `tools/build_y_reference_bases.py`, and a test re-derives it when the
sequence is on the machine. Positions whose reference base is N (a gap or a masked pseudo-autosomal region) are left out: no block can speak there.

BOTH BUILDS (D8d, 2026-11-25). The table carries GRCh38 positions; `data/y_positions_grch37.tsv` lifts them to GRCh37 (through the UCSC hg38-to-hg19 chain, each position kept only where the hg19
base is an allele of a marker there, 72,380 of 72,407; the backbone's coordinates carry both builds, so ten more positions are offered, 72,390 in all), and `data/y_reference_bases_grch37.tsv` lists the hg19 bases that differ from the rule. A GRCh37 file is read exactly as a GRCh38 one is, with
its own positions, keys (`Y:<GRCh37 position>`) and reference bases; a position that did not lift is not offered, and without the lift file a GRCh37 file is read as before.

LICENSE. The positions come from the Y table and the sidecar is derived from them, so both carry the table's state (`core/data_licence.py`, `y_phylogeny`): a commercial
build drops them, and without them every function here returns an empty result.
"""
from __future__ import annotations

import csv
import functools
from dataclasses import dataclass
from pathlib import Path

SIDECAR = Path(__file__).resolve().parent.parent / "data" / "y_reference_bases.tsv"
SIDECAR_GRCH37 = SIDECAR.with_name("y_reference_bases_grch37.tsv")
BUILDS = ("grch38", "grch37")
KEY_PREFIX = "Y:"
_BASES = frozenset("ACGT")

#: THE FLOOR A FILE'S Y EVIDENCE MUST CLEAR before any of it is used. A woman's whole-genome file carries Y records too: reads from the X-transposed region and other
#: X-homologous stretches map to the Y, so a gVCF has blocks at depth 8 or more over a few dozen table positions in a few places, and calls at many more. Measured 2026-11-24 on four
#: public women's DRAGEN gVCFs: 92, 100, 102 and 120 table positions, in 4 or 5 of the 25 megabases that hold table markers (they sit between 2.8 and 26.7 megabases). The same measure on
#: three public men: 3,126, 3,693 and 13,404 positions in 21 or 22 of those 25 megabases. Without a floor, a woman's few dozen positions turn the Y section's "no Y data" into "partial", and a file
#: with enough mis-mapped calls could give her a lineage. A file whose Y-tree rows number fewer than MIN_POSITIONS, or cover fewer than MIN_MEGABASES distinct megabases, is read exactly as it was before
#: the Y tree was back-filled. Four women and three men are few; each floor sits well inside its gap (500 is four times the highest woman and a sixth of the lowest man; 10 megabases is twice the
#: widest woman and under half the narrowest man), and a test pins both.
MIN_POSITIONS = 500
MIN_MEGABASES = 10


def y_key(pos: int) -> str:
    """The frame's row key for a Y position that has no rsID of its own."""
    return f"{KEY_PREFIX}{int(pos)}"


def is_y_key(key) -> bool:
    return isinstance(key, str) and key.startswith(KEY_PREFIX) and key[len(KEY_PREFIX):].isdigit()


def key_position(key: str) -> int:
    return int(key[len(KEY_PREFIX):])


@dataclass(frozen=True)
class YPosition:
    pos: int
    ref: str          # the GRCh38 reference base here
    ancestral: str    # the ancestral allele of the first marker at this position (the rule's base)
    derived: str      # the derived allele of the first marker at this position
    markers: tuple    # every marker name at this position, in file order


def _rows(build: str = "grch38") -> list[tuple[int, str, str, str]]:
    """(position, ancestral, derived, marker) for every table row, then for the rsID-less backbone markers' coordinates, in file order, with positions in `build`. On GRCh37 a table row is
    listed only where its position lifted (`core.y_phylogeny.grch37_lift`)."""
    from core import y_coordinates, y_phylogeny
    if build == "grch37":
        lift = y_phylogeny.grch37_lift()
        out37 = [(lift[int(pos)], anc, der, marker) for _hg, marker, pos, anc, der in y_phylogeny.position_rows() if int(pos) in lift]
        return out37 + ([(r.grch37_pos, r.ancestral, r.derived, r.marker) for r in y_coordinates._by_marker().values()] if out37 else [])
    out: list[tuple[int, str, str, str]] = [(int(pos), anc, der, marker) for _hg, marker, pos, anc, der in y_phylogeny.position_rows()]
    out += [(r.grch38_pos, r.ancestral, r.derived, r.marker) for r in y_coordinates._by_marker().values()]
    return out


def rule_base(rows: list[tuple[int, str, str, str]] | None = None) -> dict[int, str]:
    """{position: the ancestral allele of the first row there}: the rule, before the sidecar's exceptions. The builder uses this too, so the two cannot drift apart."""
    out: dict[int, str] = {}
    for pos, anc, _der, _marker in (_rows() if rows is None else rows):
        out.setdefault(pos, anc)
    return out


@functools.lru_cache(maxsize=2)
def exceptions(build: str = "grch38") -> dict[int, str]:
    """{position: reference base} from the build's sidecar ('N' means no usable base), or {} when the sidecar is absent."""
    path = SIDECAR_GRCH37 if build == "grch37" else SIDECAR
    if not path.exists():
        return {}
    with open(path, newline="", encoding="utf-8") as fh:
        rows = csv.DictReader((ln for ln in fh if not ln.startswith("#")), delimiter="\t")
        return {int(r["grch37_pos" if build == "grch37" else "grch38_pos"]): r["ref"].strip().upper() for r in rows}


@functools.lru_cache(maxsize=2)
def positions(build: str = "grch38") -> dict[int, YPosition]:
    """Every Y position the table names, in `build`, where a reference block can speak: {position: YPosition}. Empty when the table is absent (a commercial build), when the build's sidecar is
    (without it the donor line would read as ancestral, so nothing is offered), or, on GRCh37, when the lift file is."""
    sidecar = SIDECAR_GRCH37 if build == "grch37" else SIDECAR
    rows = _rows(build)
    if not rows or not sidecar.exists():
        return {}
    ex = exceptions(build)
    base = rule_base(rows)
    first_der: dict[int, str] = {}
    names: dict[int, list[str]] = {}
    for pos, _anc, der, marker in rows:
        first_der.setdefault(pos, der)
        names.setdefault(pos, []).append(marker)
    out: dict[int, YPosition] = {}
    for pos, anc in base.items():
        ref = ex.get(pos, anc)
        if len(ref) != 1 or ref not in _BASES or first_der[pos] not in _BASES or len(first_der[pos]) != 1:
            continue
        out[pos] = YPosition(pos, ref, anc, first_der[pos], tuple(names[pos]))
    return out


def grch38_positions() -> dict[int, YPosition]:
    """`positions("grch38")`: the name the GRCh38 reader and its tests have used since D8c."""
    return positions("grch38")


def grch37_positions() -> dict[int, YPosition]:
    """`positions("grch37")` (D8d), a name of its own so a test can withhold one build's positions without the other's."""
    return positions("grch37")


def clears_the_floor(positions) -> bool:
    """Whether the Y-tree positions a file spoke to look like a Y chromosome that was really sequenced: enough of them, spread over enough of the chromosome."""
    pos = list(positions)
    return len(pos) >= MIN_POSITIONS and len({p // 1_000_000 for p in pos}) >= MIN_MEGABASES


def reference_base(pos: int, build: str = "grch38") -> str | None:
    """The reference base at a table position of `build`, or None where there is no usable one."""
    p = positions(build).get(int(pos))
    return p.ref if p else None


def spoken_positions(called, build: str | None) -> set[int]:
    """The positions among `called` that are Y-table positions in the file's build (D8d); both builds' where the build is not known, as the caller reads a file of unknown build."""
    b = (build or "").strip().lower()
    readers = {"grch38": grch38_positions, "grch37": grch37_positions}
    table: set[int] = set()
    for name in ((b,) if b in readers else tuple(readers)):
        table.update(readers[name]())
    return {int(p) for p in called if int(p) in table}


__all__ = ["BUILDS", "KEY_PREFIX", "MIN_MEGABASES", "MIN_POSITIONS", "SIDECAR", "SIDECAR_GRCH37", "YPosition", "clears_the_floor", "exceptions", "grch37_positions", "grch38_positions", "is_y_key", "key_position",
           "positions", "reference_base", "rule_base", "spoken_positions", "y_key"]
