# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The backbone's E, J and O nodes no longer exclude the men they define (E-258, 2026-11-26).

THE DEFECT. Read on each of 18 public men's GRCh38 gVCFs through the real reader (the table on `docs/evidence/Y-GRCH37-LIFT.md`), three hand-written nodes of the backbone read ANCESTRAL for men whose lineage lies under them: E's M66, M155
and M156 in both E men (HG01882, HG01885), J's M280 and M289 in the J2a2 man (HG01589, whose M304 is derived), and O's M297 in the three O men (HG00403, HG00406, HG00409, tied by M1530). A marker that defines a clade is derived in every man
of it, so these do not define E, J or O. A node that reads ancestral excludes its branch, so on a whole-genome file the E men stopped at CT, the J man at IJ, and the O men at K2 until D8e made M1530 readable.

THE REMEDY is the mechanism D8 built for a marker that votes wrongly: withhold the vote (`_BACKBONE_EXCLUDED`), with the evidence beside it. The nodes keep their other markers (J: M304, O: M1530; E keeps none, and is read from below).
"""
from __future__ import annotations

import pandas as pd
import pytest

from ancestry import y_haplogroup as Y
from core import assay, y_phylogeny, y_reference

WITHHELD = {("E", "M66"), ("E", "M155"), ("E", "M156"), ("J", "M280"), ("J", "M289"), ("O", "M297")}
_COMP = {"A": "T", "T": "A", "C": "G", "G": "C"}


def _node(name):
    return next(n for n in Y._iter_nodes(Y.HAPLOGROUP_TREE) if n["haplogroup"] == name)


def _backbone_tuple(clade, marker):
    return next(m for n in Y._iter_nodes(Y._BACKBONE) if n["haplogroup"] == clade for m in n["markers"] if m[0] == marker)


def test_the_six_votes_are_withheld_with_their_evidence_and_the_nodes_keep_what_defines_them():
    for clade, marker in WITHHELD:
        node = _node(clade)
        assert marker not in {m[0] for m in node["markers"]} and marker in node["withheld_markers"], (clade, marker)
        assert "E-258" in Y._BACKBONE_EXCLUDED[(clade, marker)]
        assert any(m[0] == marker for n in Y._iter_nodes(Y._BACKBONE) if n["haplogroup"] == clade for m in n["markers"]), "the marker stays in the backbone literal"
    assert _node("E")["markers"] == [] and _node("E")["snp_name"] == "E"
    assert {m[0] for m in _node("J")["markers"]} == {"M304"} and {m[0] for m in _node("O")["markers"]} == {"M1530"}


@pytest.mark.parametrize("clade,reads,expect", [
    ("E", {"M66": "ancestral", "M155": "ancestral", "M156": "ancestral"}, "not_found"),
    ("J", {"M304": "derived", "M280": "ancestral", "M289": "ancestral"}, "derived"),
    ("O", {"M297": "ancestral", "M1530": "derived"}, "derived"),
    ("O", {"M297": "ancestral"}, "not_found"),
])
def test_ancestral_reads_at_the_withheld_markers_no_longer_exclude_the_branch(clade, reads, expect):
    """On GRCh37, where the backbone's own positions are read: the E men's three ancestral reads left E ancestral (excluded), the J man's two against M304 made J ancestral, the O men's M297 against M1530 was a tie."""
    pos_map = {}
    for marker, state in reads.items():
        _name, _rsid, pos, anc, der = _backbone_tuple(clade, marker)
        pos_map[int(pos)] = anc if state == "ancestral" else der
    status = Y._lookup(_node(clade), {}, pos_map, None, "grch37")[0]
    assert status == expect


def _path_positions(target):
    chain, cur = [], target
    while cur:
        chain.append(cur)
        cur = y_phylogeny.parent_of(cur)
    out: dict[int, tuple[str, str]] = {}
    for hg in reversed(chain):
        for _n, _r, pos, anc, der in y_phylogeny.markers_by_clade().get(hg, ()):
            if pos and anc in _COMP and der in _COMP and _COMP[anc] != der:
                out.setdefault(int(pos), (anc, der))
    return out


def _man(target, backbone_reads):
    """A whole-genome GRCh37 frame for a man of clade `target`: derived along his path in the table, ancestral at every 100th other table position (a Y that was really sequenced), and `backbone_reads` at the backbone's own positions."""
    calls = {p: d for p, (_a, d) in _path_positions(target).items()}
    for pos, yp in sorted(y_reference.positions("grch37").items())[::100]:
        if pos not in calls and len(yp.markers) == 1:
            calls[pos] = yp.ancestral
    for clade, marker, state in backbone_reads:
        _n, _r, pos, anc, der = _backbone_tuple(clade, marker)
        calls[int(pos)] = anc if state == "ancestral" else der
    rows = [{"rsid": f"x{pos}", "chrom": "Y", "pos": pos, "genotype": gt, "source": "explicit"} for pos, gt in calls.items()]
    df = pd.DataFrame(rows).set_index("rsid")
    df.attrs["build"] = "grch37"
    return assay.stamp(df, assay.WGS)


@pytest.mark.parametrize("target,reads", [
    ("E1a2a1b1a", [("E", "M66", "ancestral"), ("E", "M155", "ancestral"), ("E", "M156", "ancestral")]),
    ("J2a2", [("J", "M304", "derived"), ("J", "M280", "ancestral"), ("J", "M289", "ancestral")]),
    ("O1b1a2c", [("O", "M297", "ancestral")]),
])
def test_a_man_of_the_clade_is_called_to_it_where_the_withheld_markers_read_ancestral(target, reads):
    r = Y.analyze_y_haplogroup(_man(target, reads))
    assert r["terminal_haplogroup"] == target and "table_withheld" not in r


def test_the_withheld_markers_still_have_their_coordinates():
    """An address is a fact about a position (D8e); only the vote is withheld."""
    from core import y_coordinates
    assert y_coordinates.grch38_for("M155") and y_coordinates.grch38_for("M156")
