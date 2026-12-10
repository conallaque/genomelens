# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Five more backbone votes that read ancestral in the men of their own node are withheld (E-260, 2026-11-26), and an R1a man is no longer stopped at R1.

THE DEFECT, found by D27 (`docs/evidence/Y-VS-PUBLISHED.md`). The caller's calls were compared with the 1000 Genomes group's published haplogroups of 1,233 men, and then every marker of the hand-written backbone was read in the men the published table puts under its node.
A marker that defines a node is derived in every man under it. R1a's M64.2 reads ancestral in all 58 R1a men the tree can place, and M87 has no record (every man reads the reference, the ancestral base); with M420 derived the node's vote was one against one and R1a was excluded, so every one of the 84
published R1a men was called R1, "resolved", with "high" confidence. IJ's P123 (104 men), NO's CTS11667 (178) and T's M320 (4) are the same defect without that effect, because each of those nodes has two derived markers or a tie that did not exclude the branch.

THE REMEDY is E-258's: withhold the vote (`_BACKBONE_EXCLUDED`), with the evidence beside each entry, keep the marker and its coordinate in the backbone literal, and keep the nodes' other markers.
"""
from __future__ import annotations

import pandas as pd
import pytest

from ancestry import y_haplogroup as Y
from core import assay, y_phylogeny, y_reference

WITHHELD = {("R1a", "M64.2"), ("R1a", "M87"), ("IJ", "P123"), ("NO", "CTS11667"), ("T", "M320")}
KEPT = {"R1a": {"M420"}, "IJ": {"P127", "P129"}, "NO": {"M2313"}, "T": {"PF5597", "M272"}}
_COMP = {"A": "T", "T": "A", "C": "G", "G": "C"}


def _node(name):
    return next(n for n in Y._iter_nodes(Y.HAPLOGROUP_TREE) if n["haplogroup"] == name)


def _backbone_tuple(clade, marker):
    return next(m for n in Y._iter_nodes(Y._BACKBONE) if n["haplogroup"] == clade for m in n["markers"] if m[0] == marker)


def test_the_five_votes_are_withheld_with_their_evidence_and_the_nodes_keep_their_other_markers():
    for clade, marker in WITHHELD:
        node = _node(clade)
        assert marker not in {m[0] for m in node["markers"]} and marker in node["withheld_markers"], (clade, marker)
        assert "E-260" in Y._BACKBONE_EXCLUDED[(clade, marker)]
        assert any(m[0] == marker for n in Y._iter_nodes(Y._BACKBONE) if n["haplogroup"] == clade for m in n["markers"]), "the marker stays in the backbone literal"
    for clade, kept in KEPT.items():
        assert {m[0] for m in _node(clade)["markers"]} == kept, clade


@pytest.mark.parametrize("clade,reads,expect", [
    # R1a keeps M420, which is T to A: a strand-ambiguous pair the lookup does not read, so the node is read from below (as E is), and the two ancestral reads no longer exclude it
    ("R1a", {"M420": "derived", "M64.2": "ancestral", "M87": "ancestral"}, "not_found"),
    ("R1a", {"M420": "derived", "M64.2": "ancestral"}, "not_found"),
    ("R1a", {"M64.2": "ancestral", "M87": "ancestral"}, "not_found"),
    ("IJ", {"P127": "derived", "P129": "derived", "P123": "ancestral"}, "derived"),
    ("NO", {"M2313": "derived", "CTS11667": "ancestral"}, "derived"),
    ("T", {"PF5597": "derived", "M272": "derived", "M320": "ancestral"}, "derived"),
])
def test_ancestral_reads_at_the_withheld_markers_no_longer_exclude_or_dilute_the_branch(clade, reads, expect):
    pos_map = {}
    for marker, state in reads.items():
        _name, _rsid, pos, anc, der = _backbone_tuple(clade, marker)
        pos_map[int(pos)] = anc if state == "ancestral" else der
    assert Y._lookup(_node(clade), {}, pos_map, None, "grch37")[0] == expect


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


def _deep_clade(under):
    """A clade of the table below `under`, deep enough to have a path of several levels, and with markers that lifted to GRCh37."""
    return next(c for c in sorted(y_phylogeny.markers_by_clade(), key=len, reverse=True)
                if c.startswith(under) and len(c) > len(under) + 6 and len(_path_positions(c)) > 10)


@pytest.mark.parametrize("under,reads", [
    ("R1a", [("R1a", "M420", "derived"), ("R1a", "M64.2", "ancestral"), ("R1a", "M87", "ancestral")]),
    ("N", [("NO", "M2313", "derived"), ("NO", "CTS11667", "ancestral")]),
])
def test_a_man_of_the_clade_is_called_deep_below_the_node_where_the_withheld_markers_read_ancestral(under, reads):
    target = _deep_clade(under)
    r = Y.analyze_y_haplogroup(_man(target, reads))
    path = [x.strip() for x in r["haplogroup_path"].split(">")]
    assert under in path and len(path) > path.index(under) + 8 and "table_withheld" not in r, r["haplogroup_path"]
    assert target.startswith(r["terminal_haplogroup"]) or r["terminal_haplogroup"] == target, "on the man's own lineage, at his clade or the one above it"


def test_an_r1a_man_is_not_stopped_at_r1_and_the_stop_is_what_the_withheld_votes_caused(monkeypatch):
    """The same man, with the two R1a votes put back: he is stopped at R1 (D27 measured 84 of 84 published R1a men that way)."""
    target = _deep_clade("R1a")
    reads = [("R1a", "M420", "derived"), ("R1a", "M64.2", "ancestral"), ("R1a", "M87", "ancestral")]
    path = [x.strip() for x in Y.analyze_y_haplogroup(_man(target, reads))["haplogroup_path"].split(">")]
    assert "R1a" in path and len(path) > path.index("R1a") + 8
    # restore the votes in the built tree: the node's markers get M64.2 and M87 back
    node = _node("R1a")
    restore = [m for n in Y._iter_nodes(Y._BACKBONE) if n["haplogroup"] == "R1a" for m in n["markers"]]
    monkeypatch.setitem(node, "markers", restore)
    assert Y.analyze_y_haplogroup(_man(target, reads))["terminal_haplogroup"] == "R1", "with M64.2 and M87 voting, two ancestral reads exclude R1a"


def test_the_withheld_markers_still_have_their_coordinates_in_the_backbone_literal():
    for clade, marker in WITHHELD:
        pos = int(_backbone_tuple(clade, marker)[2])
        assert pos > 0 and 0 < pos < 60_000_000
