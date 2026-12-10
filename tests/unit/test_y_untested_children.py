# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""A Y call is `resolved` only when every child of its terminal clade was read ancestral (E-253, found by the change audit 2026-11-25, decided 2026-11-27 under the project's approval).

THE DEFECT. The walk stopped at a clade whose children could be read in the file's build and were not found in it (a chip's gaps), and still called the stop `resolved`: three public
chip files read "Y-DNA: R1 (resolved, 1 confirmed marker)" with R1a and R1b untested, which a reader takes for a final answer, though the stop says only that nothing deeper was read.
Only the children the table cannot address at all counted (D1c, E-252); the code's own comment says a stop on children that were not read is the same kind of claim as that.

WHAT `status` MEANS NOW. `resolved` = a leaf, or every child read ancestral (excluded). `under_resolved` = some child the file did not settle (none of its markers was read, or the ones read
disagree) or one the table cannot address in this build. `partial` = no marker on the path was confirmed. A child defined only by strand-ambiguous markers has nothing the lookup can read in
any build; it stays with `y_phylogeny.unorientable_clades` and does not make a stop under-resolved.
"""
from __future__ import annotations

import pandas as pd

from ancestry import y_haplogroup as Y
from core import assay


def _tree(*children):
    return Y._node("X", [("M1", "rs1", 100, "A", "G")], children=list(children))


def _child(name, *markers):
    return Y._node(name, list(markers))


def _walk(tree, genotypes):
    return Y._walk(tree, {"rs1": "GG", **genotypes}, {}, [], 0, None, "grch38")


def test_a_stop_above_a_child_the_file_did_not_test_is_under_resolved_and_names_it():
    path, status = _walk(_tree(_child("X1", ("Z1", "rs9", 0, "T", "G"))), {})
    assert [n["haplogroup"] for n in path] == ["X"] and status == "under_resolved"
    assert path[-1]["untested_children"] == ["X1"] and path[-1]["unaddressable_children"] == []


def test_a_stop_above_children_that_were_all_read_ancestral_is_resolved():
    tree = _tree(_child("X1", ("Z1", "rs9", 0, "T", "G")), _child("X2", ("Z2", "rs10", 0, "A", "C")))
    path, status = _walk(tree, {"rs9": "TT", "rs10": "AA"})
    assert status == "resolved" and path[-1]["untested_children"] == [], "both children were read and excluded: the lineage ends at X as far as the tree knows"


def test_one_child_read_ancestral_does_not_settle_its_sibling_the_file_did_not_test():
    tree = _tree(_child("X1", ("Z1", "rs9", 0, "T", "G")), _child("X2", ("Z2", "rs10", 0, "A", "C")))
    path, status = _walk(tree, {"rs9": "TT"})
    assert status == "under_resolved" and path[-1]["untested_children"] == ["X2"]


def test_a_child_whose_markers_disagree_is_not_settled_either():
    child = _child("X1", ("Z1", "rs9", 0, "T", "G"), ("Z2", "rs10", 0, "A", "C"))
    path, status = _walk(_tree(child), {"rs9": "GG", "rs10": "AA"})                  # one derived, one ancestral
    assert status == "under_resolved" and path[-1]["untested_children"] == ["X1"]


def test_a_child_defined_only_by_strand_ambiguous_markers_is_left_to_unorientable_clades_and_does_not_count():
    path, status = _walk(_tree(_child("X1", ("Z1", "", 0, "A", "T"), ("Z2", "", 0, "C", "G"))), {})
    assert status == "resolved" and path[-1]["untested_children"] == [] and path[-1]["unaddressable_children"] == []


def test_a_derived_child_is_walked_into_and_a_leaf_that_is_derived_is_resolved():
    path, status = _walk(_tree(_child("X1", ("Z1", "rs9", 0, "T", "G"))), {"rs9": "GG"})
    assert [n["haplogroup"] for n in path] == ["X", "X1"] and status == "resolved", "X1 is a leaf, derived"


def _man_to(node_name: str, build: str = "grch38") -> pd.DataFrame:
    """A man derived at every rsID marker of the backbone down to `node_name`, as a chip file carries them: the markers of the node's own line and nothing below it."""
    def chain(node, acc):
        acc = [*acc, node]
        if node["haplogroup"] == node_name:
            return acc
        return next((r for c in node.get("children", []) if (r := chain(c, acc))), None)

    rows = {}
    for node in chain(Y.HAPLOGROUP_TREE, []):
        for _name, rsid, pos, _anc, der in node["markers"]:
            if rsid:
                rows[rsid] = {"chrom": "Y", "pos": pos, "genotype": der, "source": "explicit"}
    frame = pd.DataFrame.from_dict(rows, orient="index")
    frame.index.name = "rsid"
    frame.attrs["build"] = build
    return assay.stamp(frame, assay.ARRAY)


def test_a_chip_call_that_stops_at_r1_with_r1b_untested_is_under_resolved_the_audits_case():
    """The audit's three chip files read `R1 (resolved, 1 confirmed marker)` with R1a and R1b untested; R1b's marker was not on the chip, R1a's (M420, T to A) cannot be oriented."""
    frame = _man_to("R1")
    r = Y.analyze_y_haplogroup(frame)
    assert r["terminal_haplogroup"] == "R1" and r["status"] == "under_resolved" and r["under_resolved"] is True
    assert [c["haplogroup"] for c in r["not_tested_branches"]] == ["R1a", "R1b"]
    assert r["path"][-1]["untested_children"] == ["R1b"], "R1a has only a strand-ambiguous marker and stays with the unorientable clades"
    assert r["message"].startswith("Y-DNA: R1 (partial") and "resolved" not in r["message"]
    assert "DEPTH LIMIT: R1 has R1b, which this file did not settle" in r["confidence_note"] and "neither confirmed nor excluded" in r["confidence_note"]


def test_the_confidence_label_of_a_stop_above_untested_children_is_the_under_resolved_one():
    """A call with three or more confirmed markers was `high`; stopping above untested children it is `moderate`, as every under-resolved call is."""
    r = Y.analyze_y_haplogroup(_man_to("R1"))
    assert r["n_markers_confirmed"] >= 3 and r["confidence"] == "moderate"


def test_the_status_and_the_not_tested_list_cannot_disagree():
    """`resolved` beside a non-empty `not_tested_branches` was the defect. Whatever the call, a node that is not a leaf is resolved only when no child is listed that the walk counted
    unsettled, and every child the walk counted is in the list."""
    made = 0
    for node_name in ("K", "K2", "P", "R", "R1", "R1b", "I", "J", "N"):
        r = Y.analyze_y_haplogroup(_man_to(node_name))
        assert r["path"], (node_name, r["status"])
        made += 1
        listed = {c["haplogroup"] for c in r["not_tested_branches"]}
        counted = set(r["path"][-1].get("untested_children") or []) | set(r["unaddressable_descendants"])
        assert counted <= listed, (node_name, counted, listed)
        if r["status"] == "resolved":
            assert not counted, (node_name, counted)
        if counted:
            assert r["status"] == "under_resolved", (node_name, r["status"])
    assert made == 9
