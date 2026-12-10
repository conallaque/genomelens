# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""A Y call is `resolved` only when no child of its terminal clade was unreadable (D1c, ledger E-252, found by the change audit 2026-11-25).

THE DEFECT. `_walk` calls a child clade unreadable ("the lineage may run deeper and this table cannot read it") when every one of the child's markers is unaddressable in the
file's build. It compared that count with ALL the child's markers, but the lookup skips a marker whose alleles are a complementary pair (A/T, C/G: the observed base cannot be
oriented) before it counts anything, so a child with even one such marker could never be called unreadable. The grafted table's clades are large (N1 has 30 markers, 6 of them
strand-ambiguous; N2 has 91), so on a GRCh37 file, where none of them can be read, a call that stopped at N was labeled `resolved`: "Y-DNA: N (resolved, 2 confirmed markers)", with
nothing under N read. v1.11 gave the same man a deep call that was `under_resolved`, for the wrong reason (positions of the other build): the change audit saw the status move from
under_resolved to resolved while the call got shallower, and it read as the opposite of what happened.

WHAT `status` MEANS, after this change: `under_resolved` = a child's defining markers cannot be addressed in this build, so the lineage may run deeper; `resolved` = no such child. (E-253 then made
a child the file did not settle count as well: a stop above such a child is `under_resolved` too, see `test_y_untested_children.py`; `resolved` is now a leaf, or every child read ancestral.) `partial` = no marker on the path was confirmed.
"""
from __future__ import annotations

import pandas as pd

from ancestry import y_haplogroup as Y
from core import assay


def _tree(child_markers):
    child = Y._node("X1", child_markers)
    return Y._node("X", [("M1", "rs1", 100, "A", "G")], children=[child])


def _walk(tree):
    path, status = Y._walk(tree, {"rs1": "GG"}, {}, [], 0, None, "grch37")
    return path, status


def test_a_child_whose_orientable_markers_are_all_unreadable_makes_the_call_under_resolved_even_with_a_strand_ambiguous_marker_beside_them():
    path, status = _walk(_tree([("Z1", "", 0, "T", "G"), ("Z2", "", 0, "A", "T"), ("Z3", "", 0, "C", "A")]))     # Z2 is A/T: skipped by the lookup
    assert [n["haplogroup"] for n in path] == ["X"]
    assert path[-1]["unaddressable_children"] == ["X1"]
    assert status == "under_resolved"


def test_a_child_with_only_unreadable_markers_is_still_under_resolved():
    assert _walk(_tree([("Z1", "", 0, "T", "G"), ("Z3", "", 0, "C", "A")]))[1] == "under_resolved"


def test_a_child_with_a_readable_marker_that_is_not_in_the_file_is_not_unreadable():
    """An rsID is an address: the marker could have been read and was not in the file, so the child is a chip gap and `not_tested_branches` lists it. It is not UNREADABLE (E-252's word);
    since E-253 it still makes the stop `under_resolved`, as an untested child."""
    path, status = _walk(_tree([("Z1", "rs9", 0, "T", "G"), ("Z2", "", 0, "A", "T")]))
    assert path[-1]["unaddressable_children"] == [] and path[-1]["untested_children"] == ["X1"] and status == "under_resolved"


def test_a_child_defined_only_by_strand_ambiguous_markers_is_left_to_unorientable_clades():
    """Nothing in such a child can be read in any build, and `y_phylogeny.unorientable_clades` reports it; it is passed through, not counted unreadable."""
    path, status = _walk(_tree([("Z2", "", 0, "A", "T"), ("Z4", "", 0, "C", "G")]))
    assert path[-1]["unaddressable_children"] == [] and status == "resolved"


def _n_man_on_grch37() -> pd.DataFrame:
    """A man derived through N, as a GRCh37 callset carries him: every marker of the hand-written backbone down to N, read in the backbone's own (GRCh37) positions."""
    line = ["CT", "CF", "F", "IJK", "K", "K2", "NO", "N"]
    rows = []

    def find(node, name):
        if node.get("haplogroup") == name:
            return node
        return next((r for c in node.get("children", []) if (r := find(c, name))), None)

    for hg in line:
        for name, rsid, pos37, _anc, der in find(Y.HAPLOGROUP_TREE, hg)["markers"]:
            if pos37 and not rsid:
                rows.append({"rsid": f"{name}_n", "chrom": "Y", "pos": pos37, "genotype": der, "alt_dosage": 1, "depth": 30, "source": "explicit"})
            elif rsid:
                rows.append({"rsid": rsid, "chrom": "Y", "pos": pos37, "genotype": der, "alt_dosage": 1, "depth": 30, "source": "explicit"})
    frame = assay.stamp(pd.DataFrame(rows).set_index("rsid"), assay.WGS)
    frame.attrs["build"] = "grch37"
    return frame


def test_through_the_whole_path_a_call_that_stops_at_n_on_a_grch37_file_is_under_resolved_and_names_the_clades_it_could_not_read():
    r = Y.analyze_y_haplogroup(_n_man_on_grch37())
    assert r["terminal_haplogroup"] == "N"
    assert r["status"] == "under_resolved" and r["under_resolved"] is True
    assert {"N1", "N2"} <= set(r["unaddressable_descendants"])
    assert r["message"].startswith("Y-DNA: N (partial")           # the wording an under-resolved call has always had: not "resolved"
