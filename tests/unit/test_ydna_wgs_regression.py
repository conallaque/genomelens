# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Y-DNA on block-compressed WGS: ancestral markers vanish from the vote.

MEASURED, NOT ASSUMED. `ancestry/y_haplogroup.py` walks a tree and calls each
node by majority vote of its co-defining markers. Its own docstring says the
vote runs "across whichever of them THE CHIP actually typed" — the algorithm
was designed around array semantics, where every marker is reported including
the ones matching reference.

A block-compressed WGS VCF emits explicit rows mostly for the NON-REFERENCE
subset. A Y marker in its ANCESTRAL state matches reference, so it has no
explicit row, and `_lookup` drops it:

    gt = rsid_map.get(rsid, "") or pos_map.get(int(pos), "")
    if not gt:
        continue            # <- the ancestral vote disappears

Ancestral votes are what RULE A BRANCH OUT. Without them the walk cannot
exclude anything and descends on one-sided evidence. Demonstrated below on
one synthetic lineage rendered two ways: the array form stops at CT, the WGS
form descends six levels to J and reports contradictions on the way.

A second, compounding cause: the marker table carries GRCh37 positions
(module docstring line 7) and no liftover exists, so on a GRCh38 callset the
position fallback matches nothing either.
"""
from __future__ import annotations

import pandas as pd
import pytest

from ancestry import y_haplogroup as Y


def _backbone_markers():
    out = []

    def walk(node):
        out.extend(node.get("markers", []) or [])
        for child in (node.get("children") or []):
            walk(child)

    walk(Y.HAPLOGROUP_TREE)
    return [m for m in out if m[1]]


def _frame(rows):
    return pd.DataFrame(
        rows, columns=["rsid", "chrom", "pos", "genotype"]).set_index("rsid")


def _one_lineage(derived_every: int = 4):
    """One synthetic lineage in two representations.

    array : every marker typed, ancestral ones included.
    wgs   : only the non-reference (derived) markers get explicit rows.
    """
    array_rows, wgs_rows = [], []
    for i, (_name, rsid, pos, anc, der) in enumerate(_backbone_markers()):
        derived = (i % derived_every == 0)
        gt = (der + der) if derived else (anc + anc)
        array_rows.append((rsid, "Y", pos, gt))
        if derived:
            wgs_rows.append((rsid, "Y", pos, gt))
    return _frame(array_rows), _frame(wgs_rows)


def test_the_fixture_really_does_hide_the_ancestral_rows() -> None:
    """Negative control. If both frames were the same size, every
    assertion below would be comparing a thing to itself."""
    array_df, wgs_df = _one_lineage()
    assert len(array_df) > len(wgs_df) * 2
    assert set(wgs_df.index) < set(array_df.index)


def test_the_same_lineage_resolves_differently_under_wgs_semantics() -> None:
    """THE REGRESSION. Identical underlying genotypes; only the
    representation differs."""
    array_df, wgs_df = _one_lineage()
    a = Y.analyze_y_haplogroup(array_df)
    w = Y.analyze_y_haplogroup(wgs_df)
    assert a["terminal_haplogroup"] != w["terminal_haplogroup"], (
        f"expected divergence, got {a['terminal_haplogroup']} both ways")


def test_wgs_semantics_descend_further_because_nothing_rules_out() -> None:
    """Ancestral evidence is what excludes a branch. Removing it does not
    make the caller cautious — it makes it unable to stop."""
    array_df, wgs_df = _one_lineage()
    a = Y.analyze_y_haplogroup(array_df)
    w = Y.analyze_y_haplogroup(wgs_df)
    assert len(w["haplogroup_path"].split(">")) > \
        len(a["haplogroup_path"].split(">"))


def test_wgs_semantics_destroy_the_ancestral_vote_across_the_tree() -> None:
    """The mechanism, measured directly over every node.

    An earlier version of this test asserted that the WGS walk reports
    `contradictions`. It did in one fixture and not in others — that is an
    emergent artifact of which markers happen to be derived, not the defect.
    The defect is that ancestral votes, which are the only thing that can
    RULE A BRANCH OUT, drop to zero.
    """
    array_df, wgs_df = _one_lineage()

    def total_votes(df):
        rsid_map, pos_map = Y._build_lookup(df)
        der = anc = 0

        def walk(node):
            nonlocal der, anc
            _, d, a, _, _ = Y._lookup(node, rsid_map, pos_map)
            der += d
            anc += a
            for child in (node.get("children") or []):
                walk(child)

        walk(Y.HAPLOGROUP_TREE)
        return der, anc

    a_der, a_anc = total_votes(array_df)
    w_der, w_anc = total_votes(wgs_df)
    assert a_anc > 0, "the array form must carry ancestral evidence"
    assert w_anc == 0, (
        f"WGS form still has {w_anc} ancestral votes; if reference-block "
        f"resolution now supplies them, this regression is fixed")
    assert w_der > 0, "derived evidence survives — only one side is lost"


def test_an_ancestral_marker_without_an_explicit_row_is_dropped() -> None:
    """The mechanism itself, isolated from the tree walk."""
    markers = _backbone_markers()[:6]
    node = {"markers": markers}
    rsid_map = {m[1]: (m[3] + m[3]) for m in markers}   # all ancestral
    status_all, _, n_anc_all, _, _ = Y._lookup(node, rsid_map, {})
    status_none, n_der, n_anc, _, _ = Y._lookup(node, {}, {})
    assert n_anc_all > 0, "ancestral votes are counted when rows exist"
    assert n_anc == 0 and n_der == 0, "and vanish entirely when they do not"
    assert status_none == "not_found"
    assert status_all != status_none


def test_the_position_fallback_cannot_rescue_a_grch38_callset() -> None:
    """The marker table is GRCh37 and no liftover exists, so the position
    fallback matches nothing on a GRCh38 file. Asserted on the module's own
    documented build rather than by guessing."""
    assert "GRCh37" in Y.__doc__
    import inspect
    src = inspect.getsource(Y)
    assert "liftover" not in src.lower() and "lift_over" not in src.lower()


@pytest.mark.parametrize("ratio", [3, 5, 8])
def test_the_divergence_is_not_an_artefact_of_one_fixture(ratio) -> None:
    array_df, wgs_df = _one_lineage(derived_every=ratio)
    a = Y.analyze_y_haplogroup(array_df)
    w = Y.analyze_y_haplogroup(wgs_df)
    assert (a["terminal_haplogroup"] != w["terminal_haplogroup"]
            or a["n_markers_confirmed"] != w["n_markers_confirmed"]), ratio
