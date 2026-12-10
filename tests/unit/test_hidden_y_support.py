# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The Y haplogroup table shows what stands behind each node's "Confirmed", and the branches whose markers disagree (hidden value HV-53; the project's ruling of 2026-11-29). SYNTHETIC results only."""
from __future__ import annotations

import re

from report.pages.haplogroups import build_ydna_html


def _text(html: str) -> str:
    return re.sub(r"\s+", " ", re.sub(r"<[^>]+>", " ", html))


def _node(hg, snp, **over):
    n = {"haplogroup": hg, "snp_name": snp, "rsids": [], "pos": 1000, "description": "", "snp_status": "confirmed", "found_genotype": "C",
         "n_derived": 2, "n_ancestral": 0, "n_unresolved_markers": 1, "n_withheld": 0, "withheld_markers": []}
    n.update(over)
    return n


def test_each_node_prints_its_derived_ancestral_unread_and_withheld_counts_and_the_counts_carry_a_provenance_label():
    y = {"status": "resolved", "terminal_haplogroup": "R1a", "path": [_node("R", "M207"), _node("R1a", "M420", n_derived=1, n_ancestral=1, n_withheld=2, withheld_markers=["M64.2", "M87"])],
         "contradictions": []}
    text = _text(build_ydna_html(y))
    assert "2 derived, 0 ancestral, 1 unread" in text and "1 derived, 1 ancestral, 1 unread, 2 withheld (M64.2, M87)" in text
    assert "Calculated from published data" in text and "Markers that disagree" not in text


def test_the_branches_whose_markers_disagree_are_named_under_the_table():
    y = {"status": "under_resolved", "terminal_haplogroup": "R1b1a1b1a1a2", "path": [_node("R1b1a1b1a1a2", "P312")], "contradictions": ["R1b1a1b1a1a2b"]}
    text = _text(build_ydna_html(y))
    assert "Markers that disagree: at R1b1a1b1a1a2b some defining markers read derived and others ancestral" in text


def test_the_caller_puts_the_withheld_markers_on_the_node():
    from ancestry import y_haplogroup as Y
    e = Y._make_entry({"haplogroup": "R1a", "snp_name": "M420", "markers": [("M420", None, 1)], "withheld_markers": ["M64.2", "M87"]}, "derived", 1, 0, ["A"])
    assert e["n_withheld"] == 2 and e["withheld_markers"] == ["M64.2", "M87"]
