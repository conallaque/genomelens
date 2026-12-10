# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""RC7 H-10: the variant watch printed its first 200 rows and pointed to a side file for the rest. The project's rule is that nothing computed is
hidden: every row is printed, in pages of 200, and the heading states the total. SYNTHETIC rows -- NOT A REAL PERSON.
"""
from __future__ import annotations

import re

from report.pages.clinical import _watchlist_html


def _cv(n: int) -> dict:
    items = [{"gene": f"G{i}", "chrom": "1", "pos": 1000 + i, "ref": "A", "alt": "G", "kind": "U" if i % 3 else "C", "stars": 1,
              "zygosity": "heterozygous"} for i in range(n)]
    by = {"uncertain": sum(1 for h in items if h["kind"] == "U"), "conflicting": sum(1 for h in items if h["kind"] == "C")}
    return {"watchlist": {"available": True, "n": n, "by_kind": by, "items": items, "note": "Not actionable."}}


def test_every_row_is_printed_in_pages_of_200():
    h = _watchlist_html(_cv(450))
    assert h.count("<td>G") == 450 and all(f"<td>G{i}</td>" in h for i in (0, 199, 200, 449))
    assert "variant_watch.json" not in h and "Show the first" not in h
    assert re.findall(r"Rows (\d+) to (\d+) of 450", h) == [("1", "200"), ("201", "400"), ("401", "450")]
    assert "(450)" in h and "All 450 are listed" in h


def test_a_short_list_is_one_page():
    h = _watchlist_html(_cv(7))
    assert h.count("<td>G") == 7 and re.findall(r"Rows (\d+) to (\d+) of 7", h) == [("1", "7")]
