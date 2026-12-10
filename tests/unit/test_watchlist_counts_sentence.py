# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The variant watch's counts line is a sentence with its noun (ledger E-412; found by the Opus check of the Neurodevelopment section, `neuro-section-check/REPORT.md` (f)).

THE DEFECT. `report/pages/clinical.py::_watchlist_html` printed "{n} uncertain and {m} conflicting in ClinVar.": two adjectives with nothing to modify, the same shape the check fixed in the new section. The line now
names what is counted ("1,204 variants of uncertain significance and 1 variant with conflicting classifications in ClinVar.") and agrees in number at 0, 1 and 2. SYNTHETIC counts only.
"""
from __future__ import annotations

import re

import pytest

from report.pages.clinical import _watchlist_html


def render(uncertain, conflicting):
    items = [{"gene": "GENE1", "chrom": "1", "pos": 100, "ref": "A", "alt": "G", "kind": "U", "stars": 1, "zygosity": "heterozygous"}]
    cv = {"watchlist": {"available": True, "n": uncertain + conflicting, "by_kind": {"uncertain": uncertain, "conflicting": conflicting}, "items": items, "note": ""}}
    return _watchlist_html(cv)


def counts_line(html):
    m = re.search(r'<p style="color:#8a94a3;font-size:\.88em">(.*?)\s*<strong>', html, re.S)
    assert m, html
    return m.group(1).strip()


@pytest.mark.parametrize("u, c, want", [
    (0, 0, "0 variants of uncertain significance and 0 variants with conflicting classifications in ClinVar."),
    (1, 1, "1 variant of uncertain significance and 1 variant with conflicting classifications in ClinVar."),
    (2, 2, "2 variants of uncertain significance and 2 variants with conflicting classifications in ClinVar."),
    (0, 2, "0 variants of uncertain significance and 2 variants with conflicting classifications in ClinVar."),
    (1, 0, "1 variant of uncertain significance and 0 variants with conflicting classifications in ClinVar."),
    (2, 1, "2 variants of uncertain significance and 1 variant with conflicting classifications in ClinVar."),
    (1204, 5071, "1,204 variants of uncertain significance and 5,071 variants with conflicting classifications in ClinVar."),
])
def test_the_counts_line_names_what_it_counts_and_agrees_in_number(u, c, want):
    assert counts_line(render(u, c)) == want


def test_the_old_adjective_only_wording_is_gone():
    html = render(3, 4)
    assert "uncertain and" not in html and "conflicting in ClinVar" not in html
