# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""E-454: a heading that skips a level gets the level it should have as `aria-level`; its tag (which the stylesheets select) and its text stay.

Each printed sheet of an economics edition keeps its own h1; an h3 box directly under it is read as level 2. Applied at the write boundary
(`report.reader_text.reader_text` -> `report.accessibility.heading_levels`)."""
from __future__ import annotations

import re

from report.accessibility import heading_levels
from report.reader_text import reader_text


def _levels(h):
    return [int(m.group(2) or m.group(1)) for m in re.finditer(r'<h([1-6])\b(?:[^>]*aria-level="(\d)")?[^>]*>', h)]


def test_a_skipped_level_is_given_as_aria_level_and_nothing_else_changes():
    page = '<h1 class="head">Sheet</h1><div class="ed-box"><h3>Box</h3><h4>Under it</h4></div><h2>Next</h2><h4>Skip</h4>'
    out = heading_levels(page)
    assert out == ('<h1 class="head">Sheet</h1><div class="ed-box"><h3 aria-level="2">Box</h3><h4 aria-level="3">Under it</h4></div>'
                   '<h2>Next</h2><h4 aria-level="3">Skip</h4>')
    assert _levels(out) == [1, 2, 3, 2, 3]
    assert re.sub(r' aria-level="\d"', "", out) == page


def test_each_printed_sheet_keeps_its_h1_and_a_clean_page_is_untouched():
    two_sheets = "<h1>One</h1><h2>a</h2><h1>Two</h1><h3>b</h3>"
    assert heading_levels(two_sheets) == '<h1>One</h1><h2>a</h2><h1>Two</h1><h3 aria-level="2">b</h3>'
    clean = "<h1>T</h1><h2>a</h2><h3>b</h3><h2>c</h2>"
    assert heading_levels(clean) == clean
    assert heading_levels("<style>h3{x}</style><h1>T</h1><script>'<h4>'</script><h2>a</h2>") == \
        "<style>h3{x}</style><h1>T</h1><script>'<h4>'</script><h2>a</h2>"


def test_the_write_boundary_applies_it():
    assert 'aria-level="2"' in reader_text("<html><body><h1>T</h1><h3>b</h3></body></html>")
