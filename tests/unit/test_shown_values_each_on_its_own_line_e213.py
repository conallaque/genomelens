# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""E-213: a finding's shown values print one per line, so a second value never runs into the end of the first.

The projected list renders a row's shown values as spans after its HYPOTHETICAL line. Inline spans ran together on the page
("...(90% CI -4.1 to 1.8)Calculated from published data"); each span is now `display:block`, like the HYPOTHETICAL line itself.
SYNTHETIC inputs only.
"""
from __future__ import annotations

import re

from core import provenance_labels as pl
from report.components.provenance_label import shown_values_html

TWO = [{"label": pl.PUBLISHED, "basis": "A trial, PMID 1", "text": "LDL-C difference -1.1 mg/dL (90% CI -4.1 to 1.8)"},
       {"label": pl.CALCULATED_FROM_PUBLISHED, "basis": "the model", "text": "about $4.22 per event"}]


def _top_level_tags(html: str, tag: str) -> list[str]:
    """The opening tags of the top-level `tag` elements of `html` (depth 0), in order."""
    out, depth = [], 0
    for m in re.finditer(rf"<(/?){tag}\b[^>]*>", html):
        if m.group(1):
            depth -= 1
        else:
            if depth == 0:
                out.append(m.group(0))
            depth += 1
    return out


def test_every_shown_value_span_is_a_line_of_its_own():
    out = shown_values_html(TWO, tag="span")
    tops = _top_level_tags(out, "span")
    assert len(tops) == 2, tops
    assert all("display:block" in t for t in tops), tops


def test_the_two_values_no_longer_run_together_as_text():
    out = shown_values_html(TWO, tag="span")
    # the end of the first value and the label of the second are separated by a block boundary, not glued inline
    i = out.index("to 1.8)")
    j = out.index(pl.CALCULATED_FROM_PUBLISHED)
    between = out[i:j]
    assert "</span>" in between and "display:block" in between


def test_the_div_form_is_unchanged():
    out = shown_values_html(TWO)
    assert 'style="margin:4px 0"' in out and "display:block" not in out
