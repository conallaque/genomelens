# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The warning line at the top of every local-AI interpretation block (ledger E-985; the author, 12-09: "Yes, both").

Layer: L0 foundation. One constant and its HTML line. The renderers put `warning_html()` at the top of each AI block's header (the category
"AI Interpretation" boxes, the executive summary, the cross-category section, the per-module notes, the batched interpretation), always
outside the AI-written text, which is never edited, filtered or wrapped. The narrative page's header is written by `report/narrative.py`, a
protected AI-text path, so `core/artifact_emission.py::emit_text` puts the line into that header when the page is written, the way it puts
the research-use statement on every page (`core/use_statement.py`, E-983).
"""
from __future__ import annotations

import re

#: The exact warning.
AI_WARNING = "Local AI interpretation: unverified, may contradict this report's findings; never use it for medical decisions."

_NARR_HEADER = '<header class="narr-header">'
_BATCHED_OPEN = re.compile(r'^\s*<div class="bi"[^>]*>')


def warning_html() -> str:
    """The warning as one line of HTML, for the top of an AI block's header."""
    return ('<div class="ai-warn" role="note" style="font-size:.85em;font-weight:600;line-height:1.4;margin:0 0 6px">'
            f"{AI_WARNING}</div>")


def add_to_batched(fragment: str) -> str:
    """The batched interpretation fragment with the warning as the first thing inside its outer block."""
    if not fragment or AI_WARNING in fragment:
        return fragment
    m = _BATCHED_OPEN.match(fragment)
    return fragment[:m.end()] + warning_html() + fragment[m.end():] if m else warning_html() + fragment


def add_to_narrative(html: str) -> str:
    """The narrative page with the warning at the top of its header; any other text unchanged."""
    if not html or _NARR_HEADER not in html or AI_WARNING in html:
        return html
    return html.replace(_NARR_HEADER, _NARR_HEADER + warning_html(), 1)
