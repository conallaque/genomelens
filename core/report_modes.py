# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The report modes: their names, the default and the line each states on a cover (external review, 2026-11-24, P1-4).

Layer: L0 (no imports from the program). `report/assemble.py` holds the sections of each mode (`REPORT_MODES`); the command line, the PDF
cover and the run index need only the names and the one line, so they read them here rather than load the report builder."""
from __future__ import annotations

import re

#: summary (5 to 10 pages), professional (20 to 40), comprehensive (every section: the report as it was before modes)
MODES = ("summary", "professional", "comprehensive")
DEFAULT_MODE = "comprehensive"

#: what the cover says of a mode that does not hold every section, so nobody reads a summary as the whole analysis
NOTES = {"summary": ("Summary report: the comprehensive report holds every section, and the economics are on the economics page "
                     "(economics.html)."),
         "professional": "Professional report: the comprehensive report holds every section."}

_PAGE_LINE = re.compile(r'<div class="hdr-mode" id="report-mode"><strong>(.*?)</strong></div>', re.S)


def note_of_page(html: str) -> str:
    """The mode line a report page carries (`report.assemble._mode_line`), or "" for the comprehensive report."""
    m = _PAGE_LINE.search(html or "")
    return m.group(1).strip() if m else ""
