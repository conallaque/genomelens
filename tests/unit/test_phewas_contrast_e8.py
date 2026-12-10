# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""E8 (contrast leftovers, the review's P1-2): the phewas renderer writes no fixed amber and gives its light callout its own text color.

The marker-only note under a trait wrote `color:#a06800` inline (3.6:1 on the dark card), and the "How to read this" callout has a fixed light
background (#fff8e6) with the page's theme text color, which in dark mode is light gray on pale yellow (2.9:1). The note takes the amber theme token and
the callout a fixed dark text color to go with its fixed light background. Reads the renderer's source and the rendered callout in Chromium."""
from __future__ import annotations

import re
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]


def test_the_phewas_renderer_writes_no_fixed_amber_and_gives_its_light_callout_its_own_text_color():
    src = (ROOT / "report" / "pages" / "polygenic.py").read_text(encoding="utf-8")
    assert "color:#a06800" not in src and "color:var(--ora)" in src
    callout = re.search(r'<div class="phewas-intro" style="([^"]*)"', src).group(1)
    assert "background:#fff8e6" in callout and re.search(r"(?<![-\w])color:#[0-9a-f]{6}", callout), callout
