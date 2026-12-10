# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The evidence statement that heads a page whose lines are genotype-led and carry no grade of their own (external review, 2026-11-24, P0-3).

Layer: L3 presentation. The nutrition page (`wellness/nutrition.py`) writes genotype-led diet lines ("FTO AT: better response to a lower-carb
diet") with no evidence tier per line, and the program's own record says genotype-based diet advice changed neither behavior nor weight in
randomized trials (`econ.totals.modeled_total.NO_CHANGE_IN_CARE`: Food4Me and DIETFITS). The banner grades the page's genotype-led lines with the
report-wide hierarchy (`core.evidence_hierarchy`), from that record, and says what stands on guidelines instead. It adds a block; no line of the
page changes."""
from __future__ import annotations

import re
from html import escape as _esc

from core import evidence_hierarchy as eh

#: a gene the nutrition page's genotype-led diet lines rest on, whose entry in the program's record is the diet-trial statement
DIET_RECORD_GENE = "FTO"


def nutrition_banner() -> str:
    """The grade of the nutrition page's genotype-led lines, from the program's record of what the diet trials found."""
    from econ.totals.modeled_total import NO_CHANGE_IN_CARE
    reason, pmids = NO_CHANGE_IN_CARE[DIET_RECORD_GENE]
    grade = eh.Grade(eh.OBSERVATIONAL, "the program's evidence record: no guideline-supported action",
                     "the program's record of the diet trials: " + reason)
    return ('<div class="evi-banner" data-rec="page" style="margin:14px 0;padding:10px 14px;border:1px solid currentColor;'
            'border-radius:8px;font-size:.92em">'
            f'{eh.badge_html(grade)}<strong>How to read the genotype-led lines on this page.</strong> They are graded '
            f'{_esc(eh.OBSERVATIONAL.phrase)}: {_esc(eh.OBSERVATIONAL.meaning)} The program\'s own record: {_esc(reason)} '
            f'({_esc("; ".join(pmids))}). The general advice (the Mediterranean pattern, fiber, hydration) rests on its own '
            'guidelines, not on your genotype.</div>')


def with_nutrition_banner(html: str) -> str:
    """`html` (the finished nutrition page) with the banner before its first heading, or after `<body>` when it has none."""
    if not html or 'class="evi-banner"' in html:
        return html
    banner = nutrition_banner()
    m = re.search(r"<h1\b", html)
    if m:
        return html[:m.start()] + banner + html[m.start():]
    m = re.search(r"<body[^>]*>", html)
    return html[:m.end()] + banner + html[m.end():] if m else banner + html


#: THE ONE LINE AT THE HEAD OF A PAGE WHOSE LINES RECORD NO EVIDENCE TIER (the coordinator's ruling of 2026-11-25, on the review's P0-3). The life-stage playbook, the
#: exercise page, the wellness section, the environmental optimization section, the holistic synthesis, the longevity plan and the personalized plan are general
#: lifestyle guidance. The program records no evidence tier for their lines, so none is invented, and "Cannot assess" is not printed on each of them (it means
#: the input does not cover a finding, which is not what is true of these lines). The page says once what they are, and where the graded lines are.
LIFESTYLE_LINE = ("These are general lifestyle guidance with no evidence grade; the graded lines are in the report's recommendation list.")

#: the sections of the main report (by id) and the pages (by file name) that carry the line: a test requires every one to, and nothing else to carry it
UNGRADED_SECTIONS = ("life-stage-playbook", "wellness", "environmental-optimization", "holistic-synthesis")
UNGRADED_PAGES = ("exercise.html", "longevity.html", "personalized_plan.html")


def lifestyle_line() -> str:
    return (f'<p class="evi-lifestyle" data-rec="page" data-evidence-note="ungraded" style="margin:8px 0 12px;font-size:.9em">'
            f'<strong>{_esc(LIFESTYLE_LINE)}</strong></p>')


def with_lifestyle_line(html: str) -> str:
    """`html` (a section or a finished page) with the line right after its first heading, or at its start when it has none; "" stays ""."""
    if not html or not html.strip() or 'class="evi-lifestyle"' in html:
        return html
    line = lifestyle_line()
    m = re.search(r"</h[12]>", html)
    if m:
        return html[:m.end()] + line + html[m.end():]
    m = re.search(r"<body[^>]*>", html)
    return html[:m.end()] + line + html[m.end():] if m else line + html
