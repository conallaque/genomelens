# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Keyboard access to the boxes of a page that scroll sideways (E25, ledger E-325), and a main landmark on every page (E-326).

A wide table sits in a box with `overflow-x:auto` (`.tbl-wrap`, an inline `overflow-x:auto` div, `.vk-tablewrap`). A mouse scrolls it; a keyboard reaches it only if the box can take focus, which a scrolling
box does by default in some browsers and not in others (Safari), and axe-core's `scrollable-region-focusable` (WCAG 2.1.1, level A) fails every such box that has no focusable content. The page builders that
write these boxes are in a dozen modules owned by different lanes, so the attribute is added once, in the finished page, where `report.reader_text.reader_text` already passes every page the pipeline writes.

`tabindex="0"` goes on each box that scrolls sideways and has none. A box that does not overflow on a given screen gets a tab stop it does not need; the page cannot know the screen, and the alternative (a script
that measures) is one the reports do not carry. The box keeps no role and no name: a region with the same name 75 times would fail axe's `landmark-unique`. `report_css.py` draws the focus ring.
"""
from __future__ import annotations

import re

#: an opening `<div ...>` whose class names a scroller, or whose inline style makes it one
_DIV = re.compile(r"<div(?P<attrs>(?:\s[^<>]*?)?)(?P<close>/?)>")
_SCROLLER_CLASS = re.compile(r"""\bclass\s*=\s*["'][^"']*\b(?:tbl-wrap|vk-tablewrap|sx-rs-scroll)\b[^"']*["']""")
_SCROLLER_STYLE = re.compile(r"""\bstyle\s*=\s*["'][^"']*overflow(?:-x)?\s*:\s*(?:auto|scroll)""")


def focusable_scrollers(html: str) -> str:
    """The page with `tabindex="0"` added to every `<div>` that scrolls sideways and has no `tabindex` of its own."""
    if not html or "<div" not in html:
        return html

    def add(m: re.Match) -> str:
        attrs = m.group("attrs")
        if "tabindex" in attrs or not (_SCROLLER_CLASS.search(attrs) or _SCROLLER_STYLE.search(attrs)):
            return m.group(0)
        return f'<div{attrs} tabindex="0"{m.group("close")}>'

    return _DIV.sub(add, html)


#: E-326 (Lane E's handover to Lane F, 2026-11-28): of the 20 other pages a comprehensive run writes, 16 had no `<main>`, so a screen-reader
#: user could not jump to the content and axe's `landmark-one-main` and `region` rules failed on each. The pages are written by about 30
#: modules with skeletons of their own (ledger E-326), so the landmark is added here, once, where every page passes: a page that has no
#: `<main>` gets one around the whole of its body. It adds no text and no style (no stylesheet of these pages selects `body >` a child,
#: which a wrapper would break), and a page that already has its landmark is left exactly as it is.
_BODY_OPEN = re.compile(r"<body\b[^>]*>", re.I)
_HAS_MAIN = re.compile(r"<main\b", re.I)


def main_landmark(html: str) -> str:
    """The page with its body wrapped in `<main>`, when it has a body and no `<main>` of its own."""
    if not html or _HAS_MAIN.search(html):
        return html
    m = _BODY_OPEN.search(html)
    end = html.lower().rfind("</body>")
    if not m or end < m.end():
        return html
    return html[:m.end()] + '<main id="page-main">' + html[m.end():end] + "</main>" + html[end:]


#: E-454: the economics editions and the ancient-DNA page skipped heading levels (an `<h3>` box directly under a sheet's `<h1>`, an `<h4>` under
#: an `<h2>`; 16 places on a comprehensive run), so a screen reader's outline jumped and axe's `heading-order` failed. Each printed sheet of an
#: edition keeps its own `<h1>` on purpose (the sheet's title, and what its PDF outline shows), and the page stylesheets select headings by
#: tag (`h1.head`, `.ed-box h3`), so the tag stays: a heading that skips a level gets the level it should have as `aria-level`, which is what
#: assistive technology reads. It adds no text and no style; a page whose headings never skip is left exactly as it is.
_HEADING = re.compile(r"<h([1-6])\b([^>]*)>", re.I)
_SKIP_BLOCK = re.compile(r"<(script|style)\b.*?</\1\s*>", re.I | re.S)


def heading_levels(html: str) -> str:
    """The page with `aria-level` on every heading that skips a level, set to one below the heading before it."""
    if not html or "<h" not in html.lower():
        return html
    blocked = [(m.start(), m.end()) for m in _SKIP_BLOCK.finditer(html)]
    prev = 0
    out, last = [], 0
    for m in _HEADING.finditer(html):
        if any(a <= m.start() < b for a, b in blocked):
            continue
        level, attrs = int(m.group(1)), m.group(2)
        if "aria-level" in attrs.lower():
            prev = int(re.search(r"aria-level\s*=\s*[\"']?(\d)", attrs, re.I).group(1))
            continue
        if prev and level > prev + 1:
            out.append(html[last:m.end() - 1] + f' aria-level="{prev + 1}">')
            last = m.end()
            prev += 1
        else:
            prev = level
    if not out:
        return html
    return "".join(out) + html[last:]
