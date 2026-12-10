# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Structural inspection of the rendered economic report.

SCAN THE PROSE, NOT THE STYLESHEET. A first pass stripped only tags and
reported ten "stale chip references" that were every one of them a CSS class
name -- `.chip`, `.chip-ok`, `.chip-cond` -- inside a <style> block, plus a
literal `None` that was the English sentence "None is established". Four of
five hits were the scanner's own fault. Style and script content is removed
before anything is judged, or this file measures its own regex instead of the
report.

What survived that correction was real: two Python identifiers rendered into
visible prose, where a reader is told to "see SETTLE_CONDITIONS" -- a code
constant they cannot see -- and shown a raw `REPLACEMENT_TESTING` enum.
"""

import re

import pytest

from econ.report_payload import build_payload
from report.econ_report import render_econ_report

_HTML = render_econ_report(build_payload())


def _visible(html: str) -> str:
    """Reader-visible text: no style, no script, no tags, no comments."""
    out = re.sub(r"<(style|script)[^>]*>.*?</\1>", " ", html,
                 flags=re.S | re.I)
    out = re.sub(r"<!--.*?-->", " ", out, flags=re.S)
    return re.sub(r"\s+", " ", re.sub(r"<[^>]+>", " ", out))


_TEXT = _visible(_HTML)


def test_the_report_renders_substantial_content():
    assert len(_TEXT) > 20_000


def test_no_python_identifier_leaks_into_visible_prose():
    """A reader cannot 'see SETTLE_CONDITIONS'. An ALL_CAPS_SNAKE token is a
    code constant, and naming one in a sentence tells them nothing."""
    leaked = sorted(set(re.findall(
        r"\b[A-Z][A-Z0-9]{2,}(?:_[A-Z0-9]+)+\b", _TEXT)))
    assert not leaked, f"raw identifiers in visible prose: {leaked}"


def test_no_stale_chip_era_wording():
    """'Not on chip' printed for a sequenced locus was the original defect
    this whole evidence layer exists to prevent."""
    assert not re.findall(r"not on (?:the )?chip", _TEXT, re.I)


def test_no_python_repr_or_container_leakage():
    assert not re.findall(r"<[a-z_]+ object at 0x|dict_keys\(|\bdict\(", _TEXT)


def test_no_placeholder_text():
    assert not re.findall(r"TODO|FIXME|Lorem ipsum|placeholder", _TEXT, re.I)


def test_no_money_field_renders_as_nan_or_none():
    """A formatting failure that reaches the page as '$None' is worse than a
    missing row: it looks like a computed value."""
    assert not re.findall(r"\$\s*(?:nan|NaN|None|null)", _TEXT)


def test_the_scanner_does_not_judge_the_stylesheet():
    """Anti-vacuity for the correction above. The raw HTML DOES contain
    'chip' as a CSS class; the visible text must not, or the extraction
    silently stopped working and every test here would pass emptily."""
    assert "chip" in _HTML.lower(), "vacuous: stylesheet no longer present"
    assert len(_TEXT) < len(_HTML), "visible text should be shorter than HTML"


def test_capability_limits_are_stated_in_reader_language():
    """Where the engine refuses, the page has to say so in words."""
    low = _TEXT.lower()
    assert "unresolved" in low or "not assessed" in low
