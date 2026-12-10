# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""E27 (ledger E-327, the ranking's B7: "print tagging" was untested): the exported PDF is tagged and has an outline.

The PDFs the program exported had no structure tree (`/StructTreeRoot`), no document language (`/Lang`) and no outline: a 122-page comprehensive report with no bookmark in it, and nothing a screen reader
could navigate by. Playwright's `page.pdf` takes `tagged` and `outline` (1.42 and later) and headless Chrome has `--export-tagged-pdf` and `--generate-pdf-document-outline`; both backends now ask for them.
A tagged PDF has the same pages: the test prints one document both ways and compares. WeasyPrint is tried first by `smart_html_to_pdf` and does not run where this was made (Pango is missing), so its
backend is unchanged and untested here. Skipped without Playwright's Chromium, Chrome or PyMuPDF (AGPL, so not a default dependency). Synthetic inputs only.
"""
from __future__ import annotations

import contextlib
import io
import tempfile
from pathlib import Path

import pytest

fitz = pytest.importorskip("fitz")

with contextlib.redirect_stdout(io.StringIO()):
    from core import pdf_export as pe

HTML = ("<!DOCTYPE html><html lang='en'><head><meta charset='utf-8'><title>Probe report</title></head><body>"
        "<h1>Probe report</h1><p>Intro.</p><h2>Section Alpha</h2><p>Alpha text.</p><h2>Section Beta</h2><p>Beta text.</p></body></html>")


@pytest.fixture()
def source(tmp_path) -> Path:
    path = tmp_path / "probe.html"
    path.write_text(HTML, encoding="utf-8")
    return path


def _facts(pdf: Path) -> dict:
    doc = fitz.open(pdf)
    catalog = doc.pdf_catalog()
    return {"pages": len(doc), "tree": doc.xref_get_key(catalog, "StructTreeRoot")[0] != "null",
            "marked": "Marked true" in str(doc.xref_get_key(catalog, "MarkInfo")[1]), "lang": doc.xref_get_key(catalog, "Lang")[1],
            "outline": [title for _level, title, _page in doc.get_toc()]}


def _chromium():
    try:
        from playwright.sync_api import sync_playwright
    except ImportError:
        pytest.skip("Playwright is not installed")
    pw = sync_playwright().start()
    try:
        return pw, pw.chromium.launch()
    except Exception as e:      # no browser binary on this machine
        pw.stop()
        pytest.skip(f"Chromium is not available: {e}")


def test_the_playwright_backend_writes_a_tagged_pdf_with_an_outline_and_a_language(source, tmp_path):
    out = tmp_path / "playwright.pdf"
    with contextlib.redirect_stdout(io.StringIO()):
        message = pe.html_to_pdf_playwright(source, out)
    assert out.exists(), message
    facts = _facts(out)
    assert facts["tree"] and facts["marked"] and facts["lang"] == "en", facts
    assert {"Section Alpha", "Section Beta"} <= set(facts["outline"]), facts["outline"]


def test_the_chrome_backend_does_too(source, tmp_path):
    if not pe.chrome_binary():
        pytest.skip("no Chrome-based browser on this machine")
    out = tmp_path / "chrome.pdf"
    message = pe.html_to_pdf_chrome(source, out)
    assert out.exists(), message
    facts = _facts(out)
    assert facts["tree"] and facts["marked"] and facts["lang"] == "en", facts
    assert {"Section Alpha", "Section Beta"} <= set(facts["outline"]), facts["outline"]


def test_the_control_without_the_options_has_no_structure_and_the_options_change_no_page(source):
    """Non-vacuity: the same document printed the old way has no tree, no language and no outline; tagging does not move a page."""
    pw, browser = _chromium()
    try:
        page = browser.new_page()
        page.goto(source.as_uri(), wait_until="load")
        with tempfile.TemporaryDirectory() as td:
            old, new = Path(td) / "old.pdf", Path(td) / "new.pdf"
            page.pdf(path=str(old), format="A4")
            page.pdf(path=str(new), format="A4", **pe._accessible_pdf_options(page))
            before, after = _facts(old), _facts(new)
    finally:
        browser.close()
        pw.stop()
    assert not before["tree"] and not before["marked"] and not before["outline"], before
    assert after["tree"] and after["outline"] and after["pages"] == before["pages"], (before, after)


class _Page:
    """A stand-in for a Playwright page: `pdf` takes only the parameters it is given."""

    def __init__(self, *params: str):
        namespace: dict = {}
        exec(f"def pdf(self, path, format=None, {''.join(p + '=False, ' for p in params)}): pass", namespace)    # a signature to inspect, nothing is run
        self.pdf = namespace["pdf"].__get__(self)


@pytest.mark.parametrize("params, asked", [
    (("tagged", "outline"), {"tagged": True, "outline": True}),
    (("outline",), {"outline": True}),
    ((), {}),
])
def test_only_the_options_the_installed_playwright_takes_are_asked_for(params, asked):
    assert pe._accessible_pdf_options(_Page(*params)) == asked


def test_both_playwright_calls_and_the_chrome_command_ask_for_them():
    import inspect
    source = inspect.getsource(pe.html_to_pdf_playwright)
    assert source.count("**_accessible_pdf_options(page)") == 2, "the self-paginated call and the A4 call"
    chrome = inspect.getsource(pe.html_to_pdf_chrome)
    assert "--export-tagged-pdf" in chrome and "--generate-pdf-document-outline" in chrome
