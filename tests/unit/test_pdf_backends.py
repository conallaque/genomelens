# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""PDF backends must fall through, not fail on the first miss.

`--pdf-desktop` was a broken feature on this machine: WeasyPrint imports fine
and then raises at render time because Pango is absent, so a truthy
`weasyprint_available()` was treated as a working backend and the export
stopped there. A report that cannot become a PDF because of a system library
is a broken feature, not a missing dependency.
"""

from __future__ import annotations

import inspect

from core import pdf_export as px


def test_a_chromium_backend_exists_and_is_in_the_chain():
    """Chrome is already installed on a normal Mac and needs no setup, unlike
    Homebrew Pango or a Playwright browser download."""
    assert hasattr(px, "chrome_available")
    assert hasattr(px, "html_to_pdf_chrome")
    src = inspect.getsource(px.smart_html_to_pdf)
    assert "chrome_available" in src
    assert "html_to_pdf_chrome" in src


def test_the_chain_tries_every_backend_rather_than_the_first_available():
    """The defect: an available-but-broken backend must not end the attempt."""
    src = inspect.getsource(px.smart_html_to_pdf)
    for name in ("weasyprint", "playwright", "chrome"):
        assert name in src, name
    # A loop with an existence check, not an if/elif that commits to one.
    assert "for name, ok, fn in" in src
    assert "pdf_path.exists()" in src


def test_backend_availability_includes_chrome():
    assert "chrome_available" in inspect.getsource(px.pdf_backend_available)


def test_chrome_binary_probe_is_safe_when_absent(monkeypatch):
    """No browser installed must return "" rather than raise."""
    monkeypatch.setattr(px, "_CHROME_CANDIDATES", ())
    monkeypatch.setattr(px.shutil if hasattr(px, "shutil") else px,
                        "__name__", "x", raising=False)
    import shutil
    monkeypatch.setattr(shutil, "which", lambda _n: None)
    assert px.chrome_binary() == ""
    assert px.chrome_available() is False


def test_chrome_export_reports_a_missing_input_instead_of_crashing(tmp_path):
    msg = px.html_to_pdf_chrome(tmp_path / "absent.html", tmp_path / "o.pdf")
    assert "not found" in msg.lower() or "no chromium" in msg.lower()


def test_the_failure_message_names_every_repair():
    """When nothing works, the message has to say what to install."""
    src = inspect.getsource(px.smart_html_to_pdf)
    assert "brew install pango" in src
    assert "playwright install chromium" in src
    assert "Chrome" in src
