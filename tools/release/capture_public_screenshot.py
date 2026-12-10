# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Capture a real screenshot of the canonical economics section.

NOT A MOCKUP, and that distinction is the entire point of the artifact. This
renders the actual generated report.html in a real browser and crops to the
`#canonical-economics` element, so what a reader sees on the landing page is
the same pixels a reader would get by opening the committed report themselves.

Refuses rather than producing a placeholder: if the section is missing, or the
rendered element carries no canonical figure, there is nothing honest to
publish and a blank or partial image would be worse than no image.
"""
from __future__ import annotations
# Restructure Phase 6: `tools.capture_public_screenshot` (the old name) is an alias of this module; registering it before anything else
# runs keeps an import of the old name that happens while this module loads (an import cycle) working as before.
import sys as _sys  # noqa: E402
if __name__ != "__main__" and "tools" in _sys.modules:   # as a script it stays a separate copy, as before
    _sys.modules["tools.capture_public_screenshot"] = _sys.modules[__name__]
    setattr(_sys.modules["tools"], "capture_public_screenshot", _sys.modules[__name__])

import argparse
import re
import sys
from pathlib import Path


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--report", required=True, help="path to report.html")
    ap.add_argument("--out", required=True, help="output PNG path")
    ap.add_argument("--selector", default="#canonical-economics")
    a = ap.parse_args()

    report = Path(a.report).expanduser().resolve()
    if not report.exists():
        print(f"no such report: {report}", file=sys.stderr)
        return 2

    html = report.read_text(encoding="utf-8", errors="replace")
    if 'id="canonical-economics"' not in html:
        print("report carries no canonical economics section; refusing to "
              "capture a screenshot that would not show the primary result",
              file=sys.stderr)
        return 3
    # Never publish a crop of someone's filesystem.
    if re.search(r"/Users/[A-Za-z0-9_.-]+", html) or Path.home().name in html:
        print("report carries local identity; refusing to capture",
              file=sys.stderr)
        return 4

    try:
        from playwright.sync_api import sync_playwright
    except ImportError:
        print("playwright not installed", file=sys.stderr)
        return 5

    out = Path(a.out).expanduser()
    out.parent.mkdir(parents=True, exist_ok=True)

    with sync_playwright() as pw:
        browser = pw.chromium.launch()
        page = browser.new_page(viewport={"width": 1180, "height": 900},
                                device_scale_factor=2)
        page.goto(report.as_uri(), wait_until="load")
        el = page.query_selector(a.selector)
        if el is None:
            browser.close()
            print(f"selector {a.selector} not found in rendered DOM",
                  file=sys.stderr)
            return 6
        text = (el.inner_text() or "").strip()
        low = text.lower()
        # Check for the QUANTITY, not one spelling of its label. The first
        # version of this guard matched the literal "net monetary benefit" and
        # began refusing the moment the label was corrected to
        # "Reference-case NMB (pooled)" -- a stale guard blocking correct
        # output. What must be true is that a currency figure and an NMB label
        # of some form are both present.
        has_label = ("net monetary benefit" in low
                     or "reference-case nmb" in low
                     or "canonical expected nmb" in low)
        has_money = bool(re.search(r"\$\s?[\d,]+", text))
        if not (has_label and has_money):
            browser.close()
            print("rendered section shows no NMB figure "
                  f"(label={has_label}, money={has_money}); refusing",
                  file=sys.stderr)
            return 7
        el.screenshot(path=str(out))
        browser.close()

    size = out.stat().st_size
    if size < 8_000:
        print(f"captured image is implausibly small ({size} B); refusing",
              file=sys.stderr)
        return 8
    print(f"captured {out} ({size / 1024:.0f} KB) from {report.name}")
    print("rendered text begins: " + " ".join(text.split())[:160])
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
