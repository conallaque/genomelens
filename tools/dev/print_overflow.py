# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Which tables, and which other boxes, are wider than the printable width of the report's PDF.

Layer: outside the product (developer tooling). External review, 2026-11-24 (P1-1): the PDF of the synthetic chip's report clipped the rightmost
column of the brain-development table, and 40 of the report's tables in all, because a table wider than the page sat in a `.tbl-wrap` with
`overflow-x:auto`, which shows a scrollbar on a screen and cuts the table off on paper. This tool loads a report in Playwright's Chromium with print
media, a viewport as wide as the PDF's printable width, and every <details> opened (the PDF prints them open), and lists every table that is wider than
the box it sits in or than the page, every other box wider than the page, and every rsID or PMID that is broken across two lines (R8-13).

    python -m tools.dev.print_overflow REPORT.html [--width 688] [--json OUT.json]    exits 1 when anything overflows

The printable width is A4 (794 CSS px at 96 dpi) less the 14 mm side margins `core/pdf_export.html_to_pdf_playwright` prints with: about 688 px."""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

#: A4 is 210 mm; at 96 dpi 794 px. The PDF prints with 14 mm side margins (core/pdf_export.html_to_pdf_playwright): 794 - 2 x 53 = 688.
PRINT_WIDTH_PX = 688

_JS = r"""
() => {
  document.querySelectorAll('details').forEach(d => d.setAttribute('open', ''));
  const vw = document.documentElement.clientWidth;
  const sec = (el) => { for (let e = el; e; e = e.parentElement) if (e.id) return e.id; return ''; };
  const tables = [];
  for (const t of document.querySelectorAll('table')) {
    const w = t.getBoundingClientRect();
    const wrap = t.closest('.tbl-wrap, .sx-rs-scroll') || t.parentElement;
    const wr = wrap.getBoundingClientRect();
    const clipped = (t.scrollWidth > wrap.clientWidth + 1) || (w.right > wr.right + 1);
    if (clipped || w.right > vw + 1 || w.width > vw + 1) {
      const heads = [...t.querySelectorAll('thead th, tr:first-child th')].map(x => x.textContent.trim().slice(0, 28));
      tables.push({section: sec(t), table_class: t.className, wrap_class: wrap.className, overflow_x: getComputedStyle(wrap).overflowX,
                   table_px: Math.round(w.width), wrap_px: Math.round(wr.width), columns: heads.length, heads: heads.slice(0, 8)});
    }
  }
  const wide = [];
  for (const el of document.querySelectorAll('body *')) {
    if (el.closest('table')) continue;
    const r = el.getBoundingClientRect();
    if (r.width > vw + 1 && r.height > 0) wide.push({tag: el.tagName, id: el.id, section: sec(el), width_px: Math.round(r.width)});
    if (wide.length > 30) break;
  }
  // an identifier a reader would copy (an rsID, the digits of a PMID) laid out on more than one line: it was broken inside
  const ids = {total: 0, split: []};
  const pattern = /\brs\d{4,}\b|(?<=PMID:\s?)\d{5,}\b/g;
  const walker = document.createTreeWalker(document.body, NodeFilter.SHOW_TEXT);
  for (let n = walker.nextNode(); n; n = walker.nextNode()) {
    const host = n.parentElement;
    if (!host || host.closest('script, style, noscript, template')) continue;
    for (const m of n.nodeValue.matchAll(pattern)) {
      const range = document.createRange();
      range.setStart(n, m.index);
      range.setEnd(n, m.index + m[0].length);
      const lines = new Set([...range.getClientRects()].filter(r => r.width > 0).map(r => Math.round(r.top / 4)));
      if (lines.size === 0) continue;
      ids.total += 1;
      if (lines.size > 1 && ids.split.length < 60) {
        const table = host.closest('table');
        ids.split.push({text: m[0], section: sec(host), table_class: table ? table.className : ''});
      }
    }
  }
  return {viewport_px: vw, tables, wide_boxes: wide, identifiers: ids};
}
"""


def measure(html: str | Path, width: int = PRINT_WIDTH_PX) -> dict:
    """The overflow of one report page at the PDF's printable width: `{"viewport_px", "tables": [...], "wide_boxes": [...]}`.

    `html` is a path to a file, or the markup itself. Raises RuntimeError where Playwright or its Chromium is not installed."""
    try:
        from playwright.sync_api import sync_playwright
    except ImportError as e:      # pragma: no cover
        raise RuntimeError("Playwright is not installed") from e
    import tempfile
    text = html if isinstance(html, str) and "<" in html[:200] else None
    with tempfile.TemporaryDirectory() as td:
        path = Path(td) / "page.html" if text is not None else Path(html).resolve()
        if text is not None:
            path.write_text(text, encoding="utf-8")
        with sync_playwright() as pw:
            try:
                browser = pw.chromium.launch()
            except Exception as e:      # pragma: no cover  (no browser binary on this machine)
                raise RuntimeError(f"Chromium is not available: {e}") from e
            page = browser.new_page(viewport={"width": width, "height": 1000})
            page.emulate_media(media="print")
            page.goto(path.as_uri(), wait_until="load")
            page.wait_for_timeout(200)
            result = page.evaluate(_JS)
            browser.close()
    return result


def describe(res: dict) -> str:
    lines = [f"viewport {res['viewport_px']} px: {len(res['tables'])} table(s) wider than their box or the page, "
             f"{len(res['wide_boxes'])} other wide box(es)"]
    for t in res["tables"]:
        lines.append(f"  #{t['section'] or '(none)'} table.{t['table_class'] or '-'}: {t['table_px']} px in a {t['wrap_px']} px box "
                     f"(overflow-x:{t['overflow_x']}), {t['columns']} columns {t['heads']}")
    lines += [f"  box {b}" for b in res["wide_boxes"][:10]]
    ids = res.get("identifiers") or {"total": 0, "split": []}
    lines.append(f"{ids['total']} identifier(s) (rsIDs, PMIDs) measured: {len(ids['split'])} broken across lines")
    lines += [f"  {i['text']} in {('table.' + i['table_class']) if i['table_class'] else 'a table'} (#{i['section'] or '(none)'})" for i in ids["split"][:10]]
    return "\n".join(lines)


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("report")
    ap.add_argument("--width", type=int, default=PRINT_WIDTH_PX)
    ap.add_argument("--json")
    args = ap.parse_args(argv)
    res = measure(Path(args.report), args.width)
    print(describe(res))
    if args.json:
        Path(args.json).write_text(json.dumps(res, indent=1))
    return 1 if (res["tables"] or res["wide_boxes"] or res["identifiers"]["split"]) else 0


if __name__ == "__main__":
    sys.exit(main())
