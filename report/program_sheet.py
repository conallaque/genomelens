# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The Tier 1 panel program sheet as a page. A formatter, and nothing else.

Every figure, label and sentence comes from `econ/program/tier1_panel.py` (`rows`, `page_text`); this module lays them
out and adds no number or rounding, and no wording beyond its headings. Each figure's cells carry its key (`data-key`), so
the page can be checked against the CSV built from the same rows (`tests/unit/test_tier1_panel_sheet_a6.py`). It is a separate
file a tool writes (`tools/release/build_tier1_panel_sheet.py`), never part of a run or a personal report.
"""
from __future__ import annotations

from econ.program import tier1_panel as tp
from report.formatting import CSS, _e

_SHEET_CSS = """
.ps{max-width:1180px;margin:0 auto;padding:24px 16px 40px}
.ps .badge{display:inline-block;margin:6px 0 10px;padding:3px 10px;border:1px solid var(--amber);border-radius:3px;
  color:var(--amber);background:var(--amber-bg);font-size:13px;font-weight:600;letter-spacing:.02em}
.ps .wrap{overflow-x:auto;margin:6px 0 18px}
.ps table.dt{width:100%;table-layout:fixed;font-size:13px}
.ps table.dt td,.ps table.dt th{overflow-wrap:anywhere;vertical-align:top}
.ps table.dt td.n{white-space:normal}
.ps table.dt col.fig{width:27%} .ps table.dt col.val{width:15%} .ps table.dt col.rng{width:17%}
.ps table.dt col.now{width:13%} .ps table.dt col.src{width:28%}
.ps .rn{display:block;margin-top:3px;color:var(--ink2);font-size:12px}
.ps .der{color:var(--teal-d)}
.ps .notes h3{margin:16px 0 4px;font-size:15px}
.ps .notes p{margin:0 0 8px;max-width:90ch}
.ps .src{margin-top:24px;padding-top:10px;border-top:1px solid var(--line2);color:var(--ink2);font-size:12.5px}
@media (max-width:760px){.ps table.dt{min-width:720px}}
"""

#: the sheet's styling, shared by the budget page (`report/program_budget.py`)
SHEET_CSS = _SHEET_CSS


def _source_cell(r: dict) -> str:
    if r["basis"] == tp.DERIVED:
        return (f'<span class="der">Derived: {_e(r["arithmetic"])}.</span>'
                f'<span class="rn">From {_e(r["where_in_source"])}.</span>')
    if r["unit"] != tp.TEXT and r["wording"]:          # the source's own words for a printed figure
        return f'{_e(r["where_in_source"])}<span class="rn">&ldquo;{_e(r["wording"])}&rdquo;</span>'
    return _e(r["where_in_source"])


def _table(rows: list[dict], price_year: int) -> str:
    head = ('<colgroup><col class="fig"><col class="val"><col class="rng"><col class="now"><col class="src"></colgroup>'
            '<thead><tr><th>Figure</th><th>As the source prints it (2020 USD)</th><th>Interval or range</th>'
            f'<th>In {price_year} dollars</th><th>Where it is printed, or how it is derived</th></tr></thead>')
    body = []
    for r in rows:
        k = _e(r["key"])
        note = f'<span class="rn">{_e(r["note"])}</span>' if r["note"] else ""
        now = _e(r[f"shown_{price_year}"])
        now_rng = r[f"range_{price_year}"]
        if now_rng:
            now += f'<span class="rn">{_e(now_rng)}</span>'
        if r["unit"] == tp.TEXT:            # wording, not a number: one cell across the three value columns
            values = f'<td colspan="3" data-key="{k}" data-col="shown">{_e(r["shown"])}</td>'
        else:
            values = (f'<td class="n" data-key="{k}" data-col="shown">{_e(r["shown"])}</td>'
                      f'<td class="n" data-key="{k}" data-col="range">{_e(r["range_shown"])}</td>'
                      f'<td class="n" data-key="{k}" data-col="restated">{now}</td>')
        body.append(f'<tr><td>{_e(r["label"])}{note}</td>{values}<td>{_source_cell(r)}</td></tr>')
    return f'<div class="wrap"><table class="dt">{head}<tbody>{"".join(body)}</tbody></table></div>'


def render_program_sheet(test_prices=()) -> str:
    """The whole page. `test_prices` (2020 USD) adds age-30 rows at those assay prices."""
    text = tp.page_text()
    py = text["price_year"]
    rows = [r for r in tp.rows(test_prices) if r["on_page"] == "yes"]
    parts = [f'<h1 class="head">{_e(text["title"])}</h1>', f'<div class="badge">{_e(text["label"])}</div>',
             f'<p class="intro">{_e(text["intro"])}</p>']
    for section in tp.SECTIONS:
        mine = [r for r in rows if r["section"] == section]
        if mine:
            parts += [f'<h2 class="sec">{_e(section)}</h2>', _table(mine, py)]
    notes = "".join(f"<h3>{_e(h)}</h3><p>{_e(p)}</p>" for h, p in text["notes"])
    parts += [f'<h2 class="sec">Notes</h2><div class="notes">{notes}</div>',
              f'<p class="src">Source: {_e(text["source"])}</p>']
    return ('<!DOCTYPE html><html lang="en"><head><meta charset="utf-8">'
            '<meta name="viewport" content="width=device-width,initial-scale=1">'
            f'<title>{_e(text["title"])}</title><style>{CSS}{_SHEET_CSS}</style></head>'
            f'<body><main class="ps">{"".join(parts)}</main></body></html>')


__all__ = ["render_program_sheet"]
