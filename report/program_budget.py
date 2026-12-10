# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The Tier 1 panel's budget-impact page. A formatter, and nothing else.

Status: used by tools only; not on the production path (`validation/production_reachability.json`).

Every figure, label and sentence comes from `econ/program/payer_budget.py` (`run`, `input_rows`, `year_rows`, `scenarios`, `page_text`);
this module lays them out and adds no number, rounding or wording beyond its headings. Each figure's cell carries its key and column
(`data-key`, `data-col`), so the page can be checked against the CSV built from the same rows (`tests/unit/test_payer_budget_a12.py`).
It is a separate file a tool writes (`tools/release/build_tier1_panel_budget.py`), never part of a run or a personal report.
"""
from __future__ import annotations

from collections.abc import Mapping
from typing import Any

from econ.program import payer_budget as pb
from report.formatting import CSS, _e
from report.program_sheet import SHEET_CSS

_CSS = SHEET_CSS + """
.ps .tier{display:inline-block;padding:1px 7px;border-radius:3px;font-size:11.5px;font-weight:600;letter-spacing:.02em}
.ps .tier.published{color:var(--ok);background:var(--ok-bg)}
.ps .tier.derived{color:var(--teal-d);background:var(--mint)}
.ps .tier.assumption{color:var(--amber);background:var(--amber-bg)}
.ps tr.chg td{background:var(--amber-bg)}
.ps .neutral{margin:8px 0;padding:10px 12px;border:1px solid var(--line2);background:var(--mint);max-width:90ch}
.ps table.dt td.t{text-align:left}
.ps table.dt th.n{text-align:right}
.ps table.dt col.nm{width:34%} .ps table.dt col.yr{width:11%}
"""


def _summary(r: Mapping[str, Any]) -> str:
    ys, np_, be = r["years"], r["neutral_price"], r["break_even_offset"]
    share = r["assay_share"]
    rows = [("Five-year net budget impact", pb.shown_cell(r["net"], pb.USD), "net"),
            ("Average per member per month, five years", pb.shown_cell(r["pmpm_average"], "pmpm"), "pmpm_average"),
            ("Per member per month in year 5", pb.shown_cell(ys[-1]["pmpm"], "pmpm"), "pmpm_year_5"),
            ("Share of the five-year spending that is the assay", "" if share is None else f"{share * 100:.0f}%", "assay_share")]
    cells = "".join(f'<tr><td>{_e(k)}</td><td class="n" data-key="summary.{key}" data-col="value">{_e(v)}</td></tr>'
                    for k, v, key in rows)
    return (f'<div class="wrap"><table class="dt"><colgroup><col style="width:60%"><col style="width:40%"></colgroup>'
            f'<tbody>{cells}</tbody></table></div>'
            f'<div class="neutral" data-key="neutral_price" data-col="text"><strong>The budget-neutral test price.</strong> '
            f'{_e(np_["text"])}<span class="rn">{_e(np_["label"])}. {_e(np_["kind"])}.</span></div>'
            f'<div class="neutral" data-key="break_even_offset" data-col="text"><strong>The offset that breaks even.</strong> '
            f'{_e(be["text"])}</div>')


def _inputs_tables(r: Mapping[str, Any]) -> str:
    rows = pb.input_rows(r)
    parts = []
    for section in pb.SECTIONS:
        mine = [x for x in rows if x["group"] == section]
        body = []
        for x in mine:
            k = _e(x["key"])
            rng = f'<span class="rn">source range {_e(x["range_shown"])}</span>' if x["range_shown"] else ""
            src = _e(x["source"]) + (f'<span class="rn">{_e(x["where"])}</span>' if x["where"] else "")
            if x["unit"] == pb.USD and x["usd2020"] != "":
                src += f'<span class="rn">printed as USD {_e(f"{float(x['usd2020']):,.0f}")} in 2020</span>'
            note = f'<span class="rn">{_e(x["note"])}</span>' if x["note"] else ""
            body.append(f'<tr class="{"chg" if x["changed"] else ""}"><td class="t">{_e(x["label"])}{note}</td>'
                        f'<td class="n" data-key="{k}" data-col="used">{_e(x["shown"])}'
                        + (f'<span class="rn">default {_e(x["default_shown"])}</span>' if x["changed"] else "") + '</td>'
                        f'<td class="t" data-key="{k}" data-col="tier"><span class="tier {x["tier"]}">{_e(x["tier"])}</span></td>'
                        f'<td class="t">{src}{rng}</td></tr>')
        parts.append(f'<h3>{_e(section)}</h3><div class="wrap"><table class="dt"><colgroup><col class="nm"><col style="width:16%">'
                     f'<col style="width:11%"><col style="width:39%"></colgroup><thead><tr><th>Input</th><th class="n">Used</th><th>Tier</th>'
                     f'<th>Where it comes from</th></tr></thead><tbody>{"".join(body)}</tbody></table></div>')
    return "".join(parts)


def _years_table(r: Mapping[str, Any]) -> str:
    head = "".join(f'<th class="n">Year {y}</th>' for y in range(1, pb.YEARS + 1)) + '<th class="n">Five years</th>'
    body = []
    for row in pb.year_rows(r):
        k, u = _e(row["key"]), row["unit"]
        cells = "".join(f'<td class="n" data-key="{k}" data-col="y{i}">{_e(pb.shown_cell(v, u))}</td>'
                        for i, v in enumerate(row["values"], start=1))
        tot = f'<td class="n" data-key="{k}" data-col="total">{_e(pb.shown_cell(row["total"], u))}</td>'
        body.append(f'<tr><td class="t">{_e(row["label"])}</td>{cells}{tot}</tr>')
    return (f'<div class="wrap"><table class="dt"><colgroup><col class="nm">{"<col class=\'yr\'>" * (pb.YEARS + 1)}</colgroup>'
            f'<thead><tr><th>Undiscounted, in {r["price_year"]} dollars</th>{head}</tr></thead><tbody>{"".join(body)}</tbody></table></div>')


def _scenario_table(overrides: Mapping[str, Any] | None) -> str:
    body = []
    for s in pb.scenarios(overrides):
        k = _e(s["key"])
        body.append(f'<tr><td class="t">{_e(s["label"])}</td>'
                    f'<td class="n" data-key="{k}.net" data-col="value">{_e(pb.shown_cell(s["net"], pb.USD))}</td>'
                    f'<td class="n" data-key="{k}.change" data-col="value">{_e(pb.shown_cell(s["change"], pb.USD))}</td>'
                    f'<td class="n" data-key="{k}.pmpm_year_5" data-col="value">{_e(pb.shown_cell(s["pmpm_year_5"], "pmpm"))}</td>'
                    f'<td class="n" data-key="{k}.pmpm_average" data-col="value">{_e(pb.shown_cell(s["pmpm_average"], "pmpm"))}</td>'
                    f'<td class="n" data-key="{k}.tests" data-col="value">{_e(pb.shown_cell(s["tests"], pb.COUNT))}</td></tr>')
    return ('<div class="wrap"><table class="dt"><colgroup><col class="nm"><col style="width:14%"><col style="width:14%">'
            '<col style="width:13%"><col style="width:13%"><col style="width:12%"></colgroup><thead><tr><th>Scenario</th>'
            '<th class="n">Five-year net</th><th class="n">Change from the base</th><th class="n">PMPM, year 5</th>'
            '<th class="n">PMPM, average</th><th class="n">Members tested</th>'
            f'</tr></thead><tbody>{"".join(body)}</tbody></table></div>')


def render_program_budget(overrides: Mapping[str, Any] | None = None) -> str:
    """The whole page for the plan's inputs (the defaults when none are given)."""
    r = pb.run(overrides)
    text = pb.page_text(r)
    notes = "".join(f"<h3>{_e(h)}</h3><p>{_e(p)}</p>" for h, p in text["notes"])
    parts = [f'<h1 class="head">{_e(text["title"])}</h1>',
             f'<div class="badge">{_e(text["label"])}</div> <div class="badge">{_e(text["not_pricing_advice"].capitalize())}</div>',
             f'<p class="intro">{_e(text["intro"])}</p>',
             '<h2 class="sec">The result</h2>', _summary(r),
             '<h2 class="sec">Year by year</h2>', _years_table(r),
             '<h2 class="sec">Scenarios</h2>', _scenario_table(overrides),
             '<h2 class="sec">The inputs, uptake first</h2>', _inputs_tables(r),
             f'<h2 class="sec">Notes</h2><div class="notes">{notes}</div>',
             f'<p class="src">Source of the published figures: {_e(text["source"])}</p>']
    return ('<!DOCTYPE html><html lang="en"><head><meta charset="utf-8">'
            '<meta name="viewport" content="width=device-width,initial-scale=1">'
            f'<title>{_e(text["title"])}</title><style>{CSS}{_CSS}</style></head>'
            f'<body><main class="ps">{"".join(parts)}</main></body></html>')


__all__ = ["render_program_budget"]
