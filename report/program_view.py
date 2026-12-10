# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The program view's page and its report section: a payer's budget impact, the value of information about adopting, and the public cohort as context. A formatter, and nothing else.

Every figure, label and sentence comes from `econ/program/program_view.py` (`view`, `page_text`, `short_status`, `shown_money`) and `econ/program/payer_budget.py`; this module lays them out and adds no number,
rounding or wording beyond its headings. Each figure's cell carries its key and column (`data-key`, `data-col`), so the page can be checked against the CSV built from the same rows. Two forms of the same blocks:

  - `render_program_view`: the whole page, a separate file a tool writes (`tools/release/build_program_view.py`), with the cohort part when an aggregate file is given.
  - `render_program_section`: the section of the comprehensive and the professional report (D3, the author, 2026-11-28), written by `report/assemble.py` under "Hypothetical, based on assumptions". It reads the view at
    its own inputs and no run: the section is the same in every report, has no cohort part (that needs a file a tool writes), and is never summed into a personal total or headline. It is laid out with the report's
    own classes and color tokens (a card like the commercial-cost section's, tables in a `tbl-wrap`, so that print fits every table to the page), not the standalone page's stylesheet, whose class names (`wrap`) and
    color tokens the report does not share.
"""
from __future__ import annotations

from collections.abc import Mapping
from dataclasses import dataclass
from pathlib import Path
from typing import Any

from econ.program import payer_budget as pb
from econ.program import program_view as pv
from report import econ_anchor as _ea
from report.formatting import CSS, _e
from report.program_sheet import SHEET_CSS

#: the standalone page's stylesheet
_CSS = SHEET_CSS + """
.ps table.dt td.t{text-align:left}
.ps table.dt th.n{text-align:right}
.ps .ctx{margin:8px 0;padding:10px 12px;border:1px solid var(--line2);background:var(--mint);max-width:90ch}
.ps .lim{margin:8px 0 14px;padding:10px 12px;border:1px solid var(--amber);background:var(--amber-bg);max-width:90ch}
.ps .lim p{margin:0 0 6px}
.ps .lim p:last-child{margin-bottom:0}
"""

#: the report section's stylesheet, in the report's own tokens (`--bg2`, `--bdr`, `--acc`, `--ora`, `--muted`), which follow its light, dark and print themes
_SECTION_CSS = """
.pv-section{background:var(--bg2);border:1px solid var(--bdr);border-left:4px solid var(--acc);border-radius:var(--r);padding:18px 22px;margin:20px 0}
.pv-section h2{font-size:18px;margin-bottom:6px}
.pv-section h3{font-size:14px;font-weight:700;color:var(--muted);text-transform:uppercase;letter-spacing:.6px;margin:18px 0 8px}
.pv-section h4{font-size:13.5px;margin:12px 0 4px}
.pv-section p{font-size:13.5px;margin:8px 0;max-width:90ch}
.pv-badge{display:inline-block;margin:2px 0 8px;padding:3px 10px;border:1px solid var(--ora);border-radius:3px;color:var(--ora);font-size:13px;font-weight:600;letter-spacing:.02em}
.pv-section .pv-stamp{font-size:13px;margin:6px 0 8px}
.pv-section .pv-stamp strong{color:var(--ora);letter-spacing:.02em}
.pv-section .pv-intro{font-size:13px;color:var(--muted)}
.pv-lim{margin:8px 0 14px;padding:10px 14px;border:1px solid var(--ora);border-radius:4px;background:var(--bg3)}
.pv-lim p{margin:0 0 6px}
.pv-lim p:last-child{margin-bottom:0}
.pv-tbl{width:100%;border-collapse:collapse;font-size:12.5px}
.pv-tbl th{text-align:left;padding:8px 10px;background:var(--bg3);color:var(--muted);font-size:11px;text-transform:uppercase;letter-spacing:.5px;border-bottom:1px solid var(--bdr)}
.pv-tbl th.n,.pv-tbl td.n{text-align:right;font-variant-numeric:tabular-nums}
.pv-tbl td{padding:7px 10px;border-bottom:1px solid var(--bdr);vertical-align:top}
.pv-tbl td.n{white-space:nowrap!important}
@media print{.pv-tbl th,.pv-tbl td{padding:3px 5px!important}.pv-tbl th{hyphens:none;overflow-wrap:normal}}
.pv-section .pv-src{font-size:12.5px;color:var(--muted)}
.pv-ctx{padding:10px 12px;border:1px solid var(--bdr);background:var(--bg3)}
"""


@dataclass(frozen=True)
class _Style:
    """The class names of one form: the standalone page's, or the report section's."""
    wrap: str
    table: str
    intro: str
    lim: str
    src: str
    ctx: str
    notes: str


_PAGE = _Style(wrap="wrap", table="dt", intro="intro", lim="lim", src="src", ctx="ctx", notes="notes")
_SECTION = _Style(wrap="tbl-wrap", table="pv-tbl", intro="pv-intro", lim="pv-lim", src="pv-src", ctx="pv-ctx", notes="pv-notes")


def _h(level: int, text: str, cls: str = "") -> str:
    attr = f' class="{cls}"' if cls else ""
    return f"<h{level}{attr}>{_e(text)}</h{level}>"


def _budget(v: Mapping[str, Any], sub: int, st: _Style) -> str:
    r = v["budget"]
    ys, share = r["years"], r["assay_share"]
    rows = [("Five-year net budget impact", pv.shown_money(r["net"]), "net"), ("Average per member per month, five years", pb.shown_cell(r["pmpm_average"], "pmpm"), "pmpm_average"),
            ("Per member per month in year 5", pb.shown_cell(ys[-1]["pmpm"], "pmpm"), "pmpm_year_5"),
            ("Members tested over five years", pb.shown_cell(v["members_tested_over_five_years"], pb.COUNT), "members_tested"),
            ("Share of the five-year spending that is the assay", "" if share is None else f"{share * 100:.0f}%", "assay_share")]
    cells = "".join(f'<tr><td class="t">{_e(k)}</td><td class="n" data-key="budget.{key}" data-col="value">{_e(val)}</td></tr>' for k, val, key in rows)
    scen = "".join(f'<tr><td class="t">{_e(s["label"])}</td><td class="n" data-key="scenario.{_e(s["key"])}.net" data-col="value">{_e(pv.shown_money(s["net"]))}</td>'
                   f'<td class="n" data-key="scenario.{_e(s["key"])}.pmpm_average" data-col="value">{_e(pb.shown_cell(s["pmpm_average"], "pmpm"))}</td></tr>'
                   for s in v["scenarios"])
    return (f'<div class="{st.wrap}"><table class="{st.table}"><colgroup><col style="width:60%"><col style="width:40%"></colgroup>'
            f'<tbody>{cells}</tbody></table></div>{_h(sub, "Scenarios")}<div class="{st.wrap}"><table class="{st.table}"><colgroup><col style="width:56%"><col style="width:22%">'
            '<col style="width:22%"></colgroup><thead><tr><th>Scenario</th><th class="n">Five-year net</th><th class="n">PMPM, average</th></tr></thead>'
            f'<tbody>{scen}</tbody></table></div>')


def _adoption(v: Mapping[str, Any], st: _Style) -> str:
    body = []
    for r in v["adoption"]:
        k = _e(r["key"])
        why = pv.short_status(r["status"])
        ub = r.get("evpi_upper_bound")
        bound = f"at most {pv.shown_money(ub)}" if ub is not None and r["evpi_per_cohort"] is None else ""
        if bound:
            why += (f": {bound} per cohort, from the precision of the printed probability (read as within {pv.PRINT_PRECISION:g} of the end; "
                    "an assumption)")
        pc = r.get("plan_value")
        body.append(
            f'<tr><td class="t">{_e(r["label"])}</td>'
            f'<td class="n" data-key="{k}" data-col="cost">{_e(pv.shown_money(r["incremental_cost"]))}</td>'
            f'<td class="n" data-key="{k}" data-col="qalys">{_e(f"{r["incremental_qalys"]:,.0f}")}</td>'
            f'<td class="n" data-key="{k}" data-col="probability">{_e(f"{r["probability"]:g}")}</td>'
            f'<td class="n" data-key="{k}" data-col="net_benefit">{_e(pv.shown_money(r["net_benefit"]))}</td>'
            f'<td class="n" data-key="{k}" data-col="voi">{_e(pv.shown_money(r["evpi_per_cohort"]))}</td>'
            f'<td class="n" data-key="{k}" data-col="plan_value">{_e(pv.shown_money(pc))}</td>'
            f'<td class="t" data-key="{k}" data-col="status">{_e(why)}</td></tr>')
    return (f'<div class="{st.wrap}"><table class="{st.table}"><colgroup><col style="width:20%"><col style="width:12%"><col style="width:7%"><col style="width:9%">'
            '<col style="width:12%"><col style="width:10%"><col style="width:10%"><col style="width:20%"></colgroup><thead><tr><th>Case</th>'
            f'<th class="n">Incremental cost per {_e(f"{int(v["cohort"]):,}")}</th><th class="n">QALYs</th><th class="n">Probability cost-effective</th>'
            '<th class="n">Net benefit</th><th class="n">Value of information</th><th class="n">For this plan</th><th>Why none</th></tr></thead>'
            f'<tbody>{"".join(body)}</tbody></table></div>'
            f'<p class="{st.src}">Dollars in {_e(v["price_year_of_the_value_of_information"])} USD, the source\'s. {_e(v["source"])}</p>')


def _context(ctx: Mapping[str, Any] | None, sub: int, st: _Style) -> str:
    if not ctx:
        return f'<p class="{st.intro}">No cohort aggregate was given, so this part is empty.</p>'
    cats = "".join(f'<tr><td class="t">{_e(c["label"])}</td><td class="n" data-key="category.{_e(c["label"])}" data-col="genomes">{_e(c["genomes"])} of {_e(c["of"])}</td></tr>'
                   for c in ctx["categories"])
    decs = "".join(f'<tr><td class="t">{_e(d["decision"])}</td><td class="n" data-key="decision.{_e(d["decision"])}" data-col="genomes">{_e(d["genomes"])} of {_e(d["of"])}</td></tr>'
                   for d in ctx["decisions"])
    return (f'<div class="{st.ctx}">{_e(ctx["says"])}</div>{_h(sub, "Categories of finding")}<div class="{st.wrap}"><table class="{st.table}"><tbody>{cats}</tbody></table></div>'
            f'{_h(sub, "Pharmacogenomic decisions")}<div class="{st.wrap}"><table class="{st.table}"><tbody>{decs}</tbody></table></div>')


def _limits(text: Mapping[str, Any], st: _Style) -> str:
    return f'<div class="{st.lim}">' + "".join(f"<p><strong>{_e(h)}.</strong> {_e(t)}</p>" for h, t in text["limits"]) + "</div>"


def _plan(text: Mapping[str, Any], st: _Style) -> str:
    rows = "".join(f'<tr><td class="t">{_e(r["label"])}</td><td class="n" data-key="plan.{_e(r["key"])}" data-col="value">{_e(r["shown"])}</td>'
                   f'<td class="t">{_e(r["tier"])}: {_e(r["basis"])}</td></tr>' for r in text["plan"])
    return (f'<div class="{st.wrap}"><table class="{st.table}"><colgroup><col style="width:46%"><col style="width:18%"><col style="width:36%"></colgroup>'
            '<thead><tr><th>Input</th><th class="n">Value</th><th>Basis</th></tr></thead>'
            f'<tbody>{rows}</tbody></table></div>')


def _blocks(v: Mapping[str, Any], text: Mapping[str, Any], top: int, st: _Style, *, with_cohort: bool, sec_cls: str) -> list[str]:
    """The blocks after the title, badge and introduction; `top` is the heading level of a numbered part (2 on the page, 3 in a report section)."""
    notes = "".join(f"{_h(top + 1, h)}<p>{_e(p)}</p>" for h, p in text["notes"])
    blocks = [_h(top, "What this is, and what it is not", sec_cls), _limits(text, st),
              _h(top, "The plan's own assumptions", sec_cls), _plan(text, st),
              _h(top, "1. Budget impact", sec_cls), _budget(v, top + 1, st),
              _h(top, "2. The value of information about adopting the program", sec_cls), _adoption(v, st)]
    if with_cohort:
        blocks += [_h(top, "3. The 50 public genomes, as context", sec_cls), _context(v["cohort_context"], top + 1, st)]
    blocks += [_h(top, "Notes", sec_cls) + f'<div class="{st.notes}">{notes}</div>', f'<p class="{st.src}">Source of the published figures: {_e(text["source"])}</p>']
    return blocks


def render_program_view(overrides: Mapping[str, Any] | None = None, cohort_aggregate: Path | str | None = None) -> str:
    """The whole page for the plan's inputs (the defaults when none are given)."""
    v = pv.view(dict(overrides) if overrides else None, cohort_aggregate)
    text = pv.page_text(v)
    parts = [f'<h1 class="head">{_e(text["title"])}</h1>', f'<div class="badge">{_e(text["label"])}</div>', f'<p class="intro">{_e(text["intro"])}</p>',
             *_blocks(v, text, 2, _PAGE, with_cohort=True, sec_cls="sec")]
    return ('<!DOCTYPE html><html lang="en"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1">'
            f'<title>{_e(text["title"])}</title><style>{CSS}{_CSS}</style></head><body><main class="ps">{"".join(parts)}</main></body></html>')


def render_program_section() -> str:
    """The report's section (comprehensive and professional modes): the view at the plan's default inputs, with no cohort part, under its own heading and badge.

    It takes no argument and reads no run, so it is the same in every report. The `<style>` is marked `data-section-only`, so a page built from the main report
    (`pipeline/common.py::_build_consolidated_econ_page`) leaves it out with the section.

    FOR THE ECONOMICS PARITY AUDIT (`tools/audit/econ_parity.py`) the section is a separate, unsummed illustration: the `<section>` is marked as one (`econ_anchor.ILLUSTRATIVE`, the
    mark a cohort or payer model carries) and holds the badge "HYPOTHETICAL:" in its own visible text, which is what the audit requires before it accepts a figure that is no canonical
    result of the person's economics. Its dollar figures are therefore neither anchored to the person's entities nor held to them, and no entity is anchored to it: it feeds no total."""
    v = pv.view(None, None)
    text = pv.page_text(v, cohort_part=False)
    stamp_head, stamp_text = text["stamp"]
    inner = [_h(2, text["title"]), f'<div class="pv-badge">{_e(text["label"])}</div>',
             f'<p class="pv-stamp"><strong>{_e(stamp_head)}</strong> {_e(stamp_text)}</p>', f'<p class="pv-intro">{_e(text["intro"])}</p>',
             *_blocks(v, text, 3, _SECTION, with_cohort=False, sec_cls="")]
    return (f'<style data-section-only="program-view">{_SECTION_CSS}</style>'
            f'<section class="pv-section" id="program-view"{_ea.ILLUSTRATIVE}>{"".join(inner)}</section>')


__all__ = ["render_program_section", "render_program_view"]
