# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The main report's model-audit appendix (project, Phase 9): audits that describe GenomeLens's models, not the person.

Layer: L3 presentation. `render_model_audit_appendix(entries)` renders the audit entries of the research result
(`econ/adapters/rows.py::AuditEntry`, built by the audit adapters in `econ/adapters/`) as the last section of the main report,
after Methodology, titled "Appendix: model audit (describes GenomeLens's models, not you)". It computes nothing: every count is
the entry's own figure, computed by its adapter from the audit module's tables (never copied from a docstring).

Counts use plain classes and need no economic scope. A dollar figure of an audit sits in its own container marked
`report/econ_anchor.py::MODEL_AUDIT` with the badge "MODEL AUDIT:" inside it (a population figure carries "POPULATION TESTING
STRATEGY:" as well), and it is in the price year, which the entry checked when it was built. No `econ-*` class is used. Long
tables are collapsible. An audit that did not run is listed with its reason.
"""
from __future__ import annotations

import html as _html
from collections.abc import Callable, Mapping, Sequence
from typing import Any

from report import econ_anchor as _ea

TITLE = "Appendix: model audit (describes GenomeLens's models, not you)"
SECTION_ID = "model-audit-appendix"
BADGE = "MODEL AUDIT:"
POPULATION_BADGE = "POPULATION TESTING STRATEGY:"

CSS = """
.ma-section{margin:26px 0 10px;padding-top:12px;border-top:2px solid #e3e7ec}.ma-section h2{font-size:1.25em;margin:0 0 4px}
.ma-intro{color:#48545f;font-size:.88em;margin:4px 0 10px}.ma-entry{border:1px solid #e3e7ec;border-radius:8px;padding:10px 13px;
 margin:10px 0;background:#fbfcfd}.ma-entry h3{font-size:1em;margin:0 0 4px;color:#12467a}.ma-sum{font-size:.88em;color:#33404d}
.ma-figs{margin:6px 0;padding-left:18px}.ma-figs li{font-size:.84em;color:#33404d}.ma-usd{font-size:.84em;margin:3px 0}
.ma-t{border-collapse:collapse;width:100%;font-size:.78em;margin-top:6px}.ma-t th,.ma-t td{border-bottom:1px solid #eef1f4;
 padding:4px 6px;text-align:left;vertical-align:top}.ma-t th{background:#f4f6f8}.ma-nc{font-size:.84em;color:#8a6100}
.ma-meta{font-size:.76em;color:var(--dim,#66707c);margin-top:4px}
"""


def _e(x: Any) -> str:
    return _html.escape(str(x if x is not None else ""))


def _count(v: Any) -> str:
    return f"{int(v):,}" if float(v) == int(v) else f"{float(v):,.2f}"


def _plain(x: Any) -> str:
    return "" if x is None else str(x)


def _figures_html(figures: Sequence[Mapping[str, Any]], txt: Callable[[Any], str] = _plain) -> str:
    from core.format import money
    plain, usd = [], []
    for f in figures:
        kind, label, v = f.get("kind"), _e(txt(f.get("label"))), f.get("value")
        if kind == "count":
            plain.append(f"<li>{label}: {_count(v)}</li>")
        elif kind == "share":
            plain.append(f"<li>{label}: {float(v) * 100:.1f} percent</li>")
        else:
            badge = BADGE + (f" {POPULATION_BADGE}" if kind == "usd_population" else "")
            usd.append(f'<div class="ma-usd"{_ea.MODEL_AUDIT}><b>{badge}</b> {label}: {_e(money(v))} '
                       f'({_e(f.get("price_year"))} dollars; model level, not your value)</div>')
    return (f'<ul class="ma-figs">{"".join(plain)}</ul>' if plain else "") + "".join(usd)


def _table_html(t: Mapping[str, Any] | None, txt: Callable[[Any], str] = _plain) -> str:
    if not t:
        return ""
    head = "".join(f"<th>{_e(txt(c))}</th>" for c in t.get("columns") or ())
    body = "".join("<tr>" + "".join(f"<td>{_e(txt(c))}</td>" for c in row) + "</tr>" for row in t.get("rows") or ())
    table = f'<table class="ma-t"><thead><tr>{head}</tr></thead><tbody>{body}</tbody></table>'
    n = len(t.get("rows") or ())
    caption = _e(txt(t.get("caption") or ""))
    if t.get("collapsible", True):
        return f'<details><summary>{caption} Show the table ({n} rows).</summary>{table}</details>'
    return f'<div class="ma-sum">{caption}</div>{table}'


def entry_html(e: Mapping[str, Any], *, public: bool = False) -> str:
    """One audit entry: its title, summary, figures and table, or its reason when it did not run. In the public form every text
    it prints goes through `public_text` (no module or file name, and no engine identifier, key or constant), and no module is
    named."""
    txt: Callable[[Any], str] = _plain
    if public:
        from report.pages.economics.research_models import public_text
        txt = public_text
    if e.get("status") != "computed":
        word = "Not computed" if e.get("status") == "not_computed" else "Not applicable"
        return (f'<div class="ma-entry"><h3>{_e(txt(e.get("title")))}</h3>'
                f'<div class="ma-nc">{word}: {_e(txt(e.get("reason")))}</div>'
                + ("" if public else f'<div class="ma-meta">modules: {_e(", ".join(e.get("modules") or ()))}</div>')
                + '</div>')
    meta = f'{_e(txt(e.get("scope")))}' + ("" if public else f' &middot; audit: {_e(e.get("source_module"))}')
    return (f'<div class="ma-entry"><h3>{_e(txt(e.get("title")))}</h3><div class="ma-sum">{_e(txt(e.get("summary")))}</div>'
            f'{_figures_html(e.get("figures") or (), txt)}{_table_html(e.get("table"), txt)}'
            f'<div class="ma-meta">{meta}</div></div>')


INTRO = ("How GenomeLens's economic models are built and checked. These audits are not findings about you, and none of them "
         "changes a figure in this report.")


def render_model_audit_appendix(entries: Sequence[Mapping[str, Any]] | None, *, public: bool = False) -> str:
    """The appendix section, or "" when the run carries no audit entry."""
    if not entries:
        return ""
    return (f'<style>{CSS}</style><section class="ma-section" id="{SECTION_ID}"><h2>{_e(TITLE)}</h2>'
            f'<p class="ma-intro">{_e(INTRO)}</p>'
            + "".join(entry_html(e, public=public) for e in entries) + '</section>')
