# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The model-grade line printed under a research value, on every surface (project, 2026-11-02).

One function builds the markup, so the wording, the size and the data attribute are the same on the category pages, the opportunity
page, the findings-first sheets, the modeled-total section and the economic analysis. The text itself comes from
`econ/qualification/grade_labels.py`, carried on each row as `model_grade` and into a result's context. The line is small but in the
page's body color, directly under the value, because a faint line under a bold figure is easy to miss on a laptop.
"""
from __future__ import annotations

import html as _html

from report import econ_anchor as _ea

#: the line's own style; `size` is the only part a surface changes (its sheets use px, its pages em)
BASE_STYLE = "font-weight:400;margin:2px 0 0"


def _mk(line: str, level: str, size: str) -> str:
    if not line:
        return ""
    return (f'<div class="model-grade" data-model-grade="{_html.escape(str(level or ""))}" '
            f'style="{BASE_STYLE};font-size:{size}">{_html.escape(str(line))}</div>')


def html_for_result(result: dict | None, size: str = ".84em", short: bool = False) -> str:
    """The line for a qualified result, read from its context; empty when the row carries none. `short` is the form for a narrow table
    cell (the level and the validation status); the full line is under every figure that has room for it."""
    ctx = (result or {}).get("context") or {}
    return _mk(ctx.get("model_grade_short") if short else ctx.get("model_grade"), ctx.get("model_grade_level"), size)


def html_for_row(row: dict | None, size: str = ".84em", short: bool = False) -> str:
    """The line for a modeled-total row, read from its `model_grade` record; empty when the row carries none."""
    rec = (row or {}).get("model_grade") or {}
    return _mk(rec.get("short") if short else rec.get("line"), rec.get("level"), size)


_LEVEL_WORDS = {"RESEARCH_GRADE": "Research grade", "RESEARCH_GRADE_UNVALIDATED": "Research grade, not externally validated",
                "DEVELOPMENTAL": "Developmental", "ANALYST_SCENARIO": "Analyst scenario", "RESEARCH_TIER": "Research tier"}


_VERDICT_WORDS = {"NO_COMPARATOR": "No published model of this decision found", "CROSS_CHECK_ONLY": "Cross-check only",
                  "RECOMPUTATION_ONLY": "Circular: inputs are the source's own outputs", "REPRODUCTION_ATTEMPTED": "Reproduction tried, not a pass"}


def _e(x) -> str:
    return _html.escape(str(x if x is not None else ""))


def _named_inputs(items: list) -> str:
    """Each input by its plain name, with the raw key the model carries it under."""
    return "; ".join(f'{_e(x["name"])} <span class="s">({_e(x["key"])})</span>' if x["name"] != x["key"] else _e(x["key"]) for x in items)


def _row(g: dict) -> str:
    """One row of the model-grade table: the label's own line, then what it rests on (every driver, not the first) and the checks."""
    held = ' <span class="er-badge">held</span>' if g.get("state") == "held" else ""
    if g.get("unsourced_drivers") is not None:
        rests = _named_inputs(g["unsourced_drivers"]) or "every driver sourced"
        sign = _named_inputs(g["sign_crossing"]) or "none"
        checks = "; ".join(x for x in (
            f'{len(g["costs_without_price_year"])} cost(s) without a price year' if g["costs_without_price_year"]
            else "every cost states its price year",
            "probabilistic sensitivity analysis run" if g["psa"] else "no probabilistic sensitivity analysis",
            f'{g["params_at_unrestated_2025_2026_prices"]} input(s) at unrestated 2025-2026 prices'
            if g["params_at_unrestated_2025_2026_prices"] else "") if x)
    elif g.get("assumed_inputs") is not None:
        rests = f'{g["assumed_inputs"]} of its {g["inputs"]} inputs are assumptions'
        sign, checks = "not analyzed (no one-way analysis)", "no probabilistic sensitivity analysis"
    else:
        rests, sign, checks = "not graded; see the validation record", "not analyzed", ""
    cmp_ = g.get("comparator")
    if cmp_:
        # the amounts are a published source's, quoted: marked as inputs so the parity audit does not look for them in the payload
        comparator = (f'<b>{_e(_VERDICT_WORDS.get(cmp_["verdict"], cmp_["verdict"]))}.</b> <span{_ea.INPUT}>{_e(cmp_["comparator"])}</span>'
                      f'<span class="s"><span{_ea.INPUT}>{_e(cmp_["why_not_a_validation"])}</span></span>')
    else:
        comparator = ("not searched: an analyst scenario, which has no model of its own to reproduce" if g.get("level") == "ANALYST_SCENARIO"
                      else "not searched for this row; see the validation record")
    formulas = (f'<code>{_e(g["formulas"])}</code><span class="s">{_e(g.get("review_text") or "")}</span>' if g.get("formulas")
                else "an analyst scenario built from the registry's inputs; see the registry")
    return (f'<tr><td><b>{_e(g.get("condition") or "")}</b>{held}<span class="s">{_e(g["line"])}</span></td>'
            f'<td>{_e(_LEVEL_WORDS.get(g["level"], g["level"]))}</td><td>{rests}</td><td>{sign}</td><td>{_e(checks)}</td>'
            f'<td>{comparator}</td><td>{formulas}</td></tr>')


def table_html(entries: list, table_class: str = "ev-t") -> str:
    """The model-grade table for some entries of the payload's `model_grades`: the record behind each one-line label, every unsourced
    input and every input whose range changes the sign of the result, under the plain name the page uses and the key the model carries it
    under. Empty when there are none."""
    if not entries:
        return ""
    head = ('<thead><tr><th style="width:19%">Model and the line printed under its figure</th><th style="width:7%">Grade</th>'
            '<th style="width:14%">Rests on (unsourced)</th><th style="width:10%">Result changes sign within</th>'
            '<th style="width:10%">Checks</th><th style="width:22%">Published comparator (searched 2026-11-02)</th>'
            '<th style="width:18%">Formulas, for review</th></tr></thead>')
    return f'<table class="{table_class}">{head}<tbody>' + "".join(_row(g) for g in entries) + '</tbody></table>'


INTRO = ("These are GenomeLens's own health-economic models, built from published inputs; each formula is in the code, named in the last "
         "column, for a health economist to read, and a sign-off is recorded in the program's formula-review record. "
         "Each research value carries one line under it saying what its model rests on. This is the record behind those lines: every "
         "unsourced input and every input whose range changes the sign of the result, under the plain name used on the page and the key "
         "the model carries it under. The rule is the program's research-grade rule. None of these models has been "
         "validated against observed outcomes.")
