# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""A pharmacogenomic value withheld on demonstrated evidence is replaced by the source's own printed result, labeled `Published` (HV-13).

The project's ruling of 2026-11-29 ("fix ALL hidden values that are calculated") reversed "NO AMOUNT FOR A WITHHELD VALUE" for the source's
figures, and ruling (b) keeps the program's own amount out: a known-wrong number shows the source's value instead. Two pathways are refused:
CYP3A5 (a measured null: Shuker 2016) and CYP2D6 (an estimand that denotes two decisions: the registered value is invalid as constructed).
The page prints, beside each, what the source prints, its citation, what it covers and why the program's own figure is not shown.
"""
from __future__ import annotations

import html as _html
import re

import pandas as pd

from econ import health_economics as he
from econ.pathways.pgx.pgx_value_qualification import (
    PRINTED_RESULTS,
    QUALIFICATION,
    economic_value_must_be_refused,
    printed_result,
)
from report.pages.economics.tables import _pgx_qualification_html

PM = "Poor Metabolizer (PM)"


def _text(h: str) -> str:
    return _html.unescape(re.sub(r"\s+", " ", re.sub(r"<[^>]+>", " ", h)))


def _result():
    summary = {"pgx_summary": {g: {"phenotype": PM, "confidence": "high"} for g in QUALIFICATION}}
    return he.analyze_health_economics(summary, pd.DataFrame())


def test_every_refused_pathway_has_a_printed_result_and_nothing_else_does():
    refused = {g for g, q in QUALIFICATION.items() if economic_value_must_be_refused(q.status)}
    assert refused == {"CYP2D6", "CYP3A5"}
    assert set(PRINTED_RESULTS) == refused, "a refused pathway without a printed result would show a bare 'withheld' again"


def test_each_printed_result_is_cited_and_states_no_dollar_of_the_programs_own():
    for gene, pr in PRINTED_RESULTS.items():
        assert re.search(r"PMID \d{6,}", pr.citation), gene
        assert "$" not in pr.statement + pr.scope + pr.value_note, gene
        assert pr.value_note.strip() and pr.scope.strip() and pr.statement.strip()
    assert printed_result("CYP3A5").statement.startswith("In a randomized trial of 240")
    assert "37.4%" in printed_result("CYP3A5").statement and "35.6%" in printed_result("CYP3A5").statement and "p = 0.79" in printed_result("CYP3A5").statement
    d6 = printed_result("CYP2D6").statement
    assert "-0.0125 (95% CI -0.0404 to 0.0149)" in d6 and "0.0012 (95% CI -0.0491 to 0.0574)" in d6, "the interval the source prints, not a rewritten one"
    assert printed_result("TPMT") is None and printed_result("") is None


def test_the_economics_page_prints_the_source_value_beside_each_withheld_row():
    res = _result()
    withheld = res["pgx_value_withheld"]
    assert {str(e["finding"]).split()[0] for e in withheld} == {"CYP2D6", "CYP3A5"}, "anti-vacuity: both refused rows reached the page"
    html = _pgx_qualification_html(res)
    t = _text(html)
    assert t.count("Published") >= 2
    for gene, pr in PRINTED_RESULTS.items():
        assert pr.statement in t and pr.citation in t and pr.scope in t and pr.value_note in t, gene
    # beside the row, readable without hover, never behind a fold
    assert "title=" not in html and "<details" not in html
    for e in withheld:
        item = html[html.index(f'data-pgx-withheld="{_html.escape(str(e["finding"]))}"'):]
        item = item[:item.index("</li>")]
        assert "value withheld" in item and "Published" in item, e["finding"]


def test_the_programs_own_withheld_amounts_are_still_not_printed():
    """Ruling (b): the source's figure replaces the program's, which is known wrong or contradicted; it is not shown as a value."""
    res = _result()
    text = _text(_pgx_qualification_html(res))
    for e in res["pgx_value_withheld"]:
        v = e.get("withheld_outcome_value")
        assert v, "anti-vacuity: the program holds a curated amount for the row"
        assert f"${round(v):,}" not in text, (e["finding"], v)
    assert "not shown as a value" in text


def test_the_source_figures_sit_in_input_spans_so_the_parity_audit_reads_them_as_inputs():
    html = _pgx_qualification_html(_result())
    for pr in PRINTED_RESULTS.values():
        assert re.search(r'<span data-econ-input="input">' + re.escape(_html.escape(pr.statement)), html), pr.citation
