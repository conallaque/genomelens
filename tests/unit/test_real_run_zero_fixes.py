# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Zeros and missing artifacts found by running the pipeline on the
synthetic chip fixture (data/test_genome.txt), not by the reference scenario.

  - the longevity composite declares itself a signal, and printed "$0"
  - for a chip input the replacement arm printed "ΔCost: $0": a consumer array
    substitutes for no clinical assay, which is not a figure of zero
  - with no personal-sheet items the sheet, and the consolidated page built
    from it, were not written at all, taking the canonical headline and the
    ledger of declined findings with them
"""
from __future__ import annotations

import ast
import re
from pathlib import Path

import econ.health_economics as he
from econ.qualified_surface import collect
from econ.result_qualification import ResultQualification as R
from report.pages.economics import personal_sheet as ps
from tools.dev.pipeline_source import run_source


def test_the_longevity_signal_is_refused_not_zero():
    r = he.analyze_health_economics({"longevity_percentile": 30}, None)
    (row,) = [f for f in r["findings_with_economics"]
              if f["finding"].startswith("Below-median longevity")]
    assert row["intervention_cost"] is None and row["not_valued_reason"]
    got = [x for x in collect(economics_result=r).results
           if x.quantity == "EXPECTED_COST_OFFSET"]
    assert got and all(x.value is None and x.qualification.status is R.REFUSED
                       for x in got)
    from report.renderers import build_economics_html
    text = re.sub(r"<[^>]+>", " ", build_economics_html(r))
    assert "$0" not in text and "not valued" in text


def test_a_chip_replacement_arm_is_not_applicable_not_zero():
    from econ.test_substitution import substitution_value
    (x,) = [r for r in collect(
        substitution_econ=substitution_value(input_type="chip")).results
        if r.benefit_id == "benefit:replace:testing"]
    assert x.value is None
    assert "whole-genome input" in x.reason
    (w,) = [r for r in collect(
        substitution_econ=substitution_value(input_type="wgs")).results
        if r.benefit_id == "benefit:replace:testing"]
    assert w.value and w.value > 0


def test_an_empty_sheet_still_lists_what_was_declined():
    pe = he.analyze_personal_economics(he.analyze_health_economics(
        {"pgx_summary": {"CYP2C19": {"phenotype": "Poor Metabolizer"}}}, None))
    assert not pe["available"] and pe["not_monetized"]
    html = ps.render_economic_analysis_html(pe)
    # an empty CURATED sheet, stated as such: never "nothing was modeled",
    # which contradicted the decision models (audit 2026-09-27)
    assert "No curated personal-sheet items" in html
    assert "No modeled economic-impact items" not in html
    assert "CYP2C19" in html


def test_the_pipeline_writes_the_sheet_whenever_there_is_a_payload():
    """Wiring, read from the pipeline's syntax: it cannot run in a unit test."""
    src = run_source()
    tree = ast.parse(src)
    conds = [ast.unparse(n.test) for n in ast.walk(tree)
             if isinstance(n, ast.If)
             and "personal_econ.get('available')" in ast.unparse(n.test)]
    assert any("econ_payload is not None" in c for c in conds), conds
