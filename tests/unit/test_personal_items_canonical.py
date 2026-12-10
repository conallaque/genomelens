# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The personal sheet's items live in the one canonical set.

`total_net` was summed outside every qualified surface, so the main report's
"Curated individual subset" carried no qualification and no benefit id, and
the HTML renderer passed `economics_result` where the payload passed the
personal sheet: two canonical sets from one shared function. Both now build
from the same arguments, and every personal item is an UNRESOLVED result with
a countable legacy id. Synthetic inputs only.
"""
from __future__ import annotations

import re

import pytest

import econ.health_economics as he
from econ.qualified_surface import Surface, collect
from econ.result_qualification import ResultQualification as R
from tools.dev.pipeline_source import run_source


def _blood(accel=4.0):
    return {"clinical": {"advanced": {"indices": [], "biological_age": {
        "inputs": {"glucose": 110}, "accel": accel, "chronological": 50,
        "mortality_10yr_pct": 5.0, "provenance_status": "PHENOAGE_MEASURED"}},
        "flags": []}}


@pytest.fixture(scope="module")
def run():
    res = he.analyze_health_economics({}, None)
    pe = he.analyze_personal_economics(res, bloodwork_result=_blood())
    assert {i["category"] for i in pe["items"]} == {"Metabolic",
                                                   "Biological aging"}
    return res, pe


def _personal(results):
    return [r for r in results if r.mechanism == "personal_sheet"]


def test_every_personal_item_is_a_canonical_result(run):
    res, pe = run
    q = collect(economics_result=res, personal_econ=pe)
    assert Surface.PERSONAL_ITEMS in q.surfaces_present
    got = _personal(q.results)
    assert sorted(r.value for r in got) == sorted(float(i["net"])
                                                  for i in pe["items"])
    for r in got:
        assert r.benefit_id.startswith("legacy:personal:")
        assert r.qualification.status is R.UNRESOLVED
        assert not r.headline_eligible
        assert "no registered source" in r.reason
        dims = {d.dimension.value: d for d in r.qualification.dimensions}
        assert dims["provenance"].tier == "assumption"
        assert not dims["comparator"].established
    assert q.total() is None


def test_the_main_report_and_the_payload_hold_the_same_personal_items(run):
    from core.privacy_mode import ExecutionMode, active_mode, set_active_mode
    from report import renderers as R_
    from report.payload import build_report_payload
    res, pe = run
    prev = active_mode()
    set_active_mode(ExecutionMode.PERSONAL_LOCAL)
    try:
        html = R_.build_html_report(
            tier1_results=[], apoe_genotype=None, ai_results={},
            exec_summary=None, dna_filepath="/synthetic/t.vcf.gz",
            no_ai=True, model="gpt-oss:20b", economics_result=res,
            personal_econ=pe)
    finally:
        set_active_mode(prev)
    payload = build_report_payload(res, {}, pe, {})
    in_payload = {(r["benefit_id"], r["value"])
                  for r in payload.qualified_economics["results"]
                  if str(r["benefit_id"]).startswith("legacy:personal:")}
    assert len(in_payload) == 2
    for bid, value in in_payload:
        assert bid in html, bid
        assert f"${value:,.0f}" in html, value


def test_the_dpp_effect_is_the_ten_year_one(run):
    """0.58 is the 2.8-year trial effect (PMID 11832527); the row applies it
    over 10 years, where DPPOS reports 34% (PMID 19878986)."""
    _, pe = run
    (dpp,) = [i for i in pe["items"] if i["category"] == "Metabolic"]
    assert "34% reduction" in dpp["basis"]


def test_a_label_derived_id_does_not_move_with_the_figure_in_it():
    ids = []
    for accel in (3.0, 5.0):
        pe = he.analyze_personal_economics(bloodwork_result=_blood(accel))
        ids.append({r.benefit_id for r in _personal(
            collect(personal_econ=pe).results)
            if "biological_aging" in r.benefit_id})
    assert ids[0] == ids[1] and len(ids[0]) == 1


def test_the_pipeline_computes_the_personal_sheet_before_the_report():
    """Wiring, checked where it lives: the pipeline cannot be run in a unit
    test, so the call order and the argument are read from its syntax."""
    import ast
    from pathlib import Path
    tree = ast.parse(run_source())
    assigned, called = [], []
    for n in ast.walk(tree):
        if (isinstance(n, ast.Assign) and isinstance(n.value, ast.Call)
                and getattr(n.value.func, "id", "") ==
                "analyze_personal_economics"
                and any(getattr(t, "id", "") == "personal_econ"
                        for t in n.targets)):
            assigned.append(n.lineno)
        if (isinstance(n, ast.Call)
                and getattr(n.func, "id", "") == "build_html_report"):
            kw = {k.arg: k.value for k in n.keywords}
            assert getattr(kw.get("personal_econ"), "id", "") == \
                "personal_econ", "the report must receive the personal sheet"
            called.append(n.lineno)
    assert assigned and called
    assert min(assigned) < min(called)
