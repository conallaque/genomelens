# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The ROH-adjusted family-planning value where it is reported: "Other modeled values" (main report and economics report) and the calculated total, never the engine total.

SYNTHETIC TEST FIXTURE -- NOT A REAL PERSON. Made-up findings and runs; evidence packs stubbed.
"""
from __future__ import annotations

import pytest

from econ.adapters.registry import _untraced
from econ.pathways.reproductive import roh_relatedness_value as RV
from econ.totals import projected_value as PV
from report import calculated_total as CT
from report import roh_context as RC
from report.pages import roh as page
from report.pages.economics import research_models as RM
from risk.roh import summarize_runs

CARRIER = {"gene": "GENEB", "category": "carrier", "zygosity": "heterozygous", "is_vus": False, "chrom": "3", "pos": 5}
HOM = {"gene": "GENEA", "category": "affected", "zygosity": "homozygous", "is_vus": False, "chrom": "7", "pos": 117_500_000}


def _roh(length_mb: float = 40.0):
    runs = [{"chrom": "7", "start_bp": 110_000_000, "end_bp": 110_000_000 + int(length_mb * 1e6), "length_mb": length_mb, "n_snps": 900}] if length_mb else []
    return {"available": True, **summarize_runs(runs, 2881.0, "t", {}, [])}


def _unavailable():
    return {**_roh(40.0), "context_tier": "unavailable"}


def _cv(*f):
    return {"available": True, "findings": list(f)}


def _packs(monkeypatch):
    monkeypatch.setattr(RC.EP, "installed", lambda p: p == "gencc")
    monkeypatch.setattr(RC.EP, "gencc_for", lambda g: [{"moi": ["Autosomal recessive"]}])


# ── the triggers ─────────────────────────────────────────────────────────
def test_no_condition_or_risk_identified_gives_nothing():
    assert RC.family_planning_triggers(_cv(), _roh()) == []
    assert RV.assess(_roh(), []) is None and RV.projected_entry(None) is None and RV.research_row(None) is None
    assert RV.research_row_dict(None) is None


def test_a_recessive_carrier_finding_is_a_trigger():
    t = RC.family_planning_triggers(_cv(CARRIER), _roh())
    assert [x["kind"] for x in t] == ["carrier"]


def test_a_homozygous_recessive_finding_in_a_long_run_is_a_trigger_only_when_roh_was_assessed(monkeypatch):
    _packs(monkeypatch)
    assert [x["kind"] for x in RC.family_planning_triggers(_cv(HOM), _roh())] == ["homozygous_in_roh"]
    assert RC.family_planning_triggers(_cv(HOM), _unavailable()) == []              # not assessed is not "in a run"
    assert RC.family_planning_triggers(_cv({**HOM, "is_vus": True}), _roh()) == []


# ── the three ROH cases, kept apart ─────────────────────────────────────────
def test_roh_not_assessed_is_not_a_measured_zero():
    trig = RC.family_planning_triggers(_cv(CARRIER), _unavailable())
    fp = RV.assess(_unavailable(), trig)
    assert fp["state"] == "not_assessed" and fp["in_calculated_total"] is False and "value" not in fp
    assert RV.projected_entry(fp) is None                                           # nothing to sum
    row = RV.research_row(fp)
    assert row.status == "not_computed" and row.value is None and "not a measured F_ROH of zero" in row.reason
    zero = RV.assess(_roh(0.0), trig)
    assert zero["state"] == "measured_zero" and RV.projected_entry(zero) is not None   # a measured zero stays reportable
    assert RV.assess({**_roh(40.0), "denominator_complete": False}, trig)["state"] == "not_assessed"
    assert RV.assess(None, trig)["state"] == "not_assessed"


def test_measured_zero_says_multiplier_one():
    fp = RV.assess(_roh(0.0), RC.family_planning_triggers(_cv(CARRIER), _roh(0.0)))
    assert fp["value"]["multiplier"] == 1.0 and "multiplier is 1.0" in RV.projected_entry(fp)["why"]
    assert fp["value"]["net_usd"] == pytest.approx(RV.relatedness_value(0.0)["net_usd"])


def test_a_long_run_gives_the_full_estimate_with_its_condition_and_label():
    fp = RV.assess(_roh(180.0), RC.family_planning_triggers(_cv(CARRIER), _roh(180.0)))
    assert fp["state"] == "value" and fp["value"]["multiplier"] > 1.0
    e = RV.projected_entry(fp)
    assert e["label"] == "Hypothetical, based on assumptions" and "kinship equals this F_ROH" in e["assumptions"][0]
    assert e["in_calculated_total"] is True and e["in_engine_total"] is False and "PMID 27533158" in e["source"]


# ── the row under "Other modeled values" ─────────────────────────────────────
def test_the_row_traces_every_figure_and_prints_label_and_condition():
    fp = RV.assess(_roh(180.0), RC.family_planning_triggers(_cv(CARRIER), _roh(180.0)))
    row = RV.research_row(fp)
    assert _untraced(row) == []
    d = RV.research_row_dict(fp)
    html = RM.row_html(d)
    assert "Hypothetical, based on assumptions" in html and "kinship equals this F_ROH" in html and "calculated total only" in html
    assert d["in_calculated_total"] is True and d["in_engine_total"] is False and d["main_report"] is True


def test_the_intro_names_the_row_only_when_it_is_there_and_is_otherwise_unchanged():
    base = {"rows": [], "not_applicable": [], "not_computed": []}
    plain = RM.render_other_modeled_values_main(base)
    assert "None is added to any total or headline." in plain
    fp = RV.assess(_roh(180.0), RC.family_planning_triggers(_cv(CARRIER), _roh(180.0)))
    with_row = RM.render_other_modeled_values_main({**base, "rows": [RV.research_row_dict(fp)]})
    assert "ROH-adjusted family-planning row is added to the calculated total only" in with_row and "None is added to any total or headline." not in with_row
    sec = RM._section_html({"rows": [RV.research_row_dict(fp)]}, "", False)
    assert "none is added to the engine total or to any headline" in sec


def test_the_stage_adds_the_row_only_with_a_trigger_and_otherwise_returns_the_result_untouched():
    from pipeline.stages.research_economics import _with_roh_family_planning
    res = {"schema": "research_econ/1", "rows": [], "not_computed": []}
    assert _with_roh_family_planning(res, {"roh_result": _roh(), "clinical_variants_result": _cv()}) is res
    out = _with_roh_family_planning(res, {"roh_result": _roh(180.0), "clinical_variants_result": _cv(CARRIER)})
    assert [r["model_key"] for r in out["rows"]] == ["roh_family_planning"] and out["not_computed"] == []
    out = _with_roh_family_planning(res, {"roh_result": _unavailable(), "clinical_variants_result": _cv(CARRIER)})
    assert out["rows"] == [] and [r["model_key"] for r in out["not_computed"]] == ["roh_family_planning"]


def test_the_roh_page_block_needs_the_family_planning_gate():
    r = _roh(180.0)
    assert page.build_roh_html(r) == page.build_roh_html(r, family_planning=False)
    assert "kinship" not in page.build_roh_html(r) and "kinship" in page.build_roh_html(r, family_planning=True)


# ── the two totals ───────────────────────────────────────────────────────────
def _total(extra=None):
    return PV.projected_values({"findings_with_economics": []}, {"evidence_supported_value": 1234.0, "research_value": 56.0}, extra_entries=extra)["total"]


def test_the_value_is_a_term_of_the_calculated_total_and_never_of_the_engine_total():
    fp = RV.assess(_roh(180.0), RC.family_planning_triggers(_cv(CARRIER), _roh(180.0)))
    e = RV.projected_entry(fp)
    base, withfp = _total(), _total([e])
    assert withfp["value"] == pytest.approx(base["value"] + e["projected_value"], abs=0.01)
    assert withfp["evidence_supported"] == base["evidence_supported"] == 1234.0       # the engine side is exactly as its rules make it
    assert withfp["research_rows"] == base["research_rows"] and withfp["roh_family_planning"] == e["projected_value"]
    assert "roh_family_planning" not in base and "basis_roh_family_planning" in withfp
    sentence = CT.basis_sentence(withfp)
    assert "ROH-adjusted family-planning value" in sentence and "never in the evidence-supported one" in sentence
    assert "ROH-adjusted" not in CT.basis_sentence(base)


def test_the_page_tile_and_the_by_finding_table_carry_the_same_term_inside_the_report_lookup():
    fp = RV.assess(_roh(180.0), RC.family_planning_triggers(_cv(CARRIER), _roh(180.0)))
    e = RV.projected_entry(fp)
    er, mt = {"findings_with_economics": []}, {"evidence_supported_value": 1234.0}
    plain_tile, plain_table = CT.tile_html(er, mt), CT.by_finding_html(er, mt)
    with CT.report_lookup(er, {"modeled_total": mt}, [e]):
        tile, table = CT.tile_html(er, mt), CT.by_finding_html(er, mt)
    assert "ROH-adjusted family-planning value" in tile and "ROH-adjusted family-planning" in table
    assert "ROH-adjusted" not in plain_tile and "ROH-adjusted" not in plain_table
    with CT.report_lookup(er, {"modeled_total": mt}):                                  # no entry: the pages are the pages they were
        assert CT.tile_html(er, mt) == plain_tile and CT.by_finding_html(er, mt) == plain_table


def test_no_roh_family_planning_entry_means_every_page_input_is_unchanged():
    from econ.pathways.read_scan_value import with_roh_family_planning
    vals = {"entries": [{"x": 1}]}
    assert with_roh_family_planning(vals, None) is vals and with_roh_family_planning(None, None) is None
    nf = RV.assess(_unavailable(), RC.family_planning_triggers(_cv(CARRIER), _unavailable()))
    assert with_roh_family_planning(vals, nf) is vals                                  # not assessed: nothing carried, nothing summed


# ── the row's own state label ────────────────────────────────────────────────
def test_the_roh_row_reads_hypothetical_based_on_assumptions_and_no_other_row_changes_its_label():
    fp = RV.assess(_roh(180.0), RC.family_planning_triggers(_cv(CARRIER), _roh(180.0)))
    e = RV.projected_entry(fp)
    other = {**e, "model_key": "some_other_assumption_row", "finding": "another assumption row"}
    assert PV.input_quality(e) == ("Not estimable", "Hypothetical, based on assumptions")
    assert PV.input_quality(other) == PV.INPUT_QUALITY[PV.ASSUMPTION_BASED] == ("Not estimable", "Placeholder estimate (assumption)")
    assert "Hypothetical, based on assumptions" in CT._calc_cell(e) and "Placeholder estimate" not in CT._calc_cell(e)
    assert "Placeholder estimate (assumption)" in CT._calc_cell(other) and "Hypothetical" not in CT._calc_cell(other)
    for state, pair in PV.INPUT_QUALITY.items():                       # every other state keeps its generic label
        assert PV.input_quality({"state": state, "model_key": "x"}) == pair
