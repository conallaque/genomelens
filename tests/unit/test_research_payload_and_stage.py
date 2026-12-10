# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The research rows in the payload and in stage 21: the payload checks block the PDF on a broken rule, and the stage is isolated.

`report/validate_research.py` holds the payload to the rules of the rows: a research key inside a total, a value without its
caveat, a dollar figure outside the price year, a person value without the insurer's cost, a population or alternative row on the
main report (ERROR, which blocks the PDF), and a research value that repeats its production row (WARNING). Stage 21
(`pipeline/stages/research_economics.py`) never changes a production result, never publishes its timings, and when it fails the
reports still get a result with one row saying so. Synthetic inputs only.
"""
from __future__ import annotations

import argparse
import copy
import dataclasses
import json

import pytest
from _phase9_genomes import pediatric_mt, sentinel_result

from report.payload import EconomicsReportPayload, model_audit_section, research_models_section
from report.validate import errors_in, validate_payload
from report.validate_research import research_findings


def _payload(rows=None, **kw):
    r = sentinel_result()
    if rows is not None:
        r["rows"] = rows
    return dataclasses.replace(EconomicsReportPayload(), research_models=research_models_section(r),
                               model_audit=model_audit_section(r), **kw)


def _codes(p):
    return sorted({f.check for f in research_findings(p)})


def test_a_payload_that_keeps_the_rules_raises_nothing_and_one_without_research_rows_is_untouched():
    assert _codes(_payload()) == []
    assert research_findings(EconomicsReportPayload()) == []


@pytest.mark.parametrize("change,code", [
    ({"caveat": ""}, "RESEARCH_WITHOUT_CAVEAT"),
    ({"research_caveat": ""}, "RESEARCH_WITHOUT_CAVEAT"),
    ({"price_year": 2019}, "RESEARCH_PRICE_YEAR"),
    ({"perspective": "person (insurer's cost not netted)", "payer_cost": None}, "RESEARCH_PERSON_VALUE_WITHOUT_PAYER_COST"),
    ({"alternative_to": "dpyd"}, "RESEARCH_POPULATION_IN_MAIN"),
    ({"population": True}, "RESEARCH_POPULATION_IN_MAIN"),
])
def test_each_broken_rule_is_an_error_that_blocks_the_pdf(change, code):
    good = sentinel_result()["rows"][0]
    p = _payload(rows=[dict(good, **change)])
    assert code in _codes(p)
    assert any(f["check"] == code for f in errors_in(validate_payload(p)))


def test_a_research_key_inside_a_total_is_an_error():
    good = sentinel_result()["rows"][0]
    p = _payload(rows=[good], modeled_total={"decisions": [{"decision": good["model_key"], "nmb": 1.0}]})
    assert "RESEARCH_IN_TOTAL" in _codes(p)
    p = _payload(rows=[good], qualified_economics={"reconciliation": {"contributions": [{"benefit_id": good["model_key"]}]}})
    assert "RESEARCH_IN_TOTAL" in _codes(p)


def test_a_research_value_repeating_its_production_row_is_a_warning():
    good = sentinel_result()["rows"][0]
    p = _payload(rows=[dict(good, decision_key="dpyd")], modeled_total={"decisions": [{"decision": "dpyd", "nmb": good["value"]}]})
    (f,) = [f for f in research_findings(p) if f.check == "RESEARCH_DUPLICATES_PRODUCTION_VALUE"]
    assert f.severity == "WARNING"


def _ctx(**values):
    from pipeline.context import RunContext
    args = argparse.Namespace(dna_file="data/test_genome.txt", age=None, age_source=None, current_drugs=None,
                              planned_drugs=None, seed=None)
    ctx = RunContext(args)
    for k, v in values.items():
        setattr(ctx, k, v)
    return ctx


def test_the_stage_changes_no_production_result_and_publishes_no_timing():
    from pipeline.stages import research_economics
    mt = pediatric_mt("carrier_ped_ped069")
    voi_result = {"modeled_total": mt, "person_inputs": {"age": {"value": 0.0, "provenance": "stated", "is_observation": True}}}
    econ = {"findings_with_economics": [{"gene": "RPE65", "net": 1.0}]}
    before = json.dumps([voi_result, econ], sort_keys=True, default=str)
    ctx = _ctx(voi_result=voi_result, economics_result=econ, qc_result={"inferred_sex": "female"})
    research_economics.run(ctx)
    assert json.dumps([voi_result, econ], sort_keys=True, default=str) == before
    res = ctx.research_econ_result
    assert [r["model_key"] for r in res["rows"] if r["adapter"] == "pediatric"] == ["pediatric:rpe65"]
    assert type(ctx.partner_artifacts).__name__ == "PartnerArtifacts"     # built apart; stage 26 writes its files
    rm = research_models_section(res)
    assert not {"timings", "elapsed_seconds", "budget_seconds"} & set(rm)


def test_a_failing_stage_still_gives_the_reports_a_result_that_says_so(monkeypatch):
    from econ.adapters import registry
    from pipeline.stages import research_economics
    logs: list[str] = []
    monkeypatch.setattr(research_economics, "log", logs.append)

    def boom(*a, **k):
        raise RuntimeError("registry broke")
    monkeypatch.setattr(registry, "run_all", boom)
    ctx = _ctx()
    research_economics.run(ctx)
    (row,) = ctx.research_econ_result["not_computed"]
    assert "RuntimeError" in row["reason"] and ctx.research_econ_result["rows"] == []
    assert any("research models not computed" in x for x in logs)
    from report.pages.economics.research_models import render_other_modeled_values_main
    assert "1 was not computed" in render_other_modeled_values_main(copy.deepcopy(ctx.research_econ_result))


def test_the_stage_builds_the_clinical_state_and_absent_is_never_negative():
    from pipeline.stages.research_economics import _clinical_state
    ctx = _clinical_state(sex="female", age=35.0, observed=False, ancestry="", labs={"ferritin": None, "ldl": 130.0},
                          current=["clopidogrel"], planned=[], input_type="chip")
    assert ctx.sex == "female" and ctx.age_years is None                        # a model-default age is not the person's
    assert [m.ingredient for m in ctx.medications] == ["clopidogrel"]
    assert ctx.family_history.history_taken.name == "UNKNOWN"
    assert ctx.reproductive.planning.name == "NOT_RECORDED"
    assert _clinical_state(sex="an autosomal-only chip", age=None, observed=False, ancestry="", labs={}, current=[],
                           planned=[], input_type="chip").sex == "unknown"
