# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The Phase 9 adapter framework (`econ/adapters/`): isolation, the run-time budget, the row rules and the guards.

Owner, Phase 9: every econ module that never ran in a report reaches one, and a failing research model never stops the run. Each
adapter runs in its own handler (an exception or a broken rule becomes a "not computed" row and a logged warning; a BaseException
still propagates); heavy adapters are skipped once the budget is spent; the rows keep the rules of `econ/adapters/rows.py`; the
registry's guards refuse a typed lifetime result that would headline, a dollar value that repeats a production row, and a figure a
row prints but does not record. Synthetic inputs only.
"""
from __future__ import annotations

import copy

import pytest

from econ.adapters import registry as R
from econ.adapters import rows as W
from econ.adapters.facts import facts_from_run


def _adapter(key="t.one", tier="research", heavy=False, applies=None, compute=None, modules=("econ.research.psa",)):
    return W.Adapter(key=key, tier=tier, title=key, modules=modules, heavy=heavy,
                     applies=applies or (lambda f: W.Applicability(True)), compute=compute or (lambda f, b: []))


def _value_row(**kw):
    g = W.grade("research:test")
    base = dict(adapter="t.one", source_module="econ.research.psa", model_key="research:test", label="A test value",
                quantity=W.NMB, value=1500.0, price_year=W.price_year(), caveat="Its own reason.", model_grade=g["line"],
                model_grade_level=g["level"], display=(("value", "$2,000"),), figures=(2000.0,), modules=("econ.research.psa",),
                modules_used=("econ.research.psa",))
    base.update(kw)
    return W.ResearchRow(**base)


def _run(adapters, monkeypatch, facts=None, budget=None):
    monkeypatch.setattr(R, "_FAMILIES", [("research_pgx", tuple(adapters))])
    monkeypatch.setattr(R, "_IMPORT_FAILURES", [])
    logs: list[str] = []
    res = R.run_all(facts or facts_from_run(), budget=budget or W.Budget(), log=logs.append)
    return res, logs


def test_every_family_file_imports_and_every_adapter_key_is_unique():
    assert R.import_failures() == ()
    keys = [a.key for a in R.all_adapters()]
    assert len(keys) == len(set(keys)) and len(keys) >= 10
    assert set(R.ADAPTER_FILES) == {name for name, _ in R._FAMILIES}


def test_an_adapter_that_raises_becomes_a_not_computed_row_and_a_log_line(monkeypatch):
    def boom(f, b):
        raise ValueError("a model failed at /Users/someone/private/file.py with $5,000")
    res, logs = _run([_adapter(compute=boom), _adapter(key="t.two", compute=lambda f, b: [_value_row(adapter="t.two")])],
                     monkeypatch)
    (nc,) = res["not_computed"]
    assert nc["model_key"] == "t.one" and nc["status"] == "not_computed" and nc["modules"] == ["econ.research.psa"]
    assert "<path>" in nc["reason"] and "/Users/" not in nc["reason"] and "$" not in nc["reason"]
    assert any("research model t.one not computed (ValueError" in x for x in logs)
    assert [r["model_key"] for r in res["rows"]] == ["research:test"]          # the next adapter still ran


def test_a_base_exception_still_propagates(monkeypatch):
    def stop(f, b):
        raise KeyboardInterrupt
    with pytest.raises(KeyboardInterrupt):
        _run([_adapter(compute=stop)], monkeypatch)


def test_the_budget_skips_heavy_adapters_with_a_reason_and_light_ones_still_run(monkeypatch):
    spent = W.Budget(seconds=0.0, started=0.0)
    res, _ = _run([_adapter(key="t.heavy", heavy=True, compute=lambda f, b: [_value_row()]),
                   _adapter(key="t.light", compute=lambda f, b: [_value_row(adapter="t.light", model_key="research:light")])],
                  monkeypatch, budget=spent)
    (nc,) = res["not_computed"]
    assert nc["model_key"] == "t.heavy" and "run-time budget" in nc["reason"]
    assert [r["model_key"] for r in res["rows"]] == ["research:light"]
    assert W.Budget(max_draws=1000).draws(20_000) == 1000 and W.Budget().draws(0) == 1


def test_a_model_that_does_not_apply_is_listed_with_its_reason_and_modules(monkeypatch):
    res, _ = _run([_adapter(applies=lambda f: W.Applicability(False, "no qualifying finding", scope="model"))], monkeypatch)
    (na,) = res["not_applicable"]
    assert na["reason"] == "no qualifying finding" and na["applicability_scope"] == "model"
    assert na["modules"] == na["modules_used"] == ["econ.research.psa"] and na["display"] == {"value": "not applicable"}
    with pytest.raises(W.RowInvariantError):
        W.Applicability(False, "")


def test_a_stub_shows_not_yet_wired_and_reaches_no_report(monkeypatch):
    res, _ = _run([W.stub("t.stub", "research", "A stub", ("econ.research.psa",))], monkeypatch)
    (nc,) = res["not_computed"]
    assert nc["reason"] == W.NOT_YET_WIRED and nc["modules"] == ["econ.research.psa"] and nc["modules_used"] == []
    assert "econ.research.psa" not in res["modules_used"]
    assert R.counts(res)["not_yet_wired"] == 1


def test_a_failed_family_import_becomes_one_row_naming_the_file(monkeypatch):
    monkeypatch.setattr(R, "_FAMILIES", [])
    monkeypatch.setattr(R, "_IMPORT_FAILURES", [("research_pgx", SyntaxError("invalid syntax"))])
    logs: list[str] = []
    res = R.run_all(facts_from_run(), budget=W.Budget(), log=logs.append)
    (nc,) = res["not_computed"]
    assert "research_pgx.py" in nc["label"] and "SyntaxError" in nc["reason"] and logs


def test_a_runner_failure_becomes_one_registry_row(monkeypatch):
    monkeypatch.setattr(R, "all_adapters", lambda: (_ for _ in ()).throw(RuntimeError("broken")))
    monkeypatch.setattr(R, "_IMPORT_FAILURES", [])
    logs: list[str] = []
    res = R.run_all(facts_from_run(), budget=W.Budget(), log=logs.append)
    assert [r["model_key"] for r in res["not_computed"]] == ["registry"] and res["audits"] == []


@pytest.mark.parametrize("bad", [
    {"caveat": ""},                                                          # a value beside its reason
    {"model_grade": ""},                                                     # and its model-grade line
    {"price_year": 2019},                                                    # D-038
    {"perspective": W.PERSON},                                               # the insurer's cost beside a person value
    {"status": W.HELD},                                                      # D-006 wording
    {"main_report": True, "perspective": W.POPULATION},                      # population never on the main report
    {"main_report": True, "alternative_to": "dpyd"},                         # an alternative never on the main report
    {"main_report": True, "quantity": W.PROBABILITY, "price_year": None},    # nor a probability
    {"decision_key": "carrier_ped_ped069"},                                  # a never-headlined key carries the refusal
    {"status": W.NOT_APPLICABLE, "reason": "x"},                             # a not-applicable row has no value
    {"display": ()},                                                         # a value carries its display text
    {"value": 0.0},                                                          # a dollar zero says what kind it is
])
def test_each_row_rule_refuses_a_row_that_breaks_it(bad):
    with pytest.raises(W.RowInvariantError):
        _value_row(**bad)


def test_a_row_that_breaks_a_rule_inside_an_adapter_is_shown_as_not_computed(monkeypatch):
    res, logs = _run([_adapter(compute=lambda f, b: [_value_row(price_year=2019)])], monkeypatch)
    (nc,) = res["not_computed"]
    assert "a row broke a rule" in nc["reason"] and "D-038" in nc["reason"] and logs


def test_the_headline_guard_refuses_a_typed_lifetime_result_that_would_headline(monkeypatch):
    class Headliner:
        headline_eligible = True
    res, logs = _run([_adapter(compute=lambda f, b: [_value_row(lifetime_result=Headliner())])], monkeypatch)
    assert res["rows"] == [] and "headline gate" in res["not_computed"][0]["reason"] and logs


def test_a_row_may_not_restate_a_production_dollar_value(monkeypatch):
    facts = facts_from_run(modeled_total={"decisions": [{"decision": "dpyd", "nmb": 100.0}]})
    res, _ = _run([_adapter(compute=lambda f, b: [_value_row(decision_key="dpyd")])], monkeypatch, facts=facts)
    assert res["rows"] == [] and "production row dpyd" in res["not_computed"][0]["reason"]
    alt = [_value_row(decision_key="dpyd", alternative_to="dpyd")]
    res, _ = _run([_adapter(compute=lambda f, b: alt)], monkeypatch, facts=facts)
    assert [r["kind"] for r in res["rows"]] == ["alternative"]                 # a re-pricing by another method, labeled


def test_a_figure_a_row_prints_but_does_not_record_is_refused(monkeypatch):
    res, _ = _run([_adapter(compute=lambda f, b: [_value_row(display=(("value", "$2,000 and $9,999"),))])], monkeypatch)
    assert res["rows"] == [] and "$9,999" in res["not_computed"][0]["reason"]


def test_the_facts_are_copies():
    mt = {"decisions": [{"decision": "x", "nmb": 1.0}]}
    f = facts_from_run(modeled_total=mt, labs={"ferritin": None, "ldl": 130.0}, current_drugs=["clopidogrel"])
    f.modeled_total["decisions"][0]["nmb"] = 99.0
    assert mt["decisions"][0]["nmb"] == 1.0 and f.clinical_state is None and f.current_drugs == ("clopidogrel",)


def test_the_run_writes_nothing_back_into_the_run(monkeypatch):
    mt = {"decisions": [{"decision": "carrier_ped_ped069", "nmb": 1.0, "payer_cost": 2.0, "nmb_full_cost": -1.0}]}
    before = copy.deepcopy(mt)
    R.run_all(facts_from_run(modeled_total=mt), budget=W.Budget(), log=lambda s: None)
    assert mt == before


def test_the_partner_stub_returns_no_record_and_writes_nothing():
    pa = R.run_partner(facts_from_run(), log=lambda s: None)
    assert isinstance(pa, W.PartnerArtifacts) and "econ.partner.partner_export" in pa.modules
    if pa.reason == W.NOT_YET_WIRED:     # still the pre-registered stub (B5 wires it): no record, so no file
        assert pa.status == W.NOT_COMPUTED and pa.export_json is None and pa.summary is None


def test_a_real_run_result_has_its_schema_and_its_counts():
    res = R.run_all(facts_from_run(), budget=W.Budget(), log=lambda s: None)
    assert res["schema"] == "research_econ/1" and set(R.FRAMEWORK_MODULES) <= set(res["modules_used"])
    assert {a["adapter"] for a in res["audits"]} >= {"audit.validation_ledger", "audit.validation_matrix"}
    assert all(r["reason"] for r in res["not_applicable"] + res["not_computed"])
