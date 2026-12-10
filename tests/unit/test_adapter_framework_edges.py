# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Edge paths of the Phase 9 adapter framework (`econ/adapters/registry.py`, `econ/adapters/rows.py`).

A family file that fails to import, a partner build that returns the wrong type or raises, an adapter that returns the
wrong type, two adapters with one key, figure tracing in thousands and millions, and every row, table, figure and entry
rule refusing a broken value. Each path ends in a "not computed" row or a refusal, never in a failed run.
"""
from __future__ import annotations

import importlib
import sys

import pytest

import econ.adapters as PKG
from econ.adapters import registry as R
from econ.adapters import rows as W
from econ.adapters.facts import facts_from_run


def _adapter(key="t.one", applies=None, compute=None):
    return W.Adapter(key=key, tier="research", title=key, modules=("econ.research.psa",),
                     applies=applies or (lambda f: W.Applicability(True)), compute=compute or (lambda f, b: []))


def _row(**kw):
    g = W.grade("research:test")
    base = dict(adapter="t.one", source_module="econ.research.psa", model_key="research:test", label="A test value",
                quantity=W.NMB, value=1500.0, price_year=W.price_year(), caveat="Its own reason.", model_grade=g["line"],
                model_grade_level=g["level"], display=(("value", "$2,000"),), figures=(2000.0,),
                modules=("econ.research.psa",), modules_used=("econ.research.psa",))
    base.update(kw)
    return W.ResearchRow(**base)


def _run(adapters, monkeypatch):
    monkeypatch.setattr(R, "_FAMILIES", [("research_pgx", tuple(adapters))])
    monkeypatch.setattr(R, "_IMPORT_FAILURES", [])
    logs: list[str] = []
    return R.run_all(facts_from_run(), budget=W.Budget(), log=logs.append), logs


def test_every_family_file_that_fails_to_import_is_shown_and_the_run_goes_on(monkeypatch):
    names = (*R.ADAPTER_FILES, R.PARTNER_FILE)
    try:
        for n in names:
            monkeypatch.delattr(PKG, n, raising=False)
            monkeypatch.setitem(sys.modules, f"econ.adapters.{n}", None)      # importing a None entry raises ImportError
        fresh = importlib.reload(R)
        assert {n for n, _ in fresh.import_failures()} == set(names) and not fresh.all_adapters()
        logs: list[str] = []
        res = fresh.run_all(facts_from_run(), budget=W.Budget(), log=logs.append)
        shown = {r["model_key"] for r in res["not_computed"]}
        assert {f"file:{n}" for n in R.ADAPTER_FILES} <= shown and f"file:{R.PARTNER_FILE}" not in shown
        assert all("failed to import" in r["reason"] for r in res["not_computed"] if r["model_key"].startswith("file:"))
        pa = fresh.run_partner(facts_from_run(), log=logs.append)
        assert pa.status == W.NOT_COMPUTED and "failed to import" in pa.reason and pa.export_json is None
        assert any("partner adapter econ/adapters/partner.py failed to import" in x for x in logs)
    finally:
        monkeypatch.undo()
        importlib.reload(R)
    assert R.import_failures() == () and R.all_adapters()


def test_a_partner_build_that_returns_the_wrong_type_or_raises_writes_nothing(monkeypatch):
    class Wrong:
        MODULES = ("econ.partner.partner_export",)

        @staticmethod
        def build(_facts):
            return {"not": "partner artifacts"}

    class Raises(Wrong):
        @staticmethod
        def build(_facts):
            raise RuntimeError("the export failed at /Users/someone/private/run/partner_export.json")

    for fake, kind in ((Wrong, "TypeError"), (Raises, "RuntimeError")):
        monkeypatch.setattr(R, "_f_partner", fake)
        logs: list[str] = []
        pa = R.run_partner(facts_from_run(), log=logs.append)
        assert pa.status == W.NOT_COMPUTED and pa.export_json is None and pa.summary is None
        assert pa.modules == ("econ.partner.partner_export",) and "/Users/" not in pa.reason
        assert any(f"partner records not built ({kind}" in x for x in logs)


def test_an_adapter_that_returns_the_wrong_type_is_not_computed(monkeypatch):
    entry = W.AuditEntry(adapter="t.compute", source_module="econ.audit.validation_ledger", title="An audit")
    res, logs = _run([_adapter(key="t.applies", applies=lambda f: True),
                      _adapter(key="t.compute", compute=lambda f, b: [entry])], monkeypatch)
    assert {r["model_key"] for r in res["not_computed"]} == {"t.applies", "t.compute"} and not res["rows"]
    assert any("t.applies not computed (TypeError: applies() returned bool" in x for x in logs)
    assert any("t.compute not computed (TypeError: compute() returned AuditEntry for a research adapter" in x for x in logs)


def test_two_adapters_with_one_key_run_once_and_say_so(monkeypatch):
    calls: list[int] = []
    first = _adapter(key="t.same", compute=lambda f, b: calls.append(1) or [])
    second = _adapter(key="t.same", compute=lambda f, b: calls.append(2) or [])
    res, _ = _run([first, second], monkeypatch)
    assert calls == [1]
    assert any(r["model_key"] == "registry" and "share the key 't.same'" in r["reason"] for r in res["not_computed"])


def test_figures_in_thousands_and_millions_are_traced_to_the_row(monkeypatch):
    traced = _row(display=(("value", "$12k"), ("range", "up to $3 million")), figures=(12_000.0, 3_000_000.0))
    untraced = _row(adapter="t.two", model_key="research:test_two", display=(("value", "$12k"),), figures=(12.0,))
    res, _ = _run([_adapter(compute=lambda f, b: [traced]), _adapter(key="t.two", compute=lambda f, b: [untraced])],
                  monkeypatch)
    assert [r["model_key"] for r in res["rows"]] == ["research:test"]
    assert any("prints a figure it does not record ($12k)" in r["reason"] for r in res["not_computed"])


@pytest.mark.parametrize("kw, words", [
    ({"status": "maybe"}, "unknown status"),
    ({"quantity": "vibes"}, "unknown quantity"),
    ({"perspective": "the moon"}, "unknown perspective"),
    ({"low": 5.0, "high": 1.0}, "inverted interval"),
])
def test_a_row_that_breaks_a_rule_is_refused(kw, words):
    with pytest.raises(W.RowInvariantError, match=words):
        _row(**kw)


def test_a_row_with_no_value_gives_its_reason_and_its_modules_and_never_reaches_the_main_report():
    base = {"adapter": "t.one", "source_module": "econ.research.psa", "model_key": "research:none", "label": "No value"}
    with pytest.raises(W.RowInvariantError, match="gives its reason"):
        W.ResearchRow(status=W.NOT_APPLICABLE, reason=" ", quantity=W.STATE, modules=("econ.research.psa",), **base)
    with pytest.raises(W.RowInvariantError, match="lists the adapter's modules"):
        W.ResearchRow(status=W.NOT_COMPUTED, reason="the model failed", quantity=W.STATE, modules=(), **base)
    with pytest.raises(W.RowInvariantError, match="only a value reaches"):
        W.ResearchRow(status=W.NOT_COMPUTED, reason="the model failed", quantity=W.NMB, modules=("econ.research.psa",),
                      main_report=True, **base)


def test_an_applicability_scope_is_person_or_model():
    with pytest.raises(W.RowInvariantError, match="applicability scope"):
        W.Applicability(True, scope="planet")


def test_audit_tables_figures_and_entries_refuse_a_broken_value():
    with pytest.raises(W.RowInvariantError, match="one cell per column"):
        W.AuditTable(columns=("a", "b"), rows=(("1",),))
    with pytest.raises(W.RowInvariantError, match="no dollar figure"):
        W.AuditTable(columns=("a",), rows=(("$5",),))
    with pytest.raises(W.RowInvariantError, match="unknown audit figure kind"):
        W.AuditFigure(kind="vibes", label="x", value=1.0)
    with pytest.raises(W.RowInvariantError, match="between 0 and 1"):
        W.AuditFigure(kind=W.AUDIT_SHARE, label="x", value=1.5)
    with pytest.raises(W.RowInvariantError, match="D-038"):
        W.AuditFigure(kind=W.AUDIT_USD_MODEL, label="x", value=10.0, price_year=2019)
    with pytest.raises(W.RowInvariantError, match="audit status"):
        W.AuditEntry(adapter="t", source_module="econ.audit.validation_ledger", title="x", status="maybe")
    with pytest.raises(W.RowInvariantError, match="audit scope"):
        W.AuditEntry(adapter="t", source_module="econ.audit.validation_ledger", title="x", scope="the moon")
    with pytest.raises(W.RowInvariantError, match="shows only its reason"):
        W.AuditEntry(adapter="t", source_module="econ.audit.validation_ledger", title="x", status=W.NOT_COMPUTED,
                     reason="")


def test_a_stub_applies_and_computes_nothing():
    a = W.stub("t.stub", "research", "A stub", ("econ.research.psa",))
    assert a.applies(None).applies is True and list(a.compute(None, W.Budget())) == [] and not a.wired
