# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The three Phase 9 B0 families end to end: the pediatric economist models, the DPYD composed mortality and the validation audits.

Each genome is a synthetic fixture (`tests/unit/_phase9_genomes.py`): one hand-made ClinVar row or PGx phenotype run through the
production engine, so the modeled total the adapters read is the engine's own. What is pinned:

- pediatric: a model applies only when the modeled total carries its registry row; an excluded finding is listed with the engine's
  reason (a newborn value is never shown for an adult); the X-linked models are listed as not shown (D-006); a fired row adds the
  record's interval, drivers and scenarios beside the insurer's cost of the row in section B and never repeats its value; RPE65
  keeps the refusal to headline; a held row says "Not clinically supported:" first; an averaged multi-gene model attaches nothing
  to one gene's row; a stale record is "not computed";
- DPYD: applies only beside the engine's DPYD decision; the product of its components, with no interval for the product, a typed
  lifetime result with no life-year number that `headline_only` refuses, never on the main report;
- validation: the counts are computed from the modules' tables (40 rows, not the docstrings' 36) and no dollar figure is shown.
"""
from __future__ import annotations

import json

import pytest
from _phase9_genomes import dpyd_mt, pediatric_mt

from econ.adapters import registry as R
from econ.adapters import research_dpyd
from econ.adapters.facts import facts_from_run
from econ.adapters.rows import NOT_YET_WIRED, Budget


def _run(mt=None):
    logs: list[str] = []
    res = R.run_all(facts_from_run(modeled_total=mt or {}), budget=Budget(), log=logs.append)
    return res, logs


def _by_key(res, prefix):
    return {r["model_key"]: r for k in ("rows", "not_applicable", "not_computed", "model_notes") for r in res[k]
            if r["model_key"].startswith(prefix)}


# ── pediatric ────────────────────────────────────────────────────────────────────────────────────────────────────────────

def test_no_pediatric_model_applies_to_a_genome_without_a_registry_row():
    res, logs = _run()
    ped = _by_key(res, "pediatric:")
    assert len(ped) == 29 and not logs
    xl = {k for k, r in ped.items() if r["applicability_scope"] == "model"}
    assert xl == {"pediatric:otc", "pediatric:xlh"}
    assert all("D-006" in ped[k]["reason"] and "not shown" in ped[k]["reason"] for k in xl)
    assert all("does not fire" in r["reason"] for k, r in ped.items() if k not in xl)


@pytest.fixture(scope="module")
def rpe65():
    return _run(pediatric_mt("carrier_ped_ped069"))


def test_a_fired_row_adds_the_interval_drivers_and_scenarios_and_never_repeats_the_value(rpe65):
    res, logs = rpe65
    assert not logs
    (row,) = [r for r in res["rows"] if r["model_key"] == "pediatric:rpe65"]
    from econ.research import pediatric_models as pm
    rec = json.loads(pm.OUT.read_text())
    assert (row["low"], row["high"]) == (rec["rpe65"]["psa"]["p2_5"], rec["rpe65"]["psa"]["p97_5"])
    assert row["value"] is None and row["decision_key"] == "carrier_ped_ped069"
    prod = next(r for r in pediatric_mt("carrier_ped_ped069")["decisions"] if r["decision"] == "carrier_ped_ped069")
    assert (row["payer_cost"], row["nmb_full_cost"]) == (prod["payer_cost"], prod["nmb_full_cost"])
    assert row["perspective"].startswith("person") and row["price_year"] == 2026 and row["main_report"]
    assert row["headline_refused"] and "never headlined" in row["headline_refused"]
    labels = [d["label"] for d in row["details"]]
    assert labels.count("Driver") == 3 and "Scenario" in labels and "Same draws, net benefit at full cost" in labels
    assert row["model_grade"] and row["research_caveat"] and "section B" in row["caveat"]
    assert not any(k.startswith("value_per_newborn") for k in json.dumps(row))      # population figures are not shown


def test_an_adult_carrier_of_a_newborn_model_gets_the_engines_reason_not_a_birth_value():
    res, _ = _run(pediatric_mt("carrier_ped_ped069", age=30.0))
    r = _by_key(res, "pediatric:rpe65")["pediatric:rpe65"]
    assert r["status"] == "not_applicable" and "excluded" in r["reason"] and "no published value at this age" in r["reason"]


def test_a_held_row_says_not_clinically_supported_first():
    res, _ = _run(pediatric_mt("carrier_ped_ped092"))
    (row,) = [r for r in res["rows"] if r["model_key"] == "pediatric:pde"]
    assert row["status"] == "held_not_supported" and row["caveat"].startswith("Not clinically supported:")


def test_an_averaged_multi_gene_model_attaches_nothing_to_one_genes_row():
    res, _ = _run(pediatric_mt("carrier_ped_ped018_eng"))
    (note,) = [n for n in res["model_notes"] if n["model_key"].startswith("pediatric:")]   # other families add their own notes
    assert note["model_key"] == "pediatric:hht_eng" and "yield-weighted" in note["reason"] and note["low"] is None


def test_a_stale_record_shows_not_computed(monkeypatch):
    from econ.research import pediatric_models as pm
    real = pm.split
    monkeypatch.setattr(pm, "split", lambda name, params=None: tuple(x * 1.5 for x in real(name, params)))
    res, _ = _run(pediatric_mt("carrier_ped_ped069"))
    r = _by_key(res, "pediatric:rpe65")["pediatric:rpe65"]
    assert r["status"] == "not_computed" and "no longer matches" in r["reason"]


def test_a_failing_pediatric_model_is_isolated(monkeypatch):
    from econ.research import pediatric_models as pm

    def boom(*a, **k):
        raise RuntimeError("model failed")
    monkeypatch.setattr(pm, "split", boom)
    res, logs = _run(pediatric_mt("carrier_ped_ped069"))
    assert [r["model_key"] for r in res["not_computed"] if r["adapter"] == "pediatric"] == ["pediatric"]
    assert any("research model pediatric not computed" in x for x in logs)
    assert res["audits"]                                                            # the rest of the run went on


def test_the_pediatric_rows_are_deterministic(rpe65):
    again, _ = _run(pediatric_mt("carrier_ped_ped069"))
    assert again["rows"] == rpe65[0]["rows"]


# ── DPYD ─────────────────────────────────────────────────────────────────────────────────────────────────────────────────

def test_the_dpyd_model_applies_only_beside_the_engines_dpyd_decision():
    res, _ = _run()
    na = _by_key(res, "lifetime.dpyd")["lifetime.dpyd_composed_mortality"]
    assert na["status"] == "not_applicable" and "DPYD" in na["reason"]


def test_the_dpyd_row_is_the_product_of_its_parts_with_no_interval_and_no_headline():
    from econ.lifetime import composed_mortality as cm
    from econ.lifetime.outputs import headline_only
    res, logs = _run(dpyd_mt())
    (row,) = [r for r in res["rows"] if r["adapter"] == research_dpyd.KEY]
    e = cm.DPYD_TREATMENT_RELATED_DEATH
    assert row["value"] == pytest.approx(0.023 * 0.90) == pytest.approx(e.point_estimate)
    assert row["low"] is None and row["high"] is None and "cannot be sampled" in row["interval_kind"]
    assert row["status"] == "conditional" and not row["main_report"] and row["quantity"] == "PROBABILITY"
    assert "x dose reduction effect" in row["basis"] and "(1 -" not in row["basis"]
    assert [d["label"] for d in row["details"]][-1] == "Life-years"
    typed = research_dpyd._typed(e)
    assert typed.delta_undiscounted is None and headline_only([typed]) == [] and not logs


def test_a_failing_dpyd_model_is_isolated(monkeypatch):
    from econ.lifetime import composed_mortality as cm
    monkeypatch.delattr(cm, "DPYD_TREATMENT_RELATED_DEATH")
    res, logs = _run(dpyd_mt())
    assert any(r["adapter"] == research_dpyd.KEY and r["status"] == "not_computed" for r in res["not_computed"]) and logs


# ── validation ledger and matrix ─────────────────────────────────────────────────────────────────────────────────────────

def test_the_validation_audits_print_computed_counts_and_no_dollar_figure():
    from econ.audit import validation_ledger as vl
    from econ.audit import validation_matrix as vm
    res, _ = _run()
    ledger = next(a for a in res["audits"] if a["adapter"] == "audit.validation_ledger")
    matrix = next(a for a in res["audits"] if a["adapter"] == "audit.validation_matrix")
    figs = {f["label"]: f["value"] for f in ledger["figures"]}
    assert figs["rows in the ledger"] == vl.total_rows() == 40 and figs["rows source-checked"] == vl.certified_rows()
    assert len(matrix["table"]["rows"]) == len(vm.rows()) == 40 and "40 rows" in matrix["summary"]
    assert all(a["status"] == "computed" and a["scope"] == "describes the models" for a in (ledger, matrix))
    assert "$" not in json.dumps([ledger, matrix]) and "D-038" in matrix["summary"]


def test_the_other_audit_families_are_pre_registered_and_not_yet_wired():
    res, _ = _run()
    stubs = [a for a in res["audits"] if a["reason"] == NOT_YET_WIRED]
    # B4 wires these three; any still a stub shows "not yet wired" and calls no module
    assert {a["adapter"] for a in stubs} <= {"audit.models", "audit.coverage", "audit.pgx"}
    assert all(a["modules"] and a["modules_used"] == [] for a in stubs)
