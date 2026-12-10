# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The lifetime, timing and reproductive research models (Phase 9 batch B3b), end to end through the registry.

Genomes are synthetic `RunFacts` written here. What is pinned:

- every adapter applies or does not apply for the right reason: BRCA1 needs a reported pathogenic result, a sex that is exactly
  female or male (a male gets the module's own refusal), and, for the remaining-risk row, an observed age under 80; the CFTR rows
  need a recessive-carrier result (affected and modifier-dependent states do not apply);
- the ACMG note shows list membership and the RYR1 and ABCD1 rules without ever calling a result reportable, and shows nothing for
  a gene the version 3.3 list lacks (so it cannot contradict the screen's own flag);
- the discovery-modifier note carries directions and missing parameters and no magnitude; the cohort-state note says it cannot run;
- the reconciliation and pathway notes are counts only (no legacy dollar), and a BUG count writes a run-log warning;
- the penetrance rows equal the module's own conditional risk, the interval is the published one carried through the conditioning
  and is withheld where it would reach below the risk already passed; the four test costs carry their perspective and beneficiary;
- no row is marked for the main report, none carries a typed lifetime result (so the headline guard has nothing to admit),
  a failing model is "not computed" with a log line, results are deterministic, and no prose uses a British spelling.
"""
from __future__ import annotations

import re

import pytest

from econ.adapters import registry as R
from econ.adapters import research_lifetime_timing as L
from econ.adapters.facts import facts_from_run
from econ.adapters.rows import Budget

LIFE = "lifetime."


def _run(**facts):
    logs: list[str] = []
    res = R.run_all(facts_from_run(**facts), budget=Budget(), log=logs.append)
    return res, logs


def _all(res, adapter=None):
    rows = [r for k in ("rows", "not_applicable", "not_computed", "model_notes") for r in res[k]
            if r["adapter"].startswith(LIFE) and r["adapter"] != "lifetime.dpyd_composed_mortality"]
    return [r for r in rows if adapter is None or r["adapter"] == adapter or r["adapter"].startswith(adapter + ".")]


def _one(res, adapter, bucket):
    got = [r for r in res[bucket] if r["adapter"] == adapter or r["adapter"].startswith(adapter + ".")]
    assert got, (adapter, bucket, [r["adapter"] for r in _all(res)])
    return got[0]


def _brca1(sex="female", age=45.0, observed=True, **extra):
    return dict(sex=sex, age=age, age_is_observation=observed,
                clinical_findings=[{"gene": "BRCA1", "zygosity": "heterozygous", "category": "actionable"}], **extra)


def _cftr(state="recessive_carrier"):
    return dict(carrier={"carriers": [{"gene": "CFTR", "clinical_state": state}], "affected": []})


# -- the family as a whole ---------------------------------------------------------------------------------------------------

def test_an_empty_genome_runs_every_adapter_with_a_reason():
    res, logs = _run()
    keys = {a.key for a in L.ADAPTERS}
    assert len(keys) == 11 and all(k.startswith(LIFE) for k in keys)
    seen = {r["adapter"].split(".person")[0] for r in _all(res)}
    assert keys <= seen
    assert not res["not_computed"] or all(not r["adapter"].startswith(LIFE) for r in res["not_computed"])
    assert [x for x in logs if "lifetime" in x] == []


def test_every_module_is_named_and_the_library_is_listed():
    named = {m for a in L.ADAPTERS for m in a.modules}
    assert set(L.MODULES) <= named
    assert "econ.research.value_of_knowing_earlier" in L.MODULES


def test_no_row_reaches_the_main_report_or_carries_a_typed_result():
    res, _ = _run(**{**_brca1(), **_cftr(), "clinical_findings": [{"gene": "BRCA1", "zygosity": "heterozygous"}, {"gene": "RYR1"}]})
    rows = [r for r in res["rows"] if r["adapter"].startswith(LIFE)]
    assert len(rows) >= 8
    assert not any(r["main_report"] for r in rows)
    assert not [r for r in rows if r["alternative_to"] or r["headline_refused"]]
    from econ.lifetime.outputs import headline_only
    assert headline_only([]) == []                       # no typed lifetime result is carried, so nothing can be admitted


def test_results_are_deterministic():
    kw = dict(**_brca1(), **_cftr())
    a, _ = _run(**kw)
    b, _ = _run(**kw)
    strip = lambda res: [(r["model_key"], r["display"], r["value"], r["low"], r["high"]) for r in _all(res)]  # noqa: E731
    assert strip(a) == strip(b)


def test_prose_is_american_english():
    res, _ = _run(**{**_brca1(), **_cftr(), "clinical_findings": [{"gene": "BRCA1"}, {"gene": "RYR1"}, {"gene": "ABCD1"}]})
    text = " ".join(str(v) for r in _all(res) for v in (r["label"], r["reason"], r["caveat"], r["basis"], r["display"],
                                                       [d["text"] for d in r["details"]]))
    assert not re.search(r"counsell|licen[cs]e\b(?<!license)|hospitalis|behaviour|programme|organis|recognis|summaris|minimis",
                         text, re.I), re.findall(r"\w*(?:counsell|hospitalis|behaviour|programme)\w*", text, re.I)


# -- R2 ACMG ----------------------------------------------------------------------------------------------------------------

def test_the_acmg_note_is_always_there_and_never_says_reportable():
    res, _ = _run()
    note = _one(res, "lifetime.acmg_sf", "model_notes")
    assert "version 3.3" in note["reason"] and "84 genes" in note["reason"] and "81" in note["reason"]
    assert "RYR1" in note["reason"] and "ABCD1" in note["reason"] and "40568962" not in note["reason"]
    assert "is a reportable" not in note["reason"] and "does not decide whether" in note["reason"]
    assert not [r for r in res["rows"] if r["adapter"].startswith("lifetime.acmg_sf")]      # no gene, no person line


def test_listed_genes_get_a_membership_line_with_their_rules():
    res, _ = _run(sex="female", clinical_findings=[{"gene": "RYR1", "zygosity": "heterozygous"},
                                                   {"gene": "ABCD1", "zygosity": "heterozygous"}, {"gene": "MYH7"}])
    row = _one(res, "lifetime.acmg_sf", "rows")
    d = {x["text"] for x in row["details"]}
    assert row["quantity"] == "STATE" and row["value"] is None and row["main_report"] is False
    assert any("malignant hyperthermia" in t and t.startswith("RYR1 is one of") for t in d)
    assert any("single heterozygous ABCD1 variant is not reported" in t and "female falls under that rule" in t for t in d)
    assert any(t.startswith("MYH7 is one of") and "malignant" not in t for t in d)
    assert row["caveat"].startswith("Research model, not clinically supported") and "stands" in row["caveat"]


def test_a_male_abcd1_row_does_not_claim_the_female_rule_and_an_unlisted_gene_adds_nothing():
    res, _ = _run(sex="male", clinical_findings=[{"gene": "ABCD1", "zygosity": "hemizygous"}])
    row = _one(res, "lifetime.acmg_sf", "rows")
    assert "female falls" not in " ".join(x["text"] for x in row["details"])
    # CDH1 is flagged by the screen's own table but is not on the v3.3 list: the note says nothing about it
    res, _ = _run(clinical_findings=[{"gene": "CDH1", "acmg_secondary": True}, {"gene": "EPCAM", "acmg_secondary": True}])
    assert not [r for r in res["rows"] if r["adapter"].startswith("lifetime.acmg_sf")]
    assert "CDH1" not in _one(res, "lifetime.acmg_sf", "model_notes")["reason"]


# -- R7 discovery modifiers, T5 states ----------------------------------------------------------------------------------------

def test_discovery_modifiers_carry_directions_and_missing_parameters_only():
    res, _ = _run()
    r = _one(res, "lifetime.discovery_modifiers", "not_applicable")
    assert r["applicability_scope"] == "model" and r["value"] is None
    t = r["reason"]
    assert "magnitude unsupported" in t and "Parameters a study would have to supply" in t and "synthetic baselines are never used" in t
    assert "lowers" in t and "indeterminate" in t and "usual care time to" in t
    assert not re.search(r"\d", t.replace("version", "")), re.findall(r"\S*\d\S*", t)         # no number at all
    assert "econ" not in t and "_" not in t
    assert set(r["modules"]) >= {"econ.research.discovery_modifiers", "econ.research.value_of_knowing_earlier"}


def test_a_recorded_context_is_still_not_a_baseline():
    from core.clinical_state_context import ClinicalStateContext, Diagnosis, DiagnosisStatus
    state = ClinicalStateContext(diagnoses=(Diagnosis("x", status=DiagnosisStatus.ACTIVE),))
    res, _ = _run(clinical_state=state)
    assert "records a diagnosis or a family history" in _one(res, "lifetime.discovery_modifiers", "not_applicable")["reason"]


def test_the_cohort_state_model_cannot_run_today():
    res, _ = _run(**_brca1())
    r = _one(res, "lifetime.brca1_states", "not_applicable")
    assert r["applicability_scope"] == "model" and "synthetic" in r["reason"] and "9 states" in r["reason"]


# -- R8 and R15 -------------------------------------------------------------------------------------------------------------

def _pgx_row(**kw):
    base = {"finding": "gene drug", "outcome_value": 123456.0, "result_bookable": True, "result_qualification": "EVIDENCE_QUALIFIED",
            "result_qualification_detail": {"dimensions": [{"dimension": "comparator", "established": True},
                                                           {"dimension": "attribution", "established": True}]}}
    base.update(kw)
    return base


def test_dual_run_shows_counts_by_category_and_no_legacy_dollar(capsys):
    rows = [_pgx_row(), _pgx_row(result_bookable=False), _pgx_row(result_bookable=False, result_qualification="SYNTHETIC")]
    res, logs = _run(economics_result={"findings_with_economics": rows})
    t = _one(res, "lifetime.dual_run", "model_notes")["reason"]
    assert "3 pharmacogenomic economics rows" in t and "same question same result: 1" in t and "unresolved evidence: 2" in t
    assert "none is in the bug category" in t
    assert "$" not in t and "123" not in t and "outcome" not in t
    assert "WARNING" not in capsys.readouterr().out and not [x for x in logs if "lifetime.dual_run" in x]


def test_a_bug_count_writes_a_run_log_warning(monkeypatch, capsys):
    from econ.research import dual_run as D
    real = D.reconcile_rows(rows := [_pgx_row()])[0]
    bug = D.Reconciliation(**{**real.__dict__, "category": D.Difference.BUG})
    monkeypatch.setattr(D, "reconcile_rows", lambda *_a, **_k: [bug, bug])
    res, _ = _run(economics_result={"findings_with_economics": rows})
    assert "2 row(s) are in the bug category" in _one(res, "lifetime.dual_run", "model_notes")["reason"]
    out = capsys.readouterr().out
    assert "WARNING: research model lifetime.dual_run: 2 economics row(s) fall in the BUG reconciliation category" in out


def test_pathway_decisions_are_a_cross_tab_of_counts():
    res, _ = _run()
    t = _one(res, "lifetime.pathway_decisions", "model_notes")["reason"]
    assert re.search(r"\d+ economics rows were each given a decided comparator", t) and "All comparators decided: yes" in t
    assert re.search(r"comparator \w[\w ]* with attribution \w[\w ]*: \d+", t) and "$" not in t


# -- R29 and R30 -------------------------------------------------------------------------------------------------------------

def test_a_cftr_carrier_gets_the_live_decision_and_the_four_test_costs():
    res, _ = _run(**_cftr())
    state = _one(res, "lifetime.reproductive_state", "rows")
    assert state["quantity"] == "STATE" and state["value"] is None and state["main_report"] is False
    assert "revisit if plans change" in state["display"]["value"] and "Residual risk: unchanged" in state["display"]["value"]
    assert "never this person" in state["caveat"] and "not recorded" in " ".join(d["text"] for d in state["details"])
    assert "$" not in " ".join(d["text"] for d in state["details"])
    costs = [r for r in res["rows"] if r["adapter"] == "lifetime.shared_cost_registry"]
    assert sorted(r["display"]["value"] for r in costs) == ["$435.07 per test", "$499.00 per test", "$556.60 per person screened",
                                                            "$97.22 per test"]
    for r in costs:
        assert r["quantity"] == "COST" and r["perspective"] == "prospective child" and r["price_year"] == 2026
        assert r["main_report"] is False and r["decision_key"] is None and r["payer_cost"] is None
        assert "partner and a prospective child" in r["basis"] and "not this person's own economic value" in str(r["details"])
        assert "Medicare" in r["basis"] and "cost of one test, not a value" in r["caveat"]


@pytest.mark.parametrize("carrier,why", [
    (None, "no CFTR recessive-carrier result"),
    ({"carriers": [], "affected": [{"gene": "CFTR"}]}, "not a recessive-carrier state"),
    ({"carriers": [{"gene": "CFTR", "clinical_state": "modifier_dependent"}], "affected": []}, "modifier dependent"),
    ({"carriers": [{"gene": "HBB", "clinical_state": "recessive_carrier"}], "affected": []}, "no CFTR recessive-carrier result"),
])
def test_cftr_rows_do_not_apply_without_a_recessive_carrier(carrier, why):
    res, _ = _run(carrier=carrier)
    for key in ("lifetime.reproductive_state", "lifetime.shared_cost_registry"):
        assert why in _one(res, key, "not_applicable")["reason"]
    assert not [r for r in res["rows"] if r["adapter"] in ("lifetime.reproductive_state", "lifetime.shared_cost_registry")]


def test_a_clinical_variant_carrier_finding_counts_and_a_recorded_context_changes_the_state():
    res, _ = _run(clinical_findings=[{"gene": "CFTR", "category": "carrier"}])
    assert _one(res, "lifetime.reproductive_state", "rows")
    from core.clinical_state_context import (
        ClinicalStateContext,
        PartnerTestingStatus,
        ReproductiveContext,
        ReproductivePlanning,
    )
    rc = ReproductiveContext(planning=ReproductivePlanning.ACTIVELY_PLANNING, partner_testing=PartnerTestingStatus.NOT_TESTED)
    res, _ = _run(**_cftr(), clinical_state=ClinicalStateContext(reproductive=rc))
    row = _one(res, "lifetime.reproductive_state", "rows")
    assert "revisit if plans change" not in row["display"]["value"] and "reproductive context was read as recorded" in row["caveat"]


def test_a_cost_outside_the_price_year_shows_no_dollar(monkeypatch):
    from econ.research import shared_cost_registry as S
    old = S.COSTS["C30"]
    monkeypatch.setitem(S.COSTS, "C30", S.CostItem(**{**old.__dict__, "price_year": 2025}))
    res, _ = _run(**_cftr())
    notes = [r for r in res["model_notes"] if r["adapter"] == "lifetime.shared_cost_registry"]
    assert len(notes) == 1 and "$" not in notes[0]["reason"] and "no history" in notes[0]["reason"]
    assert len([r for r in res["rows"] if r["adapter"] == "lifetime.shared_cost_registry"]) == 3


# -- T1, T3 ------------------------------------------------------------------------------------------------------------------

def test_the_scorecard_and_hazard_ratio_notes():
    res, _ = _run()
    sc = _one(res, "lifetime.archetype_scorecard", "model_notes")["reason"]
    assert "DPYD" in sc and "BRCA1" in sc and "Familial hypercholesterolemia" in sc and "not because they are the most valuable" in sc
    hr = _one(res, "lifetime.brca1_mortality_hr", "model_notes")
    assert "About half" in hr["reason"] and "31302855" in hr["reason"] and hr["genes"] == []
    assert "%" not in hr["reason"] and "BRCA1 result was reported" not in hr["reason"]
    res, _ = _run(**_brca1())
    hr = _one(res, "lifetime.brca1_mortality_hr", "model_notes")
    assert hr["genes"] == ["BRCA1"] and "values no surgery decision" in hr["reason"]


# -- T2 and T4 --------------------------------------------------------------------------------------------------------------

def test_a_male_carrier_gets_the_modules_own_refusal():
    res, _ = _run(**_brca1(sex="male"))
    for key in ("lifetime.brca1_decision_problem", "lifetime.brca1_penetrance"):
        t = _one(res, key, "not_applicable")["reason"]
        assert "eligibility rule refuses" in t and "female BRCA1 carriers only" in t and "got MALE" in t


@pytest.mark.parametrize("kw,why", [
    (dict(sex="unknown - sex sources conflict"), "sex is not established"),
    (dict(sex=None), "sex is not established"),
    (dict(age=15.0), "outside the modeled range"),
    (dict(age=95.0), "outside the modeled range"),
])
def test_other_brca1_refusals(kw, why):
    base = dict(sex="female", age=45.0, observed=True)
    base.update(kw)
    res, _ = _run(**_brca1(**base))
    assert why in _one(res, "lifetime.brca1_decision_problem", "not_applicable")["reason"]
    assert why in _one(res, "lifetime.brca1_penetrance", "not_applicable")["reason"]


def test_no_brca1_result_means_neither_applies():
    res, _ = _run(sex="female", age=45.0, age_is_observation=True, clinical_findings=[{"gene": "BRCA2"}])
    for key in ("lifetime.brca1_decision_problem", "lifetime.brca1_penetrance"):
        assert "no BRCA1 pathogenic or likely pathogenic variant" in _one(res, key, "not_applicable")["reason"]


def test_the_question_is_stated_without_an_age_but_no_risk_is():
    res, _ = _run(**_brca1(age=45.0, observed=False))
    q = _one(res, "lifetime.brca1_decision_problem", "rows")
    assert q["value"] is None and q["quantity"] == "STATE" and "cannot be checked" in str(q["details"])
    assert "no value computed" in q["display"]["value"] and "never 'status never known'" in str(q["details"])
    assert "age is not observed" in _one(res, "lifetime.brca1_penetrance", "not_applicable")["reason"]
    res, _ = _run(**_brca1(age=45.0, observed=True))
    assert "entry rules are met" in str(_one(res, "lifetime.brca1_decision_problem", "rows")["details"])


def test_remaining_risk_equals_the_conditional_risk_with_the_published_interval():
    from econ.lifetime.brca1 import penetrance as P
    res, _ = _run(**_brca1(age=45.0))
    rows = {r["model_key"]: r for r in res["rows"] if r["adapter"] == "lifetime.brca1_penetrance"}
    assert set(rows) == {"lifetime:brca1_penetrance:breast", "lifetime:brca1_penetrance:ovarian"}
    for name, curve in P.CURVES.items():
        r = rows[f"lifetime:brca1_penetrance:{name}"]
        assert r["value"] == round(curve.conditional_remaining_risk(45, 80), 4)
        assert r["low"] < r["value"] < r["high"] and r["quantity"] == "PROBABILITY" and r["main_report"] is False
        assert r["sources"] == ["PMID 32676552"] and r["price_year"] is None and "$" not in r["display"]["value"]
        assert "between age 45 and 80" in r["display"]["value"] and "not a confidence interval" in r["interval_kind"]
        assert "not a personal prediction" in r["caveat"] and "no breast or ovarian cancer to date" in r["caveat"]
        assert round(r["value"] * 100, 1) in r["figures"]


def test_the_interval_is_withheld_where_it_reaches_below_the_risk_already_passed():
    res, _ = _run(**_brca1(age=70.0))
    r = next(x for x in res["rows"] if x["model_key"].endswith("breast"))
    assert r["low"] is None and r["high"] is None and "no interval shown" in r["interval_kind"] and "range" not in r["display"]["value"]
    assert 0.0 < r["value"] < 1.0


def test_at_eighty_there_is_no_remaining_risk_row():
    res, _ = _run(**_brca1(age=80.0))
    assert "past age 80" in _one(res, "lifetime.brca1_penetrance", "not_applicable")["reason"] or \
        "at or past age 80" in _one(res, "lifetime.brca1_penetrance", "not_applicable")["reason"]


# -- isolation --------------------------------------------------------------------------------------------------------------

@pytest.mark.parametrize("module,attr,facts,adapter", [
    ("econ.research.dual_run", "reconcile_rows", {}, "lifetime.dual_run"),
    ("econ.research.pathway_decisions", "reconcile", {}, "lifetime.pathway_decisions"),
    ("econ.research.reproductive_state", "resolve_reproductive_state", _cftr(), "lifetime.reproductive_state"),
    ("econ.research.shared_cost_registry", "costs_for", _cftr(), "lifetime.shared_cost_registry"),
    ("econ.lifetime.archetype_scorecard", "selected", {}, "lifetime.archetype_scorecard"),
    ("econ.lifetime.brca1.mortality_hr_audit", "AUDITS", {}, "lifetime.brca1_mortality_hr"),
    ("econ.lifetime.brca1.penetrance", "CURVES", _brca1(), "lifetime.brca1_penetrance"),
])
def test_a_failing_target_is_not_computed_with_a_log_line(monkeypatch, module, attr, facts, adapter):
    import importlib
    mod = importlib.import_module(module)
    if attr in ("CURVES", "AUDITS"):
        monkeypatch.setattr(mod, attr, {})                                    # a missing entry: KeyError inside compute
    else:
        def boom(*_a, **_k):
            raise RuntimeError("boom")
        monkeypatch.setattr(mod, attr, boom)
    res, logs = _run(**facts)
    bad = [r for r in res["not_computed"] if r["adapter"] == adapter]
    assert bad and bad[0]["reason"] and any(f"research model {adapter} not computed" in x for x in logs)
    assert [r for k in ("rows", "model_notes") for r in res[k] if r["adapter"] == adapter] == []


def test_a_failing_applicability_check_is_not_computed(monkeypatch):
    from econ.lifetime.brca1 import states
    monkeypatch.setattr(states, "initial_occupancy", lambda: {})
    res, logs = _run()
    assert any(r["adapter"] == "lifetime.brca1_states" for r in res["not_computed"])
    assert any("research model lifetime.brca1_states not computed" in x for x in logs)


def test_the_facts_are_not_changed():
    kw = dict(**_brca1(), **_cftr(), economics_result={"findings_with_economics": [_pgx_row()]})
    facts = facts_from_run(**kw)
    import copy
    before = copy.deepcopy((facts.carrier, facts.economics_result, facts.clinical_findings))
    R.run_all(facts, budget=Budget(), log=lambda s: None)
    assert (facts.carrier, facts.economics_result, facts.clinical_findings) == before
