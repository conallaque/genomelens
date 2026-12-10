# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Phase 9 family B3a: the X-linked Alport case result, the life-course model's place, and the relatives', option-value and
population libraries (`econ/adapters/research_alport.py`).

SYNTHETIC TEST FIXTURES -- NOT A REAL PERSON. Each genome is one hand-made ClinVar row (COL4A5, or an autosomal Alport gene) run
through the production engine (`analyze_health_economics`, then `analyze_value_of_information`), so the modeled total the adapters
read is the engine's own, and the person's age reaches `person_inputs` with its provenance, as a run's does. What is pinned:

- the gates, in order: the gene (autosomal Alport refused apart), the sex, the hemizygous call, an observed age ("not supplied"
  and "stated for the run" worded apart), the engine's row (an age it refuses gives its own reason);
- the case result adds the cost per QALY gained and the payer-timing table and never the engine's value; it reproduces the run's
  row to the cent or shows nothing; its `*_2019` keys are 2026 dollars; no subprocess runs during a run, and `run_case` keeps
  asking git by default;
- the life-course row waits for the project's mapping (decision 4) while none is installed;
- the relatives' value is another beneficiary, kept apart and never on the main report; the option value names the three
  probabilities a run lacks; population scaling is a model note;
- isolation, determinism, and no module or file name in any text a public page could print.
"""
from __future__ import annotations

import contextlib
import io
import json
import subprocess
from functools import cache

import pytest

from econ.adapters import registry as R
from econ.adapters import research_alport as A
from econ.adapters.facts import facts_from_run
from econ.adapters.rows import RESEARCH_CAVEAT, Budget, price_year, restate_usd, usd_text


@cache
def _engine(age: float | None, sex: str = "male", zyg: str = "hemizygous", sig: str = "Pathogenic", gene: str = "COL4A5",
            provenance: str = "user_supplied", drugs: tuple[str, ...] = ()) -> tuple[dict, dict]:
    """(clinical-variant screen, value-of-information result) of a synthetic genome with one ClinVar row, as a run builds them."""
    import econ.health_economics as he
    import econ.value_of_information as voi
    from core.person_attribute import stated_assumption, user_supplied
    from risk.clinical_variants import _classify
    v = {"chrom": "X" if gene == "COL4A5" else "2", "pos": 100, "ref": "C", "alt": "T", "gene": gene,
         "condition": "Alport_syndrome", "significance": sig, "stars": 2, "vc": "SNV", "is_vus": False, "zygosity": zyg, "mc": ""}
    person: dict = {"sex": sex, "current_drugs": list(drugs)}
    if age is not None:
        attr = (stated_assumption("age", age, "one demonstration age for every sample") if provenance == "stated_assumption"
                else user_supplied("age", age, "self-reported with --age"))
        person.update(age=age, age_attribute=attr.as_dict())
    with contextlib.redirect_stdout(io.StringIO()):
        cvr = _classify([v], 1000, sex)
        econ = he.analyze_health_economics({}, None, clinical_variants_result=cvr, person=person)
        r = voi.analyze_value_of_information(econ, cvr, None, input_type="wgs", n_mc=40, seed=1, person=person)
    return cvr, r


def _facts(age: float | None = 10.0, **kw):
    cvr, r = _engine(age, **kw)
    rec = r["person_inputs"]["age"]
    return facts_from_run(sex=kw.get("sex", "male"), age=rec["value"], age_is_observation=rec["is_observation"],
                          age_source=rec["provenance"], clinical_findings=cvr["findings"], modeled_total=r["modeled_total"],
                          current_drugs=kw.get("drugs", ()))


def _run(facts=None):
    logs: list[str] = []
    res = R.run_all(facts or facts_from_run(), budget=Budget(), log=logs.append)
    return res, logs


def _mine(res) -> dict[str, dict]:
    return {r["model_key"]: r for k in ("rows", "not_applicable", "not_computed", "model_notes") for r in res[k]
            if r["adapter"].startswith("alport.")}


def _prow(facts):
    return next(r for r in facts.modeled_total["decisions"] if r["decision"] == A.PATHWAY_KEY)


@pytest.fixture(scope="module")
def boy10():
    return _run(_facts(10.0))


# ── the gates ────────────────────────────────────────────────────────────────────────────────────────────────────────────

def test_no_alport_model_applies_to_a_genome_without_a_col4a5_finding():
    res, logs = _run()
    mine = _mine(res)
    assert set(mine) == {"alport.case_result", "alport.lifecourse", "alport.relatives", "alport.option_value",
                         "alport.population"} and not logs
    for k in ("alport.case_result", "alport.lifecourse"):
        assert mine[k]["status"] == "not_applicable" and "no COL4A5 pathogenic or likely pathogenic finding" in mine[k]["reason"]
        assert mine[k]["modules"] and mine[k]["modules_used"] == mine[k]["modules"]
    assert mine["alport.relatives"]["status"] == mine["alport.option_value"]["status"] == "not_applicable"
    assert mine["alport.population"]["status"] == "not_applicable"
    assert not [r for r in res["model_notes"] if r["adapter"].startswith("alport.")]   # the model-notes list stays the pediatric one's


def test_autosomal_alport_is_refused_with_its_own_reason():
    res, _ = _run(_facts(10.0, gene="COL4A3", zyg="heterozygous"))
    r = _mine(res)["alport.case_result"]
    assert r["status"] == "not_applicable" and "autosomal Alport (COL4A3) is not covered" in r["reason"]


@pytest.mark.parametrize(("kw", "words"), [
    ({"sex": "female", "zyg": "heterozygous"}, "not resolved as male"),
    ({"zyg": "heterozygous"}, "heterozygous in a male (discordant"),
    ({"sig": "Conflicting_classifications_of_pathogenicity"}, "no COL4A5 pathogenic or likely pathogenic finding"),
])
def test_a_woman_a_discordant_male_call_or_a_conflicting_classification_is_not_valued(kw, words):
    res, _ = _run(_facts(10.0, **kw))
    for k in ("alport.case_result", "alport.lifecourse"):
        r = _mine(res)[k]
        assert r["status"] == "not_applicable" and words in r["reason"], r["reason"]


def test_an_age_that_is_not_observed_is_not_computed_and_says_which():
    none, _ = _run(_facts(None))                                     # no age: the model's horizon default
    stated, _ = _run(_facts(10.0, provenance="stated_assumption"))   # one demonstration age for every sample
    for k in ("alport.case_result", "alport.lifecourse"):
        a, b = _mine(none)[k], _mine(stated)[k]
        assert a["status"] == b["status"] == "not_computed"
        assert a["reason"].startswith("no age was supplied for this person")
        assert b["reason"].startswith("the run's age is stated for the run, not observed for this person")
    # the engine still prices the stated age (as research), so the gate is the adapter's, not a missing row
    assert any(r["decision"] == A.PATHWAY_KEY for r in _engine(10.0, provenance="stated_assumption")[1]["modeled_total"]["decisions"])


def test_an_age_the_engine_refuses_gives_the_engines_own_reason():
    res, _ = _run(_facts(30.0))
    for k in ("alport.case_result", "alport.lifecourse"):
        r = _mine(res)[k]
        assert r["status"] == "not_applicable" and "the engine prices no X-linked Alport row" in r["reason"]
        assert "at or after the age (assumed 15)" in r["reason"]


def test_a_boy_already_taking_an_ace_inhibitor_gets_the_engines_reason():
    res, _ = _run(_facts(10.0, drugs=("ramipril",)))
    r = _mine(res)["alport.case_result"]
    assert r["status"] == "not_applicable" and "already taking a medicine of the class" in r["reason"]


# ── R5: the case result ──────────────────────────────────────────────────────────────────────────────────────────────────

def test_the_case_result_adds_the_ratio_and_payer_timing_and_never_the_engines_value(boy10):
    res, logs = boy10
    assert not logs
    (row,) = [r for r in res["rows"] if r["adapter"] == "alport.case_result"]
    prod = _prow(_facts(10.0))
    dq, dc = prod["health"]["dqaly"], prod["health"]["dcost_2019"]
    assert row["value"] is None and row["low"] is None and row["high"] is None and row["decision_key"] == A.PATHWAY_KEY
    assert row["display"]["value"] == f"{usd_text(dc / dq)[0]} per QALY gained" == "$11,000 per QALY gained"
    assert row["quantity"] == "COST" and row["perspective"] == "healthcare payer" and row["price_year"] == price_year() == 2026
    assert not row["main_report"] and row["alternative_to"] is None and row["caveat"].startswith(RESEARCH_CAVEAT)
    assert "section B" in row["caveat"] and "value to relatives are not in it" in row["caveat"]
    timing = [d for d in row["details"] if d["label"] == "Payer timing"]
    assert [d["text"].split(":")[0] for d in timing] == ["1 year", "3 years", "5 years", "to age 18 (end of childhood)",
                                                         "10 years", "20 years", "30 years", "lifetime (to age 100)"]
    assert timing[-1]["figures"][0] == round(dc)                     # the lifetime row is the engine's own incremental cost
    text = json.dumps(row)
    nmb = prod["nmb"]
    assert f"${round(nmb):,}" not in text and round(nmb) not in row["figures"]      # the engine's value is never repeated


def test_the_case_results_2019_keys_are_2026_dollars():
    """The answer to the inventory's question: `*_2019` are legacy names. The case result restates the model's 2022 costs once,
    with the index `rows.restate_usd` uses, and adds the counseling visit restated from 2013; nothing is 2019 dollars."""
    from econ.pathways.kidney import alport_pathway as ap
    from econ.research import case_result as cr
    out = cr.run_case(cr.CaseRecord(label="SYN", gene="COL4A5", sex="male", age=10.0, zygosity="hemizygous",
                                    classification="Pathogenic"), identity=dict(A.RUN_IDENTITY))
    pt = out["payer_timing"]
    want = restate_usd(ap.cumulative_cost_difference(10.0, None), 2022) + restate_usd(250.0 + 95.0, 2013)
    assert pt["rows"][-1]["discounted_2019"] == pytest.approx(want, abs=0.01)
    assert out["headline"]["incremental_cost_2019"] == pytest.approx(want, abs=0.01)
    assert pt["unit"].startswith(f"{price_year()} US dollars")


def test_no_subprocess_runs_during_a_run_and_the_tools_keep_asking_git(monkeypatch):
    from econ.research import case_result as cr

    def no(*a, **k):
        raise AssertionError("a subprocess ran during a research model")
    facts = _facts(10.0)
    monkeypatch.setattr(subprocess, "run", no)
    monkeypatch.setattr(subprocess, "Popen", no)
    for a in A.ADAPTERS:
        if a.applies(facts).applies:
            a.compute(facts, Budget())
    (row,) = A._case_compute(facts, Budget())
    assert row.status == "computed"
    monkeypatch.undo()
    monkeypatch.setattr(cr, "_engine_identity", lambda: {"commit": "asked git"})
    rec = cr.CaseRecord(label="SYN", gene="COL4A5", sex="male", age=10.0, zygosity="hemizygous", classification="Pathogenic")
    assert cr.run_case(rec)["engine"] == {"commit": "asked git"}                    # the tools' default is unchanged
    given = cr.run_case(rec, identity=dict(A.RUN_IDENTITY))
    assert given["engine"] == dict(A.RUN_IDENTITY) and given["hashes"] == cr.run_case(rec)["hashes"]


def test_a_case_result_that_does_not_reproduce_the_runs_row_is_not_shown():
    import copy
    facts = _facts(10.0)
    mt = copy.deepcopy(dict(facts.modeled_total))
    next(r for r in mt["decisions"] if r["decision"] == A.PATHWAY_KEY)["health"]["dcost_2019"] += 1.0
    (row,) = A._case_compute(facts_from_run(**{**facts.__dict__, "modeled_total": mt}), Budget())
    assert row.status == "not_computed" and "does not reproduce this run's row to the cent (incremental cost)" in row.reason


def test_the_input_record_names_a_missing_field(monkeypatch):
    real = A._case_input
    monkeypatch.setattr(A, "_case_input", lambda facts, f: {k: v for k, v in real(facts, f).items() if k != "zygosity"})
    (row,) = A._case_compute(_facts(10.0), Budget())
    assert row.status == "not_computed" and "the input record was refused" in row.reason and "zygosity" in row.reason


def test_a_failing_case_result_is_isolated(monkeypatch):
    from econ.research import case_result as cr

    def boom(*a, **k):
        raise RuntimeError("model failed")
    monkeypatch.setattr(cr, "run_case", boom)
    res, logs = _run(_facts(10.0))
    r = _mine(res)["alport.case_result"]
    assert r["status"] == "not_computed" and "RuntimeError" in r["reason"]
    assert any("research model alport.case_result not computed" in x for x in logs) and res["audits"]


# ── R3: the life-course model waits for the project's mapping ──────────────────────────────────────────────────────────────

def test_the_life_course_row_waits_for_the_owners_mapping(monkeypatch):
    monkeypatch.setattr(A, "LIFECOURSE_ROWS", None)          # commit A's state, with or without the reviewed mapping installed
    res, _ = _run(_facts(10.0))
    r = _mine(res)["alport.lifecourse"]
    assert r["status"] == "not_computed" and r["reason"] == A.MAPPING_PENDING and "decision 4" in r["reason"]
    assert next(a for a in A.ADAPTERS if a.key == "alport.lifecourse").heavy


# ── L7, L8, L9 ───────────────────────────────────────────────────────────────────────────────────────────────────────────

def test_the_relatives_value_is_another_beneficiary_kept_apart():
    mt = {"other_beneficiaries": [{"key": "carrier_syn_cascade", "label": "A synthetic finding: cascade testing of relatives",
                                   "beneficiary": "first-degree relatives", "value": 4321.0}]}
    res, _ = _run(facts_from_run(modeled_total=mt))
    r = _mine(res)["alport.relatives"]
    assert r["status"] == "not_computed" and r["perspective"] == "relatives" and not r["main_report"]
    assert "A synthetic finding" in r["reason"] and "nothing is added to the person's value" in r["reason"]
    assert "how many relatives there are, each relative's chance of carrying the variant" in r["reason"]   # the ledger's links
    assert "relatives (not the index person)" in r["reason"]                                              # the ledger's own words
    assert r["value"] is None and "4321" not in json.dumps(r) and "4,321" not in json.dumps(r)


def test_a_ledger_that_would_add_to_the_persons_value_is_not_shown(monkeypatch):
    from econ.lifecourse import family_ledger as fl
    real = fl.family_ledger
    monkeypatch.setattr(fl, "family_ledger", lambda *a, **k: {**real(*a, **k), "added_to_index_nmb": True})
    mt = {"other_beneficiaries": [{"key": "carrier_syn_cascade", "label": "A synthetic finding", "value": 4321.0}]}
    (row,) = A._relatives_compute(facts_from_run(modeled_total=mt), Budget())
    assert row.status == "not_computed" and "did not keep the relatives' value apart" in row.reason


def test_the_option_value_names_the_probabilities_the_module_asks_for(monkeypatch):
    from econ.totals.modeled_total import CODE_PEDIATRIC, EXCL_PEDIATRIC_DEFERRED
    mt = {"excluded": [{"label": "A synthetic adult-onset finding", "code": CODE_PEDIATRIC, "reason": EXCL_PEDIATRIC_DEFERRED}]}
    res, _ = _run(facts_from_run(modeled_total=mt))
    r = _mine(res)["alport.option_value"]
    assert r["status"] == "not_computed" and "A synthetic adult-onset finding" in r["reason"] and "three probabilities" in r["reason"]
    for words in ("still held at the age the action starts", "acted on then", "learned another way by then"):
        assert words in r["reason"]
    other = {"excluded": [{"label": "CYP2D6 in a child", "code": CODE_PEDIATRIC, "reason": "no value for a child"}]}
    assert _mine(_run(facts_from_run(modeled_total=other))[0])["alport.option_value"]["status"] == "not_applicable"
    from econ.lifecourse import option_value as ov

    def more(*, value_at_activation, activation_age, current_age, rate, p_information_retained, p_acted_on,
             p_identified_otherwise, p_still_eligible):
        raise AssertionError("never called")
    monkeypatch.setattr(ov, "deferred_option_value", more)          # a probability the module adds later is named too
    (row,) = A._option_compute(facts_from_run(modeled_total=mt), Budget())
    assert "four probabilities" in row.reason and "and still eligible" in row.reason and "p_" not in row.reason


def test_population_scaling_applies_to_no_genome_once_the_module_refuses(monkeypatch):
    res, _ = _run(_facts(10.0))
    r = _mine(res)["alport.population"]
    assert r["status"] == "not_applicable" and r["applicability_scope"] == "model"
    assert r["reason"].startswith("population-level; not a personal value")
    from econ.lifecourse import population as pop
    monkeypatch.setattr(pop, "program_value", lambda inp: {"net_value": 1.0})       # a module that priced a program from nothing
    r = _mine(_run()[0])["alport.population"]
    assert r["status"] == "not_computed" and r["value"] is None and "without its population inputs" in r["reason"]


# ── every row ────────────────────────────────────────────────────────────────────────────────────────────────────────────

def test_the_rows_are_deterministic_and_none_reaches_the_main_report(boy10):
    again, _ = _run(_facts(10.0))
    assert _mine(again) == _mine(boy10[0])
    assert not any(r["main_report"] for r in _mine(boy10[0]).values())


@pytest.mark.parametrize("age", [10.0, 30.0, None])
def test_no_text_names_a_module_or_a_file(age):
    import re
    res, _ = _run(_facts(age))
    for r in _mine(res).values():
        texts = [r["reason"], r["caveat"], r["basis"], *r["display"].values(), *(d["text"] for d in r["details"])]
        for t in texts:
            assert not re.search(r"\becon\.|\.py\b|\.json\b|break-even", t), t
            assert not re.search(r"\b[a-z]+_[a-z_]+\b", t.replace("X-linked", "")), t      # no snake_case keys


def test_every_module_of_the_family_is_named():
    named = {m for a in A.ADAPTERS for m in a.modules}
    assert named == set(A.MODULES) and len(A.MODULES) == 10
