# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The pharmacogenomic research models (Phase 9, batch B1), end to end through the registry, on synthetic inputs only.

Each genome is a hand-written PGx result (`pgx_per_gene`, `actionable_findings`), with the modeled total either the production engine's
own for a synthetic phenotype (as `tests/unit/_phase9_genomes.py` builds it) or a hand-written row naming the engine's decision. No
real genome is read. What is pinned, adapter by adapter: both `applies` branches and every not-applicable branch; the re-pricings
apply only beside the engine's own decision, name it in `alternative_to` and never reach the main report; population values carry
their badge; the exposure bracket and the exposure bounds are probabilities, never multiplied or added; the medication context reads
only the run's stated current drugs and never shows the module's synthetic cases; no guideline text is quoted; the frequency rows
keep "License NOT VERIFIED"; a failing module is isolated; the rows are deterministic.
"""
from __future__ import annotations

import contextlib
import io
import json
import re
from functools import cache

import pytest
from _phase9_genomes import dpyd_mt

from econ.adapters import registry as R
from econ.adapters import research_pgx as P
from econ.adapters.facts import facts_from_run
from econ.adapters.rows import POPULATION, RESEARCH_CAVEAT, Budget
from econ.pathways.testing.test_substitution import substitution_value

#: the three drug-action adapters are the owner's 2026-12-13 addition and have their own file (`test_drug_action_econ.py`)
_DRUG_ACTION = frozenset({"pgx.drug_action", "pgx.drug_action_gaps", "pgx.drug_drug_gene"})
KEYS = tuple(a.key for a in P.ADAPTERS if a.key not in _DRUG_ACTION)


@cache
def _engine_mt(gene: str, phenotype: str) -> str:
    """The production engine's modeled total for a synthetic PGx phenotype (JSON, so each test gets a fresh copy)."""
    import econ.health_economics as he
    import econ.value_of_information as voi
    person = {"sex": "female", "age": 50.0}
    with contextlib.redirect_stdout(io.StringIO()):
        econ = he.analyze_health_economics({"pgx_summary": {gene: {"phenotype": phenotype}}}, None, person=person)
        r = voi.analyze_value_of_information(econ, None, None, input_type="wgs", n_mc=40, seed=1, person=person)
    return json.dumps(r["modeled_total"])


def _clopidogrel_mt() -> dict:
    return json.loads(_engine_mt("CYP2C19", "Intermediate Metabolizer"))


def _gene(code: str, label: str, typed: int = 1) -> dict:
    return {"phenotype": label, "phenotype_code": code, "callable_variants": typed}


def _finding(gene: str, phenotype: str, drug: str, rec: str = "Change the drug or the dose.") -> dict:
    return {"gene": gene, "phenotype": phenotype, "drug": drug, "recommendation": rec}


IM, CLOP = "Intermediate Metabolizer (IM)", "Clopidogrel (Plavix)"


def _golden_like(**kw):
    """The synthetic golden genome's PGx shape: CYP2C19 IM (clopidogrel, and a standard-dose PPI) and SLCO1B1 intermediate
    function (simvastatin), a chip input, the engine's own clopidogrel decisions."""
    base = dict(
        pgx_per_gene={"CYP2C19": _gene("IM", IM), "SLCO1B1": _gene("IM", "Intermediate Function (IM-like)")},
        pgx_actionable=[_finding("CYP2C19", IM, CLOP), _finding("CYP2C19", IM, "PPIs (omeprazole)", "Standard dose; good response."),
                        _finding("SLCO1B1", "Intermediate Function (IM-like)", "Simvastatin")],
        modeled_total=_clopidogrel_mt(), input_type="chip", ancestry="EUR", available_genes={"CYP2C19", "SLCO1B1"}, age=35.0,
        substitution_econ=substitution_value(input_type="chip"))
    base.update(kw)
    return facts_from_run(**base)


def _rich(**kw):
    """Every B1 adapter applies: CYP2C19 IM and TPMT IM on a whole-genome input, the engine's clopidogrel decisions and a
    hand-written thiopurine decision, the replacement-cost arm of a whole genome."""
    mt = _clopidogrel_mt()
    mt["decisions"].append({"decision": "thiopurine", "genes": ["TPMT"], "nmb": 12.0})
    base = dict(
        pgx_per_gene={"CYP2C19": _gene("IM", IM, 2), "TPMT": _gene("IM", IM, 2), "NUDT15": _gene("NM", "Normal Metabolizer (NM)")},
        pgx_actionable=[_finding("CYP2C19", IM, CLOP), _finding("TPMT", IM, "Azathioprine, 6-Mercaptopurine, Thioguanine")],
        modeled_total=mt, input_type="wgs", ancestry="EUR", available_genes={"CYP2C19", "TPMT", "NUDT15"},
        substitution_econ=substitution_value(input_type="wgs"))
    base.update(kw)
    return facts_from_run(**base)


def _run(facts):
    logs: list[str] = []
    res = R.run_all(facts, budget=Budget(), log=logs.append)
    return res, logs


def _b1(res) -> dict[str, dict]:
    return {r["model_key"]: r for k in ("rows", "not_applicable", "not_computed", "model_notes") for r in res[k]
            if str(r["adapter"]).startswith("pgx.") and r["adapter"] not in _DRUG_ACTION}


def _text(r: dict) -> str:
    return " ".join([r["label"], r.get("caveat") or "", r.get("reason") or "", r.get("basis") or "", r.get("interval_kind") or "",
                     *(r.get("display") or {}).values(), *(d["text"] for d in r.get("details") or ())])


@pytest.fixture(scope="module")
def golden():
    return _run(_golden_like())


@pytest.fixture(scope="module")
def rich():
    return _run(_rich())


# ── applicability ────────────────────────────────────────────────────────────────────────────────────────────────────────

def test_no_pgx_model_applies_to_a_genome_without_a_pgx_result():
    res, logs = _run(facts_from_run())
    rows = _b1(res)
    assert set(rows) == set(KEYS) and len(KEYS) == 14 and not logs
    assert all(r["status"] == "not_applicable" and r["reason"] and r["modules"] for r in rows.values())


def test_the_golden_like_genome_gets_each_model_it_reaches(golden):
    res, logs = golden
    rows = _b1(res)
    assert not logs
    status = {k: r["status"] for k, r in rows.items()}
    assert {k for k, s in status.items() if s in ("computed", "conditional")} == {
        "pgx:exposure_bracket:clopidogrel", "pgx:exposure_bracket:simvastatin_myopathy_avoidance", "pgx:model_selection:clopidogrel",
        "pgx:medication_context:clopidogrel", "pgx:trigger:clopidogrel", "pgx:value_ledger:cyp2c19_clopidogrel", "pgx:exposure_tree",
        "pgx:cyp2c19_sensitivity", "pgx:conditional:cyp2c19", "pgx:linked_evidence:cyp2c19"}
    # RC2: the two models whose effect is not established now show their scenario values, labeled ESTIMATED
    assert {k for k, s in status.items() if s == "not_computed"} == set()
    assert all("ESTIMATED" in rows[k]["caveat"] for k in ("pgx:conditional:cyp2c19", "pgx:linked_evidence:cyp2c19"))
    assert {k for k, s in status.items() if s == "describes_model"} == {
        "pgx:evidence_search:clopidogrel", "pgx:evidence_search:simvastatin_myopathy_avoidance",
        "pgx:outcome_completeness:clopidogrel", "pgx:vha_antiplatelet"}
    assert {k for k, s in status.items() if s == "not_applicable"} == {
        "pgx:conditional:slco1b1", "pgx:model_selection:simvastatin_myopathy_avoidance", "pgx.phenotype_frequency",
        "pgx.replacement_testing"}
    assert "nothing to re-price" in rows["pgx:conditional:slco1b1"]["reason"]          # the engine prices no simvastatin decision
    assert "consumer array" in rows["pgx.replacement_testing"]["reason"]


def test_a_rapid_metabolizer_does_not_reach_the_clopidogrel_pathway():
    rm = "Rapid Metabolizer (RM)"
    std = "Standard dosing (slightly enhanced antiplatelet effect)."       # the PGx panel's own wording for this phenotype
    res, _ = _run(facts_from_run(pgx_per_gene={"CYP2C19": _gene("RM", rm)}, pgx_actionable=[_finding("CYP2C19", rm, CLOP, std)]))
    rows = _b1(res)
    assert all(r["status"] == "not_applicable" for r in rows.values())
    assert "standard dose" in rows["pgx:exposure_tree"]["reason"]          # listed by the panel, but no change in care


def test_the_engines_decision_alone_reaches_a_pathway():
    rows = _b1(_run(facts_from_run(modeled_total=dpyd_mt()))[0])
    assert rows["pgx:trigger:dpyd"]["status"] == "computed" and rows["pgx:value_ledger:dpyd_fluoropyrimidine"]["status"] == "conditional"
    assert rows["pgx:model_selection:dpyd"]["status"] == "not_computed"
    assert "no effect evidence has been reviewed" in rows["pgx:model_selection:dpyd"]["reason"]
    # RC2: the two-arm and linked-evidence models show the scenario effect's value, labeled ESTIMATED, with why
    for k in ("pgx:conditional:dpyd", "pgx:linked_evidence:dpyd"):
        assert rows[k]["status"] == "conditional" and "ESTIMATED" in rows[k]["caveat"], k
        assert "no effect evidence has been reviewed" in _text(rows[k]) or "historical controls" in _text(rows[k]), k


# ── the rules every row keeps ────────────────────────────────────────────────────────────────────────────────────────────

@pytest.mark.parametrize("which", ["golden", "rich"])
def test_every_value_keeps_the_row_rules_and_none_reaches_the_main_report(which, request):
    res, logs = request.getfixturevalue(which)
    from econ.totals import modeled_total as MT
    assert not logs
    production = set(MT.DECISIONS)
    for r in _b1(res).values():
        assert not r["main_report"], r["model_key"]
        assert r["model_key"] not in production and r["adapter"] not in production
        if r["status"] in ("computed", "conditional"):
            assert r["caveat"] and r["model_grade"], r["model_key"]
            assert (r.get("research_caveat") if r["value"] is not None or r["low"] is not None else r["caveat"]).startswith(
                RESEARCH_CAVEAT), r["model_key"]
            if r["quantity"] in ("NMB", "COST"):
                assert r["price_year"] == 2026 and r["value"] != 0 and r["alternative_to"], r["model_key"]
                assert r["decision_key"] is None
            if r["perspective"] == POPULATION:
                assert r["display"]["caption"].startswith(("POPULATION AVERAGE:", "POPULATION TESTING STRATEGY:")), r["model_key"]
    from report.pages.economics.research_models import main_rows
    assert not [r for r in main_rows(res) if str(r["adapter"]).startswith("pgx.")]


def test_no_guideline_text_is_quoted_and_no_synthetic_case_is_shown(rich, golden):
    from econ.research import pgx_medication_context as mc
    from econ.research.pgx_triggers import COUNTERFACTUALS
    quotes = [q for c in COUNTERFACTUALS.values() for q in re.split(r"\s*\.\.\.\s*|;\s*", c.guideline_quote) if len(q) > 25]
    assert quotes
    every = " ".join(_text(r) for res, _ in (rich, golden) for r in _b1(res).values())
    assert not [q for q in quotes if q.lower() in every.lower()]
    assert "cpic_data" not in every and ".json" not in every and "econ." not in every
    case = mc.CASE_B_CLOPIDOGREL_ACTIVE.medications[0]
    assert "*2/*2" not in every and "SYNTHETIC" not in every and case.start_date not in every and "post-PCI dual" not in every


# ── each model ───────────────────────────────────────────────────────────────────────────────────────────────────────────

def test_the_evidence_searches_are_model_notes_with_pmids_only(golden):
    from econ.research.blocked_pathway_research import RESEARCH
    note = _b1(golden[0])["pgx:evidence_search:clopidogrel"]
    p = RESEARCH["clopidogrel"]
    want = [c.pmid for c in p.effect_citations + p.other_citations + p.economic_arms if c.pmid]
    assert note["sources"] == [f"PMID {x}" for x in dict.fromkeys(want)] and all(x in note["reason"] for x in want)
    assert "stays blocked" in note["reason"]
    assert not any(c.note[:40] in note["reason"] for c in p.effect_citations if c.note)          # PMIDs only, no quotations


def test_the_conditional_model_shows_a_scenario_where_its_effect_is_not_supported(golden):
    """RC2: the base case stays withheld (it says why), and the model on the published point estimate is shown, labeled ESTIMATED."""
    from econ.research.conditional_pgx_model import build
    from econ.totals.health_economics import PGX_ECONOMICS
    r = _b1(golden[0])["pgx:conditional:cyp2c19"]
    spec = PGX_ECONOMICS["CYP2C19"]
    want = build(gene="CYP2C19", drug=spec["drug"], spec=spec, scenario_rrr=P.SCENARIO_RRR["CYP2C19"][0]).nmb
    assert r["value"] == pytest.approx(want) and r["caveat"].startswith("ESTIMATED")
    eff = {d["label"]: d["text"] for d in r["details"]}["Effect"]
    assert "HR 0.66" in eff and "not statistically significant" in eff and "withheld" in eff


def test_the_conditional_model_prices_a_supported_effect_as_a_value_if_prescribed():
    from econ.research.conditional_pgx_model import build
    from econ.totals.health_economics import PGX_ECONOMICS
    spec = PGX_ECONOMICS["TPMT"]
    want = build(gene="TPMT", drug=spec["drug"], spec=spec).nmb
    for current, live in ((("azathioprine",), "is live"), ((), "true modeled zero")):
        r = _b1(_run(_rich(current_drugs=current))[0])["pgx:conditional:tpmt"]
        assert r["status"] == "conditional" and r["quantity"] == "NMB" and r["value"] == pytest.approx(want)
        assert r["alternative_to"] == "thiopurine" and r["perspective"] == "healthcare payer" and not r["main_report"]
        details = {d["label"]: d["text"] for d in r["details"]}
        assert "not formed" in details["Expected value"] and live in details["Realized now"]
        assert all(s.startswith("PMID ") for s in r["sources"]) and r["sources"]


def test_the_exposure_bracket_is_a_probability_never_multiplied_into_a_value(golden):
    from econ.research.exposure_reconstruction import RECONSTRUCTED
    r = _b1(golden[0])["pgx:exposure_bracket:clopidogrel"]
    want = RECONSTRUCTED["clopidogrel"]
    assert (r["quantity"], r["value"], r["low"], r["high"]) == ("PROBABILITY", None, want.lower, want.upper)
    assert "$" not in _text(r) and "never multiplied into a value" in r["caveat"] and "31-fold" in _text(r)
    res, _ = _run(facts_from_run(pgx_per_gene={"HLA-B*57:01": _gene("POS", "Positive")},
                                 pgx_actionable=[_finding("HLA-B*57:01", "Positive", "Abacavir (HIV)")]))
    nr = _b1(res)["pgx:exposure_bracket:abacavir"]
    # M-25: a printed figure stands where the exposure is not reconstructed (the lifetime risk of an HIV diagnosis, CDC)
    assert nr["status"] == "computed" and nr["quantity"] == "PROBABILITY" and nr["value"] is None
    assert (round(nr["low"], 4), round(nr["high"], 4)) == (0.0040, 0.0147) and "28325538" in _text(nr)
    assert "not the chance of taking the drug" in nr["caveat"] and "not reconstructed" in nr["caveat"] and "$" not in _text(nr)


def test_linked_evidence_names_the_missing_part_and_prices_only_a_sourced_chain():
    from econ.research.linked_evidence import evaluate
    res, logs = _run(_rich())
    rows = _b1(res)
    # RC2: the unmeasured effect and the unsourced part are shown as ESTIMATED values that name what is assumed
    c = rows["pgx:linked_evidence:cyp2c19"]
    assert c["status"] == "conditional" and "not measured" in _text(c) and "at least 0.31" in _text(c) and c["caveat"].startswith("ESTIMATED")
    t = rows["pgx:linked_evidence:tpmt"]
    assert t["status"] == "conditional" and "cost per event" in _text(t) and t["caveat"].startswith("ESTIMATED")
    hla = facts_from_run(pgx_per_gene={"HLA-B*57:01": _gene("POS", "Positive")},
                         pgx_actionable=[_finding("HLA-B*57:01", "Positive", "Abacavir (HIV)")],
                         modeled_total={"decisions": [{"decision": "abacavir", "genes": ["HLA-B*57:01"], "nmb": 3.0}]})
    r = _b1(_run(hla)[0])["pgx:linked_evidence:hla_b_57_01"]
    want = evaluate(P._decision("HLA-B*57:01", "abacavir", P._chains()["HLA-B*57:01"]))
    assert r["status"] == "conditional" and r["value"] == pytest.approx(want["value_usd"]) and want["tier"] == "evidence"
    assert r["alternative_to"] == "abacavir" and r["price_year"] == 2026 and not logs
    assert "carries the registered chain's citation" in {d["label"]: d["text"] for d in r["details"]}["Tier"]


def test_outcome_completeness_is_a_model_note(golden):
    r = _b1(golden[0])["pgx:outcome_completeness:clopidogrel"]
    assert r["status"] == "describes_model" and "one-sided" in r["reason"] and "bleeding" in r["reason"]


def test_model_selection_badges_the_per_tested_strategy_and_restates_its_cost(golden):
    from econ.parameters import params
    from econ.parameters.currency import inflate_usd
    from econ.research.vha_antiplatelet_model import build
    m = build()
    r = _b1(golden[0])["pgx:model_selection:clopidogrel"]
    want = params.value("wtp_per_qaly") * m.delta_qaly_per_patient - inflate_usd(m.delta_cost_per_patient, 2020, 2026)
    unrestated = params.value("wtp_per_qaly") * m.delta_qaly_per_patient - m.delta_cost_per_patient          # the FY2020 cost set against the 2026 threshold: the figure the module used to give
    assert r["value"] == pytest.approx(want) and r["value"] != pytest.approx(unrestated)
    assert r["value"] == pytest.approx(m.net_monetary_benefit())                                      # F4 (2026-11-28): the module restates inside itself now, so the adapter and the module agree
    assert r["perspective"] == POPULATION and r["alternative_to"] == "clopidogrel" and r["sources"] == ["PMID 35652783"]
    assert r["display"]["caption"].startswith("POPULATION TESTING STRATEGY:")
    rows = _b1(_run(_rich())[0])
    assert rows["pgx:model_selection:thiopurines_azathioprine_6_mercaptopurine"]["status"] == "describes_model"   # the R6 row's
    statin = _golden_like(modeled_total=dict(_clopidogrel_mt(), decisions=[{"decision": "statin_slco1b1", "nmb": 0.0}]))
    nr = _b1(_run(statin)[0])["pgx:model_selection:simvastatin_myopathy_avoidance"]
    assert nr["status"] == "not_computed" and "no model is selected" in nr["reason"]
    hla = facts_from_run(modeled_total={"decisions": [{"decision": "abacavir", "nmb": 3.0}]})
    assert _b1(_run(hla)[0])["pgx:model_selection:abacavir"]["status"] == "describes_model"


def test_model_selection_without_registered_parameters_says_so(monkeypatch):
    from econ.totals import health_economics as he
    monkeypatch.setattr(he, "PGX_ECONOMICS", {k: v for k, v in he.PGX_ECONOMICS.items() if k != "SLCO1B1"})
    statin = _golden_like(modeled_total={"decisions": [{"decision": "statin_slco1b1", "nmb": 0.0}]})
    nr = _b1(_run(statin)[0])["pgx:model_selection:simvastatin_myopathy_avoidance"]
    assert "no registered decision parameters" in nr["reason"]


def test_the_medication_context_reads_only_the_stated_current_drugs():
    from core.clinical_state_context import ClinicalStateContext, Medication, MedicationStatus
    planned = ClinicalStateContext(medications=(Medication(ingredient="clopidogrel", status=MedicationStatus.CONTEMPLATED),))
    for facts in (_golden_like(), _golden_like(planned_drugs=["clopidogrel"], clinical_state=planned)):
        r = _b1(_run(facts)[0])["pgx:medication_context:clopidogrel"]
        assert r["quantity"] == "STATE" and r["value"] is None and r["display"]["value"] == "a conditional option, not bookable"
        assert "not recorded" in {d["label"]: d["text"] for d in r["details"]}["Decision opportunity"]
    live = _b1(_run(_golden_like(current_drugs=["clopidogrel"], clinical_state=planned))[0])["pgx:medication_context:clopidogrel"]
    from econ.parameters import params
    from econ.research.pgx_medication_context import CLOPIDOGREL_PATHWAY as cp
    payoff = (cp.qaly_intervention - cp.qaly_comparator) * params.value("wtp_per_qaly") - (cp.cost_intervention - cp.cost_comparator)
    assert live["quantity"] == "NMB" and live["value"] == pytest.approx(payoff) and live["alternative_to"] == "clopidogrel"
    alone = facts_from_run(pgx_per_gene={"CYP2C19": _gene("IM", IM)}, pgx_actionable=[_finding("CYP2C19", IM, CLOP)],
                           current_drugs=["clopidogrel"])
    state = _b1(_run(alone)[0])["pgx:medication_context:clopidogrel"]
    assert state["quantity"] == "STATE" and state["value"] is None                             # no engine row to re-price
    assert "nothing for this second model to re-price" in {d["label"]: d["text"] for d in state["details"]}["Payoff"]


def test_the_triggers_read_flags_and_rates_not_quotations(golden):
    from econ.research.pgx_triggers import CLOPIDOGREL_TRIGGER
    r = _b1(golden[0])["pgx:trigger:clopidogrel"]
    assert r["quantity"] == "PROBABILITY" and r["value"] == CLOPIDOGREL_TRIGGER.trigger_probability and not r["main_report"]
    assert "no guideline recommends testing" in _text(r) and "population rate" in r["caveat"]
    hla = facts_from_run(pgx_per_gene={"HLA-B*57:01": _gene("POS", "Positive")},
                         pgx_actionable=[_finding("HLA-B*57:01", "Positive", "Abacavir (HIV)")])
    nr = _b1(_run(hla)[0])["pgx:trigger:abacavir"]
    assert nr["status"] == "not_computed" and "a US guideline recommends testing" in nr["reason"] and "0.46" in nr["reason"]
    dp = _b1(_run(facts_from_run(modeled_total=dpyd_mt()))[0])["pgx:trigger:dpyd"]
    assert "not a US one" in _text(dp) and dp["display"]["value"].endswith("over a lifetime")


@pytest.mark.parametrize("ancestry,want", [("EUR", ("European",)), ("AFR", ("Sub-Saharan African", "African-American/Afro-Caribbean"))])
def test_phenotype_frequency_keeps_its_license_label_and_says_the_ancestry_is_an_estimate(rich, ancestry, want):
    from econ.research.phenotype_frequency import frequency
    res = rich[0] if ancestry == "EUR" else _run(_rich(ancestry=ancestry))[0]
    r = _b1(res)["pgx:phenotype_frequency:tpmt"]
    vals = [frequency("TPMT", "intermediate_metabolizer", g) for g in want]
    assert ((r["value"],) if len(vals) == 1 else (r["low"], r["high"])) == (tuple(vals) if len(vals) == 1 else (min(vals), max(vals)))
    assert r["caveat"].startswith("License NOT VERIFIED") and "estimate" in _text(r) and r["quantity"] == "FREQUENCY"
    # L12 (2026-12-02): a normal metabolizer's share is what the intermediate and poor shares leave, where CPIC reports both for the group
    nm = _b1(res)["pgx:phenotype_frequency:nudt15"]
    expect = [round(1.0 - frequency("NUDT15", "intermediate_metabolizer", g) - frequency("NUDT15", "poor_metabolizer", g), 6) for g in want
              if frequency("NUDT15", "intermediate_metabolizer", g) is not None and frequency("NUDT15", "poor_metabolizer", g) is not None]
    if not expect:                  # CPIC publishes no NUDT15 frequency for the African groups: absent is not zero, so nothing is computed
        assert nm["status"] == "not_computed" and "absent is not zero" in nm["reason"]
    else:
        assert nm["status"] != "not_computed"
        assert ((nm["value"],) if len(expect) == 1 else (nm["low"], nm["high"])) == ((expect[0],) if len(expect) == 1 else (min(expect), max(expect)))


def test_phenotype_frequency_without_a_mapped_ancestry_or_a_reported_group():
    from econ.research.phenotype_frequency import frequency
    # RC2: no mapped ancestry gives every CPIC group's frequency as the interval, flagged, instead of a refusal
    every = [v for g in ("European", "East Asian", "Latino", "Central/South Asian", "Sub-Saharan African",
                         "African-American/Afro-Caribbean") if (v := frequency("TPMT", "intermediate_metabolizer", g)) is not None]
    for anc, words in (("", "no ancestry estimate"), ("XYZ", "does not map to a CPIC group")):
        r = _b1(_run(_rich(ancestry=anc))[0])["pgx:phenotype_frequency:tpmt"]
        assert (r["low"], r["high"]) == (min(every), max(every)) and words in _text(r) and "ESTIMATED" in _text(r)
    pm = {"NUDT15": _gene("IM", IM), "CYP3A5": _gene("PM", "Non-expressor (PM)"), "TPMT": _gene("IND", "Indeterminate", 0)}
    rows = _b1(_run(facts_from_run(pgx_per_gene=pm, ancestry="AFR"))[0])
    assert frequency("NUDT15", "intermediate_metabolizer", "Sub-Saharan African") is None
    assert "absent is not zero" in rows["pgx:phenotype_frequency:nudt15"]["reason"]
    assert rows["pgx:phenotype_frequency:cyp3a5"]["low"] == frequency("CYP3A5", "poor_metabolizer", "Sub-Saharan African")


def test_replacement_testing_needs_a_whole_genome_and_the_engines_arm(rich):
    from econ.audit.attribution_model import ATTRIBUTIONS
    a = ATTRIBUTIONS["cyp2c19_clopidogrel"]
    rows = _b1(rich[0])
    r = rows["pgx:replacement:cyp2c19_clopidogrel"]
    assert (r["quantity"], r["low"], r["high"]) == ("COST", 0.0, a.replacement_value(a.uptake.high))
    assert r["alternative_to"] == "replacement_cost:81225" and r["perspective"] == POPULATION and r["value"] is None
    assert rows["pgx:replacement:tpmt_nudt15_thiopurine"]["status"] == "not_computed"           # its trigger is unresolved
    for facts, words in ((_rich(substitution_econ=None), "not in this run"),
                         (_rich(available_genes={"NUDT15"}), "for a gene this run called")):
        assert words in _b1(_run(facts)[0])["pgx.replacement_testing"]["reason"]


def test_replacement_testing_says_why_an_invalid_substitute_contributes_nothing(monkeypatch):
    from econ.audit import attribution_model as am
    monkeypatch.setitem(am.ATTRIBUTIONS, "dpyd_fluoropyrimidine",
                        __import__("dataclasses").replace(am.ATTRIBUTIONS["dpyd_fluoropyrimidine"], avoided_test_cpt="81225"))
    r = _b1(_run(_rich(available_genes={"CYP2C19", "DPYD"}))[0])["pgx:replacement:dpyd_fluoropyrimidine"]
    assert r["status"] == "not_computed" and "not a valid analytical substitute" in r["reason"]


def test_the_value_ledger_is_gated_to_the_actionable_pathway_and_is_a_population_alternative(golden):
    from econ.audit.attribution_model import ATTRIBUTIONS
    a = ATTRIBUTIONS["cyp2c19_clopidogrel"]
    r = _b1(golden[0])["pgx:value_ledger:cyp2c19_clopidogrel"]
    assert (r["value"], r["low"], r["high"]) == (a.bookable_health_increment, *a.health_range)
    assert r["perspective"] == POPULATION and r["alternative_to"] == "clopidogrel" and "reconcile" in _text(r)
    assert "whole-genome input" in {d["label"]: d["text"] for d in r["details"]}["Payer arm"]
    rows = _b1(_run(_rich())[0])
    assert rows["pgx:value_ledger:tpmt_nudt15_thiopurine"]["status"] == "not_computed"          # blocked on its trigger
    assert "its own row in the payer arm" in {d["label"]: d["text"] for d in rows["pgx:value_ledger:cyp2c19_clopidogrel"]["details"]}["Payer arm"]
    hla = facts_from_run(pgx_per_gene={"HLA-B*57:01": _gene("POS", "Positive")},
                         pgx_actionable=[_finding("HLA-B*57:01", "Positive", "Abacavir (HIV)")])
    assert "nothing to re-price" in _b1(_run(hla)[0])["pgx:value_ledger:hla_b_5701_abacavir"]["reason"]


def test_an_hla_b5701_positive_keeps_its_abacavir_ledger_row():
    # frontier_ledger reads `pgx:HLA-B*57:01` as `HLA-B*57`; the adapter passes both readings so the row is found
    hla = facts_from_run(pgx_per_gene={"HLA-B*57:01": _gene("POS", "Positive")},
                         pgx_actionable=[_finding("HLA-B*57:01", "Positive", "Abacavir (HIV)")],
                         modeled_total={"decisions": [{"decision": "abacavir", "genes": ["HLA-B*57:01"], "nmb": 3.0}]})
    r = _b1(_run(hla)[0])["pgx:value_ledger:hla_b_5701_abacavir"]
    assert "holds no row" not in (r.get("reason") or "")
    assert r["status"] != "not_applicable" and r.get("alternative_to") in (None, "abacavir")


def test_the_value_ledger_without_its_row_says_so(monkeypatch):
    from econ.audit import frontier_ledger as fl
    from econ.research.value_ledger import ValueLedger
    monkeypatch.setattr(fl, "build_ledger", lambda genes=None: ValueLedger())
    r = _b1(_run(_golden_like())[0])["pgx:value_ledger:cyp2c19_clopidogrel"]
    assert r["status"] == "not_computed" and "holds no row" in r["reason"]


def test_the_veterans_strategy_is_a_model_note_because_no_run_records_acs_or_pci(golden):
    r = _b1(golden[0])["pgx:vha_antiplatelet"]
    assert r["status"] == "describes_model" and r["reason"].startswith("POPULATION TESTING STRATEGY:")
    assert "never records an acute coronary syndrome or PCI" in r["reason"] and r["sources"] == ["PMID 35652783"]


def test_the_exposure_bounds_never_add_probabilities_and_show_no_money(golden):
    from econ.research.pgx_triggers import CLOPIDOGREL_TRIGGER, DPYD_TRIGGER
    r = _b1(golden[0])["pgx:exposure_tree"]
    p = CLOPIDOGREL_TRIGGER.trigger_probability
    assert (r["low"], r["high"], r["value"]) == (p, 1.0, None) and "$" not in _text(r)
    details = {d["label"]: d["text"] for d in r["details"]}
    assert details["Options"] == "Clopidogrel (Plavix), Simvastatin" and "PPIs" in details["Standard dose for this phenotype (not options)"]
    both = facts_from_run(pgx_per_gene={"CYP2C19": _gene("IM", IM), "DPYD": _gene("IM", IM)},
                          pgx_actionable=[_finding("CYP2C19", IM, CLOP), _finding("DPYD", IM, "Fluorouracil (5-FU), Capecitabine")],
                          current_drugs=["clopidogrel"])
    b = _b1(_run(both)[0])["pgx:exposure_tree"]
    q = DPYD_TRIGGER.trigger_probability
    assert (b["low"], b["high"]) == (max(p, q), min(1.0, p + q))                  # Frechet bounds: the sum is a bound, not a value
    assert "documented exposure: Clopidogrel (Plavix)" in _text(b)
    one = _b1(_run(facts_from_run(pgx_per_gene={"CYP2C19": _gene("IM", IM)}, pgx_actionable=[_finding("CYP2C19", IM, CLOP)]))[0])
    assert one["pgx:exposure_tree"]["value"] == p and one["pgx:exposure_tree"]["low"] is None


def test_the_exposure_bounds_with_no_option_or_no_sourced_probability():
    std = facts_from_run(pgx_per_gene={"CYP2C19": _gene("IM", IM)},
                         pgx_actionable=[_finding("CYP2C19", IM, "PPIs (omeprazole)", "Standard dose; good response.")])
    assert "standard dose" in _b1(_run(std)[0])["pgx:exposure_tree"]["reason"]
    statin = facts_from_run(pgx_per_gene={"SLCO1B1": _gene("IM", IM)},
                            pgx_actionable=[_finding("SLCO1B1", IM, "Simvastatin"), _finding("SLCO1B1", IM, "Atorvastatin")])
    r = _b1(_run(statin)[0])["pgx:exposure_tree"]
    assert r["status"] == "not_computed" and "none of the 2 drugs" in r["reason"]


def test_the_cyp2c19_sensitivity_is_the_psa_modules_and_an_alternative(golden):
    from econ.research import psa
    out = psa.cyp2c19_sensitivity()
    r = _b1(golden[0])["pgx:cyp2c19_sensitivity"]
    assert r["value"] == out["deterministic"] and (r["low"], r["high"]) == (min(out["one_way"].values()), max(out["one_way"].values()))
    assert r["alternative_to"] == "clopidogrel" and r["perspective"] == POPULATION
    alone = facts_from_run(pgx_per_gene={"CYP2C19": _gene("IM", IM)}, pgx_actionable=[_finding("CYP2C19", IM, CLOP)])
    rows = _b1(_run(alone)[0])
    assert rows["pgx:cyp2c19_sensitivity"]["status"] == "not_applicable" and "nothing to re-price" in rows["pgx:cyp2c19_sensitivity"]["reason"]


# ── isolation and determinism ────────────────────────────────────────────────────────────────────────────────────────────

@pytest.mark.parametrize("key,module,attr", [
    ("pgx.blocked_pathway_research", "econ.research.blocked_pathway_research", "RESEARCH"),
    ("pgx.conditional_pgx_model", "econ.research.conditional_pgx_model", "build"),
    ("pgx.exposure_reconstruction", "econ.research.exposure_reconstruction", "RECONSTRUCTED"),
    ("pgx.linked_evidence", "econ.research.linked_evidence", "evaluate"),
    ("pgx.multi_outcome", "econ.research.multi_outcome", "PATHWAYS"),
    ("pgx.pathway_model_selection", "econ.research.pathway_model_selection", "select"),
    ("pgx.medication_context", "econ.research.pgx_medication_context", "resolve_medication_context"),
    ("pgx.triggers", "econ.research.pgx_triggers", "COUNTERFACTUALS"),
    ("pgx.phenotype_frequency", "econ.research.phenotype_frequency", "frequency"),
    ("pgx.replacement_testing", "econ.research.replacement_testing", "REPLACEMENT_PATHWAYS"),
    ("pgx.value_ledger", "econ.audit.frontier_ledger", "build_ledger"),
    ("pgx.vha_antiplatelet", "econ.research.vha_antiplatelet_model", "build"),
    ("pgx.exposure_tree", "econ.lifecourse.exposure_tree", "summarize"),
    ("pgx.cyp2c19_sensitivity", "econ.research.psa", "cyp2c19_sensitivity"),
])
def test_a_failing_module_is_isolated(monkeypatch, key, module, attr):
    import importlib
    mod = importlib.import_module(module)

    def boom(*a, **k):
        raise RuntimeError("model failed")
    monkeypatch.setattr(mod, attr, boom if callable(getattr(mod, attr)) else None)
    res, logs = _run(_rich())
    assert [r for r in res["not_computed"] if r["adapter"] == key and r["model_key"] == key], key
    assert any(f"research model {key} not computed" in x for x in logs)
    assert res["audits"] and any(r["adapter"] == "pgx.triggers" or key == "pgx.triggers" for r in res["rows"])   # the rest ran


def test_the_rows_are_deterministic(rich):
    again, _ = _run(_rich())
    assert [r for r in again["rows"] if r["adapter"].startswith("pgx.")] == [r for r in rich[0]["rows"] if r["adapter"].startswith("pgx.")]


def test_the_facts_are_not_changed_by_the_models():
    mt = _clopidogrel_mt()
    before = json.dumps(mt, sort_keys=True)
    _run(_golden_like(modeled_total=mt))
    assert json.dumps(mt, sort_keys=True) == before


# ── the branches today's registry does not reach (each forced with a synthetic stand-in) ─────────────────────────────────

def test_a_supported_effect_with_a_sourced_trigger_forms_an_expected_value(monkeypatch):
    monkeypatch.setattr(P, "_trigger_p", lambda pathway: (0.01, "10 years"))
    r = _b1(_run(_rich())[0])["pgx:conditional:tpmt"]
    expected = {d["label"]: d["text"] for d in r["details"]}["Expected value"]
    assert "population-average probability" in expected and "1.0% over 10 years" in expected and r["value"] is not None


def test_model_selection_skips_a_pathway_with_no_model_to_select(monkeypatch):
    from econ.methods import exposure_semantics as es
    monkeypatch.setattr(es, "PRX_SEMANTICS", {"clopidogrel": es.PRX_SEMANTICS["clopidogrel"]})
    rows = _b1(_run(_golden_like())[0])
    assert "pgx:model_selection:clopidogrel" in rows and "pgx:model_selection:simvastatin_myopathy_avoidance" not in rows


def test_a_ledger_that_does_not_reconcile_says_so(monkeypatch):
    from econ.research import value_ledger as vl
    monkeypatch.setattr(vl.GenomeAttributableValue, "reconcile", lambda self: {"reconciles": False})
    r = _b1(_run(_golden_like())[0])["pgx:value_ledger:cyp2c19_clopidogrel"]
    assert "do not reconcile" in {d["label"]: d["text"] for d in r["details"]}["Reconciliation"]


def test_the_veterans_note_follows_the_model_if_escalation_alone_were_priced(monkeypatch):
    import dataclasses

    from econ.research import vha_antiplatelet_model as vha
    real = vha.build

    def build(strategy="escalation_and_de_escalation", **kw):
        out = real(strategy, **kw)
        return dataclasses.replace(out, delta_cost_per_patient=-1.0) if strategy == "escalation_only" else out
    monkeypatch.setattr(vha, "build", build)
    assert "escalation alone is priced on its own" in _b1(_run(_golden_like())[0])["pgx:vha_antiplatelet"]["reason"]


def test_one_drug_named_by_two_genes_is_one_option():
    drug = "Azathioprine, 6-Mercaptopurine, Thioguanine"
    facts = facts_from_run(pgx_per_gene={"TPMT": _gene("IM", IM), "NUDT15": _gene("IM", IM)},
                           pgx_actionable=[_finding("TPMT", IM, drug), _finding("NUDT15", IM, drug)])
    r = _b1(_run(facts)[0])["pgx:exposure_tree"]
    assert r["status"] == "not_computed" and "the one drug this genotype changes" in r["reason"]
