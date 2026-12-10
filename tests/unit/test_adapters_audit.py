# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The Phase 9 B4 model audits: 24 audit modules in three families, in the main report's appendix and nowhere else.

Pinned: each entry computes its counts from the audit module's own tables (not the docstrings'); an audit that scores this run
applies only when the run has something to score and says why otherwise; the Run 03 measurements are never shown and the
coverage `phrase_headline` is never called; the report-checks horizon line follows the live analysis horizon; the dollars of the
attribution and monetization audits are in the price year, only from a known price year, with the model-audit kinds; an audit
that fails becomes one "not computed" entry and a log line; nothing here adds a research row; American English throughout.
"""
from __future__ import annotations

import json
import re

import pytest

from econ.adapters import audit_coverage, audit_models, audit_pgx
from econ.adapters import registry as R
from econ.adapters.facts import facts_from_run
from econ.adapters.rows import AUDIT_USD_MODEL, AUDIT_USD_POPULATION, Budget

FAMILY = {"audit_models": audit_models, "audit_coverage": audit_coverage, "audit_pgx": audit_pgx}
EXPECTED = 24
BRITISH = re.compile(r"\b\w*(?:modell|monetis|analysab|labell|favour|behaviour|centre\b|programme|colour|isation|judgement)\w*",
                     re.I)


def _run(**facts):
    logs: list[str] = []
    res = R.run_all(facts_from_run(**facts), budget=Budget(), log=logs.append)
    return res, logs


def _entries(res, prefix_not=("audit.validation_ledger", "audit.validation_matrix")):
    return {e["adapter"]: e for e in res["audits"] if e["adapter"] not in prefix_not}


@pytest.fixture(scope="module")
def empty():
    res, logs = _run()
    return _entries(res), logs


@pytest.fixture(scope="module")
def dpyd():
    from _phase9_genomes import _dpyd
    econ, r = _dpyd()
    res, logs = _run(modeled_total=r["modeled_total"], economics_result=econ, current_drugs=("capecitabine",),
                     pgx_actionable=[{"gene": "DPYD", "phenotype": "Intermediate Metabolizer"},
                                     {"gene": "CYP2D6", "phenotype": "Poor Metabolizer"}],
                     clinical_findings=[{"gene": "RPE65"}], available_genes={"DPYD", "CYP2C19"})
    return _entries(res), logs


def test_the_three_families_hold_the_24_audits_with_one_module_each():
    adapters = [a for m in FAMILY.values() for a in m.ADAPTERS]
    assert len(adapters) == EXPECTED and all(a.tier == "audit" and len(a.modules) == 1 for a in adapters)
    assert len({a.key for a in adapters}) == EXPECTED
    assert {a.key for a in adapters if a.heavy} == {"audit.portfolio_closure", "audit.value_transition"}
    for m in FAMILY.values():
        assert set(m.MODULES) == {x for a in m.ADAPTERS for x in a.modules} and all(x.startswith("econ.audit.") for x in m.MODULES)
    assert sum(len(m.MODULES) for m in FAMILY.values()) == EXPECTED


def test_an_empty_genome_runs_every_model_audit_and_says_why_the_run_scored_ones_do_not_apply(empty):
    entries, logs = empty
    assert not logs and len(entries) == EXPECTED
    not_applicable = {k: e["reason"] for k, e in entries.items() if e["status"] == "not_applicable"}
    assert not_applicable == {
        "audit.coverage_ledger": "no economics result in this run",
        "audit.finding_disposition": "no finding reached the economics module in this run",
        "audit.model_coverage": "no pathogenic finding or actionable pharmacogenomic result in this run",
        "audit.value_transition": "no lab-gated decision in this run",
        "audit.pgx_value": "no actionable pharmacogenomic gene in this run"}
    assert all(e["status"] == "computed" for k, e in entries.items() if k not in not_applicable)


def test_every_dollar_the_audit_shows_is_labeled_model_level_and_stays_out_of_every_total(empty, dpyd):
    """The model audit prints its figures (project, 2026-12-02: shown, labeled, in no total). A figure with a dollar sign is a typed audit
    figure (model level or population, in a stated price year); none is a result of this genome, and the entries that have one no longer say
    that no dollar is shown."""
    usd = (AUDIT_USD_MODEL, AUDIT_USD_POPULATION)
    seen = 0
    for entries in (empty[0], dpyd[0]):
        for e in entries.values():
            for f in e["figures"]:
                if f["kind"] in usd:
                    seen += 1
                    assert f["price_year"] == 2026, (e["adapter"], f)
            text = json.dumps([e["summary"], e["table"], e["reason"]])
            if "$" in text:
                assert any(f["kind"] in usd for f in e["figures"]), e["adapter"]
    assert seen
    for key in ("audit.attribution_model", "audit.monetization", "audit.report_checks"):
        assert "No dollar figure is shown in this appendix" not in empty[0][key]["summary"], key


def test_the_audit_appendix_prints_the_badge_and_the_parity_audit_reads_each_dollar_as_an_unsummed_model_figure(empty):
    """Labeled: every dollar sits inside the MODEL AUDIT container (the badge is in its own text). In no total: the parity audit reads each as
    an illustration, never an anchored ledger figure, and none is unmatched."""
    from report.pages.model_audit import render_model_audit_appendix
    from tools.audit import econ_parity as ep
    html = render_model_audit_appendix(list(empty[0].values()))
    assert "MODEL AUDIT:" in html
    art = ep._Artifact("t.html", f"<html><body>{html}</body></html>", whole_scope=True)
    got = ep._audit_artifact(art, {}, {}, detail=False, ratio_scan=True)
    kinds = [r["kind"] for r in got["rows"] if not r["ratio"]]       # the dollars (a "3%" framework line is an input, not one)
    assert "ILLUSTRATIVE" in kinds and "UNMATCHED" not in kinds and "CANONICAL" not in kinds


@pytest.fixture
def dollars(monkeypatch):
    """The one-line switch the integrator may flip once B0's two tests allow a dollar in the appendix."""
    monkeypatch.setattr(audit_models, "SHOW_MODEL_DOLLARS", True)


def test_the_text_is_american_english(empty, dpyd):
    for entries in (empty[0], dpyd[0]):
        for e in entries.values():
            text = json.dumps([e["title"], e["summary"], e["table"], [f["label"] for f in e["figures"]]])
            assert not BRITISH.findall(text), (e["adapter"], BRITISH.findall(text))


def test_every_count_is_computed_from_the_module_tables_not_the_docstrings(empty):
    from econ.audit import attribution_decision, pgx_evidence, portfolio_closure, validation_profile
    e = empty[0]
    fig = lambda key, label: next(f["value"] for f in e[key]["figures"] if f["label"] == label)    # noqa: E731
    assert fig("audit.pgx_evidence", "decision rows") == len(pgx_evidence.rows()) == 49
    assert fig("audit.attribution_decision", "pathways analyzed") == len(attribution_decision.DECISIONS)
    assert fig("audit.validation_profile", "pathways scored") == len(validation_profile.all_profiles())
    assert fig("audit.portfolio_closure", "pathway rows") == portfolio_closure.status().total == 40
    assert len(e["audit.pgx_evidence"]["table"]["rows"]) == 49 and e["audit.pgx_evidence"]["table"]["collapsible"]


def test_the_attribution_from_lead_time_prices_nothing_and_says_so(empty):
    e = empty[0]["audit.attribution_v2"]
    assert "no pathway registered with sourced inputs" in e["summary"]
    assert [f["value"] for f in e["figures"]] == [0, 0]


def test_the_report_checks_horizon_line_follows_the_live_analysis_horizon(monkeypatch, empty):
    rows = dict(empty[0]["audit.report_checks"]["table"]["rows"])
    assert rows["Framework: Time horizon"] == "10 years" and "Corrected" not in empty[0]["audit.report_checks"]["summary"]
    from econ.parameters import params
    real = params.value
    monkeypatch.setattr(params, "value", lambda k, *a, **kw: 5.0 if k == "horizon_years_personal" else real(k, *a, **kw))
    res, _ = _run()
    e = _entries(res)["audit.report_checks"]
    assert dict(e["table"]["rows"])["Framework: Time horizon"] == "5 years" and "Corrected here: time horizon" in e["summary"]


def test_the_wtp_is_the_one_dollar_of_the_report_checks_and_is_in_the_price_year(dollars):
    res, _ = _run()
    (wtp,) = [f for f in _entries(res)["audit.report_checks"]["figures"] if f["kind"] == AUDIT_USD_MODEL]
    from econ.parameters import params
    assert wtp["price_year"] == 2026 and wtp["value"] == round(params.value("wtp_per_qaly"), 2)


def test_attribution_dollars_are_model_level_in_the_price_year_and_vanish_if_the_currency_year_differs(monkeypatch, dollars):
    e = _entries(_run()[0])["audit.attribution_model"]
    usd = [f for f in e["figures"] if f["kind"] == AUDIT_USD_MODEL]
    assert len(usd) == 6 and all(f["price_year"] == 2026 for f in usd)
    from econ.parameters import currency
    monkeypatch.setattr(currency, "TARGET_YEAR", 2025)
    res, _ = _run()
    e2 = _entries(res)["audit.attribution_model"]
    assert not [f for f in e2["figures"] if f["kind"] != "count"] and "No dollar figure is shown" in e2["summary"]


def test_monetization_restates_the_source_cost_from_its_year_and_shows_no_dollar_without_one(dollars):
    from econ.audit import monetization as mo
    from econ.parameters.currency import inflate_usd
    from econ.parameters.external_cea import EXTERNAL_CEAS
    e = _entries(_run()[0])["audit.monetization"]
    usds = {f["label"].split(":")[0]: f for f in e["figures"] if f["kind"] != "count"}
    assert set(usds) == {"clopidogrel", "abacavir"}           # abacavir's 2006 price year is recorded (review 2026-11-18, L2-06)
    usd = usds["clopidogrel"]
    c = EXTERNAL_CEAS["clopidogrel_vha"]
    assert usd["kind"] == AUDIT_USD_POPULATION and usd["price_year"] == 2026
    assert usd["value"] == pytest.approx(mo.DEFAULT_WTP * c.delta_qaly - inflate_usd(c.delta_cost, c.price_year, 2026), abs=0.01)
    # one figure for one pathway: the producer restates and the appendix prints its figure (the two used to differ)
    assert usd["value"] == round(mo.monetized()["clopidogrel"].conditional_nmb, 2)
    assert usds["abacavir"]["value"] == round(mo.monetized()["abacavir"].conditional_nmb, 2)
    rows = {r[0]: r for r in e["table"]["rows"]}
    assert "the lower reading is booked" in rows["abacavir"][4] and "GBP" in rows["carbamazepine"][4]


def test_the_run_scored_audits_score_this_run_and_never_show_run_03(monkeypatch, dpyd):
    from econ.audit import coverage_ledger, model_coverage
    for mod in (coverage_ledger, model_coverage):
        monkeypatch.setattr(mod, "run03_measured", lambda: (_ for _ in ()).throw(AssertionError("Run 03 shown as current")))
    monkeypatch.setattr(model_coverage, "phrase_headline",
                        lambda *a, **k: (_ for _ in ()).throw(AssertionError("an audit is not a headline")))
    from _phase9_genomes import _dpyd
    econ, r = _dpyd()
    res, logs = _run(modeled_total=r["modeled_total"], economics_result=econ,
                     pgx_actionable=[{"gene": "DPYD", "phenotype": "Intermediate Metabolizer"}])
    e = _entries(res)
    assert not logs and e["audit.coverage_ledger"]["status"] == "computed" and e["audit.model_coverage"]["status"] == "computed"
    text = json.dumps([e["audit.coverage_ledger"], e["audit.model_coverage"]])
    assert "9.5" not in text and "358" not in text and "332" not in text and "QALYs" not in text
    assert e["audit.coverage_ledger"]["scope"].endswith("counts scoped to this run")


def test_the_coverage_ledger_counts_this_runs_funnel(dpyd):
    e = dpyd[0]["audit.coverage_ledger"]
    figs = {f["label"]: f["value"] for f in e["figures"]}
    assert figs["findings that reached economics"] == 1 and figs["fully valued"] == 0 and figs["funnel violations (a stage larger than the one before)"] == 0
    assert any(r[0] == "findings considered" and r[2] == "not measured in this run" for r in e["table"]["rows"])


def test_the_finding_disposition_classifies_a_conditional_pharmacogenomic_row(dpyd):
    e = dpyd[0]["audit.finding_disposition"]
    assert [r[0] for r in e["table"]["rows"]] == ["conditional"] and e["table"]["rows"][0][2] == "1"
    assert {f["label"]: f["value"] for f in e["figures"]}["unclassified"] == 0


def _frontier_rows(**facts):
    e = _entries(_run(**facts)[0])["audit.frontier_ledger"]
    return e, {f["label"]: f["value"] for f in e["figures"]}


def test_the_frontier_ledger_is_gated_to_the_genes_the_run_is_actionable_on():
    e, figs = _frontier_rows()
    assert figs["rows for genes this run is actionable on"] == 0 and figs["rows with a bookable value"] == 0
    e, figs = _frontier_rows(pgx_actionable=[{"gene": "DPYD", "phenotype": "Intermediate Metabolizer"}],
                             available_genes={"DPYD", "CYP2C19"})
    assert figs["rows in the full ledger"] == 12 and figs["rows for genes this run is actionable on"] == 2
    assert figs["rows skipped (gene not actionable in this run)"] == 10
    assert {r[0] for r in e["table"]["rows"]} == {"dpyd fluoropyrimidine"}


def test_a_normal_cyp2c19_gets_no_clopidogrel_row_and_an_intermediate_gets_one():
    normal = {"CYP2C19": {"phenotype": "Normal Metabolizer", "callable_variants": 3}}
    inter = {"CYP2C19": {"phenotype": "Intermediate Metabolizer", "callable_variants": 3}}
    e, figs = _frontier_rows(pgx_per_gene=normal, available_genes={"CYP2C19"}, pgx_actionable=[])
    assert figs["rows for genes this run is actionable on"] == 0 and figs["rows with a bookable value"] == 0
    assert not any("cyp2c19" in r[0] for r in (e["table"]["rows"] if e["table"] else ()))
    e, figs = _frontier_rows(pgx_per_gene=inter, available_genes={"CYP2C19"},
                             pgx_actionable=[{"gene": "CYP2C19", "phenotype": "Intermediate Metabolizer", "drug": "clopidogrel"}])
    assert figs["rows for genes this run is actionable on"] == 2 and figs["rows with a bookable value"] >= 1
    assert all("cyp2c19" in r[0] for r in e["table"]["rows"])


def test_a_pathogenic_finding_brings_in_the_non_pharmacogenomic_rows_only():
    e, figs = _frontier_rows(clinical_findings=[{"gene": "CFTR"}], available_genes={"CFTR"})
    assert [r[0] for r in e["table"]["rows"]] == ["cftr partner screening"]


def test_model_coverage_keeps_the_four_states_apart_and_lists_no_gene(dpyd):
    e = dpyd[0]["audit.model_coverage"]
    figs = {f["label"]: f["value"] for f in e["figures"]}
    assert figs["genes scored"] == 3 and figs["modeled low incremental value"] == 1
    assert figs["elevated risk identified not economically modeled"] == 2 and e["table"] is None
    assert "not a low-risk genome" in e["summary"] and "DPYD" not in json.dumps(e)


def test_no_value_reasons_list_the_unclassified_instead_of_guessing(dpyd):
    """Q-09: every reason this fixture carries is now typed ("priced by the clinical decision it changes" is a duplicate), so nothing is listed as
    unclassified; the listing rule itself (a reason no rule types is listed, never guessed) is held by the next test."""
    from econ.audit import no_value_reasons as nv
    e = dpyd[0]["audit.no_value_reasons"]
    listed = [(r[0], int(r[1])) for r in (e["table"]["rows"] if e["table"] else [])]
    assert all(nv.classify(why) is None for why, _ in listed)
    assert {f["label"]: f["value"] for f in e["figures"]}["unclassified"] == sum(n for _, n in listed)


def test_the_gateway_audit_shows_the_state_only_for_each_actionable_gene(dpyd):
    e = dpyd[0]["audit.pgx_value"]
    rows = {r[0]: r for r in e["table"]["rows"]}
    assert set(rows) == {"DPYD", "CYP2D6"} and rows["DPYD"][4] == "yes" and rows["CYP2D6"][2] == "not assessed"
    assert "value if triggered" not in json.dumps(e) and e["scope"].endswith("counts scoped to this run")


def _lab_mt():
    from econ.totals.modeled_total import EXCL_LABS_DECIDE
    return {"excluded": [{"label": "x", "reason": EXCL_LABS_DECIDE + ": y"}],
            "conditional": [{"label": "x", "decision": "hfe_venesection_lab_driven", "value_if_context": 300.0}],
            "decisions": [{"decision": "carrier_hh_b", "method": "PRICED_GENOME_X_LAB", "nmb": 120.0}]}


def test_value_transition_runs_only_beside_a_lab_gated_decision_and_never_reruns_the_engine(monkeypatch):
    import econ.value_of_information as voi
    monkeypatch.setattr(voi, "analyze_value_of_information", lambda *a, **k: (_ for _ in ()).throw(AssertionError("re-run")))
    res, logs = _run(modeled_total=_lab_mt())
    e = _entries(res)["audit.value_transition"]
    assert not logs and e["status"] == "computed"
    figs = {f["label"]: f["value"] for f in e["figures"]}
    assert figs == {"lab-gated decisions": 2, "values that fell": 1, "values that rose": 0, "values unchanged, state moved": 1,
                    "not classified (no genome-only value recorded)": 0}
    assert len(e["table"]["rows"]) == 2 and "300" not in json.dumps(e) and "120" not in json.dumps(e)


def test_portfolio_closure_counts_do_not_depend_on_the_source_scan_unless_reachability_breaks(empty):
    figs = {f["label"]: f["value"] for f in empty[0]["audit.portfolio_closure"]["figures"]}
    assert figs["rows at a terminal endpoint"] == 40 and figs["unresolved rows"] == 0
    assert figs["production-reachability checks failed (traced from the source)"] == 0
    assert "listed by name" in empty[0]["audit.portfolio_closure"]["summary"]            # Q-08: no longer "not shown"


def test_an_audit_that_fails_becomes_one_not_computed_entry_and_a_log_line(monkeypatch):
    from econ.audit import precision_gate
    monkeypatch.setattr(precision_gate, "audit", lambda: (_ for _ in ()).throw(RuntimeError("boom")))
    res, logs = _run()
    e = _entries(res)
    assert e["audit.precision_gate"]["status"] == "not_computed" and "RuntimeError" in e["audit.precision_gate"]["reason"]
    assert sum("audit.precision_gate" in line for line in logs) == 1 and e["audit.psa_eligibility"]["status"] == "computed"


def test_the_psa_labels_are_american_english(empty):
    e = empty[0]["audit.psa_eligibility"]
    assert "analyzable" in json.dumps(e).lower() and "analysable" not in json.dumps(e).lower()


def test_the_results_are_deterministic_and_add_no_research_row(empty):
    a, _ = _run()
    b, _ = _run()
    strip = lambda r: json.dumps([e for e in r["audits"]], sort_keys=True, default=str)    # noqa: E731
    assert strip(a) == strip(b)
    assert not [r for r in a["rows"] if str(r.get("adapter", "")).startswith("audit.")]


def test_value_transition_finds_the_other_lab_gates_and_invents_no_input():
    from econ.totals.modeled_total import EXCL_CAD_DECIDED
    mt = {"excluded": [{"label": "a", "reason": "x", "code": "EXCL_DECIDED_BY_LAB"},
                       {"label": "b", "reason": EXCL_CAD_DECIDED + ": LDL >= 190 mg/dL"},
                       {"label": "c", "reason": EXCL_CAD_DECIDED + ": age 80 is outside 40-75"}]}
    res, _ = _run(modeled_total=mt)
    e = _entries(res)["audit.value_transition"]
    figs = {f["label"]: f["value"] for f in e["figures"]}
    assert figs["lab-gated decisions"] == 2 and figs["not classified (no genome-only value recorded)"] == 2
    assert figs["values that fell"] == 0 and "could not be classified" in e["summary"]      # no genome-only value, none invented


def test_no_value_reasons_never_print_a_measured_value():
    from econ.totals.modeled_total import EXCL_LABS_DECIDE
    mt = {"excluded": [{"label": "x", "reason": f"{EXCL_LABS_DECIDE}: transferrin saturation 62.5% and ferritin 987 ng/mL"},
                       {"label": "y", "reason": "an odd reason nobody typed: ferritin 654 ng/mL"}]}
    res, _ = _run(modeled_total=mt)
    e = _entries(res)["audit.no_value_reasons"]
    text = json.dumps(e)
    assert not re.search(r"62\.5|987|654|ferritin|transferrin", text) and "an odd reason nobody typed" in text


def _row(dims: dict[str, bool], qualification="unresolved"):
    return {"result_qualification": qualification, "result_qualification_detail": {
        "dimensions": [{"dimension": k, "established": v} for k, v in dims.items()]}}


def test_the_coverage_ledger_counts_a_finding_only_where_it_cleared_every_stage_before(empty):
    """The production funnel counts each dimension alone (decision 2, clinical state 1 here); the ledger's funnel is nested."""
    full = dict.fromkeys(("identity", "clinical_state", "decision", "comparator", "attribution", "provenance"), True)
    rows = [_row({"identity": True, "clinical_state": False, "decision": True}),
            _row({"identity": True, "clinical_state": True, "decision": True, "comparator": False}),
            _row(full, "evidence_qualified")]
    res, _ = _run(economics_result={"findings_with_economics": rows, "n_economic_rows": 3,
                                    "qualified_coverage_funnel": {"findings_interpreted": 3}})
    e = _entries(res)["audit.coverage_ledger"]
    figs = {f["label"]: f["value"] for f in e["figures"]}
    assert figs["with clinical state"] == 2 and figs["with explicit decision"] == 2 and figs["with comparator"] == 1
    assert figs["fully valued"] == 1 and figs["funnel violations (a stage larger than the one before)"] == 0


def test_the_portfolio_summary_states_the_unfavorable_verdict_too(empty):
    e = empty[0]["audit.portfolio_closure"]
    assert "Release ready: no" in e["summary"] and "hand-kept ones have not been re-checked" in e["summary"]
    assert {f["label"]: f["value"] for f in e["figures"]}["release blockers recorded by hand"] >= 1


def test_the_word_swap_is_by_whole_word():
    from econ.adapters.audit_models import us
    assert us("characteristic organism optimism Modelled MONETISED analysable") == (
        "characteristic organism optimism Modeled MONETIZED analyzable")


def test_the_reference_wording_and_the_computed_lead_time_count(empty):
    assert "reference economic report" in empty[0]["audit.report_checks"]["summary"]
    assert [f["label"] for f in empty[0]["audit.attribution_v2"]["figures"]] == [
        "pathways registered with inputs", "pathways it can price"]


def test_a_finding_row_that_names_no_blocker_is_counted_apart_not_filed_as_refused():
    rows = [{"kind": "small", "result_bookable": False, "result_qualification_detail": {"blocked_by": []}},
            {"kind": "small", "result_bookable": False,
             "result_qualification_detail": {"blocked_by": ["no_usual_care_comparator"]}},
            {"kind": "small", "result_bookable": True, "result_qualification_detail": {"blocked_by": []}}]
    res, _ = _run(economics_result={"findings_with_economics": rows, "n_economic_rows": 3,
                                    "qualified_coverage_funnel": {"findings_interpreted": 3}})
    e = _entries(res)["audit.finding_disposition"]
    figs = {f["label"]: f["value"] for f in e["figures"]}
    assert figs["typed with one disposition"] == 2 and figs["findings that reached economics"] == 3 and figs["not typed from the finding row"] == 1
    assert {r[0] for r in e["table"]["rows"]} == {"valued", "model gap"}


def test_an_hla_b_5701_positive_keeps_its_abacavir_rows_despite_the_ledgers_colon_split():
    e, figs = _frontier_rows(pgx_actionable=[{"gene": "HLA-B*57:01", "phenotype": "Positive", "drug": "abacavir"}])
    assert [r[0] for r in e["table"]["rows"]] == ["hla b 5701 abacavir", "hla b 5701 abacavir"]
    e2, figs2 = _frontier_rows(pgx_actionable=[{"gene": "HLA-B", "phenotype": "Positive", "drug": "abacavir"}])
    assert len(e2["table"]["rows"]) == 2 and figs2["rows for genes this run is actionable on"] == 2


def test_model_audit_tables_name_their_question_and_point_to_the_ledger_for_the_one_state(empty):
    """E-07 (RC7 G1): clopidogrel read "valued once, by the decision model" in the ledger, "MONETIZED BUT NOT ANALYZABLE" in one audit table,
    "0 of 6 gates" in another and "no dollar shown" in a third. Each audit table now says what single question it answers and that the
    decision's state is the ledger's; the monetization cell points to the ledger row instead of reading as the decision's value."""
    e = empty[0]
    for key in ("audit.psa_eligibility", "audit.validation_profile", "audit.monetization"):
        cap = e[key]["table"]["caption"] if "caption" in e[key]["table"] else json.dumps(e[key]["table"])
        assert "ledger" in cap and "state" in cap, key
    rows = e["audit.monetization"]["table"]["rows"]
    assert not [r for r in rows if "held to counts" in r[4]]


def test_the_hand_kept_release_blockers_are_listed_by_name_not_only_counted_q08():
    """Q-08: the closure entry said the module records 8 release blockers "in a hand-kept list that is not shown here". Each is now a table row under
    its own heading (the words before its first colon), with the caution that the hand-kept ones are not re-checked."""
    from econ.adapters.audit_coverage import _portfolio
    from econ.audit import portfolio_closure as pc
    (e,) = _portfolio(None, None)
    rows = e.table.rows if e.table else []
    names = [r[1] for r in rows if r[0].startswith("hand-kept release blocker")]
    want = [b.split(":", 1)[0].strip().capitalize() for b in pc.NON_D15_RELEASE_BLOCKERS]
    assert names and set(want) <= set(names) and "not shown here" not in e.summary and "listed by name" in e.summary
    assert "the model registry's pathways, not this genome's findings" in e.summary          # Q-07: the audit's 40 and the ledger's counts are different units


def test_a_finding_the_module_cannot_read_is_typed_from_its_own_row_q10():
    """Q-10: "20 findings reached economics; 7 can be typed from its row ... 13 cannot be typed from the finding row". A row's own words and kind now
    type it: a recessive carrier is the child's, "valued at zero" asks for no action, a modifier or wellness trait is a policy not to price, a
    curated scenario with no model is a model gap. The table still sums to the findings typed."""
    import types

    from econ.adapters.audit_coverage import _disposition
    from tools.econ_reference_scenario import build
    rows = build()["economics_result"]["findings_with_economics"]
    facts = types.SimpleNamespace(economics_result={"findings_with_economics": rows})
    (e,) = _disposition(facts, None)
    figs = {f.label: f.value for f in e.figures}
    unread = figs["not typed from the finding row"]
    assert unread < 7 and figs["typed with one disposition"] + unread == figs["findings that reached economics"] == len(rows)
    assert sum(int(r[2]) for r in e.table.rows) == figs["typed with one disposition"]
    assert {r[0] for r in e.table.rows} >= {"reproductive only", "no action indicated", "deliberately not monetized", "model gap"}


def test_every_no_value_reason_the_public_genomes_carry_is_typed_q09():
    """Q-09: "36 no-value reasons in this run, 36 of them unclassified". The twelve reason stems the three public smoke genomes carry are each typed
    now; an unknown reason still returns None (listed, never guessed)."""
    from econ.audit import no_value_reasons as nv
    stems = ["CYP2D6 copy number not assessed", "One verdict per finding",
             "Reported without a dollar figure. The governing guideline recommends against ordering this test",
             "UGT1A1 phenotype not resolved by this input", "Valued at zero", "actionable finding with no economic anchor yet",
             "actionable finding, person-level value not quantified", "duplicate of a finding already counted",
             "modifies another finding rather than carrying its own", "no disease model of its own yet", "priced by the clinical decision it changes",
             "valued at no change in care (guideline), in the table below"]
    assert [s for s in stems if nv.classify(s) is None] == []
    assert nv.classify("a reason nobody wrote a rule for") is None


def test_a_reason_no_rule_types_is_listed_not_guessed_q09(monkeypatch):
    from econ.adapters import audit_coverage as ac
    from econ.audit import no_value_reasons as nv
    monkeypatch.setattr(ac, "_reasons", lambda f: __import__("collections").Counter({"priced by the clinical decision it changes": 2,
                                                                                     "a reason nobody wrote a rule for": 3}))
    (e,) = ac._no_value(None, None)
    assert nv.classify("a reason nobody wrote a rule for") is None
    assert [list(r) for r in e.table.rows] == [["a reason nobody wrote a rule for", "3"]]
    assert {f.label: f.value for f in e.figures}["unclassified"] == 3
