# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""A19 (2026-11-24; review B3 and B1): the adult HFE row calibrated to Melbourne, and the CAD polygenic row in the research tier.

HFE: the de Graaff replication puts 72.4% of untreated men in Category 3 or 4 over ages 52-81 against Melbourne's observed 28.4%
(ledger: a miss). The row that leads is now the model with its untreated Category 2 -> 3 move scaled to that morbidity, valued at the
engine's 3%; the source's own parameters (5%) stay beside it as the published-source row, and a UK usual-care diagnosis hazard is a
labeled scenario, never the base. CAD: the in-band statin row rested on a genome-wide score's value and was priced as evidence; it is
research until the engine's own score is validated, and the score's percentile is read against the person's own ancestry group when an
ancestry call is made. The tests are named for what each one re-admits if it is deleted. Synthetic rows and public fixtures only.
"""
from __future__ import annotations

import json

import pytest

from econ.audit import outcome_targets as ot
from econ.methods import modeled_uncertainty as MU
from econ.pathways.iron import hfe_degraaff2017 as H
from econ.qualification import grade_labels as GL
from econ.qualification import modeled_identity as MI
from econ.totals import health_economics as HE
from econ.totals import modeled_total as MT
from risk import prs_ancestry as PA

K = H.calibrated_p23_scale()


def _build(rows, sex, age, **kw):
    return MT.build(disease_rows=list(rows), fwe_rows=[], pgx_table={}, evidence_haircut=lambda c: 1.0, wtp=100_000.0, test_cost=599.0,
                    alt_wtp=None, sex=sex, age=age, **kw)


def _hfe_row():
    return {"kind": "coi", "gene": "HFE", "label": "HFE C282Y homozygous", "condition": "Hereditary Hemochromatosis (HH, type 1)",
            "clinical_state": "recessive_affected", "coi_key": "Pathogenic", "econ_inert": True,
            "econ_status": "econ_needs_state_specific_pathway"}


def _cv(key):
    (cv,) = [c for c in MT.CARRIER_VALUES if c.key == key]
    return cv


# ── the calibration ──────────────────────────────────────────────────────────

def test_the_calibration_matches_the_melbourne_share_by_construction():
    m = H.MELBOURNE
    assert H.untreated_symptomatic_share(m["sex"], m["age_from"], m["age_to"], K) == pytest.approx(m["share"], abs=1e-4)
    assert 0.1 < K < 0.4, "the observed morbidity is far slower than the source's: about a fifth of its Category 2 -> 3 move"


def test_the_source_parameters_still_miss_melbourne_and_the_default_is_unchanged():
    """The default scale is the source's own Table 2: the replication still reproduces the printed outputs (ledger: a pass)."""
    assert H.untreated_symptomatic_share() == pytest.approx(0.7235, abs=5e-4)
    assert H.per_identified_qaly("male", 45) == pytest.approx(1.3272, abs=5e-4)
    assert H.per_identified_qaly("male", 45, p23_scale=1.0) == H.per_identified_qaly("male", 45)
    assert H.P23["male"] == 0.0625 and H.P12["male"] == 0.071, "the calibration is an argument, never a change to the source's table"


def test_the_share_falls_as_the_move_is_slowed():
    shares = [H.untreated_symptomatic_share(p23_scale=s) for s in (1.0, 0.6, 0.3, 0.1)]
    assert shares == sorted(shares, reverse=True) and shares[-1] < 0.2


def test_a_target_the_model_already_meets_needs_no_scaling_and_the_bisection_is_exact_on_either_side():
    assert H.calibrated_p23_scale(0.9) == 1.0
    for target in (0.188, 0.284, 0.402):
        assert H.untreated_symptomatic_share(p23_scale=H.calibrated_p23_scale(target)) == pytest.approx(target, abs=1e-4)


# ── the two rows ─────────────────────────────────────────────────────────────

def test_the_leading_row_is_the_calibrated_model_at_the_engines_rate():
    cv = _cv("carrier_hh_male")
    for age, q, cost in cv.rows:
        assert q == round(H.per_identified_qaly("male", int(age), discount=0.03, p23_scale=K), 3) and cost == 0.0
    assert cv.penetrance_basis == "genotype-first" and "Melbourne" in cv.penetrance_ref
    assert cv.decision_key == "hfe_venesection" and cv.engine_built and not cv.source_ages
    assert cv.rises_with_age and "peaks near 40" in cv.rises_with_age


def test_the_published_source_row_is_the_source_as_published():
    cv = _cv("carrier_hh_male_degraaff")
    for age, q, cost in cv.rows:
        assert q == round(H.per_identified_qaly("male", int(age)), 3) and cost == 0.0
    assert cv.penetrance_basis == "" and cv.decision_key == "hfe_venesection"
    assert cv.source_ages == frozenset({30.0}) and "THE PUBLISHED SOURCE'S OWN PARAMETERS" in cv.note
    names = {i.name: i for i in cv.extra_inputs}
    assert names["source discount rate"].value == 0.05


def test_three_percent_makes_the_same_calibrated_model_worth_more_than_five():
    for age in (30, 45, 55):
        assert H.per_identified_qaly("male", age, discount=0.03, p23_scale=K) > H.per_identified_qaly("male", age, discount=0.05, p23_scale=K)


def test_the_net_direction_of_calibration_and_the_rate_together_is_visible_at_once():
    """The review: decide the calibration and the discount rate together, so the net direction is visible. At 45 the leading row is
    a little below the published-source row (calibration down about 36%, the rate up about 48%); at 30 it is further below."""
    lead, src = _cv("carrier_hh_male"), _cv("carrier_hh_male_degraaff")
    q = {a: (lq, s) for (a, lq, _), (_, s, _) in zip(lead.rows, src.rows, strict=True)}
    assert q[45][0] < q[45][1] < q[45][0] * 1.10
    assert q[30][0] < q[30][1] * 0.85


def test_the_leading_row_leads_and_the_published_source_row_sits_beside_it():
    out = _build([_hfe_row()], "male", 45)
    (lead,) = [d for d in out["decisions"] if d["decision"] == "carrier_hh_male"]
    (alt,) = [d for d in out["alternatives"] if d["decision"] == "carrier_hh_male_degraaff"]
    assert lead["nmb"] == round(1.256 * 100_000.0, 2) and alt["nmb"] == round(1.327 * 100_000.0, 2)
    assert lead["identity"]["role"] == "PRIMARY" and alt["identity"]["role"] == "BENCHMARK_ALTERNATE"
    (rec,) = [r for r in out["selection"] if r["decision_key"] == "hfe_venesection"]
    assert rec["selected"] == "carrier_hh_male"
    assert [(c["decision"], c["role"], c["in_total"]) for c in rec["considered"]] == [
        ("carrier_hh_male", "selected", True), ("carrier_hh_male_degraaff", "alternative model", False),
        ("carrier_hh_male", "alternative inputs (scenario)", False)], "the netting scenario is listed as a scenario, in no total"
    # the value is counted once: the source's row is beside the leading row, never added to it
    assert out["research_value"] == pytest.approx(lead["nmb"])


def test_the_published_source_row_loses_for_the_reason_the_selection_states():
    out = _build([_hfe_row()], "male", 45)
    (rec,) = [r for r in out["selection"] if r["decision_key"] == "hfe_venesection"]
    lost = next(c for c in rec["considered"] if c["decision"] == "carrier_hh_male_degraaff")
    assert "does not state where its penetrance estimates come from" in lost["reason"]
    assert "from carriers found by genotyping a whole cohort" in lost["reason"] and "corrected for ascertainment" not in lost["reason"]


def test_both_rows_are_research_and_neither_enters_the_evidence_total():
    out = _build([_hfe_row()], "male", 45)
    for d in out["decisions"] + out["alternatives"]:
        if d["decision"].startswith("carrier_hh_male"):
            assert d["status"] not in MT.EVIDENCE_SUPPORTED
    assert out["evidence_supported_value"] == pytest.approx(0.0)


def test_the_usual_care_netting_is_a_labeled_scenario_never_the_base():
    cv = _cv("carrier_hh_male")
    assert cv.scenario_rows and len(cv.scenario_rows) == len(cv.rows)
    for (age, q, _), (a2, qs, _) in zip(cv.rows, cv.scenario_rows, strict=True):
        assert a2 == age and qs == pytest.approx(q * (1 - 0.564), abs=0.002)
    assert "UK" in cv.scenario_assumption and "56.4%" in cv.scenario_assumption and "PMID 38479735" in cv.scenario_assumption
    assert "never the base" in cv.scenario_not_defensible, "a scenario that is not defensible never enters the uplift"
    assert not _cv("carrier_hh_male_degraaff").scenario_rows


def test_the_netting_is_not_in_the_highest_defensible_scenario():
    out = _build([_hfe_row()], "male", 45)
    high = out["scenario_high"]
    lead = next(d for d in out["decisions"] if d["decision"] == "carrier_hh_male")
    netted = round(lead["nmb"] * (1 - 0.564), 2)
    assert str(netted) not in json.dumps(high), "the netted figure lowers the value; it is shown as a scenario, not an uplift"


# ── what the model says about each row ──────────────────────────────────────────

def test_the_two_rows_state_their_own_discount_rate_and_basis_in_the_ledger_context():
    assert MI.MODEL_CONTEXT["carrier_hh_male"]["source_discount_rate"] == 0.03
    assert MI.MODEL_CONTEXT["carrier_hh_male_degraaff"]["source_discount_rate"] == 0.05
    assert "calibrated to the Melbourne cohort" in MI.MODEL_CONTEXT["carrier_hh_male"]["population"]
    assert "Melbourne" in MI.AGE_RESTRICTION["carrier_hh_male"] and "source reports age 30" in MI.AGE_RESTRICTION["carrier_hh_male_degraaff"]


def test_the_grade_labels_say_calibration_for_the_leading_row_and_reproduction_for_the_source_row():
    lead = GL.label("carrier_hh_male", research=True)["line"]
    src = GL.label("carrier_hh_male_degraaff", research=True)["line"]
    assert "calibrated to the Melbourne cohort" in lead and "not a validation" in lead and "Reproduces" not in lead
    assert src.startswith("Reproduces de Graaff 2017")


def test_the_uncertainty_ranges_come_from_the_melbourne_interval_and_bracket_the_point():
    lo, pt, hi = (MU.RANGES["carrier_hh_male"]["by_age"]["30"]["qaly"][i] for i in (1, 0, 2))
    assert lo < pt < hi
    cv = _cv("carrier_hh_male")
    assert pt == pytest.approx(dict((a, q) for a, q, _ in cv.rows)[30.0], abs=0.002)
    assert hi == pytest.approx(H.per_identified_qaly("male", 30, discount=0.03, p23_scale=H.calibrated_p23_scale(0.402)), abs=0.002)
    assert lo == pytest.approx(H.per_identified_qaly("male", 30, "dropout", discount=0.03, p23_scale=K), abs=0.002)
    assert MU.RANGES["carrier_hh_male_degraaff"]["by_age"]["30"]["qaly"] == [1.6, 1.02, 1.64], "the source row keeps its own range"


# ── the ledger ───────────────────────────────────────────────────────────────

def _entry(i):
    return next(e for e in ot.load() if e["id"] == i)


def test_the_ledger_records_the_calibration_and_keeps_the_miss_it_answers():
    miss, cal = _entry("hfe_untreated_morbidity_melbourne"), _entry("hfe_untreated_morbidity_melbourne_calibrated")
    assert miss["result"] == "miss" and miss["observed"]["value"] == pytest.approx(0.7235, abs=5e-4)
    assert cal["kind"] == "calibration_target" and cal["independent"] is False and cal["result"] == "pass"
    assert "count_as" not in cal, "a calibration is counted nowhere: it matches by construction"
    assert cal["observed"]["scale"] == pytest.approx(K, abs=5e-4)
    assert cal["observed"]["qaly_at_45"]["leading_3pct"] == pytest.approx(H.per_identified_qaly("male", 45, discount=0.03, p23_scale=K), abs=1e-3)
    assert "never a validation" in cal["note"]


def test_the_ledger_records_the_price_of_the_calibration_as_a_miss_that_is_counted():
    base, cal = _entry("hfe_untreated_mortality_ukbiobank"), _entry("hfe_calibrated_untreated_mortality_ukbiobank")
    assert base["result"] == "consistent" and cal["result"] == "miss" and cal["count_as"] == "checked_against_observed_outcomes"
    lo, hi = cal["target"]["interval"]
    assert cal["observed"]["value"] < lo < base["observed"]["value"] < hi
    assert "second parameter" in cal["note"] and "owner" in cal["note"]


def test_the_ledgers_validation_counts_include_both_new_facts_and_count_no_validation():
    c = ot.record_counts()
    assert c["checked_against_observed_outcomes"] == 5 and c["observed_outcome_misses"] == 4
    assert c["externally_validated_against_observed_outcomes"] == 0


def test_the_calibrated_cad_entries_pass_on_the_held_out_half_and_the_misses_stay():
    for th in (80, 95):
        cal, miss = _entry(f"cad_prs_within_ancestry_at_or_above_{th}_held_out"), _entry(f"cad_prs_percentile_at_or_above_{th}")
        assert cal["kind"] == "calibration_target" and cal["result"] == "pass" and cal["independent"] is False
        assert miss["result"] == "miss"
        for pop, o in cal["observed"].items():
            assert o["wilson_95"][0] <= cal["target"]["value"] <= o["wilson_95"][1], pop
            assert o["n_held_out"] + o["n_fit"] == miss["observed"][pop]["n"], "the halves are the whole group"
        assert "never a validation" in cal["note"]


# ── CAD: the research tier ──────────────────────────────────────────────────────

#: the in-band row's value at the threshold the tests use: the QALY term plus the source's 2019-dollar saving RESTATED to the price year. It read 2286.41 until E-102
#: (2026-11-25), when the saving was netted unrestated; the tier change this file pins did not move it.
CAD_IN_BAND_VALUE = round(MT.CAD_IN_BAND.dqaly * 118891.36 - MT.restated_dcost(MT.CAD_IN_BAND), 2)

_LABS = {"ldl": 120.0, "hdl": 50.0, "total_cholesterol": 200.0, "systolic_bp": 125.0, "hba1c": 5.4, "fasting_glucose": 90.0,
         "smoker": False, "bp_treated": False, "race": "white"}


def _cad(prs_basis=None, age=55):
    row = {"kind": "prs", "condition": "Coronary Artery Disease", "finding": "CAD PRS high", "prs_percentile": 91.0}
    if prs_basis:
        row["prs_percentile_basis"] = prs_basis
    dec, exc, cond = [], [], []
    MT._prs_decisions([row], dec, exc, cond, labs=_LABS, age=age, sex="male", current=(), wtp=118891.36)
    return dec


def test_the_in_band_cad_row_is_research_with_its_value_unchanged():
    (d,) = _cad()
    assert d["nmb"] == CAD_IN_BAND_VALUE, "the value is shown beside the caveat, not removed (the projected-value rule)"
    assert d["if_exposed_status"] not in MT.EVIDENCE_SUPPORTED and d["basis"] == MT.BASIS_DEFAULT
    assumed = [i["name"] for i in d["inputs"] if i["tier"] == "assumption"]
    assert [n.split(":")[0] for n in assumed] == ["instrument transfer", "percentile reference", "age transfer"]


def test_the_percentile_reference_assumption_says_whether_the_percentile_was_read_against_the_persons_own_group():
    (plain,) = _cad()
    (within,) = _cad("within-ancestry: EUR among 503 1000 Genomes phase 3 samples")
    ref = lambda d: next(i["ref"] for i in d["inputs"] if i["name"].startswith("percentile reference"))   # noqa: E731
    assert "European-centered" in ref(plain) and "no ancestry call was made" in ref(plain)
    assert "own called ancestry group" in ref(within) and "still an assumption" in ref(within)


def test_the_cad_row_leaves_the_evidence_total_and_enters_research_by_exactly_its_value():
    """The review: the evidence-supported value falls by the row's value for each adult in band, and the research value rises by the same."""
    rows = [{"kind": "prs", "condition": "Coronary Artery Disease", "finding": "CAD PRS high", "prs_percentile": 91.0,
             "econ_inert": False, "category": "polygenic"}]
    out = MT.build(disease_rows=[], fwe_rows=rows, pgx_table={}, evidence_haircut=lambda c: 1.0, wtp=118891.36, test_cost=599.0,
                   alt_wtp=None, sex="male", age=55, labs=_LABS)
    d = next((x for x in out["decisions"] if x["decision"] == "prs_cad_statin"), None)
    assert d is not None and d["nmb"] == CAD_IN_BAND_VALUE
    assert d["status"] not in MT.EVIDENCE_SUPPORTED and out["evidence_supported_value"] == pytest.approx(0.0)
    assert out["research_value"] == pytest.approx(CAD_IN_BAND_VALUE)


# ── CAD: the ancestry calibration ────────────────────────────────────────────────

def test_a_z_score_is_placed_among_its_own_groups_quantiles():
    t = PA._table()
    g = t["grid_percentiles"]
    for pop in PA.SUPERPOPULATIONS:
        q = t["populations"][pop]["quantiles"]
        assert q == sorted(q)
        for p in (20.0, 50.0, 80.0, 95.0):
            plateau = [g[k] for k, x in enumerate(q) if x == q[g.index(p)]]                     # a step of tied scores holds several grid points; a score on it sits on the step
            assert plateau[0] - 0.6 <= PA.within_ancestry_percentile(q[g.index(p)], pop) <= plateau[-1] + 0.6, (pop, p)
        assert PA.within_ancestry_percentile(-99, pop) == 0.0 and PA.within_ancestry_percentile(99, pop) == 100.0


def test_the_percentile_rises_with_the_score_and_an_unknown_group_has_none():
    xs = [PA.within_ancestry_percentile(z / 4, "EUR") for z in range(-12, 13)]
    assert xs == sorted(xs)
    assert PA.within_ancestry_percentile(1.0, "NOT-A-GROUP") is None and PA.within_ancestry_percentile(1.0, None) is None


def test_the_same_score_is_a_different_percentile_in_different_groups():
    """The defect: a score at the median of Europeans is at the 90th percentile of Africans in this panel, because the panel is centered
    on European allele frequencies."""
    z = PA._table()["populations"]["EUR"]["quantiles"][100]
    assert PA.within_ancestry_percentile(z, "EUR") == pytest.approx(50.0, abs=0.6)
    assert PA.within_ancestry_percentile(z, "AFR") > 85.0 > PA.within_ancestry_percentile(z, "EAS")


@pytest.mark.parametrize("given, expected", [("EUR", "EUR"), ("european", "EUR"), ("East Asian", "EAS"), ("afr", "AFR"), ("klingon", None), (None, None)])
def test_a_population_is_named_by_code_or_by_name(given, expected):
    assert PA.normalize_population(given) == expected


@pytest.mark.parametrize("result, expected", [
    ({"primary_population": "EUR"}, "EUR"),
    ({"primary_population": "EUR", "ambiguous": True}, None),
    ({"primary_population": "EUR", "ancestry_call_suppressed": True}, None),
    ({"primary_population": None, "marker_best_affinity": "EUR"}, None),
    ({"available": False, "primary_population": "EUR"}, None),
    (None, None)])
def test_only_a_call_the_ancestry_module_stands_behind_calibrates_the_percentile(result, expected):
    assert PA.usable_ancestry(result) == expected


def test_a_cad_finding_uses_the_within_ancestry_percentile_when_an_ancestry_call_is_made():
    info = {"Coronary Artery Disease": {"tier": "High", "percentile": 91.0, "z_score": 1.35}}
    plain = HE._prs_findings(info)
    assert plain[0]["prs_percentile"] == 91.0 and plain[0]["prs_percentile_basis"].startswith("European-centered")
    (eur,) = HE._prs_findings(info, ancestry="EUR")
    assert eur["prs_percentile"] == pytest.approx(PA.within_ancestry_percentile(1.35, "EUR"), abs=0.05)
    assert eur["prs_percentile_basis"].startswith("within-ancestry: EUR among 503")


def test_the_top_fifth_is_the_top_fifth_of_the_persons_own_group():
    """Fewer Europeans and more Africans are flagged than the European-centered curve flags (the review: about a fifth fewer, about
    seven times as many)."""
    z_eur_borderline = PA._table()["populations"]["EUR"]["quantiles"][PA._table()["grid_percentiles"].index(70.0)]    # analytic ~87th
    z_afr_low = PA._table()["populations"]["AFR"]["quantiles"][PA._table()["grid_percentiles"].index(85.0)]            # analytic ~30th
    eur = {"Coronary Artery Disease": {"tier": "Elevated", "percentile": 87.0, "z_score": z_eur_borderline}}
    afr = {"Coronary Artery Disease": {"tier": "Average", "percentile": 31.0, "z_score": z_afr_low}}
    assert HE._prs_findings(eur) and not HE._prs_findings(eur, ancestry="EUR")
    assert not HE._prs_findings(afr) and HE._prs_findings(afr, ancestry="AFR")


def test_a_panel_without_a_table_is_untouched_by_an_ancestry_call(monkeypatch):
    """A19 scoped the within-ancestry placement to the CAD panel and this test said every other panel was untouched. A34 (2026-11-26) gave the other six panels tables, so the boundary is now
    'a panel with no table': simulated here by taking the six tables away, the type 2 diabetes row keeps its European-centered percentile, and the same call with the table is placed within the group."""
    info = {"Type 2 Diabetes": {"tier": "Elevated", "percentile": 85.0, "z_score": 1.04}}
    if not HE._prs_findings(info):
        pytest.skip("no type 2 diabetes panel economics here")
    with monkeypatch.context() as m:
        m.setattr(PA, "has_table", lambda panel: panel == PA.CAD)
        assert HE._prs_findings(info, ancestry="AFR")[0]["prs_percentile"] == 85.0
    placed = PA.within_ancestry_percentile(1.04, "AFR", "Type 2 Diabetes")
    rows = HE._prs_findings(info, ancestry="AFR")
    assert rows and rows[0]["prs_percentile"] == round(placed, 1) and rows[0]["prs_percentile_basis"].startswith("within-ancestry: AFR among")


def test_the_ancestry_table_is_aggregate_only_and_fresh():
    text = PA.TABLE.read_text(encoding="utf-8")
    t = json.loads(text)
    assert set(t["populations"]) == set(PA.SUPERPOPULATIONS) and sum(p["n"] for p in t["populations"].values()) == 2504
    assert len(t["grid_percentiles"]) == 201 and all(len(p["quantiles"]) == 201 for p in t["populations"].values())
    assert "HG0" not in text and "NA1" not in text and "NA2" not in text, "no sample identifier"
    from tools.research import build_cad_ancestry_calibration as B
    assert json.dumps(B.build(), indent=1, ensure_ascii=False) + "\n" == text, "regenerate with the builder"


def test_the_economics_stage_passes_the_ancestry_attribute_and_the_function_documents_it():
    """Integration of A19 with C-lane's `ancestry` keyword (batch 2): the stage passes the PersonAttribute (unknown for a suppressed or ambiguous call), and the
    economics module reads the CAD superpopulation from it; the superpopulation no longer travels inside `person`."""
    from tools.dev.pipeline_source import run_source
    src = run_source()
    assert "ancestry=_ancestry_for_economics(ancestry_result)" in src and "ancestry_superpopulation" not in src
    assert "ancestry" in HE.analyze_health_economics.__doc__ and "CAD polygenic score" in HE.analyze_health_economics.__doc__


def _attr(value, *, observation=True):
    from core.person_attribute import model_default, observed, unknown
    if value is None:
        return unknown("ancestry", "no call")
    return observed("ancestry", value) if observation else model_default("ancestry", value, "the engine's default, not a call")


@pytest.mark.parametrize("attribute, expected", [
    (_attr("European"), "EUR"), (_attr("African"), "AFR"), (_attr("East Asian"), "EAS"), (_attr("South Asian"), "SAS"),
    (_attr("Admixed American"), "AMR"),            # the ancestry module's own label for AMR (see the note on `_resolve_ancestry` in batch-2-conflicts.md)
    (_attr("Hispanic"), "AMR"),                    # A35 (E-162): what the pipeline's attribute is called for an AMR-called genome since Lane B's alias; it was None here before, so A19's AMR table never applied
    (_attr("Ashkenazi"), None),                    # an observed label outside the five groups calibrates nothing
    (_attr("European", observation=False), None),  # a model default is not a call about this person
    (_attr(None), None),                           # unknown: a suppressed or an ambiguous call
    (None, None)])
def test_only_an_observed_ancestry_attribute_naming_one_of_the_five_groups_places_the_cad_percentile(attribute, expected):
    assert HE._prs_superpopulation(attribute) == expected
    if attribute is not None:
        assert HE._prs_superpopulation(attribute.as_dict()) == expected   # the dict form travels the same way


def test_the_producer_places_the_cad_percentile_within_an_observed_ancestry_group_only():
    """Where A19 and main's ancestry attribute meet (batch 2): `_produce_econ_findings` hands `_prs_findings` the superpopulation of an OBSERVED
    attribute, so a genome whose score sits at the 85th percentile of its own group is flagged; a model default or no attribute leaves the
    European-centered percentile (an average score here), as before."""
    table = PA._table()
    z = table["populations"]["AFR"]["quantiles"][table["grid_percentiles"].index(85.0)]
    info = {"Coronary Artery Disease": {"tier": "Average", "percentile": 31.0, "z_score": z}}
    rows, err = HE._produce_econ_findings({"prs_summary": info, "pgx_summary": {}}, None, ancestry=_attr("African"))
    assert err is None and len(rows) == 1 and rows[0]["prs_percentile_basis"].startswith("within-ancestry: AFR among")
    for attribute in (_attr("European", observation=False), _attr(None), None):
        rows, err = HE._produce_econ_findings({"prs_summary": info, "pgx_summary": {}}, None, ancestry=attribute)
        assert err is None and rows == []
