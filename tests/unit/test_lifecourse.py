# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""econ.lifecourse: invariants, extremes and failure modes.

SYNTHETIC TEST FIXTURE -- NOT A REAL PERSON. Every stream, family and case
here is invented for the test.
"""
from __future__ import annotations

import math

import numpy as np
import pytest

from econ.lifecourse import (case_input, claims, confirmatory, counterfactual,
                             diagnosis_timing, exposure_tree, family_ledger,
                             option_value, population, status, streams,
                             uncertainty)
from econ.lifecourse.streams import Stream

R, W = 0.03, 100_000.0


def _s(start, costs, qalys, label="s"):
    return Stream(start, tuple(costs), tuple(qalys), 2019, label)


# ── streams ─────────────────────────────────────────────────────────────────

def test_mid_cycle_discounting_and_zero_rate():
    s = _s(10, [100, 100], [0.5, 0.5])
    pc, pq = streams.present_value(s, R)
    assert pc == pytest.approx(100 * 1.03 ** -0.5 + 100 * 1.03 ** -1.5)
    assert streams.present_value(s, 0.0) == pytest.approx((200.0, 1.0))


def test_partial_horizon_prorates_the_last_cycle():
    s = _s(0, [100, 100, 100], [0, 0, 0])
    assert streams.present_value(s, 0.0, horizon_years=1.5)[0] == pytest.approx(150.0)


@pytest.mark.parametrize("q", [1.2, -1.5, float("nan")])
def test_an_impossible_annual_qaly_is_refused(q):
    with pytest.raises(ValueError):
        _s(5, [0], [q])


def test_incremental_streams_allow_differences_up_to_two():
    inc = streams.incremental(_s(5, [0], [1.0]), _s(5, [0], [-0.5]))
    assert inc.qalys == (1.5,) and inc.incremental


def test_streams_in_different_price_years_cannot_be_subtracted():
    a = Stream(5, (1.0,), (0.0,), 2019)
    b = Stream(5, (1.0,), (0.0,), 2022)
    with pytest.raises(ValueError):
        streams.incremental(a, b)


def test_later_benefit_is_worth_no_more_under_positive_discounting():
    early = _s(0, [0] * 30, [0.1] + [0] * 29)
    late = _s(0, [0] * 30, [0] * 29 + [0.1])
    assert streams.nmb(late, wtp=W, rate=R) < streams.nmb(early, wtp=W, rate=R)


def test_horizon_capture_separates_money_from_nmb():
    inc = Stream(5, (500.0, 500.0) + (0.0,) * 18 + (-20_000.0,), (0.0,) * 20 + (0.2,),
                 2019, incremental=True)
    cap = {r["horizon"]: r for r in streams.horizon_capture(inc, wtp=W, rate=R)}
    assert cap["1 years"]["net_financial"] < 0 and cap["5 years"]["nmb"] < 0
    assert cap["lifetime"]["nmb"] > 0


def test_value_timing_classes_and_payback():
    inc = Stream(0, (100.0,) + (0.0,) * 29, (0.0,) * 25 + (0.05,) * 5, 2019, incremental=True)
    t = streams.value_timing(inc, wtp=W, rate=R)
    assert t["time_to_value"] == "MULTI-DECADE (20+ YEARS)"
    assert t["payback_year"] == 26
    none = streams.value_timing(Stream(0, (10.0,), (0.0,), 2019, incremental=True), wtp=W, rate=R)
    assert none["time_to_value"] == "NO POSITIVE VALUE" and none["payback_year"] is None


def test_temporal_causality_catches_value_before_the_action():
    inc = Stream(2, (0.0, 0.0, 5.0), (0.01, 0.0, 0.0), 2019, incremental=True)
    assert streams.check_temporal_causality(inc, intervention_age=4)
    ok = Stream(2, (0.0, 0.0, 5.0), (0.0, 0.0, 0.01), 2019, incremental=True)
    assert streams.check_temporal_causality(ok, intervention_age=4) == []


def test_adult_benefit_in_childhood_is_flagged():
    inc = Stream(1.0, (0.0,) * 40, (0.0,) * 10 + (0.001,) + (0.0,) * 29, 2019, incremental=True)
    assert streams.check_no_benefit_before(inc, earliest_age=25)


# ── counterfactual ──────────────────────────────────────────────────────────

def _world(label, actions, q):
    return counterfactual.World(label, tuple(counterfactual.Action(n, a) for n, a in actions),
                                _s(9, [0, 0, 0], q, label))


def test_identical_decisions_must_give_zero_increment():
    a = _world("A", [("treat", 10.0)], [0.8, 0.8, 0.8])
    b = _world("B", [("treat", 10.0)], [0.8, 0.8, 0.8])
    cf = counterfactual.Counterfactual(a, b)
    assert cf.divergence_age() is None and cf.validate() == []
    bad = counterfactual.Counterfactual(a, _world("B", [("treat", 10.0)], [0.8, 0.7, 0.8]))
    assert "must be zero" in bad.validate()[0]


def test_divergence_age_is_the_earliest_differing_decision():
    a = _world("A", [("treat", 9.0), ("refer", 9.0)], [0.8, 0.8, 0.9])
    b = _world("B", [("treat", 13.0), ("refer", 9.0)], [0.8, 0.8, 0.8])
    cf = counterfactual.Counterfactual(a, b)
    assert cf.divergence_age() == 9.0 and cf.validate() == []


def test_a_benefit_before_the_divergence_is_refused():
    a = _world("A", [("treat", 10.0)], [0.9, 0.8, 0.8])
    b = _world("B", [("treat", 20.0)], [0.8, 0.8, 0.8])
    assert counterfactual.Counterfactual(a, b).validate()


# ── diagnosis timing ────────────────────────────────────────────────────────

def test_quantile_distribution_sums_to_one_and_conditions_correctly():
    d = diagnosis_timing.DiagnosisTiming.from_quantiles(
        {0.0: 2.0, 0.5: 8.0, 1.0: 20.0}, p_never=0.1, source="synthetic", evidence_level="E")
    assert sum(d.probs) + d.p_never == pytest.approx(1.0)
    assert d.quantile(0.5) == pytest.approx(7.5, abs=0.6)
    c = d.conditional_after(10.0)
    assert min(c.ages) >= 10.0 and sum(c.probs) + c.p_never == pytest.approx(1.0)
    assert c.p_never > d.p_never


def test_conditioning_past_all_mass_is_refused_not_read_as_never():
    d = diagnosis_timing.DiagnosisTiming.point(5.0, source="s", evidence_level="E")
    with pytest.raises(ValueError, match="impossible"):
        d.conditional_after(6.0)
    # with mass on 'never', the remaining mass is legitimately all 'never'
    m = diagnosis_timing.DiagnosisTiming((5.0,), (0.6,), 0.4, "s", "E")
    assert m.conditional_after(6.0).p_never == pytest.approx(1.0)


def test_expectation_passes_none_for_never():
    d = diagnosis_timing.DiagnosisTiming((5.0,), (0.5,), 0.5, "s", "E")
    assert d.expect(lambda t: 0.0 if t is None else 10.0) == pytest.approx(5.0)


def test_bad_distributions_are_refused():
    with pytest.raises(ValueError):
        diagnosis_timing.DiagnosisTiming((5.0, 4.0), (0.5, 0.5))
    with pytest.raises(ValueError):
        diagnosis_timing.DiagnosisTiming((5.0,), (0.7,), 0.2)


# ── option value ────────────────────────────────────────────────────────────

def test_option_value_is_discounted_and_shared():
    o = option_value.deferred_option_value(value_at_activation=10_000, activation_age=30,
                                           current_age=0, rate=R, p_information_retained=1,
                                           p_acted_on=0.5, p_identified_otherwise=0.5)
    assert o["value_now"] == pytest.approx(10_000 * 0.25 * 1.03 ** -30)
    assert o["realized_before_activation"] == 0.0 and o["status"] == "OPTION_VALUE_ONLY"


def test_lower_action_probability_never_raises_option_value():
    vals = [option_value.deferred_option_value(
        value_at_activation=5_000, activation_age=25, current_age=1, rate=R,
        p_information_retained=0.9, p_acted_on=p, p_identified_otherwise=0.2)["value_now"]
        for p in (1.0, 0.7, 0.3, 0.0)]
    assert all(a >= b for a, b in zip(vals, vals[1:])) and vals[-1] == 0.0


def test_an_option_whose_age_has_passed_is_refused():
    with pytest.raises(ValueError):
        option_value.deferred_option_value(value_at_activation=1, activation_age=20,
                                           current_age=30, rate=R, p_information_retained=1,
                                           p_acted_on=1, p_identified_otherwise=0)


# ── family ledger ───────────────────────────────────────────────────────────

def _grp(key, **kw):
    base = dict(relation="parent", n=1, p_carrier=0.5, p_tested=0.5,
                value_per_identified=1000.0, value_status="RESEARCH_SCENARIO")
    base.update(kw)
    return family_ledger.RelativeGroup(key=key, **base)


def test_ledger_is_never_added_to_the_index_value():
    led = family_ledger.family_ledger("idx", [_grp("mother")], rate=0.0)
    assert led["added_to_index_nmb"] is False and "not the index" in led["beneficiary"]
    assert led["quantified_total"] == pytest.approx(250.0)


def test_a_group_missing_a_link_is_descriptive_only():
    led = family_ledger.family_ledger("idx", [_grp("aunts", n=None)], rate=R)
    assert led["groups_descriptive_only"] == ["aunts"] and led["quantified_total"] == 0.0


def test_double_counting_and_impossible_exclusive_groups_are_refused():
    with pytest.raises(ValueError):
        family_ledger.family_ledger("idx", [_grp("mother"), _grp("mother")], rate=R)
    with pytest.raises(ValueError):
        family_ledger.family_ledger("idx", [
            _grp("mother", exclusive_group="transmitting", p_carrier=0.6),
            _grp("father", exclusive_group="transmitting", p_carrier=0.6)], rate=R)


# ── exposure tree ───────────────────────────────────────────────────────────

def _drug(name, p=None, action="dose_change", evidence="none", v=None, from_age=0.0):
    return exposure_tree.DrugOption(drug=name, gene="G", phenotype="PM", action=action,
                                    guideline="synthetic", strength="moderate",
                                    applies_from_age=from_age, p_exposure=p,
                                    outcome_evidence=evidence, value_per_exposure=v)


def test_exposure_probabilities_are_bounded_not_summed():
    s = exposure_tree.summarize([_drug("a", 0.1), _drug("b", 0.2)], current_age=4)
    assert s["p_any_exposure_bounds"] == pytest.approx((0.2, 0.3))
    assert s["p_any_exposure_if_independent"] == pytest.approx(1 - 0.9 * 0.8)
    assert s["option_value"] is None and s["status"] == "CLINICALLY_RELEVANT_NOT_MONETIZED"


def test_no_current_value_without_documented_exposure():
    s = exposure_tree.summarize([_drug("a", 0.1)], current_age=4)
    assert s["current_realized"] == [] and "no documented current exposure" in s["current_realized_value_note"]
    s2 = exposure_tree.summarize([_drug("a", 0.1)], current_age=4, documented_current_drugs=("A",))
    assert s2["current_realized"] == ["a"]


def test_age_restricted_drug_is_not_realized_before_its_age():
    s = exposure_tree.summarize([_drug("codeine", 0.05, action="avoid", from_age=12)],
                                current_age=4, documented_current_drugs=("codeine",))
    assert s["current_realized"] == [] and s["restricted_at_current_age"] == ["codeine"]


def test_money_only_with_measured_outcomes_for_every_drug():
    ok = exposure_tree.summarize([_drug("a", 0.1, evidence="measured", v=100.0)], current_age=5)
    assert ok["option_value"] == pytest.approx(10.0)
    mixed = exposure_tree.summarize([_drug("a", 0.1, evidence="measured", v=100.0),
                                     _drug("b", 0.1, evidence="null", v=0.0)], current_age=5)
    assert mixed["option_value"] is None


# ── confirmatory ────────────────────────────────────────────────────────────

def test_confirmatory_threshold_and_ranking():
    t = confirmatory.confirmatory_threshold(test_cost=300, commitment_pv=300_000,
                                            p_not_indicated=0.2)
    assert t["p_not_indicated_threshold"] == pytest.approx(0.001)
    assert t["expected_net_cost_saving"] == pytest.approx(59_700)
    assert t["is_cost_effectiveness_result"] is False
    r = confirmatory.rank_information([
        confirmatory.InformationItem("history", False, 0.0, "context"),
        confirmatory.InformationItem("igg", True, 20.0, "switches"),
        confirmatory.InformationItem("bcells", True, 80.0, "switches")])
    assert [x["name"] for x in r] == ["igg", "bcells", "history"]


# ── population bridge ───────────────────────────────────────────────────────

BASE = population.ProgramInputs(eligible_population=10_000, uptake=0.5, test_cost=500.0,
                                actionable_yield=0.01, value_per_actionable=50_000.0,
                                followup_cost_per_actionable=1_000.0)


@pytest.mark.parametrize("missing", ["eligible_population", "uptake",
                                     "actionable_yield", "value_per_actionable", "test_cost"])
def test_population_scaling_fails_closed(missing):
    with pytest.raises(population.PopulationScalingError):
        population.program_value(population.ProgramInputs(**{**BASE.__dict__, missing: None}))


def test_negative_programme_value_is_reported_not_floored():
    hi = population.ProgramInputs(**{**BASE.__dict__, "test_cost": 5_000.0})
    assert population.program_value(hi)["net_value"] < 0


def test_monotonicity_in_price_yield_and_follow_up():
    def nv(**kw):
        return population.program_value(population.ProgramInputs(**{**BASE.__dict__, **kw}))["net_value"]
    assert nv(test_cost=600.0) < nv(test_cost=500.0)
    assert nv(actionable_yield=0.005) < nv(actionable_yield=0.01)
    assert nv(followup_cost_per_actionable=2_000.0) < nv()


def test_break_even_price_zeroes_net_value():
    p = population.max_justifiable_test_price(BASE)["break_even_test_price"]
    at = population.program_value(population.ProgramInputs(**{**BASE.__dict__, "test_cost": p}))
    assert at["net_value"] == pytest.approx(0.0, abs=1e-6)
    y = population.min_actionable_yield(BASE)["break_even_yield"]
    at_y = population.program_value(population.ProgramInputs(**{**BASE.__dict__, "actionable_yield": y}))
    assert at_y["net_value"] == pytest.approx(0.0, abs=1e-3)


def test_budget_impact_is_undiscounted_and_by_year():
    bi = population.budget_impact(BASE, cost_profile_per_found=[0, 100, 100],
                                  saving_profile_per_found=[0, 0, 500], years=3)
    assert bi["discounted"] is False and len(bi["by_year"]) == 3
    assert bi["by_year"][0]["net_budget_impact"] > 0 > bi["by_year"][2]["net_budget_impact"]


# ── uncertainty ─────────────────────────────────────────────────────────────

def test_parameterisations_reproduce_their_inputs():
    a, b = uncertainty.beta_from_mean_se(0.3, 0.05)
    assert a / (a + b) == pytest.approx(0.3)
    k, th = uncertainty.gamma_from_mean_se(1000.0, 200.0)
    assert k * th == pytest.approx(1000.0) and math.sqrt(k) * th == pytest.approx(200.0)
    mu, sg = uncertainty.lognormal_from_ci(0.51, 0.12, 2.20)
    assert math.exp(mu) == pytest.approx(0.51)


def test_seeded_draws_reproduce_and_impossible_draws_fail():
    d = [uncertainty.Dist("p", "beta", (2, 5), "probability")]
    x1 = uncertainty.draw_all(d, 500, 7)["p"]
    x2 = uncertainty.draw_all(d, 500, 7)["p"]
    assert np.array_equal(x1, x2)
    with pytest.raises(ValueError):
        uncertainty.Dist("u", "uniform", (0.9, 1.2), "utility").draw(np.random.default_rng(1), 1000)
    with pytest.raises(ValueError):
        uncertainty.Dist("c", "uniform", (-10, 10), "cost").draw(np.random.default_rng(1), 1000)


def test_convergence_reports_each_draw_count():
    d = [uncertainty.Dist("x", "lognormal", (0.0, 0.5), "ratio")]
    out = uncertainty.convergence(lambda dr: dr["x"] - 1.0, d, seed=3, ns=(1000, 5000))
    assert [o.n for o in out] == [1000, 5000] and 0 < out[1].p_positive < 1


# ── status and display ──────────────────────────────────────────────────────

def test_not_established_never_renders_as_dollars():
    txt = status.render_value(0.0, status.ValueStatus.INSUFFICIENT_EVIDENCE)
    assert "$" not in txt and "not established" in txt


def test_a_displayed_zero_must_say_which_zero():
    with pytest.raises(ValueError):
        status.render_value(0.0, status.ValueStatus.CONDITIONAL)
    assert "modeled" in status.render_value(0.0, status.ValueStatus.CONDITIONAL,
                                             zero_kind=status.ZeroKind.TRUE_MODELED_ZERO)


def test_precision_follows_uncertainty_and_negatives_survive():
    assert status.fmt_money(84_392.17, low=30_000, high=140_000) == "$84,000"
    assert status.fmt_money(84_392.17, low=80_000, high=88_000) == "$84,390"
    assert status.fmt_money(-23_456.0, low=-60_000, high=10_000) == "-$23,000"
    assert "less than" in status.fmt_money(300.0, low=-5_000, high=5_000)


# ── claims ──────────────────────────────────────────────────────────────────

def _claim(**kw):
    base = dict(claim_id="C1", case_id="SYN", claim="x", claim_type="MODELED",
                display=("$12,000",), model_output="case.nmb", parameters=("p1",))
    base.update(kw)
    return claims.Claim(**base)


def test_every_report_figure_must_trace_to_a_claim():
    text = "Modeled value $12,000 per case; another $5,000 appears untraced."
    probs = claims.validate_report(text, [_claim()], outputs={"case.nmb": 12000},
                                   registry={"p1": {"source": "PMID 1"}})
    assert len(probs) == 1 and "$5,000" in probs[0]


def test_a_figure_cannot_borrow_the_trace_of_a_longer_figure():
    text = "Modeled value $12,000 per case; a stray $2,000 elsewhere."
    probs = claims.validate_report(text, [_claim()], outputs={"case.nmb": 12000},
                                   registry={"p1": {"source": "PMID 1"}})
    assert any("$2,000" in p for p in probs)


def test_a_trailing_comma_does_not_break_a_traced_figure():
    text = "The value was $12,000, which is modeled."
    assert [f["text"] for f in claims.extract_figures(text)] == ["$12,000"]
    assert claims.validate_report(text, [_claim()], outputs={"case.nmb": 12000},
                                  registry={"p1": {"source": "PMID 1"}}) == []


def test_a_modelled_claim_without_output_or_sourced_parameter_breaks_the_chain():
    probs = claims.validate_report("Modeled value $12,000.", [_claim()], outputs={},
                                   registry={"p1": {"source": ""}})
    assert any("not in the run's outputs" in p for p in probs)
    assert any("no source" in p for p in probs)


def test_language_lint_catches_worth_with_a_hedge_word():
    assert claims.lint_language("a carrier identified then is worth about $48,000")
    assert claims.lint_language("the result is worth $1,000")
    assert not claims.lint_language("the modeled value is about $48,000")


def test_language_lint_flags_overclaims_unless_justified():
    hits = claims.lint_language("This proves the test will save $5m.\nClinically validated.")
    assert {h["match"].lower() for h in hits} >= {"proves", "will save", "clinically validated"}
    assert claims.lint_language("We do not claim it is cost-effective. lint-ok: negation") == []


# ── case input ──────────────────────────────────────────────────────────────

GOOD = dict(case_id="SYN-1", finding_type="monogenic_variant", age_years=4, sex="male",
            sex_source="stated_by_provider", gene="GENE1", zygosity="hemizygous",
            classification="pathogenic", classification_source="synthetic lab", synthetic=True)


def test_case_requires_core_fields_and_lists_missingness():
    c = case_input.validate_case(GOOD)
    assert "variant_hgvs_c" in c["missing"] and c["synthetic"] is True
    with pytest.raises(case_input.CaseError):
        case_input.validate_case({k: v for k, v in GOOD.items() if k != "age_years"})


@pytest.mark.parametrize("bad", [{"age_years": -1}, {"age_years": 130}, {"age_years": True},
                                 {"sex": "intersex?"}, {"classification": "probably bad"},
                                 {"zygosity": "het"}, {"sex": "female"}, {"surprise_field": 1},
                                 {"classification": "not_applicable"},
                                 {"finding_type": "pharmacogenomic"}])
def test_malformed_cases_are_refused(bad):
    with pytest.raises(case_input.CaseError):
        case_input.validate_case({**GOOD, **bad})


def test_missing_sex_on_a_hemizygous_call_is_flagged_and_models_refuse():
    c = case_input.validate_case({k: v for k, v in GOOD.items() if k not in ("sex", "sex_source")})
    assert any("hemizygous" in f for f in c["flags"])
    with pytest.raises(case_input.CaseError, match="needs sex"):
        case_input.require(c, "sex", model="X-linked model")


def test_a_pgx_phenotype_case_is_valid_without_a_variant_classification():
    c = case_input.validate_case(dict(case_id="SYN-2", finding_type="pharmacogenomic",
                                      age_years=9, gene="CYP2C19", classification="not_applicable",
                                      pgx_phenotype="poor", classification_source="synthetic lab",
                                      synthetic=True))
    assert c["sex"] is None and "sex" in c["missing"]


def test_a_vus_is_not_actionable():
    c = case_input.validate_case({**GOOD, "classification": "uncertain_significance"})
    assert case_input.actionable_classification(c) is False
    assert len(case_input.data_dictionary_rows()) == len(case_input.FIELDS)


@pytest.mark.parametrize("current", [0.0, 0.6, 17.9, 24.99, 25.0])
def test_option_value_boundaries(current):
    ov = option_value.deferred_option_value(
        value_at_activation=10_000.0, activation_age=25.0, current_age=current, rate=0.03,
        p_information_retained=1.0, p_acted_on=1.0, p_identified_otherwise=0.0)
    assert ov["realized_before_activation"] == 0.0
    assert 0 < ov["value_now"] <= 10_000.0
    assert ov["value_now"] == pytest.approx(10_000.0 * 1.03 ** -(25.0 - current))


def test_option_value_refuses_an_activation_age_already_passed():
    with pytest.raises(ValueError):
        option_value.deferred_option_value(
            value_at_activation=1.0, activation_age=25.0, current_age=25.5, rate=0.03,
            p_information_retained=1.0, p_acted_on=1.0, p_identified_otherwise=0.0)
