# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""HEMA 2026 uncertainty outputs (econ/hema.py, econ/uncertainty_register.py).

The identities that make the outputs one set of numbers are pinned on synthetic draws; the integration tests run the synthetic pooled
reference scenario (tools/econ_reference_scenario.py, BRCA1). Synthetic inputs only.
"""
from __future__ import annotations

import json
import random

import pytest

from econ import hema as H
from econ import uncertainty_register as R


def _draws(n=2000, seed=7, mu_c=400.0, mu_q=0.004, sd_c=300.0, sd_q=0.006):
    rng = random.Random(seed)
    return {"cost": [rng.gauss(mu_c, sd_c) for _ in range(n)], "qaly": [rng.gauss(mu_q, sd_q) for _ in range(n)],
            "test_cost": [599.0] * n}


@pytest.mark.parametrize("wtp", [50_000.0, 100_000.0, 150_000.0])
def test_the_identities_hold(wtp):
    d = _draws()
    r = H.at_threshold(d["cost"], d["qaly"], wtp)
    el = r["expected_loss_dollars"]
    assert el["no_testing"] - el["testing"] == pytest.approx(r["mean_inmb"])
    assert r["evpi_dollars"] == pytest.approx(min(el.values())) and r["evpi_dollars"] >= 0
    assert r["p_best"]["testing"] + r["p_best"]["no_testing"] == pytest.approx(1.0)
    assert r["mean_inhb_qalys"] * wtp == pytest.approx(r["mean_inmb"])
    for o in H.OPTIONS:
        assert r["expected_loss_qalys"][o] * wtp == pytest.approx(el[o])


def test_no_uncertainty_that_straddles_the_decision_means_zero_evpi():
    d = {"cost": [-100.0, -50.0, -10.0], "qaly": [0.01, 0.02, 0.03]}
    assert H.at_threshold(d["cost"], d["qaly"], 100_000)["evpi_dollars"] == 0


def test_the_probability_alone_can_point_to_the_wrong_option():
    """HEMA 6.4 / Fig 6.1: a right-skewed benefit can make testing best in fewer than half the draws yet best on expectation."""
    cost = [1000.0] * 10
    qaly = [0.0] * 7 + [0.2] * 3          # small loss in 7 draws, large gain in 3
    r = H.at_threshold(cost, qaly, 100_000)
    assert r["p_best"]["testing"] == pytest.approx(0.3)
    assert r["option_with_highest_expected_net_benefit"] == "testing" and r["option_most_likely_best"] == "no_testing"


def test_population_figures_share_the_population_evpi_convention():
    from econ.decision import population_evpi
    assert H.population_scale(0.05)["value"] == population_evpi(0.05)["population_evpi"]


def test_stability_requires_every_batch_to_agree():
    d = _draws(mu_q=0.004, sd_q=0.006)          # mean INMB near zero at 100k: batches disagree
    s = H.stability(d["cost"], d["qaly"], 100_000)
    assert s["n_batches"] == H.N_BATCHES and s["mcse_mean_inmb_dollars"] > 0
    clear = _draws(mu_q=0.05, sd_q=0.001)
    assert H.stability(clear["cost"], clear["qaly"], 100_000)["stable"] is True


def test_the_zero_net_benefit_price_is_mean_inmb_plus_mean_test_cost():
    d = _draws()
    v = H.value_based_test_price(d["cost"], d["qaly"], d["test_cost"], 100_000, linear=True)
    inmb = H.at_threshold(d["cost"], d["qaly"], 100_000)["mean_inmb"]
    assert v["price"] == pytest.approx(inmb + 599.0)
    assert "sunk" in v["applies_to"]
    assert H.value_based_test_price(d["cost"], d["qaly"], d["test_cost"], 100_000, linear=False)["available"] is False


def test_a_material_difference_from_the_deterministic_result_is_explained():
    c = H.deterministic_comparison({"incremental_cost": 110.0, "incremental_qaly": 0.01, "inmb": 890.0},
                                   {"incremental_cost": 100.0, "incremental_qaly": 0.01, "inmb": 900.0})
    assert c["any_material_difference"] is True and "not linear" in c["explanation"]


@pytest.mark.parametrize("p,s", [(0.03, "fewer than 1 in 20"), (0.7, "about 7 in 10"), (0.97, "more than 19 in 20")])
def test_frequencies_are_worded_for_people(p, s):
    assert H.fmt_frequency(p) == s


def test_the_plain_language_check_catches_jargon_percentages_and_misreadings():
    assert H.plain_language_problems("About 7 in 10 runs favored testing.") == []
    probs = H.plain_language_problems("The EVPI is small; 70% probability; the evidence is uncertain so it does not work.")
    assert len(probs) >= 3


# ── the register ────────────────────────────────────────────────────────────────────────────────────────────────────────

def test_the_shipped_register_is_valid():
    d = R.load()
    assert R.validate(d) == []
    assert {r["category"] for r in d["rows"]} >= {"sampling", "assumption", "extrapolation", "transferability", "omission",
                                                  "change_over_time", "method_problem", "bias"}


def test_scenario_values_are_the_registered_bounds():
    import econ.params as ep
    for s in R.scenarios(R.load()):
        for k, v in s["overrides"].items():
            assert v in (ep.get(k).low, ep.get(k).high), (s["id"], k, v)


@pytest.mark.parametrize("mutate,expect", [
    (lambda d: d["rows"][0].update(category="vibes"), "category"),
    (lambda d: d["rows"][0].update(representation="psa", resolvability="whenever"), "resolvability"),
    (lambda d: next(r for r in d["rows"] if r["category"] == "method_problem").update(resolvability="research"), "corrected"),
    (lambda d: d["scenarios"].append({"id": "S_BAD", "row": "U04", "title": "x",
                                      "overrides": [{"param": "marginal_cost_fraction", "use": "low"}]}), "sampled"),
    (lambda d: d["scenarios"].append({"id": "S_ORPHAN", "row": "U99", "title": "x", "overrides": []}), "does not exist"),
])
def test_the_validator_refuses_what_would_mislead(mutate, expect):
    d = json.loads(json.dumps(R.load()))
    mutate(d)
    assert any(expect in p for p in R.validate(d)), R.validate(d)


# ── the pooled reference scenario, end to end ──────────────────────────────────────────────────────────────────────────

@pytest.fixture(scope="module")
def built():
    from tools.econ_reference_scenario import POOLED_GENE, build
    return build(pooled_gene=POOLED_GENE)


def test_the_block_is_built_from_the_psa_draws(built):
    pooled = built["voi_result"]["pooled_economics"]
    h, psa = pooled["hema"], pooled["psa"]
    assert h["available"] and h["n_draws"] == psa["n_iterations"]
    assert abs(h["per_person"]["mean_inmb"] - psa["mean_inmb"]) <= 1
    # the PSA block rounds its probability to 4 places; the hema block keeps the draw share
    assert round(h["per_person"]["p_best"]["testing"], 4) == pytest.approx(psa["p_cost_effective"], abs=1e-9)
    assert "_draws" not in psa


def test_keeping_draws_changes_no_psa_output():
    """Stage A is additive: the PSA summary is identical with and without the exact draws, and the draws are the PSA's own."""
    from econ import engine as ee
    def pools():
        return ee.pool_findings([ee.Finding(label="a", coi_key="CAD", p_event=0.2, rrr=0.3, haircut=1.0, intervention_cost=500.0),
                                 ee.Finding(label="b", coi_key="T2D", p_event=0.2, rrr=0.3, haircut=1.0, intervention_cost=500.0)])
    a = ee.run_psa(pools(), n=300, seed=11, test_cost=100, rebuild=pools)
    b = ee.run_psa(pools(), n=300, seed=11, test_cost=100, rebuild=pools, keep_draws=True)
    d = b.pop("_draws")
    assert a == b
    assert len(d["cost"]) == 300
    r = H.at_threshold(d["cost"], d["qaly"], b["wtp"])
    assert abs(r["mean_inmb"] - a["mean_inmb"]) <= 1


def test_every_scenario_was_rerun_and_maps_to_a_register_row(built):
    h = built["voi_result"]["pooled_economics"]["hema"]
    reg = R.load()
    assert [s["id"] for s in h["scenarios"]] == [s["id"] for s in reg["scenarios"]]
    rows = {r["id"]: r for r in h["register"]}
    for s in h["scenarios"]:
        assert s["n_draws"] == h["n_draws"] and rows[s["row"]]["representation"] == "scenario"
        assert any(o["scenario"] == s["id"] for o in rows[s["row"]]["observed"])


def test_what_is_outside_the_psa_is_named(built):
    h = built["voi_result"]["pooled_economics"]["hema"]
    out = h["outside_psa"]
    assert out["not_represented"] and out["scenario_only"]
    assert out["method_problems_to_correct"] or out["corrected"]      # both are corrected since 2026-10-14 (prices; the clamp)
    assert {r["id"] for r in out["corrected"]} >= {"U07", "U08"}
    auto = {r["id"]: r for r in h["register"] if r.get("auto")}
    prov = built["voi_result"]["pooled_economics"]["provenance"]
    assert auto["U02"]["count"] == prov["n_unregistered"]
    import econ.params as ep
    assert auto["U01"]["count"] == len(ep.sampleable())


def test_the_payload_carries_the_block(built):
    u = built["payload"].uncertainty
    assert u.hema.get("available") is True and u.hema["text"]["population_inhb"].endswith("QALYs")


# ── Stage C: the decision menu and the comparison with published models ────────────────────────────────────────────────

def _menu(mean_inmb, price):
    h = {"per_person": {"mean_inmb": mean_inmb, "option_with_highest_expected_net_benefit": "testing" if mean_inmb >= 0 else "no_testing"},
         "value_based_test_price": {"available": True, "price": price}, "scenarios": [], "register": []}
    return {o["option"]: o for o in H.decision_menu(h)["options"]}


def test_the_menu_follows_expected_net_benefit_and_the_zero_benefit_price():
    m = _menu(500.0, 1100.0)
    assert m["Offer testing at the current price"]["indicated"] is True and m["Do not offer testing"]["indicated"] is False
    m = _menu(-300.0, 250.0)          # negative at the current price, positive below $250
    assert m["Offer testing at a lower price"]["indicated"] is True and m["Do not offer testing"]["indicated"] is False
    m = _menu(-900.0, -50.0)          # negative at any price
    assert m["Do not offer testing"]["indicated"] is True


def test_the_menu_is_prospective_and_names_both_irrecoverable_sides(built):
    menu = built["voi_result"]["pooled_economics"]["hema"]["decision_menu"]
    assert "sunk" in menu["framing"]
    assert menu["irrecoverable"]["wrong_yes"] and menu["irrecoverable"]["wrong_no"]
    assert "not computed" in menu["not_computed"]


def test_the_menu_is_withheld_for_an_unqualified_result(built):
    from report import uncertainty_report as U
    h = built["voi_result"]["pooled_economics"]["hema"]
    assert "Offer testing at the current price" not in U.layer2(h, False)
    assert "Offer testing at the current price" in U.layer2(h, True)


def test_the_abacavir_chain_agrees_with_schackman_on_health_once_rescaled():
    c = next(x for x in H.model_comparisons() if "abacavir" in x["decision"])
    g, p = c["genomelens"], c["published"]
    assert g["delta_qaly_per_person_tested"] == pytest.approx(p["delta_qaly_per_person_tested"], rel=0.15)
    assert "not a validation" in c["reading"]
    others = [x for x in H.model_comparisons() if x["genomelens"] is None]
    assert {x["decision"] for x in others} == {"HLA testing before allopurinol", "HLA testing before carbamazepine"}


# ── round 2: price axis, cost components, cross-page consistency ───────────────────────────────────────────────────────

def test_the_price_axis_is_an_exact_shift(built):
    h = built["voi_result"]["pooled_economics"]["hema"]
    pts = h["price_range"]["points"]
    assert len(pts) == 9 and pts[0]["price"] == h["price_range"]["low"] and pts[-1]["price"] == h["price_range"]["high"]
    for a, b in zip(pts, pts[1:]):
        assert (a["mean_inmb"] - b["mean_inmb"]) == pytest.approx(b["price"] - a["price"])
    tc = h["value_based_test_price"]["mean_test_cost_in_draws"]
    at = H.price_range({"cost": [1.0, 2.0], "qaly": [0.01, 0.02], "test_cost": [tc, tc]}, wtp=100_000, param_key="x", low=tc,
                       high=tc, steps=1)["points"][0]
    assert at["mean_inmb"] == pytest.approx(H.at_threshold([1.0, 2.0], [0.01, 0.02], 100_000)["mean_inmb"])


def test_the_cost_components_sum_to_the_incremental_cost(built):
    cc = built["voi_result"]["pooled_economics"]["hema"]["cost_components"]
    assert cc["available"] and cc["identity_max_abs_error_dollars"] <= 2.0
    assert sum(r["variance_share"] for r in cc["rows"]) == pytest.approx(1.0)
    assert cc["main_contributor"] in {r["component"] for r in cc["rows"]}


def test_the_pages_print_the_same_psa_figures(built):
    """HEMA 6.3: one account of the result across pages."""
    u = built["payload"].uncertainty
    h = u.hema
    assert h["text"]["mean_inmb_per_person"] == H.fmt_money(u.psa_mean_nmb)
    assert round(h["per_person"]["p_best"]["testing"], 3) == round(u.probability_cost_effective, 3)


def test_every_evpi_a_reader_can_see_is_named(built):
    rec = built["voi_result"]["pooled_economics"]["hema"]["evpi_reconciliation"]
    dec = built["voi_result"]["pooled_economics"]["decision"]["evpi"]["evpi_per_person"]
    assert rec["decision_layer_evpi_per_person"] == dec
    assert rec["per_finding_where"] and rec["decision_layer_where"] and rec["why_they_differ"]
    import re as _re
    from core.privacy_mode import ExecutionMode, active_mode, set_active_mode
    from report.renderers import build_html_report
    from tools.econ_reference_scenario import LABEL
    prev = active_mode()
    set_active_mode(ExecutionMode.SYNTHETIC_TEST)      # personal runs suppress the section that prints it
    try:
        main = build_html_report(tier1_results=[], apoe_genotype=None, ai_results={}, exec_summary=None,
                                 dna_filepath=f"/synthetic/{LABEL}.vcf.gz", no_ai=True, model="none",
                                 economics_result=built["economics_result"], voi_result=built["voi_result"],
                                 substitution_econ=built["substitution_econ"], reproductive_econ=built["reproductive_econ"],
                                 personal_econ=built["personal_econ"])
    finally:
        set_active_mode(prev)
    main = _re.sub(r"\s+", " ", main)
    m = _re.search(r"Perfect information about every sampled registry parameter \((\d+) of (\d+)\) would be worth "
                   r"<strong>(\$[\d,]+)</strong>", main)
    assert m, "the decision layer's EVPI should be printed outside personal mode"
    import econ.params as ep
    assert (int(m.group(1)), int(m.group(2))) == (len(ep.sampleable()), len(ep.PARAMS))
    assert m.group(3) == H.fmt_money(dec)


# ── long haul: one EVPI ─────────────────────────────────────────────────────────────────────────────────────────────────

def test_the_decision_layer_and_the_page_report_one_evpi(built):
    """HEMA 6.3: the decision layer reads EVPI from the PSA's own draws, so per person and per population it is the page's figure."""
    pe = built["voi_result"]["pooled_economics"]
    dev, h = pe["decision"]["evpi"], pe["hema"]
    assert dev["basis"] == "psa_draws" and dev["n_iterations"] == pe["psa"]["n_iterations"]
    assert dev["evpi_per_person"] == round(h["per_person"]["evpi_dollars"])
    assert pe["decision"]["population_evpi"]["population_evpi"] == h["population"]["evpi_dollars"]["value"]


# ── long haul: correlation bound ────────────────────────────────────────────────────────────────────────────────────────

def test_the_quantile_sampler_is_the_psa_distribution():
    import random
    import numpy as np
    import econ.params as ep
    rng = random.Random(5)
    for p in ep.sampleable()[:10]:
        a = np.array([ep.draw(rng, p) for _ in range(4000)])
        b = ep.draw_quantile(p, np.random.default_rng(1).random(4000))
        assert abs(a.mean() - b.mean()) <= 4 * a.std() / np.sqrt(4000) + 1e-12, p.key
        assert b.std() == pytest.approx(a.std(), rel=0.12), p.key


def test_coupling_a_group_widens_the_spread_where_the_group_is_active():
    from econ import engine as ee
    def pools():
        return ee.pool_findings([ee.Finding(label="t", coi_key="T2D", p_event=0.3, rrr=0.3, haircut=1.0, intervention_cost=500.0),
                                 ee.Finding(label="d", coi_key="Alzheimer", p_event=0.2, rrr=0.2, haircut=1.0, intervention_cost=300.0)])
    g = [x["parameters"] for x in R.correlation_groups()]
    a = ee.run_psa_coupled(pools(), n=600, seed=3, test_cost=100, rebuild=pools, groups=None)
    b = ee.run_psa_coupled(pools(), n=600, seed=3, test_cost=100, rebuild=pools, groups=g)
    inm = lambda d: [q * 100_000 - c for c, q in zip(d["cost"], d["qaly"])]
    import statistics as st
    assert st.pstdev(inm(b)) > 1.2 * st.pstdev(inm(a))


def test_the_bound_is_labelled_and_says_when_it_changes_nothing(built):
    cb = built["voi_result"]["pooled_economics"]["hema"]["correlation_bound"]
    assert cb["label"] == "a bound, not an estimate" and cb["groups"]
    assert cb["coupling_changes_nothing"] is (cb["independent"]["mean_inmb"] == cb["comonotonic"]["mean_inmb"])


# ── long haul: evidence populations ─────────────────────────────────────────────────────────────────────────────────────

def test_every_stated_population_is_quoted_from_its_citation():
    import json as _j
    import econ.params as ep
    doc = _j.loads(R.POPULATIONS_PATH.read_text())
    assert set(doc["parameters"]) == {p.key for p in ep._REGISTRY}
    for k, r in doc["parameters"].items():
        if r["stated"]:
            assert r["stated"].split(" ... ")[0].lower() in (ep.get(k).source or "").lower(), k
        if ep.get(k).tier == "assumption":
            assert r["kind"] == "assumption" and r["stated"] is None, k


def test_the_register_carries_the_population_counts(built):
    rows = {r["id"]: r for r in built["voi_result"]["pooled_economics"]["hema"]["register"]}
    ev = rows["U10"]["populations"]
    assert sum(ev["counts"].values()) == ev["n_registered"] and ev["us_setting"]


# ── long haul: model averaging ──────────────────────────────────────────────────────────────────────────────────────────

def test_model_averaging_needs_weights_with_a_basis():
    d = {"A": {"cost": [1.0] * 10, "qaly": [0.01] * 10}, "B": {"cost": [2.0] * 10, "qaly": [0.0] * 10}}
    assert H.model_average(d, None, wtp=100_000)["available"] is False
    assert H.model_average(d, {"A": {"weight": 0.5, "basis": ""}, "B": {"weight": 0.5, "basis": "x"}}, wtp=100_000)["available"] is False
    r = H.model_average(d, {"A": {"weight": 0.7, "basis": "elicited"}, "B": {"weight": 0.3, "basis": "elicited"}}, wtp=100_000)
    assert r["available"] and r["n_draws"] == 10
    assert r["mean_inmb"] == pytest.approx((7 * (0.01 * 100_000 - 1.0) + 3 * (0 - 2.0)) / 10)


def test_no_weights_are_recorded_so_nothing_is_averaged(built):
    ma = built["voi_result"]["pooled_economics"]["hema"]["model_average"]
    assert ma["available"] is False and "equal weights" in ma["reason"]


def test_the_existing_plain_summary_passes_the_plain_language_check(built):
    """HEMA 6.7 applied to the main report's plain summary (econ/plain.py), not only to the uncertainty page."""
    def walk(o):
        if isinstance(o, dict):
            for v in o.values():
                yield from walk(v)
        elif isinstance(o, list):
            for v in o:
                yield from walk(v)
        elif isinstance(o, str):
            yield o
    pl = built["voi_result"]["pooled_economics"]["plain"]
    hits = [(t, H.plain_language_problems(t)) for t in walk(pl) if H.plain_language_problems(t)]
    assert not hits, hits


def test_the_curated_tables_population_gap_is_measured(built):
    rows = {r["id"]: r for r in built["voi_result"]["pooled_economics"]["hema"]["register"]}
    cur = rows["U10"]["populations"]["curated"]
    prov = built["voi_result"]["pooled_economics"]["provenance"]
    assert cur["available"] and cur["n_numeric_fields"] == prov["n_unregistered"]
    assert 0 <= cur["n_with_a_named_population"] <= cur["n_numeric_fields"]
