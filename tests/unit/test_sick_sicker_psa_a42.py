# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""A42 (2026-11-27): the probabilistic analysis of the DARTH Sick-Sicker introductory tutorial, rebuilt from the paper's Table 2 through the engine's cohort PSA.

Alarid-Escudero et al., Med Decis Making 2023;43(1):3-20 (PMID 35770931), Table 2 and section 7. The inputs are the paper's printed distributions, drawn by the registry's own `params.draw`; what the paper prints about the
result is qualitative (which strategy has the highest expected net benefit and the highest probability of being cost-effective at each willingness to pay, and the order of the strategies' means), so the comparison is the
pre-registered reading in the notes (`lane-a.md`, A42), recorded as found in `data/validation/sick_sicker_psa.json` and held here. A pass is a VERIFICATION of the engine against a tutorial, not a validation of anything (D-031).
SYNTHETIC / published inputs only."""
from __future__ import annotations

import math
import random

import numpy as np
import pytest

from econ.audit import published_models as pm
from econ.parameters import params as ep

PARAMS = pm.sick_sicker_psa_parameters()
BY_KEY = {p.key: p for p in PARAMS}
PRINTED = {key: (family, a, b) for key, family, a, b in pm.SICK_SICKER_PSA_TABLE2}


def test_table_2_has_sixteen_drawn_inputs_and_the_two_that_are_not_drawn_are_zero():
    assert len(pm.SICK_SICKER_PSA_TABLE2) == 16 == len(PARAMS) == len(BY_KEY)
    assert set(BY_KEY) | {"c_D", "u_D"} == set(pm.SICK_SICKER_INTRO_INPUTS) - {"discount_costs", "discount_effects"}
    assert pm.SICK_SICKER_INTRO_INPUTS["c_D"] == 0.0 and pm.SICK_SICKER_INTRO_INPUTS["u_D"] == 0.0
    assert pm.SICK_SICKER_PSA_DRAWS == 1000


@pytest.mark.parametrize("key", sorted(PRINTED))
def test_the_registrys_draws_have_the_printed_distributions_mean_and_spread(key):
    family, a, b = PRINTED[key]
    mean, sd = pm.printed_distribution_moments(family, a, b)
    rng = random.Random(7)
    x = np.array([ep.draw(rng, BY_KEY[key]) for _ in range(20000)])
    assert abs(x.mean() - mean) < 4 * sd / math.sqrt(len(x)), (key, x.mean(), mean)
    assert x.std(ddof=1) == pytest.approx(sd, rel=0.04), (key, x.std(ddof=1), sd)
    if family == "beta":
        assert x.min() > 0.0 and x.max() < 1.0
    else:
        assert x.min() > 0.0


def test_the_printed_shapes_are_recovered_from_the_value_and_the_standard_error():
    """The registry's gamma takes shape (value / se)^2 and scale value / shape, its beta the pair with this mean and variance, its lognormal the median `value` and sdlog se / value."""
    for key, (family, a, b) in PRINTED.items():
        p = BY_KEY[key]
        if family == "gamma_rate":
            assert (p.value / p.se) ** 2 == pytest.approx(a) and p.value / ((p.value / p.se) ** 2) == pytest.approx(1.0 / b)
        elif family == "gamma_scale":
            assert (p.value / p.se) ** 2 == pytest.approx(a) and p.value / ((p.value / p.se) ** 2) == pytest.approx(b)
        elif family == "beta":
            common = p.value * (1 - p.value) / p.se ** 2 - 1.0
            assert p.value * common == pytest.approx(a) and (1 - p.value) * common == pytest.approx(b)
        else:
            assert p.value == pytest.approx(math.exp(a)) and p.se / p.value == pytest.approx(b)


def test_the_printed_gamma_for_treatment_bs_cost_has_a_mean_of_13000_not_12000():
    """Table 2 prints a base case of $12,000 beside gamma(86.2, 150.8); the distribution's own mean is $12,999 (the prose and the code say $13,000), so the probabilistic run is the $13,000 reading."""
    assert BY_KEY["c_trtB"].value == pytest.approx(13000.0, abs=2.0) and abs(BY_KEY["c_trtB"].value - 12000.0) > 900


def test_every_input_is_a_published_registry_record_with_its_citation_and_none_is_registered():
    for p in PARAMS:
        assert p.tier == "published" and p.citation == "PMID 35770931" and p.dist in ("gamma", "beta", "lognormal") and p.se > 0
    assert not any(p.key in ep.PARAMS for p in PARAMS), "published-model inputs stay out of the product's registry (they would join its audits)"


def test_the_analysis_runs_all_four_strategies_and_is_reproducible():
    one, two = pm.sick_sicker_intro_psa(n=12, seed=3), pm.sick_sicker_intro_psa(n=12, seed=3)
    assert one.strategies == ("Standard of care", "Strategy A", "Strategy B", "Strategy AB")
    assert np.array_equal(one.cost, two.cost) and np.array_equal(one.effect, two.effect) and one.held_fixed == ()
    assert set(one.draws[0]) == set(BY_KEY)
    assert pm.sick_sicker_intro_psa(n=2).seed == ep.DEFAULT_SEED


def test_the_four_strategies_at_the_distribution_means_are_the_deterministic_models_order():
    """A draw of every input at its mean (a held run) gives the deterministic model up to the two inputs whose mean is not the base case (u_H 200/203, c_S1, c_S2, the treatment costs by a few dollars)."""
    held = {p.key: p.value for p in PARAMS}
    got = pm.sick_sicker_intro(**held)
    det = pm.sick_sicker_intro(c_trtB=13000.0)
    assert list(got["incremental"]["frontier"]) == list(det["incremental"]["frontier"]) == ["Standard of care", "Strategy B", "Strategy AB"]
    assert got["incremental"]["status"]["Strategy A"] == "D"
    for s in got["strategies"]:
        assert got["strategies"][s]["cost"] == pytest.approx(det["strategies"][s]["cost"], rel=0.02)


def test_the_region_reader_names_the_strategy_by_probability_and_by_expected_net_benefit():
    result = pm.sick_sicker_intro_psa(n=200, seed=5)
    rows = pm.sick_sicker_psa_regions(result, [0.0, 100000.0, 1e9])
    assert [r["wtp"] for r in rows] == [0.0, 100000.0, 1e9]
    assert rows[0]["highest_probability"] == rows[0]["highest_expected_nmb"] == "Standard of care"      # nothing is paid for health: the cheapest strategy wins every draw
    assert rows[-1]["highest_expected_nmb"] == "Strategy AB"                                           # an unlimited willingness to pay buys the most QALYs


# ── the record: the result as found, held ─────────────────────────────────────────────────────────────────────────────────────

import json  # noqa: E402
from pathlib import Path  # noqa: E402

from tools.research import build_sick_sicker_psa as build  # noqa: E402

RECORD = Path(__file__).resolve().parents[2] / "data" / "validation" / "sick_sicker_psa.json"


def _record() -> dict:
    return json.loads(RECORD.read_text())


def test_the_record_holds_the_pre_registered_inputs_grid_and_sizes():
    rec = _record()
    assert [tuple(r) for r in rec["inputs"]["table2"]] == [tuple(r) for r in pm.SICK_SICKER_PSA_TABLE2]
    assert rec["grid"] == [float(w) for w in range(0, 200001, 10000)] == list(build.GRID)
    assert rec["large_sample"]["draws"] == build.LARGE_DRAWS == 20000 and rec["large_sample"]["seed"] == ep.DEFAULT_SEED
    assert rec["replicates"]["runs"] == build.REPLICATES == 100 and rec["replicates"]["draws_each"] == build.REPLICATE_DRAWS == 1000
    assert rec["source"] == build.SOURCE and "PMID 35770931" in rec["source"]


def test_the_verdict_is_the_rule_applied_to_the_stored_regions_and_means():
    rec = _record()
    assert build.verdict(rec["large_sample"]["regions"], rec["large_sample"]["means"]) == rec["verdict"]


def test_the_result_as_found_a_miss_at_one_grid_point_and_every_ordering_claim_holds():
    rec = _record()
    v = rec["verdict"]
    assert v["result"] == "miss"
    assert v["grid_points_that_differ_expected_nmb"] == [120000.0] and v["grid_points_that_differ_probability"] == [120000.0]
    assert all(v["ordering"].values()) and len(v["ordering"]) == 7
    regions = {r["wtp"]: r for r in rec["large_sample"]["regions"]}
    for w, r in regions.items():
        if w != 120000.0:
            assert r["highest_expected_nmb"] == r["highest_probability"] == build.printed_strategy(w), w
    assert regions[120000.0]["highest_expected_nmb"] == regions[120000.0]["highest_probability"] == "Strategy B"


def test_the_crossings_on_the_means_explain_the_one_miss():
    rec = _record()
    frontier = {name: (status, icer) for name, status, icer in rec["large_sample"]["frontier_on_means_at_100000"]}
    assert frontier["Strategy A"][0] == "dominated"
    b_vs_soc, ab_vs_b = frontier["Strategy B"][1], frontier["Strategy AB"][1]
    assert 70000 < b_vs_soc < 80000                                        # the paper: standard of care below $80,000, then B
    assert 120000 < ab_vs_b < 120000 * 1.002                              # the paper: AB from $120,000; the model's crossing is within 0.2 percent above it


def test_a_run_like_the_papers_shows_the_printed_pattern_about_half_the_time():
    rep = _record()["replicates"]
    assert 0.3 <= rep["share_expected_nmb_pattern_equals_printed"] <= 0.7
    assert sum(p["share"] for p in rep["patterns"]) == pytest.approx(1.0) and all(len(p["strategies_on_the_grid"]) == 21 for p in rep["patterns"])


def test_the_verdict_function_is_not_vacuous():
    rec = _record()
    regions, means = rec["large_sample"]["regions"], rec["large_sample"]["means"]
    as_printed = [dict(r, highest_expected_nmb=build.printed_strategy(r["wtp"]), highest_probability=build.printed_strategy(r["wtp"])) for r in regions]
    assert build.verdict(as_printed, means)["result"] == "pass"
    flipped = [dict(r, highest_probability="Strategy AB") if r["wtp"] == 50000.0 else r for r in as_printed]
    assert build.verdict(flipped, means)["grid_points_that_differ_probability"] == [50000.0] and build.verdict(flipped, means)["result"] == "miss"
    broken = {**means, "Strategy A": {**means["Strategy A"], "qaly": means["Strategy B"]["qaly"] + 1.0}}
    assert build.verdict(as_printed, broken)["result"] == "miss" and not build.verdict(as_printed, broken)["ordering"]["B is more effective than A"]


def test_a_fresh_smaller_run_agrees_with_the_record_where_it_is_not_a_boundary():
    rec = _record()
    fresh = pm.sick_sicker_intro_psa(n=2000, seed=ep.DEFAULT_SEED + 777)
    s = fresh.summary()
    for name, stored in rec["large_sample"]["means"].items():
        se = math.hypot(stored["cost_mc_se"], s[name]["cost_mc_se"])
        assert abs(s[name]["cost_mean"] - stored["cost"]) < 4 * se, name
        se_q = math.hypot(stored["qaly_mc_se"], s[name]["effect_mc_se"])
        assert abs(s[name]["effect_mean"] - stored["qaly"]) < 4 * se_q, name
    rows = {r["wtp"]: r for r in pm.sick_sicker_psa_regions(fresh, [30000.0, 100000.0, 160000.0])}
    assert rows[30000.0]["highest_expected_nmb"] == "Standard of care" and rows[100000.0]["highest_expected_nmb"] == "Strategy B" and rows[160000.0]["highest_expected_nmb"] == "Strategy AB"
    assert all(build.ordering_checks({n: {"cost": s[n]["cost_mean"], "qaly": s[n]["effect_mean"]} for n in fresh.strategies}).values())
