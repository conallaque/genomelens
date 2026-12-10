# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""EVPPI by regression on the PSA's own draws (L1-04, 2026-11-19): econ/methods/evppi.py, the decision layer that reads it, the
payload key that carries it and the page that prints it.

Ratchets: a parameter the PSA holds fixed is reported as not sampled (never $0); a parameter with no influence on INMB scores below
a small tolerance; EVPPI never exceeds EVPI by more than its standard error. Synthetic draws and synthetic pools only."""
from __future__ import annotations

import numpy as np
import pytest

from econ.methods import decision as ed
from econ.methods import engine as ee
from econ.methods import evppi as EV
from econ.parameters import params as ep

WTP = 100_000.0


def _draws(n=1500, seed=3, effect=3000.0, mean=50.0, noise=1500.0):
    """Synthetic PSA draws near the decision margin: INMB moves with `a` only; `b` and `c` are drawn and do nothing."""
    rng = np.random.default_rng(seed)
    a, b, c = rng.gamma(9.0, 1 / 3.0, n), rng.beta(4.0, 6.0, n), rng.normal(10.0, 2.0, n)
    inmb = mean + effect * (a - a.mean()) + rng.normal(0.0, noise, n)
    qaly = (inmb + 400.0) / WTP                   # cost 400 in every draw: INMB = qaly x WTP - cost
    return {"cost": [400.0] * n, "qaly": list(qaly),
            "params": [{"a": float(x), "b": float(y), "c": float(z)} for x, y, z in zip(a, b, c, strict=True)]}


def _evpi(d):
    y = np.asarray(d["qaly"]) * WTP - np.asarray(d["cost"])
    return float(np.maximum(y, 0).mean() - max(0.0, y.mean()))


def test_a_parameter_with_no_influence_scores_below_a_small_tolerance():
    d = _draws()
    r = {x["parameter"]: x for x in EV.from_psa_draws(d, wtp=WTP)["rows"]}
    evpi = _evpi(d)
    assert evpi > 300                                       # the draws straddle the decision: EVPI is material
    assert r["a"]["evppi_per_person_exact"] > 0.5 * evpi    # the parameter that moves INMB carries most of it
    for k in ("b", "c"):                                     # the two that do nothing are noise, and look like it
        assert r[k]["evppi_per_person_exact"] < 0.05 * evpi, (k, r[k])
        assert r[k]["evppi_per_person_exact"] <= 3 * r[k]["se"] + 1e-9, (k, r[k])


def test_a_parameter_that_does_not_vary_scores_zero_and_says_so():
    d = _draws(n=300)
    for p in d["params"]:
        p["fixed"] = 0.03
    r = {x["parameter"]: x for x in EV.from_psa_draws(d, wtp=WTP, n_bootstrap=20)["rows"]}
    assert r["fixed"]["evppi_per_person"] == 0 and r["fixed"]["varies_in_draws"] is False


@pytest.mark.parametrize("seed,mean", [(3, 50.0), (5, -300.0), (7, 2500.0)])
def test_evppi_never_exceeds_evpi_by_more_than_its_standard_error(seed, mean):
    d = _draws(seed=seed, mean=mean)
    res = EV.from_psa_draws(d, wtp=WTP)
    evpi = _evpi(d)
    assert res["evpi_per_person_exact"] == pytest.approx(evpi, abs=1e-6)
    assert res["bound_holds"] is True
    for r in res["rows"]:
        assert r["evppi_per_person_exact"] <= evpi + r["se"] + 1e-9, r
        assert r["within_evpi"] is True and r["se"] is not None and r["se"] >= 0


def test_a_parameter_that_decides_everything_carries_all_of_evpi():
    d = _draws(noise=0.0)
    res = EV.from_psa_draws(d, wtp=WTP, parameters=["a"])
    (a,) = res["rows"]
    assert a["evppi_per_person_exact"] == pytest.approx(res["evpi_per_person_exact"], rel=0.05)
    assert a["share_of_evpi"] == pytest.approx(1.0, abs=0.05)


# ── the engine records the draws; the decision layer reads EVPPI from them ──────────────────────────────────────────

def _build():
    return ee.pool_findings([ee.Finding(label="f", coi_key="Urologic", p_event=0.05, rrr=ep.value("actionable_rrr"),
                                        haircut=0.4, intervention_cost=ep.value("intervention_cost_standard"))])


@pytest.fixture(scope="module")
def layer():
    psa = ee.run_psa(_build(), n=400, test_cost=300.0, wtp=WTP, rebuild=_build, keep_draws=True)
    draws = psa.pop("_draws")
    d = ed.analyze_decision_layer(_build, tornado_rows=ee.tornado(_build(), test_cost=300.0, wtp=WTP, rebuild=_build),
                                  test_cost=300.0, wtp=WTP, fast=True, psa_draws=draws)
    return psa, draws, d


def test_run_psa_keeps_each_iterations_sampled_parameters(layer):
    psa, draws, _d = layer
    assert len(draws["params"]) == psa["n_iterations"] == 400
    assert set(draws["params"][0]) == {p.key for p in ep.sampleable()}


def test_the_decision_layer_reads_evppi_from_the_same_draws_as_evpi(layer):
    _psa, _draws, d = layer
    s = d["evppi_summary"]
    assert s["available"] and s["n_draws"] == d["evpi"]["n_iterations"] == 400 and d["evpi"]["basis"] == "psa_draws"
    assert s["evpi_per_person_exact"] == pytest.approx(d["evpi"]["evpi_per_person_exact"], abs=1e-6)
    assert s["n_sampled"] == len(ep.sampleable()) and s["n_registry"] == len(ep.PARAMS)
    sampled = [r for r in d["evppi"] if r["sampled"]]
    assert {r["parameter"] for r in sampled} == {p.key for p in ep.sampleable()}     # candidates: sampleable, not the tornado
    assert [r["evppi_per_person_exact"] for r in sampled] == sorted((r["evppi_per_person_exact"] for r in sampled),
                                                                   reverse=True)
    evpi = s["evpi_per_person_exact"]
    for r in sampled:      # no clamp: the share is the estimate over EVPI, and the bound is checked against the standard error
        assert r["share_of_evpi"] == (round(r["evppi_per_person_exact"] / evpi, 3) if evpi > 0 else None)
        assert r["within_evpi"] is True
    assert s["bound_holds"] is True


def test_a_fixed_parameter_is_reported_as_not_sampled_never_as_zero(layer):
    _psa, _draws, d = layer
    fixed = {r["parameter"]: r for r in d["evppi"] if not r["sampled"]}
    for key in ("horizon_years_personal", "discount_rate", "cost_wgs"):
        assert key in fixed, key
        assert fixed[key]["evppi_per_person"] is None and fixed[key]["status"] == "not sampled: see the scenarios"
        assert key not in {p.key for p in ep.sampleable()}
    assert all(r["status"].startswith("not sampled") for r in fixed.values())
    assert "wtp_per_qaly" not in fixed            # the decision threshold is not an uncertain parameter


def test_without_parameter_draws_no_evppi_is_reported():
    d = ed.analyze_decision_layer(_build, tornado_rows=[], test_cost=300.0, wtp=WTP, fast=True,
                                  psa_draws={"cost": [1.0, 2.0], "qaly": [0.0, 0.0]})
    assert d["evppi"] == [] and d["evppi_summary"]["available"] is False


# ── the payload key and the page ────────────────────────────────────────────────────────────────────────────────────

def test_analyze_evppi_returns_the_regression_result_given_the_decision_layer(layer):
    from econ.voi.value_of_information import analyze_evppi
    _psa, _draws, d = layer
    r = analyze_evppi([], decision=d)
    assert r["available"] is True and len(r["by_parameter"]) == len(ep.sampleable())
    assert {x["parameter"] for x in r["not_sampled"]} >= {"horizon_years_personal", "discount_rate"}
    assert r["bound_holds"] is True and r["n_sampled"] == len(ep.sampleable()) and r["n_registry"] == len(ep.PARAMS)
    assert all("se" in x and "share_of_evpi" in x for x in r["by_parameter"])
    refusal = analyze_evppi([{"kind": "coi", "coi_key": "Pathogenic", "p_event": 0.2, "rrr": 0.3, "qaly": 0.5}], seed=1)
    assert refusal["available"] is False and "econ.methods.evppi" in refusal["interpretation"]


def test_the_page_names_the_sampled_parameters_with_counts_from_code(layer):
    from report.pages.economics.pooled import _decision_voi_html
    _psa, _draws, d = layer
    h = " ".join(_decision_voi_html(d).split())
    assert (f"Perfect information about every sampled registry parameter ({len(ep.sampleable())} of {len(ep.PARAMS)}) "
            "would be worth") in h
    assert "horizon_years_personal" in h and "not sampled: see the scenarios" in h
    assert "&plusmn;" in h and f"same {d['evppi_summary']['n_draws']:,} draws" in h
