# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""A9 (2026-11-23): the cohort simulator's inputs are registered, read when used, and leave through the cohort contract.

`econ/methods/cohort_simulator.py` kept its prevalences, purchaser ages, ancestry mix, Bass parameters, the unsourced
USD 4,463 data-asset value and the rest as literals. Each is now a parameter in `econ/parameters/params.py`
(`COHORT_SCENARIO_INPUTS`), tiered as an assumption until the author sets it, fixed (never sampled), and registered apart
from the valuation parameters, so the sourced share the reports print does not move (decided by Lane A under the standing
delegation, for the coordinator to confirm). Nothing the simulator returns moves: the pinned figures below were read on main
before the change.
Its cohort figures reach a partner as `CohortAggregate`s, and none makes a claim the partner disclosure scan forbids.
Synthetic inputs only.
"""
from __future__ import annotations

import inspect
import json

import pytest

from econ.audit import cohort_contract as cc
from econ.methods import cohort_simulator as cs
from econ.parameters import params as ep

KEYS = {p.key for p in ep.COHORT_SCENARIO_INPUTS}


def test_every_scenario_input_is_registered_as_an_unsampled_assumption():
    assert len(KEYS) == 26 and all(k.startswith("cohort_") for k in KEYS)
    assert ep.validate_registry(ep.COHORT_SCENARIO_INPUTS) == []
    for p in ep.COHORT_SCENARIO_INPUTS:
        assert p.tier == "assumption" and not p.dist and p.low is None and p.high is None, p.key
        assert ep.get(p.key) is p and ep.base(p.key) == p.value
    assert not KEYS & {p.key for p in ep.sampleable()}
    assert set(cs.SCENARIO_KEYS) <= KEYS


def test_they_are_registered_apart_so_the_sourced_share_does_not_move():
    assert not KEYS & {p.key for p in ep._REGISTRY}
    b = ep.assumption_burden()
    sourced = sum(1 for p in ep._REGISTRY if p.tier in ("published", "derived"))
    assert b["pct_sourced"] == round(100.0 * sourced / len(ep._REGISTRY), 1) == 70.1      # 54 of 77: was 51 of 74 (68.9) before the three published PCSK9 parameters
    # what registering them in the registry would have done to the share every report prints, computed, not typed
    assert round(100.0 * sourced / (len(ep._REGISTRY) + len(KEYS)), 1) == 52.4 < 68.0      # 54 of 103; below the floor D-045 set


def test_the_simulator_keeps_no_literal_for_them():
    for spec in cs.PREVALENCE.values():
        assert "p" not in spec and spec["src"] and spec["plain"]
    assert set(cs.AGE_DIST) == {"src"} and not hasattr(cs, "ANCESTRY_MIX")
    for fn, names in ((cs.adoption_curve, ("p_innovate", "q_imitate", "market_size", "behavioral_drag")),
                      (cs.data_asset_ltv, ("initial_value", "knowledge_growth", "reanalysis_cost"))):
        sig = inspect.signature(fn)
        assert all(sig.parameters[n].default is None for n in names), fn.__name__


def test_nothing_the_simulator_returns_moves():
    """The figures main returned before the change, at the same seed and size."""
    s = cs.simulate_cohort(n=2000)
    assert (s["mean_value"], s["median_value"], s["sd_value"], s["percentiles"]["p90"], s["share_of_value_in_top_decile"],
            s["share_with_any_value"], s["mean_wgs_only_value"]) == (3080, 1342, 4923, 6123, 0.42, 0.986, 1371)
    a = cs.adoption_curve()
    assert (a["p_innovation"], a["q_imitation"], a["market_size"], a["behavioral_drag"], a["peak_period"],
            a["final_penetration"], a["adopters_lost_to_behavioral_drag"]) == (0.03, 0.38, 1_000_000, 0.3, 8, 0.7826, 234_793)
    d = cs.data_asset_ltv()
    assert (d["initial_value"], d["lifetime_pv"], d["lifetime_pv_no_growth"], d["durability_share"],
            d["appreciation_premium"]) == (4463, 59_827, 42_533, 0.895, 0.407)


def test_an_override_reaches_the_simulation_when_it_runs():
    with ep.overridden({"cohort_bass_imitation": 0.5, "cohort_data_asset_initial_value": 1000.0}):
        assert cs.adoption_curve()["q_imitation"] == 0.5
        assert cs.data_asset_ltv()["initial_value"] == 1000
    with ep.overridden({"cohort_prevalence_acmg_secondary": 0.0}):
        assert not any(p["acmg_secondary"] for p in cs.simulate_cohort(n=300)["_personas"])
    assert cs.adoption_curve()["q_imitation"] == 0.38        # restored on exit


def test_the_cohort_figures_leave_as_typed_aggregates():
    s = cs.simulate_cohort(n=1000)
    aggs = cs.cohort_aggregates(s)
    assert all(isinstance(a, cc.CohortAggregate) for a in aggs)
    by = {a.key: a for a in aggs}
    assert by["simulated_mean_value"].value == s["mean_value"] and by["simulated_median_value"].value == s["median_value"]
    assert by["simulated_mean_value"].aggregation_basis == cc.MEAN_ACROSS_GENOMES
    assert all(a.cohort_size == 1000 for a in aggs)
    assert all(any("registered scenario inputs" in x and "assumption" in x for x in a.limitations) for a in aggs)
    assert not any(a.aggregation_basis == cc.SUM_OF_EXPECTED for a in aggs)      # never a sum of values
    assert cs.cohort_aggregates({"available": False}) == ()


def test_no_output_makes_a_claim_the_partner_scan_forbids():
    from tools.audit import partner_disclosure_scan as pds
    s = cs.simulate_cohort(n=300)
    text = json.dumps({k: v for k, v in s.items() if not k.startswith("_") and k != "personas_sample"})
    text += json.dumps(cs.adoption_curve()) + json.dumps(cs.data_asset_ltv())
    text += json.dumps([[a.label, a.qualification, *a.limitations] for a in cs.cohort_aggregates(s)])
    assert pds.scan_commercial_claims(text) == [], [str(f) for f in pds.scan_commercial_claims(text)]


def test_the_acmg_citations_name_the_list_in_force():
    """Lane B's B7 found two scope notes and the simulator's prevalence still citing ACMG SF v3.2 (Miller 2023)."""
    from econ.research import acmg_secondary_findings as acmg
    for key in ("coi_pathogenic_generic", "intervention_cost_monogenic"):
        p = ep.get(key)
        assert p.scope_citation == f"PMID:{acmg.PMID}" and "v3.3" in p.scope_note and "superseded v3.2" in p.scope_note
    src = cs.PREVALENCE["acmg_secondary"]["src"]
    assert "Miller" not in src and "v3.3" in src and "older than v3.2" in src
    note = ep.get("cohort_prevalence_acmg_secondary").note
    assert "has not been recomputed for v3.3" in note and acmg.PMID in note


@pytest.mark.parametrize("key", ["cohort_bass_innovation", "cohort_data_asset_initial_value", "cohort_age_mean"])
def test_each_input_says_it_is_an_assumption_until_the_owner_sets_it(key):
    assert "an assumption until the owner sets it" in ep.get(key).note
