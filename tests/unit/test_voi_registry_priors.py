# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""EVPI is founded on cited intervals, not on a manufactured constant.

``analyze_evpi`` used to compute its uncertainty from ``_CONFIDENCE_CONC`` --
200 / 50 / 10, selected by a free-text ``confidence`` label and sourced by
nothing. The module said so itself and withheld its robustness verdict as a
result. These tests hold the replacement to the standard that criticism implies:
the figure must move when the *evidence* moves and must not move when an
unsourced dial moves.
"""

import dataclasses
import math
import random

import pytest

np = pytest.importorskip("numpy")

from econ import engine as ee
from econ import params as ep
from econ import voi_priors as vp
from econ.params import PARAMS
import econ.value_of_information as voi
from econ.value_of_information import COI, analyze_evpi


def _finding(coi_key: str) -> dict:
    entry = ee.COI_KEY_TO_PARAM.get(coi_key)
    return {
        "kind": "coi", "coi_key": coi_key, "label": coi_key,
        "confidence": "moderate", "horizon": 10,
        "p_event": ep.value(voi._BASELINE_PARAM_FOR_COI.get(coi_key)
                            or "baseline_event_probability"),
        "rrr": ep.value(voi._RRR_PARAM_FOR_COI.get(coi_key) or "actionable_rrr"),
        "qaly": ep.value(entry[1]) if entry else 0.5,
        "intervention": ep.value("intervention_cost_standard"),
    }


ALL = [_finding(k) for k in sorted(COI)]
WTP = float(voi.WTP["base"])
RATE = voi.DISCOUNT_RATE


# ── the gate ──────────────────────────────────────────────────────────────

def test_the_tier_taxonomy_really_is_the_citation_gate():
    """``tier != "assumption"`` is only a legitimate proxy for "cited" while the
    registry keeps those two properties aligned. The module's docstring rests on
    this, so it is asserted rather than assumed."""
    uncited_but_sampled = [
        p.key for p in PARAMS.values()
        if p.tier != "assumption" and p.low is not None and p.high is not None
        and not (p.citation or "").strip()
    ]
    assert not uncited_but_sampled, (
        "these parameters would be sampled by the VOI gate but carry no "
        f"citation, so the tier proxy has drifted: {sorted(uncited_but_sampled)}")


def test_every_assumption_tier_parameter_is_refused():
    for p in PARAMS.values():
        if p.tier == "assumption":
            got, why = vp.licensed(p.key)
            assert got is None and "assumption" in why


# ── the mutation test: the unsourced dial must be unreachable ─────────────

def test_the_unsourced_confidence_constant_no_longer_moves_evpi(monkeypatch):
    """The defect this work removes, stated as a test.

    Before: EVPI read $0 / $12 / $208 / $411 as ``_CONFIDENCE_CONC`` went
    200 / 50 / 10 / 5, so the number was a property of the dial. After: the dial
    is unreachable from this path and the payload must be byte-identical.
    """
    def payload():
        r = analyze_evpi(ALL, test_cost=0.0, n=400, seed=5)
        return (r["evpi"], r["evpi_by_shape"], r["sign_unstable_pathways"],
                r["nb_current_information"], r["prob_decision_reversal"])

    baseline = payload()
    for conc in (5.0, 10.0, 1000.0):
        monkeypatch.setattr(voi, "_CONFIDENCE_CONC",
                            {"high": conc, "moderate": conc, "low": conc})
        assert payload() == baseline, (
            f"EVPI still responds to _CONFIDENCE_CONC={conc}, so an unsourced "
            "constant is still reaching the calculation")


def test_that_mutation_test_can_actually_fail():
    """Positive control. The dial genuinely does move the *legacy* sampler, so
    the test above is checking a live wire rather than a dead one."""
    f = _finding("Celiac")
    spread = []
    for conc in (5.0, 500.0):
        rng = np.random.default_rng(0)
        saved = voi._CONFIDENCE_CONC
        voi._CONFIDENCE_CONC = {"high": conc, "moderate": conc, "low": conc}
        try:
            spread.append(float(np.std([voi._finding_nmb(f, WTP, RATE, rng=rng)[0]
                                        for _ in range(500)])))
        finally:
            voi._CONFIDENCE_CONC = saved
    assert spread[0] > 3 * spread[1], (
        "the legacy sampler no longer responds to _CONFIDENCE_CONC, so the "
        f"mutation test above proves nothing: spreads were {spread}")


# ── coverage is reported, not hidden ──────────────────────────────────────

def test_coverage_is_partial_and_is_reported():
    r = analyze_evpi(ALL, test_cost=0.0, n=200, seed=1)
    cov = r["registry_coverage"]
    assert 0 < cov["quantities_licensed"] < cov["quantities_total"], (
        "a partial-coverage report is the honest case; full or empty coverage "
        "would mean the gate had stopped discriminating")
    assert cov["quantities_total"] == 4 * len(ALL)
    # The two quantities that decide whether acting beats not acting are the
    # least well covered. That asymmetry is the finding, so it is pinned.
    assert cov["by_quantity"]["p_event"] < cov["by_quantity"]["qaly"]
    assert cov["by_quantity"]["rrr"] < cov["by_quantity"]["coi"]


def test_a_pathway_with_no_citable_interval_is_scenario_only():
    celiac = vp.resolve(_finding("Celiac"))
    assert celiac.status == vp.SCENARIO_ONLY
    assert celiac.sampled == {}
    assert len(celiac.refused) == 4
    assert "Celiac" in analyze_evpi(ALL, test_cost=0.0, n=200,
                                    seed=1)["scenario_only_pathways"]


def test_pgx_pathways_are_scenario_only_because_pgx_cea_has_no_intervals():
    r = vp.resolve({"kind": "pgx", "pgx_key": "PGx-generic", "label": "p"})
    assert r.status == vp.SCENARIO_ONLY
    assert all("no interval" in why for why in r.refused.values())


def test_refused_quantities_are_held_at_their_point_estimate():
    f = _finding("Celiac")
    res = vp.resolve(f)
    rng = random.Random(0)
    for _ in range(50):
        drawn = vp.draw_overrides(rng, res)
        assert drawn == {}, "a refused quantity was sampled anyway"
        assert (voi._finding_nmb(f, WTP, RATE, registry_draw=drawn)[0]
                == voi._finding_nmb(f, WTP, RATE)[0])


# ── the distribution-free result ──────────────────────────────────────────

def test_sign_stability_is_exact_at_the_corners():
    """Net benefit is multilinear and increasing in each registry quantity, so
    the cited box's extremes are at corners. Assert the measured structure: one
    pathway is sign-unstable, not none -- a test saying "nothing flips" would
    pass vacuously the day the resolution stopped resolving anything."""
    r = analyze_evpi(ALL, test_cost=0.0, n=200, seed=1)
    assert r["sign_unstable_pathways"] == ["Alzheimer"]
    assert r["sign_stable_pathways"] == len(ALL) - 1

    for f, res in zip(ALL, [vp.resolve(x) for x in ALL]):
        lo = voi._finding_nmb(f, WTP, RATE,
                              registry_draw=vp.corner_overrides(res, bound="low"))[0]
        hi = voi._finding_nmb(f, WTP, RATE,
                              registry_draw=vp.corner_overrides(res, bound="high"))[0]
        point = voi._finding_nmb(f, WTP, RATE)[0]
        assert lo <= point + 1e-9 <= hi + 2e-9, f"{f['label']} is not monotone"
        # THE CORNERS BOUND THE CITED BOX, NOT THE DRAWS. Draws over the box
        # (the uniform shape) stay inside the corners: that is what makes the
        # corner result exact. Registry-shape draws read [low, high] as a 95%
        # interval and, since the clamp was removed (2026-10-14), about one in
        # twenty falls outside it, so they may leave the box; the sign-stability
        # result is a statement about the box, which is what it says it is.
        rng = random.Random(7)
        for _ in range(200):
            v = voi._finding_nmb(
                f, WTP, RATE, registry_draw=vp.draw_overrides(rng, res, shape="uniform"))[0]
            assert lo - 1e-6 <= v <= hi + 1e-6, (
                f"{f['label']} drew {v} outside its own corner bounds "
                f"[{lo}, {hi}], so the corners are not bounds")


def test_widening_a_cited_interval_destabilises_a_stable_pathway(monkeypatch):
    """Positive control for the corner test: it must be capable of reporting
    instability it does not currently see."""
    key = ee.COI_KEY_TO_PARAM["Urologic"][1]
    widened = dataclasses.replace(PARAMS[key], low=0.0, high=float(PARAMS[key].high))
    monkeypatch.setitem(PARAMS, key, widened)
    cheap = dict(_finding("Urologic"), intervention=2000.0)
    res = vp.resolve(cheap)
    lo = voi._finding_nmb(cheap, WTP, RATE,
                          registry_draw=vp.corner_overrides(res, bound="low"))[0]
    assert lo < 0, "widening the interval did not move the corner; test is inert"


# ── invariants ────────────────────────────────────────────────────────────

def _jensen_gap(vals: np.ndarray) -> float:
    """Paired on one sample, so the large common level cancels within each draw
    rather than between two separately estimated means."""
    return float(np.maximum(vals, 0.0).mean() - max(vals.mean(), 0.0))


def test_evpi_is_non_negative_and_dominates_every_single_parameter_evppi():
    r = analyze_evpi(ALL, test_cost=0.0, n=3000, seed=11)
    evpi = r["evpi_by_shape"]["registry"]["evpi"]
    assert evpi >= 0.0

    resolutions = [vp.resolve(f) for f in ALL]
    for field in vp.COI_UNCERTAIN_FIELDS:
        rng = random.Random(23)
        total = 0.0
        for f, res in zip(ALL, resolutions):
            if field not in res.sampled:
                continue
            one = vp.PriorResolution(res.label, {field: res.sampled[field]}, {})
            total += _jensen_gap(np.array([
                voi._finding_nmb(f, WTP, RATE,
                                 registry_draw=vp.draw_overrides(rng, one))[0]
                for _ in range(3000)]))
        assert total >= -1e-9, f"EVPPI({field}) came out negative: {total}"
        assert evpi >= total - 1e-6, (
            f"EVPPI({field})={total} exceeds EVPI={evpi}, violating "
            "0 <= EVPPI <= EVPI")


def test_a_near_zero_evpi_is_not_reported_as_a_robustness_verdict():
    """The distinction the old code could not draw. Under partial coverage a
    small EVPI is ambiguous between "robust" and "not yet investigated", so the
    verdict stays withheld and the reason must name the coverage."""
    r = analyze_evpi(ALL, test_cost=0.0, n=200, seed=1)
    assert r["decision_robust"] is None
    assert "under-determined" in r["decision_robust_withheld_because"]
    assert r["evpi_spread_is_stipulated"] is False
    if r["_small_by_threshold"]:
        assert "floor" in r["interpretation"]
        assert "robustness result" in r["interpretation"]


def test_a_reported_evpi_is_invariant_to_the_interval_shape():
    """The registry licenses bounds, not shapes. A point value is published only
    while every licensed shape rounds to it; otherwise the payload says the
    quantity is set-identified and withholds it."""
    r = analyze_evpi(ALL, test_cost=0.0, n=1500, seed=2)
    assert set(r["evpi_by_shape"]) == set(vp.SHAPES)
    if r["evpi_is_shape_invariant"]:
        assert r["evpi"] is not None
        assert len({round(v["evpi"]) for v in r["evpi_by_shape"].values()}) == 1
        assert r["evpi_withheld_because"] is None
    else:
        assert r["evpi"] is None
        assert "set-identified" in r["evpi_withheld_because"]


def test_an_unresolvable_evpi_reading_is_labelled_as_such():
    """EVPI here is a rare-event quantity -- the decision turns over in a couple
    of draws in ten thousand -- so at a few thousand draws the reading is mostly
    determined by whether the tail got sampled. Publishing it without a standard
    error beside it would invite exactly the error this change removes: reading a
    noise realization as a measurement."""
    # Since the clamp was removed (2026-10-14) the registry shape's unclipped
    # tails turn the decision over often enough to resolve at this n, while
    # the uniform shape still cannot. The labeling rule is what this pins:
    # each shape says resolvable exactly when EVPI exceeds twice its standard
    # error, and the overall reading is resolvable only if every shape is.
    for seed in (3, 8, 14):
        coarse = analyze_evpi(ALL, test_cost=0.0, n=1200, seed=seed)
        by = coarse["evpi_by_shape"]
        for shape in by.values():
            assert shape["resolvable"] is (shape["evpi"] > 2.0 * shape["mcse"])
        assert coarse["evpi_is_resolvable"] is all(s["resolvable"] for s in by.values())
        assert by["uniform"]["resolvable"] is False
        assert coarse["evpi_is_resolvable"] is False

    # Across seeds, not one: the registry shape clears the bar by a factor of
    # only ~3, so a single seed could pass on luck. This is the same correction
    # already applied to the Strong 2015 single-seed test.
    #
    # D-039 (2026-11-06): with the cost-of-illness anchors restated from their
    # sources' price years, acting wins in more draws, and this set's registry
    # EVPI fell from about $1.12 to about $0.40: both shapes now round to $0, so
    # EVPI is one number again (asserted at the end). Three copies of the set,
    # each drawn independently so their EVPI adds, put the registry shape near
    # $1.2 against the uniform box's $0.08, which keeps the set-identified
    # labeling this test pins.
    #
    # Decision D-045 (2026-11-19) retiered coi_pathogenic_generic,
    # qaly_loss_pathogenic_generic, coi_iron_overload and coi_urologic to
    # `assumption`, so the gate no longer spreads them; their gamma tails were
    # what set the registry shape apart. Three copies now give the registry
    # shape about $0.07-0.11 beside the uniform box's $0.05-0.11 (seeds 1-4):
    # both round to $0, EVPI is one number again, and no number of copies
    # separates two shapes that now agree.
    for seed in (1, 2, 3, 4):
        fine = analyze_evpi(ALL * 3, test_cost=0.0, n=30_000, seed=seed)
        assert fine["evpi_is_resolvable"] is True, (
            f"seed {seed}: 30k draws could not separate EVPI from zero; if that "
            "is now generally true the resolvability rule needs revisiting, not "
            "this test")
        for shape in fine["evpi_by_shape"].values():
            assert shape["mcse"] > 0.0
            assert shape["evpi"] > 2.0 * shape["mcse"]
        # Resolvable, negligible, and no longer one number: real, measurable and
        # negligible are three separate claims. With the clamp removed
        # (2026-10-14) the registry shape's unclipped tails put EVPI near $1
        # while the uniform box puts it near $0, so the two licensed shapes no
        # longer round to the same dollar and the payload reports EVPI as
        # set-identified rather than printing either.
        # D-045: resolvable, negligible and ONE number again: evpi None
        # (set-identified) -> 0, shape-invariant, nothing withheld.
        assert fine["evpi"] == 0 and fine["evpi_is_shape_invariant"] is True
        assert fine["evpi_withheld_because"] is None
        assert all(round(s["evpi"]) <= 2 for s in fine["evpi_by_shape"].values())
    one = analyze_evpi(ALL, test_cost=0.0, n=60_000, seed=1)
    assert one["evpi_is_resolvable"] is True and one["evpi_is_shape_invariant"] is True
    assert one["evpi"] == 0 and one["evpi_withheld_because"] is None


# ── validation against an independent closed form ─────────────────────────

def test_evpi_matches_a_closed_form_oracle_on_a_single_parameter_pathway(monkeypatch):
    """Reduce a pathway to one uncertain quantity and check the estimator against
    an analytic answer derived without it.

    ``_evpi_uniform_oracle`` imports nothing from ``econ``; if it shared the
    estimator's code it would agree by construction. Net benefit is linear in a
    single quantity, so the uniform-shape EVPI has a closed form in the net
    benefit at each end of the cited interval.
    """
    from _evpi_uniform_oracle import evpi_two_action_uniform

    # Leave exactly one licensed quantity by demoting the other to the tier the
    # gate refuses -- exercising the real gate rather than bypassing it.
    cost_key, qaly_key = ee.COI_KEY_TO_PARAM["Urologic"]
    monkeypatch.setitem(PARAMS, cost_key,
                        dataclasses.replace(PARAMS[cost_key], tier="assumption"))

    f = dict(_finding("Urologic"), intervention=0.0)
    res = vp.resolve(f)
    assert set(res.sampled) == {"qaly"}, (
        f"expected one licensed quantity, got {sorted(res.sampled)}")

    # Place the intervention cost so the decision genuinely turns over inside the
    # cited interval; with no sign change EVPI is 0 and the oracle is vacuous.
    end_lo = voi._finding_nmb(f, WTP, RATE,
                              registry_draw=vp.corner_overrides(res, bound="low"))[0]
    end_hi = voi._finding_nmb(f, WTP, RATE,
                              registry_draw=vp.corner_overrides(res, bound="high"))[0]
    straddling = dict(f, intervention=0.5 * (end_lo + end_hi))
    lo = voi._finding_nmb(straddling, WTP, RATE,
                          registry_draw=vp.corner_overrides(res, bound="low"))[0]
    hi = voi._finding_nmb(straddling, WTP, RATE,
                          registry_draw=vp.corner_overrides(res, bound="high"))[0]
    assert lo < 0 < hi, f"decision does not turn over in [{lo}, {hi}]"

    expected = evpi_two_action_uniform(lo, hi)
    assert expected > 1.0, "oracle returned ~0; the test would pass vacuously"

    got = analyze_evpi([straddling], test_cost=0.0, n=40_000,
                       seed=17)["evpi_by_shape"]["uniform"]["evpi"]
    assert got == pytest.approx(expected, rel=0.03), (
        f"estimator {got} disagrees with the closed form {expected}")


def test_the_oracle_shares_no_code_with_the_estimator():
    """Structural, not a source-text scan: parse the oracle's imports."""
    import ast
    import inspect

    import _evpi_uniform_oracle as o

    imported = set()
    for node in ast.walk(ast.parse(inspect.getsource(o))):
        if isinstance(node, ast.Import):
            imported.update(a.name for a in node.names)
        elif isinstance(node, ast.ImportFrom):
            imported.add(node.module or "")
    offenders = {m for m in imported if m.split(".")[0] == "econ"}
    assert not offenders, f"the oracle imports {sorted(offenders)}"
