# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The headline's uncertainty (L1-01, 2026-11-19): one draw per decision, the probabilistic mean beside the point, what is held,
and the interval's Monte Carlo standard error (econ/methods/modeled_uncertainty.py, and the lines that print them).

Synthetic rows only: hand-built rows that name decisions with a printed range (`RANGES`), and the synthetic reference scenario."""
from __future__ import annotations

import re

import pytest

from econ.methods import modeled_uncertainty as MU
from econ.totals import modeled_total as MT

WTP = 118_891.36
RES = "EXPECTED / MODELED"                      # a research status
assert RES in MT.RESEARCH and MT.STATUS_DERIVED in MT.EVIDENCE_SUPPORTED

_PRICE_2023 = {"name": "medical-care price index 2023 to 2026", "value": 1.0792}
_MCF = {"name": "marginal-cost fraction applied to the averted event cost", "value": 0.6}


def _stroke(nmb_first=21.29, nmb_after=41.92, status=RES):
    """The two windows of the stroke decision, as `modeled_total._lifetime_split` writes them."""
    base = {"label": "CYP2C19-guided antiplatelet therapy after a minor stroke or TIA", "status": status,
            "exposure": 0.004625, "inputs": [_PRICE_2023, _MCF]}
    return [dict(base, decision="clopidogrel_stroke", nmb=nmb_first),
            dict(base, decision="clopidogrel_stroke_after_10y", decision_base="clopidogrel_stroke",
                 label=base["label"] + " (after the first 10 years)", nmb=nmb_after, exposure=0.028451)]


def _summ(rows, **kw):
    return MU.summarize(rows, wtp=WTP, evidence=MT.EVIDENCE_SUPPORTED, research=MT.RESEARCH, **kw)


# ── 1. one draw per decision per iteration ──────────────────────────────────────────────────────────────────────────

def test_every_window_of_a_decision_takes_the_same_draw():
    """The two windows move together: each draw is one quantile pushed through the same range, so every row's draw is its point
    times one shared ratio, and the tier's percentiles are the sums of the rows' own (comonotonic rows)."""
    u = _summ(_stroke(), n=1000)
    a, b = u["rows"]["clopidogrel_stroke"], u["rows"]["clopidogrel_stroke_after_10y"]
    assert a["p05"] / a["point"] == pytest.approx(b["p05"] / b["point"], abs=1e-3)
    assert a["p95"] / a["point"] == pytest.approx(b["p95"] / b["point"], abs=1e-3)
    r = u["research"]
    assert r["p05"] == pytest.approx(a["p05"] + b["p05"], abs=0.02)
    assert r["p95"] == pytest.approx(a["p95"] + b["p95"], abs=0.02)


def test_two_windows_of_one_decision_are_one_draw_of_their_total():
    """Independent windows understated the spread of their sum by sqrt(a^2 + b^2) / (a + b), 0.71 for two equal windows. Drawn
    once, two windows worth 30 each are exactly one row worth 60: the same interval to the cent, from the same seed."""
    two = _summ(_stroke(30.0, 30.0), n=2000)["research"]
    one = _summ(_stroke(60.0, 0.0)[:1], n=2000)["research"]
    assert (two["p05"], two["p50"], two["p95"]) == pytest.approx((one["p05"], one["p50"], one["p95"]), abs=0.011)


def test_the_docstring_says_clopidogrel_shares_one_quantile():
    doc = " ".join(MU.__doc__.split())
    assert "drawn independently from triangular" not in doc
    assert "clopidogrel's QALY and cost share one quantile" in doc and "ONE DRAW PER DECISION PER ITERATION" in doc
    assert {"clopidogrel"} == MU._CORRELATED


# ── 2. the probabilistic mean beside the point ──────────────────────────────────────────────────────────────────────

def _allopurinol(nmb=74.02, status=RES):
    return [{"decision": "allopurinol", "label": "HLA-B*58:01-guided urate-lowering therapy (allopurinol)", "nmb": nmb,
             "status": status, "exposure": 0.0073,
             "inputs": [{"name": "medical-care price index 2016 to 2026", "value": 1.278}]}]


def test_the_mean_differs_from_the_point_where_a_printed_range_is_asymmetric_and_names_it():
    """allopurinol's printed cost range (30 to 120 about 60) is asymmetric, so the triangular's mean cost is 70, not 60: the
    expected value falls below the point by exactly the arithmetic the draws use."""
    u = _summ(_allopurinol(), n=4000)
    r = u["research"]
    assert r["point"] == 74.02
    (q0, ql, qh), (c0, cl, ch) = MU.RANGES["allopurinol"]["qaly"], MU.RANGES["allopurinol"]["cost"]
    expected = 74.02 * (WTP * (ql + q0 + qh) / 3 - 1.278 * (cl + c0 + ch) / 3) / (WTP * q0 - 1.278 * c0)
    assert r["mean"] == pytest.approx(expected, abs=4 * r["mcse"]["mean"] + 0.01)
    assert r["mean"] < r["point"]
    mv = r["mean_vs_point"]
    assert mv["material"] is True and mv["relative"] < -0.05
    assert mv["asymmetric_ranges"][0]["decision"] == "allopurinol" and mv["asymmetric_ranges"][0]["term"] == "cost"
    assert u["rows"]["allopurinol"]["mean"] == pytest.approx(r["mean"], abs=0.01)


def test_a_symmetric_range_leaves_the_mean_at_the_point():
    """clopidogrel's printed ranges are symmetric about the point: no material difference, nothing named."""
    rows = [{"decision": "clopidogrel", "label": "CYP2C19-guided antiplatelet therapy", "nmb": 22.02, "status": RES,
             "exposure": 0.010141, "inputs": [{"name": "medical-care price index 2016 to 2026", "value": 1.278}]}]
    r = _summ(rows, n=4000)["research"]
    assert r["mean_vs_point"]["material"] is False
    assert abs(r["mean"] - r["point"]) <= 4 * r["mcse"]["mean"] + 0.01


def test_a_decisions_windows_are_named_once_by_the_decisions_own_label():
    named = _summ(_stroke(), n=500)["research"]["mean_vs_point"]["asymmetric_ranges"]
    pairs = [(a["decision"], a["term"]) for a in named]
    assert pairs and {d for d, _t in pairs} == {"clopidogrel_stroke"} and len(pairs) == len(set(pairs))
    assert all("after the first 10 years" not in a["label"] for a in named)


# ── 3. what is held ─────────────────────────────────────────────────────────────────────────────────────────────────

def test_every_ranged_row_lists_what_it_holds():
    clop = [{"decision": "clopidogrel", "label": "c", "nmb": 22.02, "status": RES, "exposure": 0.01,
             "inputs": [{"name": "medical-care price index 2016 to 2026", "value": 1.278}]}]
    u = _summ(clop + _stroke(), n=50)
    h = u["rows"]["clopidogrel"]["held"]
    assert any(x.startswith("exposure probability") for x in h)
    assert "carrier share (loss-of-function carriers escalated in the model)" in h
    assert "price factor (medical-care price index 2016 to 2026)" in h
    assert not any(x.startswith("marginal-cost fraction") for x in h)     # Limdi's cost is service costs: none applied
    s = u["rows"]["clopidogrel_stroke_after_10y"]["held"]
    assert any(x.startswith("marginal-cost fraction") for x in s) and not any(x.startswith("carrier share") for x in s)


def test_the_share_of_a_value_held_at_its_point_is_reported():
    rows = [*_allopurinol(100.0), {"decision": "no_such_row", "label": "unranged", "nmb": 300.0, "status": RES,
                                   "inputs": []}]
    u = _summ(rows, n=50)
    assert u["research"]["share_held"] == pytest.approx(0.75)
    assert u["unranged_rows"] == ["unranged"]
    assert u["evidence"]["share_held"] is None                    # no row in the tier: no share, not 0%


def test_the_lynch_rows_keep_their_own_held_list():
    from tests.unit.test_modeled_uncertainty import _engine_row
    # decision D-045: the engine's Lynch model is an alternative for an MLH1 carrier and carries no interval; it is still the primary
    # decision for an MSH6 carrier, so the helper's row is carrier_lynch_mlh1_female -> carrier_lynch_msh6_female
    r = _engine_row()[2]["rows"]["carrier_lynch_msh6_female"]
    assert r["held"] == list(MU._LYNCH_HELD) and "mean" in r


# ── 4. Monte Carlo standard errors ──────────────────────────────────────────────────────────────────────────────────

def test_the_interval_carries_batch_means_standard_errors():
    from econ.methods.hema import N_BATCHES
    r = _summ(_stroke(), n=2000)["research"]
    m = r["mcse"]
    assert m["batches"] == N_BATCHES and m["batch_size"] == 200
    assert 0 < m["p05"] < (r["p95"] - r["p05"]) and 0 < m["p95"] < (r["p95"] - r["p05"]) and m["mean"] > 0
    assert _summ(_stroke(), n=100)["research"]["mcse"] is None      # batches of 10 draws carry no standard error


# ── the point is the published total, and the interval brackets it ──────────────────────────────────────────────────

def test_each_tiers_point_is_the_published_value():
    from tests.unit.test_modeled_uncertainty import _b
    out = _b(age=55)
    u = out["uncertainty"]
    assert u["research"]["point"] == pytest.approx(out["research_value"], abs=0.01)
    assert u["evidence"]["point"] == pytest.approx(out["evidence_supported_value"], abs=0.01)


# ── printing: the summary page and findings-first, built from the payload ───────────────────────────────────────────

def _payload(u, decisions):
    return {"modeled_total": {"available": True, "evidence_supported_value": u["evidence"]["point"],
                              "research_value": u["research"]["point"], "uncertainty": u, "decisions": decisions}}


def test_the_summary_line_prints_the_mean_against_the_point_and_the_held_share():
    from report import econ_anchor as ea
    from report.pages.economics import summary as S
    rows = _allopurinol()
    u = _summ(rows, n=4000)
    p = _payload(u, rows)
    ents = {e.key: e for e in ea.modeled_total_entities(p)}
    mean_e = ents["d:MODELED_UNC_RES_MEAN"]
    assert mean_e.value == u["research"]["mean"] and dict(mean_e.components)["DETERMINISTIC_POINT"] == 74.02
    html = S._uncertainty_line(p["modeled_total"], ents, {}, None)
    text = re.sub(r"\s+", " ", re.sub(r"<[^>]+>", "", html))
    assert f"The probabilistic mean of the research value is ${round(u['research']['mean'])} against the point $74" in text
    assert "the cost range of HLA-B*58:01-guided urate-lowering therapy (allopurinol) is asymmetric about the point" in text
    assert "They carry 0% of the research value" in text and "exposure probability, carrier share and price factor" in text
    # the mean and its point are one anchored entity, declared by the row that prints them
    assert 'data-econ-c="DETERMINISTIC_POINT"' in html and "d:MODELED_UNC_RES_MEAN" in re.search(r'data-econ-row="([^"]*)"',
                                                                                                html).group(1)
    # the held share is a statement about the inputs, not a result: it sits in an input span
    assert re.search(r'<span data-econ-input="input">They carry', html)


def test_the_stated_age_scenario_line_prints_its_own_mean_against_its_point():
    """A run with a stated age prints the scenario's interval instead of the evidence tier's: its mean and point are the
    at-age build's evidence record (`scenario_at_stated_age.uncertainty`), anchored as one entity."""
    from report import econ_anchor as ea
    from report.pages.economics import summary as S
    rows = _allopurinol(status=MT.STATUS_DERIVED)
    u = _summ(rows, n=4000)
    assert u["evidence"]["mean_vs_point"]["material"]
    sc = {"value": 74.02, "rows": ["allopurinol"], "uncertainty": u["evidence"]}
    p = _payload(u, rows)
    p["modeled_total"]["scenario_at_stated_age"] = sc
    ents = {e.key: e for e in ea.modeled_total_entities(p)}
    assert dict(ents["d:SCENARIO_UNC_MEAN"].components)["DETERMINISTIC_POINT"] == 74.02
    html = S._uncertainty_line(p["modeled_total"], ents, sc, ents["d:SCENARIO_AT_STATED_AGE"])
    text = re.sub(r"\s+", " ", re.sub(r"<[^>]+>", "", html))
    assert "the modeled net monetary benefit at the assumed age lies" in text
    assert (f"The probabilistic mean of the modeled net monetary benefit at the assumed age is ${round(u['evidence']['mean'])} "
            "against the point $74") in text
    assert "Rows with no printed range, held at their point, carry 0% of the modeled net monetary benefit" in text
    assert "d:SCENARIO_UNC_MEAN" in re.search(r'data-econ-row="([^"]*)"', html).group(1)


def test_no_mean_line_where_the_mean_is_within_five_percent():
    from report import econ_anchor as ea
    from report.pages.economics import summary as S
    rows = _stroke()
    u = _summ(rows, n=1000)
    assert not u["research"]["mean_vs_point"]["material"]
    p = _payload(u, rows)
    html = S._uncertainty_line(p["modeled_total"], {e.key: e for e in ea.modeled_total_entities(p)}, {}, None)
    assert "probabilistic mean" not in html and "They carry" in html


def test_findings_first_states_the_held_share_and_the_mean_from_the_payload():
    from report import findings_first as FF
    u = _summ(_allopurinol(), n=4000)
    t = FF._held_and_mean(u)
    assert "Each decision takes one draw, shared by its windows." in t
    assert "Rows with no printed range, held at their point, carry 0% of the research value." in t
    assert f"The probabilistic mean of the research value is ${round(u['research']['mean'])} against the point $74" in t
    assert "(rows with no printed range, held at their point, carry 0% of the research value)" in (
        "decision models: 2,000-draw parameter uncertainty (" + FF._held_share(u) + ")")
    assert FF._held_and_mean({}) == "" and FF._held_share({}) == ""
