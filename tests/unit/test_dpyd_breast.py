# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""DPYD-guided capecitabine in metastatic breast cancer (2026-10-01; in main 2026-10-30).

A second DPYD decision with its own key: Chiddarwar 2026 prices it at about
three times the colon QALY gain, and it describes other patients. These tests
pin the gates that stop it double counting or reaching a man, and the rule that
an unresolved sex is shown as not calculated rather than priced or dropped."""
from __future__ import annotations

import pytest

import econ.totals.modeled_total as MT
from econ.qualification import modeled_identity as MI
from econ.voi.value_of_information import _evidence_haircut

_KW = dict(wtp=1e5, horizon=10.0, rate=0.03, mcf=0.6, cost_per_exposure=0.0)


def _rows(**over):
    args = dict(drugs={"capecitabine"}, age=45, sex="female")
    args.update(over)
    return [r for r in MT.decision_rows({"DPYD"}, **args, **_KW)
            if r["decision"].startswith("dpyd")]


def _keys(**over):
    return [r["decision"] for r in _rows(**over)]


def test_the_breast_decision_has_its_own_key_and_the_colon_row_is_untouched():
    assert "dpyd_breast" in MT.DECISIONS and "dpyd" in MT.DECISIONS
    assert MT.DECISIONS["dpyd"].dqaly == 0.0038          # Brooks, unchanged
    assert MT.DECISIONS["dpyd_breast"].dqaly == 0.012    # Chiddarwar
    assert MI.DECISION_PAIR["dpyd_breast"] != MI.DECISION_PAIR["dpyd"]


def test_the_per_carrier_value_reproduces_the_source_arithmetic():
    rows = {r["decision"]: r for r in _rows()}
    # per tested +0.012 QALY and +$155 including a $174.81 test, over the
    # 6.3% who are dose-reduced
    expected = (0.012 * 1e5 + (174.81 - 155.0) * MT.price_factor(2024)) / 0.063
    assert rows["dpyd_breast"]["value_if_exposed"] == pytest.approx(expected, rel=1e-3)


def test_it_is_a_womans_disease_and_an_unresolved_sex_is_never_priced():
    assert "dpyd_breast" in _keys(sex="female")
    assert "dpyd_breast" not in _keys(sex="male")
    (r,) = [x for x in _rows(sex=None) if x["decision"].startswith("dpyd_breast")]
    assert r["nmb"] is None and r["exposure"] is None and r["today_missing"]
    assert "sex is not resolved" in r["today_reason"]
    assert r["value_if_exposed"] > 0                     # shown, not erased


def test_a_stated_capecitabine_start_is_claimed_once():
    """The colon row values a stated start; the breast row must yield rather
    than add a population expected value for the same drug."""
    assert _keys(planned={"capecitabine"}) == ["dpyd"]
    assert _keys(current={"capecitabine"}) == ["dpyd"]


def test_it_needs_the_drug_to_be_named():
    assert "dpyd_breast" not in _keys(drugs=set())


def test_the_row_is_research_not_evidence():
    """Its start probability counts a capecitabine start at any line but the
    source values first-line use: a labeled assumption."""
    for r in [x for x in _rows() if x["decision"].startswith("dpyd_breast")]:
        assert r["basis"] == MT.BASIS_DEFAULT
        assert any(i["tier"] == "assumption" and "first-line" in i["name"]
                   for i in r["inputs"])


def test_the_breast_exposure_is_a_floor_banded_by_age():
    assert [b[:2] for b in MT._MBC][0] == (20, 35) and MT._MBC[-1][1] == 110
    rates = [b[2] for b in MT._MBC]
    assert rates == sorted(rates)        # rises with age


def test_each_window_lists_the_bands_it_uses():
    first, later = [r for r in _rows() if r["decision"].startswith("dpyd_breast")]
    band = "metastatic breast cancer per 100,000 adult women a year, "
    names = [i["name"] for i in first["inputs"]]
    assert band + "ages 45-54" in names                           # the next 10 years, from 45
    assert band + "ages 55-64" not in names
    assert not any(n.endswith("20-34 to 85+") for n in names)     # never one representative rate
    later_names = [i["name"] for i in later["inputs"]]
    assert band + "ages 55-64" in later_names and band + "ages 85+" in later_names


def test_a_womans_build_with_both_dpyd_rows_stays_additive():
    from tests.unit.test_additivity_guard_2026_10_08 import _pgx
    dpyd = _pgx("DPYD", "DPYD", "capecitabine", "Intermediate Metabolizer (IM)")
    out = MT.build(disease_rows=[], fwe_rows=[dpyd], pgx_table={},
                   evidence_haircut=_evidence_haircut, wtp=100_000.0, test_cost=599.0,
                   sex="female", age=50)
    keys = {r["decision"] for r in out["decisions"]}
    assert {"dpyd", "dpyd_breast", "dpyd_breast_after_10y"} <= keys
    ad = out["additivity"]
    assert ad["evidence_supported"]["additive"] and ad["research"]["additive"]
    assert out["research_value"] is not None and out["not_summed"] == {}
