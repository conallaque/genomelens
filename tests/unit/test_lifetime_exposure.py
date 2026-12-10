# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The lifetime chance of a first drug start, from age-banded start hazards,
US survival and in-year discounting (econ.modeled_total.lifetime_exposure).
Synthetic hazards only; the arithmetic is checked against closed forms."""
from __future__ import annotations

import math

import pytest

from econ import modeled_total as MT


def test_with_no_deaths_it_is_the_closed_form():
    h = 0.01
    p, d, stop = MT.lifetime_exposure([(40, 50, h)], 40, rate=0.0, mortality={})
    assert p == pytest.approx(1 - math.exp(-10 * h)) and stop == 50
    assert d == pytest.approx(p)          # no discounting at a zero rate


def test_counting_stops_at_the_top_printed_band_unless_it_is_open():
    bands = [(40, 60, 0.01)]
    _p, _d, stop = MT.lifetime_exposure(bands, 50, rate=0.03, mortality={})
    assert stop == 60
    mx = {a: 0.01 for a in range(0, 110)}
    p_open, _d, stop = MT.lifetime_exposure(bands, 50, rate=0.03, mortality=mx,
                                            top_open=True)
    assert stop == 110
    p_closed, _d, _s = MT.lifetime_exposure(bands, 50, rate=0.03, mortality=mx)
    assert p_open > p_closed


def test_nothing_is_counted_below_the_first_printed_band():
    p, _d, _s = MT.lifetime_exposure([(55, 75, 0.01)], 40, rate=0.0, mortality={})
    q, _d, _s = MT.lifetime_exposure([(55, 75, 0.01)], 55, rate=0.0, mortality={})
    assert p == pytest.approx(q)


def test_competing_death_lowers_the_chance():
    mx = {a: 0.02 for a in range(0, 110)}
    p0, _d, _s = MT.lifetime_exposure([(40, 80, 0.01)], 40, rate=0.0, mortality={})
    p1, _d, _s = MT.lifetime_exposure([(40, 80, 0.01)], 40, rate=0.0, mortality=mx)
    assert p1 < p0


def test_each_start_is_discounted_in_the_year_it_falls():
    h, r = 0.05, 0.03
    p, d, _s = MT.lifetime_exposure([(40, 41, h)], 40, rate=r, mortality={})
    assert d == pytest.approx(p / (1 + r) ** 0.5)
    p2, d2, _s = MT.lifetime_exposure([(40, 42, h)], 40, rate=r, mortality={})
    first = 1 - math.exp(-h)
    second = math.exp(-h) * (1 - math.exp(-h))
    assert d2 == pytest.approx(first / (1 + r) ** 0.5 + second / (1 + r) ** 1.5)


def test_the_ten_year_check_caps_the_window():
    p10, _d, stop = MT.lifetime_exposure([(40, 90, 0.01)], 55, rate=0.03,
                                         mortality={}, years=10)
    assert stop == 65 and p10 == pytest.approx(1 - math.exp(-0.1))


def test_the_default_life_table_is_the_engines():
    p, d, stop = MT.lifetime_exposure([(40, 75, 0.002), (75, 85, 0.008)], 55,
                                      rate=0.03, sex="male", top_open=True)
    assert 0 < d < p < 1 and stop > 100


KW = dict(wtp=100_000.0, horizon=10.0, rate=0.03, mcf=0.5, cost_per_exposure=0.0)


def _row(key, genes, age=55, **kw):
    rows = MT.decision_rows(set(genes), **KW, age=age, **kw)
    (r,) = [x for x in rows if x["decision"] == key]
    return r


@pytest.mark.parametrize("key,genes,drugs,first_status", [
    ("clopidogrel", {"CYP2C19"}, {"clopidogrel"}, MT.STATUS_DERIVED),
    ("warfarin", {"CYP2C9"}, None, MT.STATUS_MODELLED),
    ("allopurinol", {"HLA-B*58:01"}, {"allopurinol"}, MT.STATUS_DERIVED),
    ("abacavir", {"HLA-B*57:01"}, None, MT.STATUS_DERIVED),
])
def test_a_lifetime_decision_is_split_at_ten_years(key, genes, drugs, first_status):
    """The next 10 years rest on sourced routes and the latest printed
    shares; the years after hold those shares for life, a research row."""
    rows = MT.decision_rows(set(genes), **KW, age=55, drugs=drugs)
    (first,) = [r for r in rows if r["decision"] == key]
    later = [r for r in rows if r["decision"] == f"{key}_after_10y"]
    assert first["horizon"] == "the next 10 years"
    assert MT.status_of(first["basis"], first["inputs"], first["nmb"]) == first_status
    names = {i["name"] for i in first["inputs"]}
    assert not any("held at its latest printed value" in n for n in names)
    for r in later:
        assert any("held at its latest printed value" in i["name"] for i in r["inputs"])
        assert MT.status_of(r["basis"], r["inputs"], r["nmb"]) not in MT.EVIDENCE_SUPPORTED


def test_a_decision_without_sourced_lifetime_inputs_stays_at_ten_years():
    for key, genes in (("irinotecan", {"UGT1A1"}),
                       ("antidepressant_selection", {"CYP2C19"})):
        assert "horizon" not in _row(key, genes)


def test_af_is_not_counted_past_its_closed_top_band():
    (routes, _i) = MT._LIFETIME["warfarin"]
    af_only, _o = MT._lifetime_bands(routes[:1])
    assert max(hi for _lo, hi, _h in af_only) == 90


def test_anesthetics_are_counted_not_depleted_and_the_ryr1_row_is_now_valued():
    n, _d, _s = MT.lifetime_exposure([(40, 50, 0.5)], 40, rate=0.0,
                                     mortality={}, count=True)
    assert n == pytest.approx(5.0)          # 0.5 a year for 10 years
    r = _row("ryr1_anesthesia", {"RYR1"}, age=55, sex="female")
    assert r["exposure"] > r["exposure_10y"] > 0
    # each anesthetic's death averted is valued at the QALE of its own age
    # (audit m2, 2026-09-26), relative to the age-55 value in the row; the
    # strategy's costs fall per anesthetic on the unweighted discounted count
    # and the disclosure once (worked comparison, 2026-09-26): a negative is
    # a valid result for a genome-first carrier
    ct = r["cost_terms"]
    w = MT.lifetime_exposure(MT._ryr1_bands("female"), 55, rate=0.03, count=True,
                             sex="female",
                             weight=lambda x: MT.qale_at(x) / MT._QALE_DISC3[55])[1]
    n = MT.lifetime_exposure(MT._ryr1_bands("female"), 55, rate=0.03, count=True,
                             sex="female")[1]
    per_qaly = r["value_if_exposed"] + ct["per_anesthetic_2019"]
    assert ct["discounted_anesthetics"] == pytest.approx(n, abs=1e-4)
    assert r["nmb"] == pytest.approx(
        per_qaly * w - n * ct["per_anesthetic_2019"] - ct["disclosure_2019"], abs=0.02)
    assert MT.status_of(r["basis"], r["inputs"], r["nmb"]) == MT.STATUS_MODELLED


# ── edge cases (overnight brief, 2026-09-26) ─────────────────────────────
def test_immediate_mortality_counts_only_the_half_year_before_death():
    mx = {a: 1e6 for a in range(0, 111)}          # q = 1 within the year
    p, d, _s = MT.lifetime_exposure([(40, 80, 0.1)], 40, rate=0.0, mortality=mx)
    assert p == pytest.approx((1 - math.exp(-0.1)) * 0.5)
    assert d == pytest.approx(p)


def test_a_band_boundary_age_takes_the_upper_band():
    bands = [(40, 50, 0.01), (50, 60, 0.05)]
    p, _d, _s = MT.lifetime_exposure(bands, 50, rate=0.0, mortality={}, years=1)
    assert p == pytest.approx(1 - math.exp(-0.05))


def test_a_partial_final_year_is_counted_pro_rata():
    p, _d, stop = MT.lifetime_exposure([(40, 45.5, 0.1)], 40, rate=0.0,
                                       mortality={})
    assert stop == 45.5 and p == pytest.approx(1 - math.exp(-0.55))


def test_positive_discounting_is_monotone_and_zero_rate_is_undiscounted():
    b = [(40, 90, 0.01)]
    _p, d0, _ = MT.lifetime_exposure(b, 40, rate=0.0, mortality={})
    _p, d3, _ = MT.lifetime_exposure(b, 40, rate=0.03, mortality={})
    _p, d5, _ = MT.lifetime_exposure(b, 40, rate=0.05, mortality={})
    assert d0 > d3 > d5 > 0


def test_sex_specific_life_tables_differ_and_are_used():
    b = [(40, 110, 0.01)]
    pm, _d, _ = MT.lifetime_exposure(b, 60, rate=0.0, sex="male")
    pf, _d, _ = MT.lifetime_exposure(b, 60, rate=0.0, sex="female")
    assert pf > pm            # women survive longer, so more exposure


def test_no_exposure_is_counted_past_the_life_table():
    from econ import engine
    top = max(engine.life_table("Total")) + 1
    _p, _d, stop = MT.lifetime_exposure([(40, 200, 0.01)], 40, rate=0.0)
    assert stop == top
    p_open, _d, stop_open = MT.lifetime_exposure([(40, 60, 0.01)], 40, rate=0.0,
                                                 top_open=True)
    assert stop_open == top


def test_the_calculation_is_deterministic():
    b = [(40, 75, 0.002), (75, 85, 0.008)]
    assert (MT.lifetime_exposure(b, 55, rate=0.03, sex="male", top_open=True)
            == MT.lifetime_exposure(b, 55, rate=0.03, sex="male", top_open=True))


def test_qale_falls_with_age_and_reproduces_the_life_table_calculation():
    assert MT.qale_at(30) == pytest.approx(21.33, abs=0.01)
    assert MT.qale_at(60) == pytest.approx(13.24, abs=0.01)
    assert MT.qale_at(40) > MT.qale_at(55) > MT.qale_at(70) > 0
