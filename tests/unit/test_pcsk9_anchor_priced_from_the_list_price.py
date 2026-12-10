# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""F-PCSK9 (2026-11-28, review R2 item 7): the PCSK9 gene anchor's cost of acting is a list price over the horizon, not a lifetime floor of 3,000 USD.

The anchor carried `cost: 3_000` "once over a lifetime", left deliberately because correcting it "needs a repriced annual cost and a horizon". Kellogg et al. (JAMA Netw Open 2026;9(5):e2610707) print the
2025 direct-to-consumer annual list prices (alirocumab 6,600 and evolocumab 7,200 USD; inclisiran 10,800 in year 1 and 7,200 after) and a 7% a year drug discontinuation. The anchor now takes the evolocumab price,
restated once to the price year, times the expected years on the drug over the ten-year personal horizon (the shape of the statin anchor beside it, ten years of drug): about 54,000 USD against the old 3,000. Published
figures and registry values only."""
from __future__ import annotations

import dataclasses
import re
from pathlib import Path

import pytest

from econ.parameters import gene_anchors as ga
from econ.parameters import params as ep
from econ.parameters.currency import inflate_usd
from econ.voi import value_of_information as voi

ROOT = Path(__file__).resolve().parents[2]


def test_the_registry_holds_the_printed_price_the_printed_persistence_and_the_trial_hazard_ratio_with_their_sources():
    price, stop, hr = ep.get("pcsk9i_annual_price"), ep.get("pcsk9i_annual_discontinuation"), ep.get("pcsk9i_trial_hazard_ratio")
    assert (price.value, price.low, price.high, price.price_year, price.tier) == (7200.0, 6600.0, 7200.0, 2025, "published")
    assert price.citation == "doi:10.1001/jamanetworkopen.2026.10707" and "list price" in price.note.lower() and "2025" in price.price_year_basis
    assert (stop.value, stop.tier, stop.citation) == (0.07, "published", "doi:10.1001/jamanetworkopen.2026.10707")
    assert (hr.value, hr.low, hr.high, hr.citation) == (0.80, 0.73, 0.88, "PMID:28304224")
    assert "not the derived 32%" in hr.note and "816 events (5.9%) against 1013 (7.4%)" in hr.note
    for p in (price, stop, hr):
        assert p.validate() == [], p.key


def test_the_cost_is_the_restated_list_price_times_the_expected_years_on_the_drug():
    """Computed here apart from the module: 7,200 USD of 2025 restated by the one index, times the sum of 0.93 ** t for t = 0 to 9 (7.37 years)."""
    annual = inflate_usd(7200.0, 2025, ep.PRICE_YEAR)
    years = sum(0.93 ** t for t in range(10))
    closed_form = (1 - 0.93 ** 10) / 0.07
    assert years == pytest.approx(closed_form) and years == pytest.approx(7.372, abs=0.001)
    cost = ga.PCSK9I_COST_OVER_HORIZON
    assert cost == pytest.approx(annual * years, abs=1.0)
    assert 50_000 < cost < 60_000
    assert ga.GENE_ANCHORS["PCSK9"]["cost"] == cost
    assert ga.GENE_ANCHORS["PCSK9"]["cost"] != 3_000


def test_it_is_a_ten_year_figure_like_the_statin_anchor_beside_it_and_about_a_hundred_times_it():
    statin_ten_years = ep.value("cost_statin_10yr")
    assert ga.GENE_ANCHORS["LDLR"]["cost"] == statin_ten_years == ga.GENE_ANCHORS["APOB"]["cost"]          # ten years of generic statin
    cost = ga.PCSK9I_COST_OVER_HORIZON
    assert cost / 500 == pytest.approx(108, abs=2)
    assert voi._gene_cost("PCSK9") == pytest.approx(cost) and voi._gene_cost("LDLR") == pytest.approx(500.0)


def test_the_cost_follows_its_inputs(monkeypatch):
    """No persistence loss means ten full years of the annual price; a lower price, a shorter horizon or more discontinuation lowers it."""
    base = ga._pcsk9i_cost_over_horizon()
    annual = ep.restated("pcsk9i_annual_price")

    def with_value(key: str, value: float):
        monkeypatch.setitem(ep.PARAMS, key, dataclasses.replace(ep.PARAMS[key], value=value))

    with_value("pcsk9i_annual_discontinuation", 0.0)
    assert ga._pcsk9i_cost_over_horizon() == round(annual * 10) > base
    with_value("pcsk9i_annual_discontinuation", 0.07)
    with_value("horizon_years_personal", 5.0)
    assert ga._pcsk9i_cost_over_horizon() == round(annual * sum(0.93 ** t for t in range(5))) < base
    with_value("horizon_years_personal", 10.0)
    with_value("pcsk9i_annual_price", 6600.0)
    assert ga._pcsk9i_cost_over_horizon() < base


def test_the_anchor_no_longer_claims_to_pay_for_itself_at_the_list_price_and_the_floor_comment_is_gone():
    a = ga.GENE_ANCHORS["PCSK9"]
    assert a["penetrance"] * a["rrr"] * a["outcome_value"] < a["cost"]                         # what it displays as benefit does not cover what it costs
    src = (ROOT / "econ" / "parameters" / "gene_anchors.py").read_text(encoding="utf-8")
    assert "KNOWN FLOOR" not in src and re.search(r"THE COST IS REPRICED \(F-PCSK9", src)


def test_the_effect_is_the_trials_not_the_unsourced_statin_figure_and_not_the_derived_32_percent():
    """FOURIER's key secondary end point, hazard ratio 0.80 (registry), so a reduction of 0.20; the anchor said 0.50, the statin effect of the two anchors beside it."""
    a = ga.GENE_ANCHORS["PCSK9"]
    assert ep.value("pcsk9i_trial_hazard_ratio") == 0.80
    assert a["rrr"] == ga.PCSK9I_TRIAL_RRR == pytest.approx(1.0 - 0.80) and a["rrr"] != 0.50
    assert a["rrr"] != 0.32 and "PMID 28304224" in a["src"] and "7% a year" in a["src"]
    assert ga.GENE_ANCHORS["LDLR"]["rrr"] == 0.50 and ga.GENE_ANCHORS["APOB"]["rrr"] == 0.45          # the statin anchors are untouched
    # the penetrance is the PCSK9 carrier's EXCESS lifetime event probability over the non-carrier baseline (any-FH odds ratio 2.6 on the
    # 24.9% and 42.4% baselines; the lower excess, 0.214, is used when the sex is unknown; was 0.40, unsourced)
    assert a["penetrance"] == pytest.approx(0.214, abs=1e-3)
    assert a["penetrance"] * a["rrr"] * a["outcome_value"] == pytest.approx(0.214 * 0.20 * 200_000, rel=1e-3)
