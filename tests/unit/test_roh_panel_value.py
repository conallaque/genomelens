# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The ROH finding's value (decisions D-036, D-037): the carrier-panel decision it informs, built from sourced inputs.

`econ/pathways/reproductive/roh_panel_value.py`. The yield multiplier is the one invented input and is labeled so; every
other input names its source, everything behind the figure is shown (D-037), and the figure is in no total.
"""
import pytest

from econ.parameters import currency
from econ.parameters import params as ep
from econ.pathways.reproductive import roh_panel_value as R


def test_the_inputs_are_the_sources_numbers():
    assert (R.EXPANDED_PER_100K, R.GUIDELINE_PER_100K) == (159.2, 55.2)              # Haque 2016, Northern European
    assert pytest.approx(245_310.25, abs=0.01) == R.LIFETIME_COST_AUD                 # Schofield 2025: A$1.87 bn / 7,623
    assert pytest.approx(9_438 / 1_983) == R.QALY_PER_AVERTED_BIRTH
    # the lifetime cost in the price year: the Fed's 2022 AUD rate, then CPI-U medical care 2022 to the price year
    aud_in_usd = 245_310.25 * currency.usd_per_unit("AUD", 2022)
    assert pytest.approx(aud_in_usd * currency.us_medical_index(ep.price_year())[0] / currency.us_medical_index(2022)[0],
                         abs=0.02) == R.LIFETIME_COST_USD
    # the panels: CPT 81443 (CY2026) against CPT 81220 (CY2025, moved to 2026) plus CPT 81329 (CY2026)
    cpi = {y: currency.us_medical_index(y)[0] for y in (2025, 2026)}
    assert pytest.approx(2_448.56 - (556.60 * cpi[2026] / cpi[2025] + 137.00), abs=0.02) == R.EXPANDED_PANEL_USD - R.GUIDELINE_PANEL_USD


def test_the_cost_side_is_the_marginal_saving_read_from_table_1():
    """D2 (2026-11-28): ((1.71 - 0.1502) - (1.70 - 0.2719)) billion over 1,983 more births averted, A$66,414.52, converted by the one convention."""
    treatment_3gene, treatment_expanded = (1.71 - 0.1502) * 1e9, (1.70 - 0.2719) * 1e9
    saving = (treatment_3gene - treatment_expanded) / (2_067 - 84)
    assert saving == pytest.approx(66_414.52, abs=0.01) == pytest.approx(R.MARGINAL_COST_SAVING_AUD)
    aud_in_usd = saving * currency.usd_per_unit("AUD", 2022)
    assert pytest.approx(aud_in_usd * currency.us_medical_index(ep.price_year())[0] / currency.us_medical_index(2022)[0], abs=0.02) == R.MARGINAL_COST_SAVING_USD
    assert 49_000 < R.MARGINAL_COST_SAVING_USD < 51_000                                 # about 50 thousand dollars, not the average's 185 thousand
    assert R.MARGINAL_COST_SAVING_USD < R.LIFETIME_COST_USD / 3
    assert "UNDEFINED IN THE SOURCE" in R.QALY_FLAG and "PMID 40240435" in R.QALY_CITATION and "Table 1" in R.QALY_CITATION


def test_the_general_population_benefit_is_the_formula():
    v = R.roh_panel_value("none")
    per_birth = R.MARGINAL_COST_SAVING_USD + R.QALY_PER_AVERTED_BIRTH * float(ep.value("wtp_per_qaly"))
    expect = 104.0 / 1e5 * 2.0 * (2_067 / 7_623 / 0.50) * per_birth
    assert v["panel_benefit"] == pytest.approx(expect, abs=0.01)
    assert v["panel_net"] == pytest.approx(expect - 2 * (R.EXPANDED_PANEL_USD - R.GUIDELINE_PANEL_USD), abs=0.01)
    assert v["roh_value"] == 0.0 and v["roh_value_range"] == [0.0, 0.0]


def test_a_tier_adds_its_multiplier_less_one_and_the_range_brackets_the_base():
    none = R.roh_panel_value("none")["panel_benefit"]
    for tier in ("founder", "recent"):
        v = R.roh_panel_value(tier)
        m = R.YIELD_MULTIPLIER[tier][0]
        assert v["roh_value"] == pytest.approx((m - 1) * none, abs=0.02)
        lo, hi = v["roh_value_range"]
        assert lo <= v["roh_value"] <= hi


def test_unassessed_is_the_population_expectation_and_says_so():
    v = R.roh_panel_value(None)
    assert v["assessed"] is False and v["tier"] is None
    founder, recent = R.roh_panel_value("founder")["roh_value"], R.roh_panel_value("recent")["roh_value"]
    expect = R.TIER_SHARE["founder"][0] * founder + R.TIER_SHARE["recent"][0] * recent
    assert v["roh_value"] == pytest.approx(expect, abs=0.02)
    assert "not assessed" in v["basis"]


def test_every_row_is_labeled_and_kept_out_of_totals():
    for tier in ("none", "founder", "recent", None):
        v = R.roh_panel_value(tier)
        assert v["label"] == "Hypothetical, based on assumptions" and v["in_totals"] is False
        assert "not clinically supported" in v["caveat"]
        assert all(src for _name, _value, src in v["inputs"])
        assert "IVF" in v["not_charged"]


def test_the_averted_share_is_schofield_2025s_own_so_every_input_is_from_one_model():
    assert pytest.approx(2_067 / 7_623 / 0.50) == R.AVERTED_SHARE
    v = R.roh_panel_value("none")
    assert v["averted_share"] == round(R.AVERTED_SHARE, 4)
    names = [n for n, _v, _s in v["uptake"]]
    assert names[-1].startswith("affected births averted") and "divided out" in v["uptake"][0][2]


def test_the_value_of_a_birth_is_shown_with_its_parts():
    v = R.roh_panel_value("recent")
    # D2 (2026-11-28): the cost side is the MARGINAL saving, like the QALYs; the all-conditions average stays on the row for reference only
    assert v["value_per_averted_birth"] == pytest.approx(v["treatment_cost_saved_per_averted_birth"]
                                                         + v["qaly_value_per_averted_birth"], abs=0.02)
    assert v["value_per_averted_birth"] != pytest.approx(v["lifetime_cost_per_affected_child"] + v["qaly_value_per_averted_birth"], abs=1.0)
    assert v["lifetime_cost_per_affected_child_aud"] == pytest.approx(245_310.25, abs=0.01)
    assert v["treatment_cost_saved_per_averted_birth_aud"] == pytest.approx(66_414.52, abs=0.01)
    assert "averted affected birth" in v["benefit_counted"] and "at the margin" in v["benefit_counted"]


def test_the_acting_breakeven_is_a_figure_only_where_the_panel_can_pay(monkeypatch):
    assert R.roh_panel_value("none")["acting_breakeven"] is None
    assert "even if acting on a result cost nothing" in R.roh_panel_value("none")["acting_breakeven_note"]
    # with the marginal cost saving (D2) no tier pays for itself at its base multiplier: the recent tier's net is a few dollars negative
    assert R.roh_panel_value("recent")["panel_net"] < 0 and R.roh_panel_value("recent")["acting_breakeven"] is None
    monkeypatch.setitem(R.YIELD_MULTIPLIER, "recent", (20.0, 1.0, 20.0))                   # the top of the recent tier's range, where the panel does pay
    b = R.roh_panel_value("recent")
    assert b["panel_net"] > 0
    v = b["value_per_averted_birth"] - b["extra_panel_cost"] / b["expected_averted_births"]
    assert b["acting_breakeven"] == pytest.approx(v, rel=1e-3)      # the averted count is rounded to 6 places


def test_the_related_parents_risk_is_sheridans_and_the_same_whatever_the_tier():
    rows = [R.roh_panel_value(t)["partner_relationship"] for t in ("none", "founder", "recent", None)]
    assert all(r == rows[0] for r in rows)                 # not derived from the person's own F_ROH
    r = rows[0]
    assert (r["relative_risk"], r["relative_risk_range"]) == (2.19, [1.67, 2.85])
    assert r["absolute"] == pytest.approx(0.01659 * 2.19, abs=1e-4) and r["in_value"] is False
    assert "partner" in r["applies_to"]
