# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Health-economic pricing of the supplement section (wellness/supplement_economics.py).

SYNTHETIC GENOTYPES, LABS AND PRICES -- NOT A REAL PERSON.

Pinned here:
- the test-first vs blind arithmetic, on a hand-computed case: both expected costs, the cheaper strategy, the break-even
  prevalence and the break-even test price, plus the edges (exactly at break-even; a test that costs a year of product);
- every row carries a structural kind, status and tier; evidence rows have every input sourced; research rows name a default;
- a measured marker, an unknown sex on a sex-split line, and a missing price each give NOT CALCULATED with a reason;
- the decisions follow the project's linked-evidence rule (avoid -> E = 1; the alternative's own cost counts) and the per-exposure
  framing (no prescription probability);
- nothing is summed, and the economics reach the dashboard and report.html with their basis.
"""
from __future__ import annotations

import copy

import pandas as pd
import pytest

from econ.modeled_total import (BASIS_DEFAULT, BASIS_SOURCED, EVIDENCE_SUPPORTED, STATUS_DEFAULT, STATUS_DERIVED, STATUS_NOT_CALCULATED,
                                STATUS_VERIFIED)
from wellness import supplement_economics as E
from wellness import supplement_safety as ss
from wellness import supplements as S
from wellness.supplement_dashboard import render_dashboard_html, render_report_section


# ── the arithmetic ─────────────────────────────────────────────────────────────────────────────────────────────────────

def test_hand_computed_case_pins_both_strategies_and_the_break_even():
    """Blind: 12 x $10 = $120. Test first: $60 + 0.25 x 12 x $10 = $90. Break-even p* = (120 - 60) / 120 = 0.5."""
    r = E.compare_strategies(monthly_blind=10.0, test_cost=60.0, monthly_if_need=10.0, p_need=0.25)
    assert r["blind_cost"] == 120.0
    assert r["test_first_cost"] == 90.0
    assert r["cheaper"] == "test_first" and r["saving"] == 30.0
    assert r["break_even_prevalence"] == 0.5
    assert "below 50.0%" in r["break_even_reading"]
    # at p = 0.25 the first test could cost up to 120 - 30 = $90 and still break even
    assert r["break_even_test_price"] == 90.0


def test_above_the_break_even_blind_is_cheaper_and_at_it_they_are_equal():
    hi = E.compare_strategies(monthly_blind=10.0, test_cost=60.0, monthly_if_need=10.0, p_need=0.75)
    assert hi["test_first_cost"] == 150.0 and hi["cheaper"] == "blind" and hi["saving"] == 30.0
    at = E.compare_strategies(monthly_blind=10.0, test_cost=60.0, monthly_if_need=10.0, p_need=0.5)
    assert at["test_first_cost"] == at["blind_cost"] == 120.0 and at["cheaper"] == "equal"


def test_a_test_costing_a_year_of_product_never_pays():
    r = E.compare_strategies(monthly_blind=10.0, test_cost=120.0, monthly_if_need=10.0, p_need=0.0)
    assert r["break_even_prevalence"] == 0.0 and "at any prevalence" in r["break_even_reading"]
    assert r["cheaper"] == "equal"           # at P(need) = 0 the test alone equals the blind year
    r2 = E.compare_strategies(monthly_blind=10.0, test_cost=150.0, monthly_if_need=10.0, p_need=0.0)
    assert r2["cheaper"] == "blind" and r2["break_even_prevalence"] < 0


def test_a_cheaper_product_after_a_positive_test_moves_the_break_even_above_one():
    """Vitamin D shape: D3+K2 at $13 blind; D3 alone at $1.33 after a low result; a $30 test."""
    r = E.compare_strategies(monthly_blind=13.0, test_cost=30.0, monthly_if_need=1.33, p_need=0.25)
    assert r["test_first_cost"] == pytest.approx(30 + 0.25 * 12 * 1.33, abs=0.01)
    assert r["break_even_prevalence"] == pytest.approx((156 - 30) / (12 * 1.33), abs=1e-4)
    assert r["break_even_prevalence"] > 1 and "any prevalence" in r["break_even_reading"]


def test_an_expected_follow_up_test_is_added_to_the_test_first_arm():
    """B12 shape: a $20 follow-up needed by 15% adds $3 to the fixed cost and lowers p*."""
    base = E.compare_strategies(monthly_blind=10.0, test_cost=60.0, monthly_if_need=10.0, p_need=0.25)
    plus = E.compare_strategies(monthly_blind=10.0, test_cost=60.0, monthly_if_need=10.0, p_need=0.25, extra_tests=0.15 * 20)
    assert plus["test_first_cost"] == base["test_first_cost"] + 3.0
    assert plus["break_even_prevalence"] == pytest.approx((120 - 63) / 120, abs=1e-4)


def test_sign_of_the_saving_is_not_vacuous():
    """Mutation guard: swapping the arms must flip the verdict, so a sign error cannot pass the pins above."""
    a = E.compare_strategies(monthly_blind=10.0, test_cost=60.0, monthly_if_need=10.0, p_need=0.25)
    b = E.compare_strategies(monthly_blind=7.5, test_cost=0.0, monthly_if_need=10.0, p_need=1.0)   # test-first now costs 120 vs 90
    assert a["cheaper"] == "test_first" and b["cheaper"] == "blind"


# ── rows from cards, with synthetic tables ─────────────────────────────────────────────────────────────────────────────

SOURCED = "US retail median of 3 listing(s) for this product at the catalog dose, accessed 2026-10-10"

TABLES = {
    "econ": {
        "tests": {
            "82306": {"name": "Vitamin D, 25 hydroxy", "price_usd": 30.0, "price_year": 2025, "source": "synthetic CLFS row"},
            "36415": {"name": "Routine venipuncture", "price_usd": 3.0, "price_year": 2025, "source": "synthetic CLFS row"},
            "82728": {"name": "Ferritin", "price_usd": 13.0, "price_year": 2025, "source": "synthetic CLFS row"},
        },
        "test_first": {
            "vitamin_d": {"test_codes": ["82306", "36415"], "need_rule": "below 20 ng/mL", "if_need_product": "lab_vitamin_d3",
                          "prevalence": {"value": 0.2, "population": "synthetic adults", "source": "synthetic survey"}},
            "ferritin": {"test_codes": ["82728", "36415"], "need_rule": "below the product's line", "if_need_product": "same",
                         "prevalence": {"by_sex": {"female": {"value": 0.4, "population": "synthetic women", "source": "synthetic survey"},
                                                   "male": {"value": 0.05, "population": "synthetic men", "source": "synthetic survey"}}}},
        },
    },
    "products": {"lab_vitamin_d3": {"price": {"sourced": True, "monthly_usd_median": 1.5, "sources": [{}, {}]}}},
}


def _card(marker="vitamin_d", cost=13.0, cost_basis=SOURCED, state="not_measured", tier="recommended"):
    return {"name": f"Synthetic {marker} product", "product_id": "p_" + marker, "basis": "genotype_association", "tier": tier,
            "monthly_cost_usd": cost, "cost_basis": cost_basis,
            "lab_confirmation": {"marker": marker, "test": marker + " test", "state": state}}


def test_a_fully_sourced_card_gives_an_evidence_tier_cost_comparison():
    [row] = E.test_first_rows([_card()], TABLES)
    assert row["kind"] == E.KIND_COST_COMPARISON and row["label"] == E.COST_COMPARISON_LABEL
    assert row["status"] == STATUS_VERIFIED and row["tier"] == E.TIER_EVIDENCE
    assert row["qaly"] is None and "no trial" in row["qaly_reason"]
    res = row["result"]
    # blind 12 x 13 = 156; test first 30 + 3 + 0.2 x 12 x 1.5 = 36.6
    assert res["blind_cost"] == 156.0 and res["test_first_cost"] == 36.6 and res["cheaper"] == "test_first"
    assert res["break_even_prevalence"] == pytest.approx((156 - 33) / 18, abs=1e-4)
    assert all(i["basis"] == BASIS_SOURCED and i["source"] for i in row["inputs"])


def test_a_catalog_priced_card_is_a_research_figure():
    [row] = E.test_first_rows([_card(cost_basis=S.CATALOG_COST_BASIS)], TABLES)
    assert row["status"] == STATUS_DEFAULT and row["tier"] == E.TIER_RESEARCH
    assert any(i["basis"] == BASIS_DEFAULT and i["source"] == "" for i in row["inputs"])
    assert E.RESEARCH_LABEL in row["reason"]


def test_an_already_measured_marker_is_not_calculated():
    [row] = E.test_first_rows([_card(state="not_deficient")], TABLES)
    assert row["status"] == STATUS_NOT_CALCULATED and "already in the bloodwork" in row["reason"] and row["result"] is None


def test_a_sex_split_line_fails_closed_without_sex_but_still_gives_the_break_even():
    [row] = E.test_first_rows([_card("ferritin", cost=3.0)], TABLES, sex=None)
    assert row["status"] == STATUS_NOT_CALCULATED and "sex was not determined" in row["reason"]
    assert row["result"]["break_even_prevalence"] is not None and row["result"]["test_first_cost"] is None
    [f] = E.test_first_rows([_card("ferritin", cost=3.0)], TABLES, sex="female")
    [m] = E.test_first_rows([_card("ferritin", cost=3.0)], TABLES, sex="male")
    assert f["result"]["test_first_cost"] == pytest.approx(16 + 0.4 * 36, abs=0.01)
    assert m["result"]["test_first_cost"] == pytest.approx(16 + 0.05 * 36, abs=0.01)


def test_a_marker_without_a_recorded_test_is_not_calculated_and_cards_without_a_test_are_skipped():
    rows = E.test_first_rows([_card("omega3_index"), {**_card(), "lab_confirmation": {"marker": None}}], TABLES)
    assert len(rows) == 1 and rows[0]["status"] == STATUS_NOT_CALCULATED


def test_lab_cards_and_notes_get_no_test_first_row():
    rows = E.test_first_rows([{**_card(), "basis": "measured_lab"}, _card(tier="informational")], TABLES)
    assert rows == []


# ── the real tables and the real stack ─────────────────────────────────────────────────────────────────────────────────

FULL = dict(rs4680="AA", rs10741657="GG", rs2282679="GT", rs2228570="AG", rs731236="AA", rs602662="GG", rs1801198="CG",
            rs855791="AG", rs174547="CT", rs1799941="AG", rs1800795="GC", rs1695="AG", rs6721961="GT", rs762551="AC",
            rs1815739="CT", rs1801133="CT", rs1801131="AC")


def _df(**gts) -> pd.DataFrame:
    return pd.DataFrame({"genotype": list(gts.values())}, index=list(gts))


@pytest.fixture
def hfe_read_clear(monkeypatch):
    real = ss.assess_supplement_safety

    def fake(*a, **k):
        out = real(*a, **k)
        for g in out["genes"].values():
            g["state"], g["blocks"] = "not_triggered", []
        out["blocks"], out["cards"], out["n_refused"] = [], [], 0
        return out
    monkeypatch.setattr(ss, "assess_supplement_safety", fake)


def _all_rows(res):
    ec = res["economics"]
    return ec["test_first"] + ec["decisions"]


def test_the_real_tables_load_and_every_test_price_names_its_code_and_year():
    t = E.load_tables()["econ"]
    assert t["tests"], "data/supplements/economics.json has no test prices"
    for code, row in t["tests"].items():
        assert row.get("price_year"), code
        if row.get("basis") == BASIS_DEFAULT:
            assert row.get("source") == "" and "DEFAULT ASSUMPTION" in row.get("note", ""), code
        else:
            assert row.get("source") and code in row["source"], code


def test_an_unsourced_blood_draw_fee_is_a_sensitivity_never_in_the_figure(hfe_read_clear):
    """36415 has no determined Medicare rate: the figure leaves it out, the sensitivity adds it with its default basis."""
    res = S.build_supplement_stack(snps_df=_df(**FULL), inferred_sex="male", age=45)
    [vd] = [r for r in res["economics"]["test_first"] if r["marker"] == "vitamin_d"]
    assert "36415" not in " ".join(i["name"] for i in vd["inputs"])
    sv = vd["sensitivity"]
    assert sv and all(i["basis"] == BASIS_DEFAULT for i in sv["inputs"])
    assert sv["result"]["test_first_cost"] == pytest.approx(vd["result"]["test_first_cost"] + 9.09, abs=0.01)
    assert vd["status"] in EVIDENCE_SUPPORTED


def test_every_row_of_a_full_stack_has_a_structural_basis(hfe_read_clear):
    res = S.build_supplement_stack(snps_df=_df(**FULL), inferred_sex="female")
    ec = res["economics"]
    assert ec["status"] == "ok" and ec["test_first"]
    for r in _all_rows(res):
        assert r["kind"] in (E.KIND_COST_COMPARISON, E.KIND_DECISION)
        assert r["tier"] == E.tier_of(r["status"])
        if r["tier"] == E.TIER_EVIDENCE:
            assert r["inputs"] and all(i["basis"] != BASIS_DEFAULT and i["source"] for i in r["inputs"]), r["decision_id"]
        elif r["tier"] == E.TIER_RESEARCH:
            assert any(i["basis"] == BASIS_DEFAULT for i in r["inputs"]), r["decision_id"]
        else:
            assert r["reason"], r["decision_id"]
        assert r["decision_id"].startswith("benefit:supplement:")
    # one row per decision id: nothing is booked twice
    ids = [r["decision_id"] for r in _all_rows(res)]
    assert len(ids) == len(set(ids))
    # every genotype product with a confirming test has a row
    markers = {r["marker"] for r in ec["test_first"]}
    assert {"vitamin_d", "vitamin_b12", "ferritin", "omega3_index"} <= markers


def test_nothing_is_summed(hfe_read_clear):
    ec = S.build_supplement_stack(snps_df=_df(**FULL))["economics"]
    assert not [k for k in ec if "total" in k or "sum" in k and k != "not_summed"]
    assert "Not summed" in ec["not_summed"]


def test_the_stack_itself_is_unchanged_by_the_economic_layer(hfe_read_clear):
    """Read-only: the product list and its monthly total are what they were without the layer."""
    res = S.build_supplement_stack(snps_df=_df(**FULL))
    again = copy.deepcopy(res)
    E.price_stack(again)
    assert again["tiers"] == res["tiers"] and again["stack_summary"] == res["stack_summary"]


def test_k2_with_a_stated_warfarin_is_an_avoid_decision_priced_on_the_alternative(hfe_read_clear):
    res = S.build_supplement_stack(snps_df=_df(**FULL), current_drugs=["warfarin"])
    if (res["intelligence"] or {}).get("status") != "ok":
        pytest.skip("stack-intelligence module not installed")
    [k2] = [r for r in res["economics"]["decisions"] if r["decision_id"] == "benefit:supplement:k2_vka_avoidance"]
    assert k2["decision_kind"] == "avoid" and k2["effect"] == 1.0 and "realized now" in k2["trigger"]
    names = [i["name"] for i in k2["inputs"]]
    assert any(n.startswith("Alternative: D3 alone") for n in names)
    assert k2["incremental_cost"] == pytest.approx(k2["cost_intervention"] - k2["cost_comparator"], abs=0.01)
    assert k2["incremental_qaly"] is None and k2["not_calculated_parts"]
    # the D3-only card is priced as D3 itself, not at the D3 + K2 price it was copied from
    d3 = next(r for t in S.POSITIVE_TIERS for r in res["tiers"][t] if r["product_id"] == "vitamin_d3_only")
    assert "D3-only listing" in d3["cost_basis"] and d3["monthly_cost_usd"] < d3["catalog_monthly_cost_usd"]


def test_k2_without_a_listed_vka_is_a_value_if_started(hfe_read_clear):
    res = S.build_supplement_stack(snps_df=_df(**FULL))
    if (res["intelligence"] or {}).get("status") != "ok":
        pytest.skip("stack-intelligence module not installed")
    k2 = [r for r in res["economics"]["decisions"] if r["decision_id"] == "benefit:supplement:k2_vka_avoidance"]
    assert k2 and "IF one is started" in k2[0]["trigger"] and "probability" in k2[0]["trigger"]


def test_the_hfe_gate_prices_the_withheld_product_and_leaves_the_harm_not_calculated():
    carrier = {"carriers": [{"gene": "HFE", "rsid": "rs1800562", "variant": "C282Y", "dosage": 1},
                            {"gene": "HFE", "rsid": "rs1799945", "variant": "H63D", "dosage": 1}]}
    res = S.build_supplement_stack(snps_df=_df(**FULL), carrier_result=carrier)
    [g] = [r for r in res["economics"]["decisions"] if r["decision_id"] == "benefit:supplement:safety:hfe"]
    assert g["status"] == STATUS_VERIFIED and g["incremental_cost"] < 0 and g["effect"] == 1.0
    assert g["scope"].startswith("cost only") and g["not_calculated_parts"]


def test_an_unread_hfe_gate_is_not_calculated_but_shows_the_alternative_cost():
    res = S.build_supplement_stack(snps_df=_df(rs855791="AA"))
    [g] = [r for r in res["economics"]["decisions"] if r["decision_id"] == "benefit:supplement:hfe_iron_gate_unread"]
    assert g["status"] == STATUS_NOT_CALCULATED and any("ferritin + iron + TIBC" in i["name"] for i in g["inputs"])


def test_every_interaction_decision_carries_a_labeled_figure_and_its_reason(hfe_read_clear):
    """RC2: a timing, monitoring or caution interaction is priced from data/supplements/interaction_prices.json (an expected value, the
    value if the event occurs, or a measured no-harm result), each with its label and basis, never NOT CALCULATED."""
    res = S.build_supplement_stack(snps_df=_df(**FULL), current_drugs=["levothyroxine"])
    rows = [r for r in res["economics"]["decisions"] if r["decision_id"].startswith("benefit:supplement:interaction:")]
    assert rows and all(r["status"] != STATUS_NOT_CALCULATED and r["reason"].split(":")[0] in
                        ("Published", "Derived from published", "Estimated") and r["incremental_cost"] is not None for r in rows)


def test_the_price_table_covers_every_interaction_in_the_catalog():
    import json
    cat = json.loads((E.ROOT / "data" / "supplements" / "interactions.json").read_text(encoding="utf-8"))
    prices = json.loads(E.PRICES_PATH.read_text(encoding="utf-8"))
    ids = {x["id"] for k in ("drug_interactions", "nutrient_interactions", "pgx_rules") for x in cat[k]}
    assert ids <= set(prices["prices"]) | {"k2_vka"}, sorted(ids - set(prices["prices"]))
    for rid, p in prices["prices"].items():
        assert p["label"] in ("Published", "Derived from published", "Estimated") and p["basis"] and p["sources"], rid
        if p["kind"] in ("expected", "if_event"):
            assert p["event"] in prices["events"] and 0.0 <= p.get("e", 1.0) <= 1.0, rid
        assert p.get("act", "none") in prices["acts"], rid


def test_an_interaction_estimate_is_priced_in_2026_dollars_and_never_summed(hfe_read_clear):
    res = S.build_supplement_stack(snps_df=_df(**FULL), current_drugs=["levothyroxine"])
    econ = res["economics"]
    row = next(r for r in econ["decisions"] if r["decision_id"].endswith("interaction:b12_metformin"))
    # 2.0 points over 5 years x one visit, less one B12 check; a derived row (the visit is an assumed event, so a default input)
    assert 0.5 < row["cost_comparator"] < 4.0 and row["incremental_cost"] is not None and row["status"] in (STATUS_DERIVED, STATUS_DEFAULT)
    assert all(i["price_year"] in (None, 2024, 2025, 2026) for i in row["inputs"])
    assert "Not summed" in econ["not_summed"]


def test_a_broken_table_returns_unavailable_and_never_raises():
    assert E.price_stack({"tiers": {}}, tables={"econ": {}})["status"] == "unavailable"
    assert E.price_stack(None)["status"] == "unavailable"


def test_the_dashboard_and_report_show_every_figure_with_its_basis(hfe_read_clear):
    res = S.build_supplement_stack(snps_df=_df(**FULL), inferred_sex="female")
    page = render_dashboard_html(res)
    assert 'id="sx-econ"' in page and "Test first, or take it blind" in page and "Every input and its basis" in page
    assert "not a health benefit" in page and "Not summed" in page
    for r in res["economics"]["test_first"]:
        for i in r["inputs"]:
            if i["source"]:
                assert i["source"].replace("&", "&amp;")[:40] in page.replace("&#x27;", "'")
    rep = render_report_section(res)
    assert "Economics: cost comparisons, not health benefits" in rep


def test_the_log_line_reports_counts_and_choices_only():
    line = E.log_line({"status": "ok", "counts": {"evidence": 2, "research": 1, "not_calculated": 4},
                       "test_first": [{"marker": "vitamin_d", "status": STATUS_VERIFIED, "result": {"cheaper": "test_first"}}]})
    assert line.startswith("2 evidence, 1 research, 4 not calculated") and "vitamin_d test_first" in line
    assert "not summed" in line
    assert E.log_line(None).startswith("unavailable")


def test_the_b12_row_counts_the_mma_test_and_then_the_product_for_the_borderline_band(hfe_read_clear):
    """Test first = B12 test + P(200-300) x (MMA + 12 months of product) + P(<200) x 12 months of product (an upper bound)."""
    t = E.load_tables()
    econ, prods = t["econ"], t["products"]
    res = S.build_supplement_stack(snps_df=_df(**FULL), inferred_sex="male", age=45)
    [b] = [r for r in res["economics"]["test_first"] if r["marker"] == "vitamin_b12"]
    m = prods["lab_b12_oral"]["price"]["monthly_usd_median"]
    x = econ["test_first"]["vitamin_b12"]["extra_tests"][0]
    want = (econ["tests"]["82607"]["price_usd"] + x["probability"] * (econ["tests"]["83921"]["price_usd"] + 12 * m)
            + econ["test_first"]["vitamin_b12"]["prevalence"]["value"] * 12 * m)
    assert b["result"]["test_first_cost"] == pytest.approx(want, abs=0.01)


def test_the_k2_comparator_carries_the_avoided_inr_checks(hfe_read_clear):
    res = S.build_supplement_stack(snps_df=_df(**FULL), current_drugs=["warfarin"])
    if (res["intelligence"] or {}).get("status") != "ok":
        pytest.skip("stack-intelligence module not installed")
    econ = E.load_tables()["econ"]
    [k2] = [r for r in res["economics"]["decisions"] if r["decision_id"] == "benefit:supplement:k2_vka_avoidance"]
    k2_m = E.load_tables()["products"]["vitamin_d3_k2"]["price"]["monthly_usd_median"]
    inr = sum(econ["tests"][c]["price_usd"] for c in econ["k2_vka"]["inr_test_codes"])
    want = 12 * k2_m + econ["k2_vka"]["p_inr_change"]["value"] * econ["k2_vka"]["extra_inr_tests_per_event"]["default"] * inr
    assert k2["cost_comparator"] == pytest.approx(want, abs=0.01)
    assert k2["status"] == STATUS_DEFAULT          # the extra-INR count is a default: research, never evidence


def test_an_unrecognised_unit_decided_nothing_so_the_test_first_choice_stays_open():
    [row] = E.test_first_rows([_card(state="unit_not_recognised")], TABLES)
    assert row["status"] == STATUS_VERIFIED and row["result"]["cheaper"] == "test_first"


def test_a_value_if_the_event_occurs_is_never_an_evidence_tier_figure():
    """RC2: an `if_event` row has no printed event rate, so it is a research figure whatever its other inputs; a non-significant bleeding
    difference is an Estimated, not a Derived, figure."""
    import json
    prices = json.loads(E.PRICES_PATH.read_text(encoding="utf-8"))
    for rid, spec in prices["prices"].items():
        if spec["kind"] != "if_event":
            continue
        row = E.priced_interaction(rid, rid, "note", "stated drug", prices)
        assert row["tier"] == E.TIER_RESEARCH, rid
    for rid in ("omega3_doac", "omega3_heparin"):
        assert prices["prices"][rid]["label"] == "Estimated"
    assert E.priced_interaction("warfarin_sensitive_vitamin_k", "k2", "note", "pgx", prices)["tier"] == E.TIER_RESEARCH
