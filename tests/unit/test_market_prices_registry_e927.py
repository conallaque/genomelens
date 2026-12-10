# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""E-927: the market-price comparison is sourced 2026 prices per category (`data/market_prices_2026.json`, `econ/market_prices.py`), with no seller named in any program file and nothing in it entering a value."""
from __future__ import annotations

import json
import re
from pathlib import Path

import pytest

from econ import market_prices as M
from econ.voi.value_of_information import _price_panel
from report.pages.commercial_cost import build_commercial_cost_html

ROOT = Path(__file__).resolve().parents[2]
#: the per-offering source list (sellers, products, links) is kept in the program's build notes only; this file names no seller, so it reads the names from that list when the notes are beside the checkout
SOURCES = ROOT.parent / "build-notes" / "market-prices-2026-12-06.md"


def _page() -> str:
    return build_commercial_cost_html({"available": True, "input_type": "chip", "test_cost": 100.0, "price": _price_panel(), "modeled_total": {}})


def test_the_registry_holds_twenty_six_categories_each_with_its_figures():
    cats = M.categories()
    assert [c["id"] for c in cats] == list(range(1, 27))
    for c in cats:
        assert c["low"] <= c["typical"] <= c["high"] and c["offerings"] >= 1 and c["price_year"] and c["note"] and c["name"]


def test_the_totals_are_computed_from_the_categories_and_match_the_research():
    t = M.totals()
    assert t["typical_sum"] == 9437 and t["range_low"] == 6985 and t["range_high"] == 18650
    assert t["conservative_typical"] == 7075 and t["conservative_low"] == 5161 and t["conservative_high"] == 14908
    assert t["overlap_removed"]["sum"] == 2362 and t["typical_sum"] - t["overlap_removed"]["sum"] == t["conservative_typical"]
    assert [r["category"] for r in t["overlap_removed"]["removed"]] == [2, 3, 6, 16, 17, 18, 7, 8, 25] and all(r["reason"] for r in t["overlap_removed"]["removed"])
    assert t["alternative_typical"] == 7075 + 1624


def test_the_weak_figures_are_flagged_as_the_research_flags_them():
    by = {c["id"]: set(c["flags"]) for c in M.categories()}
    assert "estimate" in by[4] and "assistance_price" in by[8] and "price_2023" in by[21] and "price_2023" in by[24] and "serology_kit" in by[22]
    assert "review_site" in by[10] and "single_source" in by[10]
    assert all(f in M.flag_texts() for flags in by.values() for f in flags)


def test_the_registry_the_module_and_the_page_hold_no_link_and_no_seller():
    blobs = [(ROOT / "data" / "market_prices_2026.json").read_text(), (ROOT / "econ" / "market_prices.py").read_text(), (ROOT / "report" / "pages" / "commercial_cost.py").read_text(), _page(), json.dumps(_price_panel())]
    for blob in blobs:
        assert not re.search(r"https?://|www\.|\.com\b|\.org\b", blob)
    if not SOURCES.is_file():
        pytest.skip("the build notes are not beside this checkout")
    cells = [row.split("|")[2] for row in SOURCES.read_text().splitlines() if row.startswith("| ") and row.count("|") >= 6 and row.split("|")[1].strip().isdigit()]
    vendors = {re.sub(r"\s*\(.*\)", "", v).strip() for cell in cells for v in cell.split("/")} - {""}
    assert vendors
    for blob in blobs:
        for name in vendors:
            assert not re.search(re.escape(name), blob, re.I), name


def test_the_payload_carries_the_registry_so_the_page_can_be_audited():
    from report.payload import _testing_decision
    td = _testing_decision({}, {"price": _price_panel()}, {})
    assert td.market_price_a_la_carte == 9437 and len(td.market_price_items) == 26 and td.market_price_items[0]["low"] == 499
    assert td.market_price_totals["conservative_typical"] == 7075 and td.market_price_totals["range_high"] == 18650


def test_every_figure_of_the_page_is_an_allowed_price_and_none_is_a_value():
    from tools.audit.econ_parity import price_allowlist
    voi = {"price": _price_panel(), "test_cost": 100.0}
    allow = price_allowlist({"voi_result": voi})
    for i in voi["price"]["items"]:
        for k in ("price", "low", "high"):
            assert float(round(i[k])) in allow, (i["name"], k)
    for k in ("typical_sum", "conservative_typical", "conservative_low", "conservative_high", "range_low", "range_high", "alternative_typical", "overlap_removed_sum"):
        assert float(round(voi["price"]["totals"][k])) in allow, k
    text = re.sub(r"<[^>]+>", " ", _page())
    assert "A price is not a value" in text and "nothing in it is added to any value" in text
