# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""External review, 2026-11-24 (Lane E, P2): the payload carries the six panels of the retail comparison, and the parity gate allows their prices.

The commercial-cost section lists the six panels the retail total adds up. The payload holds every figure an artifact displays, so
`testing_decision.market_price_items` carries them; the parity gate allows each panel price, and the difference between the two market prices, as
a price stated as a price. Synthetic payloads only."""
from __future__ import annotations

ITEMS = [{"name": "Pharmacogenomics panel", "price": 250}, {"name": "Carrier screening", "price": 350},
         {"name": "Hereditary-cancer / ACMG panel", "price": 250}, {"name": "Polygenic + ancestry", "price": 350},
         {"name": "Nutrigenomics", "price": 200}, {"name": "Genetic counseling", "price": 200}]
PRICE = {"a_la_carte_total": 1600, "consolidated": 599.0, "items": ITEMS, "note": "MARKET PRICE"}


def test_the_payload_carries_the_six_panels_the_section_lists():
    """The payload holds every figure an artifact displays: the section lists the panels, so `testing_decision` carries them."""
    from report.payload import _testing_decision
    td = _testing_decision({}, {"price": PRICE}, {})
    assert td.market_price_a_la_carte == 1600 and td.market_price_consolidated == 599.0
    assert td.market_price_items == [{"name": i["name"], "price": float(i["price"])} for i in ITEMS]
    assert _testing_decision({}, {}, {}).market_price_items == []


def test_the_parity_gate_allows_the_panel_prices_and_their_difference_as_prices():
    from tools.audit.econ_parity import price_allowlist
    allow = price_allowlist({"voi_result": {"price": PRICE, "test_cost": 100.0}})
    for price in (250, 350, 200, 1600, 599, 1001):
        assert float(price) in allow, price
    assert "retail comparison" in allow[1001.0] and "panel" in allow[250.0]


def test_the_payload_carries_the_test_the_analysis_charges():
    from report.payload import _testing_decision
    assert _testing_decision({}, {"price": PRICE, "test_cost": 100.0}, {}).charged_test_cost == 100.0
    assert _testing_decision({}, {"price": PRICE}, {}).charged_test_cost is None


def test_a_run_directory_allows_the_charged_test_even_when_the_strategies_are_empty():
    """The real payloads' strategy costs are 0.0 (no frontier): the commercial-cost section's $100 or $599 must still be an allowed price."""
    from tools.audit.econ_parity import run_dir_prices
    empty = {"chip_cost": 0.0, "wgs_cost": 0.0, "incremental_chip_to_wgs_cost": 499.0}
    assert 100.0 in run_dir_prices({"testing_decision": {**empty, "charged_test_cost": 100.0}})
    assert 599.0 in run_dir_prices({"testing_decision": empty, "reference_case": {"test_cost": 599.0}})
    assert 499.0 in run_dir_prices({"testing_decision": empty}) and 100.0 not in run_dir_prices({"testing_decision": empty})
