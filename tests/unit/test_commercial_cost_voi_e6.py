# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""External review, 2026-11-24 (Lane E, P2): the value-of-information section no longer prints the retail prices.

Its "Market price" box repeated the comparison the commercial-cost section now holds alone, so a price sat among the values. The section keeps
one plain-text pointer. Synthetic payloads only."""
from __future__ import annotations

import re

from report.pages.economics.voi import build_voi_html

ITEMS = [{"name": "Pharmacogenomics panel", "price": 250}, {"name": "Carrier screening", "price": 350},
         {"name": "Hereditary-cancer / ACMG panel", "price": 250}, {"name": "Polygenic + ancestry", "price": 350},
         {"name": "Nutrigenomics", "price": 200}, {"name": "Genetic counseling", "price": 200}]
PRICE = {"a_la_carte_total": 1600, "consolidated": 599.0, "items": ITEMS, "note": "MARKET PRICE"}


def _text(html: str) -> str:
    return re.sub(r"\s+", " ", re.sub(r"<[^>]+>", " ", html)).strip()


def test_the_value_of_information_section_points_to_the_commercial_cost_instead_of_printing_the_prices():
    text = _text(build_voi_html({"available": True, "price": PRICE}))
    assert "$1,600" not in text and "à-la-carte" not in text and "Market price (what these tests cost to buy)" not in text
    assert "A market price is not a value" in text and "commercial cost section" in text


