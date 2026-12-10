# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The market price of each test or analysis this program produces, bought separately (US, 2026; ledger E-927).

Layer: econ (reads `data/market_prices_2026.json`, one registry file). A price is not a value: nothing here enters any total, headline or value of the program; the commercial-cost section prints these beside the one-genome price and says so.

The file holds, per category, the typical (median) price, the low and high prices found, the number of offerings, the price year, a short note and the flags that mark a weak figure (an estimate, an assistance price, a 2023 price, a serology kit, review-site sources, a single source). It names no seller: the per-offering source list, with its links, lives in
`build-notes/market-prices-2026-12-06.md` only. This module computes the three totals from the categories, so no total is typed anywhere: the sum of typical prices, the same with overlapping categories removed (each removal carries its reason), and the range sums.
"""
from __future__ import annotations

import json
from functools import cache
from pathlib import Path
from typing import Any

PATH = Path(__file__).resolve().parents[1] / "data" / "market_prices_2026.json"


@cache
def _doc() -> dict[str, Any]:
    return json.loads(PATH.read_text(encoding="utf-8"))


def categories() -> list[dict[str, Any]]:
    """Every category, in the file's order: {id, name, typical, low, high, offerings, price_year, note, flags}."""
    return [dict(c) for c in _doc()["categories"]]


def flag_texts() -> dict[str, str]:
    return dict(_doc()["flags"])


def totals() -> dict[str, Any]:
    """The totals, computed from the categories: `typical_sum`; `overlap_removed` ({sum, removed: [{category, name, typical, reason}]}); `range_low`, `range_high` (all categories) and `conservative_low`, `conservative_high`, `conservative_typical` (overlaps removed);
    `alternative_typical`, the overlap-removed sum with the categories of `alternative_reading` put back."""
    doc = _doc()
    cats = {c["id"]: c for c in doc["categories"]}
    removed = [{"category": r["category"], "name": cats[r["category"]]["name"], "typical": cats[r["category"]]["typical"], "reason": r["reason"]} for r in doc["overlap_removed"]]
    gone = {r["category"] for r in removed}
    keep = [c for i, c in cats.items() if i not in gone]
    typical = sum(c["typical"] for c in cats.values())
    back = sum(cats[i]["typical"] for i in doc["alternative_reading"]["add_back"])
    return {"typical_sum": typical, "overlap_removed": {"sum": sum(r["typical"] for r in removed), "removed": removed},
            "conservative_typical": sum(c["typical"] for c in keep), "conservative_low": sum(c["low"] for c in keep), "conservative_high": sum(c["high"] for c in keep),
            "range_low": sum(c["low"] for c in cats.values()), "range_high": sum(c["high"] for c in cats.values()),
            "alternative_typical": sum(c["typical"] for c in keep) + back, "overlap_rule": doc["overlap_rule"], "alternative_note": doc["alternative_reading"]["note"],
            "researched": doc["researched"], "method": doc["method"]}
