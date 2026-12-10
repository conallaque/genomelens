# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The registry's `engine_wiring` says exactly what the engine prices (it said `wired: false` for all 110 while 57 were priced).

Regenerate with `python3 -m tools.sync_pediatric_wiring` after changing which conditions the engine prices.
"""
from __future__ import annotations

import json

from tools import sync_pediatric_wiring as S


def test_the_registry_wiring_flag_matches_the_engine():
    doc = json.loads(S.REGISTRY.read_text(encoding="utf-8"))
    rows = S.engine_rows()
    assert rows, "the engine priced no pediatric condition (non-vacuity)"
    for c in doc["conditions"]:
        assert c["engine_wiring"] == S.wiring_for(c, rows), (c["id"], "run python3 -m tools.sync_pediatric_wiring")


def test_every_priced_condition_is_modelled_and_nothing_held_is_priced():
    doc = json.loads(S.REGISTRY.read_text(encoding="utf-8"))
    rows = S.engine_rows()
    for c in doc["conditions"]:
        status = c["calculation"]["status"]
        assert (c["id"] in rows) == (status in ("modeled", "validated")), (c["id"], status)
