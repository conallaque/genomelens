# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""RC2c (2026-12-02): a predicted-damaging variant and a UGT1A1 tag row each carry a labeled figure, range or reason of their own."""
from __future__ import annotations

from core import provenance_labels as pl
from econ.totals import unanchored_variants as uv
from econ.totals.projected_value import _excluded_shown

WTP = 118_891.36


def _one(name: str) -> dict:
    out = uv.shown_for({"finding": name}, WTP)
    assert len(out) == 1
    return out[0]


def test_dominant_gene_range_weighted_by_the_published_precision():
    e = _one("predicted-pathogenic MYH7 (14:23)")
    top = uv.burden(uv._load(uv.DEFAULTS_PATH), WTP, "dominant")
    assert e["label"] == pl.CALCULATED_FROM_PUBLISHED
    assert e["value_usd"] == round(uv.ALPHAMISSENSE_PRECISION * top, 2)
    assert "37733863" in e["basis"] and "research tier" in e["flag"]


def test_recessive_only_gene_is_never_priced_as_affected():
    table = uv._load(uv.INHERITANCE_PATH)
    recessive = next(g for g, rels in table["genes"].items()
                     if {r["moi"] for r in rels if r["classification"] in uv.ESTABLISHED} == {"AR"})
    e = _one(f"predicted-pathogenic {recessive} (1:2)")
    assert "zero" in e["text"]
    assert e["value_usd"] is not None and e["value_usd"] < uv.burden(uv._load(uv.DEFAULTS_PATH), WTP, "recessive_two_copies")


def test_research_tier_gene_gets_no_figure_and_the_reason():
    e = _one("predicted-pathogenic POT1 (7:124)")
    assert e["value_usd"] is None and "No figure" in e["text"]


def test_further_row_is_a_per_variant_reference_not_a_sum():
    e = _one("39 further predicted-damaging variant(s), not listed individually")
    assert e["value_usd"] is None and "39 variants" in e["text"] and "per variant" in e["text"]


def test_variant_without_a_gene_gets_the_reason():
    assert "No figure" in _one("predicted-pathogenic variant at 3:9")["text"]


def test_no_printed_zero_dollar_figure():
    for name in ("predicted-pathogenic FAM43A (3:1)", "predicted-pathogenic BRCA2 (13:1)"):
        assert "$0 " not in _one(name)["text"] + " "


def test_projected_row_takes_the_exclusion_rows_own_item():
    item = {"label": "Estimated", "text": "t", "basis": "b", "value_usd": 0.0}
    mt = {"excluded": [{"label": "UGT1A1 Indeterminate -- x", "shown_values": [item]}, {"label": "other"}]}
    assert _excluded_shown({"finding": "UGT1A1 Indeterminate -- X"}, mt) == [item]
    assert _excluded_shown({"finding": "nothing"}, mt) == []
