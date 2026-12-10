# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""STRUCTURAL_LIFE_YEARS_NOT_GENOME_ATTRIBUTABLE (audit close-out 2026-10-21).

The pooled ΔLY on the canonical surface comes from the legacy Markov arm,
which takes age and willingness to pay and never a finding, so the same figure
appears for every genome. Without a pool it is already withheld (2026-09-27).
With a pool it is shown, unbookable, UNRESOLVED (an existing test pins that),
but its reason named only the unregistered mortality constants, never that the
number is not attributable to this genome. It now says so. The figure is not
changed or withheld. Synthetic inputs only.
"""
from __future__ import annotations

import pytest

from econ.qualified_surface import from_pooled_economics

POOL = {"pooled_economics": {"available": True, "cea": {
    "inmb": -1.0, "incremental_qaly": 0.1, "incremental_cost": 1.0}},
    "markov": {"incremental_life_years": 0.3218,
               "life_years_evidence_qualified": False}}


def _ly(voi):
    return next(x for x in from_pooled_economics(voi) if x.quantity == "ΔLY")


def test_the_pooled_reason_says_the_figure_is_not_genome_attributable():
    ly = _ly(POOL)
    assert ly.value == pytest.approx(0.3218)            # shown, as pinned elsewhere
    assert ly.bookable is False
    assert ly.qualification.status.value == "unresolved"
    assert "NOT GENOME-ATTRIBUTABLE" in ly.reason
    assert "age and willingness to pay, never a finding" in ly.reason
    assert "life_years_evidence_qualified=false" in ly.reason   # the earlier clause stays
    # and it reaches every dimension reason the rendered row prints
    assert all("NOT GENOME-ATTRIBUTABLE" in r for r in ly.reasons)


def test_without_a_pool_it_is_still_withheld_with_its_own_reason():
    ly = _ly({"pooled_economics": {"available": False,
                                   "unavailable_reason": "no finding enters the pool"},
              "markov": POOL["markov"]})
    assert ly.value is None
    assert "takes no finding input" in ly.reason
    assert "NOT GENOME-ATTRIBUTABLE" not in ly.reason     # the other branch says it its own way


def test_the_claim_is_true_two_different_pools_give_the_same_life_years():
    """What the label says, measured: the Markov life-year difference is a
    property of age and threshold. Two pools of different genes, one person."""
    from tools.econ_reference_scenario import build
    a = build(pooled_gene="BRCA1")["voi_result"]
    b = build(pooled_gene="BRCA2")["voi_result"]
    assert a["pooled_economics"]["available"] and b["pooled_economics"]["available"]
    assert a["pooled_economics"]["cea"]["inmb"] != b["pooled_economics"]["cea"]["inmb"]
    assert a["markov"]["incremental_life_years"] == b["markov"]["incremental_life_years"]
    assert "NOT GENOME-ATTRIBUTABLE" in a["markov"]["incremental_life_years_caveat"]
