# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""A refusal to price must not become the model's most confident guess.

THE DEFECT, IN THREE LINES ACROSS TWO FILES.

  health_economics.py:3549   f["qaly_gain"] = 0.0      # hypothetical panel
  value_of_information.py    "qaly": float(f.get("qaly_gain") or 0.5)
  value_of_information.py    "qaly_explicit": f.get("qaly_gain") is not None

`0.0 or 0.5` is 0.5. `0.0 is not None` is True. So a row deliberately zeroed
to contribute nothing was priced at 0.5 QALYs per case AND flagged as a figure
the source supplied -- which let it override the registry's per-condition
anchor. The zeroing was the *cause* of the fabricated value.

Falsiness is not absence, and this is the test that says so.
"""
from __future__ import annotations

import pytest

from econ import value_of_information as voi
from econ.health_economics import HYPOTHETICAL_SOURCES

_BASE = {"finding": "X variant", "category": "Cardiovascular", "source": "PRS",
         "gene": "LDLR", "outcome_value": 50_000, "cost": 100, "prevalence": 0.1}


def _collect(row):
    return voi._collect({"findings_with_economics": [row]}, None, None,
                        unvalued=[])


def test_a_deliberate_zero_survives_as_zero():
    got = _collect(dict(_BASE, qaly_gain=0.0))
    assert got, "the row should still be collected, just not invented"
    assert got[0]["qaly"] == 0.0
    assert got[0]["qaly_explicit"] is True


def test_an_absent_qaly_still_gets_the_fallback_but_is_not_called_explicit():
    # The fallback must survive -- removing it would leave unpriced rows at
    # zero, which is the opposite error. What must not survive is the
    # fallback being passed off as a supplied figure, because `qaly_explicit`
    # is what lets a value override the registry's per-condition anchor.
    got = _collect(dict(_BASE))
    assert got[0]["qaly"] == 0.5
    assert got[0]["qaly_explicit"] is False


def test_a_supplied_value_is_unchanged():
    got = _collect(dict(_BASE, qaly_gain=1.5))
    assert got[0]["qaly"] == 1.5
    assert got[0]["qaly_explicit"] is True


@pytest.mark.parametrize("category", HYPOTHETICAL_SOURCES)
def test_a_hypothetical_panel_is_refused_not_priced_at_zero(category):
    """Defense in depth, and the more correct statement of intent.

    These panels are unpriced, not worth zero. The refusal was expressed as
    `registry_basis`, a field `_collect` did not read, so the only thing
    carrying the intent downstream was the zero -- exactly what `or 0.5` ate.
    """
    unvalued: list[dict] = []
    got = voi._collect(
        {"findings_with_economics": [
            dict(_BASE, category=category, source=category,
                 qaly_gain=0.0, registry_basis="hypothetical")]},
        None, None, unvalued=unvalued)
    assert got == [], "a hypothetical panel must not be priced at all"
    assert len(unvalued) == 1
    assert unvalued[0]["intentional"] is True
    assert "hypothetical" in unvalued[0]["reason"]


def test_the_refusal_does_not_swallow_ordinary_rows():
    # The failure mode of the fix: a filter broad enough to drop real findings.
    assert _collect(dict(_BASE, qaly_gain=1.5)), "ordinary rows must survive"
    assert _collect(dict(_BASE, registry_basis="curated", qaly_gain=1.5))


def test_a_signal_only_row_is_not_repriced_at_the_fallback():
    """The branch that actually bit, found by rerunning three whole genomes.

    `health_economics.py` marks a row signal-only, sets `qaly_gain = 0.0`, and
    preserves the curated figure in `curated_qaly_gain`. The zero is the
    engine saying "this finding is informative but carries no economic value".
    `0.0 or 0.5` then priced it at half a QALY per case.

    Measured consequence before the fix: the LRRK2 / Parkinson's row booked
    0.0029 QALY and about $294 of net monetary benefit on HG002, HG003 and
    HG004 alike -- identical on all three, because "signal-only" is a panel
    judgment and not a property of anyone's genome. A constant appearing in
    every patient is the signature worth remembering here.
    """
    row = dict(_BASE, registry_basis="signal-only", qaly_gain=0.0,
               curated_qaly_gain=2.0, outcome_value=0)
    got = _collect(row)
    assert got, "a signal-only row is still reported, just not valued"
    assert got[0]["qaly"] == 0.0, "the fallback must not refill a deliberate zero"
    # The curated figure stays visible for the report without being priced.
    assert row["curated_qaly_gain"] == 2.0


def test_the_curated_value_is_not_silently_resurrected():
    # The opposite over-correction: reading curated_qaly_gain back into the
    # valuation would undo the signal-only designation by the back door.
    got = _collect(dict(_BASE, registry_basis="signal-only", qaly_gain=0.0,
                        curated_qaly_gain=2.0))
    assert got[0]["qaly"] != 2.0
