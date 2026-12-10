# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""`$0` must mean a model established zero. Missing must render as nothing.

The defect these pin: a heterozygous carrier rendered as
`$0 | one-time | $0 | 0 | — | — | UNRESOLVED`, which asserts that the
intervention costs nothing, is worth nothing, and that the engine failed. The
engine had in fact concluded something quite different and more useful --
that a carrier has no personal-health pathway to price at all -- and that
conclusion was computed, carried on the record, and discarded at render time.
"""

import pytest

from econ.health_economics import (calculate_npv, calculate_payback_months,
                                   calculate_roi)
from report.renderers import _econ_disposition_cell


# ── unknown must not become zero ─────────────────────────────────────────

@pytest.mark.parametrize("cost,value", [(None, None), (250.0, None),
                                        (None, 1000.0)])
def test_financials_decline_when_either_side_is_unknown(cost, value):
    """A net present value built from an absent cost is a confident claim
    about cash flows nobody established."""
    assert calculate_npv(cost, value) is None
    assert calculate_roi(cost, value) is None
    assert calculate_payback_months(cost, value) is None


def test_financials_still_compute_on_real_inputs():
    """Anti-vacuity: declining on None must not disable the arithmetic."""
    assert calculate_npv(250.0, 1000.0) == pytest.approx(706.63, abs=0.01)
    # on the personal sheet's 10-year convention (review Q10): 1000 / 1.03^5 - 250
    assert calculate_npv(250.0, 1000.0, horizon=10) == pytest.approx(612.61, abs=0.01)
    assert calculate_roi(250.0, 1000.0) is not None


def test_a_true_zero_is_still_expressible():
    """Zero must remain sayable, or the fix has destroyed a real answer."""
    assert calculate_npv(0.0, 0.0) is not None


# ── the disposition reaches the reader ───────────────────────────────────

def test_the_computed_disposition_is_rendered():
    cell = _econ_disposition_cell({
        "econ_status": "ECON_NOT_ACTIONABLE",
        "econ_exclusion_reason": "a heterozygous carrier is not the patient"})
    assert "not actionable" in cell
    assert "heterozygous carrier is not the patient" in cell


def test_a_priced_row_is_marked_as_priced():
    assert "priced" in _econ_disposition_cell({"econ_status": "ECON_MODELED"})


def test_no_disposition_renders_nothing_rather_than_a_guess():
    assert _econ_disposition_cell({}) == ""


def test_the_raw_enum_name_does_not_leak_to_the_reader():
    cell = _econ_disposition_cell({"econ_status": "ECON_NO_ACTIONABLE_PATHWAY"})
    assert "ECON_" not in cell
    assert "no actionable pathway" in cell


# ── the record carries what the renderer needs ───────────────────────────

def test_an_ineligible_record_carries_no_price_and_no_cadence():
    """`cost_basis` is a claim about a price. An unpriced row previously still
    announced "one-time", describing the timing of a cost never established."""
    import inspect
    from econ import health_economics as he
    src = inspect.getsource(he)
    assert 'cost=cost if eligible else None' in src, \
        "an ineligible row must carry no cost, not a cost of zero"
    assert '"cost_basis": ("" if cost is None' in src, \
        "an unpriced row must not assert a cost cadence"


def test_the_renderer_consults_the_disposition():
    """Anti-regression for the root cause: the disposition existed on every
    record and the renderer referenced it zero times."""
    from report import renderers
    src = renderers.source_text()
    assert "econ_status" in src, "the renderer must read the computed disposition"
