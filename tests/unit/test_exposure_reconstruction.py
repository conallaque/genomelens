# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Lifetime exposure is bracketed from annual evidence, never guessed."""

import pytest

from econ.exposure_reconstruction import (EXPOSURE_WINDOW_YEARS,
                                          NOT_RECONSTRUCTED, RECONSTRUCTED,
                                          audit, bracket)


def test_no_bracket_pins_a_point_estimate():
    """THE FINDING IS THE WIDTH. Prevalence and initiation are not
    resolved in the literature for these drugs, so the reconstruction
    brackets them rather than choosing, and the bracket runs roughly
    thirtyfold. That cannot determine a point value."""
    a = audit()
    assert a["any_bracket_pins_a_point"] is False
    assert min(a["widths_fold"].values()) > 7.0
    assert max(a["widths_fold"].values()) > 30.0


def test_the_bounds_are_the_right_way_round_and_ordered():
    for k, v in RECONSTRUCTED.items():
        lo, hi = bracket(k)
        assert 0 < lo < hi < 1.0, k
        assert lo == v.annual_value
        assert hi == pytest.approx(
            1 - (1 - v.annual_value) ** EXPOSURE_WINDOW_YEARS)


def test_every_registered_default_falls_inside_its_bracket():
    """This does NOT validate the defaults -- a bracket that wide holds
    almost any plausible value. It rules out the specific failure of a
    default sitting outside the range its own evidence permits."""
    assert audit()["all_defaults_within_bracket"]
    for v in RECONSTRUCTED.values():
        assert v.default_within_bracket, v.pathway


def test_an_ex_ante_value_is_still_not_formable():
    """Weighting a conditional value by a probability known to within
    thirtyfold produces fictional precision."""
    a = audit()
    assert a["ex_ante_formable"] is False
    assert "inventing precision" in a["why"]


def test_the_thirty_day_source_is_labelled_as_such():
    """A past-30-day figure is not annual, and the bracket built on it
    is conservative at the lower end because of that."""
    v = RECONSTRUCTED["codeine_antidepressant_metabolism"]
    assert "PAST-30-DAY" in v.annual_measure
    assert "NOT annual" in v.annual_source


def test_a_displayed_zero_is_not_a_measured_zero():
    """Three drugs return a displayed 0 alongside "no data
    available". Reading that as zero exposure would turn an
    unmeasured quantity into a measured absence."""
    from econ.exposure_reconstruction import NOT_RECONSTRUCTED
    assert "displayed zero" in NOT_RECONSTRUCTED["abacavir"]
    assert "cannot estimate" in NOT_RECONSTRUCTED[
        "thiopurines_azathioprine_6_mercaptopurine"]
    assert not any(v.annual_value == 0.0
                   for v in RECONSTRUCTED.values())


def test_three_pathways_have_no_annual_evidence_and_say_so():
    a = audit()
    assert a["reconstructed"] == 5 and a["not_reconstructed"] == 3
    assert set(RECONSTRUCTED) & set(NOT_RECONSTRUCTED) == set()
    assert "NOT_FOUND" in NOT_RECONSTRUCTED["abacavir"]


def test_the_window_is_stated_not_buried():
    """The upper bound scales with it, so it is a visible input."""
    assert EXPOSURE_WINDOW_YEARS == 40 == audit()["window_years"]


def test_each_unreconstructed_pathway_carries_a_printed_indication_figure_with_its_source():
    from econ.research.exposure_reconstruction import EXPOSURE_CEILINGS, NOT_RECONSTRUCTED
    assert set(EXPOSURE_CEILINGS) == set(NOT_RECONSTRUCTED)
    for c in EXPOSURE_CEILINGS.values():
        assert 0 < c.low <= c.high < 0.1 and c.source and c.year and "unsourced" in c.note
    assert round(1 / 253, 5) == round(EXPOSURE_CEILINGS["abacavir"].low, 5) and "28325538" in EXPOSURE_CEILINGS["abacavir"].source
    assert EXPOSURE_CEILINGS["irinotecan_dosing"].high == 0.039
