# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The gene is the parameter, not the syndrome."""

from econ.lynch_surveillance import (ASPIRIN, INTERVAL_INTENSITY_EFFECT,
                                     OPTIMAL, RISKS, SURVEILLANCE_VS_NONE,
                                     UNRESOLVED, audit, risk_spread,
                                     uniform_protocol_overspend)


def test_colorectal_risk_varies_fivefold_across_the_four_genes():
    lo, hi = risk_spread()
    assert audit()["risk_fold_difference"] > 5.0
    assert RISKS["PMS2"].colorectal_male < 0.15
    assert RISKS["MLH1"].colorectal_male > 0.55


def test_the_lowest_penetrance_interval_cannot_exclude_baseline():
    """Its published interval runs from below-average to
    high-penetrance, so the data support neither extreme confidently."""
    assert audit()["genes_whose_interval_spans_baseline"] == ["PMS2"]
    assert RISKS["PMS2"].interval_spans_population_baseline
    assert not RISKS["MLH1"].interval_spans_population_baseline


def test_a_uniform_protocol_overspends_by_tens_of_thousands():
    """The concrete price of treating the syndrome as one condition."""
    assert uniform_protocol_overspend("PMS2") > 29_000
    assert uniform_protocol_overspend("MSH6") > 26_000
    assert uniform_protocol_overspend("MLH1") == 0.0


def test_the_optimal_protocols_diverge_by_gene():
    """Annual from 25 at the top, triennial from 40 at the bottom."""
    assert (OPTIMAL["MLH1"].start_age, OPTIMAL["MLH1"].interval_years) \
        == (25, 1)
    assert (OPTIMAL["PMS2"].start_age, OPTIMAL["PMS2"].interval_years) \
        == (40, 3)


def test_interval_intensity_has_no_demonstrated_effect():
    """Surveying at all has a large observational effect; surveying more
    often does not. So the marginal colonoscopy is near pure cost, and a
    model crediting shorter intervals credits something unevidenced."""
    assert audit()["interval_intensity_has_effect"] is False
    assert SURVEILLANCE_VS_NONE["crc_reduction"] == 0.62
    assert "no significant reduction" in INTERVAL_INTENSITY_EFFECT["finding"]


def test_the_surveillance_evidence_carries_its_design_caveat():
    assert "Not randomized" in SURVEILLANCE_VS_NONE["caveat"]
    # Aspirin, by contrast, is randomized and its interval is reported.
    assert ASPIRIN["ci"] == (0.43, 0.97)
    assert ASPIRIN["hazard_ratio"] == 0.65


def test_the_comparator_is_not_resolved():
    """The published analysis compares against no intervention; an
    identified carrier would otherwise receive average-risk screening."""
    assert audit()["comparator_resolved"] is False
    assert "NO intervention" in UNRESOLVED["comparator"]


def test_the_reported_qaly_totals_are_flagged_as_arithmetically_odd():
    """A 3%-discounted 50-year stream caps near 25.7, and the reported
    totals exceed 29. Rather than reconcile it, the totals are not used."""
    assert "cannot be" in UNRESOLVED["discounting_arithmetic"]
    assert all(o.total_qalys_per_carrier > 29 for o in OPTIMAL.values())


def test_age_conditional_risk_is_absent_and_said_to_be():
    """Applying a from-25 cumulative figure to a carrier unaffected at
    45 overstates their remaining risk."""
    assert "not published" in UNRESOLVED["age_conditional_risk"]
