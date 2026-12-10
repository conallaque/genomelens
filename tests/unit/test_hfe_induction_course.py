# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Variance is a parameter, not a reason to refuse."""

import math

from econ.hfe_induction_course import (BIOCHEMICAL_PENETRANCE,
                                       CLINICAL_PENETRANCE,
                                       COHORT_FERRITIN_ENDPOINT,
                                       GUIDELINE_FERRITIN_TARGET,
                                       IRREVERSIBLE_MANIFESTATIONS, STRATA,
                                       UNMODELLED, audit, conflation_factor,
                                       expected_units,
                                       guideline_adjusted_units)


def test_the_course_is_modellable_after_all():
    """The refusal confused variance with unmodellability. Seven strata
    publish a mean, a standard deviation and a range in 196 confirmed
    homozygotes, which is exactly what a distribution needs."""
    a = audit()
    assert a["is_modellable"] and a["strata"] == 7
    assert all(s.sd > 0 for s in STRATA.values())


def test_a_normal_fit_would_produce_negative_phlebotomies():
    """THE CONCRETE REASON THE DISTRIBUTION MATTERS. The worst stratum
    is 39.1 plus or minus 22.2, so a normal fit reaches below zero two
    standard deviations down. The source says the counts are not
    normally distributed and analyses them on the log scale."""
    s = STRATA["male_high_ferritin_low_hb"]
    assert s.mean - 2 * s.sd < 0
    assert s.is_right_skewed
    assert audit()["distribution"].startswith("log-normal")
    mu, sigma = s.lognormal_parameters()
    # Log-normal is supported on the positives only, by construction.
    assert math.exp(mu - 3 * sigma) > 0


def test_the_lognormal_reproduces_the_published_mean():
    """Method of moments must round-trip, or the fit is wrong."""
    for s in STRATA.values():
        mu, sigma = s.lognormal_parameters()
        assert math.isclose(math.exp(mu + sigma ** 2 / 2), s.mean,
                            rel_tol=1e-9)


def test_the_median_is_derived_and_below_the_mean():
    """Right skew puts the median below the mean. The source publishes
    no median, so this is labeled derived."""
    s = STRATA["male_high_ferritin_low_hb"]
    assert s.median() < s.mean
    assert "median_and_iqr" in UNMODELLED


def test_the_published_counts_are_an_upper_bound():
    """The cohort de-ironed below 50 while the guideline stops between
    50 and 100, so guideline-conformant courses are shorter."""
    assert COHORT_FERRITIN_ENDPOINT < GUIDELINE_FERRITIN_TARGET[1]
    for key in STRATA:
        assert guideline_adjusted_units(key) < expected_units(key)
    assert audit()["counts_are_an_upper_bound"]


def test_conflating_the_penetrance_estimands_is_the_real_hazard():
    """Biochemical penetrance overstates treatable disease about
    threefold in men and roughly fortyfold in women. That dwarfs any
    precision gained on the phlebotomy count."""
    assert conflation_factor("male") < 3.0
    assert conflation_factor("female") > 40.0
    assert BIOCHEMICAL_PENETRANCE.female == 0.50
    assert CLINICAL_PENETRANCE.female == 0.012
    assert "NOT a treatable clinical event" in BIOCHEMICAL_PENETRANCE.means


def test_irreversible_manifestations_are_named():
    """Phlebotomy does not reverse these, so their decrement persists
    and must not be credited back on treatment."""
    assert set(IRREVERSIBLE_MANIFESTATIONS) >= {"cirrhosis", "diabetes"}


def test_the_comparator_is_the_gap_not_the_intervention():
    """The unparameterisable arm is usual care, not the treatment."""
    assert "THE REAL GAP" in UNMODELLED["incidental_ferritin_testing_rate"]
