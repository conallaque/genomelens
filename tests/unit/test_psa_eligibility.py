# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Uncertainty is propagated where published and invented nowhere."""

import math

import pytest

from econ.psa_eligibility import (ELIGIBILITY, Family, audit,
                                  fit_beta_from_mean_se,
                                  fit_gamma_from_mean_se,
                                  fit_lognormal_from_ratio,
                                  fit_normal_from_ci,
                                  interval_crosses_no_effect, se_from_ci)


def test_the_monetised_pathways_are_the_ones_that_cannot_be_analysed():
    """THE UNCOMFORTABLE RESULT. Probabilistic analysis can run exactly
    where there is nothing to report, and cannot run where there is."""
    a = audit()
    assert set(a["monetised_but_not_analysable"]) == {"abacavir",
                                                      "clopidogrel"}
    assert set(a["analysable"]) == set(a["analysable_but_already_null"])
    assert a["psa_would_add_information"] is False
    assert "invented standard error" in a["why"]


def test_a_ratio_sigma_comes_from_the_log_interval():
    """THE CLASSIC ERROR THIS GUARDS. A ratio's interval is asymmetric
    on the natural scale and symmetric on the log scale. Taking the
    arithmetic width understates the spread substantially."""
    f = fit_lognormal_from_ratio(0.66, 0.43, 1.02)
    assert f.family is Family.LOGNORMAL
    naive = se_from_ci(0.43, 1.02)
    assert f.parameters["sigma"] > naive * 1.4
    # And the fit must recover the point estimate.
    assert math.exp(f.parameters["mu"]) == pytest.approx(0.66)


def test_an_interval_crossing_one_is_flagged():
    assert interval_crosses_no_effect(0.43, 1.02)
    assert not interval_crosses_no_effect(0.56, 0.95)
    assert ELIGIBILITY["clopidogrel"].effect_crosses_no_effect
    assert not ELIGIBILITY["warfarin_dosing"].effect_crosses_no_effect


def test_a_beta_refuses_an_impossible_variance():
    """A standard error too large for a bounded proportion means the
    quantity is not one. Clamping silently would hide that."""
    ok = fit_beta_from_mean_se(0.30, 0.05)
    assert ok.parameters["alpha"] > 0 and ok.parameters["beta"] > 0
    with pytest.raises(ValueError, match="not a bounded proportion"):
        fit_beta_from_mean_se(0.30, 0.50)
    with pytest.raises(ValueError):
        fit_beta_from_mean_se(1.4, 0.1)


def test_the_moment_fits_round_trip():
    """A fit that does not reproduce its own inputs is wrong."""
    b = fit_beta_from_mean_se(0.25, 0.04)
    a_, b_ = b.parameters["alpha"], b.parameters["beta"]
    assert a_ / (a_ + b_) == pytest.approx(0.25)
    g = fit_gamma_from_mean_se(1200.0, 300.0)
    assert g.parameters["shape"] * g.parameters["scale"] == \
        pytest.approx(1200.0)
    n = fit_normal_from_ci(0.0012, -0.0491, 0.0574)
    assert n.parameters["mean"] == 0.0012
    assert n.parameters["sd"] > 0


def test_a_ratio_fit_rejects_non_positive_bounds():
    with pytest.raises(ValueError, match="must be positive"):
        fit_lognormal_from_ratio(0.5, -0.1, 0.9)


def test_the_families_are_labelled_conventions():
    """Defensible defaults, not empirical claims about these
    parameters. A model that presents them as findings overstates."""
    assert audit()["families_are_conventions"]
    for f in Family:
        assert f.is_a_convention and f.rationale
