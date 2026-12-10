# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Genome acquisition is charged once, not once per finding."""

import pytest

from econ.shared_test_cost import (CONSOLIDATED_GENOME_PRICE,
                                   INTERPRETATION_AND_CONSULT,
                                   AcquisitionContext, allocate, audit_pgx_table)


def test_the_live_table_would_double_count_by_thousands():
    """MUTATION TEST FOR THE ACTUAL DEFECT.

    Eleven registered PGx genes each carry their own test cost (ten until the DPYD row of 2026-10-15). Charged per
    finding they sum to 2309.44 dollars (2294.32 before DPYD's $174.42 fee was restated from 2020 to 2024 dollars, $189.54) (was 2100; DPYD's $174.42 and the HLA typing at its CLFS price, $169.90 rather than $150) for one person, for information that
    arrived in a single sequencing run. Each model is locally right and
    the portfolio is wrong, which is why no single model caught it.
    """
    a = audit_pgx_table()
    # 2026 dollars (D-038): 2,309.44 -> 2,322.74 (+13.30): DPYD's fee 189.54 -> 199.19 (Brooks's 2020 $174.42, restated once) and the HLA
    # typing 169.90 -> 173.55 (CY2025 fee schedule, x1.02149); the other nine fees are round list prices with no stated year and do not move
    assert a.naive_per_pathway_total == pytest.approx(2322.74)
    assert a.defensible_total == INTERPRETATION_AND_CONSULT
    assert a.double_counted == pytest.approx(2122.74)   # 2,322.74 - 200.00 (was 2,109.44 in 2024 dollars); was 1900.0; DPYD's fee is $189.54 in 2024 USD (review F10)
    assert a.is_double_counted


def test_an_existing_genome_is_not_re_purchased():
    """The assay is sunk; only reading and explaining it remains."""
    a = allocate({"p1": 250.0, "p2": 300.0},
                 AcquisitionContext.GENOME_ALREADY_AVAILABLE)
    assert a.portfolio_cost == INTERPRETATION_AND_CONSULT
    assert set(a.per_pathway_cost.values()) == {0.0}


def test_a_test_bought_now_is_still_bought_once():
    """Needing to buy a test does not make it a per-pathway cost."""
    a = allocate({"p1": 250.0, "p2": 300.0, "p3": 150.0},
                 AcquisitionContext.GENETIC_TEST_REQUIRED_NOW)
    assert a.portfolio_cost == CONSOLIDATED_GENOME_PRICE
    assert a.defensible_total == CONSOLIDATED_GENOME_PRICE
    assert a.double_counted == 700.0 - CONSOLIDATED_GENOME_PRICE   # the registry's genome price, $599 (was $300, so 400; L2-05)


def test_only_confirmatory_testing_is_genuinely_per_pathway():
    """A clinical-grade HLA type or a repeat sizing is specific to the
    finding, so it is the one case that may charge per pathway -- and it
    is the rarest, which is why defaulting to per-finding inverts it."""
    costs = {"hla": 150.0, "repeat": 400.0}
    a = allocate(costs, AcquisitionContext.CONFIRMATORY_TEST_REQUIRED)
    assert a.per_pathway_cost == costs
    assert a.portfolio_cost == 0.0
    assert not a.is_double_counted
    assert AcquisitionContext.CONFIRMATORY_TEST_REQUIRED.is_shared_across_pathways \
        is False


def test_the_avoided_error_stays_visible():
    """The naive total is retained on the allocation. A correction nobody
    can see is a correction nobody can audit."""
    a = audit_pgx_table()
    assert a.naive_per_pathway_total > a.defensible_total
    assert a.double_counted == a.naive_per_pathway_total - a.defensible_total
