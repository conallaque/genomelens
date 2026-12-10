# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""One scalar cannot describe two genes whose ancestry gradients invert."""

from econ.phenotype_frequency import (PHENOTYPE_FREQUENCY,
                                      REGISTERED_THIOPURINE_PREVALENCE,
                                      actionable_frequency, ancestry_span,
                                      frequency, gradients_are_inverted,
                                      misfit_against_registered)


def test_the_thiopurine_gradients_run_in_opposite_directions():
    """THE STRUCTURAL ARGUMENT, not an imprecision argument.

    NUDT15 intermediate metabolizers rise from European to East Asian;
    TPMT's fall. A constant right for one gene in a population is
    therefore wrong for the other gene in that same population, and no
    re-tuned scalar fixes a sign disagreement.
    """
    assert gradients_are_inverted("TPMT", "NUDT15",
                                  "intermediate_metabolizer",
                                  "European", "East Asian")


def test_the_registered_scalar_is_wrong_in_both_directions():
    """0.10 overstates NUDT15 in Europeans ~7x and understates it in
    East Asians ~2x. Being wrong both ways rules out a scalar."""
    assert misfit_against_registered("NUDT15", "European") > 7.0
    assert misfit_against_registered("NUDT15", "East Asian") < 0.6
    # Defensible for TPMT in Europeans, which is why it survived review.
    assert 0.8 < misfit_against_registered("TPMT", "European") < 1.3


def test_absent_is_not_zero():
    """CPIC publishes no NUDT15 values for several groups. A frequency
    nobody measured is not a frequency of nothing."""
    assert frequency("NUDT15", "intermediate_metabolizer",
                     "Sub-Saharan African") is None
    assert actionable_frequency("NUDT15", "Sub-Saharan African") is None
    assert frequency("TPMT", "intermediate_metabolizer",
                     "Sub-Saharan African") is not None


def test_cyp3a5_actionable_group_is_the_complement():
    """CPIC reports NON-expressers; the expressers are the ones whose
    dose changes. Reading the published number directly would invert
    the population."""
    assert frequency("CYP3A5", "poor_metabolizer", "European") == 0.857
    assert actionable_frequency("CYP3A5", "European") == 0.143
    ssa = actionable_frequency("CYP3A5", "Sub-Saharan African")
    assert ssa == 0.729
    # The largest actionable group is the least studied one.
    assert ssa > 5 * actionable_frequency("CYP3A5", "European")


def test_the_nudt15_span_is_an_order_of_magnitude():
    lo, hi = ancestry_span("NUDT15", "intermediate_metabolizer")
    assert hi / lo > 10.0


def test_no_frequency_is_a_round_number():
    """These are extracted values, not conventions. A round 0.10
    appearing here would mean the scalar had crept back in."""
    for gene, phenos in PHENOTYPE_FREQUENCY.items():
        for pheno, by_anc in phenos.items():
            for anc, v in by_anc.items():
                assert v != REGISTERED_THIOPURINE_PREVALENCE, (
                    f"{gene}/{pheno}/{anc} equals the registered scalar")
