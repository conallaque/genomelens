# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""A genotype is not evidence that someone takes the drug.

Every pharmacogenomic pathway in this engine is worth something only if a
clinical circumstance occurs -- a myocardial infarction, a colorectal cancer
diagnosis, an indication for thiopurines, an HIV diagnosis. Carrying a
CYP2C19 loss-of-function allele says nothing about whether a person is on
clopidogrel, and treating the genotype as exposure is the single easiest way
to inflate genomic economics: it converts a 2.3% conditional event into a
certainty and multiplies the payoff by roughly forty.

The trigger probabilities are therefore small by construction, and a pathway
whose trigger is unsourced books NOTHING rather than defaulting to one.
"""

import pytest

import tools.coverage_frontier_v5 as f5

_ROWS = {r.economic_benefit_id: r for r in f5.build_ledger().rows}
_PGX = [r for r in _ROWS.values()
        if r.mechanism.value in ("pharmacogenomic", "replacement_testing")]


def test_every_pgx_pathway_names_a_clinical_trigger():
    """Not a genotype. The trigger is the circumstance that must occur."""
    for r in _PGX:
        assert r.trigger, r.economic_benefit_id
        assert "genotype" not in (r.trigger or "").lower(), (
            f"{r.economic_benefit_id} conditions on a genotype rather than "
            "on an exposure")


def test_no_pgx_pathway_books_value_without_a_sourced_trigger():
    """THE INFLATION THIS PREVENTS. An unsourced trigger defaulting to 1.0
    would turn every carrier into a treated patient."""
    for r in _PGX:
        if r.trigger_probability is None:
            assert r.expected_present_value is None, (
                f"{r.economic_benefit_id} books an expected value with no "
                "sourced trigger probability")


def test_sourced_trigger_probabilities_are_small():
    """A conditional event, not a certainty. Any pathway approaching 1.0
    would mean the model had stopped conditioning on exposure at all."""
    sourced = [r for r in _PGX if r.trigger_probability is not None]
    assert sourced, "vacuous: no sourced trigger to check"
    for r in sourced:
        assert 0.0 < r.trigger_probability < 0.25, (
            f"{r.economic_benefit_id} trigger probability "
            f"{r.trigger_probability} is too high to be a conditional "
            "clinical event")


def test_the_conditional_payoff_far_exceeds_the_expected_value():
    """They differ by the reciprocal of the exposure probability -- roughly
    fifty-fold for clopidogrel. If they ever converged, the conditioning
    step would have been dropped. In MAGNITUDE: since the inputs were read
    from sources (2026-10-14) the clopidogrel payoff is negative, once the
    drug-cost difference of switching is counted."""
    r = _ROWS["benefit:pgx:cyp2c19_clopidogrel"]
    assert abs(r.payoff_if_triggered) > 20 * abs(r.expected_present_value)
    assert (r.payoff_if_triggered < 0) == (r.expected_present_value < 0)


def test_clopidogrel_is_the_fully_sourced_pathway():
    """The spec's evidence gate: at least one pathway supported end to end."""
    r = _ROWS["benefit:pgx:cyp2c19_clopidogrel"]
    assert r.trigger_probability is not None
    assert r.trigger_probability_source
    assert r.expected_present_value is not None
    assert not r.blocked_reason


def test_the_clopidogrel_comparator_is_usual_care_not_no_care():
    """What sequencing ADDED over the route that would have happened anyway.
    Guidelines do not recommend routine genotyping, so the comparator is
    reactive testing, and the counterfactual has to say so."""
    r = _ROWS["benefit:pgx:cyp2c19_clopidogrel"]
    assert r.counterfactual
    assert "uptake" in r.counterfactual.lower()


def test_a_tested_patient_is_not_a_redirected_one():
    """Uptake and action-given-tested are separate terms. Collapsing them
    assumes every genotyped carrier had their prescription changed, which
    the literature contradicts -- 47% continued on clopidogrel anyway."""
    from econ.pgx_triggers import CLOPIDOGREL_COUNTERFACTUAL as c
    assert c.action_given_tested.value is not None
    assert c.action_given_tested.value < 1.0
    assert "TESTED PATIENT IS NOT A REDIRECTED ONE" in (
        c.action_given_tested.note or "").upper()


def test_unsourced_pathways_state_which_link_is_missing():
    """Blocked is not enough; the blocker must name the parameter."""
    for r in _PGX:
        if r.expected_present_value is None and r.blocked_reason:
            assert len(r.blocked_reason) > 40, r.economic_benefit_id
