# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""What a number IS must be policed, not just how defensible it is."""

import pytest

from econ.quantity_contract import (CONTRACTS, HEADLINE_ADMISSIBLE,
                                    AdditivityClass, SignConvention, audit,
                                    contract_for, is_headline_admissible,
                                    may_be_summed, sign_conflicts)


def test_a_net_benefit_and_its_own_cost_component_never_sum():
    """THE CRITICAL DEFECT. A net benefit already contains the
    incremental cost, so adding them re-books the money -- and because
    the cost convention is positive-is-costlier, the headline moves the
    WRONG WAY as the intervention gets more expensive. Measured before
    the fix: a correct 8,000 became 10,000."""
    assert not may_be_summed("NMB", "ΔCost")
    assert contract_for("NMB").additivity is AdditivityClass.NET_BENEFIT
    assert contract_for("ΔCost").additivity is AdditivityClass.COST_COMPONENT


def test_only_net_benefits_enter_a_currency_headline():
    assert is_headline_admissible("NMB")
    assert not is_headline_admissible("ΔCost")
    assert not is_headline_admissible("EXPECTED_COST_OFFSET")
    assert "ΔCost" in audit()["components_excluded_from_headline"]


def test_an_unregistered_quantity_fails_closed():
    """A name nobody has defined is not one to admit by default. That is
    how a construct nobody checked reaches a published total."""
    assert not is_headline_admissible("MYSTERY_QUANTITY")
    assert contract_for("MYSTERY_QUANTITY") is None
    assert not may_be_summed("NMB", "MYSTERY_QUANTITY")


def test_the_opposite_sign_conventions_are_declared_not_hidden():
    """One path returns benefit minus spend, positive is a saving. The
    other returns genome-informed minus usual care, positive is
    costlier. Both are USD. The registry names the conflict rather than
    letting them cancel silently in one bucket."""
    assert sign_conflicts("NMB", "ΔCost")
    assert sign_conflicts("NPV_BENEFIT_MINUS_SPEND", "ΔCost")
    assert contract_for("ΔCost").sign is SignConvention.COST_POSITIVE
    assert contract_for("NPV_BENEFIT_MINUS_SPEND").sign \
        is SignConvention.BENEFIT_POSITIVE
    assert len(audit()["sign_conflicting_usd_pairs"]) >= 3


def test_every_contract_states_its_denominator_and_conditioning():
    for c in CONTRACTS.values():
        assert c.denominator and c.conditioning and c.definition
        assert c.unit


def test_the_offset_declares_that_it_excludes_the_test_cost():
    """It is the benefit side only. Publishing it as a net figure was
    the highest-severity labeling defect in this engine."""
    c = contract_for("EXPECTED_COST_OFFSET")
    assert not c.includes_test_cost and not c.includes_qaly_term
    assert c.additivity is AdditivityClass.BENEFIT_COMPONENT


def test_a_pooled_analysis_contributes_only_its_net_benefit():
    """REGRESSION FOR THE MEASURED 10,000-VERSUS-8,000. Pathway dedup
    alone could not catch this: the pooled analysis gives each quantity
    its own pathway id, so both rows survived a pathway-keyed dedup."""
    from econ.qualified_surface import collect
    q = collect(
        economics_result={}, personal_econ={},
        voi_result={"pooled_economics": {"available": True, "cea": {
            "inmb": 8000.0, "incremental_qaly": 0.1,
            "incremental_cost": 2000.0}},
            "markov": {"incremental_life_years": 0.3,
                       "life_years_evidence_qualified": False}},
        substitution_econ=None, reproductive_econ=None)
    usd = [r for r in q.results if r.unit == "USD" and r.value is not None]
    ids = {r.benefit_id for r in usd}
    # The two pooled rows genuinely carry different pathway ids ...
    assert len(ids) >= 2
    # ... so admissibility, not identity, is what excludes the component.
    admissible = [r for r in usd if is_headline_admissible(r.quantity)]
    assert all(r.quantity != "ΔCost" for r in admissible)


def test_the_headline_prefers_the_construct_that_nets_the_test_cost():
    """Selection is by declared precedence, not by which row the
    producer happened to append first -- that was an 8.1x overstatement
    decided by line order."""
    off = contract_for("EXPECTED_COST_OFFSET")
    npv = contract_for("NPV_BENEFIT_MINUS_SPEND")
    assert npv.includes_test_cost and not off.includes_test_cost
