# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The decision problem must be the one we said it was.

These tests exist because the easiest way to get a large BRCA1 number
is to quietly answer a different question -- carrier versus
non-carrier, or informed management versus no management at all.
"""
from __future__ import annotations

import pytest

from econ.lifetime.brca1.decision_problem import (ArrowStatus,
                                                  AscertainmentMixture,
                                                  CausalArrow, CausalChain,
                                                  DecisionProblem,
                                                  EligibilityRefusal,
                                                  InformationTiming,
                                                  MortalityStructure,
                                                  Perspective, Sex, Subject)


def _chain(status=ArrowStatus.SUPPORTED):
    return CausalChain(arrows=(
        CausalArrow("A1", "earlier recognition", status, source="s"),
        CausalArrow("A2", "uptake and timing", ArrowStatus.SUPPORTED,
                    source="s"),
    ))


def _mix(p=0.4, age=52.0):
    return AscertainmentMixture(p_discovered_later=p,
                                mean_age_at_discovery=age, source="s")


def _problem(**kw):
    base = dict(subject=Subject(index_age=35, sex=Sex.FEMALE),
                perspective=Perspective.HEALTHCARE_SECTOR,
                horizon="lifetime", cycle_length_years=1.0,
                discount_rate=0.03,
                mortality_structure=MortalityStructure.INCIDENCE_MEDIATED,
                ascertainment=_mix(), chain=_chain())
    base.update(kw)
    return DecisionProblem(**base)


# ── eligibility is refused by type, not documented ───────────────────

def test_a_male_carrier_is_refused_rather_than_silently_modelled():
    with pytest.raises(EligibilityRefusal, match="female BRCA1 carriers only"):
        Subject(index_age=40, sex=Sex.MALE)


def test_an_already_affected_carrier_is_a_different_decision_problem():
    with pytest.raises(EligibilityRefusal, match="different decision problem"):
        Subject(index_age=40, sex=Sex.FEMALE, unaffected_at_index=False)


@pytest.mark.parametrize("age", [10, 17, 91, 120])
def test_ages_outside_the_modelled_range_are_refused(age):
    with pytest.raises(EligibilityRefusal, match="outside the modeled range"):
        Subject(index_age=age, sex=Sex.FEMALE)


@pytest.mark.parametrize("age", [35.5, "40", None, True])
def test_a_non_integer_index_age_is_refused(age):
    with pytest.raises(EligibilityRefusal):
        Subject(index_age=age, sex=Sex.FEMALE)


# ── the comparator cannot default to "never discovered" ──────────────

def test_the_comparator_requires_an_explicit_ascertainment_mixture():
    """Omitting it would silently mean usual care NEVER learns the
    variant, crediting the model with every benefit of BRCA1
    management for the rest of the person's life."""
    with pytest.raises(TypeError):
        DecisionProblem(
            subject=Subject(index_age=35, sex=Sex.FEMALE),
            perspective=Perspective.HEALTHCARE_SECTOR, horizon="lifetime",
            cycle_length_years=1.0, discount_rate=0.03,
            mortality_structure=MortalityStructure.INCIDENCE_MEDIATED,
            chain=_chain())


def test_later_discovery_needs_an_age():
    """WHEN usual care learns the variant decides how much of the
    benefit it captures unaided."""
    with pytest.raises(ValueError, match="needs an age"):
        AscertainmentMixture(p_discovered_later=0.4,
                             mean_age_at_discovery=None, source="s")


def test_the_ascertainment_mixture_may_not_be_unsourced():
    with pytest.raises(ValueError, match="attribution assumption"):
        AscertainmentMixture(p_discovered_later=0.4,
                             mean_age_at_discovery=52.0, source="")


def test_the_mixture_probabilities_complement():
    m = _mix(p=0.35)
    assert m.p_never_discovered == pytest.approx(0.65)


def test_the_comparator_description_states_the_mixture():
    d = _problem()
    assert "never ascertained" in d.comparator_description
    assert "usual care" in d.comparator_description


def test_two_of_the_three_timing_arms_are_usual_care():
    usual = [t for t in InformationTiming if t.belongs_to_usual_care]
    assert set(usual) == {InformationTiming.DISCOVERED_LATER,
                          InformationTiming.NEVER_DISCOVERED}
    assert not InformationTiming.KNOWN_NOW.belongs_to_usual_care


# ── the chain is as strong as its weakest link ───────────────────────

def test_one_unsupported_arrow_blocks_validated_numeric():
    d = _problem(chain=_chain(ArrowStatus.UNSUPPORTED))
    assert not d.permits_validated_numeric
    assert d.blocking() == ("A1: UNSUPPORTED",)


def test_a_different_contrast_also_blocks_validated_numeric():
    """A hazard ratio estimated on 'surgery versus surveillance among
    known carriers' is not a genomic-information effect, however well
    estimated it is."""
    d = _problem(chain=_chain(ArrowStatus.SUPPORTED_DIFFERENT_CONTRAST))
    assert not d.permits_validated_numeric
    assert ArrowStatus.SUPPORTED_DIFFERENT_CONTRAST.permits_validated_numeric \
        is False


def test_an_assumed_arrow_blocks_validated_numeric():
    d = _problem(chain=_chain(ArrowStatus.ASSUMED))
    assert not d.permits_validated_numeric


def test_a_fully_supported_chain_permits_validated_numeric():
    assert _problem().permits_validated_numeric


def test_the_weakest_arrow_is_identified_not_averaged():
    chain = CausalChain(arrows=(
        CausalArrow("A1", "x", ArrowStatus.SUPPORTED, source="s"),
        CausalArrow("A2", "y", ArrowStatus.ASSUMED, source="s"),
        CausalArrow("A3", "z", ArrowStatus.SUPPORTED, source="s"),
    ))
    assert chain.weakest.arrow_id == "A2"


def test_a_non_unsupported_arrow_must_name_its_source():
    with pytest.raises(ValueError, match="must name what supports it"):
        CausalArrow("A1", "x", ArrowStatus.SUPPORTED, source="")


# ── the two mortality structures are alternatives, not additive ──────

def test_the_two_mortality_structures_are_mutually_exclusive_choices():
    """Applying both would count averted cancer deaths twice: once
    through the simulated cancer pathway and again through an all-cause
    hazard ratio estimated from the same mechanism."""
    assert len(list(MortalityStructure)) == 2
    d = _problem()
    assert d.mortality_structure is MortalityStructure.INCIDENCE_MEDIATED


def test_thresholds_must_be_stated_rather_than_defaulted_to_nothing():
    with pytest.raises(ValueError, match="state the thresholds"):
        _problem(wtp_thresholds=())


def test_the_base_case_perspective_is_the_healthcare_sector():
    assert _problem().perspective is Perspective.HEALTHCARE_SECTOR
