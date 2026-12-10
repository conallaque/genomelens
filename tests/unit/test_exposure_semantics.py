# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""`p_rx` semantics must be established, and separately, sourced."""

from econ.exposure_semantics import (ANCHORS, PRX_SEMANTICS, UTILIZATION,
                                     ExposureMeasure, Provenance, audit,
                                     lifetime_exposure_is_unavailable,
                                     registered_over_annual)


def test_semantics_established_is_not_values_sourced():
    """Knowing a number is an undeclared default IS established
    semantics. It is not a citation, and conflating the two would let
    "13/13 verified" mean two different things in one sentence."""
    a = audit()
    assert a["pathways"] == 9          # WAS 8: fluoropyrimidines were added with the production DPYD row (2026-10-15)
    assert a["semantics_established"] == 9
    assert a["values_sourced"] == 0
    assert a["model_defaults"] == 9


def test_no_registered_exposure_value_is_sourced():
    """Every p_rx is a round order-of-magnitude default. A CPIC guideline
    states what to do given a genotype; it cannot measure how many people
    receive the drug, so it cannot source this field."""
    assert all(p.provenance is Provenance.MODEL_DEFAULT
               for p in PRX_SEMANTICS.values())


def test_no_verified_anchor_may_scale_a_lifetime_value():
    """NHANES is past-30-day; MEPS gives counts; gout and epilepsy give
    eligibility. None is a lifetime exposure probability, so none can be
    dropped into p_rx as it is currently used."""
    assert audit()["anchors_usable_as_lifetime_prx"] == 0
    assert not any(a.measure.may_multiply_a_lifetime_value()
                   for a in ANCHORS.values())


def test_lifetime_exposure_is_unavailable_for_every_studied_drug():
    """The decisive PART V result."""
    assert set(lifetime_exposure_is_unavailable()) == {
        "clopidogrel", "warfarin", "simvastatin"}


def test_a_count_is_not_a_probability():
    assert not ExposureMeasure.PATIENT_COUNT.is_a_probability
    assert not ExposureMeasure.UNDECLARED.is_a_probability
    assert ExposureMeasure.PAST_30_DAY_USE_PREVALENCE.is_a_probability
    assert not (ExposureMeasure.PAST_30_DAY_USE_PREVALENCE
                .may_multiply_a_lifetime_value())


def test_the_registered_values_are_far_above_annual_use():
    """7x to 15x. Consistent with a lifetime reading and not proof of
    one -- any multiyear horizon would also exceed annual use."""
    for drug in ("clopidogrel", "warfarin", "simvastatin"):
        assert registered_over_annual(drug) > 5.0


def test_the_slco1b1_denominator_caution_is_recorded():
    """Simvastatin is 11.2% of statin beneficiaries. Applying its
    myopathy economics to statin users overstates about ninefold."""
    assert "ninefold" in UTILIZATION["simvastatin"].caution


def test_the_clopidogrel_figure_is_labelled_a_lower_bound():
    """It fails a floor test constructible from Medicare alone."""
    assert "LOWER BOUND" in UTILIZATION["clopidogrel"].caution


def test_the_sourced_ten_year_defaults_are_recorded_beside_the_registered_values():
    """2026-10-15: a research pass derived a ten-year probability of at least one prescription for each pair, matched to the exposed
    population its p_adr was measured in. They are DERIVED, labeled defaults (not measurements, and not lifetime), carried by the
    value-of-information table; the production table keeps the registered round numbers (its rows would print $0)."""
    from econ.exposure_semantics import PROPOSED_TEN_YEAR_P_RX
    assert set(PROPOSED_TEN_YEAR_P_RX) == set(PRX_SEMANTICS)
    assert PROPOSED_TEN_YEAR_P_RX["abacavir"] == 0.0004 and PROPOSED_TEN_YEAR_P_RX["clopidogrel"] == 0.02
    for pathway, v in PROPOSED_TEN_YEAR_P_RX.items():
        assert 0 < v <= 0.2 and v < PRX_SEMANTICS[pathway].registered_value or pathway == "codeine_antidepressant_metabolism"
    assert ANCHORS["schildcrout_clopidogrel_5y"].measure is ExposureMeasure.MULTIYEAR_EXPOSURE_PROBABILITY
    assert audit()["anchors_usable_as_lifetime_prx"] == 0, "a five-year anchor is not a lifetime exposure"


def test_the_value_of_information_table_carries_the_ten_year_defaults_and_production_does_not():
    """The two surfaces now disagree on p_rx on purpose, and this pins the disagreement so it cannot drift silently."""
    from econ.exposure_semantics import PROPOSED_TEN_YEAR_P_RX
    from econ.health_economics import PGX_ECONOMICS
    from econ.value_of_information import PGX_CEA
    assert PGX_CEA["HLA-B*57:01/abacavir"]["p_rx"] == PROPOSED_TEN_YEAR_P_RX["abacavir"]
    assert PGX_CEA["CYP2C19/clopidogrel"]["p_rx"] == PROPOSED_TEN_YEAR_P_RX["clopidogrel"]
    assert PGX_CEA["TPMT-NUDT15/thiopurine"]["p_rx"] == PROPOSED_TEN_YEAR_P_RX["thiopurines_azathioprine_6_mercaptopurine"]
    assert PGX_CEA["DPYD/fluoropyrimidine"]["p_rx"] == PROPOSED_TEN_YEAR_P_RX["fluoropyrimidine_toxicity"]
    assert PGX_CEA["SLCO1B1/simvastatin"]["p_rx"] == PROPOSED_TEN_YEAR_P_RX["simvastatin_myopathy_avoidance"]
    assert PGX_ECONOMICS["HLA-B*57:01"]["p_rx"] == 0.02 and PGX_ECONOMICS["CYP2C19"]["p_rx"] == 0.10   # not synced, by decision
