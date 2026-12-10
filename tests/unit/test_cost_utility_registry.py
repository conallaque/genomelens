# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Costs and utilities must carry the facts that make them usable."""

from econ.cost_utility_registry import (COST_GAPS, COSTS,
                                        EQ5D_US_MINIMUM_INDEX_CHANGE,
                                        UTILITIES, UTILITY_GAPS, CostWindow,
                                        MonetaryKind, PlaceOfService,
                                        UtilityKind, audit,
                                        decrement_is_below_instrument_resolution,
                                        price_years_conflict)


def test_no_submitted_charge_is_stored_as_a_cost():
    """A charge and a payment differ by about 12x for the same
    admission. Storing one as the other is the single easiest way to
    inflate a model by an order of magnitude."""
    assert audit()["charges_stored_as_costs"] == 0
    assert all(c.kind.is_a_cost for c in COSTS.values())
    assert not MonetaryKind.SUBMITTED_CHARGE.is_a_cost


def test_place_of_service_changes_the_price_more_than_the_code():
    """The identical screening code pays 2.65x more in an office."""
    f = COSTS["screening_mammography_facility"]
    o = COSTS["screening_mammography_office"]
    assert f.code == o.code
    assert f.place_of_service is PlaceOfService.FACILITY
    assert o.place_of_service is PlaceOfService.OFFICE
    assert o.value / f.value > 2.6


def test_price_years_conflict_is_surfaced_not_hidden():
    """A 2016 first-year cost and a 2024 admission cost cannot simply be
    added. The registry says so rather than letting it happen."""
    assert price_years_conflict()
    # 2013 and 2014 joined on 2026-10-15 with the stroke first-year and SJS/TEN costs, 2025 on 2026-11-30 with Kellogg's stroke stay, each kept
    # at its own price year
    assert audit()["price_years"] == [2013, 2014, 2016, 2024, 2025]
    assert COSTS["stroke_hospitalization_kellogg2026"].price_year == 2025 and "eTable 1" in COSTS["stroke_hospitalization_kellogg2026"].source
    assert COSTS["mi_first_year"].price_year == 2016
    assert COSTS["mi_index_with_mcc"].price_year == 2024
    assert "DIFFERENT PRICE YEAR" in COSTS["mi_first_year"].caveat


def test_a_regression_decrement_is_flagged_below_instrument_resolution():
    """THE SUBTLEST TRAP IN UTILITY DATA. These decrements are around
    0.04 while the smallest change the instrument can express is 0.140,
    so no respondent can move by that amount. They are population-average
    coefficients, not differences between observable states."""
    assert audit()["decrements_below_instrument_resolution"] == 2
    for key in ("post_mi_decrement", "post_stroke_decrement"):
        u = UTILITIES[key]
        assert u.kind is UtilityKind.REGRESSION_DECREMENT
        assert abs(u.value) < EQ5D_US_MINIMUM_INDEX_CHANGE
        assert decrement_is_below_instrument_resolution(u)
        assert u.estimator == "CLAD"


def test_weights_and_decrements_are_never_the_same_kind():
    """The same source reports both for one condition. Summing them
    would double-count the condition."""
    w = UTILITIES["post_mi_weight"]
    d = UTILITIES["post_mi_decrement"]
    assert w.kind is UtilityKind.WEIGHT
    assert d.kind is UtilityKind.REGRESSION_DECREMENT
    assert "Never sum it" in d.caveat


def test_the_stroke_grouping_cannot_be_counted_twice():
    """One Medicare family covers hemorrhage AND infarction, so it is
    not two independently sourced parameters."""
    c = COSTS["stroke_or_ich_index_with_mcc"]
    assert "ONE GROUPING COVERS BOTH" in c.caveat
    assert "ischemic_stroke_index_alone" in COST_GAPS


def test_no_lifetime_cost_is_invented():
    """No source consulted reports one, so none is recorded."""
    assert audit()["lifetime_costs"] == 0
    assert not any(c.window is CostWindow.LIFETIME for c in COSTS.values())
    assert "any_lifetime_cost" in COST_GAPS


def test_the_gaps_are_recorded_rather_than_filled():
    a = audit()
    # WAS 7 cost gaps. On 2026-10-15 five were found as US figures -- febrile neutropenia, SJS/TEN, a stroke's first year,
    # kidney rejection, a genetic counseling visit -- and moved into COSTS; the two left have no source anywhere.
    assert a["cost_gaps"] == 2 and a["utility_gaps"] == 7
    for k in ("febrile_neutropenia_admission", "sjs_ten_admission_adults", "ischemic_stroke_first_year",
              "genetic_counselling_visit"):
        assert k in COSTS and k not in COST_GAPS, k
    assert "kidney_rejection_admission" in COSTS and "kidney_rejection_episode" not in COST_GAPS
    assert a["utility_items"] == 13
    # CLOSED, not still open: the young-adult norm was found on the same
    # tariff as the decrements, so this key was removed rather than
    # left standing. A gap register that never shrinks is a to-do list.
    assert "us_norm_under_35" not in UTILITY_GAPS
    assert "sjs_ten_survivor" in UTILITY_GAPS


def test_the_observed_pgx_panel_price_contradicts_the_assumed_one():
    """Medicare pays $898 for a PGx panel; the economics tables assume
    $150-$300. The assumed figures are not observed prices."""
    assert COSTS["pgx_panel"].value > 800
    assert "not Medicare-observed prices" in COSTS["pgx_panel"].caveat


def test_the_young_adult_norms_use_the_same_tariff_as_the_decrements():
    """The coherent set was in hand the whole time. A first pass recorded
    'no US norm below 35' because the norms source starts there -- but the
    same paper supplying the condition decrements also prints norms from
    18 on the same tariff. Mixing a norm from one value set with
    decrements from another is a silent mismatch."""
    from econ.cost_utility_registry import (US_NORMS_SAME_TARIFF,
                                            US_NORMS_SOURCE, norm_for_age)
    assert norm_for_age(25) == 0.922
    assert norm_for_age(35) == 0.901
    assert "PMID 16855129" in US_NORMS_SOURCE
    assert UTILITIES["post_mi_decrement"].source == US_NORMS_SOURCE[:len(
        UTILITIES["post_mi_decrement"].source)]
    assert set(US_NORMS_SAME_TARIFF) >= {"18-29", "30-39"}


def test_the_young_norm_uses_the_mean_because_the_median_hits_the_ceiling():
    """Median is 1.000 for both young bands. A norm of 1.000 leaves no
    headroom for any decrement to act on."""
    from econ.cost_utility_registry import US_NORMS_SAME_TARIFF, norm_for_age
    for band in ("18-29", "30-39"):
        assert US_NORMS_SAME_TARIFF[band]["median"] == 1.000
        assert US_NORMS_SAME_TARIFF[band]["mean"] < 1.000
    assert norm_for_age(25) == US_NORMS_SAME_TARIFF["18-29"]["mean"]


def test_a_non_us_utility_is_labelled_as_one():
    """The canonical metastatic breast figure is UK standard gamble, not
    US EQ-5D. Using it substitutes both the instrument and the tariff."""
    u = UTILITIES["metastatic_breast_cancer_non_us"]
    assert u.value_set == "UK general public"
    assert u.instrument == "standard gamble"
    assert "NOT A US UTILITY" in u.caveat


def test_the_kidney_graft_utility_shares_the_registry_tariff():
    u = UTILITIES["kidney_graft_functioning"]
    assert u.value_set == "US Shaw D1"
    assert "tariff difference rather than a health difference" in u.caveat


def test_the_bleed_gap_forbids_borrowing_an_extracranial_value():
    from econ.cost_utility_registry import UTILITY_GAPS
    assert "EXTRACRANIAL" in UTILITY_GAPS["intracranial_hemorrhage_utility"]


def test_the_life_table_unit_needs_no_rate_conversion():
    """THE ERROR THIS PREVENTS. A complete period life table's second
    column is ALREADY an annual probability of death between exact ages,
    so it drops into a yearly transition directly. Converting it as
    though it were a rate is a common and silent mistake."""
    from econ.cost_utility_registry import (MORTALITY_CAVEATS,
                                            MORTALITY_NEEDS_RATE_CONVERSION,
                                            MORTALITY_TABLES, MORTALITY_UNIT,
                                            audit)
    assert MORTALITY_NEEDS_RATE_CONVERSION is False
    assert audit()["mortality_needs_rate_conversion"] is False
    assert "annual probability" in MORTALITY_UNIT
    assert MORTALITY_TABLES["male"] != MORTALITY_TABLES["female"]
    assert any("PERIOD table" in c for c in MORTALITY_CAVEATS)


def test_only_background_mortality_is_registered():
    """Background, disease-specific excess and post-event mortality are
    three different quantities. Registering one and implying three would
    be the conflation this separation exists to prevent."""
    from econ.cost_utility_registry import (MORTALITY_REGISTERED,
                                            mortality_is_registered)
    assert mortality_is_registered("background_all_cause")
    assert not mortality_is_registered("disease_specific_excess")
    assert not mortality_is_registered("post_event")
    assert sum(MORTALITY_REGISTERED.values()) == 1


def test_a_mapped_utility_is_labelled_as_mapped():
    """No directly elicited value exists after that procedure, and the
    authors say so. A mapped value is not an elicited one."""
    u = UTILITIES["risk_reducing_mastectomy_mapped"]
    assert "MAPPED" in u.instrument
    assert "MAPPED, NOT ELICITED" in u.caveat
    # And the directly elicited one is on a different scale again.
    d = UTILITIES["post_mastectomy"]
    assert "NOT EQ-5D" in d.caveat
