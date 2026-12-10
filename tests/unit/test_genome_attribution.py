# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Genome-attributable value: one uptake parameter, two mechanisms, and a
headline that cannot absorb total management value.

Public sources only. No personal genome or bloodwork is read.
"""
from __future__ import annotations

import pytest

from econ.attribution_model import (ABACAVIR_ATTRIBUTION, ATTRIBUTIONS,
                                    CLFS_2025, CLFS_SOURCE,
                                    CYP2C19_ATTRIBUTION,
                                    DPYD_ATTRIBUTION,
                                    IMPLEMENTATION_UPTAKE, PgxAttribution,
                                    THIOPURINE_ATTRIBUTION, UptakeInterval,
                                    uptake_from)
from econ.parameters.currency import usd
from econ.pgx_triggers import (ABACAVIR_COUNTERFACTUAL,
                               CLOPIDOGREL_COUNTERFACTUAL,
                               CLOPIDOGREL_TRIGGER, COUNTERFACTUALS,
                               DPYD_COUNTERFACTUAL, DPYD_TRIGGER,
                               P_CHEMO_GIVEN_CRC,
                               P_FLUOROPYRIMIDINE_GIVEN_CHEMO)

CYP2C19_UPTAKE = uptake_from(CLOPIDOGREL_COUNTERFACTUAL)
from econ.value_ledger import (GenomeAttributableValue, LedgerRow, ValueLedger)
from econ.value_mechanism import ValueMechanism, ValueRealizationState

import dataclasses

#: THE MECHANICS ARE PINNED ON A POSITIVE PAYOFF. CYP2C19 is the only pathway
#: with both mechanisms live -- a sourced trigger and a valid analytical
#: substitute -- so it is the one that can show them. Since its inputs were read
#: from sources (2026-10-14) its real payoff is NEGATIVE (-$3,418.54, once the
#: drug-cost difference and the bleeding of switching count), which flips the sign of every
#: figure below and moves the booked end; the attribution arithmetic is the same
#: for any payoff. So the mechanics run on CYP2C19 at the $6,250 it carried
#: before, and the tests marked REAL pin what the corrected pathway books.
POSITIVE = dataclasses.replace(CYP2C19_ATTRIBUTION, payoff_if_triggered=6_250.0)
#: The one-year clopidogrel payoff the pathway carried from 2026-10-14 to 2026-10-15, before the lifetime horizon turned it positive:
#: the mechanics of booking a NEGATIVE payoff at its most negative end are still pinned, on this fixture.
NEGATIVE = dataclasses.replace(CYP2C19_ATTRIBUTION, payoff_if_triggered=-3_418.54)


# ── 1. the $125.08 is total management, not genome value ──────────────────
def test_total_management_value_is_not_genome_attributable():
    a = POSITIVE
    assert a.total_management_value == pytest.approx(125.08, abs=0.02)
    assert a.bookable_genome_attributable < a.total_management_value, (
        "the value of correct treatment is not the value of having known "
        "the genotype in advance")


def test_total_management_value_never_enters_the_headline():
    led = ValueLedger()
    led.add(LedgerRow("b:x", (), "p", ValueMechanism.PHARMACOGENOMIC,
                      "individual",
                      ValueRealizationState.CURRENTLY_ACTIONABLE,
                      total_management_value=125.08,
                      genomic_incremental_value=None))
    gav = GenomeAttributableValue(led)
    assert gav.total_genome_attributable is None, (
        "None, not 0.0 -- 'not established' and 'worth nothing' differ")
    assert gav.total_management_value == 125.08, "still visible"
    assert gav.reconcile()["total_management_value_excluded"] == 125.08


# ── 2. one U, two mechanisms, opposite directions ────────────────────────
def test_one_uptake_parameter_drives_both_mechanisms_in_opposite_directions():
    a = POSITIVE
    h_lo, h_hi = a.health_increment(0.0), a.health_increment(0.78)
    r_lo, r_hi = a.replacement_value(0.0), a.replacement_value(0.78)
    assert h_lo > h_hi, "health increment falls as testing uptake rises"
    assert r_lo < r_hi, "replacement value rises as testing uptake rises"
    assert r_lo == 0.0, "a test never ordered cannot be avoided"
    assert h_lo == pytest.approx(a.total_management_value)
    # (1 - u*A), not (1 - u): a tested patient is not a redirected one.
    assert h_hi == pytest.approx(
        a.total_management_value * (1 - 0.78 * a.action_given_tested),
        abs=0.02)


@pytest.mark.parametrize("u", [0.0, 0.25, 0.5, 0.78, 1.0])
def test_the_split_swings_with_uptake_but_the_total_moves_less(u):
    a = POSITIVE
    total = a.attributable_at(u)
    assert total is not None
    assert 0 <= total <= a.total_management_value * 1.05
    # health + replacement, no third term
    assert total == pytest.approx(
        a.health_increment(u) + a.replacement_value(u), abs=0.01)


def test_uptake_cannot_be_chosen_favorably_per_mechanism():
    """The components report the U actually used, so a reader can check that
    one number drove both."""
    c = CYP2C19_ATTRIBUTION.components
    u = c["uptake_used_for_both_mechanisms"]
    assert u in (CYP2C19_UPTAKE.low, CYP2C19_UPTAKE.high)
    assert c["component:cyp2c19_clopidogrel:health_increment"] == \
        CYP2C19_ATTRIBUTION.health_increment(u)
    assert c["component:cyp2c19_clopidogrel:avoided_assay"] == \
        CYP2C19_ATTRIBUTION.replacement_value(u)


# ── 3. the conservative end is booked ────────────────────────────────────
def test_the_booked_figure_is_the_end_least_favorable_to_the_genome():
    a = POSITIVE
    lo, hi = a.attributable_range
    assert a.bookable_genome_attributable == lo
    assert lo < hi
    # WAS $32.07 under a comparator of perfect guideline compliance. Now
    # $77.92, because (a) the acted-on link A=0.53 is sourced and a reactive
    # test only redirects prescribing about half the time, and (b) the uptake
    # ceiling is an implementation program rather than national practice.
    # 2026 dollars (D-038): +0.10, the avoided CLFS 2025 assay restated to 2026 (x1.02149); was 77.92
    assert lo == pytest.approx(78.02, abs=0.05)


def test_REAL_the_lifetime_clopidogrel_payoff_is_booked_at_its_conservative_end():
    """The pathway on a lifetime horizon, intention-to-treat act cost, derived stroke QALY, in the price year (2026, D-038): +$699 a
    carrier. WAS +$139 in 2024 dollars, +$911 on 2026-10-16 before Limdi's 2016 act cost and switch harm were restated (review F10), and
    +$218 on 2026-10-15 (act cost at 100%, stroke a 2.0 default). THE MOVE IS LEVERAGE, NOT A RATIO: the payoff is the difference of two
    large terms, 0.02006 events x (1.9957 QALY x threshold + event cost) - act cost - switch harm; the threshold goes 100,000 -> 118,891.36
    (x1.18891) and the costs only 2024 -> 2026 (x1.05095), so 0.02006 x (237,271 + 25,062) - 4,562 = +$700 against 0.02006 x (199,570 +
    23,847) - 4,341 = +$141 in 2019/2024 dollars. At +$699 the booked (least favorable) end is the HIGH uptake, as it was at +$911: the
    health increment is 8.20 and the payer's avoided assay 4.65 (the CLFS 2025 fee restated to 2026), and the finding card carries the individual-arm health increment at
    that SAME end, so the cards sum to the headline."""
    a = CYP2C19_ATTRIBUTION
    assert a.payoff_if_triggered == pytest.approx(698.6, abs=0.1)
    assert a.total_management_value == pytest.approx(13.98, abs=0.02)
    lo, hi = a.attributable_range
    assert (lo, hi) == (pytest.approx(12.85, abs=0.02), pytest.approx(13.98, abs=0.02))
    assert a.bookable_genome_attributable == lo
    assert a.bookable_health_increment == pytest.approx(8.20, abs=0.02) and a.health_range[0] == pytest.approx(8.20, abs=0.02)


def test_a_negative_payoff_is_booked_at_its_most_negative_end():
    """A negative clopidogrel payoff (the one-year figure, the NEGATIVE fixture). Both mechanisms' least favorable
    ends coincide at U = 0: the genome bears the whole negative health
    increment, and with no reactive test assumed there is no assay to avoid."""
    a = NEGATIVE
    assert a.payoff_if_triggered == pytest.approx(-3_418.5, abs=0.1)
    assert a.total_management_value == pytest.approx(-68.41, abs=0.02)
    lo, hi = a.attributable_range
    assert (lo, hi) == (pytest.approx(-68.41, abs=0.02),
                        pytest.approx(-35.48, abs=0.02))   # -35.58 before the assay was restated to 2026 (D-038)
    assert a.bookable_genome_attributable == lo
    c = a.components
    assert c["uptake_used_for_both_mechanisms"] == CYP2C19_UPTAKE.low == 0.0
    assert c["component:cyp2c19_clopidogrel:health_increment"] == lo
    assert c["component:cyp2c19_clopidogrel:avoided_assay"] == 0.0


def test_the_uptake_interval_records_both_bases():
    u = CYP2C19_UPTAKE
    assert u.point is None, "no point estimate is claimed"
    assert u.high == IMPLEMENTATION_UPTAKE
    assert "dedicated" in u.high_basis
    assert "does not recommend routine" in u.low_basis


def test_an_inverted_uptake_interval_is_refused():
    with pytest.raises(ValueError):
        UptakeInterval(0.9, 0.2, "a", "b")


# ── 4. sourced CLFS prices ───────────────────────────────────────────────
def test_the_cyp2c19_assay_price_is_a_sourced_clfs_amount():
    amount, desc = CLFS_2025["81225"]
    assert amount == 291.36
    assert "CYP2C19" in desc
    assert CYP2C19_ATTRIBUTION.avoided_test_cost == usd(291.36, 2025) == 297.62   # the CY2025 amount, restated to 2026 (D-038)
    assert CYP2C19_ATTRIBUTION.avoided_test_cpt == "81225"


def test_dpyd_uses_81232_not_the_tyms_code():
    assert DPYD_ATTRIBUTION.avoided_test_cpt == "81232"
    assert CLFS_2025["81232"][0] == 174.81
    assert "NOT DPYD" in CLFS_2025["81346"][1], (
        "81346 is TYMS and must not be mistaken for DPYD")


# WV Medicaid rates from the WV BMS CY2025 file (04/01/2025-03/31/2026),
# re-read 2026-10-11. WV pays 90% of Medicare and publishes no Medicare
# column, so the CLFS amounts are WV / 0.90 -- derived, not read.
_WV_RATE_2025 = {"81225": 262.22, "81226": 405.82,
                 "81335": 157.33, "81381": 152.91}


def test_clfs_amounts_equal_the_wv_medicaid_rate_over_090():
    for cpt, wv in _WV_RATE_2025.items():
        assert CLFS_2025[cpt][0] == round(wv / 0.90, 2), cpt


def test_clfs_source_says_derived_and_names_the_derivation():
    assert "DERIVED" in CLFS_SOURCE
    assert "divided by 0.90" in CLFS_SOURCE
    assert "Medicare Rate" not in CLFS_SOURCE, (
        "the WV file has no 'Medicare Rate' column")
    assert "republication" not in CLFS_SOURCE
    assert "independently confirmed" not in CLFS_SOURCE


def test_clfs_source_flags_the_two_codes_absent_from_the_wv_file():
    """81232 and 81346 are not in the WV file, so WV / 0.90 cannot be
    their basis; the string must not imply it is."""
    assert "81232 is absent from the WV file" in CLFS_SOURCE
    assert "CMS-RATES.md" in CLFS_SOURCE
    assert "81346 is absent from both: no current basis" in CLFS_SOURCE


# ── 5. DPYD trigger closes ───────────────────────────────────────────────
def test_the_dpyd_trigger_is_now_resolved():
    assert DPYD_TRIGGER.trigger_probability is not None
    assert not DPYD_TRIGGER.unresolved_links
    assert DPYD_TRIGGER.trigger_probability == pytest.approx(0.01048,
                                                             abs=1e-4)


def test_the_dpyd_conditional_link_is_a_declared_build_up():
    """Three sourced inputs and one conservative assumption, not one
    published figure."""
    assert P_CHEMO_GIVEN_CRC == pytest.approx(0.36521, abs=1e-4)
    assert P_FLUOROPYRIMIDINE_GIVEN_CHEMO == pytest.approx(0.736)
    assert DPYD_TRIGGER.action_given_event.value == pytest.approx(
        P_CHEMO_GIVEN_CRC * P_FLUOROPYRIMIDINE_GIVEN_CHEMO, abs=1e-4)
    note = DPYD_TRIGGER.action_given_event.note
    assert "localized" in note and "understates" in note


# ── 6. DPYD attribution at the guideline-compliant end ───────────────────
def test_dpyd_attribution_is_not_zeroed_by_a_foreign_guideline():
    """REWRITTEN, and the previous version asserted a defect.

    It asserted `bookable_genome_attributable == 0.0` on the grounds of
    "full DPWG compliance". The DPWG is the Royal Dutch Pharmacists
    Association's working group; every denominator in this model is US
    (SEER incidence, CDC counts, CMS fee schedule). Pretreatment DPYD
    testing is NOT recommended in the US and adoption is limited, so the
    old test pinned a comparator that does not exist in the modeled
    population -- and it zeroed the genome's health contribution against it.
    """
    a = DPYD_ATTRIBUTION
    # WAS 58.08 and 38.91 on the unsourced $11,600 payoff; $7,682.30 since the
    # pathway's inputs were read from Brooks 2022 (2026-10-14)
    # 2026 dollars (D-038): 39.20 -> 45.43 and 26.26 -> 30.44 (x1.159: the payoff 7,829 -> 9,073, QALY term x1.18891 and the
    # 2024-dollar event cost x1.05095); was 38.46 before Brooks's 2020 costs were restated to 2024
    assert a.total_management_value == pytest.approx(45.43, abs=0.05)
    assert a.bookable_genome_attributable == pytest.approx(30.44, abs=0.05)   # was 25.77, then 26.26
    assert a.bookable_genome_attributable > 0, (
        "a Dutch recommendation cannot describe US standard care")
    assert DPYD_COUNTERFACTUAL.guideline_jurisdiction == "NL"
    assert not DPYD_COUNTERFACTUAL.jurisdiction_matches
    assert not DPYD_COUNTERFACTUAL.health_value_already_averted


def test_dpyd_replacement_is_blocked_on_substitutability_not_price():
    a = DPYD_ATTRIBUTION
    assert a.avoided_test_cost is not None, "the price IS sourced"
    assert not a.substitution_valid
    assert a.replacement_value(1.0) is None
    assert "HapB3" in a.substitution_note


# ── 7-8. the remaining two pathways ──────────────────────────────────────
def test_hla_b_5701_is_doubly_blocked():
    a = ABACAVIR_ATTRIBUTION
    assert not a.substitution_valid
    assert "TAG PROXY" in a.substitution_note
    assert "screening of ALL abacavir-naive" in a.substitution_note
    assert a.total_management_value is None, "trigger unresolved too"
    assert a.attributable_range is None


def test_thiopurine_has_a_price_but_no_trigger():
    a = THIOPURINE_ATTRIBUTION
    assert a.avoided_test_cost == usd(174.81, 2025) == 178.57   # the CY2025 amount, restated to 2026 (D-038)
    assert a.substitution_valid, "a full analytical substitute"
    assert a.trigger.trigger_probability is None
    assert a.bookable_genome_attributable is None
    assert "biologics have" in a.substitution_note


# ── 9. no circular utilization fraction ──────────────────────────────────
def test_the_post_genotyping_clopidogrel_share_is_not_used():
    """The 50% figure was measured in a genotyped cohort where the genotype
    had already redirected poor metabolizers; using it in a counterfactual
    where the genotype is unknown would be circular."""
    note = CLOPIDOGREL_TRIGGER.action_given_event.note
    assert "circular" in note
    assert "GENOTYPED" in note
    assert CLOPIDOGREL_TRIGGER.action_given_event.value == 1.0, (
        "the action is a P2Y12 SELECTION decision, not a clopidogrel "
        "prescription")
    assert "SELECTION DECISION" in CLOPIDOGREL_TRIGGER.action_given_event.source


def test_the_stroke_indication_is_excluded_deliberately():
    assert "Ischemic stroke and TIA are excluded DELIBERATELY" in \
        CLOPIDOGREL_TRIGGER.event_probability.note


# ── 10. component separation, now with real dollars ──────────────────────
def test_the_health_increment_and_avoided_assay_are_separate_components():
    """First real exercise of the collision guard: both derive from one
    CYP2C19 result and one uptake parameter."""
    import tools.coverage_frontier_v5 as f5
    led = f5.build_ledger()
    health = next(r for r in led.rows
                  if r.economic_benefit_id
                  == "benefit:pgx:cyp2c19_clopidogrel")
    repl = next(r for r in led.rows
                if r.economic_benefit_id
                == "benefit:replace:cyp2c19_clopidogrel")
    assert health.component_ids != repl.component_ids
    assert health.mechanism is not repl.mechanism
    assert health.beneficiary != repl.beneficiary
    assert health.counterfactual_probability == \
        repl.counterfactual_probability, "one U drove both rows"


def test_a_shared_component_across_the_two_mechanisms_is_refused():
    led = ValueLedger()
    led.add(LedgerRow("b:h", (), "p", ValueMechanism.PHARMACOGENOMIC,
                      "individual",
                      ValueRealizationState.CURRENTLY_ACTIONABLE,
                      component_ids=("component:cyp:avoided_assay",)))
    with pytest.raises(ValueError, match="already claimed"):
        led.add(LedgerRow("b:r", (), "p",
                          ValueMechanism.REPLACEMENT_TESTING, "payer",
                          ValueRealizationState.CURRENTLY_ACTIONABLE,
                          component_ids=("component:cyp:avoided_assay",)))


# ── 11. delay value is not monetized ─────────────────────────────────────
def test_turnaround_delay_is_not_monetized_without_a_consequence():
    for a in ATTRIBUTIONS.values():
        assert a.delay_value is None
        assert "NOT MONETIZED" in a.delay_note
        assert "convenience alone" in a.delay_note


# ── 12. the headline reconciles and stays arm-separated ──────────────────
def test_frontier_v5_headline_reconciles_to_its_qualifying_rows():
    import tools.coverage_frontier_v5 as f5
    gav = GenomeAttributableValue(f5.build_ledger())
    rec = gav.reconcile()
    assert rec["reconciles"], rec
    # WAS 112.28. Since 2026-10-14: clopidogrel -68.41 + DPYD 25.77 = -42.64. Since 2026-10-15 (lifetime horizon): clopidogrel +4.36 +
    # DPYD 25.77 = 30.13. A 2026-10-16 batch moved it to 36.46 (ITT act cost, derived stroke QALY) and then, with the 2024 restatement
    # of the 2006/2016/2020-dollar inputs (review F10), back to clopidogrel 2.79 + DPYD 26.26 = 29.05
    # 2026 dollars (D-038): clopidogrel 8.20 (health increment at the high-uptake end; +$699 payoff) + DPYD 30.44 = 38.64 (was 29.05)
    assert rec["headline_total_genome_attributable"] == pytest.approx(
        38.64, abs=0.05)
    assert rec["n_unresolved"] > rec["n_qualifying_rows"]


def test_the_payer_arm_is_not_folded_into_the_individual_headline(monkeypatch):
    """On the positive payoff, where the payer's avoided assay is not zero --
    on the real ledger it is a modeled zero (booked at U = 0), and adding a
    zero proves nothing."""
    import tools.coverage_frontier_v5 as f5
    monkeypatch.setitem(f5.ATTRIBUTIONS, "cyp2c19_clopidogrel", POSITIVE)
    gav = GenomeAttributableValue(f5.build_ledger())
    assert gav.replacement_testing == pytest.approx(4.65, abs=0.05)   # 4.55 before the CLFS 2025 assay was restated to 2026
    # 73.37 health for clopidogrel at U = 0.78 (the POSITIVE fixture), plus DPYD's 30.44 (was 26.26: 2026 dollars, x1.159)
    assert gav.total_genome_attributable == pytest.approx(103.81, abs=0.05)
    assert gav.total_genome_attributable != pytest.approx(108.46, abs=0.05), (
        "the payer's avoided assay is real and is not the individual's")
    assert "replacement_testing:payer" in gav.other_beneficiary


def test_REAL_the_payer_arm_is_a_modelled_zero():
    """No longer a zero in the price year (2026, D-038), though the test keeps its old name. A modeled zero while the payoff was small
    (2026-10-14 to 10-15, and from the 2024 restatement of 2026-10-16 until the move to 2026 dollars): the end least favorable to the
    genome was U = 0, where standard care orders no reactive test and none is avoided. At +$699 (the QALY term x1.18891, the costs x1.05)
    the booked end is the high uptake again, as in the few hours the payoff was +$911, and the payer's avoided assay is $4.65 (the CY2025
    fee restated to 2026; $4.55 unrestated)."""
    import tools.coverage_frontier_v5 as f5
    gav = GenomeAttributableValue(f5.build_ledger())
    assert gav.replacement_testing == 4.65                  # was 0.0
    assert gav.replacement_testing_modelled
    # was 29.05 (-42.64 on the one-year horizon, 30.13 on 10-15): clopidogrel 8.20 + DPYD 30.44
    assert gav.total_genome_attributable == pytest.approx(38.64, abs=0.05)


def test_every_unresolved_row_names_its_blocker_and_books_nothing():
    import tools.coverage_frontier_v5 as f5
    gav = GenomeAttributableValue(f5.build_ledger())
    for u in gav.unresolved:
        assert u["blocked"].strip(), u["economic_benefit_id"]


# ── 13. prior safeguards must not regress ────────────────────────────────
def test_prior_safeguards_survive():
    from core.trigger_model import ProbabilityBasis, ProbabilityEstimate
    from econ.hfe_iron_pathways import HFE_MODEL
    # missing probability != 1
    assert THIOPURINE_ATTRIBUTION.trigger.trigger_probability is None
    # volume is not a probability
    with pytest.raises(ValueError):
        ProbabilityEstimate(0.1, ProbabilityBasis.PRESCRIPTION_VOLUME, "s")
    # HFE stays unresolved
    assert HFE_MODEL.point_estimate() is None
    # scenario values cannot be booked
    led = ValueLedger()
    led.add(LedgerRow("b:s", (), "p", ValueMechanism.FAMILY_CASCADE,
                      "relative", ValueRealizationState.SCENARIO_ONLY,
                      expected_present_value=9_999.0))
    assert led.total_bookable() == 0.0


# ── the jurisdiction guard and the acted-on link ─────────────────────────
def test_a_foreign_guideline_cannot_set_the_us_counterfactual():
    """THE GENERALIZABLE FIX. The DPYD counterfactual was set to perfect
    compliance using a Dutch guideline while every denominator in the model
    is US."""
    assert DPYD_COUNTERFACTUAL.guideline_jurisdiction == "NL"
    assert DPYD_COUNTERFACTUAL.applies_to_jurisdiction == "US"
    assert not DPYD_COUNTERFACTUAL.jurisdiction_matches
    assert DPYD_COUNTERFACTUAL.counterfactual_detection_probability is None
    assert not DPYD_COUNTERFACTUAL.health_value_already_averted


@pytest.mark.parametrize("key", list(COUNTERFACTUALS))
def test_a_guideline_recommendation_alone_never_averts_the_health_value(key):
    """`standard_care_tests_before_dosing` is a recommendation. Averting the
    outcome requires OBSERVED uptake at or near completeness."""
    cf = COUNTERFACTUALS[key]
    if cf.health_value_already_averted:
        u = cf.real_world_uptake
        assert u.is_usable and u.value >= 0.95, (
            f"{key} claims the outcome is already averted without uptake "
            f"evidence to support it")


def test_observed_abacavir_screening_is_far_below_the_guideline():
    """The strongest guideline case in the panel, and observed uptake is
    under half -- which is why 1.0 was the wrong counterfactual."""
    u = ABACAVIR_COUNTERFACTUAL.real_world_uptake
    assert u.is_usable
    assert u.value == pytest.approx(0.46)
    assert (u.low, u.high) == (0.17, 0.84)
    assert not ABACAVIR_COUNTERFACTUAL.health_value_already_averted
    assert ABACAVIR_COUNTERFACTUAL.counterfactual_detection_probability == \
        pytest.approx(0.46)


def test_a_tested_patient_is_not_automatically_a_redirected_one():
    """A = P(prescribing changes | genotype known) = 0.53 on CYP2C19, so the
    counterfactual is U x A and not U."""
    a = POSITIVE
    assert a.action_given_tested == pytest.approx(0.53)
    with_a = a.health_increment(0.78)
    naive = round(a.total_management_value * (1 - 0.78), 2)
    assert with_a > naive, (
        "ignoring the acted-on link would understate the genome")
    assert "47%" in CLOPIDOGREL_COUNTERFACTUAL.action_given_tested.source


def test_an_unsourced_acted_on_link_defaults_to_the_genome_unfavorable_end():
    a = DPYD_ATTRIBUTION
    assert not DPYD_COUNTERFACTUAL.action_given_tested.is_usable
    assert a.action_given_tested == 1.0, (
        "1.0 maximizes the counterfactual and so minimizes the genome's "
        "share -- an unsourced link must not inflate attribution")


def test_the_dpyd_uptake_ceiling_is_labelled_site_level():
    u = DPYD_COUNTERFACTUAL.real_world_uptake
    assert u.high == 0.33
    assert "SITE-LEVEL, NOT PATIENT-LEVEL" in u.note
    assert "not recommended in the United States" in u.source


# ── exact conditional-payoff reconciliation ──────────────────────────────
def test_the_conditional_payoff_reconciles_exactly_from_ledger_rows():
    import tools.coverage_frontier_v5 as f5
    rec = f5.build_ledger().conditional_payoff_reconciliation()
    assert rec["reconciles"], rec
    assert rec["difference"] == 0.0
    assert rec["cross_arm_sum"] == pytest.approx(
        rec["headline_conditional_payoff"])
    assert rec["n_included"] > 0 and rec["n_excluded"] > 0


def test_the_conditional_payoff_is_grouped_by_beneficiary():
    """The headline spans three different people's money, so the arms are
    subtotaled separately and the cross-arm figure is labeled as a proof of
    completeness rather than as a sum anyone receives."""
    import tools.coverage_frontier_v5 as f5
    rec = f5.build_ledger().conditional_payoff_reconciliation()
    arms = rec["arms"]
    assert {"individual", "payer", "prospective_child"} <= set(arms)
    # The prospective-child value is booked as an expected present value, so it leaves the conditional total -- correctly, or it would
    # appear twice. It was withheld for a while (2026-10 to 2026-11-23: its benefit terms were netted against the partner-panel cost
    # alone, with nothing charged for the IVF/prenatal-diagnosis/donor-gamete pathway that does the averting) and is booked again since
    # B11 sourced an upper bound for the price of acting, so the figure is a lower bound. What this test guards is the same either way:
    # the pathway must stay VISIBLE as a prospective child's benefit, named in the conditional arm with its reason, rather than dropping
    # out of the beneficiary breakdown.
    excluded = arms["prospective_child"]["excluded"]
    assert any("reproductive" in e["economic_benefit_id"] for e in excluded), (
        "the conditional view must still account for the pathway it "
        "excluded, not drop it silently")
    assert all(e["reason_excluded"].strip() for e in excluded)
    assert "prospective_child" in rec["expected_value_arms"], (
        "the pathway's expected present value is booked, so its arm must appear on the expected-value side")
    assert "different beneficiaries" in rec["note"]


def test_every_excluded_row_carries_a_reason():
    import tools.coverage_frontier_v5 as f5
    rec = f5.build_ledger().conditional_payoff_reconciliation()
    for arm in rec["arms"].values():
        for e in arm["excluded"]:
            assert e["reason_excluded"].strip(), e["economic_benefit_id"]


def test_a_pathway_cannot_appear_in_both_expected_and_conditional_columns():
    import tools.coverage_frontier_v5 as f5
    rec = f5.build_ledger().conditional_payoff_reconciliation()
    for arm in rec["arms"].values():
        for m in arm["mechanisms"].values():
            for b in m["benefits"]:
                if b["expected_present_value"] is not None:
                    assert not b["included_in_conditional_total"]
