# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""A published usual-care comparator exists, and it is not a US number.

Four results were blocked on NO_USUAL_CARE_COMPARATOR, which read as though
nobody had looked. Two fully costed arms are published and are now carried:

  TAILOR-PCI        conventional clopidogrel, no genotyping. MACE aversion.
                    PRIMARY ENDPOINT NOT SIGNIFICANT -- 4.0% vs 5.9%,
                    HR 0.66 (95% CI 0.43-1.02), P = .06.
  POPular Genetics  universal potent P2Y12. De-escalation. Dominant:
                    +8.98 QALYs and EUR 725,551 saved per 1,000.

They price DIFFERENT clinical questions and their trials reached different
answers, so neither is a variant of the other and neither describes all of
US practice -- clopidogrel 55.2%, potent P2Y12 44.8%.

Locating them does not make them bookable here. The POPular figures are
Dutch euros at an unstated price year discounted 4% on costs and 1.5% on
utilities, against this engine's 3% and 3%. Rebasing silently would trade
one unsupported number for another, so "identified, not transferable" is a
state rather than a conversion.
"""

import pytest

from econ.qualification_reasons import QualificationBlocker
from econ.usual_care_comparator import (COMPARATOR_ARMS, US_P2Y12_MIX,
                                        comparator_for, transferable_arms)


def test_both_arms_are_carried():
    assert set(COMPARATOR_ARMS) == {"tailor_pci", "popular_genetics"}


def test_the_two_arms_price_different_constructs():
    """If they priced the same thing, carrying both would be redundant."""
    constructs = {a.construct for a in COMPARATOR_ARMS.values()}
    assert len(constructs) == 2
    comparators = {a.comparator for a in COMPARATOR_ARMS.values()}
    assert len(comparators) == 2


def test_tailor_pci_records_that_its_primary_endpoint_failed():
    """Pricing this construct as though the effect were established is the
    error the engine was making. Citing it as the comparator that exists
    is not."""
    a = comparator_for("tailor_pci")
    assert a.primary_endpoint_significant is False
    assert "NEGATIVE ON ITS PRIMARY ENDPOINT" in a.transfer_caveats[0]
    assert "0.43-1.02" in a.transfer_caveats[0]


def test_tailor_pci_carries_no_cost_effectiveness_quantities():
    """None are published in the primary report. Inventing them would be
    the defect this whole module exists to remove."""
    a = comparator_for("tailor_pci")
    assert a.incremental_qaly_per_patient is None
    assert a.incremental_cost_per_patient is None


def test_popular_genetics_carries_its_published_quantities():
    """Per 1,000 subjects: +8.98 QALYs, EUR 725,550.69 saved."""
    a = comparator_for("popular_genetics")
    assert a.incremental_qaly_per_patient == pytest.approx(0.00898)
    assert a.incremental_cost_per_patient == pytest.approx(-725.55)
    assert a.pmid == "34490590"


def test_neither_arm_is_transferable_without_rebasing():
    """The honest state. Both are citable EVIDENCE that a comparator
    exists; neither is a US number ready to book."""
    assert transferable_arms() == []


def test_the_transfer_obstacles_are_named_not_gestured_at():
    """'Not transferable' without saying why is as unhelpful as
    'unresolved'."""
    a = comparator_for("popular_genetics")
    joined = " ".join(a.transfer_caveats)
    assert "price year" in joined
    assert "4%" in joined and "1.5%" in joined
    assert a.jurisdiction == "NL"
    assert a.price_year is None


def test_the_discount_asymmetry_is_flagged_with_its_direction():
    """4% on costs and 1.5% on health favors a strategy whose benefits
    are health and whose savings are cash -- which is this one. Importing
    the figure unchanged would import that advantage."""
    a = comparator_for("popular_genetics")
    assert a.discount_rate_costs == 0.04
    assert a.discount_rate_health == 0.015
    assert any("favors" in c for c in a.transfer_caveats)


def test_us_practice_is_split_so_neither_arm_covers_it():
    """Roughly half of US patients sit in each trial's comparator world,
    which is why one arm cannot stand for the population."""
    assert US_P2Y12_MIX["clopidogrel"] == pytest.approx(0.552)
    assert US_P2Y12_MIX["potent_p2y12"] == pytest.approx(0.448)
    assert sum(US_P2Y12_MIX.values()) == pytest.approx(1.0)


def test_an_unknown_strategy_returns_none():
    assert comparator_for("not_a_strategy") is None


# ── the state it produces downstream ──────────────────────────────────────

def test_identified_ranks_between_absent_and_booked():
    """Strictly better than 'nobody looked' and strictly worse than a
    number. Both are closable; the distinction is how much is known."""
    b = QualificationBlocker.COMPARATOR_IDENTIFIED_NOT_TRANSFERABLE
    assert b.is_closable is True
    assert b is not QualificationBlocker.NO_USUAL_CARE_COMPARATOR


def test_the_surface_now_reports_the_identified_state():
    from econ import health_economics as he
    from econ.qualified_surface import collect
    econ = he.analyze_health_economics(
        findings={"pgx_summary": {"CYP2C19": {"phenotype": "Poor Metabolizer"}}},
        snps_df=None)
    q = collect(economics_result=econ,
                voi_result={"pooled_economics": {"available": True, "cea": {
                    "inmb": -1.0, "incremental_qaly": 0.1,
                    "incremental_cost": 1.0}}})
    blockers = {r.blocker for r in q.results}
    assert QualificationBlocker.COMPARATOR_IDENTIFIED_NOT_TRANSFERABLE in blockers


def test_the_identified_reason_cites_its_pmids():
    """A reader must be able to go and read the comparator."""
    from econ import health_economics as he
    from econ.qualified_surface import collect
    econ = he.analyze_health_economics(findings={}, snps_df=None)
    q = collect(economics_result=econ,
                voi_result={"pooled_economics": {"available": True, "cea": {
                    "inmb": -1.0, "incremental_qaly": 0.1,
                    "incremental_cost": 1.0}}})
    reasons = " ".join(r.reason or "" for r in q.results)
    assert "34490590" in reasons
