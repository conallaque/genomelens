# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""A cost audit must not become a cost.

The reproductive arm prices partner carrier screening from an Australian
study -- AUD 595 per couple at an assumed FX rate -- while every other cost
in this engine is US Medicare. CPT 81220 (CFTR gene common variants) pays
$556.60 on the 2025 Clinical Laboratory Fee Schedule, about 44% more.

Direction is what makes this worth recording. Partner screening is a
DECISION COST, so understating it OVERSTATES net benefit: a non-US cost
inside a US-perspective model biases the arm in the favorable direction.

The cross-check component therefore has to be visible and must not be
summed. A cross-check that inflates the total it was added to measure is
worse than no cross-check, which is what these tests pin.
"""

import pytest

from econ.reproductive_canonical import (_CROSSCHECK_LABELS, CFTR_RECORD,
                                         EvidenceTier)

_BY_LABEL = {c.label: c for c in CFTR_RECORD.decision_costs}
_XCHECK = "partner_carrier_screening_us_crosscheck"


def test_the_us_crosscheck_exists_and_is_sourced():
    c = _BY_LABEL[_XCHECK]
    assert c.one_time_usd == 556.60
    assert c.currency_year == 2025
    assert c.jurisdiction == "US"
    assert c.tier is EvidenceTier.PUBLISHED_LIST_PRICE
    assert "CMS-CLFS-2025:81220" in c.source_ids


def test_the_priced_component_is_a_different_jurisdiction():
    """The mismatch being measured. If these ever agree, the cross-check has
    served its purpose and should be revisited rather than kept for show."""
    priced = _BY_LABEL["partner_carrier_screening"]
    assert priced.jurisdiction == "Australia"
    assert _BY_LABEL[_XCHECK].jurisdiction == "US"
    assert _BY_LABEL[_XCHECK].one_time_usd > priced.one_time_usd


def test_the_crosscheck_is_excluded_from_the_decision_cost():
    """THE FAILURE THIS PREVENTS: paying twice for one resource because an
    audit line was summed with the charges it audits."""
    assert _XCHECK in _CROSSCHECK_LABELS
    charged = sum(c.one_time_usd or 0.0
                  for c in CFTR_RECORD.decision_costs
                  if c.label not in _CROSSCHECK_LABELS)
    total = sum(c.one_time_usd or 0.0 for c in CFTR_RECORD.decision_costs)
    assert total > charged
    # the typed amounts: AUD 595 at the G.5A 2023 rate (395.32; it was 386.75 at an assumed 0.65) and the $400 counseling
    assert charged == pytest.approx(395.32 + 400.0, abs=0.01)


def test_the_crosscheck_names_the_direction_of_the_bias():
    """Understating a decision cost overstates net benefit. A mismatch
    recorded without its direction cannot be acted on."""
    notes = _BY_LABEL[_XCHECK].notes
    assert "OVERSTATES net benefit" in notes
    assert "NOT A SECOND CHARGE" in notes


def test_the_counselling_cost_is_still_marked_an_assumption():
    """Unsourced and labeled so. Adding a sourced neighbor must not make
    an unsourced component look sourced by association."""
    assert _BY_LABEL["genetic_counselling"].tier is EvidenceTier.ASSUMPTION
    assert _BY_LABEL["genetic_counselling"].source_ids == ()


def test_the_gap_that_ran_the_other_way_is_closed_and_the_cost_of_acting_is_charged():
    """IVF/PGT was MISSING and omitting it OVERSTATED benefit, opposite to the cost gaps. Since 2026-11-24 (B11) it is a sourced upper bound charged per averting episode, in
    `acting_costs` and not in `decision_costs` (it is not a cost of offering the screen), so no placeholder remains beside it and no cost gap pushes the arm the other way."""
    assert "reproductive_intervention_ivf_pgt" not in _BY_LABEL
    (acting,) = CFTR_RECORD.acting_costs
    assert acting.label == "reproductive_intervention_ivf_pgt" and acting.is_known and acting.tier is EvidenceTier.DERIVED_FROM_PUBLISHED
    assert acting.jurisdiction == "US" and "UPPER BOUND" in acting.notes and "LOWER BOUND" in acting.notes


def test_every_charged_component_carries_a_jurisdiction_or_says_it_cannot():
    """A cost with no country in a multi-jurisdiction model is unauditable."""
    for c in CFTR_RECORD.decision_costs:
        if c.label in _CROSSCHECK_LABELS or not c.is_known:
            continue
        assert c.jurisdiction or c.tier is EvidenceTier.ASSUMPTION, c.label
