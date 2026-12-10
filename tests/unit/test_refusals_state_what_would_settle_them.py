# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""A refusal is only useful if it says what would end it.

"Unsourced" names a state. It does not tell a reader what measurement to go
find, or let them judge whether the refusal is principled or merely
unfinished. Every remaining blocked pathway now carries a settle-condition
specific enough to act on, and the two that can never be settled say why
rather than pretending to be pending.
"""

import pytest

import tools.coverage_frontier_v5 as f5
from econ.cascade_value import CASCADE_PATHWAYS
from econ.hfe_iron_pathways import HFE_MODEL
from econ.pgx_triggers import ABACAVIR_TRIGGER, THIOPURINE_TRIGGER

_ROWS = {r.economic_benefit_id: r for r in f5.build_ledger().rows}
_BLOCKED = {k: v for k, v in _ROWS.items() if v.blocked_reason}


def test_the_count_of_blocked_pathways_is_what_is_claimed():
    """Seven (eight until the HFE phlebotomy unit price was sourced on 2026-12-03). Stated so a drifting count is visible.

    Nine while the reproductive arm named the missing price of acting instead of booking through it. It names no pricing blocker again
    (2026-11-24, B11): a sourced upper bound for the price of IVF with embryo testing is charged, so the figure it books is a lower bound.
    The row still carries its attribution question, which is a different blocker and is not counted here.
    """
    assert len(_BLOCKED) == 7           # 2026-12-03: the HFE phlebotomy unit price is sourced (CMS PFS CPT 99195), so that pathway is no longer blocked


@pytest.mark.parametrize("bid", sorted(_BLOCKED))
def test_every_blocked_pathway_names_a_reason(bid):
    assert _BLOCKED[bid].blocked_reason.strip()


def test_the_thiopurine_refusal_separates_the_sourced_link_from_the_blocked_one():
    """Partly sourced is not the same as unsourced, and saying 'unsourced'
    of both hides which one to go and find."""
    prov = THIOPURINE_TRIGGER.provenance
    assert "WHAT WOULD SETTLE IT" in prov
    assert "1.6%" in prov and "National Health Interview Survey" in prov
    assert "prevalent patients rather than incident starts" in prov


def test_the_thiopurine_refusal_records_the_figure_it_rejected():
    """A rejected candidate is evidence too: it stops the same inadequate
    source being proposed again as though it were new."""
    prov = THIOPURINE_TRIGGER.provenance
    assert "REJECTED" in prov
    assert "ever-use" in prov


def test_the_abacavir_refusal_requires_a_dated_figure():
    """Abacavir's share of first-line therapy has fallen. An undated
    utilization figure cannot be assessed, so the condition says so."""
    prov = ABACAVIR_TRIGGER.provenance
    assert "WHAT WOULD SETTLE" in prov
    assert "year" in prov.lower()


def test_the_phlebotomy_cost_is_sourced_and_says_what_it_is_and_is_not():
    """A per-session price without a course length is a unit price times an unknown, not a cost: the source text keeps the two apart. The price itself is
    sourced to the CMS Physician Fee Schedule file (CPT 99195, 2026), not to an aggregator."""
    src = HFE_MODEL.phlebotomy_cost_source
    assert HFE_MODEL.phlebotomy_cost == 98.20 and HFE_MODEL.phlebotomy_cost_year == 2026
    assert "99195" in src and "2.94 total relative value units" in src and "33.4009" in src and "Physician Fee Schedule" in src
    assert "INDUCTION_PHLEBOTOMIES" in src and "not a payer's negotiated rate" in src and "never from a fee aggregator" in src


def test_the_cascade_refusal_distinguishes_unfinished_from_unclosable():
    """Three links are research questions. One is not: how many relatives
    this person has is a fact about a family, and a national mean would be
    wrong in a specific direction for every person it is applied to."""
    sc = list(CASCADE_PATHWAYS.values())[0].SETTLE_CONDITIONS
    assert len(sc) == 4
    relatives = sc["expected number of reachable relatives"]
    assert "NOT A POPULATION PARAMETER" in relatives
    assert "settled by the person" in relatives
    for key in ("cascade-testing uptake",
                "P(actionable state | relative carries the variant)",
                "value per actionable relative"):
        assert len(sc[key]) > 100, key


def test_the_cascade_uptake_condition_names_its_denominator():
    """Relatives invited, not relatives tested. Getting that backwards
    inflates uptake by exactly the failure being measured."""
    sc = list(CASCADE_PATHWAYS.values())[0].SETTLE_CONDITIONS
    assert "INVITED" in sc["cascade-testing uptake"]


def test_the_value_per_relative_condition_demands_an_incremental_quantity():
    """Gross value of treating the condition is the standard overstatement."""
    sc = list(CASCADE_PATHWAYS.values())[0].SETTLE_CONDITIONS
    assert "INCREMENTAL" in sc["value per actionable relative"]


def test_the_identity_blocked_refusals_are_not_described_as_pending():
    """DPYD replacement and HLA-B*57:01 replacement are not waiting on a
    parameter. They are wrong in kind, and must not read as unfinished."""
    dpyd = _ROWS["benefit:replace:dpyd_fluoropyrimidine"].blocked_reason
    hla = _ROWS["benefit:replace:hla_b_5701_abacavir"].blocked_reason
    assert "NOT a valid substitute" in dpyd
    assert "NOT a valid substitute" in hla
    assert "TAG PROXY" in hla
