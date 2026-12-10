# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The 784-id census, pinned — and the reason not to convert all of them.

The identity-drift audit's headline was "784 distinct benefit ids, 762
declaring no mechanism". Read as a defect count, that invites the wrong fix:
declare a mechanism for 762 ids. These tests exist to hold the opposite line.

750 of the ids are one enumerated family, `benefit:{context}:{state}`, and
150 of those carry a state that cannot denote a benefit at all — an absent
finding, a blocked identity, an unresolved call. Giving those an economic
mechanism would not repair a gap; it would assert that this repository can
price the absence of a finding.

What the mechanism system must cover is the ids an economic surface actually
books. That set is 13, and all 13 declare one.
"""
from __future__ import annotations

import pytest

from tools.classify_benefit_ids import (NON_ECONOMIC_STATES,
                                        combinatorial_family, econ_surfaces,
                                        literal_ids)


@pytest.fixture(scope="module")
def census() -> dict:
    ids = combinatorial_family()
    for bid, meta in literal_ids().items():
        ids.setdefault(bid, meta)
    return ids


# ── the census is enumerated, not sampled ────────────────────────────────

def test_the_combinatorial_family_is_a_closed_product() -> None:
    """50 clinical contexts x 15 clinical states, exhaustively. The audit's
    first pass sampled 16 ids and missed 768; an f-string over two closed
    vocabularies can be enumerated instead of sampled."""
    from core.clinical_state import ClinicalState
    from risk.carrier_clinical import CLINICAL_CONTEXTS
    fam = combinatorial_family()
    assert len(fam) == len(CLINICAL_CONTEXTS) * len(list(ClinicalState))
    assert len(fam) == 780                                    # 52 clinical contexts (two more with the MSUD founder rows, 2026-11-28) times 15 states


def test_the_census_totals_what_the_audit_reported() -> None:
    ids = combinatorial_family()
    ids.update({k: v for k, v in literal_ids().items() if k not in ids})
    assert len(ids) >= 784, (
        f"the audit found 784; a census below that has lost a producer "
        f"({len(ids)})")


# ── the surface enumeration cannot pass vacuously ────────────────────────

def test_the_economic_surface_scan_finds_something() -> None:
    """The guard this repository learned to write the hard way: an audit
    helper that silently returns nothing makes every downstream count
    clean. `dir()` on an Enum returning only member names already cost one
    vacuously-passing audit here."""
    surfaces = econ_surfaces()
    assert len(surfaces) >= 13, surfaces
    assert all(m for m in surfaces.values()), (
        f"an economic id with no mechanism: {surfaces}")


# ── the actual obligation, and its size ──────────────────────────────────

def test_every_economic_id_declares_a_mechanism(census) -> None:
    econ = econ_surfaces()
    undeclared = sorted(b for b, m in econ.items() if not m)
    assert undeclared == [], undeclared


def test_the_mechanism_obligation_is_thirteen_ids_not_seven_hundred(census
                                                                    ) -> None:
    """If this number grows, a new economic surface appeared and needs a
    mechanism. If it shrinks, one was removed. Either way it is a
    deliberate change, which is the point of pinning it.

    It has already earned its keep: pinned at 8, it failed the moment six
    secondary PGx ids were declared (five distinct — CYP2C9 and VKORC1
    share the warfarin id), which is exactly the notification wanted.
    """
    assert len(econ_surfaces()) == 13


# ── what must NOT be forced into the mechanism system ────────────────────

@pytest.mark.parametrize("state", sorted(NON_ECONOMIC_STATES))
def test_a_non_benefit_state_is_never_economic(state, census) -> None:
    """`not_observed`, `identity_blocked` and `uncertain` describe the
    absence or refusal of a finding. None can carry a treatment effect, so
    none can carry a dollar."""
    econ = set(econ_surfaces())
    matching = [b for b, m in census.items() if m["state"] == state]
    assert len(matching) == 52, "one per clinical context"
    assert not (set(matching) & econ), "priced the absence of a finding"


def test_an_alias_is_not_a_second_economic_benefit() -> None:
    """The four PGx decisions carry nine ids. Counting them as nine
    benefits is the cross-surface double-booking this tranche guarded."""
    from econ.benefit_identity import ALIAS_OF, decision_for
    assert len(ALIAS_OF) == 9, "nine ids across three surfaces"
    assert len({decision_for(b) for b in ALIAS_OF}) == 4, (
        "collapsing to four decisions is what stops nine bookings")
    for alias, decision in ALIAS_OF.items():
        assert decision_for(alias) == decision
    # and an id with no alias is its own decision, not silently remapped
    assert decision_for("benefit:lipid:ldl_lowering_management") == (
        "benefit:lipid:ldl_lowering_management")


def test_test_only_ids_are_not_counted_as_live(census) -> None:
    """`benefit:t:*` fixtures must never inflate the live surface."""
    live = {b for b, m in census.items() if m["reach"] == "live_production"}
    assert not [b for b in live if b.startswith("benefit:t:")]
    assert not [b for b in live if b.startswith("benefit:test:")]
