# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The research registry documents; it must never promote.

The failure this guards against is specific and has already happened
once in this codebase: a ledger that recorded evidence drifted out of
contact with the surface it described, so it documented a system that
no longer existed. The tests below bind the registry to the gate
vocabulary and bind every absence to a protocol someone can disagree
with.
"""
from __future__ import annotations

import pathlib
import re

import pytest

from econ import blocked_pathway_research as bpr
from econ.blocked_pathway_research import SearchOutcome
from econ.validation_profile import PATHWAYS, profile_for


def test_registry_covers_exactly_the_gate_vocabulary():
    """A pathway the gates do not know is a pathway nothing consumes."""
    assert set(bpr.RESEARCH) == set(PATHWAYS)


def test_every_pathway_carries_a_question():
    for name, entry in bpr.RESEARCH.items():
        assert entry.question.strip(), name


def test_priorities_are_a_permutation_of_one_through_eight():
    assert sorted(e.priority for e in bpr.RESEARCH.values()) == list(range(1, 9))


def test_no_absence_is_recorded_without_a_falsifiable_protocol():
    """The central invariant. An absence is the strongest claim here."""
    assert bpr.unfalsifiable_absences() == ()


def test_record_ids_are_unique_across_the_registry():
    seen: list[str] = []
    for entry in bpr.RESEARCH.values():
        seen.extend(entry.record_ids)
    assert len(seen) == len(set(seen)), "duplicate record id"


def test_every_record_id_resolves():
    for rid in bpr.all_record_ids():
        assert bpr.record(rid) is not None, rid


def test_the_registry_holds_no_effect_magnitude():
    """`intervention_effect` is the single authority for what a model
    consumes. A float here would be a second one."""
    for entry in bpr.RESEARCH.values():
        for c in entry.effect_citations + entry.other_citations:
            assert not hasattr(c, "rrr")
            assert isinstance(c.estimate, str)


def test_the_registry_does_not_import_the_gate_modules():
    """One-way coupling, enforced at the import boundary.

    A gate may cite a research record. Research may not read a gate:
    that direction is how "found a paper" starts deciding outcomes.
    """
    src = pathlib.Path("econ/research/blocked_pathway_research.py").read_text()
    for forbidden in ("intervention_effect", "comparator_admissibility",
                      "validation_profile", "precision_gate",
                      "multi_outcome", "attribution_decision"):
        assert f"import {forbidden}" not in src, forbidden


def test_gate_citations_resolve_to_real_records():
    """Becomes binding as gates start citing. Empty today, not vacuous:
    it fails the moment a gate cites an id that does not exist."""
    cited: set[str] = set()
    from tools.dev.econ_sources import econ_module_files
    for path in econ_module_files():
        if path.name == "blocked_pathway_research.py":
            continue
        for m in re.finditer(r'research_id\s*=\s*"([^"]+)"', path.read_text()):
            cited.add(m.group(1))
    unresolved = {c for c in cited if bpr.record(c) is None}
    assert not unresolved, f"gate cites missing research record: {unresolved}"


@pytest.mark.parametrize("name", sorted(bpr.RESEARCH))
def test_unblocking_requires_an_independently_recorded_gate_pass(name):
    """Research alone cannot unblock a pathway.

    This is the over-claim guard. The closest pathway in the portfolio
    sits at four of six gates, and a found price year is a REBASABLE
    axis -- an input to rebasing, not the rebasing itself.
    """
    entry = bpr.RESEARCH[name]
    if entry.blocked_after_research:
        return
    assert profile_for(name).headline_eligible, (
        f"{name} marked unblocked but its gate profile does not pass")


def test_found_non_qualifying_is_not_treated_as_a_closable_gap():
    assert not SearchOutcome.FOUND_NON_QUALIFYING.is_a_closable_gap
    assert not SearchOutcome.FOUND_QUALIFYING.is_a_closable_gap
    assert SearchOutcome.NOT_FOUND.is_a_closable_gap
    assert SearchOutcome.NOT_SEARCHED.is_a_closable_gap
