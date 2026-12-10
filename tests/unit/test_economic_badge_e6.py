# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""External review, 2026-11-24 (Lane E, P2): a badge does not repeat its own qualification.

The economics printed "REFUSED · REFUSED": the badge adds the qualification where the state does not already say it, and for a refused result the
state and the qualification are the same word. Synthetic entities only."""
from __future__ import annotations

from types import SimpleNamespace

from report.pages.economics.categories import economic_category_badge


def _ent(state, qualification):
    return SimpleNamespace(state=state, qualification=qualification)


def test_a_refused_result_is_badged_refused_once():
    assert economic_category_badge(_ent("REFUSED", "refused")) == "REFUSED"


def test_a_state_that_does_not_say_the_qualification_still_gets_it():
    assert economic_category_badge(_ent("INFORMATION_ONLY", "unresolved")) == "INFORMATION ONLY · UNRESOLVED"
    assert economic_category_badge(_ent("QUALIFIED", "evidence_qualified")) == "EVIDENCE-QUALIFIED"
    assert economic_category_badge(_ent("TRUE_ZERO", "evidence_qualified")) == "EVIDENCE-QUALIFIED · TRUE ZERO"
    assert economic_category_badge(_ent("UNRESOLVED", "")) == "UNRESOLVED" and economic_category_badge(None) == ""
