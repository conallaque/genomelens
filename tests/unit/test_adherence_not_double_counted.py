# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""An intention-to-treat effect already contains non-adherence.

`ADHERENCE_BY_COI_KEY` multiplies each condition's relative risk reduction by a
real-world adherence figure, on the stated ground that a trial effect is
per-protocol efficacy. That is true of most of this registry and was false of
one entry: `actionable_rrr_t2d` is the Diabetes Prevention Program's 58%
reduction *versus placebo* — measured across everyone randomized, adherent or
not — and `adherence_lifestyle` (0.35) is derived from the same trial's own
lifestyle arm. Both cite PMID:11832527. Multiplying them charged the identical
shortfall twice and cut a real-world effect to 0.203.
"""

import pytest

from econ.engine import (ADHERENCE_BY_COI_KEY, EFFECT_ALREADY_NET_OF_ADHERENCE,
                         adherence_citation_collisions, adherence_for)
from econ.params import PARAMS
from econ.value_of_information import _RRR_PARAM_FOR_COI


def test_the_t2d_effect_is_not_discounted_for_adherence_twice():
    assert adherence_for("T2D") == 1.0
    effective = PARAMS["actionable_rrr_t2d"].value * adherence_for("T2D")
    assert effective == pytest.approx(0.58), (
        "the DPP effect is already an as-randomized figure; a further "
        f"multiplier would return it to {0.58 * 0.35:.3f}")


def test_the_exemption_is_justified_by_a_shared_citation_not_by_preference():
    """The exemption must rest on evidence, not on the answer it produces.

    What licenses it is that both parameters cite the same trial AND the
    adherence note describes the arm that produced the effect. Asserted so the
    exemption cannot survive the evidence changing underneath it.
    """
    effect, adherence = PARAMS["actionable_rrr_t2d"], PARAMS["adherence_lifestyle"]
    assert effect.citation == adherence.citation
    assert "11832527" in effect.citation
    assert "versus placebo" in (effect.note or "")
    assert "lifestyle arm" in (adherence.note or "")
    assert "T2D" in EFFECT_ALREADY_NET_OF_ADHERENCE
    assert "11832527" in EFFECT_ALREADY_NET_OF_ADHERENCE["T2D"]


def test_no_other_condition_pairs_an_effect_with_its_own_trials_adherence():
    """The ratchet. `double_counting.py` checks only the credit direction, so
    this pairing passed every existing gate for as long as it existed."""
    assert adherence_citation_collisions() == []


def test_the_collision_check_can_actually_fire(monkeypatch):
    """Positive control: point a mapped condition's adherence term at its own
    effect's citation and the check must notice."""
    import econ.engine as eng

    monkeypatch.setitem(_RRR_PARAM_FOR_COI, "Depression", "actionable_rrr_t2d")
    monkeypatch.setitem(eng.ADHERENCE_BY_COI_KEY, "Depression",
                        "adherence_lifestyle")
    found = eng.adherence_citation_collisions()
    assert any("Depression" in f for f in found), found


def test_every_other_condition_still_carries_its_adherence_discount():
    """The fix must be surgical. Exempting the whole map would turn a double
    discount into no discount at all, which overstates every other benefit."""
    for coi_key in ADHERENCE_BY_COI_KEY:
        if coi_key in EFFECT_ALREADY_NET_OF_ADHERENCE:
            continue
        assert adherence_for(coi_key) < 1.0, coi_key


def test_an_unmapped_condition_still_falls_back_rather_than_being_exempt():
    """Unmapped and exempt are different states and must not converge: a gap
    in the map should read as a gap, not as perfect adherence."""
    assert adherence_for("NotAConditionInTheMap") == \
        pytest.approx(PARAMS["adherence_default"].value)
    assert adherence_for("NotAConditionInTheMap") < 1.0
