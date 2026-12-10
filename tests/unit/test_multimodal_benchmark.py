# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The benchmark is a proof only if the genome is the control variable.

Six independently-built contexts would demonstrate nothing: six different
people produce six different answers. Every layer here is applied with
`with_modality` to the IMMEDIATELY PRECEDING context, and these tests pin
that, plus the direction requirement the whole exercise exists to satisfy —
stacking modalities must be able to make the answer smaller.
"""
from __future__ import annotations

import importlib
import sys

import pytest

sys.path.insert(0, ".")
mb = importlib.import_module("tools.multimodal_benchmark")

from econ.value_transition import ValueTransition, monotonicity_audit


@pytest.fixture(scope="module")
def rows():
    """The mandate's order: diagnosis before family history."""
    return mb.run_sequence()


@pytest.fixture(scope="module")
def alt_rows():
    """Family history BEFORE diagnosis.

    Needed because the saturation rule makes the mandate order hide the
    family-history row entirely: an ACTIVE diagnosis pins the discovery
    channel to its bound and nothing after it can move that channel. The
    row is correctly inert there, so the withdrawal is only observable when
    family history arrives first.
    """
    return mb.run_sequence(mb.ALT_LAYERS)


# ── the control variable ─────────────────────────────────────────────────

def test_the_genome_is_identical_on_every_row() -> None:
    ctxs = mb.build_contexts()
    assert len({c.genomic_findings for _, c in ctxs}) == 1
    assert len({c.sample_id for _, c in ctxs}) == 1


def test_each_layer_moves_exactly_one_modality() -> None:
    """A layer that moves two modalities makes its row unattributable.
    `build_contexts` raises if this fails; this names it."""
    ctxs = mb.build_contexts()
    for (_, before), (name, after), layer in zip(
            ctxs[:-1], ctxs[1:], mb.LAYERS, strict=True):
        assert before.modality_diff(after) == (layer.modality,), name


def test_layers_are_cumulative_not_independent() -> None:
    ctxs = mb.build_contexts()
    counts = [len(c.present_modalities) for _, c in ctxs]
    assert counts == sorted(counts), "modalities must only accumulate"
    assert counts[0] == 1 and counts[-1] == len(mb.MODALITIES_EXPECTED)


def test_every_context_is_marked_synthetic() -> None:
    assert all(c.is_scenario for _, c in mb.build_contexts())


# ── the direction requirement ────────────────────────────────────────────

def test_the_benchmark_contains_a_reduction(rows) -> None:
    """MORE DATA MUST BE ABLE TO REDUCE VALUE."""
    a = monotonicity_audit([r.transition for r in rows if r.transition])
    assert a["contains_reduction"] is True
    assert a["monotonically_increasing"] is False


def test_the_benchmark_contains_a_retraction(alt_rows) -> None:
    """The hardest direction: a stated figure withdrawn."""
    a = monotonicity_audit([r.transition for r in alt_rows if r.transition])
    assert a["contains_retraction"] is True


def test_a_definitive_fact_can_re_determine_a_withdrawn_magnitude(
        alt_rows) -> None:
    """Retraction is not terminal. Family history withdraws the magnitude;
    a subsequent ACTIVE diagnosis pins the channel to its bound and the
    value becomes statable again — at zero."""
    dx = next(r for r in alt_rows if "DIAGNOSIS" in r.layer)
    assert dx.transition.transition is ValueTransition.VALUE_ESTABLISHED
    assert dx.transition.value_after == 0.0
    assert "re-determined by saturation" in dx.why


def test_the_mandate_order_correctly_shows_no_retraction(rows) -> None:
    """Not a regression. With the diagnosis first, the discovery channel is
    already pinned, so the family-history row genuinely changes nothing."""
    a = monotonicity_audit([r.transition for r in rows if r.transition])
    assert a["contains_retraction"] is False
    assert a["contains_reduction"] is True
    fh = next(r for r in rows if "FAMILY HISTORY" in r.layer)
    assert fh.transition.transition is ValueTransition.UNCHANGED


def test_an_already_known_diagnosis_collapses_the_lead_time(rows) -> None:
    """THE FLAGSHIP ROW. The condition is already known to the care system,
    so there is nothing left for the genome to discover."""
    r = next(r for r in rows if "DIAGNOSIS" in r.layer)
    assert r.transition.transition is ValueTransition.DECREASED
    assert r.transition.value_before == 10.0
    assert r.transition.value_after == 0.0
    assert "lead time" in r.why


def test_family_history_withdraws_the_magnitude_it_cannot_quantify(alt_rows
                                                                   ) -> None:
    """Direction is known; magnitude is not registered. Silently passing
    the previous number through would report the no-family-history answer
    as if it applied here."""
    r = next(r for r in alt_rows if "FAMILY HISTORY" in r.layer)
    assert r.transition.transition is ValueTransition.VALUE_RETRACTED
    assert r.transition.transition.is_bookable_after is False
    assert "UNSTATABLE" in r.why


def test_direction_survives_the_retraction(alt_rows) -> None:
    """A consumer must still learn 'usual care would probably find this
    sooner, and we cannot yet say how much sooner'."""
    r = next(r for r in alt_rows if "FAMILY HISTORY" in r.layer)
    assert "direction known" in r.comparator
    assert "UNSUPPORTED" in r.comparator


# ── state may move without value moving ──────────────────────────────────

def test_labs_change_state_without_changing_economics(rows) -> None:
    """Section 11 permits this explicitly, and it is the common case in a
    repository that refuses to invent effect sizes."""
    r = next(r for r in rows if "LABS" in r.layer)
    assert r.transition.transition is ValueTransition.PATHWAY_RESOLVED
    assert "state changed, economics did not" in r.why_changed
    assert "expression_unresolved" in r.why


def test_medication_makes_the_pgx_decision_current(rows) -> None:
    r = next(r for r in rows if "MEDICATION" in r.layer)
    assert "PGx decision" in r.why and "current" in r.why


def test_reproductive_context_creates_a_partner_testing_decision(rows
                                                                  ) -> None:
    r = next(r for r in rows if r.layer.endswith("partner untested)"))
    assert "partner_testing_indicated" in r.why


def test_partner_negative_reduces_residual_risk(rows) -> None:
    r = rows[-1]
    assert "residual risk" in r.why
    assert "reduced" in r.why.lower()


# ── no survival claim anywhere ───────────────────────────────────────────

def test_no_row_claims_a_life_year(rows) -> None:
    for r in rows:
        assert "no ΔLY" in r.health_effect_status


def test_the_unresolved_state_names_the_test_that_would_resolve_it(rows
                                                                    ) -> None:
    base = rows[0]
    assert any("blood test would resolve" in n for n in base.notes)


def test_the_table_renders(rows) -> None:
    out = mb.render_table(rows)
    assert "WHY RESULT CHANGED" in out and "SYNTHETIC" in out
    assert all(r.layer in out for r in rows)
