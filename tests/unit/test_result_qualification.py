# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Completeness is not qualification.

Three measured defects motivated this: a ΔLY driven entirely by an uncited
`1.5` with no field able to say so; life-years rendered behind a renderer
label reading "NOT genome-attributable"; and PREVENT economics booked at
`confidence: "high"` off a 7.5% CLINICAL treatment threshold reused as an
EPISTEMIC one. In all three every field was non-null.
"""
from __future__ import annotations

import pytest

from econ.result_qualification import (QualifiedInput, QualifiedResult,
                                       ResultQualification, qualify, refused,
                                       summarize, unresolved)

PUB = QualifiedInput("coi_mace", "published", "Kazi 2014", transportable=True)
DER = QualifiedInput("shrinkage", "derived", "internal", transportable=True)
ASS = QualifiedInput("actionable_rrr", "assumption", "no citation")
SYN = QualifiedInput("demo_factor", "synthetic")
UNV = QualifiedInput("prevent_coeffs", "unverified_implementation")
UNDECLARED = QualifiedInput("niederau_rrr", "published", "Niederau 1996")


# ── the central rule ─────────────────────────────────────────────────────

def test_a_result_is_not_qualified_merely_by_being_non_null() -> None:
    """THE HEADLINE. Every field present, nothing said about the inputs."""
    r = qualify("ΔLY", 0.3218)
    assert r.value is not None
    assert r.qualification is ResultQualification.UNRESOLVED
    assert not r.bookable


def test_qualification_cannot_be_asserted_by_a_caller() -> None:
    """A caller who could set it would set it."""
    assert "qualification" not in QualifiedResult.__dataclass_fields__
    with pytest.raises(TypeError):
        QualifiedResult("NMB", 1.0,
                        qualification=ResultQualification.EVIDENCE_QUALIFIED)


def test_the_weakest_input_decides() -> None:
    assert qualify("NMB", 6250.0, (PUB, DER)).qualification is \
        ResultQualification.EVIDENCE_QUALIFIED
    assert qualify("NMB", 6250.0, (PUB, DER, ASS)).qualification is \
        ResultQualification.ASSUMPTION_DRIVEN


def test_the_binding_input_is_named() -> None:
    """The actionable part: which one is holding the result down."""
    r = qualify("NMB", 6250.0, (PUB, ASS))
    assert r.binding_input.name == "actionable_rrr"


# ── the tiers behave as the registry means them to ───────────────────────

def test_an_unverified_implementation_has_its_own_level() -> None:
    """The state AHA PREVENT was in: coefficients possibly perfect, nobody
    able to tell.

    This asserted UNRESOLVED, because the tier had no level of its own.
    It does now, and the distinction is the useful part: UNRESOLVED means an
    input is MISSING and ASSUMPTION_DRIVEN means an input is a STATED GUESS,
    whereas here the inputs are fine and the transcription is unaudited.
    Collapsing the three told a reader to go collect data that was already
    present.
    """
    r = qualify("ΔCost", 546.0, (PUB, UNV))
    assert r.qualification is ResultQualification.UNVERIFIED_IMPLEMENTATION
    assert r.binding_input.name == "prevent_coeffs"
    assert not r.qualification.is_bookable
    # ordered between the two states it used to be confused with
    assert (ResultQualification.LEGACY_UNQUALIFIED.rank
            < ResultQualification.UNVERIFIED_IMPLEMENTATION.rank
            < ResultQualification.ASSUMPTION_DRIVEN.rank)


def test_an_undeclared_transportability_caps_at_partially_supported() -> None:
    """The Niederau problem: published, and a clinically ascertained cohort
    applied to a presymptomatic genomic population."""
    assert UNDECLARED.transportable is None
    assert qualify("NMB", 1.0, (UNDECLARED,)).qualification is \
        ResultQualification.PARTIALLY_SUPPORTED


def test_declaring_transportability_false_is_not_the_same_as_unknown() -> None:
    no = QualifiedInput("x", "published", "s", transportable=False)
    assert no.ceiling is ResultQualification.PARTIALLY_SUPPORTED


def test_a_synthetic_run_caps_every_result_however_good_its_inputs() -> None:
    r = qualify("ΔQALY", 0.12, (PUB, DER), synthetic_run=True)
    assert r.qualification is ResultQualification.SYNTHETIC
    assert not r.bookable, "a fabricated number that can be summed will be"


def test_a_tier_cannot_raise_a_result_above_itself() -> None:
    assert qualify("NMB", 1.0, (SYN, PUB)).qualification is \
        ResultQualification.SYNTHETIC


# ── refused is not unresolved ────────────────────────────────────────────

def test_refused_is_a_policy_statement_not_a_data_gap() -> None:
    r = refused("ΔLY", "no registered survival evidence on this pathway")
    assert r.qualification is ResultQualification.REFUSED
    assert r.qualification is not ResultQualification.UNRESOLVED
    assert r.refused_reason


def test_a_refusal_must_state_a_reason() -> None:
    with pytest.raises(ValueError, match="must state its reason"):
        refused("ΔLY", "   ")


def test_unresolved_carries_no_value_and_no_blame() -> None:
    assert unresolved("ΔLY").qualification is ResultQualification.UNRESOLVED


# ── bookability ──────────────────────────────────────────────────────────

def test_only_sourced_results_may_enter_a_total() -> None:
    bookable = {q for q in ResultQualification if q.is_bookable}
    assert bookable == {ResultQualification.EVIDENCE_QUALIFIED,
                        ResultQualification.PARTIALLY_SUPPORTED}


def test_the_ordering_is_worst_to_best() -> None:
    ranks = [q.rank for q in (
        ResultQualification.REFUSED, ResultQualification.UNRESOLVED,
        ResultQualification.ASSUMPTION_DRIVEN, ResultQualification.SYNTHETIC,
        ResultQualification.PARTIALLY_SUPPORTED,
        ResultQualification.EVIDENCE_QUALIFIED)]
    assert ranks == sorted(ranks) and len(set(ranks)) == 6


# ── the portfolio view ───────────────────────────────────────────────────

def test_the_summary_names_what_is_blocking_what() -> None:
    s = summarize([qualify("ΔLY", 1.0, (PUB, ASS)),
                   qualify("ΔQALY", 2.0, (PUB, ASS)),
                   qualify("NMB", 3.0, (PUB, DER))])
    assert s["n_bookable"] == 1
    assert s["binding_inputs"]["actionable_rrr"] == ["ΔLY", "ΔQALY"]
    assert s["any_evidence_qualified"] is True


def test_the_rule_travels_with_every_serialised_result() -> None:
    d = qualify("NMB", 1.0, (PUB,)).as_dict()
    assert "does not become evidence-qualified" in d["rule"]
