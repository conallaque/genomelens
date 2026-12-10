# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Verifying the risk equation would not license the economics.

The PREVENT economics were three multiplications on one line. Read quickly
that is arithmetic; it is actually six stacked claims, four of which are
not about PREVENT at all. This chain makes each one a link that carries its
own provenance, so "the equation checks out" cannot be mistaken for "the
dollar checks out".
"""
from __future__ import annotations

import pytest

from econ.prevent_chain import (ABSOLUTE_RISK_REDUCTION, CHAIN,
                                INTERVENTION_ELIGIBILITY, RISK_EQUATION,
                                RISK_RECLASSIFICATION, ChainLink,
                                ProvenanceChain, prevent_chain)
from econ.result_qualification import QualifiedInput, ResultQualification


def _link(name):
    return next(l for l in prevent_chain().links if l.name == name)


# ── the chain is complete and ordered ────────────────────────────────────

def test_the_chain_covers_every_declared_link() -> None:
    assert tuple(l.name for l in prevent_chain().links) == CHAIN


def test_every_link_states_what_it_adds() -> None:
    """A link with neither an assumption nor a blocking reason is a link
    nobody examined."""
    for l in prevent_chain().links:
        assert l.assumption or l.blocked_reason, l.name
        assert l.uncertainty, l.name


# ── the weakest link decides ─────────────────────────────────────────────

def test_the_endpoint_is_the_weakest_link_not_the_best() -> None:
    """Now demonstrated on the real chain rather than a constructed one.

    `risk_equation` is EVIDENCE_QUALIFIED — 40/40 coefficients verified
    against Khan et al.'s supplemental Table S12.A. The chain is still not
    bookable, and the link that blocks it is three positions downstream.
    Verifying the science did not verify the dollars.
    """
    ch = prevent_chain()
    eq = next(l for l in ch.links if l.name == RISK_EQUATION)
    assert eq.qualification is ResultQualification.EVIDENCE_QUALIFIED
    assert ch.weakest.name == RISK_RECLASSIFICATION
    assert ch.endpoint_qualification is ResultQualification.UNRESOLVED
    assert not ch.bookable


def test_a_strong_link_cannot_lift_a_weak_chain() -> None:
    good = QualifiedInput("x", "published", "s", transportable=True)
    ch = ProvenanceChain("t", (
        ChainLink("a", "d", inputs=(good,), assumption="x", uncertainty="u"),
        ChainLink("b", "d", assumption="x", uncertainty="u",
                  blocked_reason="not established"),
    ))
    assert ch.endpoint_qualification is ResultQualification.REFUSED


def test_an_all_published_chain_is_bookable() -> None:
    """The gate must be passable or it proves nothing."""
    good = QualifiedInput("x", "published", "s", transportable=True)
    ch = ProvenanceChain("t", tuple(
        ChainLink(n, "d", inputs=(good,), assumption="x", uncertainty="u")
        for n in ("a", "b")))
    assert ch.endpoint_qualification is ResultQualification.EVIDENCE_QUALIFIED
    assert ch.bookable


# ── the point: verifying PREVENT would not be enough ─────────────────────

def test_three_links_would_remain_unverified_after_prevent_is_verified(
) -> None:
    """THE HEADLINE. If the coefficients were confirmed tomorrow, the
    economics would still not be evidence-qualified — reclassification
    yield, the eligibility threshold and the ARR composition are separate
    claims."""
    still_blocked = [l.name for l in prevent_chain().links
                     if l.name != RISK_EQUATION
                     and not l.qualification.is_bookable]
    assert set(still_blocked) == {RISK_RECLASSIFICATION,
                                  INTERVENTION_ELIGIBILITY,
                                  ABSOLUTE_RISK_REDUCTION}


def test_the_risk_equation_link_cites_the_primary_source() -> None:
    """This link was blocked on "transcribed from preventr, so it cannot be
    checked against its own citation". It is not blocked any more, and the
    thing that unblocked it has to be named in the artifact, not only in a
    commit message."""
    eq = _link(RISK_EQUATION)
    assert eq.blocked_reason == "", "no longer blocked"
    src = " ".join(i.source for i in eq.inputs)
    assert "Khan" in src and "S12.A" in src
    assert "preventr" not in src, "the superseded lineage is not the citation"
    assert {i.tier for i in eq.inputs} == {"published"}


def test_verifying_the_equation_did_not_widen_its_applicability() -> None:
    """The link carries a verified coefficient set AND an unretired
    assumption. A verified equation fitted on 30-79-year-olds is still
    only verified for them, and this repository does not enforce the
    biomarker bounds at all."""
    a = _link(RISK_EQUATION).assumption
    assert "30-79" in a and "only at the call site" in a


def test_the_eligibility_link_flags_the_threshold_misuse() -> None:
    """7.5% is a clinical treatment threshold; it was also used as an
    epistemic confidence label, which does not follow."""
    a = _link(INTERVENTION_ELIGIBILITY).assumption
    assert "CONFIDENCE label" in a and "does not follow" in a


def test_the_treatment_effect_link_flags_the_conditional_effect_claim(
) -> None:
    from econ.prevent_chain import TREATMENT_EFFECT
    assert "AT THIS RISK LEVEL" in _link(TREATMENT_EFFECT).assumption


def test_the_cost_link_flags_incremental_versus_total() -> None:
    from econ.prevent_chain import COST_EFFECT
    assert "INCREMENTAL" in _link(COST_EFFECT).assumption


# ── registry-backed links really read the registry ───────────────────────

def test_the_registered_links_carry_their_real_tier() -> None:
    from econ.prevent_chain import COST_EFFECT, QALY_EFFECT, TREATMENT_EFFECT
    for name in (TREATMENT_EFFECT, QALY_EFFECT, COST_EFFECT):
        tiers = {i.tier for i in _link(name).inputs}
        assert tiers and tiers != {"missing"}, f"{name} reads no registry"


def test_the_chain_rule_travels_with_the_serialisation() -> None:
    d = prevent_chain().as_dict()
    assert "worth its weakest link" in d["rule"]
    assert d["bookable"] is False
    assert d["weakest_link"] == RISK_RECLASSIFICATION
    assert len(d["unverified_links"]) == 3, (
        "was 4; risk_equation left the set when it was verified and the "
        "other three did not move, which is the point")
