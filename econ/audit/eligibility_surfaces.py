# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Which code may decide that dollars are bookable. Answer by design: one place, `econ/qualification/gateway.py`
(in production only its pathway classes are used; see that module).

GenomeLens grew four independent eligibility surfaces, one per modality
family, and that is a structural hazard rather than duplication for its own
sake: a modality with its own eligibility logic gets its own loopholes. The
small-variant route enforces identity BEFORE actionability. Nothing forced the
PGx route to do the same, and DPYD was living proof -- economic parameters
declared with a published source, a named pathway in the frontier, exchanged
rsID labels, and no gate in between.

CLASSIFICATION.

    EconEligibility.resolve         MIGRATE
        Same rule set as the gateway and reached first by the carrier
        production path. Retained because it is widely wired and its ordering
        is correct; `test_gateway_and_econ_eligibility_agree` pins the two to
        the same answers so they cannot drift.

    econ.audit.pgx_value.resolve_pgx_value     WRAPPER_ONLY
        Now delegates to `econ.gateway.resolve_economic_pathway` and computes
        nothing. Kept for its return shape.

    core.hla_state ... may_carry_value      RETIRE (as economic permission)
        Reinterpreted as a CLINICAL statement: whether the consequence
        category is the kind that could ever change management. Renaming it
        would break callers, so the meaning is pinned by
        `test_modality_booleans_are_clinical_not_economic`.

    *Resolution.may_carry_value             RETIRE (as economic permission)
        On `MitoResolution`, `RepeatResolution`, `PrsResolution` and
        `NoncodingResolution` these are clinical thresholds -- heteroplasmy
        above a threshold, a repeat count clear of its confidence interval, a
        PRS crossing a decision threshold. None is an economic verdict, and
        each modality's `economic_modeling` axis is UNSUPPORTED anyway, so
        the gateway refuses them at the capability gate regardless.

THE INVARIANT: a modality decides WHAT biological finding exists. Only the
gateway decides whether it may be valued.
"""
from __future__ import annotations
# Restructure Phase 5: `econ.eligibility_surfaces` (the old name) is an alias of this module; registering it before anything else
# runs keeps an import of the old name that happens while this module loads (an import cycle) working as before.
import sys as _sys  # noqa: E402
if __name__ != "__main__":   # run as a script, it stays a separate copy, as before
    _sys.modules["econ.eligibility_surfaces"] = _sys.modules[__name__]
    setattr(_sys.modules["econ"], "eligibility_surfaces", _sys.modules[__name__])

from dataclasses import dataclass
from enum import Enum


class SurfaceDisposition(Enum):
    MIGRATE = "migrate"
    WRAPPER_ONLY = "wrapper_only"
    RETIRE = "retire"


@dataclass(frozen=True)
class EligibilitySurface:
    locator: str
    disposition: SurfaceDisposition
    decides_economics: bool
    """Whether this surface may still answer 'dollars are bookable'. True for
    exactly one entry."""

    reinterpreted_as: str = ""
    pinned_by: str = ""
    note: str = ""


SURFACES: tuple[EligibilitySurface, ...] = (
    EligibilitySurface(
        "econ.gateway.resolve_economic_pathway",
        SurfaceDisposition.MIGRATE, decides_economics=True,
        pinned_by="tests/unit/test_economic_gateway.py",
        note="THE gateway. Owns capability, identity, evidence, clinical "
             "state, actionability, ownership, context, parameter fit and "
             "the duplicate check, in that order."),
    EligibilitySurface(
        "econ.pathway.EconEligibility.resolve",
        SurfaceDisposition.MIGRATE, decides_economics=False,
        pinned_by="test_gateway_and_econ_eligibility_agree",
        note="Same rules, reached first by the carrier path. Pinned to the "
             "gateway's answers rather than deleted, because deleting it "
             "would rewrite the carrier route in the same commit that "
             "introduces the gateway."),
    EligibilitySurface(
        "econ.audit.pgx_value.resolve_pgx_value",
        SurfaceDisposition.WRAPPER_ONLY, decides_economics=False,
        pinned_by="test_pgx_surface_delegates_to_the_gateway",
        note="Delegates; returns the gateway's verdict translated."),
    EligibilitySurface(
        "core.hla_state.HlaConsequence.may_carry_individual_health_value",
        SurfaceDisposition.RETIRE, decides_economics=False,
        reinterpreted_as="clinical: is this consequence category the kind "
                         "that could ever change management",
        pinned_by="test_modality_booleans_are_clinical_not_economic"),
    EligibilitySurface(
        "core.modality_resolvers.MitoResolution.may_carry_value",
        SurfaceDisposition.RETIRE, decides_economics=False,
        reinterpreted_as="clinical: heteroplasmy above the stated threshold "
                         "with a declared management change",
        pinned_by="test_modality_booleans_are_clinical_not_economic"),
    EligibilitySurface(
        "core.modality_resolvers.RepeatResolution.may_carry_value",
        SurfaceDisposition.RETIRE, decides_economics=False,
        reinterpreted_as="clinical: a repeat count clear of its confidence "
                         "interval against the pathogenic threshold",
        pinned_by="test_modality_booleans_are_clinical_not_economic"),
    EligibilitySurface(
        "core.modality_resolvers.PrsResolution.may_carry_value",
        SurfaceDisposition.RETIRE, decides_economics=False,
        reinterpreted_as="clinical: an absolute risk crossing a named "
                         "decision threshold with a changed intervention",
        pinned_by="test_modality_booleans_are_clinical_not_economic"),
    EligibilitySurface(
        "core.modality_resolvers.NoncodingResolution.may_carry_value",
        SurfaceDisposition.RETIRE, decides_economics=False,
        reinterpreted_as="clinical: an authoritative pathogenic "
                         "classification or stated experimental support",
        pinned_by="test_modality_booleans_are_clinical_not_economic"),
)


def audit() -> list[str]:
    """Exactly one surface may decide economics, and each retired one must
    say what it now means."""
    problems: list[str] = []
    deciders = [s for s in SURFACES if s.decides_economics]
    if len(deciders) != 1:
        problems.append(
            f"{len(deciders)} surfaces claim to decide economics; there must "
            f"be exactly one: {[s.locator for s in deciders]}")
    for s in SURFACES:
        if s.disposition is SurfaceDisposition.RETIRE and not s.reinterpreted_as:
            problems.append(
                f"{s.locator} is retired as an economic surface without "
                f"saying what it now means")
        if not s.pinned_by:
            problems.append(f"{s.locator} is not pinned by a test")
    return problems


def table() -> list[dict]:
    return [{"locator": s.locator, "disposition": s.disposition.value,
             "decides_economics": s.decides_economics,
             "reinterpreted_as": s.reinterpreted_as,
             "pinned_by": s.pinned_by} for s in SURFACES]
