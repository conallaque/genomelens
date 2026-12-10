# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""What a number is worth believing, carried with the number.

THE RULE THIS MODULE EXISTS TO ENFORCE, stated before anything else:

    A result does not become evidence-qualified because all of its fields
    are non-null.

Completeness is a property of the arithmetic; qualification is a property of
the inputs. Conflating them is how this repository produced its worst
numbers. Three measured instances, all found in the last two passes:

  * `run_markov` returned a life-year difference driven entirely by
    `excess_mortality_rr = 1.5` — an uncited function default in no registry
    — and the result carried no field that could say so. Every value was
    non-null and the number was worthless.
  * `econ/markov.py` rendered life-years into report.html behind a renderer
    LABEL reading "NOT genome-attributable". Prose, enforced by nothing.
  * the AHA PREVENT path booked dollars and QALYs from 40 coefficients
    transcribed from a third-party package rather than the paper they cite,
    at `confidence: "high"` whenever the risk exceeded 7.5% — a CLINICAL
    treatment threshold reused as an EPISTEMIC one, so a higher-risk
    patient's estimate was labeled more trustworthy than a lower-risk
    patient's, which does not follow.

So qualification is computed from the WEAKEST input, never from the presence
of outputs, and `QualifiedResult` has no constructor that lets a caller
assert a level directly.
"""
from __future__ import annotations
# Restructure Phase 5: `econ.result_qualification` (the old name) is an alias of this module; registering it before anything else
# runs keeps an import of the old name that happens while this module loads (an import cycle) working as before.
import sys as _sys  # noqa: E402
if __name__ != "__main__":   # run as a script, it stays a separate copy, as before
    _sys.modules["econ.result_qualification"] = _sys.modules[__name__]
    setattr(_sys.modules["econ"], "result_qualification", _sys.modules[__name__])

from dataclasses import dataclass, field
from enum import Enum


class ResultQualification(Enum):
    """How much a number is worth believing. Ordered worst to best."""

    REFUSED = "refused"
    """Deliberately not computed. A policy statement about evidence, not a
    gap in the data — and distinct from UNRESOLVED for exactly that reason."""

    UNRESOLVED = "unresolved"
    """An input is missing. Collectable in principle."""

    ASSUMPTION_DRIVEN = "assumption_driven"
    """Computed, but a load-bearing input is a stated guess."""

    SYNTHETIC = "synthetic"
    """Computed from explicitly fabricated inputs. Legitimate for
    demonstration and model testing; never a claim about a person."""

    LEGACY_UNQUALIFIED = "legacy_unqualified"
    """Computed by a path that predates the identity contract.

    Specifically: a row whose benefit identity was resolved by a DISPLAY
    STRING rather than a declared benefit id. The arithmetic may be fine;
    what is missing is the guarantee that this row is not the same clinical
    action as another row spelled differently. `econ/cross_modal.py` records
    that exact failure costing $1,560, so a row in this state cannot be
    trusted not to double-book and must not be booked as though it could."""

    UNVERIFIED_IMPLEMENTATION = "unverified_implementation"
    """Sourced and attributed, but the CODE implementing it has never been
    checked against the source it cites.

    Distinct from UNRESOLVED, which means an input is missing, and from
    ASSUMPTION_DRIVEN, which means an input is a stated guess. Here the
    inputs are fine and the transcription is unaudited -- the state AHA
    PREVENT was in before its 40 coefficients were verified against Khan
    et al.'s supplemental Table S12.A. Ranked below ASSUMPTION_DRIVEN
    deliberately: a declared guess is at least visible, while an unchecked
    implementation looks identical to a correct one from the inside."""

    PARTIALLY_SUPPORTED = "partially_supported"
    """Every input is sourced, but at least one transports badly, is
    ascertainment-prone, or carries an unverified implementation."""

    EVIDENCE_QUALIFIED = "evidence_qualified"
    """Every input is published or derived, attributed, and applicable."""

    @property
    def rank(self) -> int:
        return _RANK[self]

    @property
    def is_bookable(self) -> bool:
        """Whether this may enter a headline total.

        SYNTHETIC is excluded even though it is computed: a fabricated
        number that can be summed will eventually be summed.
        """
        return self in (ResultQualification.EVIDENCE_QUALIFIED,
                        ResultQualification.PARTIALLY_SUPPORTED)

    @property
    def is_a_claim_about_a_person(self) -> bool:
        return self.is_bookable or self is \
            ResultQualification.ASSUMPTION_DRIVEN


_RANK = {ResultQualification.REFUSED: 0,
         ResultQualification.UNRESOLVED: 1,
         ResultQualification.LEGACY_UNQUALIFIED: 2,
         ResultQualification.UNVERIFIED_IMPLEMENTATION: 3,
         ResultQualification.ASSUMPTION_DRIVEN: 4,
         ResultQualification.SYNTHETIC: 5,
         ResultQualification.PARTIALLY_SUPPORTED: 6,
         ResultQualification.EVIDENCE_QUALIFIED: 7}

#: Provenance tiers, as used by `econ/params.py` and
#: `econ/survival_evidence.py`, mapped to the best qualification they can
#: support. A tier cannot RAISE a result above itself.
TIER_CEILING = {
    "published": ResultQualification.EVIDENCE_QUALIFIED,
    "derived": ResultQualification.EVIDENCE_QUALIFIED,
    "definitional": ResultQualification.EVIDENCE_QUALIFIED,
    "assumption": ResultQualification.ASSUMPTION_DRIVEN,
    "synthetic": ResultQualification.SYNTHETIC,
    "legacy_default": ResultQualification.ASSUMPTION_DRIVEN,
    "unverified_implementation":
        ResultQualification.UNVERIFIED_IMPLEMENTATION,
    "missing": ResultQualification.UNRESOLVED,
    "legacy_display_identity": ResultQualification.LEGACY_UNQUALIFIED,
}

#: Identity states a live economic row can be in, and the ceiling each one
#: imposes. A row whose identity rests on a rendered label cannot be
#: evidence-qualified however good its arithmetic is, because the claim
#: "this is one benefit" is the thing that is unsupported.
IDENTITY_CEILING = {
    "canonical": ResultQualification.EVIDENCE_QUALIFIED,
    "legacy_display_string": ResultQualification.LEGACY_UNQUALIFIED,
    "unknown": ResultQualification.UNRESOLVED,
}


def identity_input(state: str, detail: str = "") -> "QualifiedInput":
    """Make a row's IDENTITY an input to its qualification.

    Identity was previously orthogonal to evidence: a row could be
    impeccably sourced and still be a duplicate of another row spelled
    differently. Treating it as an input means the weakest-link rule
    handles it with everything else.
    """
    return QualifiedInput(
        name="benefit_identity",
        tier=("published" if state == "canonical"
              else "legacy_display_identity" if state == "legacy_display_string"
              else "missing"),
        source=detail or state,
        transportable=True if state == "canonical" else None,
        note=("resolved from a declared benefit id" if state == "canonical"
              else "resolved from a RENDERED LABEL, which is not an "
                   "identity: two spellings of one clinical action do not "
                   "collide and both survive"))


@dataclass(frozen=True)
class QualifiedInput:
    """One input to an economic result, and what it can support."""

    name: str
    tier: str
    source: str = ""
    transportable: bool | None = None
    """None means undeclared, which is itself a finding and caps the result
    at PARTIALLY_SUPPORTED rather than passing silently."""

    note: str = ""

    @property
    def ceiling(self) -> ResultQualification:
        base = TIER_CEILING.get(self.tier.lower(),
                                ResultQualification.UNRESOLVED)
        if base is ResultQualification.EVIDENCE_QUALIFIED \
                and self.transportable is not True:
            return ResultQualification.PARTIALLY_SUPPORTED
        return base

    def as_dict(self) -> dict:
        return {"name": self.name, "tier": self.tier, "source": self.source,
                "transportable": self.transportable,
                "ceiling": self.ceiling.value, "note": self.note}


@dataclass(frozen=True)
class QualifiedResult:
    """One economic quantity with its qualification DERIVED, not asserted.

    There is deliberately no `qualification=` parameter. A caller who could
    set it would set it, and the three defects in the module docstring are
    all instances of a number wearing a label nothing computed.
    """

    quantity: str
    """One of ΔLY, ΔQALY, ΔCost, NMB — or any other named output."""

    value: float | None
    inputs: tuple[QualifiedInput, ...] = ()
    refused_reason: str = ""
    synthetic_run: bool = False
    notes: tuple[str, ...] = field(default_factory=tuple)

    @property
    def qualification(self) -> ResultQualification:
        """The WEAKEST input decides. Never the presence of a value."""
        if self.refused_reason:
            return ResultQualification.REFUSED
        if self.value is None:
            return ResultQualification.UNRESOLVED
        if not self.inputs:
            # A number with no declared inputs cannot be qualified by
            # inspecting it. Unresolved, not assumption-driven: nobody even
            # said what it rests on.
            return ResultQualification.UNRESOLVED
        worst = min(self.inputs, key=lambda i: i.ceiling.rank).ceiling
        if self.synthetic_run and worst.rank > \
                ResultQualification.SYNTHETIC.rank:
            return ResultQualification.SYNTHETIC
        return worst

    @property
    def binding_input(self) -> QualifiedInput | None:
        """Which input is holding the result down. The actionable part."""
        if not self.inputs:
            return None
        return min(self.inputs, key=lambda i: i.ceiling.rank)

    @property
    def bookable(self) -> bool:
        return self.qualification.is_bookable and self.value is not None

    def as_dict(self) -> dict:
        b = self.binding_input
        return {"quantity": self.quantity, "value": self.value,
                "qualification": self.qualification.value,
                "bookable": self.bookable,
                "binding_input": b.name if b else None,
                "binding_tier": b.tier if b else None,
                "refused_reason": self.refused_reason,
                "synthetic_run": self.synthetic_run,
                "inputs": [i.as_dict() for i in self.inputs],
                "notes": list(self.notes),
                "rule": ("Qualification is derived from the weakest input. "
                         "A result does not become evidence-qualified "
                         "because all of its fields are non-null.")}


def refused(quantity: str, reason: str) -> QualifiedResult:
    if not reason.strip():
        raise ValueError("a refusal must state its reason")
    return QualifiedResult(quantity, None, refused_reason=reason)


def unresolved(quantity: str, note: str = "") -> QualifiedResult:
    return QualifiedResult(quantity, None,
                           notes=(note,) if note else ())


def qualify(quantity: str, value: float | None,
            inputs: tuple[QualifiedInput, ...] = (), *,
            synthetic_run: bool = False,
            notes: tuple[str, ...] = ()) -> QualifiedResult:
    return QualifiedResult(quantity, value, inputs,
                           synthetic_run=synthetic_run, notes=notes)


def summarize(results) -> dict:
    """Portfolio view: what may be booked, and what is holding back the rest."""
    by_q: dict[str, int] = {}
    blockers: dict[str, list[str]] = {}
    for r in results:
        by_q[r.qualification.value] = by_q.get(r.qualification.value, 0) + 1
        b = r.binding_input
        if b is not None and not r.bookable:
            blockers.setdefault(b.name, []).append(r.quantity)
    rs = list(results)
    return {"n_results": len(rs),
            "by_qualification": by_q,
            "n_bookable": sum(1 for r in rs if r.bookable),
            "binding_inputs": {k: sorted(v) for k, v in blockers.items()},
            "any_evidence_qualified": any(
                r.qualification is ResultQualification.EVIDENCE_QUALIFIED
                for r in rs)}
