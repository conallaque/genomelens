# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Decision-level economics: what was decided, what the information was worth.

GenomeLens's economics have been finding-centric -- a variant is found, a dollar
figure is attached to it. That shape cannot express the question this module
exists to answer, which is not "what is this finding worth" but "what decision
was being made, what did the person already know, and how much of the outcome is
owed to each thing they knew".

Information sets
----------------
A decision is evaluated under four states of knowledge:

    I0        neither the genome nor the labs
    I0 + G    genome only
    I0 + B    bloodwork/phenotype only
    I0 + G + B  both

``V(S)`` is the expected net monetary benefit of acting optimally given ``S``.
Because the best action may differ between sets, ``V`` is a max over actions and
is therefore not additive in its inputs -- which is the entire difficulty.

Two conditional attributions follow directly:

    IV_G|B = V(G+B) - V(B)        what the genome added, given the labs
    IV_B|G = V(G+B) - V(G)        what the labs added, given the genome

**These must not be summed.** Each is an order-dependent attribution: it prices
one input as though it arrived last, and both cannot arrive last. Their sum
exceeds or falls short of the joint value by exactly the interaction term.

The symmetric alternative
-------------------------
Averaging over both arrival orders gives the two-player Shapley value:

    phi_G = 1/2 [V(G) - V(I0)] + 1/2 [V(G+B) - V(B)]
    phi_B = 1/2 [V(B) - V(I0)] + 1/2 [V(G+B) - V(G)]

which satisfies ``phi_G + phi_B == V(G+B) - V(I0)`` identically -- the
cancellation is algebraic, not approximate, and ``test_decision_economics``
asserts it to machine precision. That is the decomposition a report should use
when it needs two numbers that legitimately add up. The word "Shapley" stays out
of the consumer text; the property is what matters, not the name.

Fail-closed
-----------
Every value is ``float | None``. ``None`` means not estimable and carries a
reason; it never means zero. A decision that cannot evaluate an information set
reports which set and why, and its attributions become ``None`` rather than
being computed from a partially populated lattice.
"""

from __future__ import annotations

# Restructure Phase 5: `econ.decision_economics` (the old name) is an alias of this module; registering it before anything else
# runs keeps an import of the old name that happens while this module loads (an import cycle) working as before.
import sys as _sys  # noqa: E402

if __name__ != "__main__":   # run as a script, it stays a separate copy, as before
    _sys.modules["econ.decision_economics"] = _sys.modules[__name__]
    setattr(_sys.modules["econ"], "decision_economics", _sys.modules[__name__])

from dataclasses import dataclass, field
from enum import Enum

from econ.parameters.params import value as _param_value
from econ.qualification.value_kind import ValueClaim, ValueKind


class InformationSet(Enum):
    """What the decision maker knows."""

    NONE = "I0"
    GENOME = "I0+G"
    BLOODWORK = "I0+B"
    BOTH = "I0+G+B"


class EconomicStatus(Enum):
    """Why a decision does or does not carry a figure."""

    MODELED = "modeled"
    ACTION_MODEL_INCOMPLETE = "action_model_incomplete"
    """An action's benefit is modeled but one of its costs is unsourced. The
    figure would be an upper bound wearing the clothes of an estimate."""
    NO_CANDIDATE_INFORMATION = "no_candidate_information"
    NO_PREDICTIVE_DISTRIBUTION = "no_predictive_distribution"
    """EVSI needs P(x) over a result not yet observed. Interpreting a
    measurement is not the same as distributing one."""
    BLOCKED_LINKS = "blocked_links"
    SUPPRESSED_AS_OVERLAP = "suppressed_as_overlap"
    SCENARIO_ONLY = "scenario_only"


@dataclass(frozen=True)
class Action:
    """One option, with its own costs and effects."""

    action_id: str
    label: str
    cost: float | None = None
    qaly: float | None = None
    unsourced_costs: tuple[str, ...] = ()
    """Named cost components that are missing. Non-empty means this action
    cannot be priced, and any NMB using it is an upper bound."""

    @property
    def is_costed(self) -> bool:
        return (self.cost is not None and self.qaly is not None
                and not self.unsourced_costs)

    def nmb(self, wtp: float) -> float | None:
        if not self.is_costed:
            return None
        return self.qaly * wtp - self.cost


@dataclass(frozen=True)
class Valuation:
    """``V(S)`` over the four information sets, with reasons for the gaps."""

    values: dict[InformationSet, float | None] = field(default_factory=dict)
    reasons: dict[InformationSet, str] = field(default_factory=dict)

    def v(self, s: InformationSet) -> float | None:
        return self.values.get(s)

    @property
    def is_complete(self) -> bool:
        return all(self.values.get(s) is not None for s in InformationSet)

    def _diff(self, a: InformationSet, b: InformationSet) -> float | None:
        # Unrounded on purpose. These are intermediate quantities, and rounding
        # each one independently breaks the adding-up identity below by up to
        # a cent per term. Rounding happens once, at presentation, where the
        # residual can be placed deliberately.
        x, y = self.v(a), self.v(b)
        return None if (x is None or y is None) else x - y

    @property
    def iv_genome_given_bloodwork(self) -> float | None:
        return self._diff(InformationSet.BOTH, InformationSet.BLOODWORK)

    @property
    def iv_bloodwork_given_genome(self) -> float | None:
        return self._diff(InformationSet.BOTH, InformationSet.GENOME)

    @property
    def joint_information_value(self) -> float | None:
        return self._diff(InformationSet.BOTH, InformationSet.NONE)

    @property
    def interaction(self) -> float | None:
        """How far the two conditionals are from adding up to the joint value.

        Non-zero means the inputs are complements or substitutes. Reported
        rather than hidden, because its size is the reason the conditionals
        must not be summed.
        """
        g, b, j = (self.iv_genome_given_bloodwork,
                   self.iv_bloodwork_given_genome, self.joint_information_value)
        if None in (g, b, j):
            return None
        return g + b - j

    @property
    def symmetric_attribution(self) -> dict[str, float] | None:
        """Two numbers that do add up to the joint value, by construction.

        Averaging the two arrival orders. The identity
        ``genome + bloodwork == joint`` holds algebraically, not numerically.
        """
        if not self.is_complete:
            return None
        v0 = self.v(InformationSet.NONE)
        vg = self.v(InformationSet.GENOME)
        vb = self.v(InformationSet.BLOODWORK)
        vgb = self.v(InformationSet.BOTH)
        return {"genome": 0.5 * (vg - v0) + 0.5 * (vgb - vb),
                "bloodwork": 0.5 * (vb - v0) + 0.5 * (vgb - vg)}

    def symmetric_attribution_for_display(self, dp: int = 2
                                          ) -> dict[str, float] | None:
        """Rounded so the two shares still add to the rounded joint value.

        Rounding each share independently can leave the pair a cent away from
        the total it is meant to decompose, which in a consumer report reads as
        an arithmetic error. One share is rounded and the other takes the
        remainder, so the displayed figures add up exactly; the residual is at
        most one unit in the last place and is placed deliberately rather than
        appearing wherever floating point happens to put it.
        """
        exact = self.symmetric_attribution
        if exact is None:
            return None
        joint = round(self.joint_information_value, dp)
        genome = round(exact["genome"], dp)
        return {"genome": genome, "bloodwork": round(joint - genome, dp)}


@dataclass(frozen=True)
class CandidateInformation:
    """A measurement not yet taken, and what obtaining it would be worth."""

    test_id: str
    label: str
    test_cost: float | None = None
    test_cost_source: str = ""
    evsi: float | None = None
    expected_downstream_cost: float | None = None
    probability_decision_changes: float | None = None
    status: EconomicStatus = EconomicStatus.NO_PREDICTIVE_DISTRIBUTION
    blocker: str = ""

    @property
    def net_information_value(self) -> float | None:
        """EVSI less what obtaining and acting on it costs.

        ``None`` unless every term is present. A net value computed with an
        unsourced downstream cost silently treated as zero would be the exact
        error this module was built to stop.
        """
        if self.evsi is None or self.test_cost is None:
            return None
        if self.expected_downstream_cost is None:
            return None
        return round(self.evsi - self.test_cost
                     - self.expected_downstream_cost, 2)

    def as_dict(self) -> dict:
        return {"test": self.label, "test_id": self.test_id,
                "evsi": self.evsi, "test_cost": self.test_cost,
                "downstream_cost": self.expected_downstream_cost,
                "net_information_value": self.net_information_value,
                "probability_decision_changes":
                    self.probability_decision_changes,
                "status": self.status.value, "blocker": self.blocker or None,
                "test_cost_source": self.test_cost_source or None}


@dataclass(frozen=True)
class CostCeiling:
    """The most an unpriced action may cost before a decision turns over.

    A CEILING, NOT A VALUE, AND THE LABEL IS LOAD-BEARING. Where an action
    model books an intervention's benefit but carries no price for it, the
    figure it can still publish is not the worth of acting -- it is the
    largest price at which acting would continue to pay. It is NOT net
    monetary benefit, NOT action value, NOT information value, and NOT an
    estimate of what the intervention actually costs. It is NEVER ADDED to
    anything: no subtotal in ``value_kind.by_kind`` may contain it, because
    it is a bound on an unknown price rather than a quantity of value. Every
    consumer must name it as a bound; ``label`` and ``interpretation`` exist
    so that no renderer has to invent that wording for itself.

    Structured rather than folded into ``status_detail`` prose on purpose.
    The HFE ceiling reached no rendered page for exactly that reason: it was
    the tail of a 351-character sentence that two renderers independently
    clipped. A number that survives only if a character budget allows it will
    disappear again the next time the prose around it grows, and it will
    disappear silently. Prose may be clipped; an economic fact may not depend
    on prose surviving the clip.

    ``amount is None`` is a reportable state rather than an empty one, and it
    is NEVER represented as zero -- a ceiling of $0 would say the action must
    be free, which is the opposite of "we cannot say". ``unavailable_reason``
    carries what is missing.

    ``per_unit_*`` is an OPTIONAL finer denomination and carries its own
    label and provenance, because dividing the ceiling by a course length is
    a second claim resting on a second source. ``per_unit_label`` must
    describe the denominator exactly as the source defines it -- not a
    convenient word like "session" that a reader could take for something the
    count does not mean.
    """

    amount: float | None = None
    """The ceiling. None means no ceiling can be stated; never 0.0."""
    unit: str = ""
    """What one ``amount`` buys -- "course", "cycle", "episode"."""
    label: str = ""
    """Short human-facing name, which must read as a bound."""
    interpretation: str = ""
    """What the number is and, more importantly, what it is not."""
    applies_to: str = ""
    """``action_id`` of the unpriced action this bounds. Named, so a reader
    cannot attach the ceiling to the wrong option in a multi-action set."""
    basis: str = ""
    """Provenance of the ceiling itself."""
    per_unit_amount: float | None = None
    per_unit_label: str = ""
    per_unit_count: float | None = None
    per_unit_basis: str = ""
    unavailable_reason: str = ""

    @property
    def is_available(self) -> bool:
        return self.amount is not None

    def as_dict(self) -> dict:
        per = None
        if self.per_unit_amount is not None:
            per = {"amount": self.per_unit_amount,
                   "label": self.per_unit_label or None,
                   "count": self.per_unit_count,
                   "basis": self.per_unit_basis or None}
        return {"amount": self.amount,
                "unit": self.unit or None,
                "label": self.label or None,
                "interpretation": self.interpretation or None,
                "applies_to": self.applies_to or None,
                "basis": self.basis or None,
                "per_unit": per,
                "unavailable_reason": self.unavailable_reason or None}


@dataclass(frozen=True)
class Decision:
    """One modeled health decision and everything economics can say about it."""

    decision_id: str
    decision_name: str
    current_information: tuple[str, ...] = ()
    candidate_actions: tuple[Action, ...] = ()
    valuation: Valuation = field(default_factory=Valuation)
    candidate_information: tuple[CandidateInformation, ...] = ()
    comparator_action_id: str = ""
    """The action taken absent this decision -- usual care. Action value is
    measured against it, not against whichever option scores best in the
    abstract."""
    chosen_action_id: str = ""
    """The action selected *given the current information*. Distinct from the
    argmax: a decision may correctly leave usual care in place, and that is a
    zero action value rather than the counterfactual benefit of an option
    nobody chose."""
    overlap_group: str = ""
    economic_status: EconomicStatus = EconomicStatus.MODELED
    status_detail: str = ""
    cost_ceiling: CostCeiling | None = None
    """What can still be said when an action cannot be priced, held as data
    rather than as a sentence. Deliberately NOT part of ``status_detail``:
    renderers clip that prose, so a figure carried inside it is one edit away
    from vanishing with no test failing."""
    source_ids: tuple[str, ...] = ()
    wtp: float = _param_value("wtp_per_qaly")

    @property
    def priced_actions(self) -> tuple[Action, ...]:
        return tuple(a for a in self.candidate_actions if a.is_costed)

    def _action(self, action_id: str) -> Action | None:
        for a in self.candidate_actions:
            if a.action_id == action_id:
                return a
        return None

    @property
    def current_best_action(self) -> Action | None:
        priced = self.priced_actions
        if len(priced) != len(self.candidate_actions) or not priced:
            # A partially priced action set cannot be maximized over: the
            # unpriced option might have been the best one.
            return None
        if self.chosen_action_id:
            return self._action(self.chosen_action_id)
        if self.economic_status is not EconomicStatus.MODELED:
            # NO CHOICE TO REPORT, SO DO NOT INVENT ONE BY ARGMAX. A decision
            # with no phenotype call fell through to `max(...)`, which picked
            # usual care because the alternative's effect is zeroed without a
            # call -- and `action_value` then computed usual minus usual and
            # emitted a structural 0.0 tagged MODELED. That is precisely the
            # "zero asserts it was computed" violation `value_kind` forbids,
            # and it told a reader with no DPYD call that standard therapy had
            # been selected and valued at nothing.
            return None
        return max(priced, key=lambda a: a.nmb(self.wtp))

    @property
    def current_expected_nmb(self) -> float | None:
        best = self.current_best_action
        return None if best is None else round(best.nmb(self.wtp), 2)

    @property
    def action_value(self) -> float | None:
        """Incremental NMB of the action chosen over the comparator.

        Measured against ``comparator_action_id`` -- what would have happened
        anyway -- and not against the runner-up. Those differ whenever the
        decision correctly leaves usual care in place: the runner-up reading
        would then report the benefit of an option nobody chose.
        """
        chosen = self.current_best_action
        if chosen is None:
            return None
        comparator = (self._action(self.comparator_action_id)
                      if self.comparator_action_id else None)
        if comparator is None:
            others = [a.nmb(self.wtp) for a in self.priced_actions
                      if a.action_id != chosen.action_id]
            if not others:
                return None
            return round(chosen.nmb(self.wtp) - max(others), 2)
        if not comparator.is_costed:
            return None
        return round(chosen.nmb(self.wtp) - comparator.nmb(self.wtp), 2)

    @property
    def unsourced_costs(self) -> tuple[str, ...]:
        seen: list[str] = []
        for a in self.candidate_actions:
            for c in a.unsourced_costs:
                if c not in seen:
                    seen.append(c)
        return tuple(seen)

    def claims(self) -> list[ValueClaim]:
        """Emit as ``ValueClaim``s so aggregation runs through the guard."""
        out: list[ValueClaim] = []
        av = self.action_value
        if av is None:
            out.append(ValueClaim(
                self.decision_id, ValueKind.ACTION_VALUE, None,
                status=self.economic_status.name,
                reason=self.status_detail or (
                    "unsourced cost components: "
                    + ", ".join(self.unsourced_costs)
                    if self.unsourced_costs else "action set not fully priced"),
                source_ids=self.source_ids))
        else:
            out.append(ValueClaim(self.decision_id, ValueKind.ACTION_VALUE, av,
                                  source_ids=self.source_ids))
        joint = self.valuation.joint_information_value
        if joint is None:
            out.append(ValueClaim(
                self.decision_id, ValueKind.INFORMATION_VALUE, None,
                status=self.economic_status.name,
                reason=self.status_detail
                       or "information sets not fully evaluable",
                source_ids=self.source_ids))
        else:
            out.append(ValueClaim(self.decision_id,
                                  ValueKind.INFORMATION_VALUE, joint,
                                  source_ids=self.source_ids))
        return out

    def as_dict(self) -> dict:
        sym = self.valuation.symmetric_attribution_for_display()
        best = self.current_best_action

        def _r(x):
            return None if x is None else round(x, 2)
        return {
            "decision_id": self.decision_id,
            "decision_name": self.decision_name,
            "current_information": list(self.current_information),
            "candidate_actions": [a.label for a in self.candidate_actions],
            "current_best_action": best.label if best else None,
            "current_expected_nmb": self.current_expected_nmb,
            "action_value_nmb": self.action_value,
            "genomic_information_value": _r(self.valuation.iv_genome_given_bloodwork),
            "bloodwork_information_value": _r(self.valuation.iv_bloodwork_given_genome),
            "joint_information_value": _r(self.valuation.joint_information_value),
            "information_interaction": _r(self.valuation.interaction),
            "symmetric_attribution": sym,
            "attribution_note": (
                "The two conditional values are order-dependent and must not be "
                "summed; the symmetric attribution is the pair that does add to "
                "the joint value." if sym else None),
            "candidate_information": [c.as_dict()
                                      for c in self.candidate_information],
            "unsourced_costs": list(self.unsourced_costs),
            "overlap_group": self.overlap_group or None,
            "additivity_status": (
                "action and information value describe the same dollars and "
                "are never summed for one decision"),
            "economic_status": self.economic_status.value,
            "status_detail": self.status_detail or None,
            "cost_ceiling": (self.cost_ceiling.as_dict()
                             if self.cost_ceiling else None),
            "sources": list(self.source_ids),
        }
