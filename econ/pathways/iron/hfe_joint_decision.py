# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The HFE management decision, enumerated: four expression states x three actions.

Why this module exists
----------------------
``hfe_iron_pathways.HfeIronModel`` prices management with

    nmb = p_clinical * (coi + wtp * qaly_loss) * rrr * df - surveillance_cost

and ``rrr`` is the effect of **therapeutic phlebotomy** -- Niederau 1996 measured
survival in patients *treated by phlebotomy*. So that expression books the
benefit of treating while charging only the $28.84 annual laboratory cost of
surveillance. The treatment's own cost was absent, not because it was zero but
because ``phlebotomy_cost`` was ``None`` and the module said so ("the last
parameter blocking this pathway"). It is sourced since 2026-12-03 (CMS Physician
Fee Schedule, CPT 99195, $98.20 in 2026), and `decision_grid` prices the
phlebotomy cell where the course length is known.

The consequence is that ``scenario_range()`` and ``observed_expression_range()``
are upper bounds on net benefit rather than estimates of it, and nothing in the
payload distinguishes those two things.

What this module does instead
-----------------------------
It refuses to invent the missing price, and reports the quantity that does not
need it: **the phlebotomy cost at which the decision turns over**. Set the net
benefit to zero and solve for the cost, and the existing expression is already
the answer --

    breakeven_total = p_clinical * (coi + wtp * qaly_loss) * rrr * df
                      - surveillance_cost

-- which is to say the number ``HfeIronModel`` currently publishes as the value
of the pathway is, read correctly, the most a course of phlebotomy could cost
before management stopped being worthwhile. Relabelling it costs no evidence and
removes the omission.

Better still, the course length *is* sourced -- Mousavi 2015 reports mean
phlebotomies to depletion stratified by sex and baseline ferritin -- so the
threshold can be expressed per session, which is the form a price is quoted in.

Where the grid is blocked, and why each cell is blocked differently
-------------------------------------------------------------------
Only one of the four states carries a sourced probability, and the reasons the
other three do not are not interchangeable:

* ``GENOTYPE_ONLY_UNRESOLVED`` -- sourced. Allen 2008 measured
  P(iron-overload-related disease | C282Y/C282Y) directly, 28.4% male / 1.2%
  female. Sex-specific and never pooled.
* ``BIOCHEMICAL_EXPRESSION`` -- blocked on the **probability**.
  P(organ involvement | biochemical expression) is ``CLINICAL_PENETRANCE``,
  unsourced. The treatment effect is fine here: raised ferritin without organ
  damage is precisely Niederau's population.
* ``ORGAN_INVOLVEMENT`` -- blocked on the **effect**, which is a different
  failure. Niederau's cohort was explicitly *non-cirrhotic and non-diabetic*, so
  applying its relative risk reduction to established organ involvement would
  borrow an effect from a population that excluded these patients. The
  probability here is 1.0 by observation; it is the rrr that does not transfer.
* ``NOT_CURRENTLY_EXPRESSING`` -- blocked on the probability, and on a different
  one again: P(future expression | currently normal). A normal ferritin at 40
  does not promise a normal ferritin at 55, and no term in this repository
  carries that transition.

Collapsing those into one "unavailable" flag would lose the fact that two are
fixable by finding a penetrance figure, one by finding a price, and one by
finding an effect in the right population.
"""

from __future__ import annotations
# Restructure Phase 5: `econ.hfe_joint_decision` (the old name) is an alias of this module; registering it before anything else
# runs keeps an import of the old name that happens while this module loads (an import cycle) working as before.
import sys as _sys  # noqa: E402
if __name__ != "__main__":   # run as a script, it stays a separate copy, as before
    _sys.modules["econ.hfe_joint_decision"] = _sys.modules[__name__]
    setattr(_sys.modules["econ"], "hfe_joint_decision", _sys.modules[__name__])

from dataclasses import dataclass
from enum import Enum

from econ.methods.expression_state import ExpressionState
from econ.pathways.iron.hfe_iron_pathways import (BENEFIT_ID, CLINICAL_ABSOLUTE_DIRECT,
                                CLINICAL_PENETRANCE, HFE_MODEL,
                                INDUCTION_PHLEBOTOMIES_SOURCE,
                                WTP_PER_QALY, clinical_absolute_for_sex,
                                induction_course)


class Action(Enum):
    """The three things that can be done with an HFE result."""

    NO_ACTION = "no_action"
    """The comparator. Net benefit 0 by construction, so every other cell is
    read as incremental to doing nothing."""

    SURVEILLANCE = "surveillance"
    """Measure iron indices on a schedule. Buys information, not health --
    its value is realized only through the treatment decision it enables, so
    it inherits that decision's blockers rather than being priceable alone."""

    PHLEBOTOMY = "phlebotomy"
    """Therapeutic venesection to a ferritin target."""


PRICED = "PRICED"
BLOCKED = "BLOCKED"


@dataclass(frozen=True)
class Probability:
    """P(iron-overload-related disease) in a state, or the reason there isn't one."""

    value: float | None
    basis: str
    blocker: str = ""

    @property
    def is_resolved(self) -> bool:
        return self.value is not None


def clinical_probability(state: ExpressionState, sex: str | None) -> Probability:
    """The disease probability this state implies, or a named blocker."""
    if state is ExpressionState.GENOTYPE_ONLY_UNRESOLVED:
        p = clinical_absolute_for_sex(sex)
        if p is None:
            return Probability(
                None, "Allen 2008 (PMID 18199861), sex-specific",
                blocker="sex is unknown, and Allen 2008 reports 28.4% male "
                        "against 1.2% female -- a factor of 24. A pooled "
                        "figure would describe nobody.")
        return Probability(p, CLINICAL_ABSOLUTE_DIRECT.source)

    if state is ExpressionState.ORGAN_INVOLVEMENT:
        return Probability(
            1.0, "organ involvement is established by observation, so the "
                 "probability of disease is not in question here")

    if state is ExpressionState.BIOCHEMICAL_EXPRESSION:
        return Probability(
            None, "would be P(organ involvement | biochemical expression)",
            blocker=CLINICAL_PENETRANCE.source)

    if state is ExpressionState.NOT_CURRENTLY_EXPRESSING:
        return Probability(
            None, "would be P(future expression | currently normal indices)",
            blocker="UNSOURCED, and not the same quantity as either "
                    "penetrance rung. 'Currently' is load-bearing: a normal "
                    "ferritin now does not promise a normal ferritin in "
                    "fifteen years, and no term in this repository carries "
                    "that transition probability.")

    return Probability(None, "the risk genotype is absent",
                       blocker="the ladder does not apply")


def treatment_effect_applies(state: ExpressionState) -> tuple[bool, str]:
    """Whether Niederau's relative risk reduction transfers to this state.

    Separated from the probability because these fail independently, and a
    single availability flag would imply one fix where two are needed.
    """
    if state is ExpressionState.ORGAN_INVOLVEMENT:
        return False, (
            "Niederau 1996 (PMID 8613000) measured survival in NON-CIRRHOTIC, "
            "NON-DIABETIC patients treated by phlebotomy. Established organ "
            "involvement is the population that cohort excluded, so its "
            "relative risk reduction is not this state's effect. Management "
            "remains indicated clinically; what is missing is a number for "
            "how much it recovers once damage is established.")
    return True, HFE_MODEL.rrr_source


@dataclass(frozen=True)
class Breakeven:
    """The most a course of phlebotomy may cost before management stops paying."""

    state: ExpressionState
    sex: str | None
    probability: Probability
    total: float | None
    sessions: float | None = None
    per_session: float | None = None
    ferritin_stratum: str = ""
    blockers: tuple[str, ...] = ()

    @property
    def status(self) -> str:
        return PRICED if self.total is not None else BLOCKED


def breakeven(state: ExpressionState, sex: str | None,
              baseline_ferritin: float | None = None) -> Breakeven:
    """Solve net benefit = 0 for the cost of treating.

    Uses only quantities that carry a citation: the disease probability, the
    treatment effect, the avoided complication cost, the QALY loss, the
    discount factor and the surveillance cost. No price is assumed, because the
    price is the unknown being solved for.
    """
    m = HFE_MODEL
    prob = clinical_probability(state, sex)
    effect_ok, effect_basis = treatment_effect_applies(state)

    blockers: list[str] = []
    if prob.blocker:
        blockers.append(prob.blocker)
    if not effect_ok:
        blockers.append(effect_basis)
    if blockers or prob.value is None:
        return Breakeven(state, sex, prob, None, blockers=tuple(blockers))

    total = (prob.value * (m.complication_cost + WTP_PER_QALY * m.qaly_loss)
             * m.rrr * m.discount_factor) - m.surveillance_cost

    course = induction_course(sex, baseline_ferritin)
    if course is None:
        return Breakeven(state, sex, prob, round(total, 2), blockers=())
    sessions, _src = course
    return Breakeven(
        state, sex, prob, round(total, 2), sessions=sessions,
        per_session=round(total / sessions, 2),
        ferritin_stratum=("over_1000" if (baseline_ferritin or 0) > 1000
                          else "under_1000"))


@dataclass(frozen=True)
class Cell:
    """One (state, action) cell of the enumerated decision problem."""

    state: ExpressionState
    action: Action
    nmb: float | None
    status: str
    note: str
    blockers: tuple[str, ...] = ()


def decision_grid(sex: str | None,
                  baseline_ferritin: float | None = None) -> list[Cell]:
    """Four resolved states x three actions, with every unpriceable cell named."""
    cells: list[Cell] = []
    for state in (ExpressionState.GENOTYPE_ONLY_UNRESOLVED,
                  ExpressionState.NOT_CURRENTLY_EXPRESSING,
                  ExpressionState.BIOCHEMICAL_EXPRESSION,
                  ExpressionState.ORGAN_INVOLVEMENT):
        be = breakeven(state, sex, baseline_ferritin)
        cells.append(Cell(state, Action.NO_ACTION, 0.0, PRICED,
                          "comparator: every other cell is incremental to this"))
        price = HFE_MODEL.phlebotomy_cost
        if be.status == PRICED and be.sessions is not None and price is not None:
            # THE UNIT PRICE IS SOURCED (CMS Physician Fee Schedule, CPT 99195, 2026; 2026-12-03): the action's value is the breakeven total less the
            # published course (sessions x price)
            cells.append(Cell(state, Action.PHLEBOTOMY, round(be.total - be.sessions * price, 2), PRICED,
                              f"the breakeven total net of {be.sessions:g} sessions at ${price:,.2f} each (CMS Physician Fee Schedule, CPT 99195, "
                              f"{HFE_MODEL.phlebotomy_cost_year} dollars)"))
        else:
            cells.append(Cell(
                state, Action.PHLEBOTOMY, None, BLOCKED,
                "the breakeven is reported instead" if be.status == PRICED else "blocked before the price question is reached",
                blockers=be.blockers or (
                    ("the course length is not known: it depends on the sex and the baseline ferritin (Mousavi 2015, by stratum)"
                     if price is not None else
                     "therapeutic phlebotomy cost is unsourced (econ.hfe_iron_pathways.HfeIronModel.phlebotomy_cost)"),)))
        cells.append(Cell(
            state, Action.SURVEILLANCE, None, BLOCKED,
            "surveillance realizes its value only through the treatment decision it enables, so it inherits that decision's blockers",
            blockers=be.blockers or ("the chance that surveillance leads to treatment is not sourced (counterfactual detection is None on both arms)",)))
    return cells


# ── the information-value ordering, and why it is not reported ────────────

INFORMATION_VALUE_ORDERING = {
    "reportable": False,
    "wanted": ("IV_G|B = NMB(best | genome, bloodwork) - NMB(best | bloodwork); "
               "IV_B|G = NMB(best | genome, bloodwork) - NMB(best | genome)"),
    "blocker": (
        "Both conditionals need NMB under one input alone, and that requires "
        "the probability that the other input would have been obtained anyway. "
        "`counterfactual_detection_probability` is None on BOTH arms of "
        "econ.hfe_iron_pathways, and `treatment_spec` states the direction "
        "without a magnitude: a markedly raised ferritin with a raised "
        "transferrin saturation prompts an iron-overload workup -- including "
        "HFE genotyping -- with no prior genomic result, so where the labs are "
        "already abnormal the genome largely confirms a conclusion the "
        "chemistry had reached."),
    "what_would_settle_it": (
        "P(iron studies measured anyway | no genomic result) and "
        "P(HFE genotyped anyway | abnormal iron studies), from a cohort "
        "reporting ascertainment route."),
    "not_substituted": (
        "No proxy is used. An imputed split between genome and bloodwork would "
        "be a made-up attribution of a real joint value, which is worse than "
        "reporting the joint value and naming what is missing."),
}


def overlap_claimants() -> dict[str, str]:
    """Every component that books against the one HFE management benefit id.

    Surveillance, treatment, the expression ladder and the legacy mendelian
    pathway all share ``BENEFIT_ID`` deliberately: they are stages and views of
    one management decision, and giving any of them a distinct id would let two
    of them book the same averted disease at once. The legacy pathway books
    $6,625 on its own, so the collision is not hypothetical.
    """
    # Read from the four real definitions, not from BENEFIT_ID four times.
    # Returning the constant repeatedly would agree with itself no matter what
    # the specs actually declared, and the collision this guards against is a
    # disagreement between them.
    from econ.methods.expression_state import HFE_SPEC
    from econ.pathways.iron.hfe_iron_pathways import surveillance_spec, treatment_spec
    from econ.pathways.mendelian_pathways import HFE_C282Y_HOMOZYGOUS

    return {
        "surveillance_arm": surveillance_spec().economic_benefit_id,
        "treatment_arm": treatment_spec().economic_benefit_id,
        "expression_ladder": HFE_SPEC.benefit_id,
        "legacy_mendelian_pathway": HFE_C282Y_HOMOZYGOUS.economic_benefit_id,
    }


def report(sex: str | None, baseline_ferritin: float | None = None) -> dict:
    """The joint decision, as the evidence currently supports reporting it."""
    grid = decision_grid(sex, baseline_ferritin)
    be = breakeven(ExpressionState.GENOTYPE_ONLY_UNRESOLVED, sex,
                   baseline_ferritin)
    priced = [c for c in grid if c.status == PRICED and c.action is not Action.NO_ACTION]
    return {
        "sex": sex,
        "breakeven": {
            "total": be.total,
            "per_session": be.per_session,
            "sessions": be.sessions,
            "sessions_source": INDUCTION_PHLEBOTOMIES_SOURCE if be.sessions else None,
            "ferritin_stratum": be.ferritin_stratum or None,
            "basis": be.probability.basis,
            "blockers": be.blockers,
        },
        "states_with_a_sourced_probability": [
            s.name for s in (ExpressionState.GENOTYPE_ONLY_UNRESOLVED,
                             ExpressionState.NOT_CURRENTLY_EXPRESSING,
                             ExpressionState.BIOCHEMICAL_EXPRESSION,
                             ExpressionState.ORGAN_INVOLVEMENT)
            if clinical_probability(s, sex).is_resolved],
        "priced_action_cells": len(priced),
        "grid": [{"state": c.state.name, "action": c.action.value,
                  "nmb": c.nmb, "status": c.status, "note": c.note,
                  "blockers": list(c.blockers)} for c in grid],
        "information_value_ordering": INFORMATION_VALUE_ORDERING,
        "overlap_claimants": overlap_claimants(),
        "why_a_breakeven_and_not_a_value": (
            "HfeIronModel prices management with rrr, which is phlebotomy's "
            "treatment effect, while subtracting only the surveillance "
            "laboratory cost -- so its published figures book the benefit of "
            "treating without charging for it. Rather than invent the missing "
            "price, this reports the price at which the decision turns over."),
    }
