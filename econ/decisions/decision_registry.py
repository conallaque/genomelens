# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Real GenomeLens pathways, expressed as decisions.

Every ``Decision`` here is built from an existing pathway model -- the PGx
two-arm model, the HFE iron model, the reproductive carrier model, the cascade
chain. Nothing is keyed on a finding identifier and no dollar figure is written
down in this file. If a pathway cannot be priced, that is because the model it
delegates to cannot price it, and the blocker reported is the one that model
names.

What each pathway turns out to support
--------------------------------------
Traced against the arithmetic rather than against declared blockers:

* **PGx** carries a genuine *information* value. ``conditional_pgx_model``
  builds two arms that differ only by whether the genotype is known, so its
  ``nmb`` is ``V(G) - V(I0)`` -- the value of holding the result, not the value
  of the drug. Bloodwork does not enter, so ``V(B) = V(I0)`` and the symmetric
  attribution assigns the whole of it to the genome, with zero interaction.
* **HFE** is priced where its course length is known. ``phlebotomy_cost`` was ``None`` while ``rrr`` booked phlebotomy's benefit, so every action containing
  treatment carried an unsourced cost; since 2026-12-03 the unit price is the CMS Physician Fee Schedule's national amount for CPT 99195 ($98.20, 2026),
  and a phlebotomy cell is priced when the sex and baseline ferritin fix the published course length (`econ.pathways.iron.hfe_joint_decision`).
* **Cascade** is blocked on two unresolved links.

The reproductive arm has the same defect shape as HFE -- the averting action
that delivers ``P_AVERT_GIVEN_SCREENED`` has no cost anywhere in the repository
-- but no decision is built for it here and ``all_decisions`` does not return
one. It is named only so the shape is recognisable, not as a description of
what this module emits.

No pathway supports EVSI. Two things are missing everywhere and neither is a
computation problem: there is no predictive distribution for any not-yet-taken
measurement, and the action models that would carry EVSI are incomplete in the
specific way above. Candidate measurements are therefore reported with a named
blocker and a null value, never with a zero.
"""

from __future__ import annotations
# Restructure Phase 5: `econ.decision_registry` (the old name) is an alias of this module; registering it before anything else
# runs keeps an import of the old name that happens while this module loads (an import cycle) working as before.
import sys as _sys  # noqa: E402
if __name__ != "__main__":   # run as a script, it stays a separate copy, as before
    _sys.modules["econ.decision_registry"] = _sys.modules[__name__]
    setattr(_sys.modules["econ"], "decision_registry", _sys.modules[__name__])

from econ.decisions.decision_economics import (Action, CandidateInformation, CostCeiling,
                                 Decision, EconomicStatus, InformationSet,
                                 Valuation)
from econ.parameters.params import value as _param_value

WTP = _param_value("wtp_per_qaly")

#: The repository holds no distribution over a measurement not yet taken. It
#: models how to *interpret* a result (reference ranges, the expression ladder)
#: and never how an unobserved one would be distributed, which is exactly the
#: input EVSI needs. Stated once and referenced, so the same gap is not
#: described four slightly different ways.
NO_PREDICTIVE_DISTRIBUTION = (
    "Valuing a measurement before it is taken needs a distribution over what "
    "it would show. This repository models how to interpret a result once it "
    "exists, but carries nothing that describes how an unobserved one would "
    "be distributed: no measurement-error term, no within-person variation, "
    "and no progression over time.")

#: The identifiers searched for, kept out of the consumer string above. Raw
#: names read as jargon on a rendered page, and the report has a test that says
#: so; they still belong in the record of what was looked for.
NO_PREDICTIVE_DISTRIBUTION_SEARCHED = (
    "measurement_error", "within_person", "biological_variation",
    "analytical_cv", "predictive_distribution", "prior_predictive")


def pgx_decisions(phenotypes: dict[str, str] | None = None,
                  *, currently_exposed: tuple[str, ...] = ()) -> list[Decision]:
    """One decision per drug-gene pathway, valued for a person already sequenced.

    ``phenotypes`` maps gene -> CPIC phenotype for this run (e.g.
    ``{"CYP2C19": "Poor Metabolizer (PM)"}``). Genes absent from the map have no
    call and their decisions report that rather than assuming a normal result.

    **Realized, not ex ante.** The classical question "is it worth genotyping?"
    needs a population frequency for the phenotype. That is not the question a
    sequenced person faces: their genotype is already known, so the quantity
    that matters is what holding *this* result was worth --

        IV_G = NMB(action taken knowing the genotype)
               - NMB(action that would have been taken without it)

    which needs no population frequency, only the person's own call and the two
    actions' costs. When the genotype is not actionable the same drug is chosen
    either way and the information value is a **modeled zero**, not a missing
    value: the genome was consulted and correctly changed nothing.

    Where the genotype *is* actionable and switching pays for itself, the
    action value and the information value coincide exactly, because switching
    is the thing the information enabled. They are both reported and may never
    be summed -- this is the $10,000 + $10,000 = $20,000 error stated in the
    brief, arising on real data. Where switching does NOT pay for itself --
    clopidogrel at its sourced inputs, once the drug-cost difference is counted
    -- they part: the action value is the negative net benefit of following the
    guideline, and the information value is zero, because the economically
    best action is the same with or without the genotype. A pathway whose
    effect is not established (NUDT15) is reported unpriced, not as a zero.
    """
    from econ.pathways.pgx.pgx_pathways import (DRUG_GENE_PATHWAYS,
                                   is_actionable_phenotype)

    calls = phenotypes or {}
    out: list[Decision] = []
    for p in DRUG_GENE_PATHWAYS:
        phen = calls.get(p.gene)
        exposed = p.drug in currently_exposed

        # Both arms conditional on being prescribed the drug. Costs are borne,
        # so they enter negatively; NMB is "less bad is better".
        # USE THE PACKAGE'S OWN MATCHER, NOT EXACT MEMBERSHIP. Production
        # emits "POSITIVE for HLA-B*57:01 tag" while the tuple holds
        # ("Positive", "positive", "present") -- no exact match, so a
        # genotype-positive person was scored as non-actionable and handed a
        # zero the docstring then described as "the genome was consulted and
        # correctly changed nothing". The metabolizer pathways survived only
        # because their tuples happen to carry bare codes like "PM" alongside
        # the long labels; HLA-B*57:01 carries neither, so it was the one
        # pathway that silently failed, on the highest-stakes entry in the
        # panel. `is_actionable_phenotype` is case-insensitive substring in
        # both directions and lives in the same module as the data.
        actionable = phen is not None and is_actionable_phenotype(p, phen)
        # A MISSING PARAMETER IS NOT A ZERO EFFECT. NUDT15's dose-reduction
        # effect has never been measured, so its pathway holds 0.0 only to
        # claim nothing. Priced, that 0.0 would report switching as costing
        # the act cost and buying nothing -- a claim that acting is worse,
        # where the evidence says only that its size is unknown. The actions
        # are named and left unpriced, so no action value is computed.
        if actionable and not p.parameter_fit.supports_value_alone:
            reason = (f"the effect of {p.gene}-guided dosing is not "
                      f"established ({p.parameter_fit.value}), so neither "
                      f"action can be priced")
            out.append(Decision(
                decision_id=f"pgx:{p.gene}:{p.drug}",
                decision_name=f"{p.gene} / {p.drug} therapy selection",
                current_information=("genome",),
                candidate_actions=(
                    Action("usual", f"standard therapy ({p.drug})"),
                    Action("alternative", f"switch to {p.alternative}")),
                comparator_action_id="usual",
                chosen_action_id="alternative",
                valuation=Valuation(reasons={s: reason for s in InformationSet}),
                candidate_information=(CandidateInformation(
                    test_id=f"regenotype:{p.gene}",
                    label=f"re-genotyping {p.gene}",
                    status=EconomicStatus.NO_CANDIDATE_INFORMATION,
                    blocker="the genotype is already held and a germline "
                            "result does not change, so there is no "
                            "candidate measurement to value for this "
                            "decision"),),
                overlap_group=f"pgx:{p.gene}",
                economic_status=EconomicStatus.BLOCKED_LINKS,
                status_detail=reason,
                source_ids=tuple(filter(None, (p.source, p.guideline)))))
            continue
        # THE EFFECT IS PHENOTYPE-CONDITIONAL. `relative_risk_reduction` is the
        # benefit of switching *for a carrier of an actionable phenotype* --
        # every source behind these pathways measures it in carriers.
        # Applying it to a normal metabolizer would credit the alternative drug
        # with a risk reduction the source never measured in that group, and
        # would report an action value for a person whose genotype says to
        # stay on standard therapy.
        effective_rrr = p.relative_risk_reduction if actionable else 0.0
        usual_cost = p.p_event_given_exposure * p.event_cost
        usual_qaly = -p.p_event_given_exposure * p.qaly_loss_per_event
        residual = p.p_event_given_exposure * (1.0 - effective_rrr)
        # THE ALTERNATIVE'S OWN HARM GOES WITH IT, whatever the phenotype:
        # switching a normal metabolizer buys the bleeding too, and none of
        # the benefit. Read from the pathway, so the registry and the
        # pathway's own payoff cannot drift apart.
        alt_cost = p.act_cost + p.switch_harm_cost + residual * p.event_cost
        alt_qaly = -residual * p.qaly_loss_per_event - p.switch_harm_qaly
        # CONDITIONAL ON EXPOSURE, ON BOTH SIDES. The arms above price the
        # decision for someone actually prescribed the drug. Someone who is
        # not faces it only with probability `population_p_rx`, and scaling the
        # information value by that while leaving the action value unscaled
        # would report an action value ten times its information value for the
        # same decision (clopidogrel's p_rx is 0.10) -- two numbers on
        # different footings, inviting exactly the comparison they cannot
        # support.
        exposure_scale = 1.0 if exposed else p.population_p_rx
        usual = Action("usual", f"standard therapy ({p.drug})",
                       cost=usual_cost * exposure_scale,
                       qaly=usual_qaly * exposure_scale)
        alt = Action("alternative", f"switch to {p.alternative}",
                     cost=alt_cost * exposure_scale,
                     qaly=alt_qaly * exposure_scale)

        chosen = "alternative" if actionable else "usual"
        if phen is None or not str(phen).strip():
            valuation = Valuation(reasons={
                s: f"no {p.gene} phenotype call in this run" for s in InformationSet})
            status = EconomicStatus.NO_CANDIDATE_INFORMATION
            detail = (f"no {p.gene} call, so it is unknown whether this "
                      "genotype would have changed the drug choice")
        else:
            v_usual = usual.nmb(WTP)
            # Without the genotype, standard label-based selection is used.
            v_no_genome = v_usual
            # With it, the actionable phenotypes prompt the alternative; a
            # non-actionable call leaves standard therapy in place.
            v_genome = max(v_usual, alt.nmb(WTP)) if actionable else v_usual
            valuation = Valuation(
                {InformationSet.NONE: v_no_genome,
                 InformationSet.GENOME: v_genome,
                 InformationSet.BLOODWORK: v_no_genome,
                 InformationSet.BOTH: v_genome},
                reasons={InformationSet.BLOODWORK:
                         "no laboratory value enters this drug-selection "
                         "decision, so it is valued as I0"})
            status = EconomicStatus.MODELED
            detail = ("" if exposed else
                      f"not currently taking {p.drug}; scaled by the "
                      f"population prescription probability {p.population_p_rx}")

        out.append(Decision(
            decision_id=f"pgx:{p.gene}:{p.drug}",
            decision_name=f"{p.gene} / {p.drug} therapy selection",
            current_information=("genome",) if phen else (),
            candidate_actions=(usual, alt),
            comparator_action_id="usual",
            chosen_action_id=chosen if phen is not None else "",
            valuation=valuation,
            candidate_information=(CandidateInformation(
                test_id=f"regenotype:{p.gene}", label=f"re-genotyping {p.gene}",
                status=EconomicStatus.NO_CANDIDATE_INFORMATION,
                blocker="the genotype is already held and a germline result "
                        "does not change, so there is no candidate "
                        "measurement to value for this decision"),),
            overlap_group=f"pgx:{p.gene}",
            economic_status=status, status_detail=detail,
            source_ids=tuple(filter(None, (p.source, p.guideline)))))
    return out


def hfe_decision(sex: str | None = None,
                 baseline_ferritin: float | None = None) -> Decision:
    """Iron-overload management. Unpriceable, and the reason is one parameter."""
    from econ.pathways.iron.hfe_iron_pathways import (HFE_MODEL,
                                        INDUCTION_PHLEBOTOMIES_SOURCE)
    from econ.pathways.iron.hfe_joint_decision import breakeven
    from econ.methods.expression_state import ExpressionState

    be = breakeven(ExpressionState.GENOTYPE_ONLY_UNRESOLVED, sex,
                   baseline_ferritin)
    # WHY THE CEILING IS NOT IN THIS SENTENCE. It used to be, and no
    # rendered page ever showed it: both renderers clip `status_detail`, and
    # the old 351-character sentence put the figure past every budget. The
    # prose now states ONLY the blocker. The number, and the reasoning that
    # makes it meaningful, travel in `cost_ceiling` as data.
    detail = ("therapeutic phlebotomy cost is not currently sourced, so no "
              "net monetary benefit is published for this pathway")

    # THE DENOMINATOR IS NOT "SESSIONS", AND SAYING SO WOULD BE WRONG IN
    # THREE WAYS. Mousavi 2015 reports the MEAN number of INDUCTION
    # phlebotomies to depletion (endpoint serum ferritin < 50 ug/L),
    # stratified by sex and baseline ferritin. So: it counts the depletion
    # course only and excludes lifelong maintenance phlebotomy; it is a
    # cohort mean rather than any individual's course; and it is an
    # undiscounted count while the numerator carries the model's discount
    # factor. A reader who saw "per session" could divide a lifetime of
    # phlebotomies by it and be wrong on all three counts.
    per_label = (f"per phlebotomy across a mean induction course of "
                 f"{be.sessions:g} to depletion" if be.sessions else "")
    ceiling = CostCeiling(
        amount=be.total,
        unit="induction course",
        label="Cost ceiling",
        interpretation=(
            "The most therapeutic phlebotomy could cost before iron "
            "management stops being worthwhile -- a breakeven bound on an "
            "unsourced price, not a net monetary benefit, not the value of "
            "acting, and not an estimate of what phlebotomy costs. It is "
            "never added to any total. It exists because the model's "
            "relative risk reduction is phlebotomy's OWN treatment effect "
            "(Niederau 1996), so the benefit of treating is booked while its "
            "cost is absent; setting net benefit to zero and solving for the "
            "missing price needs no new evidence. The bound is discounted; "
            "the course length it is divided by is not."),
        applies_to="treat",
        basis=be.probability.basis,
        per_unit_amount=be.per_session,
        per_unit_label=per_label,
        per_unit_count=be.sessions,
        per_unit_basis=INDUCTION_PHLEBOTOMIES_SOURCE if be.sessions else "",
        # A ceiling is unavailable for a REASON, and the reason is reportable.
        # Sex unknown means Allen 2008's 28.4% male against 1.2% female cannot
        # be pooled, so the honest cell says that rather than showing a dash.
        unavailable_reason="; ".join(be.blockers) if be.total is None else "")
    return Decision(
        decision_id="hfe:iron_management",
        decision_name="Hereditary hemochromatosis iron management",
        current_information=tuple(filter(None, ("genome",
                                                "labs" if baseline_ferritin
                                                else None))),
        candidate_actions=(
            Action("none", "no genotype-directed action", cost=0.0, qaly=0.0),
            Action("surveil", "iron surveillance",
                   cost=HFE_MODEL.surveillance_cost, qaly=0.0),
            Action("treat", "therapeutic phlebotomy", cost=None, qaly=None,
                   unsourced_costs=("therapeutic phlebotomy cost (CPT 99195 "
                                    "unit price)",)),
        ),
        valuation=Valuation(reasons={
            s: "action set contains an unpriced option, so no information set "
               "can be valued" for s in InformationSet}),
        candidate_information=(
            CandidateInformation(
                test_id="iron_panel", label="ferritin and transferrin saturation",
                test_cost=HFE_MODEL.surveillance_cost,
                test_cost_source=HFE_MODEL.surveillance_cost_source[:120],
                status=EconomicStatus.ACTION_MODEL_INCOMPLETE,
                blocker="the action this measurement would inform cannot be "
                        "priced, so the value of informing it cannot be "
                        "either. Complete the action model first."),
            CandidateInformation(
                test_id="repeat_iron_panel", label="repeat iron studies later",
                status=EconomicStatus.NO_PREDICTIVE_DISTRIBUTION,
                blocker=NO_PREDICTIVE_DISTRIBUTION),
        ),
        overlap_group="benefit:hfe_hh1_management",
        economic_status=EconomicStatus.ACTION_MODEL_INCOMPLETE,
        status_detail=detail,
        cost_ceiling=ceiling,
        source_ids=("PMID:8613000", "PMID:18199861", "PMID:26380265"))


def cascade_decision() -> Decision:
    """Family cascade. Blocked on two links, and uptake is NOT one of them."""
    from econ.pathways.reproductive.cascade_value import APOB_FH_CASCADE as c

    return Decision(
        decision_id="cascade:apob:fh",
        decision_name="Familial hypercholesterolemia cascade testing",
        current_information=("genome",),
        candidate_actions=(),
        valuation=Valuation(reasons={
            s: "; ".join(c.unresolved_links) for s in InformationSet}),
        candidate_information=(CandidateInformation(
            test_id="relative_genotyping", label="genotyping a relative",
            status=EconomicStatus.BLOCKED_LINKS,
            blocker="; ".join(c.unresolved_links)),),
        overlap_group=c.economic_benefit_id,
        economic_status=EconomicStatus.BLOCKED_LINKS,
        status_detail="unresolved links: " + "; ".join(c.unresolved_links),
        source_ids=("PMID:28387827",))


def all_decisions(*, pgx_phenotypes=None, currently_exposed=(), sex=None,
                  baseline_ferritin=None) -> list[Decision]:
    """Every decision this run can express, priced or not.

    The single entry point on purpose. Callers that assembled the list by
    combining `pgx_decisions` with this function produced two decisions per
    gene-drug pair sharing one `decision_id` -- one carrying the phenotype and
    one reporting no call -- which the report rendered as duplicate rows and
    which would let the additivity guard compare a decision against itself.
    """
    decisions = [*pgx_decisions(pgx_phenotypes or {},
                                currently_exposed=currently_exposed),
                 hfe_decision(sex, baseline_ferritin),
                 cascade_decision()]
    seen = [d.decision_id for d in decisions]
    duplicates = {i for i in seen if seen.count(i) > 1}
    if duplicates:
        raise ValueError(
            f"duplicate decision ids: {sorted(duplicates)}. Two rows sharing an "
            "id double-count in any subtotal and make the action-versus-"
            "information guard compare a decision with itself.")
    return decisions
