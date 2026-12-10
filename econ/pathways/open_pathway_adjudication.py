# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Terminal adjudication of the five pathways that were still open.

WHY AN ADJUDICATION LAYER RATHER THAN EDITING THE REGISTRY. A blocker
is DERIVED from the canonical registry's evidence columns, which is
right -- it means a blocker cannot be cleared by editing a status
field. But it also means a blocker can go STALE: research answers the
question, the answer lands in a different module, and the derived
blocker keeps reporting work that is already done.

That is exactly what had happened to two of these five. The
blocked-pathway research from an earlier pass had already adjudicated
irinotecan and warfarin; the closure dashboard was still listing
`COST`, `UTILITY` and `CLINICAL_EFFECT` against them and would have
sent a costing team at a pathway whose causal chain fails upstream.

So each decision here names the evidence it rests on and which
blockers it retires. The registry stays the source of truth for
evidence; this is the source of truth for what was CONCLUDED from it.

THE ORDER OF QUESTIONS MATTERS AND IS ENFORCED. For warfarin and
irinotecan the binding question is upstream of money: is there an
outcome that may be monetized at all? Attaching a newly-sourced
bleeding cost to warfarin would monetize a component its own trial
found non-significant -- which is the error the closure sprint
explicitly prohibits, and the error that becomes tempting precisely
when a shared cost registry makes the number available.
"""
from __future__ import annotations
# Restructure Phase 5: `econ.open_pathway_adjudication` (the old name) is an alias of this module; registering it before anything else
# runs keeps an import of the old name that happens while this module loads (an import cycle) working as before.
import sys as _sys  # noqa: E402
if __name__ != "__main__":   # run as a script, it stays a separate copy, as before
    _sys.modules["econ.open_pathway_adjudication"] = _sys.modules[__name__]
    setattr(_sys.modules["econ"], "open_pathway_adjudication", _sys.modules[__name__])

from dataclasses import dataclass
from enum import Enum


class EffectVerdict(str, Enum):
    EFFECT_ESTABLISHED = "EFFECT_ESTABLISHED"
    EFFECT_SCENARIO_ONLY = "EFFECT_SCENARIO_ONLY"
    EFFECT_NOT_ESTABLISHED = "EFFECT_NOT_ESTABLISHED"

    @property
    def permits_numeric_closure(self) -> bool:
        return self is not EffectVerdict.EFFECT_NOT_ESTABLISHED


class TerminalEndpoint(str, Enum):
    VALIDATED_CONDITIONAL_NUMERIC = "VALIDATED_CONDITIONAL_NUMERIC"
    VALIDATED_SCENARIO_NUMERIC = "VALIDATED_SCENARIO_NUMERIC"
    VALIDATED_REPRODUCTIVE_COST_CONSEQUENCE_NUMERIC = (
        "VALIDATED_REPRODUCTIVE_COST_CONSEQUENCE_NUMERIC")
    VALIDATED_REFUSAL = "VALIDATED_REFUSAL"
    #: An alternative model of a decision another row already owns.
    ABSORBED_AS_ALTERNATE = "ABSORBED_AS_ALTERNATE"
    #: Not yet adjudicated. Must be empty at sprint end.
    STILL_OPEN = "STILL_OPEN"

    @property
    def is_closed(self) -> bool:
        return self is not TerminalEndpoint.STILL_OPEN

    @property
    def carries_a_number(self) -> bool:
        return self in (
            TerminalEndpoint.VALIDATED_CONDITIONAL_NUMERIC,
            TerminalEndpoint.VALIDATED_SCENARIO_NUMERIC,
            TerminalEndpoint
            .VALIDATED_REPRODUCTIVE_COST_CONSEQUENCE_NUMERIC)


class BlockerDisposition(str, Enum):
    """WHY a blocker was retired. The distinction matters.

    A cost blocker retired because the cost was found is a different
    fact from one retired because an upstream gate failed and made the
    cost irrelevant. Reporting both as "resolved" would suggest the
    portfolio had acquired evidence it does not have, and would invite
    someone to reopen the pathway the moment the missing parameter
    turned up -- which is exactly backwards.
    """

    #: The parameter was found and is usable.
    SATISFIED = "SATISFIED"
    #: An upstream gate failed, so this parameter can no longer change
    #: the endpoint. Absent AND irrelevant.
    MOOT_DOWNSTREAM = "MOOT_DOWNSTREAM"
    #: Present all along; the blocker was a derivation artifact.
    NEVER_A_BLOCKER = "NEVER_A_BLOCKER"

    @property
    def implies_evidence_was_obtained(self) -> bool:
        return self is BlockerDisposition.SATISFIED


#: The canonical gate order. A failure at any gate makes every gate
#: below it moot rather than actionable.
GATE_ORDER = ("GENOMIC_EVIDENCE", "CLINICAL_EFFECT", "COMPARATOR",
              "ATTRIBUTION", "BASELINE_RISK", "MORTALITY", "UTILITY",
              "COST", "TRANSPORTABILITY", "UNCERTAINTY")


# ONE AggregationRole, IMPORTED RATHER THAN REDECLARED.
#
# This module used to define its own three-member enum of the same
# name, with `NOT_AGGREGATABLE` where the canonical one has
# `NON_AGGREGATABLE` and `may_aggregate` where it has
# `enters_subtotal`. Two enums, one name, both in `econ/`, member
# spellings one character apart -- so `from econ... import
# AggregationRole` was ambiguous to a reader and a wrong import would
# have type-checked and run.
#
# That is D15's own shape reproduced inside D15's fix: two authorities
# for one concept, agreeing today.
from econ.qualification.double_counting import AggregationRole  # noqa: F401

#: Retained so existing adjudications keep reading naturally. It is an
#: ALIAS for the canonical member, not a second member.
_NOT_AGGREGATABLE = AggregationRole.NON_AGGREGATABLE


@dataclass(frozen=True)
class Adjudication:
    economic_pathway_id: str
    endpoint: TerminalEndpoint
    effect_verdict: EffectVerdict
    aggregation_role: AggregationRole
    #: Blockers this decision retires, with the reason each is retired.
    retires_blockers: tuple[str, ...]
    #: How each retired blocker was retired. Keyed by blocker name.
    blocker_dispositions: dict[str, BlockerDisposition]
    monetisable_outcome: str
    evidence: tuple[str, ...]
    reasoning: str
    residual_limitations: tuple[str, ...] = ()

    def __post_init__(self) -> None:
        if self.endpoint.carries_a_number and not \
                self.effect_verdict.permits_numeric_closure:
            raise ValueError(
                f"{self.economic_pathway_id}: a numeric endpoint cannot rest "
                f"on {self.effect_verdict.value}. The effect question is "
                f"upstream of the money question and decides it.")
        if self.endpoint is TerminalEndpoint.VALIDATED_REFUSAL \
                and len(self.reasoning) < 80:
            raise ValueError(
                f"{self.economic_pathway_id}: a refusal must say "
                f"specifically what could not be established. "
                f"'Insufficient evidence' is a shrug, not an adjudication.")
        if not self.evidence:
            raise ValueError(
                f"{self.economic_pathway_id}: an adjudication without "
                f"cited evidence is an opinion")
        missing = set(self.retires_blockers) - set(self.blocker_dispositions)
        if missing:
            raise ValueError(
                f"{self.economic_pathway_id}: retires {sorted(missing)} "
                f"without saying HOW. A blocker retired as moot and one "
                f"retired as satisfied are different facts, and calling "
                f"both 'resolved' claims evidence the portfolio does not "
                f"have.")


ADJUDICATIONS: dict[str, Adjudication] = {

    # ── Workstream 5: the binding blocker was upstream of money ─────
    "benefit:pgx:irinotecan_dosing": Adjudication(
        economic_pathway_id="benefit:pgx:irinotecan_dosing",
        endpoint=TerminalEndpoint.VALIDATED_REFUSAL,
        effect_verdict=EffectVerdict.EFFECT_NOT_ESTABLISHED,
        aggregation_role=AggregationRole.NON_AGGREGATABLE,
        retires_blockers=("CLINICAL_EFFECT", "COST", "UTILITY",
                          "TRANSPORTABILITY", "UNCERTAINTY"),
        blocker_dispositions={
            "CLINICAL_EFFECT": BlockerDisposition.SATISFIED,
            "COST": BlockerDisposition.MOOT_DOWNSTREAM,
            "UTILITY": BlockerDisposition.MOOT_DOWNSTREAM,
            "TRANSPORTABILITY": BlockerDisposition.MOOT_DOWNSTREAM,
            "UNCERTAINTY": BlockerDisposition.MOOT_DOWNSTREAM},
        monetisable_outcome="none",
        evidence=(
            "econ/blocked_pathway_research: effect_outcome = NOT_FOUND, "
            "searched to a stated protocol that required the contrast to "
            "isolate UGT1A1 rather than pool it with DPYD, and to compare "
            "guided against unguided rather than genotypes within a guided "
            "strategy.",
            "PMID 39641926: the one significant trial pools UGT1A1 with "
            "DPYD; OR 0.1 (95% CI 0.0-0.8) belongs to carriers of ANY "
            "actionable genotype, with roughly nine UGT1A1 control-arm "
            "carriers by subtraction. Attribution to UGT1A1 is impossible.",
            "PMID 42276133: compares poor metabolizers at 70% dose against "
            "fully dosed normal metabolizers -- arms INSIDE the guided "
            "strategy, which cannot price the strategy against not having "
            "it. Its only guided-versus-unguided fragment is nine patients "
            "dosed at full strength by accident.",
            "PMID 19517472: the US Medicare analysis takes its dose rule "
            "from the FDA label, and the label rests on pharmacokinetic "
            "and association data rather than a strategy trial. There is "
            "no trial at the bottom of that stack.",
        ),
        reasoning=(
            "REFUSED BECAUSE NO STUDY ISOLATES THE CONTRAST THE MODEL "
            "NEEDS. No randomized or comparative study estimates "
            "UGT1A1-guided dosing against unguided dosing on a clinical "
            "endpoint. The cost and utility blockers are therefore moot "
            "rather than outstanding: sourcing a neutropenia cost would "
            "let the model price an effect nobody has measured, and the "
            "shared registry making that number available is exactly what "
            "makes the error tempting. The label's imperative to test is "
            "not an effect estimate, and the previously published figure "
            "for this pathway matches no retrieved source."),
        residual_limitations=(
            "Reopenable on one specific finding: a randomized or "
            "concurrently controlled comparison of UGT1A1-guided dose "
            "reduction against standard dosing, reporting a clinical "
            "endpoint with UGT1A1 isolated from DPYD.",
            "Any such model must also carry the efficacy-loss side, since "
            "dose reduction in a cancer setting may reduce toxicity and "
            "tumor control together.")),

    # ── Workstream 3: what outcome is actually monetisable? ─────────
    "benefit:pgx:warfarin_dosing": Adjudication(
        economic_pathway_id="benefit:pgx:warfarin_dosing",
        endpoint=TerminalEndpoint.VALIDATED_REFUSAL,
        effect_verdict=EffectVerdict.EFFECT_NOT_ESTABLISHED,
        aggregation_role=AggregationRole.NON_AGGREGATABLE,
        retires_blockers=("COST", "UTILITY"),
        blocker_dispositions={"COST": BlockerDisposition.MOOT_DOWNSTREAM,
                              "UTILITY": BlockerDisposition.MOOT_DOWNSTREAM},
        monetisable_outcome=(
            "none. The one significant endpoint is a composite carried by "
            "an INR excursion, which no economic model prices as an event "
            "-- it is monitoring resource use"),
        evidence=(
            "PMID 28973620 (GIFT): composite of major bleeding, INR>=4, "
            "VTE or death 10.8% vs 14.7%, RR 0.73 (95% CI 0.56-0.95), "
            "P=.02 -- significant, and carried substantially by INR>=4.",
            "Same trial, the two MATERIAL components individually: major "
            "bleeding RR 0.24 (95% CI 0.05-1.15) on 2 events against 8, "
            "and VTE RR 0.85 (95% CI 0.54-1.34). Neither is significant.",
            "PMID 34131314: across the venous-thromboembolism economic "
            "evaluation corpus, INR appears only as an effectiveness input "
            "or as monitoring resource use. The priced clinical events are "
            "bleeding and recurrent VTE. Nothing prices an INR excursion "
            "AS AN EVENT.",
            "PMID 34999431: against the US-relevant clinically adjusted "
            "comparator, 'only time to the therapeutic INR was shortened' "
            "-- the benefit against the arm that matters collapses to a "
            "surrogate.",
            "econ/blocked_pathway_research: economic_outcome = NOT_FOUND. "
            "GIFT has no economic companion anywhere in its 168-article "
            "citation graph, and the pre-2017 US economics are atrial "
            "fibrillation, a population largely moved to direct oral "
            "anticoagulants.",
        ),
        reasoning=(
            "REFUSED ON THE OUTCOME QUESTION, WHICH SITS UPSTREAM OF THE "
            "COST AND UTILITY BLOCKERS AND DECIDES THEM. The only "
            "established effect is a composite whose significance is "
            "carried by an INR excursion, and no economic model prices an "
            "INR excursion as an event -- it is monitoring resource use. "
            "The two components that WOULD be monetisable, major bleeding "
            "and thromboembolism, are individually non-significant, and "
            "major bleeding rests on two events against eight. Attaching "
            "a major-bleeding cost and utility now would monetize a "
            "component the trial looked for and did not establish, using "
            "the significance of a composite that a costless surrogate "
            "earned. That the shared registry now makes those values "
            "available is precisely what makes the error available."),
        residual_limitations=(
            "CONFIRMED INDEPENDENTLY FROM THE UTILITY SIDE. A shared "
            "utility retrieval found NO severity-graded major-bleeding "
            "utility in the literature at all -- only a generic "
            "registry-recorded 'bleeding event' marginal effect of "
            "-0.031 (95% CI -0.059 to -0.003), which is not "
            "severity-graded and carries no episode duration. So even "
            "had the effect question passed, the utility needed to "
            "monetize it does not exist. Two independent retrievals "
            "reached the refusal by different routes.",
            "Reopenable on either of two specific findings: an "
            "event-endpoint trial or pooled analysis showing a significant "
            "effect on major bleeding or thromboembolism against a "
            "CLINICALLY ADJUSTED comparator, or an economic evaluation "
            "that prices an INR excursion as an event with a defensible "
            "resource basis.",
            "Pooled bleeding estimates across overlapping meta-analyses "
            "range from RR 0.35 to RR 0.50 and flip the significance of "
            "INR>=4, so no pooled figure is stable enough to serve as an "
            "input even if the comparator question were resolved.")),

    # ── Workstream 4: cost-consequence, testing cascade only ────────
    "benefit:reproductive:cftr_partner_screening": Adjudication(
        economic_pathway_id="benefit:reproductive:cftr_partner_screening",
        endpoint=TerminalEndpoint
        .VALIDATED_REPRODUCTIVE_COST_CONSEQUENCE_NUMERIC,
        effect_verdict=EffectVerdict.EFFECT_SCENARIO_ONLY,
        aggregation_role=AggregationRole.NON_AGGREGATABLE,
        retires_blockers=("COST", "TRANSPORTABILITY", "UNCERTAINTY"),
        blocker_dispositions={
            "COST": BlockerDisposition.SATISFIED,
            "TRANSPORTABILITY": BlockerDisposition.SATISFIED,
            "UNCERTAINTY": BlockerDisposition.MOOT_DOWNSTREAM},
        monetisable_outcome=(
            "the testing cascade's resource use only. No health outcome "
            "is monetized and none may be"),
        evidence=(
            "CPT 81220, CFTR common variants: $556.60, CMS Clinical "
            "Laboratory Fee Schedule CY2026 Q3V1.",
            "CPT 81221, known familial variant: $97.22, same schedule.",
            "CPT 81222, duplication/deletion: $435.07, same schedule.",
            "CPT 81223, full gene sequence: $499.00, same schedule.",
            "Transportability retired by REPLACEMENT, not adjustment: the "
            "prior inputs were non-US and are discarded rather than "
            "rebased, because a foreign fee schedule is a different "
            "resource-and-price bundle, not the same one in another "
            "currency.",
        ),
        reasoning=(
            "CLOSES AS A COST-CONSEQUENCE NUMERIC AND NOTHING MORE. The "
            "construct is resource use in the testing cascade, priced "
            "from current US fee-schedule components. No monetary value "
            "is attached to an avoided affected birth, no child lifetime "
            "treatment cost is booked as a benefit, and no QALY or net "
            "monetary benefit is produced -- the beneficiary of a "
            "reproductive decision is a different person from the one "
            "being reported on, and converting reproductive choice into "
            "personal net benefit is refused on principle rather than "
            "for want of a number."),
        residual_limitations=(
            "THE COUNSELING COMPONENT CANNOT BE PRICED AT ALL, and is "
            "reported as UNPRICED rather than as zero. CPT 96040 has no "
            "row in the CY2026 physician fee schedule and is absent from "
            "the laboratory schedule, so no Medicare payment amount "
            "exists; the 99401-99404 preventive-counseling series is "
            "status N, non-covered, and computing an amount from relative "
            "value units for a non-covered code would be fictitious. No "
            "commercial price was retrieved. The reported cascade cost is "
            "therefore a LOWER BOUND on the true resource use.",
            "Every component is a Medicare administered rate used as a "
            "price proxy, and reproductive-age partners are not "
            "Medicare-eligible -- so nobody in the modeled population "
            "actually pays these amounts. Commercial prices were not "
            "retrieved. This is an applicability limitation on the level, "
            "not on the structure.",
            "Fee-schedule amounts carry price year 2026, forward of the "
            "portfolio's 2025 reference year. They are administratively "
            "set rather than market prices and are used as stated rather "
            "than deflated backwards.",
            "No US cost-consequence analysis of partner or cascade CF "
            "carrier screening was retrieved for external comparison; the "
            "nearest is a Canadian health-technology assessment, which "
            "its own economic review found not directly applicable even "
            "within its own jurisdiction.",
            "UNCERTAINTY is retired rather than satisfied: an "
            "administratively set fee schedule has no sampling "
            "distribution to characterize. The real variation is "
            "between the administered rate and an unretrieved commercial "
            "price, which is an applicability range and is reported as "
            "the alternative billing construction rather than as a "
            "confidence interval.")),

    # ── Workstream 1: the blocker was fabricated by the dashboard ───
    "benefit:monogenic:hboc_management": Adjudication(
        economic_pathway_id="benefit:monogenic:hboc_management",
        endpoint=TerminalEndpoint.VALIDATED_SCENARIO_NUMERIC,
        effect_verdict=EffectVerdict.EFFECT_SCENARIO_ONLY,
        aggregation_role=AggregationRole.BENCHMARK_ALTERNATE,
        retires_blockers=("UNCERTAINTY",),
        blocker_dispositions={"UNCERTAINTY": BlockerDisposition.NEVER_A_BLOCKER},
        monetisable_outcome=(
            "the published UK management arms, carried as scenarios in "
            "their own frame. No US point estimate is produced"),
        evidence=(
            "PMID 38334999 supplies both management arms and reports "
            "them as DOMINANT, with published probabilistic uncertainty: "
            "96.5% and 89.2% of simulations favor surgery. The "
            "uncertainty this row was listed as lacking was present all "
            "along.",
            "Utilities from PMID 16855129 and PMID 24535675; costs from "
            "the same 2024 analysis in 2021 GBP.",
        ),
        reasoning=(
            "THE UNCERTAINTY BLOCKER WAS AN ARTIFACT OF OUR OWN "
            "DASHBOARD, not a gap in the evidence. The derivation "
            "appended UNCERTAINTY to any scenario row lacking another "
            "blocker; this row in fact carries published probabilistic "
            "uncertainty. What actually prevents a headline number is "
            "TRANSPORTABILITY, and it is terminal rather than "
            "actionable: the arms are UK payer, 2021 GBP, discounted at "
            "3.5% for both costs and health against this portfolio's US "
            "3% reference case, and the published result is DOMINANCE "
            "reported as a negative ratio rather than a cost per QALY. "
            "None of that is a price-year problem, so none of it is "
            "rebasable -- a different comparator, discount convention "
            "and population is a different decision problem. The arms "
            "are therefore carried as scenarios in their own frame and "
            "may not aggregate."),
        residual_limitations=(
            "A negative ICER is dominance, not a cost per QALY. Quoting "
            "it as a ratio would invert its meaning.",
            "Comparator is age-based population screening in a UK "
            "setting; the US decision problem differs, so this is a "
            "STRUCTURAL mismatch rather than a rebasable one.",
            "Assigned BENCHMARK_ALTERNATE: the BRCA1 lifetime archetype "
            "under construction addresses the same decision problem with "
            "a US frame and will supersede these arms. Both must never "
            "contribute to one total.")),

    # ── Workstream 2: two models of one decision ────────────────────
    "benefit:pgx:clopidogrel": Adjudication(
        economic_pathway_id="benefit:pgx:clopidogrel",
        endpoint=TerminalEndpoint.ABSORBED_AS_ALTERNATE,
        effect_verdict=EffectVerdict.EFFECT_SCENARIO_ONLY,
        aggregation_role=AggregationRole.BENCHMARK_ALTERNATE,
        retires_blockers=("UNCERTAINTY",),
        blocker_dispositions={"UNCERTAINTY": BlockerDisposition.SATISFIED},
        monetisable_outcome=(
            "the composite already priced by the direct published arm; the "
            "scenario row models the same decision a second way"),
        evidence=(
            "The direct arm and the scenario row share one "
            "economic_pathway_id, one intervention, one comparator and one "
            "outcome. They are two models of ONE economic decision.",
            "PMID 35652783 supplies the direct arm: ΔCost -527 per person, "
            "ΔQALY +0.0027, dominant in 97.1% of simulations, Veterans "
            "Health Administration perspective, 12 months, 2020 USD.",
            "PMID 39379363 is the measured counterweight: observed "
            "within-trial total costs were HIGHER under genotype-guided "
            "care, $21,245 against $19,891, P=0.02.",
        ),
        reasoning=(
            "Not a separate economic success. The scenario row is an "
            "alternative model of the decision the direct row already "
            "owns, so it is assigned BENCHMARK_ALTERNATE: it may be "
            "reported and compared, and it may never add to the portfolio "
            "total. Its uncertainty blocker is retired by the direct "
            "arm's published probabilistic result rather than by inventing "
            "a distribution for the scenario, and the disagreement between "
            "a modeled dominance and a measured cost increase is itself "
            "the uncertainty worth reporting."),
        residual_limitations=(
            "The direct arm imports a non-significant effect as though "
            "established, so neither model is headline-eligible.",)),
}


def adjudication(pathway: str) -> Adjudication | None:
    return ADJUDICATIONS.get(pathway)


#: The five that were open at sprint start. Anything still absent from
#: ADJUDICATIONS at sprint end is an unfinished pathway.
OPEN_AT_SPRINT_START = (
    "benefit:monogenic:hboc_management",
    "benefit:pgx:clopidogrel",
    "benefit:pgx:warfarin_dosing",
    "benefit:reproductive:cftr_partner_screening",
    "benefit:pgx:irinotecan_dosing",
)


def still_open() -> tuple[str, ...]:
    return tuple(p for p in OPEN_AT_SPRINT_START
                 if p not in ADJUDICATIONS)


def retired_blockers() -> dict[str, tuple[str, ...]]:
    return {p: a.retires_blockers for p, a in ADJUDICATIONS.items()}


def audit() -> dict:
    from collections import Counter
    return {
        "open_at_sprint_start": len(OPEN_AT_SPRINT_START),
        "adjudicated": len(ADJUDICATIONS),
        "still_open": still_open(),
        "endpoints": dict(Counter(a.endpoint.value
                                  for a in ADJUDICATIONS.values())),
        "numeric_closures": [p for p, a in ADJUDICATIONS.items()
                             if a.endpoint.carries_a_number],
        "aggregatable": [p for p, a in ADJUDICATIONS.items()
                         if a.aggregation_role.enters_subtotal],
        "blockers_retired": sum(len(a.retires_blockers)
                                for a in ADJUDICATIONS.values()),
        "blocker_dispositions": dict(Counter(
            d.value for a in ADJUDICATIONS.values()
            for d in a.blocker_dispositions.values())),
        "evidence_actually_obtained": sum(
            1 for a in ADJUDICATIONS.values()
            for d in a.blocker_dispositions.values()
            if d.implies_evidence_was_obtained),
    }
