# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""What a search for the missing evidence actually returned, per pathway.

EIGHT PATHWAYS ARE BLOCKED AND THE REASON IS NOT THE ONE ANYONE EXPECTS.
The gate vector says effect evidence blocks six of eight, but comparator
admissibility and transportability block ALL eight. That distinction
decides what would close them: an unsupported effect needs a trial, an
inadmissible comparator needs an economic evaluation matching the
decision problem. Those are different research programs with
different costs, and conflating them makes every gap look like it
needs a decade.

SO THE SEARCH HAS TWO AXES AND THIS MODULE KEEPS THEM SEPARATE.
A pathway can have a qualifying effect estimate and no admissible
economic arm, or the reverse. Collapsing them into one
`research_outcome` would let a found cost-effectiveness analysis
paper over a missing effect, which is the substitution PART 28
explicitly forbids.

THIS MODULE CANNOT PROMOTE ANYTHING. It records citations and search
provenance; the gate modules keep the verdicts. The coupling runs one
way only -- a gate verdict may cite a record id here, and a test
resolves every cited id to a real record -- because "found a paper"
and "passed a gate" are different facts and the second is not implied
by the first. No effect magnitude lives here: `intervention_effect`
remains the single authority for what a model consumes, and a second
home for an RRR is how a registry drifts from the engine it documents.

NOT_FOUND IS A RESULT, NOT A FAILURE TO GET ONE, but only if it is
falsifiable. An absence recorded without the query, the sources
queried, the date, and -- the field most often skipped -- the criteria
that WOULD have made a hit qualify, is an assertion wearing a result's
clothes. Anyone re-running it must be able to know what was looked for
and disagree with it.
"""
from __future__ import annotations
# Restructure Phase 5: `econ.blocked_pathway_research` (the old name) is an alias of this module; registering it before anything else
# runs keeps an import of the old name that happens while this module loads (an import cycle) working as before.
import sys as _sys  # noqa: E402
if __name__ != "__main__":   # run as a script, it stays a separate copy, as before
    _sys.modules["econ.blocked_pathway_research"] = _sys.modules[__name__]
    setattr(_sys.modules["econ"], "blocked_pathway_research", _sys.modules[__name__])

from dataclasses import dataclass
from enum import Enum


class SearchOutcome(str, Enum):
    """What the literature returned, independent of what any gate does."""

    #: No search has been run. Distinct from NOT_FOUND, which is a
    #: finding. Conflating them is how an unasked question becomes a
    #: settled absence.
    NOT_SEARCHED = "NOT_SEARCHED"
    #: Searched to protocol; nothing of the qualifying genre exists.
    NOT_FOUND = "NOT_FOUND"
    #: Sources exist and none meets the criteria. Materially different
    #: from NOT_FOUND: it means the question HAS been studied and the
    #: answer does not support the model, which no further searching
    #: will change.
    FOUND_NON_QUALIFYING = "FOUND_NON_QUALIFYING"
    #: At least one source of the right genre meeting the criteria.
    #: Still says nothing about whether a gate opens.
    FOUND_QUALIFYING = "FOUND_QUALIFYING"

    @property
    def is_a_closable_gap(self) -> bool:
        """Whether more searching could change the answer.

        FOUND_NON_QUALIFYING is not a gap. The evidence was sought,
        it was found, and it does not support the claim -- treating
        that as "keep looking" is how a refuted pathway survives.
        """
        return self in (SearchOutcome.NOT_SEARCHED, SearchOutcome.NOT_FOUND)


class GateBearing(str, Enum):
    """Which gate a citation speaks to.

    Findings arrive mixed -- a positive predictive value bears on model
    completeness, a missing price year on comparator, a durability
    limit on precision. Filing them all under "evidence" loses the only
    thing that makes them actionable.
    """

    EFFECT = "EFFECT"
    COMPARATOR = "COMPARATOR"
    TRANSPORTABILITY = "TRANSPORTABILITY"
    ATTRIBUTION = "ATTRIBUTION"
    PRECISION = "PRECISION"
    MODEL_COMPLETENESS = "MODEL_COMPLETENESS"
    #: Context that constrains interpretation without deciding a gate,
    #: e.g. a utilization shift that may have emptied the population.
    CONTEXT = "CONTEXT"


@dataclass(frozen=True)
class SearchProtocol:
    """What was asked, where, when, and what would have counted."""

    query: str
    sources: tuple[str, ...]
    searched_on: str
    #: The inclusion rule. Without it a NOT_FOUND cannot be argued with.
    qualifying_criteria: str

    @property
    def is_falsifiable(self) -> bool:
        return bool(self.query and self.sources
                    and self.searched_on and self.qualifying_criteria)


@dataclass(frozen=True)
class Citation:
    """One source, recorded as it states itself."""

    record_id: str
    pmid: str
    design: str
    population: str
    comparator_arm: str
    outcome: str
    #: Per carrier, per tested, or per randomized. One pathway here
    #: differs tenfold between the first two from a single trial.
    denominator: str
    #: Verbatim, including the interval. A point estimate recorded
    #: without its interval cannot be precision-gated later.
    estimate: str
    significant: bool | None
    bears_on: GateBearing
    note: str = ""


@dataclass(frozen=True)
class EconomicArm:
    """A published economic evaluation, in the axes admissibility uses.

    RECORDED SO THE CHECK CAN BE RUN, NOT SO IT CAN BE SKIPPED. A US
    analysis existing does not make a comparator admissible; the eight
    structural axes decide that, and they are only decidable if the
    arm is written down in them.
    """

    record_id: str
    pmid: str
    decision_problem: str
    intervention: str
    comparator: str
    denominator: str
    outcome: str
    population: str
    perspective: str
    time_horizon: str
    #: Empty means UNSTATED, which blocks rebasing and is itself a
    #: finding rather than a gap in this record.
    price_year: str
    currency: str
    discount_rate: str
    delta_cost: str = ""
    delta_qaly: str = ""
    icer: str = ""
    #: Who paid. On one pathway in this set the manufacturer authored
    #: or funded most of the favorable economics, so an unrecorded
    #: funding source is a missing variable, not a missing courtesy.
    funding: str = ""
    note: str = ""


@dataclass(frozen=True)
class PathwayResearch:
    """Both axes for one pathway, plus what the search concluded."""

    pathway: str
    priority: int
    question: str

    effect_outcome: SearchOutcome = SearchOutcome.NOT_SEARCHED
    effect_protocol: SearchProtocol | None = None
    effect_citations: tuple[Citation, ...] = ()

    economic_outcome: SearchOutcome = SearchOutcome.NOT_SEARCHED
    economic_protocol: SearchProtocol | None = None
    economic_arms: tuple[EconomicArm, ...] = ()

    other_citations: tuple[Citation, ...] = ()
    conclusion: str = ""
    #: PART 28's default and this module's: absent qualifying evidence,
    #: the model stays blocked. Set False only where a gate module has
    #: independently recorded a pass.
    blocked_after_research: bool = True

    @property
    def searched(self) -> bool:
        return (self.effect_outcome is not SearchOutcome.NOT_SEARCHED
                or self.economic_outcome is not SearchOutcome.NOT_SEARCHED)

    @property
    def record_ids(self) -> tuple[str, ...]:
        return tuple(c.record_id for c in
                     self.effect_citations + self.other_citations) + tuple(
                         a.record_id for a in self.economic_arms)


#: Priority order as set for this pass. Stubbed NOT_SEARCHED until a
#: protocol and its results are recorded; an empty stub asserts nothing.
SEARCHED = "2026-09-14"
_SOURCES = ("Europe PMC REST", "NCBI efetch", "PMC full text")

#: What would have counted as a qualifying EFFECT hit, everywhere.
#: A guideline states what to do given a genotype; a cost-effectiveness
#: analysis consumes an effect; an association study establishes who is
#: at risk. None of the three measures what testing ACHIEVES, so none
#: can qualify however strong it is.
_EFFECT_CRITERIA = (
    "RCT, implementation trial, comparative cohort or meta-analysis "
    "estimating GENOTYPE-GUIDED MANAGEMENT vs USUAL CARE on the "
    "monetized clinical outcome, significant, with a stated denominator. "
    "Guidelines, labels, cost-effectiveness analyses and genotype-"
    "association studies are excluded by genre, not by quality.")

_ECON_CRITERIA = (
    "US-perspective economic evaluation whose decision problem, "
    "comparator, denominator, outcome, population, perspective and "
    "horizon match the modeled arm, with a stated price year.")


RESEARCH: dict[str, PathwayResearch] = {
    "clopidogrel": PathwayResearch(
        "clopidogrel", 1,
        "Does genotype-guided antiplatelet selection reduce MACE versus "
        "OBSERVED US practice, and does any US evaluation model "
        "ischemia, bleeding and drug cost together?",
        effect_outcome=SearchOutcome.FOUND_NON_QUALIFYING,
        effect_protocol=SearchProtocol(
            "CYP2C19 genotype-guided antiplatelet vs conventional, MACE; "
            "TAILOR-PCI citation graph (320 citing articles) traversed",
            _SOURCES, SEARCHED, _EFFECT_CRITERIA),
        effect_citations=(
            Citation(
                "clopidogrel.effect.popular_genetics", "31479209",
                "RCT, n=2488, Netherlands, primary PCI/STEMI",
                "STEMI undergoing primary PCI",
                "standard treatment with ticagrelor or prasugrel",
                "thrombotic events; bleeding", "per tested",
                "thrombotic absolute difference -0.7 percentage points "
                "(95% CI -2.0 to 0.7), P<0.001 for NONINFERIORITY; "
                "bleeding HR 0.78 (95% CI 0.61 to 0.98), P=0.04",
                significant=True, bears_on=GateBearing.EFFECT,
                note="THE MOST COMPARATOR-ADMISSIBLE ESTIMATE IN THE "
                     "LITERATURE and it does not say what the model "
                     "needs. What it establishes is LESS BLEEDING at "
                     "NON-INFERIOR ischemic risk -- a de-escalation "
                     "benefit against universal potent P2Y12. The "
                     "engine monetizes averted ischemic events against "
                     "clopidogrel. Opposite direction, opposite arm."),
            Citation(
                "clopidogrel.effect.ma_2026", "40788330",
                "meta-analysis, 10 trials, 4300 patients", "PCI",
                "conventional", "MACE", "strategy level",
                "MACE RR 0.66 (0.49-0.88); mortality RR 0.59 (0.37-0.95)",
                significant=True, bears_on=GateBearing.EFFECT,
                note="REJECTED ON ARITHMETIC. A pooled n of 4300 cannot "
                     "contain TAILOR-PCI (n=5302) alone, so the two "
                     "largest strategy trials are absent and the "
                     "estimate is carried by small trials. A favorable "
                     "pooled figure that excludes the definitive trial "
                     "is not evidence, it is selection."),
            Citation(
                "clopidogrel.effect.ma_2023", "37025677",
                "meta-analysis, 7 RCTs, 8451 patients", "ACS/PCI",
                "conventional", "MACE", "strategy level",
                "MACE RR 0.64 (0.54-0.76); major bleeding RR 0.86 "
                "(0.65-1.13)",
                significant=True, bears_on=GateBearing.EFFECT,
                note="NOT A GENOTYPE ESTIMATE. The guided arm pools "
                     "PLATELET-FUNCTION-guided trials with genotype-"
                     "guided ones. Those are different tests with "
                     "different costs and different information."),
            Citation(
                "clopidogrel.effect.implementation_us", "35156424",
                "observational implementation, 9 US centers",
                "post-PCI loss-of-function carriers",
                "alternative therapy vs clopidogrel WITHIN carriers",
                "MACE", "per carrier",
                "adjusted HR 0.56 (95% CI 0.39-0.82)",
                significant=True, bears_on=GateBearing.EFFECT,
                note="BARRED, AND THIS IS THE MOST TEMPTING ITEM IN THE "
                     "SET: significant, US, large. It measures a DRUG "
                     "contrast among people already genotyped, not the "
                     "effect of genotyping. Everyone in both arms was "
                     "tested, so it cannot price a test."),
        ),
        economic_outcome=SearchOutcome.FOUND_QUALIFYING,
        economic_protocol=SearchProtocol(
            "US cost-effectiveness of CYP2C19-guided P2Y12 selection "
            "with an observed practice-mix baseline",
            _SOURCES, SEARCHED, _ECON_CRITERIA),
        economic_arms=(
            EconomicArm(
                "clopidogrel.econ.vha_2023", "35652783",
                "CYP2C19 testing vs no testing before P2Y12 selection",
                "CYP2C19-guided P2Y12 selection",
                "observed VHA prescribing mix: 74% clopidogrel, "
                "5% prasugrel, 21% ticagrelor at baseline without testing",
                "per tested",
                "composite of non-fatal MI, non-fatal stroke, non-fatal "
                "bleeding (BARC 2-3), CV death",
                "Veterans undergoing PCI for ACS",
                "Veterans Health Administration", "12 months",
                "2020", "USD", "not stated; 12-month horizon",
                delta_cost="-$527 per person ($4785 vs $5311)",
                delta_qaly="+0.0027", icer="dominant in 97.1% of simulations",
                funding="VHA",
                note="THE ONLY ARM IN THIS PORTFOLIO THAT CLEARS "
                     "COMPARATOR AND TRANSPORTABILITY, and it still "
                     "cannot promote the pathway, for a reason worth "
                     "stating precisely. It describes TAILOR-PCI as a "
                     "'34% improvement in CV events' -- the HR 0.66 "
                     "point estimate restated as established, with no "
                     "mention of P=.06 or an interval crossing 1. A "
                     "model that consumes a non-significant effect "
                     "cannot be the source of one. Promoting on this "
                     "arm would launder the exact failure the effect "
                     "gate caught. Second limit: the saving is driven "
                     "by a 20% drug-cost decrease under Federal Supply "
                     "Schedule pricing, which a commercial US payer "
                     "does not inherit."),
            EconomicArm(
                "clopidogrel.econ.tailor_pci_costs", "39379363",
                "observed within-trial cost of genotype-guided care",
                "genotype-guided antiplatelet", "clopidogrel for all",
                "per randomized",
                "direct and total medical cost; no QALY",
                "TAILOR-PCI participants", "US, Mayo Clinic cost data",
                "trial follow-up", "", "USD", "not applicable",
                delta_cost="direct $20,682 vs $19,747 (p=0.11); "
                           "TOTAL $21,245 vs $19,891 (p=0.02), driven "
                           "by ticagrelor cost",
                funding="not stated",
                note="THE ONLY OBSERVED US COST COMPARISON, AND IT "
                     "POINTS THE OTHER WAY. Modeled evaluations report "
                     "dominance; measured costs inside the trial are "
                     "significantly HIGHER under genotype-guided care. "
                     "When a model and a measurement of the same "
                     "strategy disagree in sign, the model does not get "
                     "to be the headline."),
        ),
        conclusion=(
            "THE ECONOMIC GAP IS CLOSABLE AND THE EFFECT GAP IS NOT. "
            "A US arm with a genuine practice-mix comparator exists "
            "(35652783) and it models ischemia, bleeding and drug cost "
            "together, so the one-sidedness objection is answerable. "
            "But it imports a non-significant effect as established, "
            "and the only measured US cost comparison (39379363) is "
            "cost-INCREASING. Promoting here would publish a number "
            "whose effect input the engine has already refused."),
        blocked_after_research=True),

    "warfarin_dosing": PathwayResearch(
        "warfarin_dosing", 2,
        "Is there an EVENT endpoint -- not INR, not time in therapeutic "
        "range -- for genotype-guided versus clinically guided dosing, "
        "and any US evaluation in GIFT's orthopedic population?",
        effect_outcome=SearchOutcome.FOUND_NON_QUALIFYING,
        effect_protocol=SearchProtocol(
            "genotype-guided vs clinically guided warfarin dosing, "
            "event endpoints; GIFT citation graph (168 citing) traversed",
            _SOURCES, SEARCHED, _EFFECT_CRITERIA),
        effect_citations=(
            Citation(
                "warfarin.effect.ma_2022", "34999431",
                "meta-analysis, 27 RCTs, 9906 patients",
                "warfarin initiation", "mixed: clinical algorithm AND "
                "fixed loading dose",
                "major bleeding; thromboembolism", "per tested",
                "major bleeding RR 0.50 (0.33-0.75), P=0.0008; "
                "thromboembolism RR 0.69 (0.49-0.96), P=0.03",
                significant=True, bears_on=GateBearing.COMPARATOR,
                note="ANSWERS THE POOLING QUESTION AGAINST POOLING, "
                     "using its own pre-specified subgroup: against "
                     "FIXED dosing four efficacy outcomes improved, but "
                     "against CLINICALLY ADJUSTED dosing 'only time to "
                     "the therapeutic INR was shortened'. US practice "
                     "is the clinical algorithm. So the pooled figure "
                     "is carried by a comparator the US does not use, "
                     "and against the arm that matters the benefit "
                     "collapses to a surrogate."),
            Citation(
                "warfarin.effect.ma_2018a", "29704269",
                "meta-analysis, 18 trials, 5230 patients",
                "warfarin initiation", "mixed",
                "bleeding; thromboembolism; INR>=4", "per tested",
                "all bleeding RR 0.82 (0.69-0.98); thromboembolism "
                "RR 0.84 (0.56-1.26), P=0.40; INR>=4 RR 0.87 (0.78-0.98)",
                significant=None, bears_on=GateBearing.PRECISION),
            Citation(
                "warfarin.effect.ma_2018b", "29402419",
                "meta-analysis, 20 RCTs, 5980 patients",
                "warfarin initiation", "mixed",
                "major bleeding; thromboembolism; INR>=4", "per tested",
                "major bleeding RR 0.35 (0.20-0.63); thromboembolism "
                "RR 0.81 (0.56-1.17), P=0.25; INR>=4 RR 0.89 "
                "(0.80-1.00), P=0.06 NOT significant",
                significant=None, bears_on=GateBearing.PRECISION,
                note="INSTABILITY, NOT CONFIRMATION. Across three "
                     "meta-analyses of a largely OVERLAPPING trial set, "
                     "major bleeding runs RR 0.35 to 0.50 and INR>=4 "
                     "flips significance. Agreement in direction is not "
                     "agreement in magnitude, and a parameter that "
                     "moves by 40% depending on who pooled it cannot be "
                     "an engine input."),
        ),
        economic_outcome=SearchOutcome.NOT_FOUND,
        economic_protocol=SearchProtocol(
            "US economic evaluation of genotype-guided warfarin dosing "
            "in an orthopedic or VTE population, 2017 onward; "
            "established three ways: GIFT citation graph screened for "
            "cost/QALY/arthroplasty terms, targeted title query, and "
            "PMID 34131314 systematic review of VTE genetic-guided "
            "economic evaluations",
            _SOURCES, SEARCHED, _ECON_CRITERIA),
        other_citations=(
            Citation(
                "warfarin.context.vte_econ_review", "34131314",
                "systematic review of economic evaluations",
                "venous thromboembolism", "various", "various",
                "per tested",
                "ten eligible studies, all model-based, split between "
                "North America and Europe; populations aged 20-60 at "
                "baseline, i.e. VTE treatment and thrombophilia rather "
                "than orthopedic surgical prophylaxis",
                significant=None, bears_on=GateBearing.COMPARATOR,
                note="ESTABLISHES TWO ABSENCES AT ONCE. First, the "
                     "review states its effectiveness estimates 'were "
                     "not based on any trials of genetic testing in "
                     "patients with VTE' -- so the existing economics "
                     "rest on borrowed effects. Second, INR appears "
                     "only as an effectiveness input or as monitoring "
                     "resource use; the priced events are bleeding and "
                     "recurrent VTE. Nothing prices an INR excursion AS "
                     "AN EVENT, which is what GIFT's significant "
                     "composite is substantially carried by."),
        ),
        conclusion=(
            "NOT_FOUND, AND THE ABSENCE IS STRUCTURAL RATHER THAN "
            "INCIDENTAL. GIFT has no economic companion anywhere in its "
            "168-article citation graph, and the pre-2017 US warfarin "
            "economics are atrial fibrillation -- a population that has "
            "largely moved to direct oral anticoagulants, so the "
            "modeled decision is receding rather than waiting to be "
            "costed. Meanwhile the significant composite remains "
            "carried by a component no economic model prices as an "
            "event. Both gates stay shut."),
        blocked_after_research=True),
    "thiopurines_azathioprine_6_mercaptopurine": PathwayResearch(
        "thiopurines_azathioprine_6_mercaptopurine", 3,
        "What does genotyping add BEYOND routine blood-count monitoring, "
        "and is there any evaluation longer than 20 weeks, from a "
        "healthcare perspective, or including NUDT15?",
        effect_outcome=SearchOutcome.FOUND_NON_QUALIFYING,
        effect_protocol=SearchProtocol(
            "TPMT and NUDT15 genotype-guided thiopurine dosing vs usual "
            "care; myelosuppression; NUDT15-inclusive cohorts",
            _SOURCES, SEARCHED, _EFFECT_CRITERIA),
        effect_citations=(
            Citation(
                "thiopurines.effect.nudt15_uk", "40548539",
                "genotype-first reverse-phenotyping case-matched cohort, "
                "UK NIHR IBD Bioresource",
                "thiopurine-treated IBD; 1.3% of Europeans and 11.7% of "
                "South Asians carried a variant allele",
                "none -- carriers compared with non-carriers",
                "severe myelosuppression", "per carrier",
                "11.3% vs 0.95%, p<0.001; numbers needed to genotype "
                "786 (95% CI 451-3045) European and 23 (16-36) South Asian",
                significant=True, bears_on=GateBearing.EFFECT,
                note="ESTABLISHES WHO IS AT RISK, NOT WHAT TESTING "
                     "ACHIEVES -- a genotype-association contrast, so "
                     "non-qualifying by genre. Worth recording anyway "
                     "for the 34-fold ancestry gap in numbers needed to "
                     "genotype, and because its authors revise their "
                     "own earlier risk estimate DOWN, citing recall and "
                     "severity bias."),
        ),
        economic_outcome=SearchOutcome.FOUND_NON_QUALIFYING,
        economic_protocol=SearchProtocol(
            "thiopurine pharmacogenomic economic evaluation with a "
            "horizon beyond 20 weeks, a healthcare perspective, or a US "
            "setting; and any study isolating the increment over routine "
            "blood-count monitoring",
            _SOURCES, SEARCHED, _ECON_CRITERIA),
        economic_arms=(
            EconomicArm(
                "thiopurines.econ.nhs_2025", "40548539",
                "TPMT+NUDT15 genotyping vs TPMT-enzyme practice, "
                "WITH BLOOD-TEST MONITORING HELD FIXED at 8 tests in "
                "the first year",
                "TPMT and NUDT15 genotyping", "TPMT enzyme testing",
                "per tested", "severe thiopurine-induced myelosuppression",
                "thiopurine-treated IBD", "NHS", "1 year",
                "2024", "GBP", "not stated; 1-year horizon",
                delta_cost="GBP 34", delta_qaly="0.00001",
                icer="GBP 2.67 million per QALY overall; 2.43M European; "
                     "3.57M South Asian",
                funding="not stated",
                note="THE DECISIVE RECORD FOR THIS PATHWAY, because it "
                     "isolates exactly the increment attribution needs. "
                     "Holding monitoring fixed, genotyping moves severe "
                     "myelosuppression by 0.04 percentage points and "
                     "buys 1e-5 QALYs at a cost per QALY in the "
                     "millions. The paper's own route to cost-"
                     "effectiveness is DE-ESCALATING MONITORING in "
                     "non-carriers -- about 20% of thiopurine costs are "
                     "monitoring. That is a different decision problem "
                     "from the one the engine models: it prices fewer "
                     "blood tests, not fewer events. It corroborates "
                     "TOPIC's null under a healthcare perspective and a "
                     "longer horizon rather than overturning it."),
            EconomicArm(
                "thiopurines.econ.ped_all_canada", "21344614",
                "TPMT genotyping or phenotyping vs weight-based dosing",
                "TPMT testing", "weight-based dosing", "per tested",
                "life-months", "pediatric acute lymphoblastic leukemia",
                "Canadian health care system", "3 months",
                "", "CAD", "not stated",
                delta_cost="$277 ($112, $442) per child genotyping; "
                           "$298 phenotyping",
                icer="not cost-effective",
                funding="not stated",
                note="Neither testing intervention showed a survival "
                     "benefit against weight-based dosing."),
        ),
        conclusion=(
            "THE ATTRIBUTION QUESTION IS NOW ANSWERED, AND IT ANSWERS "
            "AGAINST THE PATHWAY. The increment of genotyping over "
            "routine monitoring is not unknown -- it has been measured "
            "with monitoring held fixed, and it is 1e-5 QALYs at "
            "millions per QALY. Where value exists it comes from doing "
            "FEWER BLOOD TESTS in non-carriers, which is a monitoring-"
            "frequency decision, not an event-prevention one. No US "
            "evaluation exists in any population. A narrow gap remains: "
            "nothing quantifies the standalone detection yield of "
            "routine monitoring, and the one large monitoring-interval "
            "study could not condition on TPMT at all."),
        blocked_after_research=True),
    "abacavir": PathwayResearch(
        "abacavir", 4,
        "Is there a newer US evaluation of HLA-B*57:01 screening, what "
        "price year does the existing one use, and does any model carry "
        "the 47.9% positive predictive value?",
        effect_outcome=SearchOutcome.FOUND_QUALIFYING,
        effect_protocol=SearchProtocol(
            "HLA-B*57:01 screening vs no screening, immunologically "
            "confirmed abacavir hypersensitivity",
            _SOURCES, SEARCHED, _EFFECT_CRITERIA),
        effect_citations=(
            Citation(
                "abacavir.effect.predict1", "18256392",
                "randomized, double-blind, prospective trial",
                "abacavir-naive HIV-1 patients",
                "no screening before abacavir",
                "immunologically confirmed hypersensitivity reaction",
                "per tested",
                "0% vs 2.7%, P<0.001; negative predictive value 100%, "
                "positive predictive value 47.9%",
                significant=True, bears_on=GateBearing.EFFECT,
                note="THE ONE PATHWAY IN THE PORTFOLIO WHOSE EFFECT "
                     "GATE PASSES. Nothing retrieved supersedes it."),
        ),
        economic_outcome=SearchOutcome.NOT_FOUND,
        economic_protocol=SearchProtocol(
            "US cost-effectiveness analysis of HLA-B*57:01 screening "
            "after 2010; established by retrieving and screening all "
            "104 articles citing Schackman for cost, economic, QALY and "
            "budget terms, plus a title-scoped query",
            _SOURCES, SEARCHED, _ECON_CRITERIA),
        economic_arms=(
            EconomicArm(
                "abacavir.econ.schackman", "18784465",
                "universal HLA-B*57:01 testing vs no testing vs "
                "tenofovir-based initiation",
                "universal HLA-B*57:01 screening",
                "abacavir without screening; and tenofovir initiation",
                "per tested",
                "quality-adjusted life expectancy and lifetime direct "
                "medical cost",
                "US HIV patients initiating therapy",
                "US, direct medical", "lifetime",
                "2006", "USD", "3% annually, costs and effects",
                icer="$36,700 per QALY",
                funding="not stated",
                note="PRICE YEAR RECOVERED: 2006 USD, Red Book 2006 plus "
                     "the CMS fee schedule. That unblocks the REBASABLE "
                     "axis -- and rebasing would not rescue this arm, "
                     "which is the finding that matters. The paper "
                     "states its own enabling condition: universal "
                     "testing had the lower discounted lifetime cost "
                     "'as long as the monthly cost of abacavir-based "
                     "treatment was at least $2 lower than tenofovir "
                     "based treatment.' See the NADAC record -- that "
                     "differential has not merely narrowed, it has "
                     "changed sign."),
            EconomicArm(
                "abacavir.econ.kauf_2010", "20575592",
                "screening-informed abacavir vs tenofovir initiation",
                "HLA-B*57:01 screening-informed abacavir",
                "initiation with a tenofovir-containing regimen",
                "per tested",
                "hypersensitivity reactions averted; lifetime outcomes",
                "US HIV patients", "US healthcare system",
                "60-day decision tree plus lifetime simulation",
                "2007", "USD", "3% per year",
                delta_cost="+$17 per patient over 60 days",
                icer="dominant over tenofovir initiation (lifetime)",
                funding="includes authors affiliated with the abacavir "
                        "manufacturer",
                note="INADMISSIBLE ON THE DECISION PROBLEM. The lifetime "
                     "arm compares screening-informed abacavir against "
                     "TENOFOVIR INITIATION -- a drug-choice contrast, "
                     "not screening versus no screening. The 60-day arm "
                     "does compare screening versus none but reports "
                     "cost per patient with no QALYs."),
        ),
        other_citations=(
            Citation(
                "abacavir.context.nadac_2026", "",
                "Medicaid NADAC comparison file, effective 2026-08-19",
                "US generic acquisition cost",
                "abacavir-lamivudine vs emtricitabine-tenofovir DF",
                "monthly drug acquisition cost", "per unit, published",
                "abacavir-lamivudine 600-300mg $1.46884/unit; "
                "emtricitabine-tenofovir DF 200-300mg $0.50510/unit",
                significant=None, bears_on=GateBearing.COMPARATOR,
                note="THE CONDITION HAS INVERTED. Schackman required the "
                     "abacavir regimen to cost at least $2/month LESS "
                     "than tenofovir; at published NADAC unit prices the "
                     "abacavir backbone is roughly 2.9x MORE expensive. "
                     "Stated limit on this comparison: Schackman's "
                     "$1135/$1139 are full three-drug brand-era regimen "
                     "costs and NADAC is generic backbone acquisition "
                     "only, so the LEVELS are not comparable and no "
                     "rebased ICER can be computed from this record. "
                     "What is comparable is the SIGN of the backbone "
                     "differential, and it has flipped."),
            Citation(
                "abacavir.model.ppv", "18784465",
                "sensitivity analysis within the economic evaluation",
                "HLA-B*57:01 positive patients", "not applicable",
                "probability of confirmed hypersensitivity given a "
                "positive test", "per carrier",
                "47.9% per carrier, derived as 2.7% / 5.7% from the "
                "PREDICT-1 control arm, and varied in sensitivity analysis",
                significant=None, bears_on=GateBearing.MODEL_COMPLETENESS,
                note="ANSWERS THE OVERSTATEMENT CONCERN IN THE "
                     "PATHWAY'S FAVOR: the model does NOT credit every "
                     "screen-positive with an averted reaction. It "
                     "carries the per-carrier rate explicitly and tests "
                     "it. Filed against model completeness, not "
                     "comparator, because that is the gate it bears on."),
        ),
        conclusion=(
            "DOWNGRADE. This was the portfolio's closest pathway and "
            "the research moves it backwards rather than forwards. The "
            "recovered price year makes rebasing POSSIBLE and "
            "simultaneously shows rebasing is not the binding problem: "
            "the evaluation named a threshold condition on relative "
            "drug price, and that condition has reversed sign, which is "
            "a STRUCTURAL failure rather than a rebasable one. No US "
            "evaluation exists at current prices, and the only other US "
            "arm compares the wrong things and was written with "
            "manufacturer involvement. The effect remains the "
            "strongest in the portfolio; the economics beneath it have "
            "expired."),
        blocked_after_research=True),
    "tacrolimus_dosing": PathwayResearch(
        "tacrolimus_dosing", 5,
        "Does reaching target trough faster produce any clinical or cost "
        "consequence, against a comparator arm that already uses "
        "therapeutic drug monitoring?",
        effect_outcome=SearchOutcome.FOUND_NON_QUALIFYING,
        effect_protocol=SearchProtocol(
            "CYP3A5 genotype-guided tacrolimus dosing vs standard "
            "dosing; biopsy-proven acute rejection, graft survival",
            _SOURCES, SEARCHED, _EFFECT_CRITERIA),
        effect_citations=(
            Citation(
                "tacrolimus.effect.tactique", "20393454",
                "RCT, n=280 renal transplant, France",
                "renal transplant recipients",
                "standard fixed initial daily regimen, both arms on "
                "therapeutic drug monitoring",
                "in-target trough at day 3; clinical endpoints",
                "per randomized",
                "in-target C0 at day 3 43.2% vs 29.1%, P=0.03; "
                "'the clinical end points were similar in the two groups'",
                significant=False, bears_on=GateBearing.ATTRIBUTION,
                note="MANAGEMENT CHANGED, HEALTH DID NOT -- the "
                     "surrogate moves significantly and the outcome "
                     "does not."),
            Citation(
                "tacrolimus.effect.tactique_followup", "26990694",
                "retrospective follow-up of the randomized cohort, "
                "n=236, beyond 5 years",
                "renal transplant recipients", "as randomized",
                "biopsy-proven acute rejection; graft survival",
                "per randomized",
                "rejection and graft survival similar between arms 'as "
                "well as between the patients who achieve the "
                "tacrolimus C0 target ranges earlier'",
                significant=False, bears_on=GateBearing.ATTRIBUTION,
                note="THIS IS THE DIRECT TEST OF THE SURROGATE, and it "
                     "is the strongest single item on this pathway. It "
                     "does not merely fail to find a benefit of "
                     "genotyping; it compares the people who ACTUALLY "
                     "reached target sooner against those who did not "
                     "and finds no difference. So the mechanism the "
                     "model would monetize is refuted at its own "
                     "hinge, not just unproven."),
            Citation(
                "tacrolimus.effect.shuker", "26714287",
                "RCT, n=240 living-donor renal transplant, Netherlands",
                "living-donor renal transplant recipients",
                "body-weight-based starting dose",
                "in-target trough at day 3; acute rejection",
                "per randomized",
                "in-target at day 3 37.4% vs 35.6%, p=0.79; acute "
                "rejection comparable, p=0.82",
                significant=False, bears_on=GateBearing.EFFECT,
                note="FAILS TO REPLICATE EVEN THE MANAGEMENT CHANGE."),
            Citation(
                "tacrolimus.effect.ma_2021", "33751414",
                "systematic review and meta-analysis of RCTs",
                "solid organ transplant", "conventional dosing",
                "acute rejection; graft survival", "per randomized",
                "in-range at steady state RR 1.40 (95% CI 1.14-1.72), "
                "p=0.001; acute rejection RR 1.00 (0.64-1.55), p=1.00; "
                "graft survival RR 1.02 (0.98-1.06), p=0.37",
                significant=False, bears_on=GateBearing.EFFECT,
                note="Concludes there is no utility in CYP3A5-based "
                     "pharmacogenetics for tacrolimus. Note its printed "
                     "delayed-graft-function figure has a point "
                     "estimate outside its own interval and is unusable "
                     "as published; only the non-significant direction "
                     "is safe to carry."),
        ),
        economic_outcome=SearchOutcome.FOUND_NON_QUALIFYING,
        economic_protocol=SearchProtocol(
            "US-perspective economic evaluation of CYP3A5 genotype-"
            "guided tacrolimus dosing, and any source linking faster "
            "target attainment to a downstream clinical or cost "
            "consequence",
            _SOURCES, SEARCHED, _ECON_CRITERIA),
        economic_arms=(
            EconomicArm(
                "tacrolimus.econ.us_2024", "38750044",
                "CYP3A5 genotype-guided tacrolimus dosing vs standard "
                "of care",
                "CYP3A5 genotype-guided dosing", "standard of care",
                "per tested",
                "cost per avoided event; no QALY reported",
                "solid organ transplant recipients",
                "US healthcare payer", "6 months",
                "", "USD", "not applicable; sub-1-year horizon",
                icer="$176,667 kidney; $364,000 liver; $12,982 heart; "
                     "$93,333 lung, per avoided event",
                funding="not stated",
                note="US PERSPECTIVE AND STILL INADMISSIBLE, for a "
                     "sharper reason than being surrogate-only. It "
                     "monetizes clinical events, but reaches them "
                     "THROUGH a time-in-therapeutic-range to outcome "
                     "mapping -- and that mapping is precisely what the "
                     "randomized follow-up tested and refuted. A model "
                     "that imports a causal step the trials have "
                     "falsified is worse than one that stops at a "
                     "surrogate. It also reports no QALY and states no "
                     "price year."),
        ),
        conclusion=(
            "REFUTED, NOT UNPROVEN, AND NO EVIDENCE COULD OPEN THE "
            "COMPARATOR GATE. Therapeutic drug monitoring is universal "
            "standard of care in transplantation, so the comparator arm "
            "learns the same thing within days by measurement; a "
            "no-monitoring arm does not exist and could not ethically "
            "be run. The genotype buys a few days of head start on a "
            "titration both arms complete. This pathway fails with "
            "ABUNDANT evidence rather than absent evidence, which makes "
            "it permanently closed rather than pending."),
        blocked_after_research=True),
    "irinotecan_dosing": PathwayResearch(
        "irinotecan_dosing", 6,
        "Does UGT1A1-guided dosing change a clinical endpoint, and does "
        "any model carry the efficacy loss that dose reduction risks?",
        effect_outcome=SearchOutcome.NOT_FOUND,
        effect_protocol=SearchProtocol(
            "UGT1A1 genotype-guided irinotecan dosing vs standard "
            "dosing; grade 3-4 neutropenia, diarrhea, hospitalization, "
            "treatment-related mortality; dose-REDUCTION strategies "
            "kept separate from dose-ESCALATION strategies",
            _SOURCES, SEARCHED,
            _EFFECT_CRITERIA + " Additionally the contrast must isolate "
            "UGT1A1 rather than pooling it with DPYD, and must compare "
            "guided against unguided rather than comparing genotypes "
            "within a guided strategy."),
        effect_citations=(
            Citation(
                "irinotecan.effect.prepare", "39641926",
                "randomized crossover implementation trial, Italy, "
                "n=563", "patients starting an actionable drug",
                "usual care", "toxicity in actionable genotype carriers",
                "per carrier, POOLED ACROSS GENES",
                "OR 0.1 (95% CI 0.0-0.8), P=.04 for carriers of ANY "
                "actionable genotype; 40 carriers total across DPYD and "
                "UGT1A1, of which 14 control-arm carriers were DPYD",
                significant=True, bears_on=GateBearing.EFFECT,
                note="THE CLOSEST THING TO A TRIAL AND IT CANNOT "
                     "ATTRIBUTE. The significant result belongs to a "
                     "pooled DPYD-plus-UGT1A1 carrier group; the "
                     "UGT1A1-specific control-arm count is roughly nine "
                     "by subtraction. Adherence to recommendations was "
                     "not mandatory. Splitting a pooled effect between "
                     "genes it was never estimated for is exactly the "
                     "substitution that is forbidden."),
            Citation(
                "irinotecan.effect.dutch_2026", "42276133",
                "observational, 6 Dutch hospitals, n=501 with 54 poor "
                "metabolizers", "metastatic colorectal cancer",
                "WITHIN the guided strategy: poor metabolizers at 70% "
                "dose vs fully dosed intermediate and normal metabolizers",
                "severe toxicity; febrile neutropenia; hospitalization",
                "per carrier",
                "severe toxicity 29.6% vs 34.0%, P=.52; febrile "
                "neutropenia 3.7% vs 5.8%, P=.76; hospitalization 14.8% "
                "vs 21.7%, P=.24",
                significant=False, bears_on=GateBearing.COMPARATOR,
                note="COMPARES ARMS INSIDE THE STRATEGY, so it shows "
                     "dose reduction equalizes risk but cannot price "
                     "the strategy against not having it. Its only "
                     "guided-versus-unguided fragment is nine poor "
                     "metabolizers who received a full dose by "
                     "accident."),
        ),
        economic_outcome=SearchOutcome.FOUND_NON_QUALIFYING,
        economic_protocol=SearchProtocol(
            "US-perspective cost-effectiveness analysis of UGT1A1 "
            "testing before irinotecan, and any source modeling "
            "efficacy loss from dose reduction",
            _SOURCES, SEARCHED, _ECON_CRITERIA),
        economic_arms=(
            EconomicArm(
                "irinotecan.econ.gold_2009", "19517472",
                "UGT1A1*28 testing with 25% dose reduction in "
                "homozygotes vs full-dose usual care",
                "UGT1A1*28 testing, irinotecan reduced 25% to "
                "131.25 mg/m2 in homozygotes",
                "usual care: full dose of irinotecan for all",
                "per patient tested",
                "quality-adjusted life expectancy; severe neutropenia",
                "metastatic colorectal cancer on FOLFIRI, Medicare age",
                "US Medicare payer", "lifetime",
                "2007", "USD", "3% per year, costs and QALYs",
                delta_cost="-$272.34 per patient tested",
                delta_qaly="0.073 quality-adjusted DAYS per patient "
                           "tested, about 0.0002 QALY",
                icer="usual care preferred in 72.0% of simulations; "
                     "testing dominant in 9.1%",
                funding="not stated",
                note="NOT ONE-SIDED, WHICH IS TO ITS CREDIT, AND IT "
                     "FAILS ANYWAY. It models the efficacy loss that "
                     "dose reduction risks and finds the conclusion "
                     "turns on it: efficacy after reduction must be at "
                     "least 98.4% of full-dose efficacy for testing to "
                     "be preferred. Under probabilistic analysis usual "
                     "care wins 72% of the time and the health gain is "
                     "under two quality-adjusted hours. CIRCULARITY: "
                     "its dose rule is taken from the FDA label, and "
                     "the label rests on pharmacokinetic and "
                     "association data, not a strategy trial -- so "
                     "monetizing this analysis while citing the label "
                     "as corroboration double-counts one non-trial "
                     "origin."),
        ),
        other_citations=(
            Citation(
                "irinotecan.context.fda_label", "",
                "current FDA labeling, three concurrent SPLs retrieved "
                "from openFDA", "patients receiving irinotecan",
                "not applicable", "labeling language", "not applicable",
                "'Consider UGT1A1 genotype testing for the *28 and *6 "
                "alleles'; 'consider a reduction in the starting dose "
                "by at least one level' for homozygous or compound "
                "heterozygous patients",
                significant=None, bears_on=GateBearing.CONTEXT,
                note="PERMISSIVE, NOT DIRECTIVE. The verb is 'consider' "
                     "in both places. Stronger than merely noting risk "
                     "because it names a dose action, and still not an "
                     "effect estimate."),
        ),
        conclusion=(
            "NOT_FOUND ON EFFECT. No randomized or comparative study "
            "isolates UGT1A1-guided dosing against unguided dosing on a "
            "clinical endpoint: the one significant trial pools UGT1A1 "
            "with DPYD, the largest cohort compares arms within the "
            "guided strategy, and the remainder are single-arm. The "
            "previously published figure for this pathway is "
            "unsourced -- no retrieved analysis reports it, and its "
            "closest numeric neighbor is a different currency, "
            "strategy and country. The US economic arm is admissible in "
            "structure but takes its dose rule from a label that has no "
            "trial beneath it, and its own probabilistic result favors "
            "usual care."),
        blocked_after_research=True),
    "simvastatin_myopathy_avoidance": PathwayResearch(
        "simvastatin_myopathy_avoidance", 7,
        "Is there event-endpoint evidence for genotype-guided statin "
        "prescribing, and does the 80 mg simvastatin population that "
        "generates the risk still exist after the 2011 FDA restriction?",
        effect_outcome=SearchOutcome.NOT_FOUND,
        effect_protocol=SearchProtocol(
            "SLCO1B1 genotype-guided statin prescribing vs usual care "
            "with a myopathy, rhabdomyolysis, discontinuation or "
            "adherence endpoint",
            _SOURCES, SEARCHED, _EFFECT_CRITERIA),
        effect_citations=(
            Citation(
                "statin.effect.ipicc", "33270123",
                "RCT, n=408, 8 VA Boston primary care practices",
                "statin-naive with elevated ASCVD risk; mean age 64.1; "
                "25 women (6.1%); 29% carried an increased-risk genotype",
                "genotype reported after 1 year rather than at baseline",
                "1-year change in LDL cholesterol -- A SURROGATE, under "
                "a NONINFERIORITY design", "per tested",
                "-1.1 (SE 1.2) vs -2.2 (SE 1.3) mg/dL; difference "
                "-1.1 mg/dL, 90% CI -4.1 to 1.8, P<.001 for "
                "noninferiority against a 10 mg/dL margin. Muscle "
                "symptoms were a secondary with 5 events in total, "
                "2 vs 3",
                significant=None, bears_on=GateBearing.EFFECT,
                note="THE ONLY RCT, AND IT ASKS A DIFFERENT QUESTION. "
                     "Its primary is a lipid surrogate framed as "
                     "noninferiority, which is a safety argument for "
                     "testing, not evidence that testing prevents "
                     "myopathy. The muscle-symptom count is five events "
                     "across 408 patients."),
            Citation(
                "statin.effect.cds_2023", "37232094",
                "retrospective chart review, 20,341 genotyped patients, "
                "SINGLE ARM with no concurrent usual-care comparator",
                "genotyped patients triggering a decision-support alert",
                "none", "alert response and order cancellation -- a "
                "PROCESS measure", "per alert",
                "182 patients generated 417 alerts; 150 of 182 (82.4%) "
                "received pharmacotherapy not increasing risk; order "
                "cancellation 94.1% vs 28.5% by genotyping timing",
                significant=None, bears_on=GateBearing.EFFECT,
                note="TITLE AND ENDPOINT DISAGREE, AND THE TITLE IS THE "
                     "ONE THAT WOULD HAVE BEEN CITED. It announces that "
                     "decision support 'reduces statin-associated "
                     "muscle symptoms risk'; what it measures is "
                     "whether clinicians canceled orders. There is no "
                     "comparator and no symptom endpoint. A pathway "
                     "search that stopped at titles would have "
                     "recorded this as the missing effect."),
            Citation(
                "statin.effect.vassy_review", "30137643",
                "systematic review", "statin users", "various",
                "muscle symptoms; cardiovascular events; cost",
                "not applicable",
                "'No study has reported improvements in SAMSs or "
                "cardiovascular events or tracked the economic outcomes "
                "of SLCO1B1 testing.'",
                significant=None, bears_on=GateBearing.EFFECT,
                note="An explicit published statement of the absence, "
                     "which is what makes this NOT_FOUND durable rather "
                     "than a failure to search."),
        ),
        economic_outcome=SearchOutcome.FOUND_NON_QUALIFYING,
        economic_protocol=SearchProtocol(
            "US cost-effectiveness analysis of SLCO1B1 testing; current "
            "US simvastatin 80 mg utilization; and any quantification "
            "of cardiovascular harm from genotype-guided statin "
            "avoidance",
            _SOURCES, SEARCHED, _ECON_CRITERIA),
        economic_arms=(
            EconomicArm(
                "statin.econ.va_2021", "34834475",
                "SLCO1B1 testing vs no testing before statin initiation",
                "SLCO1B1 genotype testing", "no testing",
                "per tested",
                "COST-CONSEQUENCE: myalgias, myopathies and "
                "discontinuations averted. No QALY by construction",
                "Veterans initiating a statin",
                "US Department of Veterans Affairs health system",
                "12 months trial-based; 1 month decision-analytic",
                "", "USD", "none applied; horizon 12 months or less",
                delta_cost="-USD 1,004 (95% CI -2,684 to 1,009), not "
                           "significant; hypothetical cohort USD 96 MORE "
                           "per patient (124 vs 28)",
                delta_qaly="NOT ESTIMATED",
                funding="not stated; price year not stated",
                note="CANNOT PRODUCE AN ICER AND ITS BENEFIT RESTS ON A "
                     "POPULATION THAT MAY NO LONGER EXIST. The "
                     "hypothetical cohort assumes all 10,000 patients "
                     "are initiated on SIMVASTATIN, while the risk "
                     "estimate underneath is conditioned on simvastatin "
                     "80 mg, restricted by the FDA in 2011. The "
                     "authors' own conclusion is that standalone "
                     "testing did not lower per-patient cost at either "
                     "horizon."),
        ),
        other_citations=(
            Citation(
                "statin.context.post_restriction_dosing", "25348907",
                "prescribing analysis around the 2011 label change",
                "US simvastatin users", "pre versus post restriction",
                "dose distribution", "per prescription",
                "'The most commonly prescribed dose of simvastatin was "
                "20 mg (39%).' Against-label combinations were most "
                "common at 40 mg (56%)",
                significant=None, bears_on=GateBearing.TRANSPORTABILITY,
                note="THE EXPOSURE THAT GENERATES THE RISK IS NOT AMONG "
                     "THE COMMON DOSES. Directional only -- current "
                     "80 mg utilization is NOT_FOUND, so the modeled "
                     "at-risk population cannot be sized. This is a "
                     "transportability failure of an unusual kind: not "
                     "a different country or price year, but a "
                     "treatment pattern that has moved out from under "
                     "the parameter."),
            Citation(
                "statin.context.statin_shares", "37228328",
                "MEPS analysis, adults aged 40 and over",
                "US statin users", "not applicable",
                "relative shares by molecule", "per user",
                "atorvastatin 36%, simvastatin 34%; moderate-intensity "
                "statins 60% of use",
                significant=None, bears_on=GateBearing.TRANSPORTABILITY,
                note="POOLED OVER 2008-2019, spanning both sides of the "
                     "restriction, so it cannot answer the current-"
                     "shares question it appears to answer."),
        ),
        conclusion=(
            "NOT_FOUND ON EFFECT, WITH A PUBLISHED STATEMENT OF THE "
            "ABSENCE TO ANCHOR IT. No randomized comparison has a "
            "clinical endpoint as its primary; the one study whose "
            "TITLE claims a symptom reduction measured order "
            "cancellations in a single arm. The economics exist but "
            "produce no QALY, cost more per patient, and assume "
            "universal simvastatin initiation. The deepest problem is "
            "not missing evidence but a receding population: the risk "
            "parameter is conditioned on a dose US practice has largely "
            "left. And the harm side -- cardiovascular events among "
            "people steered off a statin -- is quantified nowhere, so "
            "every available model counts only benefits."),
        blocked_after_research=True),
    "codeine_antidepressant_metabolism": PathwayResearch(
        "codeine_antidepressant_metabolism", 8,
        "Do the guided-prescribing RCTs meet their PRIMARY endpoints "
        "durably, and is there any economic evaluation not authored or "
        "funded by a test manufacturer?",
        effect_outcome=SearchOutcome.FOUND_NON_QUALIFYING,
        effect_protocol=SearchProtocol(
            "RCTs of combinatorial or single-gene pharmacogenomic-guided "
            "antidepressant selection vs treatment as usual, and "
            "meta-analyses thereof; primary endpoints and durability "
            "recorded separately from secondary endpoints. Scope note: "
            "this pathway is named for codeine and antidepressant "
            "metabolism; only the antidepressant half was searched",
            _SOURCES, SEARCHED, _EFFECT_CRITERIA),
        effect_citations=(
            Citation(
                "psych.effect.guided", "30677646",
                "RCT, n=1167; patient and rater blind, CLINICIANS "
                "UNBLINDED; unblinding after week 8",
                "major depressive disorder with inadequate response to "
                "at least one antidepressant",
                "treatment as usual",
                "symptom improvement, change in HAM-D17 at week 8",
                "per tested",
                "PRIMARY NOT MET: 27.2% vs 24.4%, p=0.107. Secondaries "
                "significant: response 26.0% vs 19.9%, p=0.013; "
                "remission 15.3% vs 10.1%, p=0.007",
                significant=False, bears_on=GateBearing.EFFECT,
                note="SIGNIFICANT SECONDARY UNDER A MISSED PRIMARY -- "
                     "the pattern the search was told to flag. The "
                     "trial also reports that patients who switched to "
                     "congruent medication did better, which is a "
                     "post-randomization comparison of switchers "
                     "against non-switchers and not a treatment "
                     "effect."),
            Citation(
                "psych.effect.prime_care", "35819423",
                "pragmatic RCT, n=1944 patients and 676 clinicians, "
                "22 VA medical centers; remission assessed by blinded "
                "raters", "VA patients with major depressive disorder",
                "treatment as usual; control received results at 24 weeks",
                "CO-PRIMARY 1 prescribing: proportion of prescriptions "
                "with a predicted drug-gene interaction at 30 days. "
                "CO-PRIMARY 2 remission across 24 weeks",
                "per tested",
                "BOTH CO-PRIMARIES MET. Prescribing OR 4.32 (95% CI "
                "3.47-5.39), P<.001. Remission OR 1.28 (95% CI "
                "1.05-1.57), P=.02, risk difference 2.8% (0.6% to "
                "5.1%). AT WEEK 24 the difference was NOT significant: "
                "risk difference 1.5% (95% CI -2.4% to 5.3%), P=.45",
                significant=True, bears_on=GateBearing.EFFECT,
                note="THE MOST IMPORTANT RECORD ON THIS PATHWAY AND THE "
                     "EASIEST TO MISREAD IN EITHER DIRECTION. It did "
                     "NOT miss its primaries -- it met both. But the "
                     "large, robust effect is on PRESCRIBING BEHAVIOR, "
                     "which is what the strategy changes, not what a "
                     "model may monetize; and the patient-outcome "
                     "effect is a 2.8 percentage point risk difference "
                     "that is absent at the final timepoint. The "
                     "authors' own summary is that provision of results "
                     "had small nonpersistent effects on remission. A "
                     "model pricing durable remission would be pricing "
                     "something this trial looked for and did not find."),
            Citation(
                "psych.effect.adopt", "42090156",
                "pragmatic RCT, n=1460, US primary care, psychiatry and "
                "family medicine; primary restricted to the 692 (47.4%) "
                "with an actionable phenotype",
                "depression, adults and children", "usual care",
                "change in PROMIS depression T score at 3 months",
                "PER ACTIONABLE CARRIER, not per tested",
                "PRIMARY NOT MET: mean change -4.3 (SD 8.4) vs -4.0 "
                "(8.1), P=.68; PHQ-8 -3.3 vs -2.7, P=.13. Secondary "
                "6-month remission significant: 153/317 (48.3%) vs "
                "122/310 (39.4%), P=.02",
                significant=False, bears_on=GateBearing.EFFECT,
                note="A MISSED PRIMARY WITH A SIGNIFICANT SECONDARY AT "
                     "A LATER TIMEPOINT, plus two denominator problems "
                     "in the positive result: it is per actionable "
                     "carrier rather than per tested, and 317 and 310 "
                     "are below the 351 and 341 randomized, so "
                     "attrition sits inside the only favorable "
                     "finding."),
            Citation(
                "psych.effect.ma_2024", "38340605",
                "meta-analysis, 15 trials", "depression",
                "treatment as usual",
                "symptom severity, response, remission", "per tested",
                "symptom severity difference 3.4% (95% CI 1.6-5.3); "
                "HAM-D reduction 0.75 (0.30-1.21); remission 37% higher "
                "(15-63%); response 18% higher (5-33%); NO difference "
                "in discontinuation",
                significant=True, bears_on=GateBearing.PRECISION,
                note="THE DECISIVE META-ANALYTIC FINDING IS NOT THE "
                     "POOLED ESTIMATE BUT WHAT HAPPENS TO IT: the "
                     "majority of associations lost significance when "
                     "restricted to low-risk-of-bias studies, and "
                     "funnel plots suggested publication bias favoring "
                     "significant results. An effect that survives only "
                     "in the higher-risk subset is not an effect a "
                     "model may consume."),
            Citation(
                "psych.effect.ma_platform_2026", "42462453",
                "meta-analysis of 8 RCTs, stratified BY TEST PLATFORM",
                "depression", "treatment as usual",
                "response and remission", "per tested",
                "single-platform stratum (3 trials): response RR 1.30 "
                "(1.09-1.56), I2=0%; remission RR 1.53 (1.19-1.97), "
                "I2=0%. CROSS-PLATFORM stratum: response RR 1.18 "
                "(0.91-1.54), I2=78%; remission RR 1.18 (0.77-1.80), "
                "I2=82%",
                significant=None, bears_on=GateBearing.PRECISION,
                note="THE HOMOGENEITY IS THE WARNING, NOT THE "
                     "REASSURANCE. Zero heterogeneity across three "
                     "trials sharing a sponsor, a test and a decision "
                     "rule is what correlated design produces. Where "
                     "platforms vary, the effect is non-significant "
                     "with I2 near 80%. The generalisable claim is the "
                     "heterogeneous one."),
        ),
        economic_outcome=SearchOutcome.NOT_FOUND,
        economic_protocol=SearchProtocol(
            "US cost-effectiveness analysis of pharmacogenomic-guided "
            "antidepressant selection NOT authored or funded by a test "
            "manufacturer, with funding source verified for every "
            "economic evaluation retrieved",
            _SOURCES, SEARCHED,
            _ECON_CRITERIA + " Additionally, independence of funding "
            "and authorship must be positively establishable from the "
            "record, not merely undisclosed."),
        economic_arms=(
            EconomicArm(
                "psych.econ.us_2015", "26247576",
                "combinatorial pharmacogenomic testing vs treatment as "
                "usual in treatment-resistant depression",
                "combinatorial pharmacogenomic testing",
                "treatment as usual", "per tested",
                "QALYs; direct medical and productivity cost",
                "treatment-resistant major depressive disorder",
                "US societal", "lifetime Markov",
                "", "USD", "not stated",
                delta_cost="-USD 3,711 direct medical and -USD 2,553 "
                           "productivity per patient",
                delta_qaly="+0.316",
                funding="NOT VERIFIED. Authored from a health-economics "
                        "consultancy; no grants listed in Europe PMC and "
                        "no conflict-of-interest statement in the "
                        "PubMed record",
                note="THE ONLY US ANALYSIS PRODUCING A QALY, AND IT "
                     "CANNOT BE USED. Its engine is an assumed response "
                     "rate 1.7 times treatment as usual, imported from "
                     "non-randomized prospective studies -- a figure "
                     "the randomized evidence contradicts, since GUIDED "
                     "missed its primary and PRIME Care found a 2.8 "
                     "point risk difference that vanished by week 24. "
                     "Independence is not established either: absence "
                     "of a disclosure is not evidence of absence of "
                     "interest, and this field has enough manufacturer "
                     "involvement that an unverifiable funding line is "
                     "a missing variable rather than a formality."),
            EconomicArm(
                "psych.econ.va_esp", "28456840",
                "evidence synthesis on pharmacogenomic testing for "
                "depression", "pharmacogenomic testing",
                "treatment as usual", "not applicable",
                "narrative synthesis", "US Veterans",
                "US VA", "not applicable", "", "USD", "not applicable",
                icer="'Cost-effectiveness is unclear due to lack of "
                     "directly observed cost-effectiveness outcomes.'",
                funding="INDEPENDENT AND VERIFIED: VA Quality "
                        "Enhancement Research Initiative, project 09-199",
                note="THE ONE VERIFIABLY INDEPENDENT US ASSESSMENT, and "
                     "it declines to produce a number. It also records "
                     "that no study evaluated whether testing shortens "
                     "time to optimal treatment or whether improvement "
                     "came from switching to congruent medication."),
        ),
        other_citations=(
            Citation(
                "psych.durability.posthoc", "41244816",
                "prespecified post hoc of the PRIME Care randomized "
                "cohort, n=1764 of 1944",
                "VA patients with major depressive disorder",
                "treatment as usual",
                "TIME TO FIRST remission and response over 24 weeks",
                "per tested",
                "remission HR 1.27 (95% CI 1.05-1.53), p=0.015; "
                "response HR 1.21 (1.05-1.40), p=0.010",
                significant=True, bears_on=GateBearing.PRECISION,
                note="AN ESTIMAND SWAP DRESSED AS A DURABILITY FINDING. "
                     "Time to FIRST remission and remission PREVALENCE "
                     "AT week 24 are different quantities and both "
                     "results can be true at once: the hazard is "
                     "proportional across the window while the "
                     "cross-sectional difference at the end is 1.5 "
                     "points and not significant. The paper is "
                     "manufacturer-authored and reframes an "
                     "independently funded trial whose own conclusion "
                     "was small nonpersistent effects. Do not admit "
                     "'persistent benefit' from this record."),
        ),
        conclusion=(
            "NOT_FOUND ON INDEPENDENT US ECONOMICS, AND THE EFFECT DOES "
            "NOT SURVIVE ITS OWN TRIALS. Two of the three major RCTs "
            "missed their primary endpoint and report significant "
            "secondaries; the third met both co-primaries but its large "
            "effect is on PRESCRIBING rather than on patients, and its "
            "remission benefit is 2.8 percentage points and gone by "
            "week 24. Pooled estimates lose significance when restricted "
            "to low-risk-of-bias studies and show publication bias. No "
            "trial reports relapse, hospitalization or time to sustained "
            "remission as a prespecified endpoint, and no study measures "
            "the harm of steering a patient off a drug that would have "
            "worked -- while PRIME Care proves that steering happens, at "
            "an odds ratio of 4.32. This is the portfolio's clearest "
            "case of a large behavioral change with no durable "
            "measured benefit."),
        blocked_after_research=True),
}


def research_for(pathway: str) -> PathwayResearch | None:
    return RESEARCH.get(pathway)


def record(record_id: str) -> Citation | EconomicArm | None:
    """Resolve a record id cited by a gate module."""
    for entry in RESEARCH.values():
        for item in entry.effect_citations + entry.other_citations:
            if item.record_id == record_id:
                return item
        for arm in entry.economic_arms:
            if arm.record_id == record_id:
                return arm
    return None


def all_record_ids() -> frozenset[str]:
    ids: set[str] = set()
    for entry in RESEARCH.values():
        ids.update(entry.record_ids)
    return frozenset(ids)


def unfalsifiable_absences() -> tuple[str, ...]:
    """NOT_FOUND recorded without a protocol that can be argued with.

    THIS MUST STAY EMPTY. An absence is the strongest claim in this
    module -- it says the evidence does not exist -- and it earns that
    only by saying exactly what was looked for.
    """
    bad: list[str] = []
    for name, entry in RESEARCH.items():
        for outcome, protocol, axis in (
                (entry.effect_outcome, entry.effect_protocol, "effect"),
                (entry.economic_outcome, entry.economic_protocol, "economic")):
            if outcome is SearchOutcome.NOT_SEARCHED:
                continue
            if protocol is None or not protocol.is_falsifiable:
                bad.append(f"{name}:{axis}")
    return tuple(sorted(bad))


def audit() -> dict:
    searched = [e for e in RESEARCH.values() if e.searched]
    return {
        "pathways": len(RESEARCH),
        "searched": len(searched),
        "effect_outcomes": {
            o.value: sum(1 for e in RESEARCH.values()
                         if e.effect_outcome is o) for o in SearchOutcome},
        "economic_outcomes": {
            o.value: sum(1 for e in RESEARCH.values()
                         if e.economic_outcome is o) for o in SearchOutcome},
        "citations": sum(len(e.effect_citations) + len(e.other_citations)
                         for e in RESEARCH.values()),
        "economic_arms": sum(len(e.economic_arms) for e in RESEARCH.values()),
        "still_blocked": sum(1 for e in RESEARCH.values()
                             if e.blocked_after_research),
        "unfalsifiable_absences": unfalsifiable_absences(),
    }
