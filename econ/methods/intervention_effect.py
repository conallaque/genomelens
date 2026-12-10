# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""What `rrr` must be, what it actually is, and where the two differ.

PART V REQUIRES THAT `rrr` BE ONE SPECIFIC THING: the relative reduction
in the MODELED CLINICAL EVENT caused by genotype-guided management
versus usual care. It is not a genotype relative risk, not a drug-versus-
placebo efficacy, not a biomarker association, and not a surrogate
endpoint. Those are all real quantities and none of them is this one.

CHECKED AGAINST PRIMARY SOURCES, the registered values do not survive.
Two pathways assert an effect the literature looked for and did not
find, which is a different and worse failure than an unsourced number:

  SLCO1B1  registered rrr 0.50. There is NO randomized evidence that
           genotype-guided management reduces statin myopathy EVENTS.
           The trial that exists, I-PICC, has a prescribing and
           lipid endpoint, not an event endpoint. The number usually
           reached for instead -- SEARCH's odds ratio of 4.5 per C
           allele -- is a GENOTYPE RISK measured at 80 mg simvastatin,
           a dose the FDA has since restricted. Substituting it is
           precisely the swap PART V forbids.

  CYP3A5   registered rrr 0.55. Two randomized trials and a 577-patient
           cohort report no reduction in biopsy-proven acute rejection,
           and a pooled analysis of three RCTs (n=1304) found no
           correlation between tacrolimus predose concentration and
           rejection at any timepoint -- so the surrogate the strategy
           relies on is not linked to the outcome either.

The rest are sourced but to the wrong comparator, the wrong denominator,
or a confidence interval that crosses one.

COMPARATOR DETERMINES SIGN, which is why a single `rrr` per gene cannot
work. Across 35 published economic evaluations, genotype-guided
antiplatelet therapy is more effective and more costly than clopidogrel,
but LESS costly than prasugrel and less costly AND less effective than
ticagrelor. The same intervention changes direction with the arm it is
compared against.
"""
from __future__ import annotations
# Restructure Phase 5: `econ.intervention_effect` (the old name) is an alias of this module; registering it before anything else
# runs keeps an import of the old name that happens while this module loads (an import cycle) working as before.
import sys as _sys  # noqa: E402
if __name__ != "__main__":   # run as a script, it stays a separate copy, as before
    _sys.modules["econ.intervention_effect"] = _sys.modules[__name__]
    setattr(_sys.modules["econ"], "intervention_effect", _sys.modules[__name__])

from dataclasses import dataclass
from enum import Enum


class EffectGate(str, Enum):
    """Why an effect may or may not support a published number.

    THE GATE FAILS CLOSED, AND THE PREVIOUS REASONING FOR FAILING OPEN
    SOUNDED BETTER THAN IT WAS. The old rule said "absence of a review
    is not a finding either way", which is true epistemically and wrong
    operationally: it meant every unreviewed pathway published a number.
    The two largest values in this portfolio rested on effects nobody
    had looked at. Not knowing is a reason to withhold, not a reason to
    proceed.
    """

    SUPPORTED = "SUPPORTED"
    EFFECT_UNREVIEWED = "EFFECT_UNREVIEWED"
    EFFECT_SOURCE_MISMATCH = "EFFECT_SOURCE_MISMATCH"
    EFFECT_NOT_ESTABLISHED = "EFFECT_NOT_ESTABLISHED"
    EFFECT_NOT_SIGNIFICANT = "EFFECT_NOT_SIGNIFICANT"
    EFFECT_WRONG_COMPARATOR = "EFFECT_WRONG_COMPARATOR"
    EFFECT_WRONG_OUTCOME = "EFFECT_WRONG_OUTCOME"

    @property
    def permits_a_published_number(self) -> bool:
        return self is EffectGate.SUPPORTED

    @property
    def is_a_research_gap(self) -> bool:
        """Distinguishes what evidence could close from what it cannot.
        An unreviewed pathway is a gap; a refuted effect is not."""
        return self in (EffectGate.EFFECT_UNREVIEWED,
                        EffectGate.EFFECT_SOURCE_MISMATCH)


class EffectKind(str, Enum):
    """What a published effect estimate actually measures."""

    GUIDED_VS_USUAL_CARE_EVENT = "GUIDED_VS_USUAL_CARE_EVENT"
    """The only kind admissible as `rrr`."""

    GENOTYPE_RELATIVE_RISK = "GENOTYPE_RELATIVE_RISK"
    DRUG_VS_PLACEBO_EFFICACY = "DRUG_VS_PLACEBO_EFFICACY"
    SURROGATE_ENDPOINT = "SURROGATE_ENDPOINT"
    PRESCRIBING_BEHAVIOUR = "PRESCRIBING_BEHAVIOUR"
    NOT_MEASURED = "NOT_MEASURED"

    @property
    def is_admissible_as_rrr(self) -> bool:
        return self is EffectKind.GUIDED_VS_USUAL_CARE_EVENT


@dataclass(frozen=True)
class EffectEvidence:
    """One published effect estimate, with what it measured and against what."""

    pathway: str
    registered_rrr: float | None
    kind: EffectKind
    comparator_arm: str
    estimate: str
    significant: bool | None
    design: str
    source: str
    pmid: str
    verdict: str
    #: The outcome the SIGNIFICANT effect was measured on. A model may
    #: monetize only this outcome. Where a trial established a COMPOSITE
    #: but not a component, monetizing the component treats as proven
    #: something the trial did not show -- and here the composite is
    #: carried substantially by a surrogate that costs nothing, so the
    #: money would come from a lab value.
    #: The effect AS PUBLISHED, converted to a relative reduction. This
    #: is what a model must consume. The registry's own round value is
    #: not an input to anything once a pathway is reviewed -- otherwise
    #: the review documents a number the engine does not use.
    published_rrr: float | None = None
    #: Which population the published figure describes. Per carrier and
    #: per patient tested differ tenfold on one pathway here, so a model
    #: that does not state its denominator cannot use the parameter.
    published_denominator: str = ""
    established_outcome: str = ""
    #: What the economic model actually prices. If these differ, the
    #: effect does not support the number however significant it is.
    monetised_outcome: str = ""

    @property
    def supports_registered_value(self) -> bool:
        """THE SINGLE AUTHORITY. Nothing else decides this question."""
        return self.gate().permits_a_published_number

    def gate(self) -> EffectGate:
        """Typed reason, so a refusal can be counted not read."""
        if self.kind is EffectKind.NOT_MEASURED:
            return EffectGate.EFFECT_NOT_ESTABLISHED
        if self.kind is EffectKind.GENOTYPE_RELATIVE_RISK:
            return EffectGate.EFFECT_WRONG_OUTCOME
        if self.kind is EffectKind.DRUG_VS_PLACEBO_EFFICACY:
            return EffectGate.EFFECT_WRONG_COMPARATOR
        if self.kind in (EffectKind.SURROGATE_ENDPOINT,
                         EffectKind.PRESCRIBING_BEHAVIOUR):
            return EffectGate.EFFECT_WRONG_OUTCOME
        if self.significant is not True:
            return EffectGate.EFFECT_NOT_SIGNIFICANT
        if (self.established_outcome and self.monetised_outcome
                and self.established_outcome != self.monetised_outcome):
            return EffectGate.EFFECT_WRONG_OUTCOME
        return EffectGate.SUPPORTED


EFFECTS: dict[str, EffectEvidence] = {
    "clopidogrel": EffectEvidence(
        "clopidogrel", 0.50, EffectKind.GUIDED_VS_USUAL_CARE_EVENT,
        "universal clopidogrel, no genotyping",
        "primary composite in LOF carriers 4.0% vs 5.9%, "
        "HR 0.66 (95% CI 0.43-1.02), P=.06",
        significant=False, design="open-label RCT, n=5302",
        source="TAILOR-PCI, Pereira NL et al., JAMA 2020;324(8):761-771",
        pmid="32840598",
        verdict="RIGHT KIND, NOT SIGNIFICANT. The interval crosses 1 and "
                "the trial was powered to detect HR 0.50, so it is not "
                "evidence of no effect either. Bleeding moved the wrong "
                "way under escalation: HR 1.22 (95% CI 0.60-2.51). "
                "Against a DIFFERENT comparator -- universal potent "
                "P2Y12, POPular Genetics PMID 31479209 -- de-escalation "
                "is non-inferior on ischemia and superior on bleeding, "
                "HR 0.78 (95% CI 0.61-0.98). One rrr cannot hold both."),
    "warfarin_dosing": EffectEvidence(
        "warfarin_dosing", 0.60, EffectKind.GUIDED_VS_USUAL_CARE_EVENT,
        "clinically guided dosing algorithm",
        "composite of major bleeding, INR>=4, VTE or death "
        "10.8% vs 14.7%, RR 0.73 (95% CI 0.56-0.95), P=.02",
        significant=True, design="RCT, n=1650, US, age 65+ arthroplasty",
        source="GIFT, Gage BF et al., JAMA 2017;318(12):1115-1124",
        pmid="28973620",
        established_outcome="composite of major bleeding, INR at or "
                            "above 4, venous thromboembolism or death",
        monetised_outcome="major bleeding event",
        verdict="ADMISSIBLE, WITH A CAVEAT THAT MATTERS. The composite is "
                "significant but is carried substantially by INR>=4, a "
                "SURROGATE rather than an event. The two real events are "
                "each non-significant: major bleeding RR 0.24 (95% CI "
                "0.05-1.15) on 2 versus 8 events, thromboembolism RR "
                "0.85 (95% CI 0.54-1.34). A model crediting only the "
                "favorable side would be propagating a ten-event "
                "estimate. COAG (PMID 24251361) was null against the "
                "same clinical-algorithm comparator; EU-PACT was "
                "positive only against a fixed loading dose, which is "
                "not US practice."),
    "simvastatin_myopathy_avoidance": EffectEvidence(
        "simvastatin_myopathy_avoidance", 0.50, EffectKind.NOT_MEASURED,
        "no randomized event-endpoint comparison exists",
        "NOT_FOUND",
        significant=None, design="none",
        source="I-PICC, Vassy JL et al., JAMA Netw Open 2020;3(12):e2027092 "
               "-- randomized SLCO1B1-guided prescribing. Its PRIMARY "
               "endpoint is blood cholesterol, and muscle symptoms were a "
               "prespecified SECONDARY endpoint that counted 2 against 3 "
               "events across 408 patients, which yields no usable estimate",
        # WAS 34834475, WHICH IS A DIFFERENT PAPER. That identifier belongs to
        # a cost-consequence analysis of preemptive SLCO1B1 testing (J Pers
        # Med 2021), discussed two sentences into the verdict below. A reader
        # resolving the PMID landed on the wrong study and the wrong genre.
        pmid="33270123",
        verdict="NO EVIDENCE OF THE REQUIRED KIND. The registered 0.50 "
                "asserts an event reduction nobody has measured. The "
                "number usually substituted, SEARCH OR 4.5 per C allele "
                "(PMID 18650507), is a GENOTYPE RISK at 80 mg "
                "simvastatin -- a dose since restricted -- and is "
                "inadmissible. The one US economic evaluation is a "
                "cost-CONSEQUENCE analysis with no ICER and no QALY, and "
                "it assumed 100% simvastatin; even so testing cost $96 "
                "more per patient, and a free test did not make it "
                "cost-saving."),
    "tacrolimus_dosing": EffectEvidence(
        "tacrolimus_dosing", 0.55, EffectKind.NOT_MEASURED,
        "body-weight dosing plus routine trough monitoring",
        "NOT_FOUND for rejection",
        significant=None,
        design="two RCTs and a 577-patient cohort report no reduction",
        source="Shuker et al., Am J Transplant 2016 (primary endpoint "
               "negative: 37.4% vs 35.6% in target, p=0.79)",
        pmid="26714287",
        verdict="AN EFFECT THAT WAS LOOKED FOR AND NOT FOUND. Rejection "
                "was comparable between arms (p=0.82); the Tactique "
                "follow-up (PMID 26990694) found rejection and graft "
                "survival similar; a 577-patient cohort (PMID 27977332) "
                "found no association with rejection or graft survival. "
                "The chain breaks one link earlier too: pooled analysis "
                "of three RCTs, n=1304, found no correlation between "
                "tacrolimus predose concentration and biopsy-proven "
                "rejection at any timepoint (PMID 23480233). Usual care "
                "already corrects exposure within days via monitoring."),
    "abacavir": EffectEvidence(
        "abacavir", 0.95, EffectKind.GUIDED_VS_USUAL_CARE_EVENT,
        "abacavir without HLA-B*57:01 screening",
        "immunologically confirmed hypersensitivity 0% with screening "
        "against 2.7% without, P<0.001; negative predictive value 100%, "
        "positive predictive value 47.9%",
        significant=True,
        design="randomized, double-blind, prospective screening trial",
        source="PREDICT-1, Mallal S et al., N Engl J Med "
               "2008;358(6):568-579",
        pmid="18256392",
        published_rrr=1.00,
        published_denominator="per patient screened",
        established_outcome="immunologically confirmed hypersensitivity",
        monetised_outcome="immunologically confirmed hypersensitivity",
        verdict="THE STRONGEST EFFECT EVIDENCE IN THIS PORTFOLIO, and "
                "the registered value UNDERSTATES it. Screening did not "
                "reduce immunologically confirmed hypersensitivity, it "
                "ELIMINATED it -- a reduction of 1.00, not 0.95, with a "
                "negative predictive value of 100%. The registry cited "
                "the cost-effectiveness analysis that consumed this "
                "trial rather than the trial itself, which is why the "
                "pathway read as unreviewed. "
                "ONE CAVEAT TRAVELS WITH IT: the positive predictive "
                "value is 47.9%, so fewer than half of screen-positives "
                "would have reacted. The benefit is avoided reactions, "
                "not avoided positives, and a model crediting every "
                "positive with an averted reaction doubles it."),
    "thiopurines_azathioprine_6_mercaptopurine": EffectEvidence(
        "thiopurines_azathioprine_6_mercaptopurine", 0.70,
        EffectKind.GUIDED_VS_USUAL_CARE_EVENT,
        "standard weight-based dosing with routine blood-count monitoring",
        "per CARRIER 2.6% vs 22.9%, RR 0.11 (95% CI 0.01-0.85); "
        "per PATIENT TESTED 7.4% vs 7.9%, RR 0.93 (95% CI 0.57-1.52)",
        significant=True, design="RCT, n=783, 30 Dutch hospitals, 20 weeks",
        source="TOPIC, Coenen MJH et al., Gastroenterology 2015",
        pmid="26072396",
        published_rrr=0.89,
        published_denominator="per identified carrier",
        established_outcome="hematologic adverse reaction",
        monetised_outcome="hematologic adverse reaction",
        verdict="ADMISSIBLE PER CARRIER AND NULL PER PATIENT TESTED -- the "
                "sharpest denominator trap in the portfolio. The trial's "
                "own conclusion is that screening did NOT reduce adverse "
                "reactions overall while producing a tenfold reduction "
                "among carriers. Applying 0.11 to a tested population "
                "overstates benefit by roughly an order of magnitude. "
                "The null all-comers result is partly BECAUSE routine "
                "monitoring already catches most events, which is what "
                "makes usual care a real comparator here."),
    # REVIEWED 2026-10-14, AND NOT THE THIOPURINE ENTRY ABOVE. NUDT15 used to
    # reach that entry through `conditional_pgx_model._PATHWAY_FOR_GENE` and
    # so published on TOPIC's per-carrier 0.89, from a trial that never
    # genotyped NUDT15.
    "nudt15_thiopurine_dosing": EffectEvidence(
        "nudt15_thiopurine_dosing", 0.70, EffectKind.GENOTYPE_RELATIVE_RISK,
        "wild-type patients on the same thiopurine dosing",
        "severe myelosuppression in 11.3% (27/239) of NUDT15 variant "
        "carriers against 0.95% (8/840) of wild type, OR 13.3 (95% CI "
        "6.2-31.6)",
        significant=True,
        design="retrospective genotype-first cohort, UK IBD BioResource",
        source="Roberts C et al., Aliment Pharmacol Ther 2025;62(6):630-645 "
               "-- it measures the RISK in carriers and models, but does not "
               "measure, the effect of a dose reduction",
        pmid="40548539",
        verdict="A GENOTYPE RISK, NOT A GUIDED-CARE EFFECT. The only "
                "published estimate says who is at risk, not what dosing by "
                "genotype changes: no trial has compared NUDT15-guided "
                "dosing with usual care, and TOPIC (PMID 26072396), the "
                "trial behind the thiopurine pathway, screened TPMT only. "
                "The registered 0.70 was TPMT's copied across, and the two "
                "genes have opposite ancestry gradients -- NUDT15 variants "
                "in 1.3% of Europeans and 11.7% of South Asians -- so the "
                "copy was wrong in a population-specific direction as "
                "well as unsourced."),
}


def effective_rrr(pathway: str) -> tuple[float | None, str]:
    """The value a model may use, and the population it describes.

    Returns the PUBLISHED figure, never the registry's round number.
    Where the two differ the registry is wrong by definition -- it is
    the thing being audited.
    """
    e = EFFECTS.get(str(pathway))
    if e is None or not e.gate().permits_a_published_number:
        return None, ""
    return e.published_rrr, e.published_denominator


def gate_for(pathway: str) -> EffectGate:
    """Gate for any pathway, reviewed or not. Never returns SUPPORTED
    for something nobody has examined."""
    e = EFFECTS.get(str(pathway))
    return EffectGate.EFFECT_UNREVIEWED if e is None else e.gate()


def may_publish(pathway: str) -> bool:
    return gate_for(pathway).permits_a_published_number


def unsupported_pathways() -> tuple[str, ...]:
    """Pathways whose registered rrr is not backed by an admissible effect."""
    return tuple(sorted(k for k, e in EFFECTS.items()
                        if not e.supports_registered_value))


def audit() -> dict:
    return {
        "pathways_with_evidence_reviewed": len(EFFECTS),
        "registered_rrr_supported": sum(e.supports_registered_value
                                        for e in EFFECTS.values()),
        "effect_looked_for_and_not_found": sum(
            e.kind is EffectKind.NOT_MEASURED for e in EFFECTS.values()),
        "right_kind_but_not_significant": sum(
            e.kind.is_admissible_as_rrr and e.significant is False
            for e in EFFECTS.values()),
        "unsupported": list(unsupported_pathways()),
        "gates": {k: e.gate().value for k, e in sorted(EFFECTS.items())},
    }
