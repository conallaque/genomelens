# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Future-exposure probabilities and reactive-testing counterfactuals for the
four PGx pathways.

THE FINDING THAT DOMINATES THIS MODULE, and it reduces claimed value rather
than raising it: for three of the four pathways, standard care already
genotypes before the drug is given. The licensed CPIC and DPWG annotations in
`cpic_data/` say so in their own words:

  abacavir / HLA-B*57:01   "HLA-B*57:01 screening should be performed in all
                            abacavir-naive individuals before initiation of
                            abacavir-containing therapy ... consistent with
                            the recommendations of the FDA, the US
                            Department [of Health and Human Services]"
                            -- CPIC, cpic_data/PA166104997.json

  fluoropyrimidines / DPYD  "The DPWG evaluated DPYD genotyping as
                            'essential' and recommend DPYD testing prior to
                            initiating fluoropyrimidines"; "Genotyping must
                            be performed before drug therapy has been
                            initiated to guide drug and dose selection."
                            -- DPWG, cpic_data/PA166104939.json

  thiopurines / TPMT        "We and others advocate testing for TPMT status
                            prior to initiating thiopurine therapy, so that
                            starting dosages can be adjusted accordingly."
                            -- CPIC, cpic_data/PA166104933.json

  clopidogrel / CYP2C19     NO pre-treatment testing recommendation. The CPIC
                            annotation states what to do WHEN the genotype is
                            known -- "recommends an alternative antiplatelet
                            therapy for CYP2C19 poor or intermediate
                            metabolizers" -- and, unlike the three above,
                            contains no sentence recommending that testing be
                            performed before prescribing.
                            -- CPIC, cpic_data/PA166104948.json

So the adverse outcome the payoff is built on is, for abacavir, DPYD and
thiopurines, ALREADY AVERTED BY STANDARD CARE. Preemptive sequencing does not
get credit for averting it. What it can still claim is the avoided assay and
the avoided wait -- a smaller and more certain quantity, and one that belongs
under REPLACEMENT_TESTING rather than under health.

CYP2C19 is the exception, and therefore the one pathway where preemptive
sequencing retains genuine incremental health value.

ONE DISTINCTION THIS MODULE INSISTS ON. "A guideline recommends testing" and
"testing actually happens" are different facts. The first is sourced above.
The second -- real-world uptake -- is not sourced anywhere available here,
and it matters in opposite directions for the two mechanisms:

    health value        uses the guideline. If standard care would have
                        tested, the genome did not avert the event.
    replacement value   uses real-world UPTAKE. You only avoid the cost of a
                        test that would actually have been ordered.

Assuming uptake is 100% maximizes replacement value; assuming the guideline
is followed minimizes health value. Taking the favorable end of each would be
having it both ways, so uptake is left unsourced and replacement value is
reported as an upper bound.
"""

from __future__ import annotations
# Restructure Phase 5: `econ.pgx_triggers` (the old name) is an alias of this module; registering it before anything else
# runs keeps an import of the old name that happens while this module loads (an import cycle) working as before.
import sys as _sys  # noqa: E402
if __name__ != "__main__":   # run as a script, it stays a separate copy, as before
    _sys.modules["econ.pgx_triggers"] = _sys.modules[__name__]
    setattr(_sys.modules["econ"], "pgx_triggers", _sys.modules[__name__])

from dataclasses import dataclass

from core.trigger_model import (ProbabilityBasis, ProbabilityEstimate,
                                TriggerModel, UNSOURCED,
                                cumulative_from_annual_hazard)

# ── population denominators, stated so the arithmetic is checkable ────────
US_POPULATION = 335_000_000
US_ADULTS_20_PLUS = 258_000_000
DENOMINATOR_SOURCE = (
    "US Census Bureau resident population and adult (20+) population, "
    "~2023. Used only as a denominator for CDC event counts that are "
    "published as national annual totals.")

HORIZON_YEARS = 10.0
"""A ten-year window, not a lifetime.

Deliberate. Cumulative incidence computed from an annual hazard without a
competing-risk model OVERSTATES the result, and the overstatement grows with
the horizon. Ten years keeps that error small, and it understates lifetime
exposure -- an error in the conservative direction.
"""

DISCOUNT_RATE = 0.03


@dataclass(frozen=True)
class ReactiveTestingCounterfactual:
    """What standard care would have done without the preemptive genome."""

    pathway: str
    gene: str
    drug: str

    standard_care_tests_before_dosing: bool
    guideline_source: str
    guideline_quote: str = ""
    guideline_jurisdiction: str = "US"
    """Whose guideline this is.

    THE BUG THIS FIELD EXISTS TO PREVENT. The DPYD counterfactual was set to
    full compliance on the strength of the DPWG recommendation. The DPWG is
    the Royal Dutch Pharmacists Association's working group; every
    denominator in this model -- SEER incidence, CDC event counts, CMS fee
    schedule -- is United States. A Dutch recommendation cannot describe US
    standard care, and pretreatment DPYD testing is in fact NOT recommended
    in the US. Using it set the genome's attributable health value to zero
    against a comparator that does not exist in the modeled population."""

    applies_to_jurisdiction: str = "US"

    @property
    def jurisdiction_matches(self) -> bool:
        return self.guideline_jurisdiction == self.applies_to_jurisdiction

    real_world_uptake: ProbabilityEstimate = UNSOURCED
    """P(the test is actually ordered | the drug is considered) IN PRACTICE.

    Distinct from the recommendation, and this is the parameter that decides
    how much of the treatment benefit belongs to preemptive sequencing."""

    action_given_tested: ProbabilityEstimate = UNSOURCED
    """P(prescribing actually changes | the genotype is known).

    A separate link because a reactive test that does not redirect therapy
    leaves the genome's contribution intact. Where unsourced it defaults to
    1.0 inside `counterfactual_detection_probability`, which is the value
    LEAST favorable to the genome."""

    avoided_test_cost: float | None = None
    avoided_test_cost_source: str = ""
    treatment_delay_days: float | None = None
    delay_cost: float | None = None

    @property
    def health_value_already_averted(self) -> bool:
        """Whether OBSERVED standard care already prevents the outcome.

        A guideline saying testing should occur is not evidence that it does.
        This now requires BOTH a recommendation that applies in the modeled
        jurisdiction AND real-world uptake evidence consistent with it. Where
        uptake is partial the answer is False and the increment is scaled by
        the measured uptake instead of being zeroed.
        """
        if not self.jurisdiction_matches:
            return False
        u = self.real_world_uptake
        if not u.is_usable:
            return False
        return self.standard_care_tests_before_dosing and u.value >= 0.95

    @property
    def counterfactual_detection_probability(self) -> float | None:
        """P(the non-genomic route reaches the same MANAGEMENT).

        Reaching the same management needs two things, not one: the reactive
        test has to happen, AND its result has to change what is prescribed.
        So this is U x A, not U. On CYP2C19 the second factor is measurable
        and is well under 1 -- 47% of identified loss-of-function carriers
        continued on clopidogrel anyway -- so a tested patient is not
        automatically a redirected one.

        None where uptake is unsourced. NOT 1.0 on the strength of a
        guideline, and not 0.0 on the strength of its absence.
        """
        u = self.real_world_uptake
        if not u.is_usable:
            return None
        a = self.action_given_tested
        return u.value * (a.value if a.is_usable else 1.0)

    @property
    def incremental_health_reason(self) -> str:
        if self.health_value_already_averted:
            return (f"standard care genotypes {self.gene} before "
                    f"{self.drug} is given ({self.guideline_source}), so the "
                    f"avoided adverse event belongs to the reactive test, "
                    f"not to preemptive sequencing")
        # THREE ways not to be averted, and they are not interchangeable.
        # The single fallback below used to claim "no guideline recommends
        # pre-treatment testing" for every one of them -- while citing, in
        # the same sentence, the guideline that does recommend it. For
        # TPMT/NUDT15 and HLA-B*57:01 that statement is simply false, and it
        # inverted the very distinction this class exists to draw: a
        # recommendation is not a rate.
        u = self.real_world_uptake
        if self.standard_care_tests_before_dosing and self.jurisdiction_matches:
            observed = (f"observed uptake is {u.value:.0%}" if u.is_usable
                        else "observed uptake is not established")
            return (f"a {self.guideline_jurisdiction} guideline recommends "
                    f"pre-treatment {self.gene} testing "
                    f"({self.guideline_source}), but {observed}, so the "
                    f"genotype is often unknown at the time of "
                    f"prescribing; a recommendation is not a rate")
        if self.standard_care_tests_before_dosing:
            return (f"no {self.applies_to_jurisdiction} guideline recommends "
                    f"pre-treatment {self.gene} testing; the recommendation "
                    f"on record is {self.guideline_jurisdiction} "
                    f"({self.guideline_source}), which cannot set a "
                    f"{self.applies_to_jurisdiction} counterfactual")
        return (f"no guideline recommends pre-treatment {self.gene} testing "
                f"({self.guideline_source}), so absent a preemptive genome "
                f"the genotype is usually unknown at the time of "
                f"prescribing; the rate of opportunistic testing is "
                f"unsourced")


# ── the four counterfactuals ───────────────────────────────────────────────
ABACAVIR_COUNTERFACTUAL = ReactiveTestingCounterfactual(
    "hla_b_5701_abacavir", "HLA-B*57:01", "abacavir",
    standard_care_tests_before_dosing=True,
    guideline_source="CPIC abacavir/HLA-B guideline annotation, "
                     "cpic_data/PA166104997.json",
    guideline_quote="HLA-B*57:01 screening should be performed in all "
                    "abacavir-naive individuals before initiation of "
                    "abacavir-containing therapy ... consistent with the "
                    "recommendations of the FDA, the US Department",
    guideline_jurisdiction="US",
    real_world_uptake=ProbabilityEstimate(
        0.46, ProbabilityBasis.PREVALENCE,
        source="Observed US screening before abacavir initiation: "
               "approximately 46% received an HLA-B*57:01 screen, with "
               "annual rates of 44-50% between 2015 and 2018 falling to 17% "
               "by 2022 ('Gaps in guideline adherence: evaluating "
               "HLA-B*57:01 screening for abacavir sensitivity', "
               "PMID 40829703). The OPERA observational cohort separately "
               "reported a rise from 43% in 2009 to 84% in 2015 "
               "(PMC6334426).",
        population="US patients initiating abacavir", year="2015-2022",
        low=0.17, high=0.84,
        note="THE STRONGEST GUIDELINE CASE IN THE PANEL, and observed "
             "uptake is still under half. The FDA label directs screening "
             "before abacavir and CPIC directs it for all abacavir-naive "
             "individuals; practice does not follow. Setting this to 1.0 on "
             "the strength of the recommendation, as the previous model did, "
             "zeroed the genome's health contribution against a comparator "
             "that is not what happens."))

DPYD_COUNTERFACTUAL = ReactiveTestingCounterfactual(
    "dpyd_fluoropyrimidine", "DPYD", "fluoropyrimidines",
    standard_care_tests_before_dosing=True,
    guideline_source="DPWG fluorouracil/DPYD guideline annotation, "
                     "cpic_data/PA166104939.json",
    guideline_quote="The DPWG evaluated DPYD genotyping as 'essential' and "
                    "recommend DPYD testing prior to initiating "
                    "fluoropyrimidines; genotyping must be performed before "
                    "drug therapy has been initiated",
    guideline_jurisdiction="NL",
    real_world_uptake=ProbabilityEstimate(
        None, ProbabilityBasis.UNSOURCED,
        source="NO US PATIENT-LEVEL RATE. What is established is the "
               "direction: 'although pretreatment DPYD testing is "
               "recommended throughout most of Europe, it is not "
               "recommended in the United States, and adoption has been "
               "limited'; barriers include limited awareness of clinical "
               "utility, absence of a recommendation from US oncology "
               "professional organizations, cost, in-house test "
               "availability and turnaround time. The FDA's March 2024 "
               "fluorouracil labeling change asks clinicians to 'consider' "
               "testing -- permissive, not directive. A 2024 "
               "implementation-strategy survey found that among 24 US sites "
               "that had implemented DPYD testing or had a detailed plan, "
               "only 33% ordered it for ALL fluoropyrimidine-treated "
               "patients.",
        low=0.0, high=0.33,
        note="THE 33% IS SITE-LEVEL, NOT PATIENT-LEVEL, and it is measured "
             "among sites that had ALREADY implemented testing -- so it is a "
             "soft ceiling on a self-selected subgroup and must not be read "
             "as a US population uptake rate. Population uptake is closer to "
             "the floor. Treated as a range with an unsourced lower bound."))

THIOPURINE_COUNTERFACTUAL = ReactiveTestingCounterfactual(
    "tpmt_nudt15_thiopurine", "TPMT/NUDT15", "thiopurines",
    standard_care_tests_before_dosing=True,
    guideline_source="CPIC azathioprine/TPMT+NUDT15 guideline annotation, "
                     "cpic_data/PA166104933.json",
    guideline_quote="We and others advocate testing for TPMT status prior to "
                    "initiating thiopurine therapy",
    guideline_jurisdiction="US",
    real_world_uptake=ProbabilityEstimate(
        None, ProbabilityBasis.UNSOURCED,
        source="No US real-world TPMT testing rate was obtainable. The "
               "studies available report TPMT genotype among patients "
               "already enrolled in prospective protocols, which measures "
               "the protocol rather than practice.",
        low=0.0, high=1.0,
        note="Unresolved either way. This pathway is separately blocked on "
             "its trigger, so uptake does not affect the headline."))

CLOPIDOGREL_COUNTERFACTUAL = ReactiveTestingCounterfactual(
    "cyp2c19_clopidogrel", "CYP2C19", "clopidogrel",
    standard_care_tests_before_dosing=False,
    guideline_source="CPIC clopidogrel/CYP2C19 guideline annotation, "
                     "cpic_data/PA166104948.json -- which recommends "
                     "alternative antiplatelet therapy for poor and "
                     "intermediate metabolizers but contains no "
                     "pre-treatment testing recommendation, in contrast to "
                     "the abacavir, DPYD and thiopurine annotations",
    guideline_jurisdiction="US",
    real_world_uptake=ProbabilityEstimate(
        None, ProbabilityBasis.UNSOURCED,
        source="No national US rate. The 2016 ACC/AHA guideline does not "
               "recommend routine genetic testing and the 2017 ESC "
               "guideline likewise; against that, a dedicated rapid-"
               "genotyping service genotyped 392 of 505 PCI patients (78%) "
               "in its first year (PMC5896099). Range spans the two.",
        low=0.0, high=0.78,
        note="The upper bound is a single dedicated implementation program "
             "and is a ceiling, not a national estimate."),
    action_given_tested=ProbabilityEstimate(
        0.53, ProbabilityBasis.PREVALENCE,
        source="Of patients identified as CYP2C19 loss-of-function "
               "carriers, 47% continued to be prescribed clopidogrel "
               "anyway, attributed to reluctance to use a more potent P2Y12 "
               "inhibitor in stable coronary disease (PMC11404693). So "
               "approximately 53% of tested carriers had prescribing "
               "actually redirected.",
        population="genotyped CYP2C19 loss-of-function carriers",
        note="A TESTED PATIENT IS NOT A REDIRECTED ONE. This is why the "
             "counterfactual is U x A rather than U: a reactive test that "
             "does not change the prescription leaves the genome's "
             "contribution intact."))

COUNTERFACTUALS = {c.pathway: c for c in (
    ABACAVIR_COUNTERFACTUAL, DPYD_COUNTERFACTUAL,
    THIOPURINE_COUNTERFACTUAL, CLOPIDOGREL_COUNTERFACTUAL)}


# ── trigger models ─────────────────────────────────────────────────────────
_FIRST_MI_ANNUAL = 605_000 / US_ADULTS_20_PLUS

# ── P(fluoropyrimidine | colorectal cancer), built up ────────────────────
# SEER 21 (excluding Illinois), 2016-2022 stage distribution at diagnosis.
CRC_STAGE_DISTRIBUTION = {"localized": 0.34, "regional": 0.37,
                          "distant": 0.23, "unstaged": 0.06}
# Chemotherapy receipt by stage. Localized and unstaged are assigned ZERO,
# a conservative assumption that understates the trigger.
CRC_CHEMO_BY_STAGE = {"localized": 0.0, "regional": 0.583,
                      "distant": 0.65, "unstaged": 0.0}
P_CHEMO_GIVEN_CRC = sum(CRC_STAGE_DISTRIBUTION[k] * CRC_CHEMO_BY_STAGE[k]
                        for k in CRC_STAGE_DISTRIBUTION)
# Of colorectal cancer patients treated with chemotherapy, the share
# receiving a fluoropyrimidine: 47.0% i.v. 5-FU/LV +/- oxaliplatin plus
# 26.6% oral capecitabine +/- oxaliplatin.
P_FLUOROPYRIMIDINE_GIVEN_CHEMO = 0.470 + 0.266
P_FP_GIVEN_CRC_SOURCE = (
    "Built up from: (1) SEER 21 stage distribution at diagnosis 2016-2022 "
    "-- localized 34%, regional 37%, distant 23%, unstaged 6% "
    "(https://seer.cancer.gov/statfacts/html/colorect.html); (2) adjuvant "
    "chemotherapy receipt of 58.3% in stage III from a SEER-registry "
    "population study (PMID 41343095) and 65% in metastatic disease; (3) a "
    "population-based treatment study in which 47.0% of chemotherapy-treated "
    "colorectal cancer patients received i.v. 5-FU/LV with or without "
    "oxaliplatin and 26.6% received oral capecitabine with or without "
    "oxaliplatin, together 73.6% receiving a fluoropyrimidine. "
    "P(chemotherapy | localized or unstaged) is assumed zero.")

CLOPIDOGREL_TRIGGER = TriggerModel(
    "trigger:cyp2c19:antiplatelet_decision",
    clinical_event="first myocardial infarction",
    drug_or_action="a P2Y12 inhibitor decision",
    event_probability=ProbabilityEstimate(
        round(cumulative_from_annual_hazard(_FIRST_MI_ANNUAL,
                                            HORIZON_YEARS), 5),
        ProbabilityBasis.INCIDENCE_RATE,
        source="CDC, Heart Disease Facts: 'Every year, about 805,000 people "
               "in the United States have a heart attack', of which 605,000 "
               "are a first heart attack. Converted to a 10-year cumulative "
               "incidence over the US adult (20+) population. "
               "https://www.cdc.gov/heart-disease/data-research/facts-stats/",
        population="US adults 20+", year="2023",
        note="An incidence rate, not a prescription volume. Ignores "
             "competing mortality, which overstates it. UNDERSTATES the "
             "event set in three ways: it excludes recurrent MI (a further "
             "200,000 per year), elective PCI for stable coronary disease, "
             "and unstable angina without infarction. Ischemic stroke and "
             "TIA are excluded DELIBERATELY -- the 2024 AHA statement does "
             "not address the stroke indication, so including it would "
             "outrun the evidence."),
    action_given_event=ProbabilityEstimate(
        1.0, ProbabilityBasis.GUIDELINE_CERTAINTY,
        source="The action is a P2Y12 SELECTION DECISION, not a clopidogrel "
               "prescription. The 2024 AHA scientific statement on CYP2C19 "
               "testing for oral P2Y12 inhibitor therapy describes the "
               "decision structure directly -- loss-of-function carriers are "
               "prescribed ticagrelor or prasugrel, noncarriers clopidogrel "
               "-- so the genotype governs the choice whenever the choice is "
               "made, and a P2Y12 selection decision follows ACS or PCI as a "
               "matter of standard care. "
               "https://www.ahajournals.org/doi/10.1161/CIR.0000000000001257",
        note="DELIBERATELY NOT multiplied by a clopidogrel-specific "
             "utilization fraction. The available real-world figure -- 50% "
             "of patients without a nonfunctional allele prescribed "
             "clopidogrel at discharge -- was measured in a GENOTYPED "
             "cohort, where the genotype had already redirected poor and "
             "intermediate metabolizers away from clopidogrel. Using it as "
             "P(clopidogrel | PCI) in a counterfactual where the genotype is "
             "unknown would be circular, and multiplying it against a payoff "
             "that already represents the value of CHANGING the choice would "
             "double-discount the same fact."),
    time_horizon_years=HORIZON_YEARS, discount_rate=DISCOUNT_RATE,
    population="US adults 20+", relevant_diagnoses=("ACS", "PCI", "stroke"),
    competing_risk_note="Competing mortality is NOT modeled. Over a 10-year "
                        "horizon its effect on a first-MI cumulative "
                        "incidence is modest; over a lifetime horizon it "
                        "would not be, which is why the horizon is 10 years.",
    correlation_note="Not independent of the DPYD trigger: a cancer "
                     "diagnosis raises mortality and truncates "
                     "antiplatelet exposure. No joint model is claimed.",
    provenance="CDC event counts; CPIC guideline for the conditional link")

DPYD_TRIGGER = TriggerModel(
    "trigger:dpyd:fluoropyrimidine_exposure",
    clinical_event="colorectal cancer diagnosis",
    drug_or_action="fluoropyrimidine chemotherapy",
    event_probability=ProbabilityEstimate(
        0.039, ProbabilityBasis.PUBLISHED_CUMULATIVE_RISK,
        source="SEER Cancer Stat Facts, Colorectal Cancer: 'Approximately "
               "3.9 percent of men and women will be diagnosed with "
               "colorectal cancer at some point during their lifetime, based "
               "on 2021-2023 data.' "
               "https://seer.cancer.gov/statfacts/html/colorect.html",
        population="US men and women, lifetime", year="2021-2023",
        note="Published AS a lifetime cumulative risk, so no conversion is "
             "needed and competing risk is already embedded. Colorectal "
             "cancer alone understates fluoropyrimidine-relevant disease: "
             "breast (SEER lifetime risk 13.0% in women), gastric, "
             "pancreatic and head-and-neck cancers also use these agents."),
    action_given_event=ProbabilityEstimate(
        round(P_CHEMO_GIVEN_CRC * P_FLUOROPYRIMIDINE_GIVEN_CHEMO, 5),
        ProbabilityBasis.INCIDENCE_RATE,
        source=P_FP_GIVEN_CRC_SOURCE,
        population="US colorectal cancer patients, all stages",
        year="2016-2022 stage distribution; contemporary treatment data",
        note="A decision-analytic BUILD-UP from three sourced inputs and one "
             "conservative assumption, not a single published figure. "
             "P(chemotherapy | localized disease) is assumed ZERO, which "
             "understates the result, as does assigning zero to the 6% of "
             "cases that are unstaged."),
    time_horizon_years=50.0, expected_time_to_trigger_years=25.0,
    discount_rate=DISCOUNT_RATE,
    population="US adults, lifetime",
    competing_risk_note="Embedded in the SEER lifetime-risk estimate.",
    correlation_note="One cancer diagnosis can expose a person to several "
                     "PGx-relevant drugs at once; treated as a separate "
                     "pathway rather than jointly modeled.",
    provenance="SEER for the event; the conditional link is now built up "
               "from SEER stage distribution, registry chemotherapy receipt "
               "and population-based regimen shares")

ABACAVIR_TRIGGER = TriggerModel(
    "trigger:hla_b_5701:abacavir_exposure",
    clinical_event="HIV diagnosis",
    drug_or_action="abacavir consideration",
    event_probability=ProbabilityEstimate(
        round(cumulative_from_annual_hazard(31_800 / US_POPULATION,
                                            HORIZON_YEARS), 6),
        ProbabilityBasis.INCIDENCE_RATE,
        source="CDC HIV Data and Statistics: '31,800 estimated new HIV "
               "infections in the US' in 2022. Converted to a 10-year "
               "cumulative incidence over the US resident population. "
               "https://www.cdc.gov/hiv/data-research/facts-stats/",
        population="US resident population", year="2022",
        note="A POPULATION-AVERAGE rate applied to an individual, which is "
             "its main weakness: CDC attributes 67% of new infections to "
             "male-to-male sexual contact, so individual risk varies by more "
             "than an order of magnitude around this figure."),
    action_given_event=UNSOURCED,
    time_horizon_years=HORIZON_YEARS, discount_rate=DISCOUNT_RATE,
    population="US resident population",
    competing_risk_note="Not modeled; immaterial at this incidence over 10 "
                        "years.",
    provenance="CDC for the event. WHAT WOULD SETTLE THE CONDITIONAL LINK: "
               "the share of antiretroviral initiations in a stated recent "
               "year whose regimen contains abacavir, from a US treatment "
               "registry or claims series. It must be recent and dated -- "
               "abacavir's share of first-line therapy has fallen as "
               "tenofovir alafenamide-based regimens became standard, so a "
               "figure without a year attached cannot be assessed. "
               "P(abacavir | HIV) is UNSOURCED and "
               "falling -- abacavir is no longer a preferred first-line "
               "agent in most current regimens")

THIOPURINE_TRIGGER = TriggerModel(
    "trigger:tpmt_nudt15:thiopurine_exposure",
    clinical_event="an indication for thiopurine therapy (IBD, autoimmune "
                   "disease, or ALL maintenance)",
    drug_or_action="thiopurine prescription",
    event_probability=UNSOURCED,
    action_given_event=UNSOURCED,
    time_horizon_years=HORIZON_YEARS, discount_rate=DISCOUNT_RATE,
    provenance=(
        "PARTLY SOURCED, and blocked on the second link.\n\n"
        "EVENT LINK -- P(an indication for thiopurine therapy). The IBD "
        "component is now available: CDC/NCHS, National Health Interview "
        "Survey 2023-2024, reports diagnosed IBD in 1.6% (95% CI 1.47-1.71) "
        "of US adults, about 4.1 million people -- ulcerative colitis 1.2%, "
        "Crohn's disease 0.5%. It is NOT used as the event probability, "
        "because IBD is only one of the three indications this trigger "
        "names; autoimmune disease and ALL maintenance are unquantified "
        "here, so 1.6% would understate the event it is standing in for.\n\n"
        "CONDITIONAL LINK -- P(thiopurine prescription | indication). "
        "UNSOURCED and the binding constraint. Thiopurine use in IBD has "
        "been displaced substantially by biologics, so a pre-biologic "
        "utilization figure does not describe current practice, and an "
        "ever-use figure does not answer a question about prescribing "
        "today. A Veterans Affairs cohort reporting thiopurines in roughly "
        "a fifth of IBD patients was examined and REJECTED: it is ever-use "
        "rather than current use, and a predominantly male, older "
        "population is not a national denominator.\n\n"
        "WHAT WOULD SETTLE IT. A current-era US claims or registry "
        "analysis giving the fraction of prevalent IBD patients on active "
        "thiopurine therapy in a stated year, with the denominator defined "
        "as prevalent patients rather than incident starts -- plus "
        "equivalent figures for the autoimmune and ALL-maintenance "
        "indications, or a narrowing of this trigger to IBD alone so that "
        "the NHIS prevalence above becomes the matching denominator."))

TRIGGERS = {t.trigger_id: t for t in (
    CLOPIDOGREL_TRIGGER, DPYD_TRIGGER, ABACAVIR_TRIGGER, THIOPURINE_TRIGGER)}
