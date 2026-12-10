# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Published economic evaluations, each with the question it answers.

PART XIII. An external comparison is evidence only if the two things
compared answer the same question. Direction survives a wide gap;
magnitude almost never transfers. Every entry here therefore carries its
comparator, its denominator and its outcome metric, because those three
decide whether a number may be compared at all.

THE COMPARATOR DETERMINES THE SIGN. Across 35 published evaluations of
genotype-guided antiplatelet therapy, the SAME intervention is more
effective and more costly than clopidogrel, less costly than prasugrel,
and less costly AND less effective than ticagrelor. Nothing about the
intervention changed. Averaging across comparators would produce a
number describing no decision anyone faces.

THREE TRAPS THIS TABLE IS BUILT TO CATCH.

  Outcome metric is not always a QALY. Two entries below report cost per
  AVOIDED EVENT and one is a cost-CONSEQUENCE analysis with no utility
  at all. Reading any of them as an ICER would invent a denominator.

  Denominator is not always the same person. Per patient TESTED, per
  patient RANDOMIZED and per identified CARRIER differ by the reciprocal
  of carrier frequency, which is an order of magnitude for a rare
  phenotype.

  Price obsolescence can exceed the effect. The heterozygous FH ICER
  below rests on a 2015 wholesale cost of $14,350/year for PCSK9
  inhibitors; list prices were cut sharply in 2018-19, so reusing the
  ratio unrepriced is wrong by a large factor.
"""
from __future__ import annotations
# Restructure Phase 5: `econ.external_cea` (the old name) is an alias of this module; registering it before anything else
# runs keeps an import of the old name that happens while this module loads (an import cycle) working as before.
import sys as _sys  # noqa: E402
if __name__ != "__main__":   # run as a script, it stays a separate copy, as before
    _sys.modules["econ.external_cea"] = _sys.modules[__name__]
    setattr(_sys.modules["econ"], "external_cea", _sys.modules[__name__])

from dataclasses import dataclass
from enum import Enum


class OutcomeMetric(str, Enum):
    """What the evaluation's denominator actually is."""

    COST_PER_QALY = "COST_PER_QALY"
    COST_PER_LIFE_YEAR = "COST_PER_LIFE_YEAR"
    COST_PER_EVENT_AVOIDED = "COST_PER_EVENT_AVOIDED"
    COST_CONSEQUENCE_NO_UTILITY = "COST_CONSEQUENCE_NO_UTILITY"

    @property
    def is_an_icer(self) -> bool:
        return self in (OutcomeMetric.COST_PER_QALY,
                        OutcomeMetric.COST_PER_LIFE_YEAR)


class Denominator(str, Enum):
    PER_PATIENT_TESTED = "PER_PATIENT_TESTED"
    PER_PATIENT_RANDOMISED = "PER_PATIENT_RANDOMISED"
    PER_IDENTIFIED_CARRIER = "PER_IDENTIFIED_CARRIER"


@dataclass(frozen=True)
class ExternalCEA:
    pathway: str
    comparator: str
    population: str
    perspective: str
    horizon: str
    metric: OutcomeMetric
    denominator: Denominator
    delta_qaly: float | None
    delta_cost: float | None
    icer: str
    currency: str
    price_year: int | None
    discount_costs: float | None
    discount_health: float | None
    source: str
    pmid: str
    caveat: str = ""
    #: the key of the evaluation this is a SCENARIO of (the same paper's own variant of its base case). A scenario is carried and shown
    #: beside its base, never booked as a second evaluation: `monetization.evaluate` skips it, so adding one cannot move a booked value.
    scenario_of: str = ""

    @property
    def is_us(self) -> bool:
        return self.currency == "USD"

    @property
    def transferable_without_rebasing(self) -> bool:
        """US, 3%/3%, known price year. Anything else needs rebasing."""
        return (self.is_us and self.price_year is not None
                and self.discount_costs == 0.03
                and self.discount_health == 0.03)


EXTERNAL_CEAS: dict[str, ExternalCEA] = {
    "clopidogrel_vha": ExternalCEA(
        "clopidogrel",
        "no testing, the Veterans Health Administration's own mix 74% clopidogrel / 5% prasugrel / "
        "21% ticagrelor",
        "2800 hypothetical Veterans after ACS or PCI",
        "Veterans Health Administration", "12 months",
        OutcomeMetric.COST_PER_QALY, Denominator.PER_PATIENT_TESTED,
        delta_qaly=0.0027, delta_cost=-527.0,
        icer="dominant in 97.1% of simulations",
        currency="USD", price_year=2020,
        discount_costs=None, discount_health=None,
        source="CYP2C19-guided P2Y12 therapy in Veterans, "
               "Eur Heart J Qual Care Clin Outcomes 2023",
        pmid="35652783",
        caveat="THE MOST USEFUL SENTENCE IN THE ANTIPLATELET LITERATURE "
               "for this engine: de-escalation together WITH escalation "
               "is required for testing to be cost-effective. Modeling "
               "escalation alone against universal clopidogrel does not "
               "reproduce this result. Bleeding harm is explicitly "
               "modeled and non-zero: 3 bleeds caused against 27 "
               "myocardial infarctions and 8 deaths averted."),
    # F5 (2026-11-28, review R2): the same paper's own scenario with ticagrelor priced like prasugrel, the variant that transfers to today's prices.
    # Table 1 prints it (labeled "Scenario 1: ticagrelor cost the same as prasugrel"): 12,752,897 and 11,722,656 USD in total for 2,800 people,
    # 4,555 and 4,187 USD a person, 2,409 and 2,417 QALYs in total, so an incremental -368 USD and 0.0027 QALYs a person and an ICER of -135,043.
    "clopidogrel_vha_ticagrelor_at_prasugrel_price": ExternalCEA(
        "clopidogrel",
        "no testing, the same observed Veterans mix 74% clopidogrel / 5% prasugrel / 21% ticagrelor, with ticagrelor priced like prasugrel",
        "2800 hypothetical Veterans after ACS or PCI",
        "Veterans Health Administration", "12 months",
        OutcomeMetric.COST_PER_QALY, Denominator.PER_PATIENT_TESTED,
        delta_qaly=0.0027, delta_cost=-368.0,
        icer="dominant (the printed ICER is -135,043 dollars per QALY: both terms favor testing)",
        currency="USD", price_year=2020,
        discount_costs=None, discount_health=None,
        source="CYP2C19-guided P2Y12 therapy in Veterans, Eur Heart J Qual Care Clin Outcomes 2023, Table 1, p. 252",
        pmid="35652783",
        scenario_of="clopidogrel_vha",
        caveat="THE VARIANT THAT TRANSFERS TO TODAY'S PRICES, carried beside its base case and not booked: the base case prices ticagrelor "
               "at the 2020 Federal Supply Schedule's 10.61 dollars a day (prasugrel 0.25, clopidogrel 0.05), and the paper's own text expects "
               "ticagrelor to fall to prasugrel's price once its patent ends in 2021. At that price the saving is 368 dollars against 527 with "
               "the same 0.0027 QALYs a person tested, which is about 741 dollars of net benefit at the report's threshold in price-year "
               "dollars against about 923 for the base case. The engine's own de-escalation row prices generic ticagrelor from its 2026 "
               "pharmacy price list, 41.13 dollars more than clopidogrel for 90 days (about 0.46 dollars a day). De-escalation together WITH escalation is still what makes testing pay."),
    "thiopurine_topic": ExternalCEA(
        "thiopurines_azathioprine_6_mercaptopurine",
        "standard dosing without genotyping",
        "adults with inflammatory bowel disease starting thiopurines, "
        "30 Dutch hospitals",
        "societal, including productivity losses", "20 weeks",
        OutcomeMetric.COST_PER_QALY, Denominator.PER_PATIENT_TESTED,
        delta_qaly=0.001, delta_cost=-52.0,
        icer="uninformative: both components straddle zero",
        currency="EUR", price_year=2016,
        discount_costs=0.0, discount_health=0.0,
        source="Sluiter et al., J Crohns Colitis 2019, CEA within TOPIC",
        pmid="30698675",
        caveat="Not discounted, by design, over a 20-week horizon. The "
               "QALY difference of 0.001 with a 95% interval spanning "
               "-0.009 to 0.010 is a null, and the corresponding trial "
               "effect is RR 0.93 per patient tested against RR 0.11 "
               "per carrier. Genotyping cost of EUR 150 is a tariff "
               "convention, not a measured price."),
    "abacavir_schackman": ExternalCEA(
        "abacavir", "abacavir-based therapy without HLA-B*57:01 testing",
        "simulated US cohort initiating HIV therapy",
        "US medical costs", "lifetime",
        OutcomeMetric.COST_PER_QALY, Denominator.PER_PATIENT_TESTED,
        delta_qaly=0.0033, delta_cost=110.0,
        icer="$36,700 per QALY",
        # Methods: "lifetime direct medical costs in 2006 U.S. dollars" (full text, PMC2648845; review 2026-11-18, L2-06). It
        # was None here while the modeled total and the HLA-B*57:01 row already used 2006.
        currency="USD", price_year=2006,
        discount_costs=0.03, discount_health=0.03,
        source="Schackman BR et al., AIDS 2008;22(15):2025-2033",
        pmid="18784465",
        caveat="THE ICER IS CONDITIONAL ON A $4/MONTH DRUG PRICE GAP. "
               "The authors state testing is cost-effective only if "
               "abacavir is as effective as and cheaper than tenofovir; "
               "modeled monthly costs were $1,135 against $1,139. It is "
               "not robust to current pricing. Carrier-conditional "
               "reaction rate is the PREDICT-1 positive predictive "
               "value, 47.9%, with a negative predictive value of 100%."),
    "allopurinol_park": ExternalCEA(
        "allopurinol", "allopurinol without HLA-B*58:01 screening",
        "gout with chronic renal insufficiency, Korea",
        "direct medical costs, two tertiary hospitals", "12 months",
        OutcomeMetric.COST_CONSEQUENCE_NO_UTILITY,
        Denominator.PER_PATIENT_TESTED,
        delta_qaly=None, delta_cost=-138.0,
        icer="not applicable: no QALYs are produced",
        currency="USD", price_year=None,
        discount_costs=None, discount_health=None,
        source="Park DJ et al., Arthritis Care Res 2015;67(2):280-287",
        pmid="25047754",
        caveat="NO ICER EXISTS HERE. Effectiveness is the probability of "
               "continuing gout treatment without a severe cutaneous "
               "reaction, 100% against 97.8%. Converting to a cost per "
               "QALY would invent the denominator. A commonly cited "
               "'Stamp 2016' allopurinol CEA does not exist: PMID "
               "29272508 is a narrative review."),
    "carbamazepine_plumpton": ExternalCEA(
        "carbamazepine", "carbamazepine without HLA-A*31:01 testing",
        "patients with epilepsy initiating carbamazepine",
        "UK NHS", "lifetime Markov",
        OutcomeMetric.COST_PER_QALY, Denominator.PER_PATIENT_TESTED,
        delta_qaly=None, delta_cost=None,
        icer="GBP 12,808 per QALY",
        currency="GBP", price_year=None,
        discount_costs=None, discount_health=None,
        source="Plumpton CO et al., Epilepsia 2015;56(4):556-563",
        pmid="26046144",
        caveat="The ICER is driven by lamotrigine's seizure efficacy in "
               "test-positives, not by the avoided reaction: sensitivity "
               "analysis names remission rates for alternative "
               "antiepileptics as the decisive input. Cutaneous "
               "reactions fall only from 780 to 700 per 10,000."),
    "allopurinol_jutkowitz": ExternalCEA(
        "allopurinol", "no HLA-B*58:01 testing before allopurinol "
        "initiation; carriers identified by testing receive febuxostat",
        "US adults initiating urate-lowering therapy for gout, modeled "
        "separately by race/ethnicity",
        "not stated in the abstract (US costs)", "lifetime",
        OutcomeMetric.COST_PER_QALY, Denominator.PER_PATIENT_TESTED,
        delta_qaly=None, delta_cost=None,
        icer="stratified: USD 64,190 per QALY (Asian), USD 83,450 "
             "(African American), USD 183,720 (White and Hispanic)",
        currency="USD", price_year=2016,
        discount_costs=0.03, discount_health=0.03,
        source="Jutkowitz E et al., Semin Arthritis Rheum "
               "2017;46(5):594-600",
        pmid="27916277",
        caveat="STRATIFIED AT SOURCE. Against a USD 109,000/QALY "
               "threshold, testing is cost-effective for Asian and "
               "African American patients and not for White or Hispanic "
               "patients. Modeled SJS/TEN risk per allopurinol initiator "
               "is 1/336, 1/735 and 1/3,846 with carrier frequencies of "
               "7.4%, 3.8% and 0.7%; halving that risk makes testing not "
               "cost-effective in every group. The estimand is per "
               "patient initiating allopurinol, not per carrier. Tables 1 "
               "and 2 print the inputs (carrier frequency, risk, costs, "
               "QALYs by group) but not the number of patients switched to "
               "febuxostat, so a per-carrier figure is derived from them "
               "(econ/pathways/pgx/hla_b5801_strata.py), not read. The "
               "model predates CARES and its febuxostat price is the 2016 "
               "brand price; the engine's per-carrier base case reprices "
               "the switch at today's US generic prices and carries the "
               "brand price as a labeled scenario."),
    "carbamazepine_b1502_choi": ExternalCEA(
        "carbamazepine", "no HLA-B*15:02 screening, carbamazepine "
        "started; screen-positive patients start levetiracetam instead",
        "adult patients of Asian ancestry with epilepsy in the US being "
        "considered for carbamazepine",
        "not stated in the abstract (US costs)", "lifetime Markov",
        OutcomeMetric.COST_PER_QALY, Denominator.PER_PATIENT_TESTED,
        delta_qaly=None, delta_cost=None,
        icer="USD 27,058 per QALY",
        currency="USD", price_year=None,
        discount_costs=None, discount_health=None,
        source="Choi H, Mohit B, Epilepsia 2019;60(7):1472-1481",
        pmid="31158306",
        caveat="STRATUM-SPECIFIC: patients of Asian ancestry only, below "
               "a USD 50,000/QALY threshold in 99.69% of probabilistic "
               "runs. The estimand is per patient screened before a "
               "carbamazepine decision, not per carrier. The ICER is "
               "published without its components, so no net benefit can "
               "be formed from it. This is the source the HLA-B*15:02 "
               "row needed; the row cited a Chen 2011 cost-effectiveness "
               "analysis that does not exist (Chen 2011, NEJM, PMID "
               "21428768, is a screening cohort with no costs)."),
    "tricyclic_pgx_trial": ExternalCEA(
        "codeine_antidepressant_metabolism",
        "treatment as usual: tricyclic dosing without genotyping",
        "111 patients with major depressive disorder, multicenter "
        "randomized controlled trial",
        "healthcare (a societal arm is reported separately and "
        "REVERSES the sign)", "26 weeks",
        OutcomeMetric.COST_PER_QALY, Denominator.PER_PATIENT_TESTED,
        delta_qaly=0.0012, delta_cost=-521.0,
        icer="uninformative: the QALY interval straddles zero",
        currency="EUR", price_year=2022,
        discount_costs=0.0, discount_health=0.0,
        source="Genotype-specific tricyclic antidepressant dosing in "
               "major depressive disorder: a trial-based economic "
               "evaluation, Value in Health 2025",
        pmid="40769295",
        caveat="THE FIRST ECONOMIC EVIDENCE FOR THIS GENE, AND IT IS A "
               "NULL. Both quality-adjusted differences straddle zero: "
               "-0.0125 (95% CI -0.0404 to 0.0149) at 13 weeks and "
               "0.0012 (95% CI -0.0491 to 0.0574) at 26 weeks. The "
               "13-week point estimate is NEGATIVE -- genotype-guided "
               "dosing did numerically worse. "
               "AND THE SIGN FLIPS WITH PERSPECTIVE at the same "
               "timepoint: +581 from the healthcare perspective against "
               "-1,644 from the societal one, because the societal arm "
               "counts productivity losses that the healthcare arm does "
               "not. Reporting one without naming it would let a "
               "perspective choice masquerade as a finding. n=111, "
               "26 weeks, undiscounted."),
    "heterozygous_fh_kazi": ExternalCEA(
        "familial_hypercholesterolemia",
        "adding ezetimibe to statin therapy",
        "US adults 35-94 with heterozygous FH",
        "health system", "lifetime",
        OutcomeMetric.COST_PER_QALY, Denominator.PER_IDENTIFIED_CARRIER,
        delta_qaly=None, delta_cost=None,
        icer="$503,000 per QALY (80% UI $493,000-$1,737,000)",
        currency="USD", price_year=2015,
        discount_costs=None, discount_health=None,
        source="Kazi DS et al., JAMA 2016;316(7):743-753",
        pmid="27533159",
        caveat="PRICE-OBSOLETE. Built on a 2015 wholesale PCSK9 "
               "inhibitor cost of $14,350/year; the paper states the "
               "price would need to fall to $4,536 to reach $100,000 "
               "per QALY, and list prices were cut sharply in 2018-19. "
               "This is a MANAGEMENT comparison -- the carrier is known "
               "in both arms -- which is why it is admissible at all."),
}


def for_pathway(pathway: str) -> list[ExternalCEA]:
    return [c for c in EXTERNAL_CEAS.values() if c.pathway == pathway]


def audit() -> dict:
    cs = [c for c in EXTERNAL_CEAS.values() if not c.scenario_of]       # a scenario is a variant of an evaluation, not another one
    return {
        "scenarios_carried": sum(1 for c in EXTERNAL_CEAS.values() if c.scenario_of),
        "evaluations": len(cs),
        "pathways_covered": len({c.pathway for c in cs}),
        "report_a_true_icer": sum(c.metric.is_an_icer for c in cs),
        "no_utility_produced": sum(
            c.metric is OutcomeMetric.COST_CONSEQUENCE_NO_UTILITY
            for c in cs),
        "transferable_without_rebasing": sum(
            c.transferable_without_rebasing for c in cs),
        "us_based": sum(c.is_us for c in cs),
    }
