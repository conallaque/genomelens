# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""What `p_rx` actually MEANS, per pathway, and whether it may be multiplied.

WHY THIS IS RELEASE-CRITICAL. A field existing in a table does not
establish that it can be combined with the others. Every conditional
pharmacogenomic value in this engine is scaled by `p_rx`, and if that
number is a 30-day prevalence while the value it multiplies is a lifetime
conditional payoff, the product is not an expected value of anything. The
error is invisible in the output -- it produces a plausible smaller
number -- so it has to be caught at the semantics layer or not at all.

THE TWO REPOSITORY TABLES DO NOT AGREE ON THE DEFINITION.
`value_of_information.PGX_CEA` declares "p_rx = P(prescribed over a
lifetime)". `health_economics.PGX_ECONOMICS` declares nothing at all. The
values coincide where the tables overlap, so nothing has ever diverged
numerically, but a shared value under two definitions is one definition
short, not agreement.

WHAT THE PUBLISHED EVIDENCE ACTUALLY MEASURES. The best US population
sources do not report lifetime exposure for these drugs. NHANES reports
PAST 30 DAYS. MEPS and its derivatives report PATIENT COUNTS, which are
not probabilities until divided by a denominator the source does not
supply. Disease-prevalence anchors like gout or epilepsy answer a third
question -- who is ELIGIBLE -- which is not the same as who is treated.
So the registered figures cannot be confirmed as lifetime exposure from
the sources available, and none is recorded here as verified.

UPDATE 2026-10-15 (project approved pricing the value-of-information surface on a labeled default exposure). The REGISTERED values
below are the production table's, unchanged; the sourced TEN-YEAR defaults the value-of-information table now uses are in
`PROPOSED_TEN_YEAR_P_RX`, and the production table is not synced to them because its whole-dollar rows would print $0 (see
`econ/health_economics.PGX_ECONOMICS`). A research pass
(docs/research/hema/prx_research.json) found measured 4- and 5-year first-exposure probabilities in older clinic and claims
populations (Schildcrout 2012, PMID 22739144: clopidogrel 12.0%, warfarin 15.6%, simvastatin 33.3%, azathioprine 1.7%, abacavir 0.16% over
five years; Samwald 2016, PMID 27764192: four-year incident use in claims) and no lifetime figure for any drug. Every registered p_rx is now
a TEN-YEAR figure (the engine's personal horizon), DERIVED from those anchors and US utilization data on treatment shares that are
labeled assumptions, and matched to the exposed population its p_adr was measured in. They remain labeled defaults (MODEL_DEFAULT
here: none is a measurement for a general adult), so the exposure dimension of an evidence grade is still a default; what changed is that
they are no longer unexplained round numbers and they say what window they cover. They are NOT the same in every table: the value-of-information table
and the key records carry them, the production table keeps the registered round numbers (`pgx_cea_resolution.p_rx_divergences()`).

THESE VALUES ARE MODEL DEFAULTS AND ARE LABELED AS SUCH. Every `p_rx` in
this engine is a round number with no per-parameter citation: 0.02, 0.03,
0.05, 0.08, 0.10, 0.15, 0.20. The table header calls the entries
"rounded to order-of-magnitude" and that is the honest reading. A
pathway-level `src` naming a CPIC guideline does not source an exposure
probability -- CPIC states what to do given a genotype, it does not
measure how many people get the drug. Recording them as
LITERATURE_PARAMETER would be a source-genre mismatch.
"""
from __future__ import annotations
# Restructure Phase 5: `econ.exposure_semantics` (the old name) is an alias of this module; registering it before anything else
# runs keeps an import of the old name that happens while this module loads (an import cycle) working as before.
import sys as _sys  # noqa: E402
if __name__ != "__main__":   # run as a script, it stays a separate copy, as before
    _sys.modules["econ.exposure_semantics"] = _sys.modules[__name__]
    setattr(_sys.modules["econ"], "exposure_semantics", _sys.modules[__name__])

from dataclasses import dataclass
from enum import Enum


class ExposureMeasure(str, Enum):
    """What an exposure figure counts. These are not interchangeable."""

    ANNUAL_USE_PREVALENCE = "ANNUAL_USE_PREVALENCE"
    ANNUAL_INITIATION_PROBABILITY = "ANNUAL_INITIATION_PROBABILITY"
    MULTIYEAR_EXPOSURE_PROBABILITY = "MULTIYEAR_EXPOSURE_PROBABILITY"
    LIFETIME_EXPOSURE_PROBABILITY = "LIFETIME_EXPOSURE_PROBABILITY"
    PREVALENCE_AMONG_ELIGIBLE_PATIENTS = "PREVALENCE_AMONG_ELIGIBLE_PATIENTS"
    #: NHANES asks about the past 30 days. The project taxonomy had no
    #: label for it, and forcing it into ANNUAL_USE_PREVALENCE would
    #: silently annualize a figure by roughly an unknown factor.
    PAST_30_DAY_USE_PREVALENCE = "PAST_30_DAY_USE_PREVALENCE"
    #: A count of people or prescriptions. NOT a probability.
    PATIENT_COUNT = "PATIENT_COUNT"
    UNDECLARED = "UNDECLARED"

    @property
    def is_a_probability(self) -> bool:
        return self not in (ExposureMeasure.PATIENT_COUNT,
                            ExposureMeasure.UNDECLARED)

    def may_multiply_a_lifetime_value(self) -> bool:
        """Only a lifetime exposure probability may scale a lifetime
        conditional payoff without a time model in between."""
        return self is ExposureMeasure.LIFETIME_EXPOSURE_PROBABILITY


class Provenance(str, Enum):
    OBSERVED = "OBSERVED"
    DERIVED = "DERIVED"
    INFERRED = "INFERRED"
    MODEL_DEFAULT = "MODEL_DEFAULT"
    CONFIGURATION = "CONFIGURATION"
    LITERATURE_PARAMETER = "LITERATURE_PARAMETER"


@dataclass(frozen=True)
class ExposureAnchor:
    """A published exposure figure, with the period it actually covers."""

    label: str
    value: float | int
    measure: ExposureMeasure
    reference_period: str
    population: str
    data_years: str
    source: str
    pmid: str | None = None
    caution: str = ""


#: VERIFIED ANCHORS. None of these is a lifetime exposure probability, so
#: none can be dropped into `p_rx` as it is currently used.
ANCHORS: dict[str, ExposureAnchor] = {
    "opioids_any": ExposureAnchor(
        "any prescription opioid", 0.057,
        ExposureMeasure.PAST_30_DAY_USE_PREVALENCE,
        "in the past 30 days", "US adults aged 20 and over", "2015-2018",
        "NCHS Data Brief 369 (Hales, Martin, Gu, June 2020), NHANES",
        caution="30-day, not annual and not lifetime. Annual exposure is "
                "strictly higher by an unmeasured factor."),
    "antidepressants_any": ExposureAnchor(
        "any antidepressant", 0.132,
        ExposureMeasure.PAST_30_DAY_USE_PREVALENCE,
        "in the past 30 days", "US adults aged 18 and over", "2015-2018",
        "NCHS Data Brief 377 (Brody, Gu, Sept 2020), NHANES",
        caution="Not comparable to NCHS Data Brief 528's 11.4%, which is "
                "a different survey (NHIS), a different period and a "
                "different construct -- medication FOR DEPRESSION, which "
                "excludes antidepressants given for anxiety, neuropathic "
                "pain, insomnia and migraine."),
    "gout_prevalence": ExposureAnchor(
        "gout in US adults", 0.039,
        ExposureMeasure.PREVALENCE_AMONG_ELIGIBLE_PATIENTS,
        "point prevalence", "US adults", "NHANES 2015-2016",
        "Chen-Xu et al., Arthritis Rheumatol 2019;71:991-999",
        pmid="30618180",
        caution="Disease prevalence, i.e. who is ELIGIBLE. Not exposure."),
    "urate_lowering_among_gout": ExposureAnchor(
        "urate-lowering therapy among gout patients", 0.33,
        ExposureMeasure.PREVALENCE_AMONG_ELIGIBLE_PATIENTS,
        "use among patients with gout", "US adults with gout",
        "NHANES 2007-2014",
        "Chen-Xu et al., Arthritis Rheumatol 2019;71:991-999",
        pmid="30618180",
        caution="CLASS-LEVEL, including febuxostat and probenecid, not "
                "allopurinol specifically. Its window (2007-2014) also "
                "differs from the prevalence window (2015-2016), so the "
                "two are not a matched pair."),
    "epilepsy_adults": ExposureAnchor(
        "active epilepsy in US adults", 0.011,
        ExposureMeasure.PREVALENCE_AMONG_ELIGIBLE_PATIENTS,
        "at least one seizure in the past 12 months",
        "US adults aged 18 and over", "NHIS 2021",
        "Kobau, Luncheon, Greenlund, Epilepsy Behav 2023;142:109180",
        caution="Use the ADULT figure. The widely quoted 1.2% is all-ages "
                "over a total-population denominator including children. "
                "Carbamazepine also treats trigeminal neuralgia and "
                "bipolar disorder, so epilepsy UNDERSTATES the eligible "
                "pool by an unquantified amount."),
    "schildcrout_clopidogrel_5y": ExposureAnchor(
        "first clopidogrel exposure", 0.120,
        ExposureMeasure.MULTIYEAR_EXPOSURE_PROBABILITY,
        "within 5 years of entering care (Kaplan-Meier)", "52,942 adults in a Vanderbilt medical home", "2005-2010",
        "Schildcrout et al., Clin Pharmacol Ther 2012;92:235-42", pmid="22739144",
        caution="A clinic population the authors call older and sicker than the general population, median age 54: a ceiling for "
                "a general adult, not a general-adult measurement. Warfarin 15.6%, simvastatin 33.3%, azathioprine 1.7% and "
                "abacavir 0.16% come from the same paper."),
    "samwald_medicare_clopidogrel_4y": ExposureAnchor(
        "incident clopidogrel use", 0.051,
        ExposureMeasure.MULTIYEAR_EXPOSURE_PROBABILITY,
        "four years, incident use", "Medicare beneficiaries aged 65 and over, n = 5,429,266", "2009-2012",
        "Samwald et al., PLoS One 2016", pmid="27764192",
        caution="Claims-based and not nationally weighted; first use inside a window, not first-ever use. Aged 65 and over."),
    "clopidogrel_patients": ExposureAnchor(
        "clopidogrel patients", 3_656_674, ExposureMeasure.PATIENT_COUNT,
        "calendar year", "US, MEPS-derived", "2024",
        "ClinCalc DrugStats (CC BY-SA 4.0)",
        caution="A COUNT, not a probability. The source does not publish "
                "a denominator, and 'estimated number of patients' is "
                "undefined on the source page. License is CC BY-SA 4.0, "
                "which is viral -- redistributing a derived parameter "
                "table may oblige ShareAlike on the derivative."),
}

#: NOT A PROBABILITY, recorded because it is the likeliest misreading in
#: this whole area. CDC reports 35.4 opioid prescriptions dispensed per
#: 100 persons in 2024. The numerator is PRESCRIPTIONS: one patient with
#: four refills contributes four. It cannot be read as 35.4% exposed.
OPIOID_DISPENSING_RATE_IS_NOT_A_PROBABILITY = {
    "value_per_100_persons": 35.4, "year": 2024,
    "source": "CDC opioid dispensing rate maps (IQVIA Xponent)",
    "why_not": "numerator is prescriptions, not people",
}


@dataclass(frozen=True)
class PrxSemantics:
    """The semantics of one pathway's `p_rx`, and whether it is sourced."""

    pathway: str
    drug: str
    registered_value: float
    declared_measure: ExposureMeasure
    provenance: Provenance
    nearest_anchor: str | None
    blocking_issue: str

    @property
    def semantics_are_established(self) -> bool:
        """True when we know WHAT the field denotes.

        Deliberately separate from whether the VALUE is sourced. Knowing
        that a number is an undeclared model default IS established
        semantics; it is simply not a citation.
        """
        return self.declared_measure is not ExposureMeasure.UNDECLARED

    @property
    def value_is_sourced(self) -> bool:
        return self.provenance is Provenance.LITERATURE_PARAMETER


_DERIVED_ISSUE = (
    "The registered value is an unsourced round default. A TEN-YEAR, DERIVED, LABELED default exists (PROPOSED_TEN_YEAR_P_RX, "
    "2026-10-15, docs/research/hema/prx_research.json): measured 4- and 5-year first-exposure figures in older clinic or claims "
    "populations, converted to ten years for a 40-year-old on assumed treatment shares. The value-of-information table uses it; this "
    "registered value is the production table's, not synced. Not a measurement for a general adult, and no lifetime figure exists.")

_DEFAULT_ISSUE = (
    "Registered as a round order-of-magnitude default with no "
    "per-parameter citation. The pathway `src` names a CPIC guideline, "
    "which states what to do given a genotype and does not measure how "
    "many people receive the drug, so it cannot source this field.")

PRX_SEMANTICS: dict[str, PrxSemantics] = {
    p.pathway: p for p in (
        PrxSemantics("warfarin_dosing", "warfarin", 0.08,
                     ExposureMeasure.LIFETIME_EXPOSURE_PROBABILITY,
                     Provenance.MODEL_DEFAULT, None, _DERIVED_ISSUE),
        PrxSemantics("clopidogrel", "clopidogrel", 0.10,
                     ExposureMeasure.LIFETIME_EXPOSURE_PROBABILITY,
                     Provenance.MODEL_DEFAULT, "schildcrout_clopidogrel_5y",
                     _DERIVED_ISSUE + " Clopidogrel: 12.0% over five years in a clinic "
                     "population (Schildcrout; 5.1% over four years in Medicare), but the exposed population p_adr was measured in is PCI "
                     "patients, so the figure is PCI with clopidogrel over ten years (about 0.02), not any clopidogrel use."),
        PrxSemantics("codeine_antidepressant_metabolism",
                     "codeine / antidepressants", 0.15,
                     ExposureMeasure.LIFETIME_EXPOSURE_PROBABILITY,
                     Provenance.MODEL_DEFAULT, "antidepressants_any",
                     "TWO CLINICAL DECISIONS UNDER ONE FIELD. Opioid "
                     "analgesia and antidepressant selection have "
                     "different outcomes, comparators and exposure "
                     "probabilities, and one p_rx cannot describe both. "
                     "The available anchors (5.7% opioids, 13.2% "
                     "antidepressants) are also 30-day, not lifetime."),
        PrxSemantics("tacrolimus_dosing", "tacrolimus", 0.05,
                     ExposureMeasure.LIFETIME_EXPOSURE_PROBABILITY,
                     Provenance.MODEL_DEFAULT, None, _DERIVED_ISSUE),
        PrxSemantics("thiopurines_azathioprine_6_mercaptopurine",
                     "thiopurines", 0.03,
                     ExposureMeasure.LIFETIME_EXPOSURE_PROBABILITY,
                     Provenance.MODEL_DEFAULT, None, _DERIVED_ISSUE),
        PrxSemantics("simvastatin_myopathy_avoidance", "simvastatin", 0.20,
                     ExposureMeasure.LIFETIME_EXPOSURE_PROBABILITY,
                     Provenance.MODEL_DEFAULT, None, _DERIVED_ISSUE),
        PrxSemantics("irinotecan_dosing", "irinotecan", 0.02,
                     ExposureMeasure.LIFETIME_EXPOSURE_PROBABILITY,
                     Provenance.MODEL_DEFAULT, None, _DERIVED_ISSUE),
        PrxSemantics("abacavir", "abacavir", 0.02,
                     ExposureMeasure.LIFETIME_EXPOSURE_PROBABILITY,
                     Provenance.MODEL_DEFAULT, "schildcrout_clopidogrel_5y",
                     _DERIVED_ISSUE + " Abacavir: 0.16% over five years in a clinic population (Schildcrout), and a lifetime HIV risk of "
                     "about 1 in 120 (CDC) at an assumed abacavir share of 0.15 of first-line regimens; the registered 0.02 was 15 to 50 times too "
                     "high on any window."),
        PrxSemantics("fluoropyrimidine_toxicity", "fluoropyrimidines", 0.03,
                     ExposureMeasure.LIFETIME_EXPOSURE_PROBABILITY,
                     Provenance.MODEL_DEFAULT, None,
                     _DERIVED_ISSUE + " Fluoropyrimidines: ten-year cancer incidence (colorectal 3.9% lifetime x the repo's 0.269 treated share, "
                     "breast, gastric) at assumed systemic-treatment shares. Added with the production DPYD row (2026-10-15)."),
    )
}


def audit() -> dict:
    """Semantics established vs values sourced. They are different counts."""
    rows = list(PRX_SEMANTICS.values())
    return {
        "pathways": len(rows),
        "semantics_established": sum(r.semantics_are_established
                                     for r in rows),
        "values_sourced": sum(r.value_is_sourced for r in rows),
        "model_defaults": sum(r.provenance is Provenance.MODEL_DEFAULT
                              for r in rows),
        "verified_anchors": len(ANCHORS),
        "anchors_usable_as_lifetime_prx": sum(
            a.measure.may_multiply_a_lifetime_value() for a in
            ANCHORS.values()),
    }


#: THE SOURCED TEN-YEAR DEFAULTS (2026-10-15, docs/research/hema/prx_research.json), used by the value-of-information table and its key
#: records: the probability of at least one prescription over ten years for a 40-year-old, matched to the exposed population p_adr was
#: measured in, DERIVED on labeled treatment-share assumptions from measured 4- and 5-year anchors. Not lifetime, and not a measurement.
PROPOSED_TEN_YEAR_P_RX: dict[str, float] = {
    "warfarin_dosing": 0.015, "clopidogrel": 0.02, "codeine_antidepressant_metabolism": 0.20, "tacrolimus_dosing": 0.003,
    "thiopurines_azathioprine_6_mercaptopurine": 0.006, "simvastatin_myopathy_avoidance": 0.04, "irinotecan_dosing": 0.0015,
    "abacavir": 0.0004, "fluoropyrimidine_toxicity": 0.005,
}


# ── verified US utilization, added after the p_rx audit ───────────────────
#
# THE DECISIVE RESULT: for the three best-studied drugs in this engine,
# LIFETIME exposure probability is NOT_FOUND. Every registered `p_rx` is
# declared lifetime, and no source publishes a lifetime figure for any of
# them. What exists is annual use prevalence, which is 5-15x smaller.

@dataclass(frozen=True)
class UtilizationAnchor:
    """Annual utilization, with the denominator it was computed against."""

    drug: str
    annual_use_prevalence_us_adults: float | None
    part_d_prevalence: float | None
    lifetime_exposure_probability: None
    registered_p_rx: float
    source: str
    caution: str = ""


UTILIZATION: dict[str, UtilizationAnchor] = {
    "clopidogrel": UtilizationAnchor(
        "clopidogrel", 0.01370, 0.06273, None, 0.10,
        "MEPS 2024 via ClinCalc (3,656,674 patients) over Census "
        "Vintage-2024 US 18+ (266,978,268); CMS Part D 2024 "
        "(3,410,818 of 54,375,198 enrollees)",
        caution="LOWER BOUND, NOT A POINT ESTIMATE. The MEPS national "
                "total fails a floor test: Part D alone implies about "
                "4,265,218 users before any commercial, Medicaid or VA "
                "user is counted, which exceeds the 3,656,674 MEPS "
                "claims as the US TOTAL. Warfarin and simvastatin pass "
                "the same test, so this is drug-specific sampling error "
                "rather than a general indictment of the source."),
    "warfarin": UtilizationAnchor(
        "warfarin", 0.00525, 0.01723, None, 0.08,
        "MEPS 2024 via ClinCalc (1,402,463 patients); CMS Part D 2024 "
        "(936,967 of 54,375,198)",
        caution="Falling fast: Part D beneficiaries -37.9% and claims "
                "-41.7% from 2020 to 2024. Warfarin is now 13.5% of oral "
                "anticoagulant beneficiaries, apixaban having taken the "
                "market. A static p_rx will drift further every year."),
    "simvastatin": UtilizationAnchor(
        "simvastatin", 0.02138, 0.06748, None, 0.20,
        "MEPS 2024 via ClinCalc (5,708,410 patients); CMS Part D 2024 "
        "(3,669,172 of 54,375,198)",
        caution="THE SLCO1B1 DENOMINATOR ERROR. The pharmacogenomic "
                "evidence is simvastatin-SPECIFIC, but simvastatin is "
                "only 11.2% of statin beneficiaries in Part D 2024 -- "
                "atorvastatin and rosuvastatin together are 79.2%. A "
                "model that applies SLCO1B1 simvastatin myopathy "
                "economics to 'statin users' overstates the addressable "
                "population by roughly ninefold. Simvastatin fell from "
                "the 4th to the 26th most prescribed drug, 2014 to 2024."),
}


def lifetime_exposure_is_unavailable() -> tuple[str, ...]:
    """Drugs whose registered p_rx is declared lifetime and unverifiable.

    Not a hedge. For clopidogrel, warfarin and simvastatin the published
    literature supplies annual use prevalence and prevalence among
    eligible patients, and no lifetime exposure probability at all.
    """
    return tuple(k for k, v in UTILIZATION.items()
                 if v.lifetime_exposure_probability is None)


def registered_over_annual(drug: str) -> float | None:
    """How many times larger the registered p_rx is than annual use.

    Consistent with a lifetime reading, but does NOT confirm one: any
    multiyear horizon would also produce a ratio above one, and nothing
    here pins which horizon was intended.
    """
    u = UTILIZATION.get(drug)
    if u is None or not u.annual_use_prevalence_us_adults:
        return None
    return u.registered_p_rx / u.annual_use_prevalence_us_adults
