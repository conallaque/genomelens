# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Sourced US costs and health-state utilities, with their hazards attached.

EVERY VALUE CARRIES ITS PRICE YEAR, ITS PERSPECTIVE AND WHAT KIND OF
QUANTITY IT IS. Those three are not metadata; they are the difference
between a number that can be used and one that cannot.

THREE HAZARDS THIS REGISTRY MAKES UNAVOIDABLE.

  A CHARGE IS NOT A COST IS NOT A PAYMENT. For one kidney transplant
  grouping the submitted charge is $336,427 and the Medicare payment is
  $26,489 -- a factor of 12.7 for the same admission. Figures circulating
  from actuarial compilations are usually charges. Storing all three in
  one field would admit that error silently, so the kind is part of the
  record.

  PLACE OF SERVICE MOVES A PRICE MORE THAN THE CODE CHOICE DOES.
  Screening mammography pays $34.89 in a facility and $92.58 in an
  office: 2.65x on the identical code. A cost model that does not take
  place of service as an input is underdetermined.

  A REGRESSION COEFFICIENT IS NOT A HEALTH STATE. The condition
  decrements below come from a censored least-absolute-deviations model
  and run near 0.04, while the MINIMUM POSSIBLE change in the EQ-5D
  index under US weights is 0.140. No respondent can move by 0.04. They
  are population-average marginal effects -- legitimate as such, and NOT
  the utility difference between two observable states. The same source
  reports ordinary least squares and Tobit estimates running 60% and
  143% higher, so a figure quoted from it without naming the estimator
  is underdetermined too.

WHAT IS DELIBERATELY ABSENT. No lifetime cost is recorded for anything,
because no source consulted reports one, and ischemic stroke's index
admission is not separable from intracranial hemorrhage: the Medicare
grouping is a single "intracranial hemorrhage OR cerebral infarction"
family, so a stroke-only figure is not derivable from it. Those gaps are
recorded rather than filled. The others recorded here until 2026-10-15
-- febrile neutropenia, SJS/TEN, a stroke's first year, kidney rejection,
a genetic counseling visit -- were then found as US figures.
"""
from __future__ import annotations
# Restructure Phase 5: `econ.cost_utility_registry` (the old name) is an alias of this module; registering it before anything else
# runs keeps an import of the old name that happens while this module loads (an import cycle) working as before.
import sys as _sys  # noqa: E402
if __name__ != "__main__":   # run as a script, it stays a separate copy, as before
    _sys.modules["econ.cost_utility_registry"] = _sys.modules[__name__]
    setattr(_sys.modules["econ"], "cost_utility_registry", _sys.modules[__name__])

from dataclasses import dataclass
from enum import Enum


class MonetaryKind(str, Enum):
    """What a dollar figure actually is. These differ by about 12x."""

    SUBMITTED_CHARGE = "SUBMITTED_CHARGE"
    ALLOWED_AMOUNT = "ALLOWED_AMOUNT"
    PROGRAM_PAYMENT = "PROGRAM_PAYMENT"
    ESTIMATED_COST = "ESTIMATED_COST"

    @property
    def is_a_cost(self) -> bool:
        return self is not MonetaryKind.SUBMITTED_CHARGE


class PlaceOfService(str, Enum):
    FACILITY = "facility"
    OFFICE = "non_facility_office"


class CostWindow(str, Enum):
    INDEX_ADMISSION = "index_admission"
    FIRST_YEAR = "first_year"
    SUBSEQUENT_ANNUAL = "subsequent_annual"
    LIFETIME = "lifetime"


@dataclass(frozen=True)
class CostItem:
    label: str
    value: float
    kind: MonetaryKind
    window: CostWindow
    price_year: int
    population: str
    source: str
    code: str | None = None
    place_of_service: PlaceOfService | None = None
    n: int | None = None
    ci: tuple[float, float] | None = None
    caveat: str = ""
    transfer: object | None = None
    """An `econ.currency.Converted` when the figure was converted from another currency (or moved from another price
    year): the original amount, currency, year, method, rates and their sources. `value` and `price_year` are then the
    converted ones. A transfer keeps its source's setting -- currency and year are all conversion fixes."""

    @property
    def is_transfer(self) -> bool:
        return bool(self.transfer is not None and getattr(self.transfer, "is_transfer", False))


def transferred(label: str, amount: float, currency: str, price_year: int, kind: "MonetaryKind",
                window: "CostWindow", population: str, source: str, *, country: str | None = None,
                caveat: str = "", **kw) -> CostItem:
    """A cost converted by econ/currency.py (the project's rule, 2026-10-15: everything has a cost), recorded with its
    transfer so the conversion can be checked and its PPP sensitivity read."""
    from econ.parameters.currency import TARGET_YEAR, to_usd
    c = to_usd(amount, currency, price_year, country=country)
    return CostItem(label, c.value, kind, window, TARGET_YEAR, population, source,
                    caveat=(caveat + " " if caveat else "") + c.label, transfer=c, **kw)


_CMS_INPT = ("CMS Medicare Inpatient Hospitals by Geography and Service, "
             "national, data year 2024, Avg_Tot_Pymt_Amt (the TOTAL payment per "
             "discharge, Medicare plus beneficiary cost-sharing). US Government "
             "Works. Every inpatient DRG item below uses this one field; before "
             "2026-10-15 four older items used Avg_Mdcr_Pymt_Amt, Medicare's own "
             "share, 16-32% lower (review F2).")
_CMS_PHYS = ("CMS Medicare Physician and Other Practitioners by Geography "
             "and Service, national, data year 2024. US Government Works.")

COSTS: dict[str, CostItem] = {
    "mi_index_with_mcc": CostItem(
        "acute myocardial infarction, discharged alive with MCC",
        14_781.56, MonetaryKind.PROGRAM_PAYMENT,      # was 12,392.75, the Medicare-only share
        CostWindow.INDEX_ADMISSION, 2024,
        "Medicare fee-for-service Part A", _CMS_INPT, code="DRG 280",
        n=87_661,
        caveat="Submitted charge for the same admission is $75,821.17. "
               "Using that would overstate sixfold."),
    "mi_index_with_cc": CostItem(
        "acute myocardial infarction with CC", 8_868.56,      # was 6,718.38, the Medicare-only share
        MonetaryKind.PROGRAM_PAYMENT, CostWindow.INDEX_ADMISSION, 2024,
        "Medicare fee-for-service Part A", _CMS_INPT, code="DRG 281",
        n=36_210),
    "mi_first_year": CostItem(
        "myocardial infarction, 365 days following", 26_728.0,
        MonetaryKind.ESTIMATED_COST, CostWindow.FIRST_YEAR, 2016,
        "Medicare beneficiaries aged 66 and over, statin initiators",
        "Colantonio et al., Cardiovasc Drugs Ther 2018. PMID 30446883",
        n=55_567, ci=(26_482.0, 26_974.0),
        caveat="A DIFFERENT PRICE YEAR from the index figures, 2016 "
               "against 2024. They may not be added without deflating."),
    "mi_subsequent_annual": CostItem(
        "myocardial infarction, each year after the first", 29_053.0,
        MonetaryKind.ESTIMATED_COST, CostWindow.SUBSEQUENT_ANNUAL, 2016,
        "Medicare beneficiaries aged 66 and over",
        "Colantonio et al., Cardiovasc Drugs Ther 2018. PMID 30446883",
        ci=(28_605.0, 29_500.0),
        caveat="A FOURTH window, neither first-year nor lifetime, and "
               "HIGHER than the first year."),
    "stroke_or_ich_index_with_mcc": CostItem(
        "intracranial hemorrhage OR cerebral infarction with MCC",
        18_832.20, MonetaryKind.PROGRAM_PAYMENT,      # was 15,637.88, the Medicare-only share
        CostWindow.INDEX_ADMISSION, 2024,
        "Medicare fee-for-service Part A", _CMS_INPT, code="DRG 064",
        n=67_329,
        caveat="ONE GROUPING COVERS BOTH hemorrhage and infarction, so "
               "a stroke-only or bleed-only figure is NOT derivable and "
               "this must not be entered twice as two parameters."),
    "gi_bleed_index_with_mcc": CostItem(
        "gastrointestinal hemorrhage with MCC", 16_677.34,      # was 14,272.86, the Medicare-only share
        MonetaryKind.PROGRAM_PAYMENT, CostWindow.INDEX_ADMISSION, 2024,
        "Medicare fee-for-service Part A", _CMS_INPT, code="DRG 377",
        n=55_344),
    "screening_mammography_facility": CostItem(
        "screening mammography", 34.89, MonetaryKind.PROGRAM_PAYMENT,
        CostWindow.INDEX_ADMISSION, 2024, "Medicare national", _CMS_PHYS,
        code="CPT 77067", place_of_service=PlaceOfService.FACILITY,
        n=2_871_795,
        caveat="The SAME code pays $92.58 in an office, 2.65x more."),
    "screening_mammography_office": CostItem(
        "screening mammography", 92.58, MonetaryKind.PROGRAM_PAYMENT,
        CostWindow.INDEX_ADMISSION, 2024, "Medicare national", _CMS_PHYS,
        code="CPT 77067", place_of_service=PlaceOfService.OFFICE,
        n=2_821_427),
    "breast_mri_office": CostItem(
        "MRI both breasts", 203.46, MonetaryKind.PROGRAM_PAYMENT,
        CostWindow.INDEX_ADMISSION, 2024, "Medicare national", _CMS_PHYS,
        code="CPT 77049", place_of_service=PlaceOfService.OFFICE,
        n=63_332),
    "breast_biopsy_us_office": CostItem(
        "breast biopsy with device placement, ultrasound guided", 325.27,
        MonetaryKind.PROGRAM_PAYMENT, CostWindow.INDEX_ADMISSION, 2024,
        "Medicare national", _CMS_PHYS, code="CPT 19083",
        place_of_service=PlaceOfService.OFFICE, n=43_371),
    "lipid_panel": CostItem(
        "lipid panel", 13.09, MonetaryKind.PROGRAM_PAYMENT,
        CostWindow.INDEX_ADMISSION, 2024, "Medicare national", _CMS_PHYS,
        code="CPT 80061", place_of_service=PlaceOfService.OFFICE,
        n=11_490_074),
    "office_visit_established": CostItem(
        "established patient office visit, moderate complexity", 83.75,
        MonetaryKind.PROGRAM_PAYMENT, CostWindow.INDEX_ADMISSION, 2024,
        "Medicare national", _CMS_PHYS, code="CPT 99214",
        place_of_service=PlaceOfService.OFFICE, n=21_005_950),
    "pgx_panel": CostItem(
        "pharmacogenomic panel, at least 6 genes", 898.42,
        MonetaryKind.PROGRAM_PAYMENT, CostWindow.INDEX_ADMISSION, 2024,
        "Medicare national", _CMS_PHYS, code="CPT 81418",
        place_of_service=PlaceOfService.OFFICE, n=12_331,
        caveat="THREE TO SIX TIMES the $150-$300 test costs the PGx "
               "tables assume. Those are not Medicare-observed prices."),
}

#: Sought and found, 2026-10-15 (the project's rule: everything has a cost). Each was a recorded gap below; each is now a US
#: figure read from its source -- a Medicare payment found by mapping the event to its MS-DRG in the CMS Definitions Manual, or
#: a US cost study -- so none needed a currency conversion (econ/currency.py exists for the ones that do).
_HSU2016 = ("Hsu DY, Brieva J, Silverberg NB, Silverberg JI. J Invest Dermatol 2016;136(7):1387-97. PMID 27039263. "
            "NIS 2009-2012, US adults.")
_JOHNSON2016 = ("Johnson BH, Bonafede MM, Watson C. Short- and longer-term health-care resource utilization and costs "
                "associated with acute ischemic stroke. ClinicoEcon Outcomes Res 2016. PMID 26966382 (open access).")
COSTS.update({
    "febrile_neutropenia_admission": CostItem(
        "febrile neutropenia (or drug-induced agranulocytosis) admission with CC", 13_282.31,
        MonetaryKind.PROGRAM_PAYMENT, CostWindow.INDEX_ADMISSION, 2024, "Medicare fee-for-service Part A", _CMS_INPT,
        code="DRG 809", n=9_404,
        caveat="Principal D70.1 (or D70.2) groups to MDC 16 DRGs 808-810 in the MS-DRG manual versions covering 2024 "
               "discharges; colorectal cancer or IBD supplies the CC. With an MCC (pneumonia) it is DRG 808, $23,219.15. It "
               "groups to sepsis (DRG 871/872) only when sepsis is present on admission and coded first -- the gap note "
               "here said it always did, which the manual contradicts. Facility payment only; Tai 2017 (PMID 28437150) "
               "costs colorectal-cancer neutropenia stays at $14,278-15,431 (2012 cost), the same order."),
    "sjs_ten_admission_adults": CostItem(
        "Stevens-Johnson syndrome / toxic epidermal necrolysis admission, adults", 33_638.30,
        MonetaryKind.ESTIMATED_COST, CostWindow.INDEX_ADMISSION, 2014, "US adults, Nationwide Inpatient Sample",
        _HSU2016,
        caveat="A 2014 COST, not a 2024 payment: the phenotype means (SJS $21,437, SJS/TEN overlap $58,954, TEN $53,695) "
               "weighted by how often each was the principal diagnosis. 57.7% of the stays carried SJS/TEN as a "
               "secondary diagnosis. The DRG route is too low for 10-16 day stays: DRGs 595/596 lump SJS/TEN with "
               "melanoma, pemphigus and psoriasis ($11,180.79 / $22,960.49). A US allopurinol analysis used $45,661 "
               "(2016; Jutkowitz 2017, PMID 27916277)."),
    "ischemic_stroke_index_admission": CostItem(
        "intracranial hemorrhage or cerebral infarction with CC (an ischemic stroke without thrombolysis)", 9_913.60,
        MonetaryKind.PROGRAM_PAYMENT, CostWindow.INDEX_ADMISSION, 2024, "Medicare fee-for-service Part A", _CMS_INPT,
        code="DRG 065", n=72_656,
        caveat="The grouping still combines hemorrhage and infarction (the `ischemic_stroke_index_alone` gap stands). "
               "Assumes hemiplegia as the CC and no thrombolysis or thrombectomy, which group to DRGs 061-063 and 023/024 "
               "at $14,704-56,108."),
    "ischemic_stroke_first_year": CostItem(
        "acute ischemic stroke, the 365 days from the index admission (including it)", 20_041.0,
        MonetaryKind.ESTIMATED_COST, CostWindow.FIRST_YEAR, 2013,
        "MarketScan Medicare Supplemental, 12-month survivors, mean age 78.6", _JOHNSON2016,
        caveat="INCLUDES the index stay: net of it, $6,713.73. Paired with the 2024 DRG 065 payment it mixes years and "
               "payers (2024 Medicare against 2013 commercial-supplemental claims). CROSS-CHECK (2026-11-30): Kellogg 2026's eTable 1 "
               "prints this same figure (Johnson 2016) as $27,647 in 2025 dollars by the BLS inflation calculator (CPI-U all items); "
               "the registry's CPI-U medical-care restatement gives $27,934 in 2026 dollars, the same figure within the index difference."),
    "kidney_rejection_admission": CostItem(
        "kidney transplant rejection admission with CC", 10_420.45, MonetaryKind.PROGRAM_PAYMENT,
        CostWindow.INDEX_ADMISSION, 2024, "Medicare fee-for-service Part A", _CMS_INPT, code="DRG 699", n=37_891,
        caveat="Principal T86.11 groups to DRGs 698-700 (biopsy and plasmapheresis do not change the DRG); with an MCC "
               "DRG 698, $15,440.86. Facility payment only. Hurwitz 2021's $27,200 'hospitalization' row is graft loss, "
               "not rejection."),
    "genetic_counselling_visit": CostItem(
        "genetic counseling session, billed as a new-patient office visit", 213.67, MonetaryKind.ALLOWED_AMOUNT,
        CostWindow.INDEX_ADMISSION, 2024, "Medicare national", _CMS_PHYS, code="CPT 99205",
        place_of_service=PlaceOfService.OFFICE,
        caveat="A PROXY: Medicare pays no genetic-counseling code (96040 had no paid claims 2013-2024), and CMS says "
               "physicians bill counseling as office visits. A 76-minute pre-test session (Schwartz 2014, PMID "
               "24449235) places it at 99205; 99204, $160.28, is the sensitivity."),
    "statin_rhabdomyolysis_admission": CostItem(
        "statin-associated rhabdomyolysis admission without CC/MCC", 8_690.49, MonetaryKind.PROGRAM_PAYMENT,
        CostWindow.INDEX_ADMISSION, 2024, "Medicare fee-for-service Part A", _CMS_INPT, code="DRG 558",
        caveat="Acute kidney injury coded N17.9 leaves it at 558; acute tubular necrosis makes it 557, $14,149.43. Most "
               "statin muscle events are not admitted (see `statin_muscle_symptoms_outpatient`); no source gives the "
               "share, so no blend is registered."),
    "statin_muscle_symptoms_outpatient": CostItem(
        "statin-associated muscle symptoms managed as an outpatient, per event", 398.0, MonetaryKind.ESTIMATED_COST,
        CostWindow.INDEX_ADMISSION, 2016, "US model input",
        "Dong OM et al., Value Health 2020;23:61-73 (corrected 2026-10-15: the journal was recorded as Clin Pharmacol Ther), PMID 31952675, citing Jarmul 2018 (PMID 29650716)",
        caveat="OWNER-ATTESTED: Dong cites Jarmul 2018 for it, whose full text could not be opened, so the figure's own "
               "derivation is unverified."),
})

#: Read 2026-11-30 in the supplement of Kellogg et al. (project "include papers"), a US cost-effectiveness model of PCSK9 inhibitors after an
#: intracranial-atherosclerosis stroke: its eTable 1 types the stroke hospitalization it prices, from a US cost study, in 2025 dollars.
_KELLOGG2026 = ("Kellogg C et al., JAMA Netw Open 2026;9(5):e2610707, PMID 42084872, Supplement 1, eTable 1, citing Yousufuddin M et al., "
                "J Neurol Sci 2020;419:117181 (initial and 3-year cost after a first acute ischemic stroke or intracerebral hemorrhage)")
COSTS.update({
    "stroke_hospitalization_kellogg2026": CostItem(
        "hospitalization for an acute ischemic stroke, the figure a US model prices", 24_654.0, MonetaryKind.ESTIMATED_COST,
        CostWindow.INDEX_ADMISSION, 2025, "US model input (Kellogg 2026, eTable 1), from a US cost study", _KELLOGG2026,
        caveat="A MODEL'S INPUT, read in its supplement, not a payment: Kellogg adjusts Yousufuddin's cost to 2025 dollars with the BLS "
               "inflation calculator and varies it from $15,000 to $45,000 (its minimum and maximum plausible stroke cost, not a confidence "
               "interval). It counts the index stay only, as `ischemic_stroke_index_admission` does (a 2024 Medicare DRG 065 payment, "
               "$9,913.60), and is 2.5 times that payment: a cost study against a payer's rate. Its first-year figure, $27,647, is "
               "Johnson 2016's, already registered as `ischemic_stroke_first_year`."),
})

#: Sought and not found. Recorded so the absence is visible.
COST_GAPS = {
    "ischemic_stroke_index_alone": "not separable from intracranial "
                                    "hemorrhage in the Medicare grouping "
                                    "(DRGs 064-066 and 023/024 combine them; "
                                    "061-063 are ischemic but include TIA)",
    "any_lifetime_cost": "no source consulted reports one",
}


class UtilityKind(str, Enum):
    WEIGHT = "WEIGHT"
    """An index score for a health state. Directly usable."""
    REGRESSION_DECREMENT = "REGRESSION_DECREMENT"
    """A population-average marginal effect. NOT a state difference."""


@dataclass(frozen=True)
class UtilityItem:
    label: str
    value: float
    kind: UtilityKind
    instrument: str
    value_set: str
    population: str
    source: str
    n: int | None = None
    estimator: str | None = None
    caveat: str = ""


#: Minimum possible EQ-5D index change under US weights. Any "decrement"
#: below this cannot be a difference between two reportable states.
EQ5D_US_MINIMUM_INDEX_CHANGE = 0.140

_SULLIVAN = ("Sullivan PW, Ghushchyan V, Med Decis Making 2006. "
             "PMID 16855129. MEPS 2000-2002, 38,678 US adults.")
_FRYBACK = ("Fryback DG et al., Med Care 2007;45(12):1162-70. "
            "PMID 18007166. 3,844 US adults aged 35-89, 2005-2006.")

UTILITIES: dict[str, UtilityItem] = {
    "post_mi_weight": UtilityItem(
        "acute myocardial infarction within the year", 0.704,
        UtilityKind.WEIGHT, "EQ-5D-3L", "US TTO", "US adults", _SULLIVAN,
        n=244,
        caveat="A WITHIN-YEAR state, not a stable post-MI state: it "
               "mixes acute and recovered respondents."),
    "post_mi_decrement": UtilityItem(
        "myocardial infarction marginal disutility", -0.0409,
        UtilityKind.REGRESSION_DECREMENT, "EQ-5D-3L", "US TTO",
        "US adults", _SULLIVAN, n=244, estimator="CLAD",
        caveat="SMALLER THAN THE INSTRUMENT'S MINIMUM STEP of 0.140. A "
               "population-average coefficient, not a state difference. "
               "Never sum it with the weight above."),
    "post_stroke_weight": UtilityItem(
        "cerebrovascular accident within the year", 0.650,
        UtilityKind.WEIGHT, "EQ-5D-3L", "US TTO", "US adults", _SULLIVAN,
        n=340,
        caveat="Within-year and unstratified by severity; the survey "
               "carries no severity information."),
    "post_stroke_decrement": UtilityItem(
        "cerebrovascular accident marginal disutility", -0.0524,
        UtilityKind.REGRESSION_DECREMENT, "EQ-5D-3L", "US TTO",
        "US adults", _SULLIVAN, n=340, estimator="CLAD"),
    "breast_cancer_weight": UtilityItem(
        "malignant neoplasm of female breast", 0.803, UtilityKind.WEIGHT,
        "EQ-5D-3L", "US TTO", "US women", _SULLIVAN, n=201,
        caveat="ALL breast cancer, not early stage. The survey does not "
               "stage."),
    "us_norm_35_44": UtilityItem(
        "US population norm, ages 35-44", 0.89, UtilityKind.WEIGHT,
        "EQ-5D-3L", "US", "US adults", _FRYBACK),
    "us_norm_55_64": UtilityItem(
        "US population norm, ages 55-64", 0.85, UtilityKind.WEIGHT,
        "EQ-5D-3L", "US", "US adults", _FRYBACK),
    "us_norm_65_74": UtilityItem(
        "US population norm, ages 65-74", 0.86, UtilityKind.WEIGHT,
        "EQ-5D-3L", "US", "US adults", _FRYBACK,
        caveat="NON-MONOTONIC: significantly HIGHER than the 55-64 band. "
               "A model interpolating a monotone age decline misfits."),
    "us_norm_75_89": UtilityItem(
        "US population norm, ages 75-89", 0.84, UtilityKind.WEIGHT,
        "EQ-5D-3L", "US", "US adults", _FRYBACK),
    "kidney_graft_functioning": UtilityItem(
        "functioning kidney graft, eGFR at or above 60", 0.83,
        UtilityKind.WEIGHT, "EQ-5D-3L", "US Shaw D1",
        "233 US kidney transplant recipients aged 18-74",
        "Neri L et al., Health Qual Life Outcomes 2012. PMID 23173709",
        n=233,
        caveat="SAME TARIFF as the condition decrements here, so it is "
               "internally coherent with them. It also resolves a "
               "secular-drift problem: the pooled 1980-2010 "
               "meta-analytic figure averages across a rise from 0.66 "
               "to 0.85. The paper's UK arm reads 0.64 at the same "
               "clinical stage, and that 0.19 gap is a tariff "
               "difference rather than a health difference -- direct "
               "evidence that a non-US value set is not a US utility."),
    "post_mastectomy": UtilityItem(
        "unilateral mastectomy", 0.87, UtilityKind.WEIGHT,
        "time trade-off", "US direct elicitation",
        "140 US general-population respondents and medical students",
        "Sinno H et al. 2014. PMID 24535675", n=140,
        caveat="US-ELICITED BUT NOT EQ-5D, so it is not on the same "
               "scale as the condition weights here. Note the gap "
               "between its visual-analogue value of 0.75 and its "
               "choice-based values near 0.87 -- the usual artifact, "
               "which is why the analogue figure must not be used as a "
               "utility."),
    "risk_reducing_mastectomy_mapped": UtilityItem(
        "risk-reducing mastectomy, beyond two years", 0.92,
        UtilityKind.WEIGHT, "SF-36 MAPPED to EQ-5D", "mapping algorithm",
        "209 patients across four studies",
        "Oxley S et al. 2024. PMID 38611036", n=209,
        caveat="MAPPED, NOT ELICITED. The authors state plainly that no "
               "directly elicited value exists after this procedure. A "
               "mapped value is not an elicited one and is not a US "
               "value-set utility; recorded so the substitution is "
               "visible rather than inherited."),
    "metastatic_breast_cancer_non_us": UtilityItem(
        "metastatic breast cancer, stable on treatment", 0.72,
        UtilityKind.WEIGHT, "standard gamble", "UK general public",
        "100 members of the UK general public",
        "Lloyd A et al. 2006. PMID 16967055", n=100,
        caveat="NOT A US UTILITY and not EQ-5D. Recorded because it is "
               "the canonical figure and someone will reach for it; "
               "using it in a US EQ-5D model substitutes both the "
               "instrument and the value set."),
}

#: THE YOUNG-ADULT NORMS WERE ALREADY IN HAND AND WERE MISSED.
#: A first pass recorded "no US norm below 35" because the source used
#: for norms begins at 35. But the SAME paper that supplies the post-MI
#: and post-stroke figures also prints age-stratified norms from 18, on
#: the SAME US tariff -- so the coherent set was available the whole
#: time. A second source was chased for it on a premise that turned out
#: to be wrong: the paper reputed to give EQ-5D by decade reports
#: SF-12, SF-6D and a quality-of-wellbeing score, no EQ-5D at all, and
#: its youngest band is 20-29 rather than 18-34.
#:
#: MEAN, NOT MEDIAN, for the young bands. The median is 1.000 for both
#: 18-29 and 30-39 -- the ceiling effect the source itself warns about.
#: A norm of 1.000 leaves no headroom for any decrement to act on.
US_NORMS_SAME_TARIFF: dict[str, dict] = {
    "18-29": {"mean": 0.922, "median": 1.000, "n": 7990, "se": 0.0019},
    "30-39": {"mean": 0.901, "median": 1.000, "n": 7867, "se": 0.0021},
    "40-49": {"mean": 0.871, "median": 0.844, "n": 8052, "se": 0.0024},
    "50-59": {"mean": 0.842, "median": 0.827, "n": 6242, "se": 0.0028},
    "60-69": {"mean": 0.823, "median": 0.827, "n": 3980, "se": 0.0034},
}
US_NORMS_SOURCE = _SULLIVAN + " Table 1, US community preferences (D1)."


def norm_for_age(age: float) -> float | None:
    """Population norm on the SAME tariff as the condition decrements.

    Using a norm from one value set with decrements from another is a
    silent mismatch, so this deliberately reads the coherent table.
    """
    for band, row in US_NORMS_SAME_TARIFF.items():
        lo, hi = (int(x) for x in band.split("-"))
        if lo <= age <= hi:
            return row["mean"]
    return None


UTILITY_GAPS = {
    "metastatic_breast_cancer": "not verified from a primary source",
    "post_mastectomy": "not found",
    "major_bleed": "not found; anemia is not a substitute",
    "sjs_ten_survivor": "not found after two passes; the survivor "
                        "literature reports proportions affected, never "
                        "a preference-based value",
    "intracranial_hemorrhage_utility": "not found; the available bleed "
                                        "decrements are explicitly "
                                        "EXTRACRANIAL and must not be "
                                        "borrowed for it",
    "post_stroke_by_severity": "no US value set found",
    "us_value_set_breast_stage_weights": "every stage-specific weight "
                                         "found uses a non-US value set",
}


# ── Mortality: the transitions a survival arm needs ───────────────────
#
# A survival arm was reporting life-years from unregistered constants.
# These are the authoritative US transitions, and the unit is the part
# most often got wrong: a complete period life table's second column is
# already an ANNUAL PROBABILITY of dying between exact ages, so it drops
# into a yearly transition with NO rate-to-probability conversion. Doing
# that conversion anyway is a common and silent error.

MORTALITY_SOURCE = (
    "Arias E, Xu JQ, Kochanek K. United States life tables, 2023. "
    "National Vital Statistics Reports 2025;74(6):1-63.")
MORTALITY_TABLES = {
    "total": "Table 1", "male": "Table 2", "female": "Table 3"}
MORTALITY_UNIT = "annual probability of death between exact ages x and x+1"
MORTALITY_NEEDS_RATE_CONVERSION = False
MORTALITY_LICENCE = "US Government work, public domain"
MORTALITY_CAVEATS = (
    "A PERIOD table, not a cohort table. Using it over a lifetime "
    "horizon assumes the mortality of a single year holds forever, "
    "which is a modeling convention rather than a measurement and "
    "biases modeled life-years downward against a cohort projection.",
    "The data year sits inside a recovery window in which life "
    "expectancy at birth rose 0.9 years in twelve months, so a "
    "single-year table from this era is a volatile base and warrants "
    "comparison against a pre-disruption year.",
    "Distributed as a document rather than a stable machine-readable "
    "feed, so the transitions must be extracted and pinned rather than "
    "queried at runtime.",
)

#: Background, excess and post-event mortality are three different
#: quantities and are routinely conflated. Only the first is registered.
MORTALITY_REGISTERED = {"background_all_cause": True,
                        "disease_specific_excess": False,
                        "post_event": False}


def mortality_is_registered(kind: str) -> bool:
    return bool(MORTALITY_REGISTERED.get(kind))


def decrement_is_below_instrument_resolution(u: UtilityItem) -> bool:
    """True when a 'decrement' is smaller than the instrument can move."""
    return (u.kind is UtilityKind.REGRESSION_DECREMENT
            and abs(u.value) < EQ5D_US_MINIMUM_INDEX_CHANGE)


def price_years_conflict() -> bool:
    """True when costs span price years and cannot simply be summed."""
    return len({c.price_year for c in COSTS.values()}) > 1


def audit() -> dict:
    return {
        "cost_items": len(COSTS),
        "cost_gaps": len(COST_GAPS),
        "utility_items": len(UTILITIES),
        "utility_gaps": len(UTILITY_GAPS),
        "charges_stored_as_costs": sum(
            1 for c in COSTS.values() if not c.kind.is_a_cost),
        "lifetime_costs": sum(1 for c in COSTS.values()
                              if c.window is CostWindow.LIFETIME),
        "decrements_below_instrument_resolution": sum(
            decrement_is_below_instrument_resolution(u)
            for u in UTILITIES.values()),
        "price_years": sorted({c.price_year for c in COSTS.values()}),
        "price_years_conflict": price_years_conflict(),
        "transferred_costs": sorted(k for k, c in COSTS.items() if c.is_transfer),
        "mortality_background_registered": mortality_is_registered(
            "background_all_cause"),
        "mortality_kinds_registered": sum(MORTALITY_REGISTERED.values()),
        "mortality_needs_rate_conversion": MORTALITY_NEEDS_RATE_CONVERSION,
    }
