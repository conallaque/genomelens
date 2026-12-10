# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""US unit costs shared across pathways, with one reference year.

SCOPE IS DELIBERATELY NARROW. Only resources the currently open
pathways need. A general cost encyclopedia would be a liability: every
unused row is a value someone can reach for without checking whether
its perspective, price year or unit fits their model.

THE REFERENCE YEAR IS 2025, AND THE CHOICE IS NOT ARBITRARY. It is the
most recent COMPLETE calendar year with a published annual average in
both candidate indices -- CPI-U Medical Care (580.102) and the
producer price index for general medical and surgical hospitals
(245.319). Calendar 2026 has eight months and no annual average.

AND THE INDEX MATTERS AS MUCH AS THE YEAR. Hospital COSTS are
deflated with a producer price index, not a consumer one: the CMS
National Health Expenditure deflator methodology assigns hospital care
to the hospital PPI and reserves CPI for consumer-facing categories
such as prescription drugs and dental. A CPI-based rebasing of a
hospital cost is a category error that looks like diligence.

ONE THING THE TWO CANDIDATES DO NOT DO IS AGREE ON THE YEAR. If the
CMS personal-health-care deflator is adopted instead, the reference
year must be 2024 -- the historical series ends there. Recorded so the
mismatch cannot be assumed away.

FEE SCHEDULES SIT FORWARD OF THE REFERENCE YEAR AND ARE NOT DEFLATED.
Clinical laboratory fee schedule amounts are administratively set for
a forward year; they are not market prices, and deflating them
backwards to 2025 would invent a history they never had. They carry
their own price year and are used as stated.
"""
from __future__ import annotations
# Restructure Phase 5: `econ.shared_cost_registry` (the old name) is an alias of this module; registering it before anything else
# runs keeps an import of the old name that happens while this module loads (an import cycle) working as before.
import sys as _sys  # noqa: E402
if __name__ != "__main__":   # run as a script, it stays a separate copy, as before
    _sys.modules["econ.shared_cost_registry"] = _sys.modules[__name__]
    setattr(_sys.modules["econ"], "shared_cost_registry", _sys.modules[__name__])

from dataclasses import dataclass
from enum import Enum

REFERENCE_YEAR = 2025
REFERENCE_YEAR_RATIONALE = (
    "Most recent complete calendar year with a published annual average "
    "in both CPI-U Medical Care (580.102) and the hospital producer price "
    "index (245.319). Calendar 2026 has only eight months of data.")
ALTERNATIVE_INDEX_NOTE = (
    "If the CMS personal-health-care/NHE deflator is adopted instead, the "
    "reference year must be 2024 -- that series ends at CY2024. The two "
    "do not align and the difference must not be assumed away.")


class PriceIndex(str, Enum):
    CPI_MEDICAL_CARE = "CPI_MEDICAL_CARE"
    CPI_MEDICAL_SERVICES = "CPI_MEDICAL_SERVICES"
    PPI_HOSPITALS = "PPI_HOSPITALS"

    @property
    def series_id(self) -> str:
        return {PriceIndex.CPI_MEDICAL_CARE: "CUUR0000SAM",
                PriceIndex.CPI_MEDICAL_SERVICES: "CUUR0000SAM2",
                PriceIndex.PPI_HOSPITALS: "PCU622110622110"}[self]

    @property
    def appropriate_for_hospital_costs(self) -> bool:
        """Only the producer index. See the module docstring."""
        return self is PriceIndex.PPI_HOSPITALS


#: Published annual averages, retrieved from the BLS API this session.
INDEX_VALUES: dict[PriceIndex, dict[int, float]] = {
    PriceIndex.CPI_MEDICAL_CARE: {
        2019: 498.413, 2020: 518.876, 2021: 525.276, 2022: 546.554,
        2023: 549.084, 2024: 563.841, 2025: 580.102},
    PriceIndex.CPI_MEDICAL_SERVICES: {
        2019: 536.142, 2020: 562.650, 2021: 573.096, 2022: 597.710,
        2023: 595.636, 2024: 612.418, 2025: 632.777},
    PriceIndex.PPI_HOSPITALS: {
        2019: 204.100, 2020: 210.500, 2021: 217.248, 2022: 223.430,
        2023: 229.767, 2024: 237.483, 2025: 245.319},
}


class Perspective(str, Enum):
    HOSPITAL_CCR_ADJUSTED = "HOSPITAL_CCR_ADJUSTED"
    PAYER = "PAYER"
    MEDICARE_ADMINISTERED_RATE = "MEDICARE_ADMINISTERED_RATE"
    MODELED = "MODELED"

    @property
    def may_pool_with(self) -> tuple[str, ...]:
        """Nothing pools with anything. Four incompatible families:
        hospital costs excluding physician fees, payer payments,
        administered rates, and modeled constructions."""
        return ()


class SourceType(str, Enum):
    PEER_REVIEWED = "PEER_REVIEWED"
    CMS_FEE_SCHEDULE = "CMS_FEE_SCHEDULE"
    HCUP_AHRQ = "HCUP_AHRQ"
    NADAC = "NADAC"
    OTHER_GREY = "OTHER_GREY"
    MODELED = "MODELED"


@dataclass(frozen=True)
class CostItem:
    cost_id: str
    clinical_event: str
    resource: str
    value: float
    price_year: int | None
    perspective: Perspective
    source: str
    source_type: SourceType
    unit: str
    recurring: bool
    uncertainty: str
    serves_pathways: tuple[str, ...]
    usable_base_case: bool
    reason_if_not: str = ""
    currency: str = "USD"

    def __post_init__(self) -> None:
        if self.usable_base_case and self.price_year is None:
            raise ValueError(
                f"{self.cost_id}: a base-case cost needs a price year. "
                f"Without one it cannot be rebased, compared, or carried "
                f"forward in time.")
        if not self.usable_base_case and not self.reason_if_not:
            raise ValueError(f"{self.cost_id}: state why it is not usable")

    @property
    def is_administered_rate(self) -> bool:
        return self.perspective is Perspective.MEDICARE_ADMINISTERED_RATE

    @property
    def may_be_deflated(self) -> bool:
        """An administered rate set for a forward year has no history to
        deflate to."""
        return not self.is_administered_rate


#: Only what the open pathways need. C-numbers match the retrieval
#: report so a reviewer can trace each row back to its source table.
COSTS: dict[str, CostItem] = {
    "C30": CostItem(
        cost_id="C30",
        clinical_event="CF carrier screening, partner",
        resource="CPT 81220, CFTR common variants",
        value=556.60, price_year=2026,
        perspective=Perspective.MEDICARE_ADMINISTERED_RATE,
        source="CMS Clinical Laboratory Fee Schedule CY2026 Q3V1",
        source_type=SourceType.CMS_FEE_SCHEDULE,
        unit="per person screened", recurring=False,
        uncertainty="none; administered rate",
        serves_pathways=("benefit:reproductive:cftr_partner_screening",),
        usable_base_case=True),
    "C31": CostItem(
        cost_id="C31",
        clinical_event="CF cascade, known familial variant",
        resource="CPT 81221, CFTR known familial variant",
        value=97.22, price_year=2026,
        perspective=Perspective.MEDICARE_ADMINISTERED_RATE,
        source="CMS Clinical Laboratory Fee Schedule CY2026 Q3V1",
        source_type=SourceType.CMS_FEE_SCHEDULE,
        unit="per test", recurring=False,
        uncertainty="none; administered rate",
        serves_pathways=("benefit:reproductive:cftr_partner_screening",),
        usable_base_case=True),
    "C32": CostItem(
        cost_id="C32",
        clinical_event="CF confirmatory, duplication/deletion",
        resource="CPT 81222, CFTR dup/del",
        value=435.07, price_year=2026,
        perspective=Perspective.MEDICARE_ADMINISTERED_RATE,
        source="CMS Clinical Laboratory Fee Schedule CY2026 Q3V1",
        source_type=SourceType.CMS_FEE_SCHEDULE,
        unit="per test", recurring=False,
        uncertainty="none; administered rate",
        serves_pathways=("benefit:reproductive:cftr_partner_screening",),
        usable_base_case=True),
    "C33": CostItem(
        cost_id="C33",
        clinical_event="CF confirmatory, full gene sequence",
        resource="CPT 81223, CFTR full gene sequence",
        value=499.00, price_year=2026,
        perspective=Perspective.MEDICARE_ADMINISTERED_RATE,
        source="CMS Clinical Laboratory Fee Schedule CY2026 Q3V1",
        source_type=SourceType.CMS_FEE_SCHEDULE,
        unit="per test", recurring=False,
        uncertainty="none; administered rate",
        serves_pathways=("benefit:reproductive:cftr_partner_screening",),
        usable_base_case=True),
}


#: Resources the open pathways need and that could NOT be priced.
#: Recorded as first-class entries, because an unpriced component that
#: is merely absent from a registry silently becomes zero.
UNPRICED: dict[str, str] = {
    "genetic_counselling_session": (
        "NO US PRICE EXISTS TO RETRIEVE. CPT 96040 (medical genetics and "
        "genetic counseling, 30 minutes) has no row in the CY2026 "
        "physician fee schedule and is absent from the clinical "
        "laboratory fee schedule, so no Medicare national payment amount "
        "exists. The preventive-counseling series 99401-99404 carries "
        "status N, non-covered, and status-N codes have no published "
        "payment amount -- computing one from relative value units would "
        "be fictitious. No commercial price was retrieved. This is a "
        "real absence, not a search failure, and it means a counseling "
        "component must be reported as UNPRICED rather than as zero."),
    "myelosuppression_admission": (
        "No national US per-admission estimate retrieved. Excluded by "
        "construction from the top-twenty-by-aggregate-cost brief."),
    "gi_bleed_admission": (
        "No usable US per-admission cost. The nearest retrieved figure "
        "is an INCREMENTAL severe-adverse-event cost inside a cancer "
        "treatment episode, which is a different quantity and must not "
        "be substituted."),
    "post_mi_annual_care": "No US per-patient-per-year figure retrieved.",
    "post_stroke_annual_care": "No US per-patient-per-year figure retrieved.",
}

#: Health states for which no usable UTILITY exists, kept beside the
#: cost gaps because a model needs both and an absent utility is just
#: as silently zero as an absent cost.
UNMEASURED_UTILITIES: dict[str, str] = {
    "major_bleeding_severity_graded": (
        "NO SEVERITY-GRADED MAJOR-BLEEDING UTILITY EXISTS in the "
        "retrieved literature. The nearest is a generic "
        "registry-recorded bleeding-event marginal effect of -0.031 "
        "(95% CI -0.059 to -0.003), which is not graded by severity and "
        "carries no episode duration. This independently confirms the "
        "warfarin refusal: even had the effect question passed, the "
        "utility needed to monetize it is unavailable."),
    "intracranial_hemorrhage_acute": "No acute-phase utility retrieved.",
    "hospitalisation_generic": (
        "No generic hospitalization disutility retrieved. The requested "
        "fallback anchor does not exist."),
    "drug_hypersensitivity_reaction": "No value retrieved.",
    "anticoagulation_monitoring_attendance": (
        "No INR or anticoagulation-clinic monitoring disutility "
        "retrieved. The nearest analogue is infusion-attendance burden "
        "in a different care process, rated by non-patients."),
    "post_cancer_survivorship_distinct": (
        "Only prevalent-diagnosed-condition values exist, which mix "
        "active disease with survivorship. Ovarian is not separable from "
        "other female genital malignancies."),
}


def rebase(value: float, from_year: int, to_year: int = REFERENCE_YEAR,
           index: PriceIndex = PriceIndex.PPI_HOSPITALS) -> dict:
    """Inflate a cost, returning the transformation not just the answer.

    Every field of the return is required downstream: an opaque
    "US-adjusted" number cannot be audited, and a reviewer must be able
    to see which index moved it and by how much.
    """
    vals = INDEX_VALUES[index]
    for y in (from_year, to_year):
        if y not in vals:
            raise ValueError(
                f"{index.series_id} has no published annual average for "
                f"{y}; available {min(vals)}-{max(vals)}")
    factor = vals[to_year] / vals[from_year]
    return {
        "original_value": value, "original_price_year": from_year,
        "target_value": round(value * factor, 2),
        "target_price_year": to_year,
        "inflation_source": index.series_id,
        "index_from": vals[from_year], "index_to": vals[to_year],
        "factor": round(factor, 6),
        "currency": "USD",
    }


def costs_for(pathway: str) -> list[CostItem]:
    return [c for c in COSTS.values() if pathway in c.serves_pathways]


def audit() -> dict:
    return {
        "reference_year": REFERENCE_YEAR,
        "reference_year_rationale": REFERENCE_YEAR_RATIONALE,
        "alternative_index_note": ALTERNATIVE_INDEX_NOTE,
        "hospital_cost_index": PriceIndex.PPI_HOSPITALS.series_id,
        "costs": len(COSTS),
        "base_case_usable": sum(1 for c in COSTS.values()
                                if c.usable_base_case),
        "unpriced_resources": sorted(UNPRICED),
        "pathways_served": sorted(
            {p for c in COSTS.values() for p in c.serves_pathways}),
    }
