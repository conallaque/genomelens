# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Reconstruct lifetime drug exposure from annual evidence, with bounds.

NO LIFETIME EXPOSURE PROBABILITY IS PUBLISHED for any drug in this
engine. The sanctioned response is to reconstruct one transparently from
annual evidence rather than reuse a round default, and that is what this
does -- but it produces an INTERVAL, not a point, and the width is the
finding.

THE TRAP IS PREVALENCE AGAINST INITIATION. Annual USE prevalence counts
everyone taking the drug this year, including people who started years
ago. Annual INITIATION counts only new starters. Ever-exposure
accumulates initiations, so treating prevalence as if it were initiation
compounds continuing users year after year and overstates lifetime
exposure badly. Nothing published resolves the two for these drugs, so
the reconstruction brackets them instead of choosing:

    lower bound   the annual prevalence itself, because anyone prevalent
                  in a year has been exposed by that year
    upper bound   1 - (1 - p)^T, the absorbing accumulation that would
                  hold if every prevalent user were a new initiator

THE BRACKETS RUN ROUGHLY THIRTY-FOLD WIDE, which is the honest state of
this parameter and not a failure of the method. A thirty-fold interval
cannot validate a point estimate, and it is why no ex-ante expected
value is formed anywhere in this engine: weighting a conditional value
by a probability known only to within thirty-fold produces a number
whose precision is entirely fictional.

WHAT THIS DOES ESTABLISH. Every registered round default falls INSIDE
its reconstructed bracket. That does not validate the defaults -- an
interval that wide would contain almost any plausible value -- but it
does rule out the specific failure of a default sitting outside the
range its own evidence permits, which is worth knowing and was not
known before.
"""
from __future__ import annotations
# Restructure Phase 5: `econ.exposure_reconstruction` (the old name) is an alias of this module; registering it before anything else
# runs keeps an import of the old name that happens while this module loads (an import cycle) working as before.
import sys as _sys  # noqa: E402
if __name__ != "__main__":   # run as a script, it stays a separate copy, as before
    _sys.modules["econ.exposure_reconstruction"] = _sys.modules[__name__]
    setattr(_sys.modules["econ"], "exposure_reconstruction", _sys.modules[__name__])

from dataclasses import dataclass

#: Adult exposure window, ages roughly 25 to 65. A modeling choice, and
#: the upper bound scales with it, so it is stated rather than buried.
EXPOSURE_WINDOW_YEARS = 40


@dataclass(frozen=True)
class ReconstructedExposure:
    """A lifetime exposure probability, bracketed from annual evidence."""

    pathway: str
    annual_value: float
    annual_measure: str
    annual_source: str
    registered_default: float
    window_years: int = EXPOSURE_WINDOW_YEARS

    @property
    def lower(self) -> float:
        return self.annual_value

    @property
    def upper(self) -> float:
        return 1.0 - (1.0 - self.annual_value) ** self.window_years

    @property
    def width_fold(self) -> float:
        return self.upper / self.lower

    @property
    def default_within_bracket(self) -> bool:
        return self.lower <= self.registered_default <= self.upper

    @property
    def pins_a_point_estimate(self) -> bool:
        """Never at these widths. A bracket this wide contains almost
        any plausible value, so it constrains rather than determines."""
        return self.width_fold < 2.0


RECONSTRUCTED: dict[str, ReconstructedExposure] = {
    "clopidogrel": ReconstructedExposure(
        "clopidogrel", 0.01370, "annual use prevalence, US adults",
        "MEPS 2024 patient count over Census Vintage-2024 adults; a "
        "LOWER BOUND, since the national total fails a floor "
        "constructible from Medicare alone", 0.10),
    "warfarin_dosing": ReconstructedExposure(
        "warfarin_dosing", 0.00525, "annual use prevalence, US adults",
        "MEPS 2024 patient count; falling fast, with Part D "
        "beneficiaries down 37.9% across four years", 0.08),
    "simvastatin_myopathy_avoidance": ReconstructedExposure(
        "simvastatin_myopathy_avoidance", 0.02138,
        "annual use prevalence, US adults",
        "MEPS 2024 patient count; simvastatin is 11.2% of statin "
        "beneficiaries, so applying this to statin users generally "
        "would overstate roughly ninefold", 0.20),
    "codeine_antidepressant_metabolism": ReconstructedExposure(
        "codeine_antidepressant_metabolism", 0.132,
        "PAST-30-DAY use prevalence, US adults",
        "NHANES 2015-2018, any antidepressant. NOT annual: a 30-day "
        "figure understates annual exposure, so the bracket built on it "
        "is itself conservative at the lower end", 0.15),
    "tacrolimus_dosing": ReconstructedExposure(
        "tacrolimus_dosing", 0.00280, "annual use prevalence, US adults",
        "747,522 patients over Census Vintage-2024 adults, 2024. The "
        "lowest prevalence of any pathway here, which is consistent "
        "with an immunosuppressant whose eligible population is bounded "
        "by transplant incidence", 0.05),
}

#: A ZERO ON THIS SOURCE IS NOT A MEASURED ZERO. Three of these return
#: a displayed 0 alongside "no data available", which means the survey
#: could not estimate the drug rather than that nobody receives it.
#: Reading those as zero exposure would turn an unmeasured quantity into
#: a measured absence -- the same error, in a different register, as
#: reading a missing genotype as a reference call.
NOT_RECONSTRUCTED = {
    "abacavir": "displayed zero with no data available, and no source "
                "publishes abacavir's share of antiretroviral therapy; "
                "a verified NOT_FOUND rather than an unexamined gap",
    "thiopurines_azathioprine_6_mercaptopurine":
        "both component drugs return a displayed zero with no data "
        "available; the survey cannot estimate them",
    "irinotecan_dosing": "no entry retrieved; exposure is bounded by "
                         "colorectal cancer incidence, which was not "
                         "sourced",
}


@dataclass(frozen=True)
class ExposureCeiling:
    """A printed figure that LIMITS how often a drug is taken, where no exposure probability exists.

    It is not the exposure probability: taking the drug needs the indication first, and the share of people with the
    indication who take it is unsourced for these three. The figure is the indication's own printed frequency, shown as
    an estimate with its source, so that the row carries a calculated number instead of "not computed"."""

    pathway: str
    low: float
    high: float
    measure: str
    source: str
    year: str
    note: str

    @property
    def is_interval(self) -> bool:
        return self.low != self.high


EXPOSURE_CEILINGS: dict[str, ExposureCeiling] = {
    "abacavir": ExposureCeiling(
        "abacavir", 1 / 253, 1 / 68, "lifetime risk of receiving an HIV diagnosis (women, men)",
        "Hess KL et al., Annals of Epidemiology 2017;27(4):238-243, PMID 28325538, doi 10.1016/j.annepidem.2017.02.003 "
        "(CDC): 1 in 253 for females and 1 in 68 for males", "2010-2014 surveillance data",
        "Abacavir is prescribed only after an HIV diagnosis, so the chance of ever taking it cannot exceed this risk. "
        "The share of people with HIV who take abacavir is unsourced and has fallen as other backbones became standard, "
        "so the chance of ever taking it is lower, by an amount this row does not state."),
    "thiopurines_azathioprine_6_mercaptopurine": ExposureCeiling(
        "thiopurines_azathioprine_6_mercaptopurine", 0.0147, 0.0171,
        "adults with diagnosed inflammatory bowel disease (95% confidence interval; point estimate 1.6%)",
        "CDC/NCHS National Health Interview Survey 2023-2024: 1.6% (95% CI 1.47-1.71) of US adults, about 4.1 million",
        "2023-2024",
        "Inflammatory bowel disease is one of the indications for a thiopurine; autoimmune disease and acute "
        "lymphoblastic leukemia maintenance are not counted here, and the share of patients on a thiopurine today is "
        "unsourced (biologics have displaced much of it), so this is the indication's frequency and not a limit and not "
        "the chance of taking the drug."),
    "irinotecan_dosing": ExposureCeiling(
        "irinotecan_dosing", 0.039, 0.039, "lifetime risk of a colon or rectum cancer diagnosis, both sexes",
        "NCI SEER Cancer Stat Facts, colorectal cancer: 3.9% of men and women diagnosed with colon and rectum cancer at "
        "some point in their lifetime", "2018-2021 data",
        "Irinotecan is given for colorectal cancer, mostly advanced disease, so the chance of ever receiving it is a "
        "fraction of this lifetime risk; the fraction (stage at diagnosis, regimen choice) is unsourced here."),
}


def bracket(pathway: str) -> tuple[float, float] | None:
    r = RECONSTRUCTED.get(pathway)
    return None if r is None else (r.lower, r.upper)


def audit() -> dict:
    r = RECONSTRUCTED
    return {
        "pathways": len(r) + len(NOT_RECONSTRUCTED),
        "reconstructed": len(r),
        "not_reconstructed": len(NOT_RECONSTRUCTED),
        "window_years": EXPOSURE_WINDOW_YEARS,
        "all_defaults_within_bracket": all(
            v.default_within_bracket for v in r.values()),
        "any_bracket_pins_a_point": any(
            v.pins_a_point_estimate for v in r.values()),
        "widths_fold": {k: round(v.width_fold, 1) for k, v in r.items()},
        "ex_ante_formable": False,
        "why": ("a bracket spanning roughly thirtyfold cannot weight a "
                "conditional value into an expected one without "
                "inventing precision"),
    }
