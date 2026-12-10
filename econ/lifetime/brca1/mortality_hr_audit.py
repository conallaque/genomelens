# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The BRCA1 mortality hazard ratio, and why it is not an input.

THE HEADLINE: roughly HALF of this hazard reduction is caused by
something other than the surgery it is attributed to, and it answers a
different question from the one this model asks. Both facts are
established from the source's own tables, not inferred.

THE DECOMPOSITION, computed from Tables 1 and 3 of PMID 31302855,
BRCA1 only, crude unadjusted rates per 1000 person-years:

    all causes              1.504 vs 4.413      rate ratio 0.341
    breast cancer           0.150 vs 1.698       rate ratio 0.089
    NON-breast-cancer       1.354 vs 2.716       rate ratio 0.499
      ovarian cancer        0.752 vs 1.613       rate ratio 0.466
      other malignancy      0.602 vs 1.103       rate ratio 0.545

BILATERAL MASTECTOMY CANNOT HALVE OVARIAN-CANCER MORTALITY. It cannot
halve pancreatic-cancer mortality either. Of the all-cause rate
difference of 2.909 per 1000 person-years, 53% is attributable to
breast cancer and 47% -- 1.362 per 1000 -- is not. That 47% is
differential risk-reducing oophorectomy uptake (77% against 57%, at a
median four years younger), a birth-cohort difference (median 1970
against 1967), and the healthy-user selection the authors themselves
concede.

TIME-DEPENDENT EXPOSURE CODING DID NOT FIX THIS, and it is worth being
precise about what it did fix. Allocating each woman's person-time to
surveillance before her surgery and to the surgical arm afterwards
removes the immortal-time artifact: you cannot have a prophylactic
mastectomy while dead, so an ever-versus-never grouping would credit
the surgical arm with time that necessarily preceded surgery. That
specific bias is gone. Confounding by indication is untouched by it,
and so is time-varying confounding, which would need g-methods rather
than a time-dependent covariate.

AND THE CONTRAST IS THE WRONG ONE ANYWAY. Eligibility required both
breasts and ovaries in situ AT THE DATE OF THE DNA TEST RESULT;
observation began at that date; the authors state every woman had been
counseled and knew her result; and the comparator arm was annual MRI
from 25 plus annual mammography plus annual clinical examination, with
about 97% attendance. Uninformed usual care is population mammography
from 50. So this estimate lives entirely INSIDE the informed arm and
carries no information about the value of testing.

WHY THIS MATTERS IN MAGNITUDE. Through the mechanism mastectomy
actually has, a published lifetime model puts BRCA1 risk-reducing
mastectomy at age 30 at about 0.27 undiscounted life-years. A 60%
all-cause hazard reduction applied from age 30 over a lifetime
generates a large multiple of that. The error would be an order of
magnitude on the benefit term -- and invisible in probabilistic
analysis, because the confounding sits in the point estimate rather
than the variance.
"""
from __future__ import annotations

from dataclasses import dataclass
from enum import Enum


class CausalContrast(str, Enum):
    """What an estimate actually compares."""

    GENOMIC_INFORMATION_TIMING_EFFECT = "GENOMIC_INFORMATION_TIMING_EFFECT"
    SURGERY_VS_SURVEILLANCE_AMONG_KNOWN_CARRIERS = (
        "SURGERY_VS_SURVEILLANCE_AMONG_KNOWN_CARRIERS")
    MANAGEMENT_STRATEGY_EFFECT = "MANAGEMENT_STRATEGY_EFFECT"
    CANCER_TREATMENT_EFFECT = "CANCER_TREATMENT_EFFECT"
    OBSERVATIONAL_ASSOCIATION = "OBSERVATIONAL_ASSOCIATION"
    OTHER = "OTHER"

    @property
    def is_an_information_effect(self) -> bool:
        """Only one contrast answers the GenomeLens question."""
        return self is CausalContrast.GENOMIC_INFORMATION_TIMING_EFFECT


class AdmissibleUse(str, Enum):
    """What an estimate may be used FOR, having been classified."""

    #: May drive the modeled effect.
    QUANTITATIVE_INPUT = "QUANTITATIVE_INPUT"
    #: May be compared against, never fed in.
    DIRECTIONAL_PLAUSIBILITY_CHECK = "DIRECTIONAL_PLAUSIBILITY_CHECK"
    #: May not be used at all for this model's question.
    INADMISSIBLE = "INADMISSIBLE"


@dataclass(frozen=True)
class CauseStratum:
    """Deaths and rates for one cause, both arms."""

    cause: str
    deaths_surgical: int
    deaths_surveillance: int
    rate_surgical_per_1000_pyo: float
    rate_surveillance_per_1000_pyo: float

    @property
    def crude_rate_ratio(self) -> float:
        return (self.rate_surgical_per_1000_pyo
                / self.rate_surveillance_per_1000_pyo)

    @property
    def rate_difference(self) -> float:
        return (self.rate_surveillance_per_1000_pyo
                - self.rate_surgical_per_1000_pyo)


#: Person-years from Table 3, BRCA1.
PYO_SURGICAL = 6_647
PYO_SURVEILLANCE = 11_782

STRATA: tuple[CauseStratum, ...] = (
    CauseStratum("all_causes", 10, 52, 1.504, 4.413),
    CauseStratum("breast_cancer", 1, 20, 0.150, 1.698),
    CauseStratum("ovarian_cancer", 5, 19, 0.752, 1.613),
    CauseStratum("other_malignancy", 4, 13, 0.602, 1.103),
)


def stratum(cause: str) -> CauseStratum:
    for s in STRATA:
        if s.cause == cause:
            return s
    raise KeyError(cause)


def non_breast_cancer_share_of_gap() -> float:
    """Fraction of the all-cause gap that mastectomy cannot explain."""
    total = stratum("all_causes").rate_difference
    breast = stratum("breast_cancer").rate_difference
    return (total - breast) / total


@dataclass(frozen=True)
class HazardRatioAudit:
    """One published estimate, classified before anyone can use it."""

    estimate_id: str
    pmid: str
    endpoint: str
    hazard_ratio: float
    ci_low: float
    ci_high: float
    #: Where the interval differs between locations in the paper, the
    #: alternative is recorded rather than silently resolved.
    ci_high_alternative: float | None
    ci_discrepancy_note: str
    deaths_surgical: int
    deaths_surveillance: int
    contrast: CausalContrast
    admissible_use: AdmissibleUse
    reasoning: str

    @property
    def may_drive_the_model(self) -> bool:
        return self.admissible_use is AdmissibleUse.QUANTITATIVE_INPUT

    @property
    def interval_spans_a_factor_of(self) -> float:
        return self.ci_high / self.ci_low


AUDITS: dict[str, HazardRatioAudit] = {
    "brrm_all_cause_brca1": HazardRatioAudit(
        estimate_id="brrm_all_cause_brca1",
        pmid="31302855",
        endpoint="all-cause mortality",
        hazard_ratio=0.40, ci_low=0.20, ci_high=0.80,
        ci_high_alternative=0.90,
        ci_discrepancy_note=(
            "The Results text and Table 3 both state 0.20-0.80; the "
            "ABSTRACT states 0.20-0.90. No erratum is indexed. The two "
            "imply different standard errors on the log scale -- about "
            "0.354 against 0.384, roughly 8% wider -- so the choice "
            "would change any credible interval built from it. Recorded "
            "rather than resolved, and moot here because the estimate is "
            "inadmissible as an input on other grounds."),
        deaths_surgical=10, deaths_surveillance=52,
        contrast=CausalContrast.SURGERY_VS_SURVEILLANCE_AMONG_KNOWN_CARRIERS,
        admissible_use=AdmissibleUse.INADMISSIBLE,
        reasoning=(
            "Two independent disqualifications. FIRST, roughly half the "
            "hazard reduction is in causes the intervention cannot "
            "touch: non-breast-cancer mortality falls by half (rate "
            "ratio 0.499 on 9 deaths against 32), including ovarian "
            "mortality at 0.466 and other-malignancy mortality at "
            "0.545. Mastectomy does not do that; differential "
            "oophorectomy uptake, birth cohort and healthy-user "
            "selection do. SECOND, the contrast is nested inside the "
            "informed arm -- eligibility required an existing DNA "
            "result, observation began at that result, both arms were "
            "counseled and aware, and the comparator was annual MRI "
            "surveillance from age 25 rather than usual care."),),
    "brrm_breast_specific_brca1": HazardRatioAudit(
        estimate_id="brrm_breast_specific_brca1",
        pmid="31302855",
        endpoint="breast-cancer-specific mortality",
        hazard_ratio=0.06, ci_low=0.01, ci_high=0.46,
        ci_high_alternative=None,
        ci_discrepancy_note=(
            "Consistent across abstract, Results and Table 3."),
        deaths_surgical=1, deaths_surveillance=20,
        contrast=CausalContrast.SURGERY_VS_SURVEILLANCE_AMONG_KNOWN_CARRIERS,
        admissible_use=AdmissibleUse.DIRECTIONAL_PLAUSIBILITY_CHECK,
        reasoning=(
            "The only endpoint here with a plausible causal reading as "
            "a mastectomy effect -- and it rests on ONE death in the "
            "surgical arm. An interval spanning a factor of 46 is not a "
            "parameter, it is a near-absence of information, and a "
            "lognormal fitted to those endpoints would place mass at "
            "implausibly extreme protection. Usable only as a "
            "directional check that modeled breast-cancer mortality "
            "falls steeply under mastectomy; never as a quantitative "
            "input, and never applied to all-cause survival."),),
}


def audit() -> dict:
    return {
        "estimates": len(AUDITS),
        "admissible_as_input": [k for k, a in AUDITS.items()
                                if a.may_drive_the_model],
        "contrasts": {k: a.contrast.value for k, a in AUDITS.items()},
        "non_breast_share_of_all_cause_gap": round(
            non_breast_cancer_share_of_gap(), 4),
        "person_years": {"surgical": PYO_SURGICAL,
                         "surveillance": PYO_SURVEILLANCE},
    }
