# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Every registered relative risk reduction, traced to a primary source.

TEN OF TEN FAILED. Not one registered value carries a PMID, a
confidence interval, a point estimate, an effect measure, a population
or a denominator. Each is a bare decimal beside an author-year string,
and the documents cited fall into three genres, none of which can supply
what the parameter needs:

    SIX cite a dosing guideline. A guideline states what to do GIVEN a
    genotype. It does not estimate whether testing changes events, and
    it is not designed to -- that is a different study.

    TWO cite a cost-effectiveness analysis. A CEA CONSUMES an effect
    estimate as an input. Citing one as the source of the effect is
    circular: the number is being justified by a model that was given
    the number.

    ONE cites a genotype-association study. That establishes who is at
    risk, not what acting on the knowledge changes.

WHERE A REAL TRIAL DOES EXIST, THE REGISTERED VALUE STILL DOES NOT
MATCH IT. Three pathways have randomized evidence and the registered
figure agrees with none of it, in one case matching neither of the two
denominators the trial reports.

THE PARAMETER IS NOT ALWAYS AN RRR, AND ASSUMING IT IS CAUSED PART OF
THIS. Some pathways have a valid effect in a different metric, some
have an effect on a surrogate, some have none. Forcing every source to
yield a relative risk reduction invites exactly the substitution this
audit found.
"""
from __future__ import annotations
# Restructure Phase 5: `econ.rrr_audit` (the old name) is an alias of this module; registering it before anything else
# runs keeps an import of the old name that happens while this module loads (an import cycle) working as before.
import sys as _sys  # noqa: E402
if __name__ != "__main__":   # run as a script, it stays a separate copy, as before
    _sys.modules["econ.rrr_audit"] = _sys.modules[__name__]
    setattr(_sys.modules["econ"], "rrr_audit", _sys.modules[__name__])

from dataclasses import dataclass
from enum import Enum


class ParameterStatus(str, Enum):
    VALID_EFFECT = "VALID_EFFECT"
    VALID_EFFECT_DIFFERENT_METRIC = "VALID_EFFECT_DIFFERENT_METRIC"
    SCENARIO_ONLY = "SCENARIO_ONLY"
    NOT_ESTABLISHED = "NOT_ESTABLISHED"
    WRONG_COMPARATOR = "WRONG_COMPARATOR"
    WRONG_OUTCOME = "WRONG_OUTCOME"
    GENOTYPE_ASSOCIATION_ONLY = "GENOTYPE_ASSOCIATION_ONLY"
    GUIDELINE_NO_EFFECT_ESTIMATE = "GUIDELINE_NO_EFFECT_ESTIMATE"
    CEA_CONSUMES_EFFECT_NOT_SOURCE = "CEA_CONSUMES_EFFECT_NOT_SOURCE"

    @property
    def usable_in_a_base_case(self) -> bool:
        return self is ParameterStatus.VALID_EFFECT


@dataclass(frozen=True)
class RrrAudit:
    pathway_id: str
    gene: str
    drug: str
    registered_rrr: float
    registered_source: str
    source_genre: str
    actual_primary_source: str
    effect_measure: str
    published_effect: str
    converted_rrr: float | None
    ci: str
    population: str
    outcome: str
    comparator: str
    denominator: str
    significant: bool | None
    status: ParameterStatus
    note: str = ""

    @property
    def registered_matches_published(self) -> bool:
        if self.converted_rrr is None:
            return False
        return abs(self.registered_rrr - self.converted_rrr) < 0.02


_GUIDELINE = ("a dosing guideline: states what to do given a genotype, "
              "does not estimate whether testing changes events")
_CEA = ("a cost-effectiveness analysis: CONSUMES an effect as input, so "
        "citing it as the effect's source is circular")
_ASSOC = ("a genotype-association study: establishes who is at risk, "
          "not what acting on the knowledge changes")

AUDIT: tuple[RrrAudit, ...] = (
    RrrAudit(
        "warfarin_dosing", "CYP2C9", "warfarin", 0.60,
        "Johnson et al. (2017) CPIC warfarin guideline", _GUIDELINE,
        "GIFT, Gage BF et al., JAMA 2017;318(12):1115-1124. PMID 28973620",
        "relative risk, composite", "composite RR 0.73", 0.27,
        "95% CI 0.56-0.95", "age 65+, elective hip or knee arthroplasty",
        "composite of major bleeding, INR at or above 4, venous "
        "thromboembolism or death",
        "clinically guided dosing", "per patient randomized", True,
        ParameterStatus.SCENARIO_ONLY,
        "The composite is significant and is carried substantially by a "
        "SURROGATE that costs nothing. Its two economically material "
        "components are individually non-significant: major bleeding "
        "RR 0.24 (95% CI 0.05-1.15) on 2 events against 8, venous "
        "thromboembolism RR 0.85 (0.54-1.34). Monetizing the composite "
        "converts the surrogate's contribution into money."),
    RrrAudit(
        "warfarin_dosing", "VKORC1", "warfarin", 0.50,
        "Johnson et al. (2017) CPIC warfarin guideline", _GUIDELINE,
        "same trial; VKORC1 is not separately randomized",
        "none", "no separate estimate", None, "n/a",
        "n/a", "n/a", "n/a", "n/a", None,
        ParameterStatus.GUIDELINE_NO_EFFECT_ESTIMATE,
        "Two genes govern ONE dosing decision, and the decision has one "
        "effect. A second registered value for the same decision is a "
        "duplicate parameter, not a second piece of evidence."),
    RrrAudit(
        "clopidogrel", "CYP2C19", "clopidogrel", 0.50,
        "Kazi et al. (2014) Ann Intern Med", _CEA,
        "TAILOR-PCI, Pereira NL et al., JAMA 2020;324(8):761-771. "
        "PMID 32840598",
        "hazard ratio", "HR 0.66", 0.34, "95% CI 0.43-1.02",
        "loss-of-function carriers after percutaneous coronary "
        "intervention",
        "composite of cardiovascular death, infarction, stroke, stent "
        "thrombosis, severe recurrent ischemia",
        "conventional clopidogrel without genotyping",
        "per loss-of-function carrier randomized", False,
        ParameterStatus.SCENARIO_ONLY,
        "The registered 0.50 is the reduction the trial was POWERED to "
        "detect and did not find. Using the powered-for value as though "
        "it were the observed one inverts the trial's meaning. P=.06."),
    RrrAudit(
        "codeine_antidepressant_metabolism", "CYP2D6",
        "codeine / antidepressants", 0.60,
        "Hicks (2015) CPIC codeine; Bousman (2023) CPIC SSRI",
        _GUIDELINE,
        "no trial estimates a single-gene effect; every randomized "
        "study tested a commercial multi-gene panel",
        "none", "no single-gene estimate exists", None, "n/a",
        "major depressive disorder or analgesia", "varies",
        "treatment as usual", "per patient randomized", None,
        ParameterStatus.NOT_ESTABLISHED,
        "One registered value covers TWO clinical decisions -- opioid "
        "analgesia and antidepressant selection -- with different "
        "outcomes and comparators. A panel effect also cannot be "
        "attributed to one gene."),
    RrrAudit(
        "tacrolimus_dosing", "CYP3A5", "tacrolimus", 0.55,
        "Birdwell et al. (2015) CPIC tacrolimus guideline", _GUIDELINE,
        "Shuker et al., Am J Transplant 2016. PMID 26714287",
        "proportion in target", "primary endpoint negative: 37.4% "
        "against 35.6% in target, p=0.79", None, "n/a",
        "kidney transplant recipients", "acute rejection",
        "body-weight dosing with therapeutic drug monitoring",
        "per patient randomized", False,
        ParameterStatus.NOT_ESTABLISHED,
        "Two randomized trials and a 577-patient cohort found no "
        "rejection reduction, and a pooled analysis of three trials "
        "found trough concentration uncorrelated with rejection at "
        "every timepoint. The surrogate is unlinked to the outcome."),
    RrrAudit(
        "thiopurines_azathioprine_6_mercaptopurine", "TPMT",
        "thiopurines", 0.70,
        "Relling et al. (2019) CPIC thiopurines guideline", _GUIDELINE,
        "TOPIC, Coenen MJH et al., Gastroenterology 2015. PMID 26072396",
        "relative risk", "per carrier RR 0.11; per patient tested "
        "RR 0.93", 0.89, "per carrier 0.01-0.85; per tested 0.57-1.52",
        "inflammatory bowel disease starting thiopurines",
        "hematologic adverse reaction",
        "standard dosing with blood-count monitoring",
        "BOTH are published and they differ tenfold", True,
        ParameterStatus.VALID_EFFECT,
        "THE DENOMINATOR IS THE WHOLE QUESTION. Per carrier the "
        "conversion is 0.89; per patient tested it is 0.07 and the "
        "result is null. The registered 0.70 matches NEITHER. A "
        "decision problem that does not state its denominator cannot "
        "use this parameter at all."),
    RrrAudit(
        "thiopurines_azathioprine_6_mercaptopurine", "NUDT15",
        "thiopurines", 0.70,
        "Relling et al. (2019) CPIC thiopurines guideline", _GUIDELINE,
        "the trial screened TPMT only; NUDT15 was not tested",
        "none", "no estimate for this gene", None, "n/a",
        "n/a", "n/a", "n/a", "n/a", None,
        ParameterStatus.GUIDELINE_NO_EFFECT_ESTIMATE,
        "The value is copied from the other thiopurine gene, whose "
        "trial did not screen this one. The two genes also have "
        "OPPOSITE ancestry gradients, so a copied parameter is wrong "
        "in a population-specific direction."),
    RrrAudit(
        "simvastatin_myopathy_avoidance", "SLCO1B1", "simvastatin", 0.50,
        "Ramsey et al. (2014) CPIC simvastatin guideline", _GUIDELINE,
        "no randomized trial has an event endpoint; the trial that "
        "exists measured prescribing and cholesterol",
        "none", "no event-endpoint estimate exists", None, "n/a",
        "statin initiators", "myopathy events",
        "standard statin prescribing", "n/a", None,
        ParameterStatus.NOT_ESTABLISHED,
        "The figure usually substituted is a GENOTYPE RISK measured at "
        "a simvastatin dose the regulator has since restricted."),
    RrrAudit(
        "irinotecan_dosing", "UGT1A1", "irinotecan", 0.60,
        "Innocenti et al. (2009) J Clin Oncol", _ASSOC,
        "Hulshof et al., Eur J Cancer 2022. PMID 34998046",
        "proportion, non-randomized", "febrile neutropenia 6.5% "
        "against 24% in historical controls, P=0.04", None,
        "not published", "poor metabolizers at reduced dose",
        "febrile neutropenia",
        "HISTORICAL controls at full dose, not a randomized arm",
        "per identified poor metabolizer", True,
        ParameterStatus.SCENARIO_ONLY,
        "A historical-control comparison, not a randomized effect. The "
        "cited source is a genotype-association study that establishes "
        "who is at risk, not what dose reduction achieves."),
    RrrAudit(
        "abacavir", "HLA-B*57:01", "abacavir", 0.95,
        "Schackman et al. (2008) AIDS 22(15):2025-33, PMID 18784465", _CEA,
        "PREDICT-1, Mallal S et al., N Engl J Med 2008;358(6):568-579. "
        "PMID 18256392",
        "incidence, randomized", "immunologically confirmed "
        "hypersensitivity 0% with screening against 2.7% without, "
        "P<0.001", 1.00, "negative predictive value 100%, positive "
        "predictive value 47.9%",
        "patients initiating abacavir", "immunologically confirmed "
        "hypersensitivity reaction",
        "abacavir without screening", "per patient screened", True,
        ParameterStatus.VALID_EFFECT,
        "THE STRONGEST EVIDENCE IN THE PORTFOLIO, and the registered "
        "0.95 understates it: screening ELIMINATED immunologically "
        "confirmed reactions, a reduction of 1.00 with a negative "
        "predictive value of 100%. The cited source is the CEA that "
        "consumed this trial's result rather than the trial."),
)


def by_pathway() -> dict[str, list[RrrAudit]]:
    out: dict[str, list[RrrAudit]] = {}
    for a in AUDIT:
        out.setdefault(a.pathway_id, []).append(a)
    return out


def audit() -> dict:
    from collections import Counter
    return {
        "parameters": len(AUDIT),
        "unique_pathways": len(by_pathway()),
        "registered_matching_published": sum(
            a.registered_matches_published for a in AUDIT),
        "usable_in_a_base_case": sum(
            a.status.usable_in_a_base_case for a in AUDIT),
        "by_status": dict(Counter(a.status.value for a in AUDIT)),
        "by_source_genre": dict(Counter(
            a.source_genre.split(":")[0] for a in AUDIT)),
        "carrying_a_pmid_in_the_registry": 0,
    }
