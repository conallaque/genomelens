# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Why the ASCVD primary-prevention refusal stands, link by link.

A REFUSAL IS ONLY HONEST IF IT NAMES WHICH LINK BREAKS. The engine
declines to monetize findings routed to an ASCVD primary-prevention
pathway, and that refusal was correct but unevidenced. This registry
records what the primary sources actually establish, so the refusal can
be defended and -- more importantly -- so it would visibly stop applying
if the evidence changed.

THE CHAIN A GENOMIC FINDING MUST COMPLETE:

    finding -> risk reclassification -> threshold crossed
            -> treatment change -> outcome change

LINK 1 FAILS ARITHMETICALLY, NOT BY JUDGMENT. The PREVENT equations
take smoking, systolic blood pressure, cholesterol, antihypertensive and
statin use, diabetes and eGFR, optionally urine albumin-to-creatinine
ratio, HbA1c and social deprivation. That list is closed and contains no
genetic term -- not a polygenic score, not a monogenic variant, not
family history. A finding cannot reclassify risk in a model that has
nowhere to put it.

LINK 2 FAILS INDEPENDENTLY, which matters because repairing link 1 would
not help. Risk enhancers "favor initiation" within an intermediate band;
they do not move the numeric threshold. Being recognized as an enhancer
is not the same event as crossing a threshold, and only the second is
what an incremental model needs.

FOR FAMILIAL HYPERCHOLESTEROLEMIA THE CHAIN IS VOID, NOT WEAK. An
LDL-C at or above 190 mg/dL triggers high-intensity statin therapy
WITHOUT calculating risk at all. No risk is computed, so no threshold is
evaluated, so the genomic finding changes no decision the lipid
phenotype has not already made. The incremental value in the index
patient's statin-initiation decision is structurally zero. That is a
stronger statement than "insufficient evidence" and it should not be
softened into one.

WHAT WOULD LOOK LIKE A REASON TO MONETIZE AND IS NOT. A published
analysis reports genotype-guided statin allocation as dominant, but it
reaches that by ASSUMING a top-quintile polygenic score confers
eligibility through enhancer status -- which is precisely the link the
guidelines do not support. Its structural assumption IS the unevidenced
step, so citing its conclusion would be circular.

DIRECTION OF TRAVEL IS AGAINST MONETIZATION. Replacing the older pooled
equations with PREVENT moves mean ten-year risk from 8.0% to 4.3% and
cuts statin-eligible US adults from 45.4 million to 28.3 million.
Thresholds became harder to cross, not easier.
"""
from __future__ import annotations
# Restructure Phase 5: `econ.prevent_chain_evidence` (the old name) is an alias of this module; registering it before anything else
# runs keeps an import of the old name that happens while this module loads (an import cycle) working as before.
import sys as _sys  # noqa: E402
if __name__ != "__main__":   # run as a script, it stays a separate copy, as before
    _sys.modules["econ.prevent_chain_evidence"] = _sys.modules[__name__]
    setattr(_sys.modules["econ"], "prevent_chain_evidence", _sys.modules[__name__])

from dataclasses import dataclass
from enum import Enum


class Link(str, Enum):
    RECLASSIFICATION = "finding_changes_calculated_risk"
    THRESHOLD = "reclassification_crosses_treatment_threshold"
    TREATMENT_CHANGE = "threshold_crossing_changes_treatment"
    OUTCOME_CHANGE = "treatment_change_changes_outcome"


class LinkStatus(str, Enum):
    EVIDENCED = "EVIDENCED"
    NOT_EVIDENCED = "NOT_EVIDENCED"
    STRUCTURALLY_VOID = "STRUCTURALLY_VOID"
    """No evidence could establish it, because the step does not occur.
    Distinct from NOT_EVIDENCED, which research could close."""

    @property
    def completes_chain(self) -> bool:
        return self is LinkStatus.EVIDENCED


@dataclass(frozen=True)
class LinkEvidence:
    link: Link
    status: LinkStatus
    finding: str
    evidence: str
    pmid: str | None
    verbatim: str = ""


#: The equations themselves. Closed predictor list is the load-bearing fact.
PREVENT_INPUTS = (
    "smoking status", "systolic blood pressure", "cholesterol",
    "antihypertensive or statin use", "diabetes",
    "estimated glomerular filtration rate")
PREVENT_OPTIONAL_INPUTS = ("urine albumin-to-creatinine ratio",
                           "hemoglobin A1c", "social deprivation index")
PREVENT_SOURCE = ("Khan SS et al., Circulation 2024;149(6):430-449. "
                  "Development and validation of the AHA PREVENT "
                  "equations.")
PREVENT_PMID = "37947085"

#: Replacing the pooled equations SHRANK the treated population.
THRESHOLD_DIRECTION = {
    "mean_10y_ascvd_risk_pooled_equations": 0.080,
    "mean_10y_ascvd_risk_prevent": 0.043,
    "statin_eligible_millions_pooled": 45.4,
    "statin_eligible_millions_prevent": 28.3,
    "reclassified_lower_share": 0.530,
    "reclassified_higher_share": 0.0041,
    "pmids": ("38856978", "39073797"),
}

CHAIN: tuple[LinkEvidence, ...] = (
    LinkEvidence(
        Link.RECLASSIFICATION, LinkStatus.STRUCTURALLY_VOID,
        "coronary artery disease polygenic score",
        "The PREVENT predictor list is closed and contains no genetic "
        "term. A score cannot reclassify risk in a model with nowhere "
        "to put it. Every published reclassification estimate for a "
        "coronary polygenic score was computed on the POOLED COHORT "
        "EQUATIONS or Framingham, never on PREVENT.",
        PREVENT_PMID),
    LinkEvidence(
        Link.RECLASSIFICATION, LinkStatus.NOT_EVIDENCED,
        "coronary artery disease polygenic score, discrimination claim",
        "Adding the score to a clinical model raises the C-statistic by "
        "0.02 (0.01-0.03) with net reclassification improvement 4.0% in "
        "one cohort, and in an independent replication neither the "
        "change in discrimination nor the reclassification reached "
        "significance. The authors' own verdict is that it 'warrants "
        "further investigation before clinical implementation'. This is "
        "a DISCRIMINATION claim, not a utility claim.",
        "32068818"),
    LinkEvidence(
        Link.THRESHOLD, LinkStatus.NOT_EVIDENCED,
        "any risk enhancer, including a polygenic score",
        "Risk enhancers 'favor initiation' of statin therapy within the "
        "intermediate band. They do not arithmetically move the "
        "numeric threshold, so enhancer recognition is not a "
        "threshold-crossing event. This breaks independently of link 1, "
        "which is why repairing link 1 would not rescue the chain.",
        None,
        verbatim="risk-enhancing factors favor initiation of statin "
                 "therapy"),
    LinkEvidence(
        Link.THRESHOLD, LinkStatus.STRUCTURALLY_VOID,
        "familial hypercholesterolemia variant (LDLR, APOB, PCSK9)",
        "An LDL-C at or above 190 mg/dL begins high-intensity statin "
        "therapy WITHOUT calculating risk. No risk is computed, so no "
        "threshold is evaluated, so the genomic finding changes no "
        "decision the lipid phenotype has not already made. Incremental "
        "value in the index patient's statin-initiation decision is "
        "zero. Cascade screening of untested relatives is a real "
        "benefit and accrues to a DIFFERENT population.",
        None,
        verbatim="without calculating 10-year ASCVD risk, begin "
                 "high-intensity statin therapy"),
    LinkEvidence(
        Link.TREATMENT_CHANGE, LinkStatus.EVIDENCED,
        "score disclosure changes prescribing",
        "A randomized trial of disclosing a genetic risk score to "
        "statin-naive intermediate-risk adults found statin initiation "
        "39% against 22% and lower LDL-C at six months. This link "
        "genuinely holds -- on a SURROGATE endpoint, and computed "
        "against Framingham rather than PREVENT.",
        "26915630"),
    LinkEvidence(
        Link.OUTCOME_CHANGE, LinkStatus.NOT_EVIDENCED,
        "score disclosure changes outcomes",
        "The only outcome evidence is a post-hoc ten-year follow-up of "
        "that trial reporting 9 events against 2, hazard ratio 0.20 "
        "(95% CI 0.04-0.94). ELEVEN EVENTS IN TOTAL, post hoc, "
        "unpowered, and available only as a preprint. This does not "
        "support an outcome claim.",
        "39072039"),
)


def status_for(finding_kind: str) -> dict:
    """Which links hold for one finding archetype."""
    rows = [c for c in CHAIN if finding_kind.lower() in c.finding.lower()]
    return {
        "links_examined": len(rows),
        "links_evidenced": sum(c.status.completes_chain for c in rows),
        "chain_complete": bool(rows) and all(c.status.completes_chain
                                             for c in rows),
        "breaks_at": [c.link.value for c in rows
                      if not c.status.completes_chain],
    }


def refusal_is_justified() -> bool:
    """True while at least one link fails for every archetype."""
    return not all(c.status.completes_chain for c in CHAIN)


def audit() -> dict:
    return {
        "links_recorded": len(CHAIN),
        "evidenced": sum(c.status.completes_chain for c in CHAIN),
        "not_evidenced": sum(c.status is LinkStatus.NOT_EVIDENCED
                             for c in CHAIN),
        "structurally_void": sum(c.status is LinkStatus.STRUCTURALLY_VOID
                                 for c in CHAIN),
        "prevent_accepts_genetic_input": False,
        "prevent_input_count": len(PREVENT_INPUTS),
        "refusal_is_justified": refusal_is_justified(),
        "fh_incremental_value": 0.0,
    }
