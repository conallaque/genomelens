# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""What usual care would have found anyway, declared once per decision (A18, 2026-11-24; review B4).

WHAT WAS WRONG. A modeled value is the value of doing the right thing, however it was discovered. The part a genome is owed is only what
would not have happened without it, and the repository handled that five ways: netted at source inside a published model (a
comparator that is usual care), a special-case zero for abacavir, absent for the HFE pathways and the Lynch lifetime model, and the
typed `IncrementalAttribution` contract (`econ/methods/incremental_information.py`) existed but nothing in production built one, so
`genomic_incremental_nmb` was never computed.

THE RULE (one for every decision). Each decision has one entry here: the role the genomic result plays in it
(`IncrementalInformationRole`, declared and never inferred from whether labs were present) and ONE probability that usual care would
have reached the same management anyway, with its source, or no probability and the study that would supply it. The contract does the
arithmetic and refuses what it cannot support: with no sourced probability the incremental figure is `None`, never zero and never the
whole value (assuming usual care would never have found it is the single easiest way to overstate a genome). A probability is
accepted only with a source, what it measured and how much of the source was read; a test requires it.

WHAT IS HERE TODAY. Every decision the modeled total prices has an entry with its role; **no probability is sourced yet**. Five
searches of PubMed in this pass (HLA-B*57:01 testing before abacavir, DPYD testing before fluoropyrimidines, CYP2C19 testing after
percutaneous coronary intervention, undiagnosed Lynch syndrome carriers, unidentified BRCA carriers) returned nothing that measures
the quantity; the questions are health-services utilization studies, and a source for each has to be found with other tools. Each entry
names the study that would supply its probability, so the next source has an unambiguous slot, and the intake field "already known" is
the one way a probability of 1.0 enters today (the person's own statement).

WHAT THE PROBABILITY IS NOT. It is not the share of the decision model's comparator that was already treated: a model whose comparator
IS usual care has netted the detection at its source, and applying a probability on top would count it twice. The gap text says,
per decision, what the model's comparator is.
"""
from __future__ import annotations

from dataclasses import dataclass

#: roles that can carry incremental genomic value (the others, lab-decisive and redundant, carry none by definition)
VALUE_CARRYING_ROLES = frozenset({"genome_decisive", "jointly_required", "genome_modifies_risk", "lab_confirms_expression"})
ROLES = VALUE_CARRYING_ROLES | {"lab_decisive", "redundant_information"}


@dataclass(frozen=True)
class UsualCare:
    """One decision's declared role and, if sourced, its probability that usual care finds it anyway."""

    decision: str
    #: an `IncrementalInformationRole` value, or None when no role has been declared for the decision
    role: str | None
    probability: float | None = None
    source: str = ""
    pmid: str = ""
    #: what the source measured, and where it prints it
    locator: str = ""
    #: how much of the source was read, and when
    read: str = ""
    #: when there is no probability: the study that would supply it
    gap: str = ""

    def __post_init__(self) -> None:
        if self.role is not None and self.role not in ROLES:
            raise ValueError(f"{self.decision}: role {self.role!r} is not an incremental-information role")
        if self.probability is not None:
            if not 0.0 <= self.probability <= 1.0:
                raise ValueError(f"{self.decision}: a probability is between 0 and 1, got {self.probability}")
            if not (self.source and self.locator and self.read):
                raise ValueError(f"{self.decision}: a probability needs its source, what it measured and how much was read; "
                                 "without them it is a guess and the incremental figure stays unresolved")
        elif self.carries_value and not self.gap:
            raise ValueError(f"{self.decision}: no probability and no gap: name the study that would supply it")
        elif self.role is None and not self.gap:
            raise ValueError(f"{self.decision}: no role declared and no gap: say what is needed to declare one")

    @property
    def carries_value(self) -> bool:
        return self.role in VALUE_CARRYING_ROLES

    @property
    def sourced(self) -> bool:
        return self.probability is not None


_PGX = ("The share of patients starting this drug whose genotype usual care would already have tested for before the first "
        "prescription (a utilization study of pre-prescription testing in the setting the decision model describes). The decision "
        "model's comparator is {comparator}, which is usual care only where testing is not routine.")
_CARRIER = ("The share of carriers that usual care (family-history-based testing, tumor screening, clinical recognition) would have "
            "identified before the event this decision acts on, in an unselected population.")
_PRS = ("The share of this genome-based risk tier that usual care would already place in the same tier from family history and risk "
        "factors over the same horizon (a reclassification study: how much of the genome's stratification the usual risk model already "
        "holds).")


def _e(decision: str, role: str | None, gap: str = "") -> UsualCare:
    return UsualCare(decision, role, gap=gap)


ENTRIES: tuple[UsualCare, ...] = (
    # ── pharmacogenomic drug decisions: the genotype is what the first prescription lacks; no routine laboratory value identifies it ──
    *(_e(d, "genome_decisive", _PGX) for d in (
        "clopidogrel", "clopidogrel_stroke", "warfarin", "irinotecan", "allopurinol", "dpyd", "dpyd_breast", "isoniazid",
        "antidepressant_selection", "antidepressant_long_horizon", "ryr1_anesthesia", "tacrolimus", "naltrexone", "statin_slco1b1",
        "thiopurine", "opioid_analgesia")),
    _e("abacavir", "genome_decisive",
       _PGX + " HLA-B*57:01 screening before abacavir is a labeled requirement, so this share is expected to be high and the model's "
       "'no testing' comparator is the one most unlike usual care."),
    _e("carbamazepine_b1502", "genome_decisive",
       _PGX + " HLA-B*15:02 screening before carbamazepine is labeled for patients of Asian ancestry, so the share depends on ancestry."),
    # ── carrier decisions: family-history-based testing is the usual-care route to the same knowledge ─────────────────────────────
    *(_e(d, "genome_decisive", _CARRIER) for d in (
        "colorectal_surveillance", "breast_screening", "gynecologic_risk_reduction", "prostate_screening", "pancreatic_surveillance",
        "hboc_relatives_cascade", "hcm_surveillance", "arvc_surveillance", "lqt_treatment")),
    _e("hfe_venesection", "jointly_required",
       "The share of homozygotes whose raised ferritin or transferrin saturation would send them to genotyping anyway (the iron "
       "pathway's own record says this probability is unquantified on both arms)."),
    _e("alport_early_raas", "lab_confirms_expression",
       "The share of carriers whom proteinuria screening would find and treat at the same stage; the model's comparator is RAAS "
       "blockade from the proteinuria stage, which is usual care, so the detection may already be netted at source."),
    _e("statin_initiation", "genome_modifies_risk",
       "The share of familial hypercholesterolemia carriers already identified by LDL-cholesterol screening (the model's own gate "
       "treats a measured LDL cholesterol of 190 mg/dL or higher as treated whatever the genotype)."),
    # ── polygenic risk decisions: the genome moves risk enough to change timing or intensity, so partial value at best ────────────
    *(_e(d, "genome_modifies_risk", _PRS) for d in (
        "t2d", "prostate_prs", "af_prs", "alzheimers_prs", "hypertension_sbp_prs", "mdd_prs", "ibd_prs", "asthma_prs", "ra_prs",
        "bmi_obesity_prs", "ckd")),
    # ── laboratory decisions: the laboratory result determines management on its own, so the genome is owed nothing ─────────────
    *(_e(d, "lab_decisive") for d in ("biomarker_crp", "biomarker_liver", "biomarker_hematology", "wellness_vitamin_d", "wellness_b12")),
    # ── the pediatric registry's decisions: a role is not declared for any of them yet ───────────────────────────────────────────
    UsualCare("ped_*", None, gap=("No role has been declared for the pediatric registry's decisions (each is its own condition and "
                                  "intervention); declaring one needs the condition's usual-care detection pathway, which the "
                                  "external-validation work on those models (A20) is the place to record.")),
)

PEDIATRIC_PREFIX = "ped_"
BY_DECISION: dict[str, UsualCare] = {e.decision: e for e in ENTRIES}


def entry_for(decision_key: str) -> UsualCare | None:
    """The decision's entry; every pediatric decision shares the one family entry; None for a decision with no entry."""
    key = str(decision_key or "")
    if key in BY_DECISION:
        return BY_DECISION[key]
    return BY_DECISION["ped_*"] if key.startswith(PEDIATRIC_PREFIX) else None
