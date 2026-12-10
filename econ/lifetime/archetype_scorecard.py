# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Which three pathways best TEST the lifetime architecture.

THE SELECTION CRITERION IS NOT VALUE. Three pathways that all produce
a comfortable positive net benefit would exercise one code path three
times and prove almost nothing. What is wanted is three that stress
materially different causal and mathematical structures, and that
between them force the engine to produce DIFFERENT KINDS of answer --
including refusals.

Scores are ordinal on purpose. A 0-100 composite would imply a
precision the underlying evidence does not have, and would let a
strong utility literature silently compensate for an absent mortality
effect. They are different failures and they must not average.

Every score traces to the retrieval inventories recorded in
`docs/evidence/BLOCKED-PATHWAY-RESEARCH.md` and the four archetype
inventories run for this milestone. Where an inventory returned
NOT_FOUND, the score is ABSENT rather than WEAK -- absence of
retrieved evidence is not weak evidence.
"""
from __future__ import annotations

from dataclasses import dataclass, field
from enum import Enum


class Score(str, Enum):
    STRONG = "STRONG"
    MODERATE = "MODERATE"
    WEAK = "WEAK"
    ABSENT = "ABSENT"
    NOT_APPLICABLE = "NOT_APPLICABLE"


class MortalityEvidenceClass(str, Enum):
    """B14. "No trial" is not the same as "no defensible chain".

    Preventive economics frequently has no direct mortality trial and
    could not ethically obtain one. That does not license inventing a
    survival gain, and it does not license refusing one either. The
    distinction is whether every link can be independently sourced.
    """

    DIRECT_MORTALITY_EVIDENCE = "DIRECT_MORTALITY_EVIDENCE"
    COMPOSED_MORTALITY_EVIDENCE = "COMPOSED_MORTALITY_EVIDENCE"
    NO_DEFENSIBLE_MORTALITY_CHAIN = "NO_DEFENSIBLE_MORTALITY_CHAIN"


class Transferability(str, Enum):
    DIRECT_US = "DIRECT_US"
    REBASABLE_TO_US = "REBASABLE_TO_US"
    STRUCTURALLY_TRANSFERABLE = "STRUCTURALLY_TRANSFERABLE"
    PARTIALLY_TRANSFERABLE = "PARTIALLY_TRANSFERABLE"
    NON_TRANSFERABLE = "NON_TRANSFERABLE"


@dataclass(frozen=True)
class Candidate:
    candidate_id: str
    klass: str
    label: str
    genomic_certainty: Score
    clinical_actionability: Score
    decision_problem_clarity: Score
    comparator_clarity: Score
    attribution_clarity: Score
    intervention_effect: Score
    baseline_risk: Score
    age_specific_risk: Score
    mortality_evidence: Score
    mortality_class: MortalityEvidenceClass
    utility_evidence: Score
    cost_evidence: Score
    resource_use_evidence: Score
    transferability: Transferability
    parameter_uncertainty: Score
    external_validation: Score
    structure_complexity: Score
    double_counting_risk: Score
    whole_person_usefulness: Score
    architecture_value: Score
    expected_model_type: str
    expected_outputs: tuple[str, ...]
    what_it_tests: str
    key_evidence: tuple[str, ...]
    missing_evidence: tuple[str, ...]
    forces_refusal_if: str
    recommendation: str
    notes: tuple[str, ...] = field(default_factory=tuple)


CANDIDATES: tuple[Candidate, ...] = (
    # ── pharmacogenomic ──────────────────────────────────────────────
    Candidate(
        candidate_id="dpyd_fluoropyrimidine", klass="PGx",
        label="DPYD / fluoropyrimidines",
        genomic_certainty=Score.STRONG,
        clinical_actionability=Score.STRONG,
        decision_problem_clarity=Score.STRONG,
        comparator_clarity=Score.MODERATE,
        attribution_clarity=Score.STRONG,
        intervention_effect=Score.WEAK,
        baseline_risk=Score.STRONG,
        age_specific_risk=Score.NOT_APPLICABLE,
        mortality_evidence=Score.MODERATE,
        mortality_class=MortalityEvidenceClass.COMPOSED_MORTALITY_EVIDENCE,
        utility_evidence=Score.MODERATE,
        cost_evidence=Score.MODERATE,
        resource_use_evidence=Score.MODERATE,
        transferability=Transferability.DIRECT_US,
        parameter_uncertainty=Score.MODERATE,
        external_validation=Score.STRONG,
        structure_complexity=Score.WEAK,
        double_counting_risk=Score.WEAK,
        whole_person_usefulness=Score.MODERATE,
        architecture_value=Score.STRONG,
        expected_model_type="SHORT_TERM_DECISION_TREE with a composed "
                            "mortality transition",
        expected_outputs=("ΔLY (composed, scenario tier)", "ΔQALY", "ΔCost",
                          "NMB at multiple thresholds"),
        what_it_tests="Whether the engine can carry a mortality effect that "
                      "is assembled rather than measured, expose its "
                      "equation, and refuse to headline it.",
        key_evidence=(
            "Per-carrier treatment-related mortality 2.3% (95% CI 1.3-3.9%), "
            "13 deaths / 566 carriers across 35 studies, PMID 34506675.",
            "US payer lifetime CEA, 2024 USD, 3% discount, $12,916/QALY and "
            "$10,333 per life-year gained, PMID 41902937.",
            "Utility decrement -0.28 with a STATED duration of one week, "
            "and -0.125 for grade 3/4 toxicity.",
            "FDA boxed warning uses the bare imperative 'Test patients for "
            "genetic variants of DPYD prior to initiating'.",
        ),
        missing_evidence=(
            "NO RCT of guided versus standard dosing exists.",
            "The 10:1 standard-to-reduced dose mortality ratio that drives "
            "the entire published life-year result is ASSUMED.",
            "The single observed mortality contrast is historically "
            "controlled with no interval; its 0/22 guided arm is compatible "
            "with a true rate up to 15.4%.",
            "No oncologic efficacy-loss term: dose reduction may reduce "
            "toxicity and also reduce cancer control.",
        ),
        forces_refusal_if="the composed decomposition cannot be shown, or "
                          "the efficacy-loss side is omitted, making the "
                          "model one-sided on harms.",
        recommendation="SELECT — PGx archetype",
        notes=("Label status is not monolithic: an older fluorouracil SPL "
               "carries no testing mandate at all.",)),
    Candidate(
        candidate_id="abacavir_hla_b5701", klass="PGx",
        label="HLA-B*57:01 / abacavir",
        genomic_certainty=Score.STRONG,
        clinical_actionability=Score.STRONG,
        decision_problem_clarity=Score.STRONG,
        comparator_clarity=Score.STRONG,
        attribution_clarity=Score.STRONG,
        intervention_effect=Score.STRONG,
        baseline_risk=Score.STRONG,
        age_specific_risk=Score.NOT_APPLICABLE,
        mortality_evidence=Score.ABSENT,
        mortality_class=MortalityEvidenceClass.NO_DEFENSIBLE_MORTALITY_CHAIN,
        utility_evidence=Score.ABSENT,
        cost_evidence=Score.ABSENT,
        resource_use_evidence=Score.WEAK,
        transferability=Transferability.PARTIALLY_TRANSFERABLE,
        parameter_uncertainty=Score.WEAK,
        external_validation=Score.WEAK,
        structure_complexity=Score.WEAK,
        double_counting_risk=Score.WEAK,
        whole_person_usefulness=Score.WEAK,
        architecture_value=Score.MODERATE,
        expected_model_type="SHORT_TERM_DECISION_TREE",
        expected_outputs=("ΔLY unavailable (EVIDENCE_GAP, not zero)",
                          "ΔQALY refused — no utility retrieved",
                          "cost-consequence only"),
        what_it_tests="The best effect evidence in the field paired with no "
                      "downstream parameters — so the engine must refuse "
                      "QALYs while holding a randomized effect.",
        key_evidence=(
            "PREDICT-1: randomized, double-blind, 1,956 patients, "
            "immunologically confirmed hypersensitivity 0% screened versus "
            "2.7% control, P<0.001, NPV 100%, PPV 47.9%, PMID 18256392.",
            "FDA label: 'All patients should be screened for the HLA-B*5701 "
            "allele prior to initiating therapy'.",
        ),
        missing_evidence=(
            "Case fatality of the hypersensitivity reaction NOT_FOUND — the "
            "label says 'sometimes fatal' but publishes no rate.",
            "Rechallenge case fatality NOT_FOUND.",
            "No utility decrement and no duration retrieved.",
            "No US cost of managing a reaction retrieved.",
            "The only economic evaluation is 2006 USD and its stated "
            "enabling condition on relative drug price has REVERSED SIGN.",
        ),
        forces_refusal_if="already does: three of the four downstream "
                          "parameter families are ABSENT.",
        recommendation="HOLD — the sharpest refusal test, but it would "
                       "require inventing utility, duration and cost. "
                       "Keep as the paired mirror case to DPYD.",
        notes=("Abacavir and DPYD are exact mirror images: a quantified "
               "effect with an unquantified fatality rate, against a "
               "quantified fatality rate with an unquantified effect.",)),
    Candidate(
        candidate_id="thiopurines_tpmt_nudt15", klass="PGx",
        label="TPMT + NUDT15 / thiopurines",
        genomic_certainty=Score.STRONG,
        clinical_actionability=Score.STRONG,
        decision_problem_clarity=Score.MODERATE,
        comparator_clarity=Score.STRONG,
        attribution_clarity=Score.ABSENT,
        intervention_effect=Score.WEAK,
        baseline_risk=Score.MODERATE,
        age_specific_risk=Score.NOT_APPLICABLE,
        mortality_evidence=Score.ABSENT,
        mortality_class=MortalityEvidenceClass.NO_DEFENSIBLE_MORTALITY_CHAIN,
        utility_evidence=Score.ABSENT,
        cost_evidence=Score.WEAK,
        resource_use_evidence=Score.MODERATE,
        transferability=Transferability.NON_TRANSFERABLE,
        parameter_uncertainty=Score.WEAK,
        external_validation=Score.MODERATE,
        structure_complexity=Score.WEAK,
        double_counting_risk=Score.MODERATE,
        whole_person_usefulness=Score.WEAK,
        architecture_value=Score.WEAK,
        expected_model_type="COST_CONSEQUENCE_MODEL",
        expected_outputs=("refusal on all four outputs",),
        what_it_tests="Little the others do not, and its attribution is "
                      "refuted rather than merely unproven.",
        key_evidence=(
            "With blood-count monitoring HELD FIXED, genotyping moves severe "
            "myelosuppression by 0.04 percentage points and buys 1e-5 QALYs "
            "at GBP 2.67 million per QALY, PMID 40548539.",
            "TOPIC: RR 0.11 per identified carrier and RR 0.93 per patient "
            "tested from one trial, PMID 26072396.",
        ),
        missing_evidence=(
            "Case fatality of severe myelosuppression NOT_FOUND, so a zero "
            "life-year result could not even be justified as modeled.",
            "No US evaluation in any population.",
            "No utility decrement retrieved.",
        ),
        forces_refusal_if="already does. Where value exists it comes from "
                          "DE-ESCALATING MONITORING in non-carriers, which "
                          "is a different decision problem from the one "
                          "being evaluated.",
        recommendation="REJECT — attribution is refuted, not pending.",
        notes=()),
    Candidate(
        candidate_id="tca_cyp2d6_cyp2c19", klass="PGx",
        label="CYP2D6 + CYP2C19 / tricyclic antidepressants",
        genomic_certainty=Score.STRONG,
        clinical_actionability=Score.MODERATE,
        decision_problem_clarity=Score.MODERATE,
        comparator_clarity=Score.MODERATE,
        attribution_clarity=Score.WEAK,
        intervention_effect=Score.ABSENT,
        baseline_risk=Score.WEAK,
        age_specific_risk=Score.NOT_APPLICABLE,
        mortality_evidence=Score.ABSENT,
        mortality_class=MortalityEvidenceClass.NO_DEFENSIBLE_MORTALITY_CHAIN,
        utility_evidence=Score.ABSENT,
        cost_evidence=Score.ABSENT,
        resource_use_evidence=Score.ABSENT,
        transferability=Transferability.PARTIALLY_TRANSFERABLE,
        parameter_uncertainty=Score.ABSENT,
        external_validation=Score.ABSENT,
        structure_complexity=Score.WEAK,
        double_counting_risk=Score.STRONG,
        whole_person_usefulness=Score.WEAK,
        architecture_value=Score.MODERATE,
        expected_model_type="DIRECT_PUBLISHED_MODEL if one can be located",
        expected_outputs=("not assessable from retrieved evidence",),
        what_it_tests="Would test a directly published economic model and a "
                      "perspective-dependent sign, IF such an evaluation "
                      "exists. Our retrieval did not find one.",
        key_evidence=(
            "Adverse drug reactions more frequent in non-normal "
            "CYP2C19/CYP2D6 metabolizers, p=0.039, NO effect size and no "
            "mortality reported, PMID 41957345.",
        ),
        missing_evidence=(
            "No RCT of genotype-guided TCA dosing with a clinical endpoint "
            "was retrieved.",
            "NO trial-based economic evaluation was retrieved. A 2025 "
            "trial-based evaluation has been referred to in planning but "
            "was NOT located by our search; it must be identified by PMID "
            "before it can be scored, and is recorded here as "
            "NOT_RETRIEVED rather than assumed to exist.",
            "No mortality-relevant rate linked to metabolizer status.",
        ),
        forces_refusal_if="already does: the effect itself is ABSENT.",
        recommendation="DEFER — rescore only if the referenced trial-based "
                       "economic evaluation is identified by PMID. Also "
                       "carries the portfolio's highest double-counting "
                       "risk, since CYP2D6 and CYP2C19 represent one "
                       "shared prescribing decision.",
        notes=()),

    # ── hereditary cancer ────────────────────────────────────────────
    Candidate(
        candidate_id="brca1", klass="Cancer", label="BRCA1",
        genomic_certainty=Score.STRONG,
        clinical_actionability=Score.STRONG,
        decision_problem_clarity=Score.STRONG,
        comparator_clarity=Score.MODERATE,
        attribution_clarity=Score.MODERATE,
        intervention_effect=Score.MODERATE,
        baseline_risk=Score.MODERATE,
        age_specific_risk=Score.WEAK,
        mortality_evidence=Score.MODERATE,
        mortality_class=MortalityEvidenceClass.DIRECT_MORTALITY_EVIDENCE,
        utility_evidence=Score.MODERATE,
        cost_evidence=Score.MODERATE,
        resource_use_evidence=Score.MODERATE,
        transferability=Transferability.REBASABLE_TO_US,
        parameter_uncertainty=Score.MODERATE,
        external_validation=Score.MODERATE,
        structure_complexity=Score.STRONG,
        double_counting_risk=Score.MODERATE,
        whole_person_usefulness=Score.STRONG,
        architecture_value=Score.STRONG,
        expected_model_type="STATE_TRANSITION_MODEL, lifetime, annual cycle",
        expected_outputs=("ΔLY", "ΔQALY decomposed", "ΔCost", "NMB"),
        what_it_tests="Age-dependent penetrance, a preventive surgical "
                      "intervention, a long horizon, competing mortality, "
                      "and the only gene-specific mortality hazard ratio in "
                      "the portfolio.",
        key_evidence=(
            "Risk-reducing mastectomy, BRCA1: overall mortality HR 0.40 "
            "(95% CI 0.20-0.90) and breast-cancer-specific HR 0.06 (95% CI "
            "0.01-0.46), estimated with the surgery as a TIME-DEPENDENT "
            "covariable, which is the immortal-time handling, PMID 31302855.",
            "Cumulative breast cancer risk to age 80 72% (65-79%) and "
            "ovarian 44% (36-53%), PMID 28632866.",
            "MRI surveillance: adjusted HR 0.30 (95% CI 0.12-0.72) for "
            "developing stage II-IV disease, PMID 21444874.",
            "US costs by phase, 2009 USD, CMS and SEER, PMID 20644999.",
        ),
        missing_evidence=(
            "AGE-BANDED cumulative risk with intervals is PAYWALLED, not "
            "absent. Lifetime risk to 80 is retrievable; risk to 30/40/50/"
            "60/70 is not. This blocks the top validation tier.",
            "Stage-specific survival NOT_FOUND — SEER is credential-gated.",
            "The RRSO mortality effect cannot be made gene-specific: its "
            "two sources pool BRCA1 with BRCA2 and are one cohort lineage.",
            "All utilities are time-trade-off vignettes with SDs, not "
            "EQ-5D; costs are 2009 USD and 17 years stale.",
        ),
        forces_refusal_if="the age-specific penetrance curve cannot be "
                          "obtained. Deriving age bands from a lifetime "
                          "figure assumes a constant hazard, which the "
                          "source's own prose contradicts.",
        recommendation="SELECT — cancer archetype",
        notes=("Its usual-care comparator is unusually weak in a way that "
               "REDUCES the modeled benefit: a family history strong "
               "enough to prompt testing already makes a woman "
               "MRI-eligible under ACS guidance, so the genomic "
               "increment sits mostly in surgical decisions and ovarian "
               "management.",)),
    Candidate(
        candidate_id="brca2", klass="Cancer", label="BRCA2",
        genomic_certainty=Score.STRONG,
        clinical_actionability=Score.STRONG,
        decision_problem_clarity=Score.STRONG,
        comparator_clarity=Score.MODERATE,
        attribution_clarity=Score.MODERATE,
        intervention_effect=Score.WEAK,
        baseline_risk=Score.MODERATE,
        age_specific_risk=Score.WEAK,
        mortality_evidence=Score.WEAK,
        mortality_class=MortalityEvidenceClass.COMPOSED_MORTALITY_EVIDENCE,
        utility_evidence=Score.MODERATE,
        cost_evidence=Score.MODERATE,
        resource_use_evidence=Score.MODERATE,
        transferability=Transferability.REBASABLE_TO_US,
        parameter_uncertainty=Score.WEAK,
        external_validation=Score.MODERATE,
        structure_complexity=Score.STRONG,
        double_counting_risk=Score.MODERATE,
        whole_person_usefulness=Score.STRONG,
        architecture_value=Score.MODERATE,
        expected_model_type="STATE_TRANSITION_MODEL",
        expected_outputs=("ΔLY composed or refused", "ΔQALY", "ΔCost", "NMB"),
        what_it_tests="Structurally identical to BRCA1, so it adds little "
                      "architecture coverage.",
        key_evidence=(
            "Risk-reducing mastectomy, BRCA2: overall mortality HR 0.45 "
            "(95% CI 0.15-1.36) on four deaths — the interval CROSSES 1 and "
            "no breast-cancer-specific hazard ratio was reported at all, "
            "PMID 31302855.",
            "Cumulative breast risk to 80 69% (61-77%), ovarian 17% "
            "(11-25%), PMID 28632866.",
        ),
        missing_evidence=(
            "Same paywalled age bands as BRCA1.",
            "No gene-specific breast-cancer mortality hazard ratio.",
        ),
        forces_refusal_if="a mortality transition is required: the only "
                          "gene-specific estimate is non-significant.",
        recommendation="REJECT for this milestone — not because its "
                       "estimate is less favorable, but because a "
                       "non-significant hazard ratio on four deaths cannot "
                       "drive a transition, and its structure duplicates "
                       "BRCA1.",
        notes=()),
    Candidate(
        candidate_id="palb2", klass="Cancer", label="PALB2",
        genomic_certainty=Score.STRONG,
        clinical_actionability=Score.MODERATE,
        decision_problem_clarity=Score.MODERATE,
        comparator_clarity=Score.WEAK,
        attribution_clarity=Score.WEAK,
        intervention_effect=Score.ABSENT,
        baseline_risk=Score.WEAK,
        age_specific_risk=Score.WEAK,
        mortality_evidence=Score.ABSENT,
        mortality_class=MortalityEvidenceClass.NO_DEFENSIBLE_MORTALITY_CHAIN,
        utility_evidence=Score.ABSENT,
        cost_evidence=Score.ABSENT,
        resource_use_evidence=Score.ABSENT,
        transferability=Transferability.NON_TRANSFERABLE,
        parameter_uncertainty=Score.WEAK,
        external_validation=Score.WEAK,
        structure_complexity=Score.STRONG,
        double_counting_risk=Score.MODERATE,
        whole_person_usefulness=Score.MODERATE,
        architecture_value=Score.WEAK,
        expected_model_type="STATE_TRANSITION_MODEL, incidence and QALY only",
        expected_outputs=("ΔLY refused", "ΔQALY conditional", "ΔCost"),
        what_it_tests="Nothing BRCA1 does not, with far less evidence.",
        key_evidence=(
            "Absolute breast risk to 80 53% (44-63%), ovarian 5% (2-10%), "
            "after adjusting for family ascertainment, PMID 31841383.",
        ),
        missing_evidence=(
            "Zero mortality evidence, zero utilities, zero costs, zero "
            "screening or surgery effect in PALB2 carriers.",
            "The published gene-specific economic evaluation simply "
            "'assumed the same outcomes for other CSG carriers'.",
        ),
        forces_refusal_if="already does on mortality, utilities and costs.",
        recommendation="REJECT — a PALB2 model would be an extrapolation "
                       "from BRCA wearing a PALB2 label.",
        notes=()),

    # ── cardiovascular ───────────────────────────────────────────────
    Candidate(
        candidate_id="fh_ldlr_apob_pcsk9", klass="Cardiovascular",
        label="Familial hypercholesterolemia (LDLR / APOB / PCSK9)",
        genomic_certainty=Score.STRONG,
        clinical_actionability=Score.STRONG,
        decision_problem_clarity=Score.STRONG,
        comparator_clarity=Score.MODERATE,
        attribution_clarity=Score.WEAK,
        intervention_effect=Score.MODERATE,
        baseline_risk=Score.WEAK,
        age_specific_risk=Score.WEAK,
        mortality_evidence=Score.WEAK,
        mortality_class=MortalityEvidenceClass.COMPOSED_MORTALITY_EVIDENCE,
        utility_evidence=Score.MODERATE,
        cost_evidence=Score.WEAK,
        resource_use_evidence=Score.WEAK,
        transferability=Transferability.PARTIALLY_TRANSFERABLE,
        parameter_uncertainty=Score.MODERATE,
        external_validation=Score.MODERATE,
        structure_complexity=Score.STRONG,
        double_counting_risk=Score.STRONG,
        whole_person_usefulness=Score.STRONG,
        architecture_value=Score.STRONG,
        expected_model_type="STATE_TRANSITION_MODEL with recurrent events "
                            "and post-event states",
        expected_outputs=("ΔLY composed if every link sources, else refused",
                          "ΔQALY morbidity-only fallback", "ΔCost", "NMB"),
        what_it_tests="The only candidate with recurrent events, post-event "
                      "states, chronic therapy with adherence, and two "
                      "competing cardiovascular death causes. It is also "
                      "the sharpest test of B14: no mortality trial exists "
                      "or can, so the engine must either build a defensible "
                      "chain or refuse.",
        key_evidence=(
            "Cholesterol Treatment Trialists, per 1.0 mmol/L LDL-C "
            "reduction: major vascular events RR 0.78 (0.76-0.80), "
            "all-cause mortality RR 0.90 (0.87-0.93), PMID 21067804. "
            "General population, NOT FH.",
            "Carrier versus phenocopy at the same LDL-C: OR 22.3 (10.7-53.2) "
            "with mutation against 6.0 (5.2-6.9) without, PMID 27050191. "
            "This is the genotype's incremental signal.",
            "18% of a cascade population would be misdiagnosed by "
            "cholesterol alone, PMID 11213091.",
            "Utilities for acute and chronic MI, stroke and heart failure, "
            "time-trade-off, UK, PMID 25896804; medication disutility "
            "0.0662 starting versus 0.0378 continuing, US, PMID 39561236.",
        ),
        missing_evidence=(
            "ACUTE CASE FATALITY for MI and stroke NOT_FOUND, and post-event "
            "excess mortality against an event-free comparator NOT_FOUND. "
            "These are the transitions INTO the death states, and they are "
            "the binding constraint.",
            "No FH mortality trial exists and none can ethically be run.",
            "No untreated age-specific hazard in a molecularly confirmed "
            "cohort: untreated cohorts predate molecular diagnosis and "
            "molecular cohorts are statin-treated.",
            "PCSK9 inhibitor class-level mortality is NULL: all-cause OR "
            "0.94 (0.84-1.04), cardiovascular 0.97 (0.86-1.09).",
            "No source compares genetically diagnosed against "
            "phenotypically managed patients concurrently.",
        ),
        forces_refusal_if="acute case fatality and post-event mortality "
                          "remain NOT_FOUND. Then ΔLY is withheld and the "
                          "model falls back to a fixed-horizon "
                          "morbidity-only ΔQALY with mortality held equal "
                          "across arms, stated as an assumption.",
        recommendation="SELECT — cardiovascular archetype",
        notes=("Its incremental genomic value sits mostly in CASCADE "
               "detection of relatives who would never have been tested, "
               "plus the 18% the lipid panel misclassifies — not in "
               "treatment intensification of the index case, who would be "
               "treated on phenotype anyway.",)),
)


SELECTED = ("dpyd_fluoropyrimidine", "brca1", "fh_ldlr_apob_pcsk9")

#: B23. Ranked on evidence readiness, architecture value, and how much
#: unresolved infrastructure each depends on.
IMPLEMENTATION_ORDER = (
    ("brca1",
     "FIRST. It is the only candidate with a gene-specific mortality "
     "hazard ratio estimated with immortal-time handling, so it exercises "
     "the survival engine on evidence rather than on a composition. Its "
     "one blocking gap -- paywalled age bands -- is a procurement task "
     "with a known target, not a research program. Building it first "
     "also proves the state-transition and competing-mortality machinery "
     "that the cardiovascular archetype will reuse."),
    ("dpyd_fluoropyrimidine",
     "SECOND. Structurally the simplest, with a US payer lifetime "
     "evaluation to benchmark against, so it is cheap once the core "
     "exists. It is second rather than first because its entire "
     "mortality transition is a composition and it should be built "
     "against machinery already validated on direct evidence -- "
     "otherwise a bug in the survival engine and an artifact of the "
     "composition would be indistinguishable."),
    ("fh_ldlr_apob_pcsk9",
     "THIRD. The most demanding structure -- recurrent events, post-event "
     "states, competing cardiovascular causes -- and the one whose "
     "binding evidence gap is furthest from resolution, since acute case "
     "fatality and post-event excess mortality were both NOT_FOUND and "
     "will likely require non-PMID gray literature. Attempting it first "
     "would mean debugging the hardest structure against the weakest "
     "parameters."),
)


def candidate(cid: str) -> Candidate:
    for c in CANDIDATES:
        if c.candidate_id == cid:
            return c
    raise KeyError(cid)


def selected() -> tuple[Candidate, ...]:
    return tuple(candidate(c) for c in SELECTED)


def audit() -> dict:
    from collections import Counter
    return {
        "candidates": len(CANDIDATES),
        "by_class": dict(Counter(c.klass for c in CANDIDATES)),
        "selected": {c.klass: c.candidate_id for c in selected()},
        "mortality_classes": {c.candidate_id: c.mortality_class.value
                              for c in CANDIDATES},
        "implementation_order": [cid for cid, _ in IMPLEMENTATION_ORDER],
        "distinct_model_types": sorted(
            {c.expected_model_type.split(" with")[0].split(" if")[0]
             for c in selected()}),
    }
