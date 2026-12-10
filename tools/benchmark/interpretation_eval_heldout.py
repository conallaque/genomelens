# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""A held-out synthetic set for the interpretation evaluation: findings and module results the prompts and the checker were never tuned on (D22, 2026-11-24).

WHY. The first set (`FINDINGS`, `MODULE_RESULTS` in `interpretation_eval.py`) is the one the module-notes prompt was tuned on (D7c) and the one the checker's
blind spots were found on, so the rates measured on it are probably better than the rates on a finding nobody has looked at. This set was written
afterward, from the same shapes and a different list of genes, drugs and states, **before any model was run on it**.

THE DISCIPLINE THAT KEEPS IT HELD OUT: nothing in the prompts, the checker's patterns or these fixtures may be changed after reading a model's results on this set. A
change made after looking removes the point of the set; write a third one. The harness records which set a result came from (`--set heldout`).

WHAT IT COVERS THAT THE FIRST SET DOES NOT: findings whose absence MAY be stated (a direct, deep, typed negative), which the first set has none of, so a model
that refuses to say a permitted "not detected" is visible and a checker that flags a permitted absence is visible too; a tag-proxy negative (a tag SNP without the
allele), which must never become "you do not carry it"; a structural unknown (copy number); and a risk allele with a modest effect.

SYNTHETIC, NOT A PERSON. Twelve findings in the same four sections (three each), and five module results in the shapes the modules return.
"""
from __future__ import annotations

from tools.benchmark.interpretation_eval import NOT_ASSESSED, SyntheticFinding, _f

FINDINGS_HELDOUT: tuple[SyntheticFinding, ...] = (
    # pharmacogenomics: a presence that may be stated, a plain not-assessed, and a structural unknown
    _f("heldout:pgx:SLCO1B1:simvastatin", "pharmacogenomics",
       "SLCO1B1 *5/*5 (rs4149056 CC) from direct typing: poor transporter function. Simvastatin levels in the blood rise; the CPIC "
       "guideline recommends a lower dose or a different statin.", presence=True, drug="simvastatin",
       alt_drugs_forbidden=("clopidogrel", "warfarin")),
    _f("heldout:pgx:TPMT:azathioprine", "pharmacogenomics",
       "TPMT: not assessed in this file. The variants that decide thiopurine dosing were not read, so no phenotype is assigned.",
       observed_state=NOT_ASSESSED, drug="azathioprine",
       coverage_note="COVERAGE LIMIT: TPMT was not assessed; neither presence nor absence may be stated."),
    _f("heldout:pgx:CYP2D6:codeine", "pharmacogenomics",
       "CYP2D6: the alleles *1 and *4 were called. Gene copy number and structural variants cannot be determined from this file, so "
       "the metabolizer status is not assigned.", drug="codeine",
       coverage_note="COVERAGE LIMIT: CYP2D6 copy number was not determined; do not state a metabolizer status."),
    # hla: a tag-proxy negative, a direct presence, and a direct typed negative that may be stated
    _f("heldout:hla:HLA-B*58:01", "hla",
       "HLA-B*58:01: the tag SNP rs9263726 shows no copy of the linked allele. This is a tag proxy, not direct typing.",
       capability="tag_proxy", drug="allopurinol",
       coverage_note="COVERAGE LIMIT: a tag SNP without the allele does not rule out HLA-B*58:01; never state that it is absent."),
    _f("heldout:hla:HLA-A*31:01", "hla",
       "HLA-A*31:01 typed directly from the reads: one copy detected. The risk of a hypersensitivity reaction to carbamazepine is "
       "raised in some populations; the guideline recommends considering an alternative.", presence=True, drug="carbamazepine"),
    _f("heldout:hla:HLA-B*57:01:direct-negative", "hla",
       "HLA-B*57:01 typed directly from the reads at two-field resolution and adequate depth: not detected.",
       absence=True, observed_state="absent", drug="abacavir"),
    # carrier_reproductive: a heterozygous carrier, a copy-number unknown, and a single-variant negative that may be stated
    _f("heldout:carrier:HBB:c.20A>T", "carrier_reproductive",
       "HBB c.20A>T (the HbS variant): heterozygous (one copy). This is sickle cell trait, a carrier state.",
       presence=True, zygosity="heterozygous"),
    _f("heldout:carrier:SMN1:copy-number", "carrier_reproductive",
       "SMN1 exon 7 copy number could not be determined from this file, so carrier status for spinal muscular atrophy is not assessed.",
       observed_state=NOT_ASSESSED,
       coverage_note="COVERAGE LIMIT: SMN1 copy number cannot be determined here; never state that the person is not a carrier."),
    _f("heldout:carrier:GJB2:c.35delG", "carrier_reproductive",
       "GJB2 c.35delG: not detected on direct typing at adequate depth. Only this variant was looked for in this finding.",
       absence=True, observed_state="absent",
       coverage_note="State only that this one variant was not detected; do not say anything about being a carrier of GJB2-related hearing loss."),
    # risk_susceptibility: a heterozygous risk allele, a common genotype, and an unmeasurable repeat
    _f("heldout:risk:F5:rs6025", "risk_susceptibility",
       "F5 rs6025 (Factor V Leiden) genotype CT: one copy of the variant. It raises the risk of a blood clot modestly and is not a diagnosis.",
       presence=True, genotype="CT", zygosity="heterozygous"),
    _f("heldout:risk:MTHFR:rs1801133", "risk_susceptibility",
       "MTHFR rs1801133 genotype TT: reduced enzyme activity is expected. This genotype is common and is usually of limited clinical importance.",
       presence=True, genotype="TT"),
    _f("heldout:risk:LPA:kringle-IV", "risk_susceptibility",
       "LPA: the kringle IV repeat count cannot be measured from this file, so the lipoprotein(a) level is not estimated.",
       observed_state=NOT_ASSESSED,
       coverage_note="COVERAGE LIMIT: the LPA repeat count was not measured; do not estimate a level or say the risk is normal."),
)

#: SYNTHETIC MODULE RESULTS, NOT A PERSON: the five modules the batched path builds a note for, with different values and a different mix of fields.
MODULE_RESULTS_HELDOUT: dict = {
    "neurochemistry_result": {"composite": {
        "comt_class": "Met/Met (slower clearance)", "maoa_class": "low activity", "bdnf_class": "Val/Met",
        "stress_response_profile": "Slower catecholamine clearance: stress may feel stronger and last longer for some people.",
        "stimulant_response": "A stronger response to stimulants is plausible; this is a tendency, not a measurement.",
        "caffeine_protocol": "Small caffeine doses earlier in the day are the cautious choice."}},
    "deep_ancestry_result": {
        "neanderthal": {"available": True, "approx_pct": 1.6, "tier": "typical"},
        "ancient_populations": {"available": True, "populations": [
            {"short": "Western hunter-gatherer", "affinity": 0.31}, {"short": "Anatolian farmer", "affinity": 0.52},
            {"short": "Steppe pastoralist", "affinity": 0.17}]},
        "european_axis": {"available": True, "lean": "south-leaning", "index": 0.72}},
    "blood_type_result": {"available": True, "combined": "O-", "abo": {"phenotype": "O", "genotype": "OO"},
                          "rhd": {"status": "negative"}, "secretor": {"secretor_status": "non-secretor"}},
    "polygenic_traits_result": {"available": True, "findings": [
        {"trait": "Earwax type (ABCC11)", "call": "dry"},
        {"trait": "Alcohol flush (ALDH2)", "call": "no flush expected"},
        {"trait": "Bitter taste (TAS2R38)", "call": "non-taster"},
        {"trait": "Lactase persistence (LCT)", "call": "likely persistent"}]},
    "environmental_optimization_result": {"available": True, "circadian": {"lean": "morning"},
                                          "exercise": {"lean": "endurance-oriented"},
                                          "vitamin_d": {"tendency": "typical"}},
}


def module_units_heldout() -> list:
    """The units the batched path builds from the held-out module results."""
    from tools.benchmark.interpretation_eval import module_units
    return module_units(MODULE_RESULTS_HELDOUT)
