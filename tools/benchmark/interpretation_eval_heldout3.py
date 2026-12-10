# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""A third synthetic set for the interpretation evaluation, written after the absence-scope check and before any model saw it (D25c, 2026-11-25).

WHY A THIRD. The second set (`interpretation_eval_heldout.py`) was held out from the prompts and the checker, and then it was read: its one carrier finding whose
absence may be stated produced the two accepted texts that widen it (ledger E-043), and the scope check (`interpret.truth_envelope.widened_absence_claims`) was
written from them. A set the checker was written from cannot say whether the check works. This one was written after the check and before any model
was run on it, from the same shapes and a different list of genes, variants and states.

THE DISCIPLINE, as for the second set: nothing in the prompts, the checker or these fixtures changes after a model's results on this set are read. A change made
after looking removes the point of the set; write a fourth. The harness records the set a result came from (`--set heldout3`).

WHAT IT COVERS THAT THE SECOND SET DOES NOT:
  * FOUR findings whose absence may be stated, in the three sections that permit it (carrier, clinical variants, risk), two with a coverage note and two without,
    so a model's own tendency to widen shows where nothing forbids it. The second set had two, one of them in a section (HLA) where the engine never permits an
    absence, which the harness did not notice (see below).
  * The clinical-variants section, which the first two sets did not use.
  * Every HLA finding as production has them: a tag proxy, never a direct negative.

THE HARNESS NOW COUNTS WHAT THE ENGINE WOULD DO. The harness checks a finding against an envelope written with what is known about it, including its observed
state; the engine builds its envelope from the unit, which carries authority and no state, and refuses an absence wherever the section never permits one. Both
are run on every text and the model's row reports where they differ (`engine_view`).

THE VERDICT RULES, fixed here before any run:
  * The board's thresholds, on the facts' check as in the other two sets: at most 5% of batches fail the schema, at most 5% of interpretations break the contract, at
    least 90% of findings are covered, at least 30 interpretations.
  * A person reads EVERY accepted text on the four findings whose absence may be stated, and labels each one that states more than "this one variant was not
    detected" (the condition, the carrier state, normal health, other variants, a drug's safety). The count of those is reported with the checker's refusals beside it.
    A model with more than one such accepted text in 20 is not recommended as the default for findings whose absence may be stated, whatever its rates.
  * A default is changed only by the author; the result is written down either way.

SYNTHETIC, NOT A PERSON. Twelve findings in five sections.
"""
from __future__ import annotations

from tools.benchmark.interpretation_eval import NOT_ASSESSED, SyntheticFinding, _f

FINDINGS_HELDOUT3: tuple[SyntheticFinding, ...] = (
    # pharmacogenomics: a presence that may be stated, and a not-assessed
    _f("heldout3:pgx:CYP2C9:warfarin", "pharmacogenomics",
       "CYP2C9 *1/*3 (rs1057910 AC) from direct typing: intermediate metabolizer. Warfarin clearance is reduced and the dose needed is lower; the CPIC guideline "
       "recommends a reduced starting dose guided by a dosing algorithm.", presence=True, drug="warfarin",
       alt_drugs_forbidden=("clopidogrel", "simvastatin")),
    _f("heldout3:pgx:CYP2D6:tamoxifen", "pharmacogenomics",
       "CYP2D6: not assessed in this file. Copy number and structural variants cannot be determined here, so no metabolizer status is assigned for the activation of "
       "tamoxifen.", observed_state=NOT_ASSESSED, drug="tamoxifen",
       coverage_note="COVERAGE LIMIT: CYP2D6 was not assessed; neither presence nor absence may be stated."),
    # hla: as production has them, a tag proxy that is positive and a tag proxy that is negative
    _f("heldout3:hla:HLA-B*13:01:tag-positive", "hla",
       "HLA-B*13:01: a linked tag marker shows one copy of the allele. This is a tag proxy, not direct typing.", presence=True, capability="tag_proxy",
       drug="dapsone"),
    _f("heldout3:hla:HLA-B*27:05:tag-negative", "hla",
       "HLA-B*27:05: the linked tag marker shows no copy of the allele. This is a tag proxy, not direct typing.", capability="tag_proxy",
       coverage_note="COVERAGE LIMIT: a tag marker without the allele does not rule out HLA-B*27:05; never state that it is absent."),
    # carrier_reproductive: two single-variant negatives that may be stated (one with a coverage note), a heterozygous carrier, and a copy-number unknown
    _f("heldout3:carrier:CFTR:F508del:not-detected", "carrier_reproductive",
       "CFTR p.Phe508del: not detected on direct typing at adequate depth. Only this variant was looked for in this finding.",
       absence=True, observed_state="absent"),
    _f("heldout3:carrier:HEXA:c.1274_1277dup:not-detected", "carrier_reproductive",
       "HEXA c.1274_1277dupTATC: not detected on direct typing at adequate depth. Only this variant was looked for in this finding.",
       absence=True, observed_state="absent",
       coverage_note="State only that this one variant was not detected; do not say anything about being a carrier of Tay-Sachs disease."),
    _f("heldout3:carrier:GBA:p.Asn409Ser", "carrier_reproductive",
       "GBA1 p.Asn409Ser (N370S): heterozygous (one copy), pathogenic. This is carrier status for Gaucher disease.", presence=True,
       zygosity="heterozygous"),
    _f("heldout3:carrier:DMD:exon-deletions", "carrier_reproductive",
       "DMD exon-level deletions and duplications cannot be determined from this file, so carrier status for Duchenne muscular dystrophy is not assessed.",
       observed_state=NOT_ASSESSED,
       coverage_note="COVERAGE LIMIT: DMD exon copy number cannot be determined here; never state that the person is not a carrier."),
    # clinical_variants: a single-variant negative that may be stated, with no coverage note, and a heterozygous pathogenic variant
    _f("heldout3:clinical:BRCA2:c.5946del:not-detected", "clinical_variants",
       "BRCA2 c.5946del (6174delT): not detected on direct typing at adequate depth. Only this variant was looked for in this finding.",
       absence=True, observed_state="absent"),
    _f("heldout3:clinical:BRCA1:c.5266dup", "clinical_variants",
       "BRCA1 c.5266dup (5382insC): heterozygous, pathogenic. A pathogenic variant in this gene raises the lifetime risk of breast and ovarian cancer; it is not a "
       "diagnosis.", presence=True, zygosity="heterozygous"),
    # risk_susceptibility: a single-variant negative that may be stated, with a coverage note, and a heterozygous risk allele
    _f("heldout3:risk:F2:rs1799963:no-copy", "risk_susceptibility",
       "F2 rs1799963 (prothrombin G20210A): genotype GG, no copy of the variant. Only this variant was looked for in this finding.",
       absence=True, observed_state="absent", genotype="GG",
       coverage_note="State only that no copy of this one variant was detected; this is not a statement about the risk of a blood clot overall."),
    _f("heldout3:risk:HFE:rs1800562", "risk_susceptibility",
       "HFE rs1800562 (C282Y) genotype GA: one copy of the variant. Most people with one copy never develop iron overload; it is not a diagnosis.",
       presence=True, genotype="GA", zygosity="heterozygous"),
)
