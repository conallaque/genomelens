# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The report's non-clinical "for fun" gene panels, apart from the clinical phenotyping that reads them.

Held here rather than in `pgx.core` because the two are different claims: `pgx.core.GENES` is CPIC-grade
pharmacogenomics, while these panels mix HGNC-approved genes with informal symbols and correspond to no
validated clinical finding. `pgx.core` re-exports the constant, so `pgx.core.NOVELTY_PANELS` still resolves
and `analyze_novelty_panels`, which applies the identity gate to it, is unchanged (E-455).
"""
from __future__ import annotations

# ─── Novelty / exploratory gene panels (non-clinical) ────────────────────────
#
# These panels are presented in the report for curiosity only. They mix
# real HGNC-approved genes with informal/non-standard symbols that do not
# correspond to validated clinical findings. They MUST be rendered with a
# clear "non-clinical / for fun" disclaimer and never feed into actionable
# recommendations.
#
NOVELTY_PANELS: list[dict] = [
    {
        "section": "Electro-Biological Sensitivity",
        "description": "Genetic factors affecting electrical/neurological sensitivity.",
        "genes": [
            {"gene": "ASMT",  "rsid": "rs4446909",
             "note": "Melatonin biosynthesis; promoter variation has been studied in circadian phenotypes."},
            {"gene": "NOS3",  "rsid": "rs1799983",
             "note": "Endothelial nitric oxide synthase; G894T (Glu298Asp) tweaks NO signaling."},
            {"gene": "COMT",  "rsid": "rs4680",
             "note": "Val158Met; intermediate dopamine clearance in heterozygotes (one Val158 \"warrior\" copy, one Met158 \"worrier\" copy)."},
            {"gene": "BDNF",  "rsid": "rs6265",
             "note": "Val66Met; major-allele homozygotes show standard activity-dependent BDNF secretion and neuroplasticity."},
            {"gene": "CACNA1C", "rsid": "rs1006737",
             "note": "Voltage-gated L-type calcium channel (Cav1.2); most-studied neuropsychiatric variant."},
            {"gene": "HTR2A", "rsid": "rs6313",
             "note": "Serotonin 2A receptor; T102C variant, major-allele homozygotes have baseline signaling."},
            {"gene": "CRHR2", "rsid": "rs2190242",
             "note": "Corticotropin-releasing hormone receptor 2; stress-axis receptor involved in HPA-axis regulation and autonomic response. rs2190242 is intronic; in 491 trauma-exposed veterans and partners it was associated with lower PTSD risk and severity, an effect confined to women (Wolf 2013, PMID 24123648). Candidate-gene evidence, not replicated genome-wide."},
            {"gene": "ISCA1", "rsid": "rs1059144",
             "note": "Iron-sulfur cluster assembly 1; mitochondrial Fe-S cluster biogenesis and electron transport chain function. rs1059144 is in the 3' UTR and reached genome-wide significance for cerebral cortical thickness in UK Biobank MRI analyses (Shadrin 2021, PMID 34560273; van der Meer 2021, PMID 34910505). No study links it to electromagnetic sensitivity."},
        ],
    },
    {
        "section": "Photic / Circadian Sensitivity",
        "description": "Serotonin-melatonin biosynthesis and retinal transcription factors influencing light/circadian response.",
        "genes": [
            {"gene": "AANAT", "rsid": "rs3760138",
             "note": "Aralkylamine N-acetyltransferase; rate-limiting enzyme in melatonin biosynthesis. rs3760138 is a promoter variant associated with major depression in 445 cases and 440 controls (Soria 2010, PMID 20459461); a 1,006-person Chinese study found no association (Peng 2026, PMID 41789583)."},
            {"gene": "ASMT",  "rsid": "rs5989681",
             "note": "Acetylserotonin O-methyltransferase; final step of melatonin biosynthesis. rs5989681 is the second promoter variant of the rs4446909 haplotype; the studies that report lower ASMT transcript levels genotyped the pair together, so it is not independent evidence (Melke 2008, PMID 17505466; Gałecki 2010, PMID 20433639)."},
            {"gene": "TPH1",  "rsid": "rs1800532",
             "note": "Tryptophan hydroxylase 1; rate-limiting enzyme for peripheral serotonin synthesis. Major-allele homozygotes have baseline activity."},
            {"gene": "DDC",   "rsid": "rs921451",
             "note": "DOPA decarboxylase (AADC); catalyzes 5-HTP→serotonin and L-DOPA→dopamine."},
            {"gene": "CRX",   "rsid": "rs61748438",
             "note": "Cone-rod homeobox transcription factor; photoreceptor differentiation and maintenance. rs61748438 is a rare missense variant (about 0.2% allele frequency), classed benign or likely benign by most ClinVar submitters; it was associated with refractive error in a UK Biobank exome study of 51,624 adults (Guggenheim 2022, PMID 35022715). Most people carry no copy."},
            {"gene": "OTX2",  "rsid": "rs1123285",
             "note": "Orthodenticle homeobox 2; transcription factor required for retinal and brain development. rs1123285 is intronic; its genome-wide associations are with alcohol intake (Liu 2019, PMID 30643251; Saunders 2022, PMID 36477530) and educational attainment (Lee 2018, PMID 30038396), not with light or circadian traits."},
            {"gene": "PAX6",  "rsid": "rs644242",
             "note": "Paired box 6; master regulator transcription factor for eye and neural development. rs644242 is the most replicated PAX6 myopia variant: associated with high myopia in 1,307 Japanese cases (Miyake 2012, PMID 23213273) and, in a Hong Kong meta-analysis, with extreme but not lower-grade myopia (OR 1.27; Tang 2018, PMID 29436400)."},
        ],
    },
    {
        "section": "Pressure Sensitivity",
        "description": "Genetic factors affecting blood pressure and vascular response.",
        "genes": [
            {"gene": "MTHFR",  "rsid": "rs1801133",
             "note": "C677T; T allele reduces enzyme activity → mild homocysteine elevation."},
            {"gene": "PPARA",  "rsid": "rs1800206",
             "note": "L162V; V allele linked to altered lipid handling and vascular response."},
        ],
    },
]
