# `risk/`

> **Disclaimer.** For Research Use Only — Not for Clinical Decision-Making. Research-grade software, not clinically validated. Nothing here is medical advice: take any result to a practicing physician or a certified genetic counselor or clinical geneticist before acting on it. Provided as is and used at your own risk; the author accepts no liability for decisions made from these results (see LICENSE Sections 18–19). See [DISCLAIMER.md](../DISCLAIMER.md) and [LICENSE](../LICENSE) Sections 18–20.

Variants and quantitative genetics: ClinVar pathogenic and likely-pathogenic variants, carrier status, polygenic scores and PGS Catalog panels, PheWAS, novel-variant predictors, gene detection.

| | |
|---|---|
| Layer | L1 analysis (see `ARCHITECTURE.md`) |
| May import | `core` only. |
| Start with | `clinical_variants.py`, `carrier.py`, `prs.py` (polygenic tiers: High >= 95th percentile, Elevated 80th to <95th), `pgs_catalog.py`, `phewas.py`, `gene_detection/` |

## Modules

<!-- BEGIN GENERATED: module table -->

61 modules. Status comes from `validation/production_reachability.json`; regenerate after any move.

| Module | Lines | Runs in | What it does (first docstring line) |
|---|---:|---|---|
| `acmg_sf.py` | 129 | production | The ACMG Secondary Findings gene list, version 3.3: the one copy of it (2026-11-23, lane B, B7). |
| `acmg_structural.py` | 86 | production | What a provider's structural-variant calls say about the ACMG SF genes, for the clinical-variants page (G3 H-08, 2026-12-03). |
| `allergy_genetics.py` | 814 | production | Allergies and hypersensitivity genetics: a deterministic reading of a genome against an evidence registry. |
| `array_ppv.py` | 217 | production | What a genotyping array's POSITIVE result is worth for a rare variant, as one study measured it (route 05, lane B, B18, 2026-11-24). |
| `carrier.py` | 819 | production | Carrier Status & Pathogenic-Variant Detection |
| `carrier_clinical.py` | 1,764 | production | Two layers: what a variant IS, and what it MEANS in a given context. |
| `chip_interpret.py` | 48 | production | What the clonal-hematopoiesis scan means, and, as carefully, what it cannot see. 2026-11-07. |
| `clinical_variants.py` | 1,074 | production | Clinical Variants — Phase 2 rare/pathogenic-variant interpretation (WGS/VCF) |
| `clinvar_condition_names.py` | 62 | production | The condition name a ClinVar finding prints (RC7 H-06). |
| `clinvar_gene_attribution.py` | 215 | production | Which of a ClinVar variant's listed genes it is ON (ledger E-409, severity S0; 2026-11-26; revised the same day after the independent review |
| `clinvar_refresh.py` | 131 | tests only | The scheduled ClinVar refresh, and a re-check of every saved run after it. |
| `contracts.py` | 124 | production | The shapes of the `risk` results that later pipeline stages read: the carrier screen and the ClinVar variants. |
| `effect_size_sources.py` | 39 | production | The PubMed record behind each polygenic panel's and each PheWAS trait's typed effect sizes (E-426, review round R8-10, 2026-11-28). |
| `family_planning.py` | 988 | production | Family Planning / Carrier Report |
| `finding_adapters.py` | 154 | tools only | Production routes -> `ResolvedGenomicFinding`. |
| `gene_detection/clingen_validity.py` | 43 | production | ClinGen gene-disease validity for each gene of a gene-detection condition, from the committed sync (`data/clingen/gene_validity.json`, built |
| `gene_detection/clinvar_snapshot.py` | 140 | production | Vendored per-gene ClinVar snapshots (data/gene_detection/clinvar/<GENE>.tsv.gz). |
| `gene_detection/condition_costs.py` | 65 | production | The US cost a gene-detection condition carries (RC7 D-A-208: the project's rule, everything has a cost: a US price, else a converted |
| `gene_detection/detect.py` | 1,127 | production | Gene-detection screen: every small variant a VCF carries inside a condition's gene(s), named, classified and flagged. |
| `gene_detection/seq.py` | 133 | production | Sequence primitives for gene-level variant naming. Pure functions, no I/O. |
| `gene_detection/sv.py` | 136 | production | What a provider's copy-number and structural-variant calls say about a screened gene. |
| `gene_detection/transcript.py` | 531 | production | One transcript: where a variant sits and what it does. HGVS names, consequence class, exon/intron position. |
| `gene_detection/validate.py` | 81 | tools only | External-truth validation of a gene's annotator and snapshot against ClinVar's own names and consequences. |
| `gene_rare_variants.py` | 279 | production | Rare variants inside the Neurodevelopment section's genes (D28, 2026-11-26): listed one by one, research only, never added up. |
| `genomic_statistics.py` | 446 | production | Genomic Statistics — quantitative-genetics rigor beneath the economics |
| `grch37_lift.py` | 140 | production | Move a GRCh37 allele inside one of the Neurodevelopment section's 38 genes to GRCh38, and check its reference base there (D28b, 2026-11-27). |
| `hard_gene_readings.py` | 232 | production | The three hard-gene readings from the reads (GBA1/GBAP1, HBA2/HBA1, PMS2/PMS2CL), interpreted for the report and the payload. P1.3, 2026-11- |
| `hard_regions.py` | 68 | production | Hard-to-map regions of the reference: low mappability and segmental duplications (RC7 D-A-203). |
| `inheritance_modes.py` | 90 | production | Each gene's inheritance modes from ClinGen, and which mode a P/LP finding's own ClinVar condition names (RC7 D-A-204, D-A-312). |
| `intelligence_markers.py` | 462 | production | The "Biological intelligence markers" section: the project's 38 genes, what each does, and what this file shows. |
| `karyotype_finding.py` | 49 | production | The finding for a sex-chromosome constitution that is not XX or XY (RC9, 2026-12-04). |
| `keratoconus_risk.py` | 110 | production | Keratoconus lifetime risk from a polygenic-score percentile: the liability model, calibrated to the published |
| `mendelian_randomization.py` | 723 | production | Mendelian Randomization Inference |
| `mito_interpret.py` | 171 | production | What the mitochondrial scan means: curated pathogenic variants with their heteroplasmy, the aminoglycoside (MT-RNR1) pharmacogenomic result, |
| `novel_variants.py` | 1,271 | production | Novel / Rare-Variant Computational Screening — Phase 3 (WGS/VCF) |
| `pediatric_registry.py` | 178 | production | Validate data/pediatric_registry/registry.json (the engine reads it through `econ.parameters.pediatric_registry_values`). |
| `pgs_cancers.py` | 126 | production | The RC8 batch 2 cancer scores: one registry entry per condition (2026-12-03). Data only; `risk/pgs_catalog.py` merges `CANCER_CONDITIONS` in |
| `pgs_cardiometabolic.py` | 156 | production | The RC8 batch 1 cardiometabolic and liver scores: one registry entry per condition (2026-12-03). Data plus one calculation; `risk/pgs_catalo |
| `pgs_catalog.py` | 1,485 | production | Expanded Polygenic Risk Scores via PGS Catalog |
| `pgs_grch37_reference.py` | 196 | production | The GRCh37 reference bases read through each score variant's GRCh38 position, vectorized (E-884, 2026-12-06). |
| `pgs_packed.py` | 170 | production | A scoring file held as packed arrays, not as a dict per variant (S1, 2026-12-07: peak memory of the expanded-PGS stage). |
| `pgs_quality.py` | 258 | production | Checks on a PGS Catalog score's identity and trust, kept apart from the scorer (risk/pgs_catalog.py) for size (RC7, 2026-12-02). |
| `phewas.py` | 708 | production | Phenome-Wide Trait Prediction (PheWAS-style) |
| `polygenic_traits.py` | 417 | production | Trait Genetics — honest genotype-level trait reporting |
| `predictor_coverage.py` | 256 | production | The positions a tabix-indexed predictor table holds rows for, kept as sorted runs, so the novel-variant screen skips the table for a positio |
| `prs.py` | 629 | production | Polygenic / Curated-Variant Risk Scores |
| `prs_ancestry.py` | 178 | production | Place the CAD polygenic z-score against the person's own ancestry group (A19, 2026-11-24; review B1, step 3). |
| `prs_calibration.py` | 216 | production | Ancestry calibration of a polygenic score's percentile: rank the person among the reference people closest to them in ancestry (X1, 2026-11- |
| `read_findings.py` | 26 | production | All the read-level scans of one run, interpreted together for the report, the payload and the economics. 2026-11-07. |
| `reanalysis.py` | 535 | production | Reanalysis: a past run's saved ClinVar snapshot re-checked against the current ClinVar release, without the genome. |
| `reanalysis_service.py` | 266 | tests only | The weekly re-analysis service: a sweep over the saved runs on this machine, and a "what changed" page for each (route 04, lane B, B19, 2026 |
| `repeat_interpret.py` | 103 | production | What the repeat scan means: each locus's repeat count against its sourced rule, in plain language. 2026-11-07. |
| `reproductive.py` | 206 | production | Reproductive Genetics Simulator |
| `roh.py` | 629 | production | Runs of Homozygosity (ROH) Analysis |
| `roh_hmm.py` | 233 | production | Runs of homozygosity for a sequence callset: its genotypes at a fixed marker backbone, read by the bcftools roh hidden Markov model |
| `score_distribution.py` | 92 | production | The exact distribution of a weighted-dosage score under a panel's own model, and where a score falls in it. 2026-11-25 (ledger E-103; measur |
| `single_variant_calls.py` | 109 | production | One call per genotype for the single-variant traits that more than one section reads (D-A-508, 2026-12-03). |
| `structural_cards.py` | 114 | production | Cards for the whole-gene deletions counted from read depth: CYP2A6 *4, UGT2B17, GSTM1 and GSTT1 (E-850, 2026-12-05). |
| `tnrc18_marker.py` | 208 | production | TNRC18 rs117910193 marker lookup  (novelty / "for fun" feature) |
| `traits.py` | 885 | production | Trait Predictions |
| `variant_watch.py` | 837 | production | Variant watch: what a genome was checked for, and what changed when ClinVar did. |

<!-- END GENERATED: module table -->
