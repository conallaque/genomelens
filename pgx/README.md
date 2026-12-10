# `pgx/`

> **Disclaimer.** For Research Use Only — Not for Clinical Decision-Making. Research-grade software, not clinically validated. Nothing here is medical advice: take any result to a practicing physician or a certified genetic counselor or clinical geneticist before acting on it. Provided as is and used at your own risk; the author accepts no liability for decisions made from these results (see LICENSE Sections 18–19). See [DISCLAIMER.md](../DISCLAIMER.md) and [LICENSE](../LICENSE) Sections 18–20.

Pharmacogenomics: CPIC/DPWG star-allele calling and phenotypes, medication review, PharmGKB/ClinPGx annotations, the top-drugs screen, HLA.

| | |
|---|---|
| Layer | L1 analysis (see `ARCHITECTURE.md`) |
| May import | `core` only. |
| Start with | `core.py` (calling), `medications.py`, `top_drugs.py`, `pharmgkb.py`, `dpyd.py` |

## Modules

<!-- BEGIN GENERATED: module table -->

22 modules. Status comes from `validation/production_reachability.json`; regenerate after any move.

| Module | Lines | Runs in | What it does (first docstring line) |
|---|---:|---|---|
| `contracts.py` | 72 | production | The shapes of the `pgx` results that later pipeline stages read: the drug-gene calls, HLA and compound interactions. |
| `core.py` | 1,502 | production | Pharmacogenomic Phenotyping (CPIC-style) |
| `cpic_rules.py` | 130 | production | Diplotype rules CPIC states that a per-SNP activity sum cannot reproduce (E-336, E-455; 2026-11-30). |
| `cpic_tables.py` | 204 | production | CPIC's own diplotype-to-phenotype answers, read rather than re-derived (item P1.2, 2026-11-30). |
| `cyp2d6_reads.py` | 165 | production | A CYP2D6 diplotype called from the reads (core/cyp2d6_cyrius.py) turned into the PGx gene result. 2026-10-20. |
| `definition_calls.py` | 949 | production | Named diplotypes for the PGx card genes from CPIC's own allele definitions, read at every defining position (lane B (2), 2026-12-04, ledger  |
| `dpyd.py` | 336 | production | DPYD: identity repaired first, economics only afterwards. |
| `drug_phenotypes.py` | 390 | production | Phenotype calls for the CPIC genes the report types markers for but never phenotyped: G6PD, CYP2B6, NAT2, ABCG2 (RC7 D-A-308, "Wire them in" |
| `extra_genes.py` | 92 | production | Drug genes CPIC defines alleles for that the PGx card does not score, called from the callset (lane A, E-842 onward, 2026-12-04). |
| `frequencies.py` | 214 | production | Two PGx values the program used to withhold, now calculated from published frequencies (the project's rule of 2026-11-29: show a calculated |
| `hla.py` | 544 | production | HLA Imputation via Tag SNPs |
| `hla_direct.py` | 35 | production | The HLA-B*57:01 call on the PGx card, answered by a direct typing when one covers it (RC7 D-A-304, "Wire them in", 2026-12-02). |
| `hla_drug_rows.py` | 95 | production | The HLA drug-gene calls the reads give, row by row (RC9, 2026-12-05; exceed-plan item 2; the project's "Wire them in" ruling and the coordin |
| `interactions.py` | 610 | production | Compound Heterozygosity & Gene-Gene Risk Amplification |
| `medications.py` | 327 | production | Medication Lookup |
| `mt_rnr1.py` | 115 | production | MT-RNR1 and aminoglycosides: CPIC's phenotype called from the callset's mitochondrial contig (E-840, 2026-12-04). |
| `novelty_panels.py` | 74 | production | The report's non-clinical "for fun" gene panels, apart from the clinical phenotyping that reads them. |
| `pair_estimate.py` | 249 | production | The most likely allele pair, named when the genome's own evidence leaves several (project, 2026-12-05: "okay add guessing rule"; ledger E-90 |
| `pharmgkb.py` | 203 | production | PharmGKB / ClinPGx clinical-variant annotations. |
| `simulation.py` | 220 | production | Quantitative Pharmacogenomic Simulation |
| `state.py` | 441 | production | Pharmacogenomic state: alleles -> haplotype -> phenotype -> drug action. |
| `top_drugs.py` | 260 | production | Screen the most-commonly-prescribed medications against this genome. |

<!-- END GENERATED: module table -->
