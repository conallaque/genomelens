# `tools/`

> **Disclaimer.** For Research Use Only — Not for Clinical Decision-Making. Research-grade software, not clinically validated. Nothing here is medical advice: take any result to a practicing physician or a certified genetic counselor or clinical geneticist before acting on it. Provided as is and used at your own risk; the author accepts no liability for decisions made from these results (see LICENSE Sections 18–19). See [DISCLAIMER.md](../DISCLAIMER.md) and [LICENSE](../LICENSE) Sections 18–20.

Standalone tools, grouped by purpose. List them with `python genomelens.py tools`; run one with
`python genomelens.py tool <group>.<name>`, `python -m tools.<group>.<name>`, or by its old name
(`python -m tools.<name>` and `python tools/<name>.py` still work: each old file is an alias of the moved tool).

| | |
|---|---|
| Layer | outside the product (see `ARCHITECTURE.md`) |
| May import | anything in the product. The product must not import `tools` (one exception, `tools.run.chat` for `--chat` mode, is listed in `ARCHITECTURE.md` section 5). `tools` must not import `tests`. |
| Start with | `dev/production_reachability.py`, `dev/privacy_guard.py` (the commit hook), `audit/econ_parity.py`, `run/chat.py` |

| Group | What it holds |
|---|---|
| `research/` | One-off research analyses and dossiers behind specific modeling decisions. |
| `benchmark/` | Benchmarks against public truth sets and published models. |
| `demo/` | Synthetic people, cohorts and demos (never a real person's data). |
| `builders/` | Builders and refreshers: regenerate the vendored data and registries under data/ from their sources. |
| `audit/` | Audits: measure and classify what the engine produces (coverage, ledgers, validation tables, PMIDs). |
| `release/` | Release and readiness: build the commercial and public trees, preflight a personal run. |
| `run/` | Utilities used alongside a run: chat, Q&A, FASTQ to BAM, lab PDFs. |
| `dev/` | Repository integrity and restructure tooling: ratchets, mutation gates, the privacy guard, reachability. |
| `compare.py`, `multi_person.py`, `cohort_simulator.py` | aliases of `report.compare`, `report.multi_person` and `econ.methods.cohort_simulator`, which run inside the product |

## Modules

<!-- BEGIN GENERATED: module table -->

251 modules. Status comes from `validation/production_reachability.json`; regenerate after any move. 82 more files are aliases left at old paths by the restructure (each names the module's new home in its first line) and are not listed.

| Module | Lines | Runs in | What it does (first docstring line) |
|---|---:|---|---|
| `audit/ai_contribution.py` | 215 | script (run directly) | AI-ENABLED vs DETERMINISTIC-ONLY: the AI contribution audit (closure pass, |
| `audit/audit_coordinate_quality.py` | 742 | script (run directly) | Classify every coordinate assertion in the repository against cached dbSNP truth. |
| `audit/audit_research_grade.py` | 100 | script (run directly) | Flag, for every condition, which inputs are missing for a research-grade calculation. Reads what the registry |
| `audit/classify_benefit_ids.py` | 231 | script (run directly) | Classify every benefit id this repository can produce. |
| `audit/classify_carrier_pathways.py` | 142 | script (run directly) | Classify every carrier clinical context by what it may contribute. |
| `audit/classify_ref_alt_swaps.py` | 304 | script (run directly) | Classify every REF_ALT_SWAPPED assertion into a semantic disposition. |
| `audit/coverage_frontier_v2.py` | 223 | script (run directly) | Economic coverage frontier, broken down by modality x mechanism x realization. |
| `audit/coverage_frontier_v3.py` | 272 | script (run directly) | Economic coverage frontier V3: genome x phenotype. |
| `audit/coverage_frontier_v4.py` | 325 | script (run directly) | Economic Frontier V4: four quantities, never confused. |
| `audit/coverage_frontier_v5.py` | 177 | script (run directly) | Economic Frontier V5, organized around ATTRIBUTION. |
| `audit/d15_ledger_audit.py` | 97 | script (run directly) | Phase 62 - the 36-pathway canonical credit ledger audit. |
| `audit/dependency_licences.py` | 83 | script (run directly) | List the license of every runtime dependency in requirements.txt. |
| `audit/econ_gates.py` | 189 | script (run directly) | §88–§96: the final economic gates, measured rather than asserted. |
| `audit/econ_large_values.py` | 134 | script (run directly) | §19: a ranked QA table of the largest modeled economic values. |
| `audit/econ_parity.py` | 1,214 | script (run directly) | Two-way parity between the canonical economic set and what is rendered. |
| `audit/economic_coverage_frontier.py` | 428 | script (run directly) | What fraction of the genome can produce a defensible economic pathway. |
| `audit/economic_numeric_coverage.py` | 117 | script (run directly) | Print numeric coverage for all 36 pathways, in three numbers. |
| `audit/economics_backlog.py` | 165 | script (run directly) | Freeze the 36-finding economics backlog as a durable artifact. |
| `audit/economics_dossier.py` | 420 | script (run directly) | The consolidated economics dossier: counts, grades, evidence, gaps. |
| `audit/portfolio_closure.py` | 120 | script (run directly) | Emit the 36-pathway closure matrix. |
| `audit/price_year_scan.py` | 80 | script (run directly) | Row-level price-year scan of a run's economics payloads (E-102, 2026-11-25). |
| `audit/reconcile_carrier_economics.py` | 129 | script (run directly) | Old vs new carrier economics, per finding, with a reason for every delta. |
| `audit/two_layer_reconciliation.py` | 227 | script (run directly) | The 36 rows with BOTH taxonomies printed side by side. |
| `audit/validation_matrix.py` | 94 | script (run directly) | Write the master validation table to `docs/evidence/`, with its counts by terminal status. |
| `audit/verify_pediatric_research.py` | 130 | script (run directly) | Verify the research behind the pediatric models against the cited PubMed abstracts. |
| `audit/verify_pmids.py` | 98 | script (run directly) | Check every PMID in the parameter registry against PubMed. |
| `benchmark/ancestry_pca_validation.py` | 157 | script (run directly) | Held-out test of the principal-component model of ancestry on the reference panel (X1, 2026-11-27). |
| `benchmark/batched_parity_gate.py` | 196 | script (run directly) | The gate the batched interpretation path must pass before it can become the default (D15, 2026-11-23). |
| `benchmark/heldout_compare.py` | 183 | script (run directly) | The local-model board on a held-out set, beside the set the prompts were tuned on (D22, 2026-11-24). |
| `benchmark/hg002_array.py` | 97 | script (run directly) | Read a consumer-array export at a restricted set of loci. |
| `benchmark/hg002_concordance.py` | 571 | script (run directly) | Current-HEAD GIAB truth-set concordance driver. |
| `benchmark/hg002_truth.py` | 162 | script (run directly) | Extract GIAB benchmark truth and truth-scope for GenomeLens's requested loci. |
| `benchmark/integration_benchmark.py` | 151 | script (run directly) | Machine-generated comparison of every integration convention. |
| `benchmark/interpretation_eval.py` | 672 | script (run directly) | How often a local model's interpretations break the contract, measured on synthetic findings. |
| `benchmark/interpretation_eval_heldout.py` | 102 | script (run directly) | A held-out synthetic set for the interpretation evaluation: findings and module results the prompts and the checker were never tuned on (D22 |
| `benchmark/interpretation_eval_heldout3.py` | 86 | script (run directly) | A third synthetic set for the interpretation evaluation, written after the absence-scope check and before any model saw it (D25c, 2026-11-25 |
| `benchmark/lynch_published_check.py` | 134 | script (run directly) | usage: lynch_published_check.py TABLE2.tsv [ENGINE.csv]     PUBLIC DATA ONLY. Independent Python recomputation of the arithmetic in Kastrino |
| `benchmark/lynch_published_fixture.py` | 47 | script (run directly) | usage: lynch_published_fixture.py OUT.csv     Writes, for each Lynch gene, the engine's recomputation of Kastrinos 2021, Table 2 (the second |
| `benchmark/model_board.py` | 286 | script (run directly) | A board of the local models installed on this machine: what the D5 harness measured on each, and which to use (D13, |
| `benchmark/prs_calibration_validation.py` | 223 | script (run directly) | Held-out test of the ancestry calibration of the polygenic percentiles on the reference panel (X1, 2026-11-27). |
| `benchmark/public_truth_assembly_pgx.py` | 347 | script (run directly) | Star-allele truth for the ten PGx genes from phased HPRC release-2 assemblies: "computed from phased assemblies, not lab-typed" (lane E, T1, |
| `benchmark/public_truth_build.py` | 210 | script (run directly) | Build the small truth tables the public-truth checks read (lane E, T1, 2026-12-04). |
| `benchmark/public_truth_cyp2d6.py` | 133 | script (run directly) | The program's read-based CYP2D6 call (Cyrius) on the GeT-RM CYP2D6 reference genomes in 1000 Genomes 30x (lane E, T1, 2026-12-04). |
| `benchmark/public_truth_fair.py` | 352 | script (run directly) | A fair head-to-head of GenomeLens and PharmCAT against the GeT-RM consensus, the same way for both (lane E, T1 Part 1b, 2026-12-04; owner re |
| `benchmark/public_truth_hla.py` | 186 | script (run directly) | The program's HLA tag-SNP calls against the 1000 Genomes HLA types (lane E, T1, 2026-12-04). |
| `benchmark/public_truth_hprc.py` | 169 | script (run directly) | GBA1/GBAP1 and HBA2/HBA1 copy numbers from HPRC release-2 assemblies, as truth for the read-based paralog readers (lane E, T1 stage 2, 2026- |
| `benchmark/public_truth_pgx.py` | 206 | script (run directly) | Run the program's PGx callers on PUBLIC 1000 Genomes genomes, from region slices of their DRAGEN gVCFs (lane E, T1, 2026-12-04). |
| `benchmark/public_truth_pharmcat.py` | 304 | script (run directly) | PharmCAT v3.4.0 on the GeT-RM reference genomes in 1000 Genomes 30x, beside GenomeLens and the GeT-RM consensus (lane E, T1 Part 1, 2026-12- |
| `benchmark/public_truth_pharmcat_doc.py` | 183 | script (run directly) | Write validation/public_truth/pharmcat_concordance.md from the committed results (numbers are read, not typed). Lane E, T1, 2026-12-04. |
| `benchmark/public_truth_report.py` | 254 | script (run directly) | Reduce the cached public-truth runs to the small committed result files and the concordance table (lane E, T1, 2026-12-04). |
| `benchmark/public_truth_run.py` | 46 | script (run directly) | GenomeLens's production PGx path over cached GeT-RM gVCF slices (lane E, T1, 2026-12-07): the input to the official scoreboard. |
| `benchmark/public_truth_score.py` | 391 | script (run directly) | Score the program's PGx calls on public 1000 Genomes genomes against GeT-RM consensus genotypes (lane E, T1, 2026-12-04). |
| `benchmark/public_truth_scoreboard.py` | 481 | script (run directly) | The final scoreboard: GenomeLens and PharmCAT on the three public-truth sets, the same rules for both (lane E, T1, 2026-12-05). |
| `benchmark/public_truth_smn.py` | 88 | script (run directly) | The program's SMN1/SMN2 call on the GeT-RM SMN reference genomes in 1000 Genomes 30x (lane E, T1, 2026-12-04). |
| `benchmark/public_truth_split.py` | 106 | script (run directly) | The development / held-out split of the GeT-RM samples, frozen by a hash (lane E, T1, 2026-12-04; owner request). |
| `benchmark/public_truth_tiers_doc.py` | 161 | script (run directly) | Write validation/public_truth/pharmcat_concordance.md from validation/public_truth/results/tier_concordance.json (every number is read, none |
| `benchmark/public_truth_y.py` | 88 | script (run directly) | The GRCh38 (whole-genome) Y path against the published 1000 Genomes Y haplogroups (lane E, T1, 2026-12-04). |
| `benchmark/sex_karyotype_gvcf.py` | 56 | script (run directly) | Read the sex-chromosome copy number of a PUBLIC genome from its gVCF depth and record it (RC9, 2026-12-04). PUBLIC DATA ONLY. |
| `benchmark/summarize_cancer_scores.py` | 42 | script (run directly) | Summarize the RC8 cancer panels scored on one PUBLIC genome into `validation/cancer_scores_<sample>_<date>.json` (RC8 batch 2, 2026-12-03).  |
| `benchmark/validate_ace_alu.py` | 135 | script (run directly) | Validate the ACE I/D breakpoint caller (`core.ace_alu`) on PUBLIC 1000 Genomes NYGC 30x genomes (2026-12-03, the project's request). PUBLIC  |
| `benchmark/validate_ancestry_panel.py` | 329 | script (run directly) | What the program's ancestry fallback panel is worth, measured on public 1000 Genomes founders (D17, 2026-11-24). |
| `benchmark/validate_ancestry_wgs.py` | 85 | script (run directly) | Validate the whole-genome ancestry read (`ancestry/pc_callset.py`) and call (`ancestry/pc_call.py`) on PUBLIC 1000 Genomes genomes, 2026-12- |
| `benchmark/validate_drug_phenotypes_wgs.py` | 79 | script (run directly) | Phenotype calls for G6PD, CYP2B6, NAT2 and ABCG2 on PUBLIC 1000 Genomes gVCFs, with the count of drug rows each call resolves (RC7 D-A-308,  |
| `benchmark/validate_gene_depth.py` | 83 | script (run directly) | Validate the whole-gene read-depth screen (`core.gene_depth`) on PUBLIC 1000 Genomes genomes (G3 W-02 / H-08 / H-15 / L7, 2026-12-03). |
| `benchmark/validate_hard_genes.py` | 146 | script (run directly) | Validate the CYP2D6 (Cyrius) and HLA class I (T1K) adapters on PUBLIC 1000 Genomes genomes. 2026-10-20. |
| `benchmark/validate_hla_drug_alleles.py` | 169 | script (run directly) | T1K's carrier detection for the four HLA drug-row alleles at the program's confidence floor, on PUBLIC 1000 Genomes genomes (RC9, 2026-12-05 |
| `benchmark/validate_hoxd13_population.py` | 74 | script (run directly) | The HOXD13 alanine tract in healthy PUBLIC genomes: does the pinned tool size the reference allele as 15, and does anyone carry 22 or more?  |
| `benchmark/validate_indel_no_call_estimates.py` | 63 | script (run directly) | Run `core.indel_no_call_estimates` on PUBLIC 1000 Genomes genomes (2026-12-03). PUBLIC DATA ONLY. No public truth for these five sites is he |
| `benchmark/validate_local_ancestry_panel.py` | 51 | script (run directly) | Held-out window accuracy of the panel's local-ancestry call (`ancestry/pc_local.py`), leave-one-out over the reference's own people. 2026-12 |
| `benchmark/validate_mt_panel.py` | 457 | script (run directly) | The mitochondrial panel's call against the whole-genome haplogroup, on public 1000 Genomes founders (D17, 2026-11-24). |
| `benchmark/validate_mt_read_depth.py` | 294 | script (run directly) | How far the mitochondrial read scan can be trusted as depth falls (D24, 2026-11-24). |
| `benchmark/validate_paralog_panel.py` | 174 | script (run directly) | Validate the pooled gene-and-paralog readers (core/gba_reads.py, core/hba_reads.py, core/pms2_reads.py on core/paralog_pooled.py) on PUBLIC  |
| `benchmark/validate_read_scans.py` | 353 | script (run directly) | Validate the read-level scans on PUBLIC 1000 Genomes genomes: repeat sizes by Mendelian consistency in trios. 2026-11-07. |
| `benchmark/validate_repeat_insert_size.py` | 59 | script (run directly) | Run `core.repeat_insert_size` on PUBLIC 1000 Genomes genomes (G3 D-A-516, 2026-12-03). PUBLIC DATA ONLY; no truth length exists for these tw |
| `benchmark/validate_roh_backbone.py` | 282 | script (run directly) | Validate the ROH backbone end to end against synthetic genotypes. |
| `benchmark/validate_smn.py` | 120 | script (run directly) | Validate the SMN adapter (pinned SMNCopyNumberCaller v1.1.2) on PUBLIC 1000 Genomes genomes against MLPA. 2026-11-24 (lane B, B12). |
| `benchmark/validate_supplement_rules.py` | 359 | script (run directly) | How often each genotype supplement rule fires, by 1000 Genomes superpopulation: a firing rate, not an accuracy |
| `benchmark/validate_tryptase_pooled_depth.py` | 56 | script (run directly) | Run `core.tryptase_reads` on PUBLIC 1000 Genomes genomes (G3 H-31, 2026-12-03). PUBLIC DATA ONLY. No public sample with a known tryptase cop |
| `benchmark/validate_y_grch37.py` | 144 | script (run directly) | Does the GRCh37 Y path, through the lifted table, call the same lineage as the GRCh38 path for the same man? (D8d, 2026-11-25) |
| `benchmark/wgs_parity.py` | 219 | script (run directly) | Run every section analyser against the SAME biology in two representations. |
| `benchmark/y_backbone_wide_check.py` | 397 | script (run directly) | Do the six backbone markers E-258 withholds vary in the men of their own clade? The wider check (E-258, 2026-11-26), and the page `docs/evid |
| `benchmark/y_grch37_evidence.py` | 151 | script (run directly) | The evidence behind the GRCh37 Y lift (D8d, 2026-11-25): what the committed tables say about themselves, and the page `docs/evidence/Y-GRCH3 |
| `benchmark/y_vs_published.py` | 427 | script (run directly) | The Y caller against the published Y haplogroups of the 1000 Genomes males (D27, 2026-11-26), and the page `docs/evidence/Y-VS-PUBLISHED.md` |
| `builders/add_pediatric_condition.py` | 59 | script (run directly) | Append one condition to the pediatric registry from a JSON spec (the registry's 111th and later conditions, 2026-10-13). |
| `builders/allergy_inventory.py` | 116 | script (run directly) | Write the allergy genetics inventory documents from the registry, so the documents cannot drift from the evidence. |
| `builders/build_allele_reconciliation.py` | 1,647 | script (run directly) | Regenerate data/allele_reconciliation.tsv -- one row per stored allele assertion. |
| `builders/build_allergy_registry.py` | 338 | script (run directly) | Build data/allergy/registry.json and data/allergy/gene_conditions.json from the research entries and the curation file. |
| `builders/build_ancient_dna_reference.py` | 537 | script (run directly) | Build the ancient-DNA reference tables under `data/ancient_dna/` from their public sources. |
| `builders/build_ar_carrier_frequency.py` | 76 | script (run directly) | Partner carrier frequencies for the ClinGen recessive genes the carrier-panel table lacks (coordinator follow-up, 2026-12-03). |
| `builders/build_chip_drivers.py` | 160 | script (run directly) | Build data/chip/chip_drivers.json from the consensus CHIP driver list: Bick et al. 2020, Supplementary Table 2. 2026-11-07. |
| `builders/build_chip_regions.py` | 224 | script (run directly) | Build data/chip/chip_regions_grch38.json: the canonical transcript's CDS exons for every clonal-hematopoiesis gene. 2026-11-07. |
| `builders/build_chip_regions_grch37.py` | 104 | script (run directly) | Build data/chip/chip_regions_grch37.json: the CHIP genes' coding exons on GRCh37 (RC9 step 2, 2026-12-04, ledger E-713). |
| `builders/build_clingen_inheritance.py` | 73 | script (run directly) | Each gene's inheritance modes from ClinGen's gene-disease validity curations, for the ClinVar screen (RC7 D-A-204, D-A-312). |
| `builders/build_clingen_validity.py` | 367 | script (run directly) | ClinGen gene-disease validity for every gene the gene-detection registry prints: `data/clingen/gene_validity.json` (P1.5, 2026-12-01). |
| `builders/build_cpic_allele_definitions.py` | 79 | script (run directly) | Regenerate data/cpic_cc0/allele_definitions.json: which variants define each star allele of the genes the program phenotypes from CPIC's tab |
| `builders/build_cpic_allele_frequencies.py` | 85 | script (run directly) | Regenerate data/cpic_cc0/allele_frequencies.json: CPIC's per-population allele frequencies, clinical function and activity value for every |
| `builders/build_cpic_allele_function.py` | 39 | script (run directly) | Build data/cpic_cc0/allele_function.json: CPIC's function (and activity value, where it gives one) for EVERY allele it defines, for each gen |
| `builders/build_cpic_diplotype_tables.py` | 153 | script (run directly) | Regenerate data/cpic_cc0/diplotype_tables.json: CPIC's own diplotype-to-phenotype answers, allele functions, phenotype |
| `builders/build_curated_row_orientation.py` | 189 | script (run directly) | Which strand each curated row's letters are written on, from dbSNP's plus-strand record: `data/curated_row_orientation.tsv` (P1.1, 2026-11-3 |
| `builders/build_curated_site_frequencies.py` | 98 | script (run directly) | Regenerate data/curated_site_frequencies.tsv: 1000 Genomes phase 3 allele frequencies, per plus-strand letter, at every site of the curated  |
| `builders/build_dpyd_allele_function.py` | 34 | script (run directly) | Build data/cpic_cc0/dpyd_allele_function.json: CPIC's function and activity value for EVERY DPYD allele it defines (ledger E-910, 2026-12-05 |
| `builders/build_dpyd_haplotypes.py` | 149 | script (run directly) | Build data/pgx_haplotypes/dpyd_haplotypes.json: which DPYD variants sit together on one chromosome in a public phased panel (ledger E-903, 2 |
| `builders/build_dual_mode_carrier_frequency.py` | 122 | script (run directly) | Partner carrier frequencies for dominant genes with a recessive childhood disorder, which the carrier-panel table lacks (RC7 D-A-312). |
| `builders/build_gba_l444p_window.py` | 47 | script (run directly) | Build data/gba_l444p_window.json: the GBA1 L444P site and its neighbors on GRCh37 (RC9, 2026-12-04, ledger E-718). |
| `builders/build_gene_detection_data.py` | 354 | script (run directly) | Build the vendored data behind the gene-detection report sections (risk/gene_detection). |
| `builders/build_gene_detection_grch37.py` | 125 | script (run directly) | Build data/gene_detection/grch37_lift.json: where each registry gene sits on GRCh37 (ledger E-795, 2026-12-05). |
| `builders/build_gene_detection_paralog_regions.py` | 142 | script (run directly) | Build data/gene_detection/paralog_regions.json: where in each registry gene short reads cannot be placed uniquely (ledger E-853, 2026-12-05) |
| `builders/build_gene_inheritance.py` | 74 | script (run directly) | Build `data/econ/gene_inheritance.json`: each gene's disease relationships with their inheritance and ClinGen classification (RC2b, 2026-12- |
| `builders/build_grch37_cpic_sites.py` | 111 | script (run directly) | Lift the CPIC defining positions to GRCh37 (RC9, 2026-12-05; the per-build resolver for the CPIC allele definitions). |
| `builders/build_grch37_curated_indels.py` | 91 | script (run directly) | Put every curated indel row of the tier-1 table on GRCh37 (RC9, 2026-12-06, ledger E-947). |
| `builders/build_grch37_curated_reference_bases.py` | 62 | script (run directly) | Build data/grch37_reference_bases.json: which GRCh37 reference bases differ from GRCh38's at the program's single-base sites (RC9, 2026-12-0 |
| `builders/build_grch37_estimate_loci.py` | 60 | script (run directly) | Add the GRCh37 positions of the ACE I/D Alu breakpoints and the three one-base indel loci to data/grch37_positions.json (RC9, 2026-12-05, le |
| `builders/build_grch37_gene_lift.py` | 161 | script (run directly) | Build the table that moves a GRCh37 position inside one of the Neurodevelopment section's 38 genes to GRCh38 (D28b, 2026-11-27). |
| `builders/build_grch37_paralog_sites.py` | 114 | script (run directly) | Lift the paralog-pair readers' site tables and windows to GRCh37 (RC9, 2026-12-06, ledger E-946). |
| `builders/build_grch37_pharmcat_lift.py` | 158 | script (run directly) | Build the table that places PharmCAT's GRCh38 positions on GRCh37, with both reference bases, so a GRCh37 file can get the PharmCAT second o |
| `builders/build_grch37_positions.py` | 232 | script (run directly) | Build data/grch37_positions.json: the GRCh37 positions of the loci the open-alignment consumers read (RC9 step 3, 2026-12-04, ledger E-790 a |
| `builders/build_grch37_reference_bases.py` | 86 | script (run directly) | Build the GRCh37 reference base at every GRCh37 coordinate-registry substitution, so a GRCh37 gVCF's reference blocks can type them |
| `builders/build_hgnc_gene_chromosomes.py` | 99 | script (run directly) | The chromosome of each gene symbol the curated table and the carrier panel print, from the HGNC complete set (E-423, 2026-11-28): `data/hgnc |
| `builders/build_hla_tag_performance.py` | 56 | script (run directly) | Build data/hla_tag_performance.json: how well four HLA tag SNPs find their allele, by ancestry, measured against public truth (RC9, 2026-12- |
| `builders/build_intelligence_markers.py` | 470 | script (run directly) | Build data/intelligence_markers.json: the genes behind the report's "Biological intelligence markers" section. |
| `builders/build_kgp_pca_panel.py` | 401 | script (run directly) | Build the ancestry reference panel (`reference/ancestry/kgp_pca_panel.npz`) from the PGS Catalog's 1000 Genomes reference panel (X1, 2026-11 |
| `builders/build_mavedb_pack.py` | 342 | script (run directly) | Build the optional MaveDB assay-score pack (`reference/mavedb/`) from MaveDB's public API. `python setup.py --mavedb` runs it. |
| `builders/build_mt_reference.py` | 202 | script (run directly) | Build the canonical rCRS reference-base registry for GenomeLens' mtDNA loci. |
| `builders/build_nhanes_lipid_prior.py` | 173 | script (run directly) | Rebuild the NHANES lipid predictive-distribution artifact from official files. |
| `builders/build_paralog_sites.py` | 114 | script (run directly) | Find the sites where a gene and its paralog differ, from the reference alone (B21, 2026-11-27): the reference-derived part of data/paralog_s |
| `builders/build_pediatric_age_rules.py` | 138 | script (run directly) | Derive data/pediatric_registry/age_rules.json: for each of the 58 modeled pediatric rows, the age to which its value stands. |
| `builders/build_pediatric_citations.py` | 238 | script (run directly) | Build data/pediatric_registry/citations.json: every PMID cited by the pediatric models and the |
| `builders/build_pediatric_models.py` | 61 | script (run directly) | Regenerate economist_models.json and the registry calculation slots from econ.pediatric_models. |
| `builders/build_pgs_af_reference.py` | 119 | script (run directly) | Build each PGS Catalog score's effect-allele frequencies from 1000 Genomes phase 3, for scores whose files publish none (RC7 D-A-401). |
| `builders/build_pgs_af_sidecar.py` | 239 | script (run directly) | Build the effect-allele frequency sidecar for a PGS Catalog score whose scoring file publishes no frequencies (2026-10-13). |
| `builders/build_pgs_batch_provenance.py` | 60 | script (run directly) | Fetch one RC8 batch's PGS Catalog license text, trait, publication and validated performance into that batch's own provenance files (2026-12 |
| `builders/build_pgs_empirical_null.py` | 126 | script (run directly) | Build the empirical null of each genome-wide PGS Catalog score from the 503 European genomes of 1000 Genomes phase 3 (RC7, 2026-12-02). |
| `builders/build_pgs_grch37_reference_exceptions.py` | 93 | script (run directly) | Build the GRCh37 score positions whose reference base is not the one read through the variant's GRCh38 position (RC7 R-01, 2026-12-02). |
| `builders/build_pgs_performance.py` | 79 | script (run directly) | Fetch each scored PGS's validated performance from the PGS Catalog REST API into data/provenance/pgs_performance.json (RC7 D-A-406). |
| `builders/build_pgx_allele_definitions.py` | 110 | script (run directly) | Regenerate data/pgx_definitions/allele_definitions.json: CPIC's allele definitions (which variants define each named allele) for the CPIC ge |
| `builders/build_pgx_extra_definitions.py` | 33 | script (run directly) | Regenerate data/pgx_definitions/extra_genes_allele_definitions.json: CPIC's allele definitions for the drug genes the card does not score fr |
| `builders/build_pgx_published_definitions.py` | 89 | script (run directly) | Regenerate data/pgx_definitions/published_genes_allele_definitions.json: allele definitions for drug genes CPIC does not define, from their  |
| `builders/build_read_assay_rates.py` | 95 | script (run directly) | Build data/econ/read_assay_rates.json: the CMS CLFS rate of each clinical assay the read-level scans can stand in for. 2026-11-07. |
| `builders/build_repeat_rules.py` | 231 | script (run directly) | Build data/repeat/repeat_rules.json: the repeat-size categories the program may apply, from the sourced evidence. 2026-11-07. |
| `builders/build_roh_backbone.py` | 407 | script (run directly) | Build the ROH marker backbone: a dense, allele-verified, AF-annotated |
| `builders/build_roh_backbone_grch37.py` | 77 | script (run directly) | Build the GRCh37 ROH marker backbone, `data/roh_backbone_grch37/` (RC9, 2026-12-05, ledger E-796). |
| `builders/build_rsid_coordinates.py` | 308 | script (run directly) | Build the canonical GRCh38 rsID coordinate registry from dbSNP. |
| `builders/build_site_haplotypes.py` | 148 | script (run directly) | Build data/pgx_haplotypes/<gene>_site_haplotypes.json: which defining sites of a star-allele gene sit together on one chromosome in a public |
| `builders/build_sprime_archaic.py` | 479 | script (run directly) | Build the optional archaic-ancestry table from the published Sprime calls (Browning et al. 2018). Optional pack, local only. |
| `builders/build_urologic_conditions.py` | 310 | script (run directly) | Build the urologic conditions of the gene-detection registry from the authored readings and the urologic evidence table. |
| `builders/build_urologic_hpo.py` | 154 | script (run directly) | Build data/urologic/hpo.json from a downloaded HPO obo release. |
| `builders/build_y_reference_bases.py` | 140 | script (run directly) | Build the sidecar of chrY reference bases that differ from the Y table's own ancestral allele, for GRCh38 (D8c, 2026-11-24) or GRCh37 (D8d,  |
| `builders/compile_urologic_evidence.py` | 177 | script (run directly) | Compile the urologic dossiers into one machine-readable evidence table and apply the pre-registered gate mechanically. |
| `builders/fetch_giab_hard_regions.py` | 62 | script (run directly) | Install GIAB's low-mappability and segmental-duplication regions for the predictor screen's gnomAD-absence check (RC7 D-A-203). |
| `builders/install_pinned_tool.py` | 226 | script (run directly) | Install a registered external caller at its PINNED release tag, from GitHub, into the tools root. 2026-10-20. |
| `builders/lift_y_backbone.py` | 131 | script (run directly) | Give the Y backbone's markers a GRCh38 coordinate, so a GRCh38 file can read them (D8e, 2026-11-26). |
| `builders/lift_y_positions.py` | 247 | script (run directly) | Lift the Y tree's marker positions from GRCh38 to GRCh37, and check each one against the GRCh37 sequence (D8d, 2026-11-25). |
| `builders/merge_pediatric_dossier.py` | 93 | script (run directly) | Merge one researched dossier into the pediatric registry. |
| `builders/pin_census_population.py` | 105 | script (run directly) | Pin the US resident population by single year of age (ages 0 to 64) from a Census Bureau file you have already downloaded. |
| `builders/pin_ssa_life_table.py` | 133 | script (run directly) | Re-derive the vendored SSA period life table, and verify the pin. |
| `builders/refresh_clinvar_variants.py` | 879 | script (run directly) | Refresh data/clinvar_named_variants.tsv from ClinVar. |
| `builders/refresh_dbsnp_alleles.py` | 472 | script (run directly) | Refresh data/dbsnp_alleles.tsv from dbSNP. |
| `builders/refresh_rsid_map.py` | 121 | script (run directly) | Refresh data/rsid_gene_map.tsv from dbSNP. |
| `builders/resolve_multiallelic_intent.py` | 532 | script (run directly) | Establish which ALT each multiallelic curated row actually intends. |
| `builders/scan_inverted_segments.py` | 75 | script (run directly) | Find the registry rows that sit in a segment whose strand is flipped between GRCh37 and GRCh38 and add them to data/grch37_positions.json (R |
| `builders/sync_pediatric_wiring.py` | 88 | script (run directly) | Write each pediatric registry condition's `engine_wiring` from what the engine actually prices. |
| `builders/table_release.py` | 169 | script (run directly) | Which release of its source each identifier table reflects, and how a builder records it (E-426). |
| `builders/uro_readings.py` | 532 | script (run directly) | Authored readings for the urologic gene-detection conditions: schema, source checks, and a probe of the vendored ClinVar snapshots. |
| `demo/couple_genotypes.py` | 127 | script (run directly) | Couple genotype logic: the parents' haplotypes, the exact offspring |
| `demo/couple_screen.py` | 387 | script (run directly) | Couple carrier screen from two whole-genome VCFs. PUBLIC OR SYNTHETIC ONLY. |
| `demo/disposition_fixture.py` | 46 | script (run directly) | The reference qualified surface: synthetic inputs only (every PGx gene as a poor metabolizer, five |
| `demo/econ_reference_scenario.py` | 225 | script (run directly) | §62. One synthetic reference scenario that exercises every economic category. |
| `demo/hfe_state_demo.py` | 365 | script (run directly) | Core-thesis demo: one genome, four bloodwork states, four different values. |
| `demo/lifecourse_archetypes.py` | 121 | script (run directly) | Four synthetic archetypes of pediatric genomic findings, run through the |
| `demo/make_synthetic_allergy_wgs.py` | 328 | script (run directly) | SYNTHETIC - NOT A REAL PERSON. Builds the allergy-section gVCF fixtures in tests/fixtures/synthetic/allergy_wgs/. |
| `demo/make_synthetic_matched_wgs.py` | 324 | script (run directly) | SYNTHETIC - NOT A REAL PERSON. Builds a sequencing-style gVCF of the same made-up person as data/test_genome.txt. |
| `demo/monetization_panel.py` | 189 | script (run directly) | Coverage panel for the monetization inventory. SYNTHETIC GENOMES ONLY. |
| `demo/multimodal_benchmark.py` | 511 | script (run directly) | One synthetic person. One modality added at a time. Watch the value move. |
| `demo/peds_family_demo.py` | 184 | script (run directly) | SYNTHETIC - NOT A REAL PERSON OR STUDY. A randomized pediatric and family-planning demonstration for CI's run page. |
| `demo/run_pilot.py` | 137 | script (run directly) | Run the synthetic pilot cohort and emit the manifest and artifacts. |
| `demo/synthetic_cohort.py` | 301 | script (run directly) | A deterministic synthetic pilot cohort. No personal data, ever. |
| `dev/a11y_axe.py` | 123 | script (run directly) | Run axe-core over rendered report pages in Chromium, light and dark, and say what it found (E28, the ranking's B7). |
| `dev/areas.py` | 377 | script (run directly) | Where each clinical topic's economics lives: a generated index of the economics package by clinical area. |
| `dev/change_audit.py` | 582 | script (run directly) | A change audit: what differs between two saved cohort runs of the same genomes, and why (Lane C, phase 3, 2026-11-24). |
| `dev/ci_local.py` | 81 | script (run directly) | Run one CI job's shell steps on this machine, exactly as `.github/workflows/ci.yml` writes them. |
| `dev/ci_summary.py` | 204 | script (run directly) | Write synthetic runs' results as Markdown for the GitHub Actions run page. |
| `dev/connections.py` | 683 | script (run directly) | The connection map: for each value one pipeline stage hands to a later one, where it is made and where it goes. |
| `dev/connections_seams.py` | 84 | script (run directly) | Connections the code's calls do not show, declared by hand for the connection map (`tools/dev/connections.py`). |
| `dev/connections_trace.py` | 251 | script (run directly) | The run-time half of the connection map: which stage changes, in place, a value an earlier stage made. |
| `dev/contract_shapes.py` | 178 | script (run directly) | Observed shapes of the shared stage values that have a typed contract, so the contracts can be checked. |
| `dev/cpic_level_a_doc.py` | 40 | script (run directly) | Write `docs/CPIC_LEVEL_A_COVERAGE.md` from the CPIC level A list and the engine's registries (lane B, B17; moved out of the product module 2 |
| `dev/decision_log.py` | 149 | script (run directly) | Regenerate the decision log's harvested sections from the code (restructure Phase 9). |
| `dev/doc_counts.py` | 133 | script (run directly) | Counts quoted in the docs, generated from the files that hold them, so a doc cannot drift from the code. |
| `dev/econ_coverage.py` | 259 | script (run directly) | Line coverage of the economics package, from the golden synthetic run and from the test suite. |
| `dev/econ_invariants.py` | 189 | script (run directly) | Facts about the economics tables that moving code must keep exactly: names, objects, order, and the pediatric passes. |
| `dev/econ_moves.py` | 213 | script (run directly) | Restructure Phase 5: where each `econ` module moves (old dotted name -> new subpackage). |
| `dev/econ_sources.py` | 34 | script (run directly) | The real `econ` module files, for tests that scan the package's source (restructure Phase 5). |
| `dev/fast_suite.py` | 343 | script (run directly) | Run the whole test suite in parallel, and prove it gave the same answer as the serial run. |
| `dev/gate.py` | 196 | script (run directly) | The local CI run: every check the repository's CI workflow makes, run on this machine, with a report you can keep (milestone C16, 2026-11-23 |
| `dev/golden.py` | 192 | script (run directly) | Golden synthetic run: proves a behavior-preserving change left every output identical. |
| `dev/import_surface.py` | 123 | script (run directly) | Import surface of a module: every name other code reads from it, and every place that patches it. |
| `dev/junit_compare.py` | 59 | script (run directly) | Compare two pytest JUnit XML reports test by test: the tests added, lost, and whose outcome changed. |
| `dev/line_citations.py` | 95 | script (run directly) | Line citations in product code (`file.py:123`) that no longer point at anything. |
| `dev/lint_ratchet.py` | 97 | script (run directly) | The ruff finding count for each rule, which may only go down. |
| `dev/move_modules.py` | 391 | script (run directly) | Move modules to a new home, leaving an alias at each old path (restructure Phases 5 and 6). |
| `dev/mutation_baseline.py` | 86 | script (run directly) | The mutation gate's table, recorded, so that a change can be checked against it row for row. |
| `dev/mutation_gate.py` | 460 | script (run directly) | Break each critical guard; a test must fail. Restores after each. |
| `dev/newborn_conditions_formulas.py` | 412 | script (run directly) | Write the project's formulas document for the newborn SMA and MCAD models (P2.1, 2026-11-30): each condition's formulas with their named |
| `dev/newborn_model_formulas.py` | 272 | script (run directly) | Write the project's formulas document for the newborn-screening model (D1, 2026-11-28): every formula with its named parameters, worked on t |
| `dev/package_pipeline.py` | 152 | script (run directly) | One-off codemod (restructure Phase 3b): turn `pipeline.py` into the `pipeline/` package. |
| `dev/path_snapshot.py` | 74 | script (run directly) | Snapshot of the file paths every `econ` module computes at import time (restructure Phase 5). |
| `dev/phenoage_mutation_gate.py` | 66 | script (run directly) | Break each PhenoAge guard; a test must fail. Restores after each. |
| `dev/pipeline_source.py` | 26 | script (run directly) | The pipeline's source, in run order, for tests that check the pipeline's text or syntax tree. |
| `dev/print_overflow.py` | 129 | script (run directly) | Which tables, and which other boxes, are wider than the printable width of the report's PDF. |
| `dev/privacy_guard.py` | 192 | script (run directly) | Refuse to commit personal medical, genomic or runtime material. |
| `dev/production_reachability.py` | 276 | script (run directly) | Compute production reachability and check the declared map against it. |
| `dev/program_index.py` | 1,453 | script (run directly) | The program index: where every part of the program lives and what connects to it, generated from the code. |
| `dev/reproductive_doc_examples.py` | 84 | script (run directly) | Writes the worked example of the ROH panel value (C.2.7 of `docs/reference/models/reproductive-voi-wellness.md`) from the code, so it cannot |
| `dev/result_fingerprints.py` | 375 | script (run directly) | Fingerprints of what the biggest economics functions return in every test that calls them, to compare across a change. |
| `dev/rewrite_imports.py` | 121 | script (run directly) | Restructure Phase 9: point import statements at the modules' real homes instead of the aliases at old paths. |
| `dev/sources_index.py` | 617 | script (run directly) | The reference sheet of every source the program cites, harvested from the code and data and indexed. |
| `dev/split_analyze.py` | 284 | script (run directly) | One-off codemod (restructure Phase 6): move what `analyze.py` defines to the layer each piece belongs to. |
| `dev/split_pipeline.py` | 216 | script (run directly) | One-off codemod (restructure Phase 3a): split `pipeline.run_pipeline` into ordered stage functions. |
| `dev/split_renderers.py` | 305 | script (run directly) | One-off codemod (restructure Phase 4a): split `report/renderers.py` into report pages and components. |
| `dev/split_report_builder.py` | 283 | script (run directly) | One-off codemod (restructure Phase 4b): split `report.assemble.build_html_report` into ordered steps. |
| `dev/stage_table.py` | 105 | script (run directly) | The stage table in ARCHITECTURE.md, generated from the stage modules themselves. |
| `dev/status_lines.py` | 111 | script (run directly) | The "Status:" line in each product module that does not run in production. |
| `dev/supply_chain.py` | 341 | script (run directly) | Supply-chain records for the product's locked environment: the lock, the license notices, the license policy, the SBOM. |
| `dev/test_map.py` | 91 | script (run directly) | Which tests exercise which module (restructure Phase 8). |
| `dev/test_tiers.py` | 151 | script (run directly) | Test tiers: which test files run in `pytest -m smoke` and `pytest -m core` (restructure Phase 8). |
| `dev/tool_groups.py` | 67 | script (run directly) | Restructure Phase 7: the group each standalone tool moves into (`tools/<group>/<name>.py`). The builders group is not named |
| `dev/two_way_verify.py` | 131 | script (run directly) | Verify one commit two ways before a push: as a fresh clone, and with the downloaded reference data. |
| `dev/type_ratchet.py` | 78 | script (run directly) | The mypy error count over the pipeline and the typed contracts, which may only go down. |
| `docs/build_site.py` | 395 | script (run directly) | Build the documentation site from the repository's documents (milestone C14, 2026-11-23). |
| `docs/fetch_vendor.py` | 96 | script (run directly) | Download the two npm packages the documentation site ships inside itself, and check them (milestone C14, 2026-11-23). |
| `docs/generated.py` | 127 | script (run directly) | The two reference pages the site generates from the code instead of copying from a document (milestone C14, 2026-11-23). |
| `docs/markdown_prep.py` | 184 | script (run directly) | Make one repository document ready for the documentation site: its links, its lists and its images. |
| `docs/pages.py` | 96 | script (run directly) | Which documents the documentation site carries, where each goes, and who may read each (milestone C14, 2026-11-23). |
| `release/build_case_result.py` | 159 | script (run directly) | Build case results (HTML, JSON and optionally PDF) from structured records. |
| `release/build_newborn_iem_model.py` | 51 | script (run directly) | Write the newborn-screening model's page and its CSV (D1, 2026-11-28). |
| `release/build_program_view.py` | 58 | script (run directly) | Write the program view's page and its CSV for a plan's own inputs (A43, 2026-11-28). |
| `release/build_public_benchmark_package.py` | 972 | script (run directly) | Assemble the public GIAB benchmark package from real run output. |
| `release/build_tier1_panel_budget.py` | 77 | script (run directly) | Write the Tier 1 panel budget-impact page and its CSV for a plan's own inputs (A12, route 07). |
| `release/build_tier1_panel_sheet.py` | 56 | script (run directly) | Write the Tier 1 panel program sheet: the page and the CSV of every figure on it (A6, route 07). |
| `release/capture_public_screenshot.py` | 105 | script (run directly) | Capture a real screenshot of the canonical economics section. |
| `release/freeze_snapshot.py` | 302 | script (run directly) | The dated snapshot of the committed tree: made, and checked by unpacking it (freeze rehearsal kit, 2026-11-26; the procedure is `docs/routes |
| `release/freeze_tags.py` | 97 | script (run directly) | The two freeze tags as a shell script that is WRITTEN and NEVER RUN by this tool (freeze rehearsal kit, 2026-11-26; the procedure is `docs/r |
| `release/synthetic_release_candidate.py` | 172 | script (run directly) | A synthetic run shaped like a real person, end to end, offline. |
| `run/bloodwork_from_pdf.py` | 196 | script (run directly) | Serialize a lab PDF to GenomeLens bloodwork JSON — locally, via the one |
| `run/chat.py` | 745 | script (run directly) | Interactive Q&A Chat Mode (V25 — deep mode) |
| `run/fastq_to_bam.py` | 493 | script (run directly) | Paired FASTQ (.fq.gz / .fastq.gz) to a sorted, duplicate-marked BAM, resumable, plus an optional targeted gene call. |
| `run/interactive.py` | 382 | script (run directly) | GenomeLens Interactive Q&A |
| `run/pdf_text.py` | 278 | script (run directly) | Extract visible text from a PDF, so a scanner can read it. |
| `run/web.py` | 639 | script (run directly) | A local web page for a run: drop the files, fill in the details, run the analysis, open the reports. |
| `run/web_page.py` | 1,448 | script (run directly) | The page `tools/run/web.py` serves: one HTML document with its style and script inline, and nothing from elsewhere. |
| `scheduling/render.py` | 99 | script (run directly) | Fill in the scheduling templates for the weekly ClinVar refresh, re-check and "what changed" pages (`python -m risk.reanalysis_service`). |

<!-- END GENERATED: module table -->
