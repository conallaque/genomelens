# `core/`

> **Disclaimer.** For Research Use Only — Not for Clinical Decision-Making. Research-grade software, not clinically validated. Nothing here is medical advice: take any result to a practicing physician or a certified genetic counselor or clinical geneticist before acting on it. Provided as is and used at your own risk; the author accepts no liability for decisions made from these results (see LICENSE Sections 18–19). See [DISCLAIMER.md](../DISCLAIMER.md) and [LICENSE](../LICENSE) Sections 18–20.

Input, output and provenance: everything that is not analysis. Reads genome files (chip, VCF/gVCF, BAM/CRAM, FASTQ), detects the build, runs QC, resolves loci and identities, stamps provenance, and enforces the privacy mode.

| | |
|---|---|
| Layer | L0 foundation (see `ARCHITECTURE.md`) |
| May import | nothing above L0. A few modules read panel definitions from the analysis packages inside functions; they are listed, with the reason, in `ARCHITECTURE.md` section 5. Do not add more. |
| Start with | `genome_input.py` (parsing), `tier1.py` (the curated SNP lookup), `qc.py`, `locus_resolution.py` (most-imported module in the repo), `snp_registry.py`, `provenance.py`, `privacy_mode.py`, `ollama.py` (the local-model client), `public_allowlist.py`, `build_stamp.py` |

## Modules

<!-- BEGIN GENERATED: module table -->

133 modules. Status comes from `validation/production_reachability.json`; regenerate after any move. 4 more files are aliases left at old paths by the restructure (each names the module's new home in its first line) and are not listed.

| Module | Lines | Runs in | What it does (first docstring line) |
|---|---:|---|---|
| `abo_reads.py` | 82 | production | The ABO O-allele determinant (rs8176719) from the reads, when the variant file holds no record of it (P1, 2026-12-01; the project's request  |
| `ace_alu.py` | 131 | production | A real call for the ACE I/D polymorphism, the 287-base Alu insertion in ACE intron 16 (rs1799752 / rs4646994), from the reads at its breakpo |
| `ai_warning.py` | 41 | production | The warning line at the top of every local-AI interpretation block (ledger E-985; the author, 12-09: "Yes, both"). |
| `allele_audit.py` | 394 | production | Repository-wide audit of stored allele definitions against GRCh38. |
| `allele_calls.py` | 110 | production | One answer to "is this string a genotype?", for every caller that asks. |
| `apoe_state.py` | 167 | production | The single authoritative APOE state. |
| `artifact_consistency.py` | 209 | production | Cross-artifact consistency gate. |
| `artifact_emission.py` | 1,253 | production | The one place a GenomeLens artifact is allowed to reach a disk. |
| `assay.py` | 241 | production | What kind of assay produced a genome frame, and the vocabulary that follows. |
| `benchmarks.py` | 452 | not classified | Optional external benchmark fixtures: one resolver, three locations, no search. |
| `biomarkers.py` | 448 | production | The biomarker reference table: every lab marker GenomeLens reads, with its aliases, unit, clinical and optimal ranges, |
| `build_stamp.py` | 141 | production | Build provenance for generated artifacts. |
| `callable_regions.py` | 310 | production | External callability evidence: regions a locus can be called confidently in. |
| `caller_licensing.py` | 335 | production | License terms for specialized callers, pinned to the version consumed. |
| `caller_profile.py` | 132 | production | What a variant caller can and cannot establish. |
| `capabilities.py` | 198 | production | What GenomeLens can and cannot resolve from a WGS callset, stated explicitly. |
| `capability_matrix.py` | 403 | production | Per-axis capability for every genomic modality. |
| `carrier_variants.py` | 666 | production | The carrier panel's curated rows: every pathogenic variant `risk.carrier` screens, as data. |
| `categories.py` | 66 | production | The report's variant categories, in display order, and the category map of tier-1 results. |
| `cftr_panel.py` | 649 | production | Canonical CFTR carrier panel, keyed on validated variant identity. |
| `chip_consequence.py` | 149 | production | What a somatic variant does to a gene's protein: nonsense, frameshift, canonical splice site, a named missense, or something else. 2026-11-0 |
| `chip_reads.py` | 396 | production | Clonal hematopoiesis of indeterminate potential (CHIP) from the reads: driver variants at a low allele fraction in blood, by GATK Mutect2. 2 |
| `clinical_measurement.py` | 319 | production | One canonical laboratory measurement, adapted from the existing bloodwork |
| `clinical_state.py` | 612 | production | Biology -> genotype state -> actionability, upstream of all economics. |
| `clinical_state_context.py` | 925 | production | One canonical multimodal context: everything true about a person, typed. |
| `console.py` | 13 | production | The console logger every stage writes progress lines through. |
| `context_adapters.py` | 287 | production | Translate the outside world into `ClinicalStateContext`, one direction only. |
| `contextual_recompute.py` | 219 | tools only | Context changed. Recompute what depends on it -- and nothing else. |
| `contracts.py` | 102 | production | The shapes of the `core` results that later pipeline stages read: QC, the tier-1 rows, and the genome table. |
| `curated_identity.py` | 569 | production | Live identity verdict for every clinically consequential curated variant. |
| `curated_name_identity.py` | 268 | production | Curated rows whose NAME is not the variant their rsID is: a check, and a flag carried on the row. |
| `curated_sources.py` | 391 | tests only | Discover every curated variant this repository can turn into a finding. |
| `cyp2d6_cyrius.py` | 108 | production | CYP2D6 star alleles with copy number, from the reads, by Cyrius v1.1.1 (Apache-2.0 at that tag; PolyForm Strict on master). 2026-10-20. |
| `data_licence.py` | 708 | production | License and provenance for every bundled production data asset. |
| `emergency_card.py` | 291 | production | Emergency Medical Genetics Card |
| `evidence.py` | 484 | production | Read per-locus sequence evidence out of a VCF/gVCF. |
| `evidence_hierarchy.py` | 211 | production | One evidence hierarchy for every recommendation the report prints (external review, 2026-11-24, P0-3). |
| `evidence_packs.py` | 1,313 | production | Optional, local evidence packs: gene-level and variant-level context that sits beside findings the program already reports. |
| `execution_provenance.py` | 114 | production | Where this run actually executed, and on whose machine the data landed. |
| `external_callers.py` | 309 | production | Run a pinned, permissively licensed external caller, and refuse everything else. 2026-10-20. |
| `fastq_input.py` | 213 | production | Let the analysis start from raw paired reads: `analyze.py SAMPLE.1.fq.gz --bloodwork labs.json` aligns, calls variants, then runs the normal |
| `fhir_export.py` | 619 | production | HL7 FHIR R4 Clinical Export |
| `findings.py` | 251 | production | Canonical evidence for one clinically relevant locus, and its evidence state. |
| `format.py` | 272 | production | One place where numbers become strings. |
| `gba_l444p_reads.py` | 107 | tests only | GBA L444P (c.1448T>C, rs421016) from the reads that belong to GBA1, as a labeled estimate (RC9, 2026-12-04, ledger E-718; the project's rule |
| `gba_reads.py` | 119 | production | GBA from the reads: how many copies of GBA1 and of its pseudogene GBAP1 a genome has, and which sequence each carries (B21, 2026-11-27). |
| `gene_depth.py` | 122 | production | A whole-gene deletion screened from read depth (G3 W-02 / H-08 / H-15 / L7, 2026-12-03). |
| `genome_input.py` | 1,501 | production | Genome input layer — accept EITHER a consumer chip file OR a whole-genome VCF |
| `genome_phenotype.py` | 243 | production | Genome x laboratory clinical-state resolution. |
| `genomic_finding.py` | 369 | production | One representation for findings from fundamentally different assays. |
| `genotype_strand.py` | 157 | production | One strand reading of a genotype, for the rsIDs whose modules count letters by hand (E-173, 2026-11-28). |
| `germline_calls.py` | 411 | tests only | Germline small-variant calls from an alignment, by the pinned GATK HaplotypeCaller in GVCF mode, one contig at a time. 2026-11-23 (route 03, |
| `grch37_curated_indels.py` | 98 | production | The curated tier-1 indels on a GRCh37 callset (RC9, 2026-12-06, ledger E-947). |
| `grch37_positions.py` | 86 | production | The GRCh37 positions of the loci the open-alignment consumers read (RC9 step 3, 2026-12-04, ledger E-790 and E-713). |
| `grch37_reference.py` | 39 | production | The reference base of a curated single-nucleotide locus on GRCh37, where it is known (RC9, 2026-12-04, ledger E-716). |
| `hba_reads.py` | 80 | production | The alpha-globin gene pair (HBA2 and HBA1) from the reads: how many copies of the duplicated unit a genome has (B21, 2026-11-28). |
| `health_record_labs.py` | 280 | production | Discover measured laboratory results in a patient health-record export. |
| `hla_state.py` | 429 | production | HLA as a first-class modality, not an SNP with an unusual name. |
| `hla_t1k.py` | 149 | production | Direct HLA class I typing from the reads, by T1K v1.0.10 (MIT). 2026-10-20. |
| `identity_verify.py` | 250 | tools only | Verify a stored allele assertion against authoritative truth, by PAIR. |
| `imputation.py` | 442 | production | Statistical Imputation via Beagle 5.4 |
| `indel_no_call_estimates.py` | 133 | production | The read evidence that exists for the five curated indel rows that stay no-calls, shown as a labeled Estimated reading (the coordinator's fo |
| `indel_reads.py` | 43 | production | How many copies of one named insertion or deletion the reads carry (G3 A-01 / H-31, 2026-12-03). |
| `input_provenance.py` | 125 | production | What KIND of genome this run analyzed. |
| `local_model_gate.py` | 343 | production | THE LOCAL-ONLY INFERENCE GATE (closure pass 2026-09-28; any local model, 2026-10-04). |
| `locus_resolution.py` | 1,280 | production | Canonical resolution of a single curated locus from a parsed genome. |
| `marker_provenance.py` | 193 | production | Where a laboratory number came from, carried with the number. |
| `mave_scores.py` | 556 | production | Optional, local MaveDB pack: experimental functional-assay scores beside variants the program already reports. |
| `mito_reads.py` | 212 | production | Mitochondrial DNA from the reads: variants with their heteroplasmy level, the haplogroup and a contamination check. 2026-11-07. |
| `modality_resolvers.py` | 394 | tests only | Resolvers for the modalities that are not small variants. |
| `mt_markers.py` | 176 | production | Validated mtDNA haplogroup markers, loaded from a provenance-tracked table. |
| `mt_reference.py` | 143 | production | The rCRS reference base at a mitochondrial position, and what it means. |
| `ollama.py` | 335 | production | The local-model client: ONE transport for every call to a local model, under the transport policy. |
| `panel_callability.py` | 228 | production | Per-panel locus callability, measured against the real panels and a real frame. |
| `panel_coverage.py` | 237 | production | What a panel ASKED for, versus what the genome could answer. |
| `paralog_pooled.py` | 456 | production | Read a gene and its near-identical paralog TOGETHER: pooled allele counts at the sites where the two differ (B21, 2026-11-27). |
| `paths.py` | 80 | production | The repository root, as `SCRIPT_DIR` (historically the directory of `analyze.py`). |
| `pdf_export.py` | 603 | production | PDF Export |
| `pdf_lab_tables.py` | 455 | production | Laboratory tables in a PDF health record, by layout rather than by OCR. |
| `person_attribute.py` | 167 | production | Where a person-attribute value came from, carried with the value. |
| `personal_run.py` | 255 | production | Where a personal run reads from, and where it is allowed to write. |
| `pgs_cache.py` | 103 | production | A content-addressed cache of the expanded PGS panel scores, for PUBLIC |
| `pgs_policy.py` | 156 | tests only | Per-score PGS handling policy, consulted at runtime. |
| `pgx_display_policy.py` | 337 | production | One display policy for pharmacogenomic drug text: what every output prints where a drug recommendation would be (DRUG-HIDE-01). |
| `pharmcat_calls.py` | 416 | production | PharmCAT as a second opinion on the drug-gene calls: run the pinned tool on a GRCh38 VCF and compare its call with GenomeLens's, gene by gen |
| `pharmcat_lift37.py` | 183 | production | PharmCAT's positions read from a GRCh37 file and written as GRCh38, so PharmCAT can give its second opinion on a GRCh37 genome (project appr |
| `phenotype_evidence.py` | 282 | production | Laboratory/phenotype evidence as its own axis. |
| `pms2_reads.py` | 77 | production | PMS2 and its pseudogene PMS2CL from the reads: how many copies of each there are and where the two exchange sequence (B21, 2026-11-28). |
| `position_resolver.py` | 148 | production | One per-build position resolver for registry loci (RC9, 2026-12-05; ledger E-860, E-861, E-799, the root of E-794). |
| `privacy_mode.py` | 478 | production | Execution mode, and what each one is allowed to do with private data. |
| `provenance.py` | 228 | production | Variant provenance + reference-build detection. |
| `provenance_labels.py` | 57 | production | The four provenance labels a surfaced value carries, in one place, so every lane says the same words. |
| `public_allowlist.py` | 315 | production | The only way a run may leave PERSONAL_LOCAL: a public-data allowlist. |
| `qc.py` | 713 | production | Quality Control & Callability Report |
| `read_build.py` | 104 | production | The genome build of an alignment, and the refusal a read-level caller returns when it does not match the build the caller is configured for  |
| `read_phasing.py` | 280 | production | Whether two heterozygous variants lie on the same chromosome copy or on opposite ones, read from the reads that span both (route 05, lane B, |
| `read_slices.py` | 214 | production | Copy only the reads a hard-gene caller needs into a small private BAM, in the contig naming that caller expects. 2026-10-20. |
| `reads.py` | 1,358 | production | Read-level access to an aligned BAM/CRAM. |
| `reason_codes.py` | 89 | tests only | Typed reason codes for why an analysis produced nothing. |
| `record_diff.py` | 177 | tools only | Compare two parsed JSON records field by field: what was added, what was removed, what changed (L0 foundation, standard library only). |
| `references.py` | 358 | production | References & Evidence Catalog |
| `release_notice.py` | 60 | not classified | The disclaimer every Markdown document in the repository carries under its title. |
| `repeat_calls.py` | 294 | production | Canonical representation of a repeat-expansion call, and the rules that |
| `repeat_eh.py` | 316 | production | Repeat-expansion calls from the reads, by ExpansionHunter v5.0.0 (Apache-2.0 at that tag; PolyForm Strict on master). 2026-11-07. |
| `repeat_insert_size.py` | 130 | production | MAOA-uVNTR and 5-HTTLPR estimated from the insert sizes of read pairs that span the repeat (G3 D-A-516, 2026-12-03; the coordinator's ruling |
| `report_modes.py` | 27 | production | The report modes: their names, the default and the line each states on a cover (external review, 2026-11-24, P1-4). |
| `roh_genotypes.py` | 164 | tests only | Dense genotypes at backbone positions, for runs-of-homozygosity on WGS. |
| `rsid_coordinates.py` | 200 | production | The canonical rsID → GRCh38 coordinate registry. Loaded once, offline. |
| `sex_karyotype.py` | 132 | production | The sex-chromosome copy number, read from the X and Y depth the alignment already measures (RC9, 2026-12-04). |
| `smn_calls.py` | 285 | production | Read a provider's SMN1/SMN2 copy-number call from the DRAGEN SMN caller. |
| `snp_registry.py` | 1,338 | production | Unified SNP Registry — single source of truth for variant metadata. |
| `strand_segments.py` | 50 | production | Registry rows in segments whose strand is flipped between GRCh37 and GRCh38 (RC9, 2026-12-05, ledger E-799). |
| `structural_alleles.py` | 207 | production | Whole-gene deletions and other copy-number star alleles counted from read depth (ledger E-836, 2026-12-05; PGX-EXCEED-PHARMCAT plan item 1). |
| `sv_calls.py` | 201 | production | Read a provider's copy-number (CNV) or structural-variant (SV) VCF into plain events. |
| `sv_identity.py` | 570 | tests only | Structural variants and CNVs: identity, normalization, clinical semantics. |
| `text_format.py` | 28 | production | Small presentation helpers shared by the report and economics text (final audit, 2026-10-22: a 3rd percentile printed "3th"). |
| `tier1.py` | 1,062 | production | Tier 1: the deterministic lookup of curated SNPs in a parsed genome (no model involved). |
| `tier1_reads.py` | 217 | production | What the reads show at a curated locus the callset left without a genotype (G3 L16, 2026-12-03). |
| `trigger_model.py` | 221 | production | When, and how likely, a genomic finding becomes clinically live. |
| `tryptase_reads.py` | 62 | production | The pooled copy number of the tryptase genes TPSAB1 and TPSB2 from read depth (G3 H-31, second half, 2026-12-03). ESTIMATED and UNVALIDATED. |
| `unestablished.py` | 59 | production | Why a value is not established, as a typed reason rather than English: missing, unknown, out of domain, invalid type, |
| `use_context.py` | 223 | production | What is true about the person, so value is not assumed into existence. |
| `use_statement.py` | 61 | production | The research-use statement every user-facing output carries (the license's Section 18; ledger E-983; the author, 12-08: "Before release"). |
| `variant_identity.py` | 282 | production | Canonical variant identity, and what it takes to call one verified. |
| `variant_norm.py` | 266 | production | Reference-aware variant normalization, and a match confidence with teeth. |
| `variants_only.py` | 88 | production | When a variants-only whole-genome VCF may be read as "no record means most likely reference" (lane B (2), ledger E-912/E-913/E-916, 2026-12- |
| `vcf_callable.py` | 60 | production | Small readers the VCF intake (core.genome_input) uses for RC7 G2 (2026-12-02): callable bases from reference blocks (Q-03) and the |
| `vcf_preflight.py` | 102 | production | Refuse a VCF the engine would otherwise misread, before any analysis. |
| `version.py` | 19 | production | The release and report-format versions printed on every report. |
| `y_coordinates.py` | 83 | production | GRCh38 coordinates for Y markers that carry no rsID. |
| `y_phylogeny.py` | 233 | production | The Y phylogeny, expressed in GenomeLens's own structure. |
| `y_reference.py` | 163 | production | Where the Y tree's markers sit on GRCh38, and the reference base at each, so a gVCF's reference blocks can vote at markers that carry no rsI |
| `y_t_lineage.py` | 168 | no importer | The haplogroup-T subtree, expressed in GenomeLens's own structure. |

<!-- END GENERATED: module table -->
