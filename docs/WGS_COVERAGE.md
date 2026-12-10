# Whole-genome coverage: what changed and how it was measured

> **Disclaimer.** For Research Use Only — Not for Clinical Decision-Making. Research-grade software, not clinically validated. Nothing here is medical advice: take any result to a practicing physician or a certified genetic counselor or clinical geneticist before acting on it. Provided as is and used at your own risk; the author accepts no liability for decisions made from these results (see LICENSE Sections 18–19). See [DISCLAIMER.md](../DISCLAIMER.md) and [LICENSE](../LICENSE) Sections 18–20.

<!-- historical-record -->
> **Historical record**, written 2026-10-06. It describes the program as it was then: paths, line numbers, counts and test results may no longer match the code. For the current program read [`ARCHITECTURE.md`](../ARCHITECTURE.md) and [`docs/reference/PROGRAM_INDEX.md`](../docs/reference/PROGRAM_INDEX.md).

Date: 2026-10-06. Branch `v1.11-wgs` (off `d3676de`). Inputs are public only:
GIAB HG002 (benchmark VCF + high-confidence BED + the same person's array) and
HG001 (GIAB HiFi DeepVariant VCF). No personal genome or lab file was read.

## The problem

Most wellness, risk and pharmacogenomic modules were written for a genotyping
array, where "no row" means "no probe". On a whole-genome VCF the ordinary
representation of homozygous reference is *no row at all*: the evidence is a
reference block, the caller's own capability, or a producer-vouched
callable-region mask. Measured on HG002, 814 curated rsIDs are read by those
modules; 322 had a row and 745 resolve. 423 loci the genome had sequenced were
reported "not tested" while the same person's array reported them.

## Root causes (all fixed)

| # | Cause | Fix |
|---|---|---|
| 1 | The pipeline restamps the assay after VCF enrichment but not the genome build (`.attrs` does not survive the concat). With no build the resolver refuses every mask lookup as `MASK_BUILD_UNSUPPORTED`. | `pipeline.py` restamps `attrs["build"]` |
| 2 | ~25 modules opened with `if rsid not in snps_df.index: return None`, including helpers that then called the resolver. | `core/locus_resolution.genotype_or_reference`; `allele_dose`, `allele_string`, `risk_dose_from_df` consult the resolver |
| 3 | Evidence reader and enrichment treated only ALT `.` as a reference block; DeepVariant (`<*>`) and GATK (`<NON_REF>`) gVCF blocks were read as variant records / ignored. | `core/evidence._real_alts`; `core/genome_input` block detection |
| 4 | Carrier indel entries (F508del and similar) had no route to the callset's own evidence. | `core/evidence.indel_dose_from_evidence` (caller-capability aware), then an indel-vouching mask |
| 5 | **D3** `.|1` male X/Y/MT half-calls read as no-calls. | `half_call_is_haploid` (not in a PAR); both GT parsers |
| 6 | **D1** CYP2D6 had no *3 or *6; HG001 (GeT-RM PM, AS 0) was called IM, AS 1.0. | *3 `rs35742686`, *6 `rs5030655` as no-function deletions; coordinates FASTA-verified |

## Measured (HG002, `--no-ai`, same person, two assays)

| Section | WGS before | WGS after | Array |
|---|---|---|---|
| Carrier loci untested | 47 | 9 (indels vouched by the GIAB BED) / 15 (not vouched) | 32 |
| Traits predicted / not tested | 20 / 13 | 30 / 3 | 29 / 4 |
| Wellness predictions | 12 | 17 | 16 |
| Supplements | 5 | 7 | 7 |
| Detox findings | 7 | 17 | 16 |
| Urologic findings | 7 | 12 | 13 |
| Variants matched | 123 | 274 | 473 |
| Cataloged variants matched | 14 | 44 | 38 |

Cross-assay genotype concordance at curated loci both assays read: 318 of 320.
The two exceptions are one array strand-convention difference (rs10993994) and
one CYP2D6/CYP2D7 paralog locus where the array probe is unreliable
(rs1135840). The one detox difference, CAT rs1001179, is a locus the array does
not carry.

HG001 (HiFi DeepVariant VCF), CYP2D6: Poor Metabolizer, activity score 0.0,
matching GeT-RM. Before: Intermediate, 1.0.

## Behavior to know about

* **CYP2D6 on a genome:** a Normal call is never withheld. The two deletion
  sites are read from a matching variant record, a covering reference block at
  adequate depth from a local-assembly caller (DeepVariant, GATK, Strelka), or
  an indel-vouching mask. Where none exists the Normal result stands and the
  report adds a "Deletion sites not read" note naming them. Arrays are unchanged.
* A pileup caller's reference block (bcftools, samtools) does **not** exclude a
  short indel; an unidentified caller supports no negative claim.
* `--callable-regions-vouch-indels` is the operator's statement that the BED
  covers small indels. GIAB v4.2.1 high-confidence regions do.

## Still open

* Evidence layer: carrier `evidence_state` still reads "not_tested" for a locus
  resolved by a mask (the bucket says negative). Reconciling them is its own change.
* Not detectable from a VCF at any depth: CNV/SV, CYP2D6 copy number and
  hybrids, repeat expansions, mtDNA heteroplasmy. These need reads.
* D2 (BTK findings-first label/grouping, `report/findings_first.py:1087`,
  `econ/finding_routing.py:267`) was not reproduced or changed.

## The six carrier rows that were `UNRESOLVED` (researched 2026-10-06)

| rsID | Finding | Outcome |
|---|---|---|
| rs1800546 ALDOB | ClinVar VCV464 c.448G>C p.Ala150Pro (legacy A149P), P/LP; minus-strand gene, plus-strand C>G | pathogenic allele `G` |
| rs80338686 BTD | label Q456H, but the rsID is p.Arg518Ser/Cys | re-keyed to rs80338685 (Q456H = NM_001370658.1 p.Gln436His, c.1308A>C, VCV1902, P/LP); rs80338686 stays quarantined |
| rs63750449 MLH1 | ClinVar: Benign / Likely benign / conflicting missense at Lys618, not a Lynch splice variant | retired from the screen (gene-detection covers Lynch) |
| rs763035 HLA proxy | not a B*57:01 tag; rs2395029 is, read by `pgx/hla.py` | retired |
| rs121909001 CFTR | redundant representation of F508del | reported as excluded, not untested |
| rs642961 IRF6 | associated allele A (Rahimov 2008, GWAS Catalog) is also the GRCh38 reference base | pathogenic allele `A`, dosed by orientation; allowlisted with evidence |

HG002 carrier loci untested: 47 before this work, 3 after (FLG in a difficult
region, G6PD on chrX which the benchmark VCF lacks, BRCA1 5382insC).

## Tests added

`test_wgs_mask_reaches_modules`, `test_indel_sites_from_callset_evidence`,
`test_cyp2d6_deletion_alleles`, the variant-only arm of
`test_wgs_report_parity` (the representation the old parity test could not
produce), symbolic-ALT cases in `test_wgs_block_reachability`, half-call cases
in `test_clinical_variants` and `test_genome_input`.

<!-- SPDX-FileCopyrightText: 2026 Conall R. Aque -->
<!-- SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0 -->
<!-- Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19). -->
