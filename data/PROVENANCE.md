# Data provenance

> **Disclaimer.** For Research Use Only — Not for Clinical Decision-Making. Research-grade software, not clinically validated. Nothing here is medical advice: take any result to a practicing physician or a certified genetic counselor or clinical geneticist before acting on it. Provided as is and used at your own risk; the author accepts no liability for decisions made from these results (see LICENSE Sections 18–19). See [DISCLAIMER.md](../DISCLAIMER.md) and [LICENSE](../LICENSE) Sections 18–20.

## `LifeTable_USA_Mx_2015.csv`

US 2015 age-specific all-cause mortality hazard rates (`Mx`), by sex and total.

* **Retrieved:** 2026-08-19
* **From:** https://raw.githubusercontent.com/DARTH-git/cohort-modeling-tutorial-timedep/main/data/LifeTable_USA_Mx_2015.csv
* **Used by:** `econ/methods/engine.py` and `econ/methods/markov.py` (among others; `docs/reference/program/data.md` lists every reader) — background mortality in the cohort
  state-transition model, so that a prevented disease event is not credited
  with quality-adjusted life-years the person would not have lived to collect.
* **Modified:** no — vendored byte-for-byte so the model runs offline and so any
  future mismatch can be traced to the model rather than to the input.

The DARTH tutorial derives this file from the Human Mortality Database. The
model reads ages 25–99 at run time; the file itself is unfiltered.

Underlying method reference: Alarid-Escudero F, Krijkamp EM, Enns EA, et al.
*A Tutorial on Time-Dependent Cohort State-Transition Models in R Using a
Cost-Effectiveness Analysis Example.* Med Decis Making 2023;43(1):21-41.
PMID:36112849, doi:10.1177/0272989X221121747.

## `uniprot_gene_map.tsv.gz`

UniProt accession → primary gene symbol for the reviewed (Swiss-Prot) human
proteome. Two tab-separated columns, no header, 20,283 rows, 126 KB gzipped.

* **Retrieved:** 2026-09-06
* **From:** https://rest.uniprot.org/uniprotkb/stream?query=reviewed:true+AND+organism_id:9606&fields=accession,gene_primary&format=tsv
* **Used by:** `risk/novel_variants.py` — `gene_for_uniprot()`, to name the gene
  behind a predicted-damaging variant. AlphaMissense reports a UniProt accession
  and an Ensembl transcript but no gene symbol, so without this join every
  whole-genome prediction outside the 18 curated ACMG accessions was reported
  with no gene name at all.
* **Modified:** yes — the header row is dropped, rows with an empty gene symbol
  are dropped, and the remainder is sorted and deduplicated. No symbol is
  altered. The retrieval and filter are one shell pipeline, reproducible from
  the URL above.
* **License:** CC BY 4.0 (UniProt). Attribution: The UniProt Consortium.
  *UniProt: the Universal Protein Knowledgebase in 2025.* Nucleic Acids Res
  2025;53(D1):D609-D617. PMID:39552041, doi:10.1093/nar/gkae1010.

Coverage measured against the accessions AlphaMissense actually emits: 822 of
826 distinct accessions in a 3M-row sample, 99.5%. The four misses are one
header artifact, one blank, and two TrEMBL-only accessions absent from
Swiss-Prot by construction. Curated entries in `UNIPROT_TO_GENE` take precedence
where they exist, because they were resolved against this repository's own
tables and pick canonical isoforms deliberately.

## `y_phylogeny_overlay.tsv` — corrections beside the Y-chromosome table

* **Status:** `REVIEW_REQUIRED`, the state of the table it corrects. It names the table's own clades and markers, so
  it is registered with the table (`core/data_licence.py`, `y_phylogeny`) and a commercial build drops both.
* **Contents (D8, 2026-11-23):** 39 exclusions (a marker's vote withheld at a clade) and 4 routes (a table clade the
  backbone reaches under R1b), each with its evidence and how strong it is. The table's rows are unchanged; decided by
  the coordinator on the project's delegation.
* **Sources of the evidence:** HG00096's chrY readings from the public 1000 Genomes DRAGEN BAM, read on 2026-10-27
  (`docs/research/ancient_dna/README.md`, sections 9 and 10), and the GRCh38 reference Y in the Ensembl primary
  assembly, release 112, read by `python -m tools.research.y_reference_donor`.

## `y_reference_bases.tsv` — where the GRCh38 reference Y is not the Y table's ancestral allele

* **Status:** `REVIEW_REQUIRED`, the state of the table it is derived from (`core/data_licence.py`, `y_phylogeny`): it lists
  reference bases at the table's own positions, so it is registered with the table and a commercial build drops both.
* **Contents (D8c, 2026-11-24; three rows added by D8e, 2026-11-26):** 457 rows of 72,417 distinct GRCh38 positions (the table's 72,407 and ten more that only the backbone's coordinates name): the 431 markers of the reference
  donor's own line (the reference carries the derived allele, M269 among them; D8e's M5576, M5577 and M3690 are three of them), 22 the table lists on the other strand and 4
  where the table and the reference match on neither allele. Every other position's reference base is the ancestral allele of
  the first table row there (`core/y_reference.py` states the rule). It exists so a gVCF reference block at a marker with no
  rsID can be read as a vote. Decided by the coordinator on the project's delegation.
* **Source:** the chrY sequence of the Ensembl release-112 GRCh38 primary assembly (57,227,415 bases), read by
  `tools/builders/build_y_reference_bases.py`; its SHA-256 is in the file's header. The 1000 Genomes analysis-set reference
  (`GRCh38_full_analysis_set_plus_decoy_hla`) has the same base at all 72,407 table positions (the ten D8e added were read from the project's own GRCh38 reference only). No base is inferred or lifted.

## `y_positions_grch37.tsv` and `y_reference_bases_grch37.tsv` — the Y table on GRCh37

* **Status:** `REVIEW_REQUIRED`, the state of the table they are derived from (`core/data_licence.py`, `y_phylogeny`): they hold the table's own positions in another
  assembly, and the bases of the GRCh37 chrY at them, so they are registered with the table and a commercial build drops all three.
* **Contents (D8d, 2026-11-25):** `y_positions_grch37.tsv` maps 72,380 of the table's 72,407 distinct GRCh38 positions to one GRCh37 position each; 27 are not listed (1 falls in no
  chain block; 26 where the hg19 base is neither allele of a marker there: the 22 the table lists on the other strand and 4 where table and reference match neither, the same 26 as in
  `y_reference_bases.tsv`). `y_reference_bases_grch37.tsv` lists the 431 lifted positions where the hg19 base is not the ancestral allele of the first table row there (all of them
  the reference donor's own line. The count equals GRCh38's 431 donor-line positions, but the sets are not the same: 414 are in both, and the two references carry a different base at 34 positions the builds share, 17 each way, so each build has its own sidecar). Decided by the coordinator's delegation (D8d is the follow-up to D8c).
* **Source, both public:** the UCSC `hg38ToHg19.over.chain.gz` (1,246,411 bytes) and the UCSC hg19 `chrY.fa.gz` (8,276,338 bytes), fetched 2026-11-25; their SHA-256 are in the files' headers and in
  `build-notes/lane-d.md` (Download 10). The seven rsID-less backbone markers of `data/y_haplogroup_coordinates.tsv` lift to the GRCh37 positions that file already holds
  (Ensembl's mapping), and the hg19 base at each is its ancestral allele or the donor's derived one. Built by `tools/builders/lift_y_positions.py` and
  `tools/builders/build_y_reference_bases.py --build grch37`; a test regenerates both when the sources are on the machine.

## `y_haplogroup_coordinates.tsv` — the Y backbone's markers on both builds

* **Status:** this project's own coordinates (the backbone's GRCh37 positions are its literal), with GRCh38 positions lifted through public assembly mappings; no third-party marker table is copied (`core/y_coordinates.py`).
* **Contents:** 20 rows. Seven T-lineage markers (2026-09-12) were lifted through Ensembl's assembly-mapping endpoint and agree with an independently maintained ISOGG hg38 table (agreement, not copied). Thirteen (D8e, 2026-11-26) are the backbone markers that had no GRCh38 address at all:
  M5576, M5577 (CT), M3690 (CF), M2313, CTS11667 (NO), M1530 (O), M232 (N), P326, PF5525, PF5531 (LT), M3242 (G), M155 and M156 (E). Without them a GRCh38 file could not read the backbone levels they define.
* **Source of the thirteen:** the UCSC `hg38ToHg19.over.chain.gz` read the other way, GRCh37 to GRCh38 (its SHA-256 is in the header of `y_positions_grch37.tsv`), by `tools/builders/lift_y_backbone.py`. Each GRCh38 base was read from the chrY sequence named in the header of
  `y_reference_bases.tsv` and is the marker's ancestral or derived allele; a marker for which it is neither is left without a coordinate. Three of the thirteen (M5576, M5577, M3690) carry the DERIVED allele on the GRCh38 reference, as the donor's line does, so `y_reference_bases.tsv` lists them. A test re-derives the rows when the chain and the reference are on the machine.

## `lab_loinc_map.tsv` — LOINC codes for the catalog's lab markers

* **Status:** reviewed, `PERMITTED_WITH_ATTRIBUTION` (`core/data_licence.py`, `lab_loinc_map`).
* **What it is:** 71 LOINC codes mapped to 55 of the 56 lab markers in the biomarker catalog (`omega3_index` has none), each row
  holding the code, our marker id, LOINC's own long common name and short name unchanged, the LOINC version (2.83) and, where the
  code is silent on something the catalog assumes, a qualifier. Six codes that were looked at and left out are listed, with
  reasons, in `tools/research/build_lab_loinc_map.py`.
* **Source and license:** the names were read on 2026-11-23 from the National Library of Medicine's public Clinical Table Search
  Service, which serves the LOINC table (version 2.83, dated 2026-08-19). LOINC is free for commercial and non-commercial use under
  https://loinc.org/kb/license, provided a product that includes LOINC content carries the notice in `LOINC_short_license.txt`,
  leaves LOINC's fields unchanged and shows an official name with a code. Nothing from the LOINC parts, hierarchies or RELMA files
  is used, and no third-party content (SNOMED CT, survey instruments) is in the table.

## `fhir_export_loinc.tsv` — the LOINC codes the FHIR export writes

* **Status:** reviewed, `PERMITTED_WITH_ATTRIBUTION` (`core/data_licence.py`, `fhir_export_loinc`).
* **What it is:** the 33 LOINC codes `core/fhir_export.py` can write (22 tests with their LOINC status, 11 answer codes), each row holding the
  code, its kind, LOINC's own long common name unchanged, the status, the LOINC version (2.83) and what the export uses it for. A code the
  table does not hold cannot be written, and a test pins the table to exactly the codes the module writes. Three codes have status TRIAL
  (84413-4, 81247-9, 81252-9): they are the HL7 Clinical Genomics guide's own.
* **Source and license:** each code was looked up one by one on 2026-11-26 on HL7's public terminology server (LOINC version 2.83, dated
  2026-08-19). The license is the one `lab_loinc_map.tsv` records: the notice in `LOINC_short_license.txt` goes with the table and into the
  narrative of every bundle the export writes, LOINC's fields are unchanged, and each code is shown with its official name. The earlier export
  wrote three codes that are not what it said (two do not exist in LOINC 2.83 and one is a document-section code), and they are not in the table.

## `y_phylogeny.tsv` — Y-chromosome clade/marker table

* **Status:** `REVIEW_REQUIRED` — provenance not recorded at build time.
* **Contents:** 73,142 marker rows across 9,682 clades, added in commit
  `88a5f98`.
* **What is known:** the table was assembled during the deep Y-haplogroup
  work in that commit; GRCh38 coordinates for the deep markers were obtained
  by Ensembl REST assembly mapping from GRCh37, and `core/y_phylogeny.py`
  derives topology from standard haplogroup nomenclature rather than from any
  supplied tree structure.
* **What is NOT known, and must be established before commercial use:** the
  specific upstream tree the clade/marker associations were taken from, its
  version, and its license. `core/y_phylogeny.py` cites *Feist Publications v.
  Rural Telephone* as its basis and refers to "the source" without naming it.
  **A Feist argument that cannot identify its source is not a defense**, and
  Feist in any case reaches only US copyright — it does not reach contractual
  terms, and it does not reach the EU sui generis database right, which is
  directly relevant if the upstream tree is European in origin.
* **Required action:** identify and record the upstream source and version, or
  regenerate the table from a stated-license source with a checked-in builder
  script. Until then this table should be treated as unresolved for
  redistribution and commercial use.
* **Recorded:** 2026-09-13, during the production-readiness IP audit.

## `econ/mortality/ssa_period_life_table_2023_TR2026.csv`

* **What:** US Social Security Administration period life table, 2023 data from the 2026 Trustees Report (q_x and published e_x by single year of age and sex).
* **Why vendored:** read at run time by `econ/lifetime/mortality.py` and `econ/pathways/cancer/palb2_surveillance.py`; the source CDN refuses automated fetches (see `tools/builders/pin_ssa_life_table.py`), so the pinned file is the reference.
* **Pin:** sha256 `d8957ba12ab28321c468a6b04234b878c1ce5a09985477baa326203464e81d77` (also in `econ/lifetime/dataset_registry.py`); provenance beside it in `ssa_period_life_table_2023_TR2026.provenance.json`.
* **License:** US government work (see the registry's license note).
* Committed 2026-09-26 by exact-path exception; it had been ignored by the blanket `*.csv` rule, so a clean clone lacked it.

## `gene_detection/` — transcript models and ClinVar records for the gene-detection report section

Built by `tools/builders/build_gene_detection_data.py` (reproducible from the raw responses it caches); consumed by `risk/gene_detection`. Checksums
of every file are in `gene_detection/provenance.json` and pinned by `tests/unit/test_gene_detection_screen.py`.

* **`transcripts.json`** — per gene, the MANE Select transcript: exons, start/stop codon coordinates, a protein checksum, and the GRCh38
  plus-strand sequence of every exon with 1,000 bases either side.
  * **Retrieved:** 2026-10-04, Ensembl REST (`lookup/id`, release 116) for the structure; the sequence is cut from the repository's own GRCh38
    FASTA and was checked, window by window, to be identical to Ensembl REST `sequence/region`.
  * **Checked before it was written:** the transcript is MANE Select for the RefSeq transcript named in `genes.json`; the CDS built from the
    windows translates to the Ensembl protein exactly (BRCA1: 1,863 residues).
  * **License:** Ensembl data are freely available (EMBL-EBI terms); the genome sequence is distributed by NCBI and Ensembl without use
    restrictions. The windows are short excerpts around exons, not the assembly.
* **`clinvar/<GENE>.tsv.gz`** — every germline-classified ClinVar record inside the gene's transcript span, benign through pathogenic, with the
  VCV and RCV accessions and ClinVar's own variant name.
  * **Retrieved:** 2026-10-04 from the ClinVar weekly archive file `clinvar_20260923.vcf.gz` (Last-Modified 2026-09-24 09:07:02 GMT) by remote
    tabix over the gene span; classification, review status and molecular consequence are the VCF's. RCV accessions and the variant name come
    from E-utilities `esummary` for the same variation ids. This is the SAME ClinVar release the screening table
    (`reference/clinvar/clinvar_plp_grch38.tsv.gz`) was distilled from, which is why the two sections of a report cannot disagree about a
    variant; `tests/unit/test_gene_detection_screen.py` checks it row by row whenever the table is installed.
  * **Modified:** no classification is altered. Alleles are given a second, canonical key (minimal, shifted left) so a caller's right-aligned
    indel finds the record.
  * **License:** NCBI ClinVar is in the public domain.
* **Refresh:** `python3 -m tools.build_gene_detection_data --all --release YYYYMMDD` after choosing a newer weekly archive. The report says
  when its ClinVar records are more than three months old.


* **Genes shipped (2026-10-04):** BRCA1 and the 26 genes of the ten selected conditions (F5, F2, G6PD, TTR, APOL1, COL4A3, COL4A4, COL4A5, HFE, VWF, MYH7, MYBPC3,
  TNNT2, TNNI3, TPM1, ACTC1, MYL2, MYL3, TTN, LMNA, BAG3, FLNC, RBM20, DES, SCN5A, PLN), each a MANE Select transcript checked by the builder, from the same
  ClinVar release (20260923). `conditions.json` is authored from per-condition evidence dossiers (a separate repository, `genomelens-conditions`); every sentence
  in it carries claim ids and the PMIDs of the rows behind them.
* **Second batch (2026-10-05):** BRCA2, MLH1, MSH2, MSH6, PMS2, LDLR, APOB, PCSK9, HBB, PKD1, PKD2, PKP2, DSP, DSG2, DSC2, HMBS, FBN1, ENG, ACVRL1, SMAD4, GCK, HNF1A, HNF4A added the same way (50 genes in all at that date; `data/gene_detection/clinvar/` holds 126 today).

## `intelligence_transcripts/` — transcript models and ClinVar records for the Neurodevelopment section's rare-variant list

Built 2026-11-26 by the same builder as `gene_detection/` (`tools/builders/build_gene_detection_data.py`) for 36 of the 38 genes of `intelligence_markers.json`; consumed by `risk/gene_rare_variants.py`, which names each rare variant's effect on the protein.
It is a separate folder so that these genes do not each get a gene-detection report section of their own. Reproduce with
`python3 tools/builders/build_gene_detection_data.py --registry data/intelligence_transcripts/genes.json --out data/intelligence_transcripts --all` (it needs the GRCh38 FASTA; the builder's own docstring lists everything it reads).
Checksums of every file are in `provenance.json` and pinned by `tests/unit/test_intelligence_transcripts_data.py`.

* **`genes.json`** — the registry the build read: per gene the Ensembl MANE Select transcript and version, its RefSeq transcript and protein, the exon-window flank (1,000 bases) and the ClinVar release (20260923). The transcript ids come from Ensembl REST
  (`lookup/symbol`, release 116) and were cross-checked against NCBI's MANE summary v1.5 (`MANE.GRCh38.v1.5.summary.txt.gz`, 1,115,288 bytes, Last-Modified 2025-12-04), which is the authority Ensembl copies.
* **`transcripts.json`**, **`clinvar/<GENE>.tsv.gz`** — as for `gene_detection/` above: the MANE Select transcript with its exon windows (the sequence is the repository's GRCh38 FASTA, each window checked identical to Ensembl REST `sequence/region`; the CDS translates to
  the Ensembl protein exactly), and every germline-classified ClinVar record inside the transcript span from the same weekly archive file (`clinvar_20260923.vcf.gz`, Last-Modified 2026-09-24 09:07:02 GMT), 25,039 records in all. Retrieved 2026-11-26.
  * **Why the ClinVar records are vendored here:** nothing at run time reads them; they are the outside check, so that a test can recompute the validation below and a change to the annotator or a model that moves one record fails the suite.
  * **License:** as for `gene_detection/`: Ensembl data are freely available (EMBL-EBI terms), the genome sequence carries no use restriction, NCBI ClinVar and the MANE summary are in the public domain.
* **`validation.json`** — the annotator compared with ClinVar's own variant names and consequences over every record (`risk/gene_detection/validate.py`), per gene. In all 36 genes: **single-base c. names 21,683 of 21,683**, single-base p. names 17,129 of 17,155, indel c. names
  3,018 of 3,053, indel p. names 2,240 of 2,444, consequences 24,909 of 24,975; 269 records in ClinVar's repeat-count notation, 29 titled on another transcript and 5 the annotator cannot name are counted apart. Every gene clears the bars `tests/unit/test_gene_detection_validation.py` sets for the
  other gene data. **What it does not show:** the comparison covers ClinVar's records, which are enriched for disease variants, and the names of insertions and deletions agree less than single-base names, because the same change can be written more than one way at a repeat.
* **The two genes without a model:** HLA-DRB1 is read in the report's HLA section, because short reads map poorly in that region. SHANK3's MANE Select transcript (ENST00000710353.1, NM_001372044.2, 1,806 residues) lies on the fix patch HG1311_HG2539_PATCH, which variant files
  are not aligned to, and the transcript on chromosome 22 itself (ENST00000692848.2) encodes 1,792 residues, so a protein name built from it could be wrong where they differ (Ensembl REST, checked 2026-11-26). SHANK3's rare variants are listed with their frequency, scores and ClinVar status, and their effect on the protein is not named (`NO_PROTEIN_NAMES`).
* **`lift_grch37_to_grch38.tsv.gz`**, **`lift_validation.json`** (D28b, 2026-11-27) — the move of a GRCh37 allele to GRCh38 for the 38 genes, so the rare-variant list can read the project's GRCh37 files (`risk/grch37_lift.py`). 61 segments (GRCh37 0-based half-open stretch and the offset to add) built by `tools/builders/build_grch37_gene_lift.py`
  from the UCSC `hg38ToHg19.over.chain.gz` (1,246,411 bytes, SHA-256 `14a712e8e147d9fc8e9d87d51977b46f6f8ddb93efbe5d0843d86b6205f587b1`, the file fetched for the Y lift on 2026-11-25 and not fetched again) read the other way, over the genes' GRCh37 spans widened by 1,000 bases. A stretch is kept only where the best
  chain maps it one to one on the same chromosome and strand; of 10,255,488 bases 10,255,435 are kept and 53 have no block. A test re-derives the table when the chain is on the machine.
  * **Checked against ClinVar's own two assemblies** (`lift_validation.json`): the same Variation ID in `clinvar_20260928_GRCh37.vcf.gz` and `clinvar_20260928_GRCh38.vcf.gz`. Of the 27,284 ACGT variants of at most 50 bases that lie inside the genes' spans on both, **27,284 move, the GRCh38 reference holds the allele's reference bases for all of them, and 27,283 land exactly
    where ClinVar puts them on GRCh38** (23,686 of 23,686 substitutions, 3,597 of 3,598 insertions and deletions); the one other (CUX1, Variation 1255433) is a run of C that the two references count differently.
  * **At run time** each allele is also checked against the installed `reference/genome/GRCh38.fa` and written the way gnomAD writes it; one whose reference bases differ, or that is not inside a kept stretch, is left out and never looked up. On six public GRCh37 genomes (PGP, hg19) 104,642 of 105,022 alleles in the spans (99.64%) were moved.
  * **License: UNREVIEWED, and a commercial build leaves it out** (`core/data_licence.py`, `grch37_gene_lift`; not legal advice). Read 2026-11-27 on UCSC's own pages: the license page says raw table data are free for public and commercial use and names the liftOver chain files as the exception; the README of `goldenPath/hg38/liftOver/` says the chain files are free for non-commercial use by independent researchers and nonprofit organizations, any other use needs a commercial license from UCSC (an independent researcher does not work for the benefit of a for-profit organization), a download implies an EULA that has not been read, and a redistributed chain file must carry the README. Nothing there says whether 61 rows of offsets derived from a chain file are a chain file. So the state fails closed: the commercial export drops the table, and a GRCh37 file then gets one sentence ("... the table that moves its positions to GRCh38 is not in this build ...") instead of the list; a GRCh38 file is not affected, and a checkout (the user's own runs) keeps the table: only `tools/build_commercial_release.py` drops it, and an individual's non-commercial use of his own files is what the terms allow. The Y tables (`y_positions_grch37.tsv`, the GRCh37 backbone) rest on the same chain and carry the same question under `y_phylogeny`.

<!-- BEGIN identifier-table-releases: written by tools/builders/table_release.py from data/identifier_table_releases.json; do not edit by hand -->

## Identifier tables and the source release each reflects

A table of rsIDs, alleles, genes or classifications copies a database as it was on some day. This section says which release each one copied, so that it can be checked against the right one. A release is written only when it can be established (a builder reads NCBI's own build and update time when it writes the table); otherwise the words are `unknown, rebuild needed`. The same facts are in `data/identifier_table_releases.json`, and `tests/unit/test_identifier_table_releases.py` fails when a table has none.

| Table | How it was made | Source release |
|---|---|---|
| `data/allele_reconciliation.tsv` | derived from `data/carrier_coordinates.tsv`, `data/clinvar_named_variants.tsv`, `data/dbsnp_alleles.tsv`, `data/hla_tag_plus_strand_ref.tsv`, `data/pgx_plus_strand_ref.tsv`, `data/rsid_gene_map.tsv`, `data/snp_database.json` by `tools/builders/build_allele_reconciliation.py` | derived |
| `data/carrier_coordinates.tsv` | edited by hand (no builder is committed) | unknown, rebuild needed |
| `data/clinvar_named_variants.tsv` | built by `tools/builders/refresh_clinvar_variants.py` | unknown, rebuild needed |
| `data/coordinate_quality.tsv` | derived from `data/carrier_coordinates.tsv`, `data/clinvar_named_variants.tsv`, `data/dbsnp_alleles.tsv`, `data/hla_tag_plus_strand_ref.tsv`, `data/pgx_plus_strand_ref.tsv`, `data/snp_database.json` by `tools/audit/audit_coordinate_quality.py` | derived |
| `data/curated_indel_coordinates.tsv` | edited by hand (no builder is committed) | unknown, rebuild needed |
| `data/curated_row_orientation.tsv` | derived from `data/curated_site_frequencies.tsv`, `data/rsid_grch38_coordinates.tsv`, `data/snp_database.json` by `tools/builders/build_curated_row_orientation.py` | derived |
| `data/curated_site_frequencies.tsv` | carries its own source and version | per row |
| `data/dbsnp_alleles.tsv` | built by `tools/builders/refresh_dbsnp_alleles.py` | unknown, rebuild needed |
| `data/dbsnp_alleles_extra.json` | carries its own source and version | per file |
| `data/hla_tag_plus_strand_ref.tsv` | edited by hand (no builder is committed) | unknown, rebuild needed |
| `data/multiallelic_intent.tsv` | derived from `data/allele_reconciliation.tsv`, `data/carrier_coordinates.tsv`, `data/clinvar_named_variants.tsv`, `data/dbsnp_alleles.tsv`, `data/snp_database.json` by `tools/builders/resolve_multiallelic_intent.py` | derived |
| `data/pgx_plus_strand_ref.tsv` | edited by hand (no builder is committed) | unknown, rebuild needed |
| `data/ref_alt_swap_classification.tsv` | derived from `data/allele_reconciliation.tsv`, `data/clinvar_named_variants.tsv`, `data/dbsnp_alleles.tsv`, `data/snp_database.json` by `tools/audit/classify_ref_alt_swaps.py` | derived |
| `data/rsid_gene_map.tsv` | built by `tools/builders/refresh_rsid_map.py` | unknown, rebuild needed |
| `data/rsid_grch37_reference_bases.tsv` | derived from `data/rsid_grch38_coordinates.tsv` by `tools/builders/build_grch37_reference_bases.py` | derived |
| `data/rsid_grch38_coordinates.tsv` | carries its own source and version | per row |
| `data/snp_database.json` | edited by hand (no builder is committed) | unknown, rebuild needed |
| `data/strand_register.tsv` | carries its own source and version | per row |

- `data/allele_reconciliation.tsv`: The program's stored alleles compared with those tables. Its release is that of the tables it is derived from, each listed in this section.
- `data/carrier_coordinates.tsv`: dbSNP SPDI positions and alleles, left-aligned and checked against reference/genome/GRCh38.fa by core/variant_norm.py. No builder is committed (its header says so), so the dbSNP release the SPDI strings came from was not recorded and cannot be recovered. Last changed by commit ea457939 on 2026-11-13. A rebuild needs a builder first.
- `data/clinvar_named_variants.tsv`: ClinVar through NCBI E-utilities (esearch and esummary, db=clinvar), with dbSNP esummary for the alleles. No release of the source was recorded when it was written, and none can be recovered from the file. Last changed by commit b6db0803 on 2026-11-24, so it reflects ClinVar as of that day or earlier. A review on 2026-11-28 found one classification (VCV 4288) that differs from ClinVar's current one; the row is unchanged here. The next run of the builder records the release.
- `data/coordinate_quality.tsv`: The program's stored coordinates compared with those tables. Its release is that of the tables it is derived from, each listed in this section.
- `data/curated_indel_coordinates.tsv`: Canonical left-aligned GRCh38 positions and alleles for curated insertion and deletion rows, REF-checked against the GRCh38 assembly by core/variant_norm.py (2026-12-03). No builder is committed; the dbSNP release the positions were taken from was not recorded and cannot be recovered. The REF of each row was verified against reference/genome/GRCh38.fa on 2026-12-03 (tests/unit/test_curated_indel_coordinates_e_298.py repeats that check where a public GRCh38 FASTA is named). A rebuild needs a builder first.
- `data/curated_row_orientation.tsv`: Each curated row's letters against dbSNP's GRCh38 plus-strand alleles; the gene's strand, where the rule needs it, from NCBI Variation API refsnp records read 2026-11-30 (bytes and SHA-256 per record in the table). Its release is that of the tables it is derived from, each listed in this section; the refsnp records are dbSNP as served on 2026-11-30.
- `data/curated_site_frequencies.tsv`: Ensembl REST /variation/homo_sapiens?pops=1: 1000 Genomes phase 3 allele frequencies (all 2,504 people; Europeans), or gnomAD genomes or exomes where 1000 Genomes lists none, per GRCh38 plus-strand letter. Each row's `source` column names the dataset its frequencies come from (1000 Genomes phase 3 is a fixed release; the gnomAD version is not recorded), and the header line names the day they were retrieved; the Ensembl release is not recorded.
- `data/dbsnp_alleles.tsv`: dbSNP through NCBI E-utilities (esummary, db=snp) and the refsnp API: the GRCh38 position, REF and ALTs of each rsID. No release of the source was recorded when it was written, and none can be recovered from the file. The builder's list of GRCh38 accessions is labeled "as of dbSNP b157", which is a check on the accessions and not a record of the build the rows came from. Last changed by commit 40adef8c on 2026-11-11. The next run of the builder records the release.
- `data/dbsnp_alleles_extra.json`: Ensembl REST /variation/human/{rsid}, GRCh38 allele strings. Its `source` key names the service and the day the alleles were retrieved; the Ensembl release is not recorded.
- `data/hla_tag_plus_strand_ref.tsv`: The plus-strand reference base of each HLA tag rsID. No file, header or builder says which reference or database release the bases were read from. Last changed by commit 3298208d on 2026-09-08.
- `data/multiallelic_intent.tsv`: Which ALT of a multiallelic site each stored allele stands for. Its release is that of the tables it is derived from, each listed in this section.
- `data/pgx_plus_strand_ref.tsv`: The plus-strand reference base of each pharmacogene rsID. No file, header or builder says which reference or database release the bases were read from. Last changed by commit 5c1e7846 on 2026-11-24.
- `data/ref_alt_swap_classification.tsv`: How each stored allele that equals the reference base is classified. Its release is that of the tables it is derived from, each listed in this section.
- `data/rsid_gene_map.tsv`: dbSNP through NCBI E-utilities (esummary, db=snp): the genes each rsID lies in. No release of the source was recorded when it was written, and none can be recovered from the file. Last changed by commit 5c1e7846 on 2026-11-24. The next run of the builder records the release.
- `data/rsid_grch37_reference_bases.tsv`: The GRCh37 base at each GRCh37 placement in the coordinate registry, read from the UCSC hg19 sequence. Its rsIDs, GRCh37 positions and registry REF come from the coordinate registry, whose release is listed in this section. The bases come from a fixed assembly (UCSC hg19, GRCh37), whose archive SHA-256 and chr1 length the file's header records.
- `data/rsid_grch38_coordinates.tsv`: dbSNP esummary, by rsID. Each row names its source, the version (a date) it was read on, the RefSeq accession and the build, in the columns listed here.
- `data/snp_database.json`: Hand-curated rows keyed by dbSNP rsID; the alleles are checked against data/dbsnp_alleles.tsv by core/allele_audit.py. No dbSNP build is recorded for its rsIDs or alleles. The rows are edited by hand and often (last by commit ffd3f17f on 2026-11-27), so a single release would not describe the file; its alleles are checked against data/dbsnp_alleles.tsv, whose release is the one to establish.
- `data/strand_register.tsv`: The plus-strand reference and alternate letters of the rsIDs whose genotype is read once on the plus strand when a file is parsed and, where there is one, the coding-strand change they stand for. Each row's `basis` column names the dbSNP build its two letters were read from (build 157, GRCh38 plus strand); the table was written by hand (no builder is committed), and `tests/unit/test_genotype_strand.py` checks the letters against the committed `data/dbsnp_alleles.tsv`.

<!-- END identifier-table-releases -->
