# Use rights of third-party components

> **Disclaimer.** For Research Use Only — Not for Clinical Decision-Making. Research-grade software, not clinically validated. Nothing here is medical advice: take any result to a practicing physician or a certified genetic counselor or clinical geneticist before acting on it. Provided as is and used at your own risk; the author accepts no liability for decisions made from these results (see LICENSE Sections 18–19). See [DISCLAIMER.md](../DISCLAIMER.md) and [LICENSE](../LICENSE) Sections 18–20.

GenomeLens can use many data sets, reference files, external programs and local AI models that other people
make. Each has its own terms. This page lists, for each one, what it lets the program do and what its
provider's terms say about educational or research use and about commercial use.

This table summarizes third-party terms as published by each provider; it is not legal advice.

It does not cover the license of GenomeLens itself, which is set out in [LICENSE](../LICENSE): GL-NCREL 1.0
(LicenseRef-GenomeLens-NCREL-1.0). Whatever terms GenomeLens is released under, they cannot grant rights in a component that its provider
has not granted. Each component stays under its provider's terms.

## How to read the table

**Commercial use** takes one of these values:

- **Allowed**: the provider's terms permit commercial use. Conditions such as attribution, keeping a notice,
  or a copyleft license on the program's own files still apply, and are given in the terms column.
- **Not allowed without a separate license from the provider**: the terms permit noncommercial use only, or
  forbid sale, so a commercial user needs the provider's own written permission.
- **Unknown**: the terms have not been verified, so no answer is given. "Quarantined" means the file has been
  taken out of this release until its terms are reviewed. "Not quarantined" means it ships or the program uses
  it, and its terms are still to be confirmed (see the notes under each table).

- **Obtained by the user; the provider's terms apply**: the release does not redistribute it. You download or build it yourself, and its provider's terms, given in
  the terms column, govern your use.

**In the release** says where the component comes from:

- **Ships**: it is a file in this repository.
- **Downloaded by the user**: it is fetched onto your own machine by `setup.py` (the flag is given) or
  installed by you. It is never in this repository.
- **Excluded**: it is not in this release.

Terms are given as the provider states them in the program's own license records (`core/data_licence.py`,
`core/caller_licensing.py`, `reference/PREDICTOR_LICENSES.md`, `THIRD_PARTY_NOTICES.md` and the per-score records in
`data/provenance/pgs_licenses*.json`). Where those records give no link to the terms, the table says so and links
the standard license text, or the download source the installer uses.

## A. Data that ships in this repository

| # | Component | What it enables | License or terms as stated by the source | Educational / research use | Commercial use | In the release |
|---|---|---|---|---|---|---|
| A1 | ClinPGx (formerly PharmGKB) clinical variant annotations (`cpic_data/`, `data/cpic_drugs_batch1.csv`) | Evidence levels and summaries behind the drug-gene findings | CC BY-SA 4.0, plus the publisher's clause: "Under no circumstances can PharmGKB data be sold for other's private or commercial use." ([data usage policy](https://www.clinpgx.org/page/dataUsagePolicy); [CC BY-SA 4.0](https://creativecommons.org/licenses/by-sa/4.0/)) | Allowed, with credit, a link to the license and share-alike | Not allowed without a separate license from the provider | Ships |
| A2 | Drug-gene guideline summaries (`data/drug_database.json`), derived from the ClinPGx export | The drug list and guideline text in the drug-gene section | Inherits CC BY-SA 4.0 and the no-sale clause from its source (same links as A1) | Allowed, as for A1 | Not allowed without a separate license from the provider | Ships |
| A3 | CPIC database tables (`data/cpic_cc0/`) | The malignant hyperthermia allele list, and the drug list a build without A1 and A2 uses | CC0 1.0 Universal. Citation requested, not required. The CPIC logo and acronym may not be used in advertising without NIH permission ([CC0 1.0](https://creativecommons.org/publicdomain/zero/1.0/); source: api.cpicpgx.org/v1) | Allowed | Allowed | Ships |
| A4 | Genotyping-array accuracy figures, Weedon et al. 2021 (`data/array_ppv/`) | The research note on a rare positive result from a chip | The publisher licenses the article CC BY-NC (reuse permitted, no commercial reuse). Numbers and a citation only are taken ([article](https://doi.org/10.1136/bmj.n214)) | Allowed, with attribution | Not allowed without a separate license from the provider | Ships |
| A5 | LOINC code tables (`data/lab_loinc_map.tsv`, `data/fhir_export_loinc.tsv`, notice in `data/LOINC_short_license.txt`) | Standard codes for lab markers and the FHIR export | LOINC License: "free of fees and royalties for any commercial or non-commercial use", provided the notice is carried, LOINC fields are unchanged and each code is shown with its official name ([LOINC license](https://loinc.org/kb/license)) | Allowed, with the notice | Allowed, with the notice | Ships |
| A6 | ClinVar gene-detection snapshots (`data/gene_detection/clinvar/`) | Gene detection without a download | ClinVar and dbSNP: no archive-level restriction. The program's record adds that individual submitters may assert their own rights, so no blanket permission exists (no terms link in the program's records; source: [NCBI ClinVar files](https://ftp.ncbi.nlm.nih.gov/pub/clinvar/)) | Allowed | Allowed | Ships |
| A7 | gnomAD-derived carrier frequencies (`data/econ/carrier_frequency_gnomad4.json`) | Carrier frequencies used in the carrier and newborn models | gnomAD: "Open / no restrictions" in the program's predictor table. The installer sends users to the [gnomAD policies](https://gnomad.broadinstitute.org/policies) page | Allowed | Allowed | Ships |
| A8 | Drug-gene allele definitions (`data/pgx_definitions/`, `data/pgx_haplotypes/`) | The drug-gene calls (star alleles and diplotypes) | CPIC allele definitions (CC0 1.0, as A3); for the genes CPIC does not define, positions and findings from published papers (the file states "facts and positions only; paper findings are cited, not copied"); site haplotypes built from public 1000 Genomes genotypes (as B9). PharmVar is linked as a reference only; no PharmVar table is in these files (see A20) | Allowed | Allowed | Ships |
| A9 | UniProt function text (`data/validation/uniprot_function_2026_04.json`) | Gene function lines in the validation records | "Creative Commons Attribution 4.0 International (CC BY 4.0) License to all copyrightable parts of our databases" ([UniProt license](https://www.uniprot.org/help/license) (read 2026-12-08)) | Allowed, with attribution | Allowed, with attribution | Ships |
| A10 | ClinGen, Orphanet and MONDO extracts (`data/clingen/`) | Gene-disease validity, inheritance modes and condition names | ClinGen: curated content "available free of restriction under the CC0 1.0 Universal" dedication, attribution requested ([ClinGen terms](https://clinicalgenome.org/docs/terms-of-use/)); Orphanet datasets: CC BY 4.0 ([Orphadata](https://www.orphadata.com/)); MONDO: CC BY 4.0 ([MONDO license](https://raw.githubusercontent.com/monarch-initiative/mondo/master/LICENSE)) (read 2026-12-08) | Allowed, with attribution | Allowed, with attribution | Ships |
| A11 | Literature dossiers (`data/literature_dossiers/`) | Draft evidence lists of numbers quoted from PubMed abstracts, for genes with no economic model | The dossiers reproduce abstract sentences verbatim, and abstracts are under their publishers' copyright. The citations (PMIDs, DOIs and titles in `data/reference/pubmed_metadata.json` and `docs/reference/SOURCES.md`) still ship | Not shipped | Not allowed without a separate license from the provider | Excluded (the clinical page then says "no draft dossier yet") |
| A12 | Genome in a Bottle sample slices and public 1000 Genomes slices (`tests/fixtures/`) | The test suite | NIST: "works of NIST employees are not subject to copyright protection in the United States" and "may be subject to foreign copyright" ([NIST statement](https://www.nist.gov/open/copyright-fair-use-and-licensing-statements-srd-data-software-and-technical-series-publications)); the 1000 Genomes slices as B9 (read 2026-12-08) | Allowed | Allowed | Ships (tests only) |
| A13 | Y-chromosome phylogeny tables (five `data/y_*.tsv` files) | Y-DNA haplogroup placement | License unknown. The program's record says the upstream tree was not recorded when the tables were built | Unknown | Unknown: quarantined | Excluded (quarantined) |
| A14 | GRCh37 gene lift table (`data/intelligence_transcripts/lift_grch37_to_grch38.tsv.gz`) | The neurodevelopment marker section on a GRCh37 file | Derived from the UCSC liftOver chain. UCSC states chain files are "free for non-commercial use" by researchers and nonprofits, and other use needs a commercial license from UCSC. Whether a derived table carries those terms is not addressed, and the download EULA is unread (no link in the program's records) | Unknown | Unknown: quarantined | Excluded (quarantined) |
| A15 | GRCh37 PharmCAT position table (`data/pharmcat/lift_grch37_pharmcat_positions.tsv.gz`) | The PharmCAT comparison on a GRCh37 file | The same UCSC chain question as A14, plus PharmCAT's data terms, which could not be retrieved | Unknown | Unknown: quarantined | Excluded (quarantined) |
| A16 | Common-drugs menu (`data/top_prescribed_drugs.json`) | The menu of common US drugs | Not reviewed. The program's record names prescription-ranking summaries as the source | Unknown | Unknown: quarantined | Excluded (quarantined) |
| A17 | Y-chromosome lineage marker tables (`data/y_haplogroup_coordinates.tsv`, `data/y_t_lineage.tsv`) | Y-DNA lineage detail for the markers these tables cover | **Compiled by the project from public sources.** Built in the project (2026-09-12). Marker names, positions and alleles are factual data. GRCh38 positions were lifted through Ensembl's REST service (Ensembl data carries no use restrictions, as B11). Agreement was checked against Yleaf v4; nothing was copied from it. The published Y tree used for the marker-to-haplogroup assignments was not recorded (typically ISOGG or YFull; ISOGG's tree states "All Rights Reserved", [ISOGG](https://isogg.org/tree/), read 2026-12-08) | Allowed | Allowed (a project compilation of facts; see the caveat on the unrecorded tree) | Ships |
| A18 | Neurodevelopment gene tables (`data/intelligence_transcripts/`) | The neurodevelopment marker section | Built from ClinVar (as A6) and Ensembl transcripts (Ensembl "imposes no restrictions on access to, or use of, the data", as B11); each gene's record in its `provenance.json` gives the source file and its SHA-256 | Allowed | Allowed | Ships |
| A19 | Derived score and calibration figures (`data/provenance/`: polygenic score empirical nulls `pgs_empirical_null_1kg_eur*.json`, score performance metrics `pgs_performance*.json`, runs-of-homozygosity calibration) | Percentiles, score accuracy notes and the runs-of-homozygosity tiers | Summary figures computed by the project from open 1000 Genomes data (as B9: available without embargo, cite the project; read 2026-12-08) and public PGS Catalog performance records (EMBL-EBI terms). No score weights or individual genotypes are included. **Research-only:** the entries for PGS000014, PGS000016 and PGS000027 (Khera et al.) in `pgs_empirical_null_1kg_eur*.json` and `pgs_performance*.json` describe scores whose authors restrict use to academic research; commercial users must contact the score authors. This label is a notice; the entries ship | Allowed, with citation | Allowed (summary figures computed by the project from open 1000 Genomes data and public PGS Catalog performance records), except the three Khera entries, which are research-only | Ships |
| A20 | PharmVar star-allele site table (`validation/public_truth/pharmvar_star_sites.json`, with its notice `pharmvar_star_sites.LICENSE.md`) | The optional GeT-RM benchmark's star-to-site table; the engine's drug-gene calls do not use PharmVar data | CC BY-SA 4.0 (database content); site Terms §3: research purposes, no sale of the data ([PharmVar](https://www.pharmvar.org), terms read 2026-12-08 by the author). Licensed separately from the program and stays under CC BY-SA 4.0 (ShareAlike) | Allowed, with attribution and share-alike | Not allowed: sale of the data (PharmVar Terms §3); the engine's drug-gene calls do not use PharmVar data | Ships |

Notes:
- The four quarantined files (A13 to A16) are out of this release until their terms are reviewed.
- In A19, the entries for three research-only scores carry a notice; everything else in those files is open. Terms
  marked "read 2026-12-08" were read on the provider's own page on that date.
- Data files the project wrote itself (its curated tables, models and text) are covered by the program's own license, GL-NCREL 1.0
  (see [LICENSE](../LICENSE)), and are not listed here.

## B. Reference data downloaded by the user (`setup.py`)

| # | Component | What it enables | License or terms as stated by the source | Educational / research use | Commercial use | In the release |
|---|---|---|---|---|---|---|
| B1 | Full ClinVar release (`--clinvar`) | The ClinVar whole-gene screen | As A6 ([NCBI ClinVar files](https://ftp.ncbi.nlm.nih.gov/pub/clinvar/)) | Allowed | Allowed | Downloaded by the user |
| B2 | gnomAD allele-frequency sites (`--gnomad`) | Population frequencies for the new-variant screen | As A7 ([gnomAD policies](https://gnomad.broadinstitute.org/policies)) | Allowed | Allowed | Downloaded by the user |
| B3 | AlphaMissense (`--alphamissense`) | Missense predictions | CC BY 4.0 ([CC BY 4.0](https://creativecommons.org/licenses/by/4.0/); source: [download](https://storage.googleapis.com/dm_alphamissense/AlphaMissense_hg38.tsv.gz)) | Allowed, with attribution | Allowed, with attribution | Downloaded by the user |
| B4 | REVEL (`--revel`) | Missense predictions | Non-commercial (contact the authors) (no terms link in the program's records; source: [download](https://rothsj06.dmz.hpc.mssm.edu/revel-v1.3_all_chromosomes.zip)) | Allowed | Not allowed without a separate license from the provider | Obtained by the user; not redistributed (`--commercial-safe` leaves it out) |
| B5 | SpliceAI precomputed scores (`--spliceai`, manual download) | Splice predictions | CC BY-NC 4.0 ([CC BY-NC 4.0](https://creativecommons.org/licenses/by-nc/4.0/); source: [download page](https://basespace.illumina.com/s/5u6ThOblecrh)) | Allowed, with attribution | Not allowed without a separate license from the provider | Obtained by the user; not redistributed |
| B6 | CADD (`--cadd`, guidance only) | Deleteriousness scores | Non-commercial (University of Washington license) (no terms link in the program's records; source: [download](https://krishna.gs.washington.edu/download/CADD/v1.7/GRCh38/)) | Allowed | Not allowed without a separate license from the provider | Obtained by the user; not redistributed |
| B7 | PGS Catalog scores PGS000014, PGS000016 and PGS000027 (Khera et al.) (`--pgs`) | Three of the polygenic scores | The score's license reads "freely available to the academic community for research use", and directs commercial users to contact the Broad Institute. The Catalog adds that scores are "used in accordance with any licensing restrictions set by the authors" ([per-score record](https://www.pgscatalog.org/rest/score/PGS000014); [EBI terms of use](https://www.ebi.ac.uk/about/terms-of-use/)) | Allowed | Not allowed without a separate license from the provider | Downloaded by the user (weights never ship) |
| B8 | The other 43 PGS Catalog scores the program uses (`--pgs`) | The remaining polygenic scores | Per-score terms: the Catalog asks users to "cite" each score and use it "in accordance with any licensing restrictions set by the authors" ([PGS Catalog](https://www.pgscatalog.org/about/), read 2026-12-08; per-score records in `data/provenance/pgs_licenses*.json`). Of all 46 scores the program uses, 3 are research-only (commercial users must contact the authors; B7) and 2 state CC BY 4.0 (PGS000705, PGS000710). Size: 1.3 GB for the full set of downloaded scoring files (93 files), 2 of them over GitHub's 100 MB file limit, which is one reason they are not redistributed | Allowed (per-score records) | Obtained by the user; the provider's terms apply | Downloaded by the user (weights never ship) |
| B9 | 1000 Genomes reference data: allele frequencies (`--pgs-af`), ancestry reference (`--ancestry` writes only a marker list; the panel is built by `tools/builders/build_kgp_pca_panel.py`), Beagle reference panels (`--beagle`) and the hs37d5 genome (`--genome37`) | Polygenic score calibration, ancestry, imputation and GRCh37 reference reads | "Data from the 1000 Genomes Project is now available without embargo"; cite the project. EMBL-EBI "places no additional restrictions on the use or redistribution of the data" beyond the data owners' ([IGSR disclaimer](https://www.internationalgenome.org/IGSR_disclaimer/); [EMBL-EBI terms](https://www.ebi.ac.uk/about/terms-of-use/)) (read 2026-12-08) | Allowed, with citation | Allowed, with citation | Downloaded by the user |
| B10 | Ancestry principal-component panel (`reference/ancestry/kgp_pca_panel.npz`), built on your machine by `tools/builders/build_kgp_pca_panel.py` | Ancestry principal components | 1000 Genomes data are open (as B9); the PGS Catalog reference panel it is built from is distributed under EMBL-EBI's terms of use ([EMBL-EBI terms](https://www.ebi.ac.uk/about/terms-of-use/), read 2026-12-08); its GRCh37 positions use the UCSC liftOver chain, which UCSC states is "free for non-commercial use" by independent researchers and nonprofit organizations, with any other use needing a commercial license from UCSC | Allowed (non-commercial for the UCSC chain) | Obtained by the user; the provider's terms apply | Downloaded by the user (built locally, never ships) |
| B11 | GRCh38 reference genome, Ensembl release 112 (`--genome`) | Reference bases for alignment-based checks | "Ensembl imposes no restrictions on access to, or use of, the data provided and the software used to analyse and present it" ([Ensembl disclaimer](https://www.ensembl.org/info/about/legal/disclaimer.html) (read 2026-12-08)) | Allowed | Allowed | Downloaded by the user |
| B12 | Beagle 5 program (`--beagle`) | Imputation of positions a chip did not test | "GNU General Public License as published by the Free Software Foundation, either version 3 of the License, or (at your option) any later version" ([Beagle page](https://faculty.washington.edu/browning/beagle/beagle.html) (read 2026-12-08)) | Allowed | Allowed (GPL terms) | Downloaded by the user |
| B13 | IPD-IMGT/HLA allele database (fetched when T1K builds its index) | HLA typing from reads | Creative Commons Attribution-NoDerivs. Commercial use is permitted; a modified version may not be distributed without permission, and mirroring is discouraged (no link in the program's records) | Allowed, with the three citations the database asks for | Allowed (no derivatives) | Downloaded by the user (never ships) |

## C. External programs (installed by the user, never bundled)

The program runs these as separate programs at the pinned version. None is in this repository or linked into
it. Terms are the license at the pinned version, from `core/caller_licensing.py` and `THIRD_PARTY_NOTICES.md`.

| # | Component (pinned version) | What it enables | License at the pin as stated by the source | Educational / research use | Commercial use | In the release |
|---|---|---|---|---|---|---|
| C1 | ExpansionHunter (v5.0.0) | Repeat expansions from reads | Apache-2.0 at v5.0.0. The default branch is PolyForm Strict 1.0.0, so a version bump loses the permission ([Apache-2.0](https://www.apache.org/licenses/LICENSE-2.0)) | Allowed | Allowed (at the pin only) | Installed by the user |
| C2 | ExpansionHunter Denovo (v0.9.0) | Novel repeat discovery | As C1 | Allowed | Allowed (at the pin only) | Installed by the user |
| C3 | Cyrius (v1.1.1) | CYP2D6 copy number and hybrid genes | As C1 | Allowed | Allowed (at the pin only) | Installed by the user |
| C4 | SMNCopyNumberCaller (v1.1.2) | SMN1/SMN2 copy number | As C1 | Allowed | Allowed (at the pin only) | Installed by the user |
| C5 | Manta (v1.6.0) | Structural variants | GPL-3.0 at the pin (PolyForm Strict on the default branch). Distributing a bundled binary would require source disclosure of the combined work ([GPL-3.0](https://www.gnu.org/licenses/gpl-3.0.html)) | Allowed | Allowed (GPL terms; at the pin only) | Installed by the user |
| C6 | GATK (4.7.0.0) | Mitochondrial and general variant calling | Apache-2.0. Its bundled third-party dependencies were not audited ([Apache-2.0](https://www.apache.org/licenses/LICENSE-2.0)) | Allowed | Allowed | Installed by the user |
| C7 | PharmCAT (v3.4.0), the program | A second drug-gene caller shown beside the program's own calls | MPL-2.0: file-level copyleft on modified files ([MPL-2.0](https://mozilla.org/MPL/2.0/)) | Allowed | Allowed | Installed by the user |
| C8 | PharmCAT's bundled data | As C7 | Governed separately from the program; no data policy is stated on PharmCAT's home page or in its license file (read 2026-12-08). Where it is drawn from them, CPIC content is CC0 1.0 (as A3) and ClinPGx/PharmGKB content is CC BY-SA 4.0 with its no-sale clause (as A1) | Allowed, under the sources' terms | Obtained by the user; the provider's terms apply | Installed by the user (with C7) |
| C9 | HLA*LA | HLA typing | GPL-3.0 ([GPL-3.0](https://www.gnu.org/licenses/gpl-3.0.html)) | Allowed | Allowed (GPL terms) | Installed by the user |
| C10 | BWA (0.7.19) | Alignment of raw reads (FASTQ input) | GPL-3.0 ([GPL-3.0](https://www.gnu.org/licenses/gpl-3.0.html)) | Allowed | Allowed (GPL terms) | Installed by the user |
| C11 | bcftools (1.24) | Pileup calling and variant-file handling | MIT/Expat, or GPL-3.0 when built with GSL (the common package-manager build is). The copy inside the pysam package is built without GSL and is MIT/Expat | Allowed | Allowed (GPL terms for a GSL build) | Installed by the user |
| C12 | Eclipse Temurin JRE 17 (jdk-17.0.21.1+2) | The Java runtime the Java tools need | GPL-2.0-only WITH Classpath-exception-2.0 | Allowed | Allowed | Installed by the user |
| C13 | StellarPGx | CYP2D6 star-allele calling | MIT ([MIT](https://opensource.org/licenses/MIT)) | Allowed | Allowed | Installed by the user |
| C14 | WhatsHap | Read-backed phasing | MIT | Allowed | Allowed | Installed by the user |
| C15 | HapCUT2 | Read-backed phasing | BSD-2-Clause | Allowed | Allowed | Installed by the user |
| C16 | OptiType | HLA typing | BSD-3-Clause | Allowed | Allowed | Installed by the user |
| C17 | mutserve (v2.0.3) | Mitochondrial heteroplasmy | MIT ([repository](https://github.com/seppinho/mutserve)) | Allowed | Allowed | Installed by the user |
| C18 | HaploGrep 3 (v3.3.2) | Mitochondrial haplogroup | MIT ([repository](https://github.com/genepi/haplogrep3)) | Allowed | Allowed | Installed by the user |
| C19 | Haplocheck (v1.3.3) | Mitochondrial contamination check | MIT ([repository](https://github.com/genepi/haplocheck)) | Allowed | Allowed | Installed by the user |
| C20 | T1K (v1.0.10) | HLA and KIR typing from reads | MIT ([repository](https://github.com/mourisl/T1K)). Its HLA reference is B13 | Allowed | Allowed | Installed by the user |
| C21 | minimap2 (v2.31) | Public-assembly checks in the benchmark tools; never run on a person's genome | MIT ([repository](https://github.com/lh3/minimap2)) | Allowed | Allowed | Installed by the user |
| C22 | Aldy | CYP2D6 star-allele calling | Institutional research license: noncommercial only, no clinical-trial or diagnostic use, no data-processing services for third parties. The institution states it has no obligation to grant a commercial license | Allowed (research only) | Not allowed without a separate license from the provider | Installed by the user |
| C23 | xHLA | HLA typing | Proprietary, academic research only. Commercial use expressly prohibited; a commercial license is offered on request | Allowed (academic research only) | Not allowed without a separate license from the provider | Installed by the user |
| C24 | PLINK 1.9 and PLINK 2 | Comparators in validation only | GPL-3.0-or-later ([GPL-3.0](https://www.gnu.org/licenses/gpl-3.0.html)) | Allowed | Allowed (GPL terms) | Installed by the user |
| C25 | PyMuPDF | Reading lab PDFs; page numbers in the PDF contents page | AGPL-3.0, or a commercial license from its publisher. Never in the lock file or a bundle; without it, lab PDFs are refused | Allowed (AGPL terms) | Allowed (AGPL terms), or under the publisher's commercial license | Installed by the user |
| C26 | Python packages in `requirements.lock` (33) | The program itself | All permissive except certifi (MPL-2.0, unmodified CA bundle). The numpy and scipy wheels carry GCC runtime libraries (GPL-3.0+ with the GCC Runtime Library Exception) and libquadmath (LGPL-2.1+). Details in `THIRD_PARTY_NOTICES.md` | Allowed | Allowed | Installed by the user (`pip`). The release ships source only, no wheels |

Two other programs were reviewed and are not used, so they need no row: Gauchian (GPL-3.0 at its release tags,
PolyForm Strict on the default branch) and Paraphase (a proprietary agreement limited to data from one
manufacturer's instruments).

## D. Local AI models (through Ollama, optional)

The optional interpretation section uses a model you run on your own machine through Ollama. Ollama and the
models are downloaded by you. GenomeLens itself sends nothing off the machine (see [PRIVACY.md](../PRIVACY.md)). The model terms below are the license
text distributed with each model through Ollama (`ollama show --license <model>`).

| # | Component | What it enables | License or terms as stated by the source | Educational / research use | Commercial use | In the release |
|---|---|---|---|---|---|---|
| D1 | `llama3.2:3b` (the default for runs on your own genome) | The plain-language interpretation section | Llama 3.2 Community License Agreement. Use must follow the [Llama 3.2 Acceptable Use Policy](https://www.llama.com/llama3_2/use-policy); redistribution must "prominently display 'Built with Llama'"; a licensee with more than 700 million monthly active users must request a separate license ([downloads and license](https://www.llama.com/llama-downloads)) | Allowed, under the license and the policy | Allowed, under the license and the policy | Downloaded by the user |
| D2 | `gpt-oss:20b` (the default for benchmark runs) | As D1 | Apache-2.0, as distributed with the model ([Apache-2.0](https://www.apache.org/licenses/LICENSE-2.0)) | Allowed | Allowed | Downloaded by the user |
| D3 | `mistral-small:latest` (an alternative named in `docs/USAGE.md`) | As D1 | Apache-2.0, as distributed with the model ([Apache-2.0](https://www.apache.org/licenses/LICENSE-2.0)) | Allowed | Allowed | Downloaded by the user |
| D4 | Ollama (the local model server) | Running any of D1 to D3 | MIT License ([license](https://raw.githubusercontent.com/ollama/ollama/main/LICENSE) (read 2026-12-08)) | Allowed | Allowed | Downloaded by the user |

Any other model you choose is under its own terms. The program does not check them.

## E. Optional evidence packs (`setup.py --evidence-packs`)

Small public tables that add gene-level context beside findings the program already reports. They are optional: with none installed, no page changes. Each is read only on your machine,
and none adds a call, a classification or a value to a result. Terms were checked on the providers' own pages on 2026-12-13.

| # | Component | What it enables | License or terms as stated by the source | Educational / research use | Commercial use | In the release |
|---|---|---|---|---|---|---|
| E1 | ClinGen dosage sensitivity gene list (`--evidence-packs`; the file `ClinGen_gene_curation_list_GRCh38.tsv`) | Haploinsufficiency and triplosensitivity scores beside the genes of copy-number and structural-variant calls | CC0 1.0 Universal; attribution requested: "Clinical Genome Resource. https://clinicalgenome.org [date accessed]", citing Rehm 2015 (N Engl J Med) and the ClinGen Consortium 2025 (Genet Med; online 2024); the ClinGen logo is not used ([ClinGen terms](https://clinicalgenome.org/docs/terms-of-use); source: [download](https://ftp.clinicalgenome.org/ClinGen_gene_curation_list_GRCh38.tsv)) | Allowed, with attribution | Allowed, with attribution | Downloaded by the user |
| E2 | ClinGen gene-disease validity extract (`data/clingen/`; its display is switched on by `--evidence-packs`) | The ClinGen classification and disease beside a gene that has a reported finding | As A10 and E1: CC0 1.0 Universal, attribution requested. The pack downloads nothing; it reads the extract A10 describes | Allowed, with attribution | Allowed, with attribution | Ships (the extract; the display is optional) |
| E3 | Gene2Phenotype (G2P) table (`--evidence-packs`; the file `allG2P_2026-11-28.csv.gz`) | The gene-disease pair, allelic requirement and mutation consequence beside a gene that has a reported finding | EMBL-EBI terms of use (revision of 2026-10-14): no restriction beyond the data owner's own; attribution expected, citing Thormann 2019 (Nat Commun) ([EMBL-EBI terms](https://www.ebi.ac.uk/about/terms-of-use); source: [download](https://ftp.ebi.ac.uk/pub/databases/gene2phenotype/G2P_data_downloads/2026_11_28/allG2P_2026-11-28.csv.gz)). The file carries OMIM identifiers, which are a third party's: the program drops the OMIM and MIM columns (and the free-text comments) when it reads the file in, and keeps no OMIM data | Allowed, with attribution | Allowed, with attribution | Downloaded by the user |
| E4 | MANE transcript set, GRCh38 summary (`--evidence-packs`; the file `MANE.GRCh38.v1.5.summary.txt.gz`) | Whether the transcript a page names is the MANE Select or a MANE Plus Clinical transcript of its gene | NCBI: no restrictions on use or distribution; the National Library of Medicine requests acknowledgment; cite Morales 2022 (Nature) ([source](https://ftp.ncbi.nlm.nih.gov/refseq/MANE/MANE_human/current/MANE.GRCh38.v1.5.summary.txt.gz)) | Allowed | Allowed, with acknowledgment | Downloaded by the user |
| E5 | GenCC gene-disease validity submissions (`--evidence-packs`; the export `gencc-submissions.tsv`, about 26 MB, read in once and not kept) | GenCC's harmonized classification (Definitive, Strong, Moderate, Supportive, Limited, Disputed, Refuted, No Known Disease Relationship), the disease and the submitters behind each classification, beside a gene that has a reported finding | CC0 1.0 Universal; attribution: GenCC, the Gene Curation Coalition, https://thegencc.org, and its contributing submitters; citing DiStefano 2022 (Genet Med). The disease names in the export are MONDO's (CC BY 4.0, as A10) ([GenCC download page](https://thegencc.org/download); source: [export](https://thegencc.org/download/action/submissions-export-tsv?format=new); the site limits downloads to 20 per IP per day). The export carries OMIM identifiers and OMIM's original titles in four columns and the submitters' free-text notes, which are a third party's or the submitters' own: the program keeps only the gene, MONDO disease, classification, mode of inheritance and submitter columns, refuses a file whose kept columns hold an OMIM identifier, and keeps no OMIM data | Allowed, with attribution | Allowed, with attribution | Downloaded by the user |

## P. Optional population and ancestry packs (`setup.py`, never required)

Each pack is optional and local: without it the report is unchanged, and after it is installed the program reads it from your own disk and sends nothing anywhere.

| # | Component | What it enables | License or terms as stated by the source | Educational / research use | Commercial use | In the release |
|---|---|---|---|---|---|---|
| P1 | Sprime archaic-segment calls (Browning et al. 2018): twenty `*_sprime_results.tar.gz` files, 49.5 MB (`--archaic`) | The Deep Ancestry section's count of alleles at sites the Sprime method called as putatively archaic-derived, and the regions where most sites carry one (GRCh37 only; population-history information, not a health or trait result) | CC BY 4.0 ([CC BY 4.0](https://creativecommons.org/licenses/by/4.0/); the dataset's license field on [Mendeley Data](https://data.mendeley.com/datasets/y7hyt83vxr/1), read 2026-12-13): credit, a link to the license and a note of changes are required. The method's program, Sprime, is Apache-2.0 and is cited, not run or bundled. The files' download links are behind the host's bot challenge, so you download them in a browser and name them with `--archaic-from`; the build merges the twenty files into one table, which is a change under the license and is stated in the table and in the report | Allowed, with attribution | Allowed, with attribution | Downloaded by the user, in a browser (never ships) |

## Counts

Counts are rows in the tables above: 69 rows, each a component or a named group.

| Commercial use | Rows |
|---|---|
| Allowed | 51 |
| Not allowed without a separate license from the provider | 11 |
| Obtained by the user; the provider's terms apply | 3 |
| Unknown: quarantined | 4 |
| Unknown: not quarantined (ships; terms to confirm) | 0 |
