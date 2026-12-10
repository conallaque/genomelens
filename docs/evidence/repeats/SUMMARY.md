# Repeat-size categories for the 31 ExpansionHunter GRCh38 catalog loci

> **Disclaimer.** For Research Use Only — Not for Clinical Decision-Making. Research-grade software, not clinically validated. Nothing here is medical advice: take any result to a practicing physician or a certified genetic counselor or clinical geneticist before acting on it. Provided as is and used at your own risk; the author accepts no liability for decisions made from these results (see LICENSE Sections 18–19). See [DISCLAIMER.md](../../../DISCLAIMER.md) and [LICENSE](../../../LICENSE) Sections 18–20.

Research output for GenomeLens `core/repeat_calls.py`. One JSON file per locus sits beside this file (`<GENE>.json`). Nothing in the repository was edited; nothing was committed or pushed. No personal DNA, BAM, VCF or lab files were opened.

Band format is `low-high category` in units of the motif **as the catalog counts it**. `+` means open-ended. "Open-ended" top bands carry no source ceiling: the sources give the largest allele reported, not a limit.

## Status counts

not_found: 1, partial: 9, read_directly: 21 (31 loci)

* `read_directly`: the threshold sentence was read verbatim from a primary source (21 loci, all from GeneReviews chapters; FMR1 was also read in the ACMG guideline).
* `partial`: only a discovery paper, an abstract, a retired chapter, or observed ranges were read; the bands encode observed ranges and say so (9 loci).
* `not_found`: no source for any category (CBL).
* `owner_attested`: none. No source was labeled owner-attested, because no owner attestation was given.

**HOXD13 (added 2026-11-29, E-176; not one of the 31 catalog loci).** `HOXD13.json` is `read_directly` from a peer-reviewed cohort paper (Gottschalk et al., Genet Med 2023;25:100928, PMID 37427568), read in the project's PDF copy: 15 alanines is normal, 22 (+7) is the incompletely penetrant size, 23 or more is pathogenic, +1 to +6 and anything shorter than 15 get no category. The catalog counts alanine codons (GCN) one for one, with no offset (checked against the local GRCh38, on simulated reads, and on 50 healthy public 1000 Genomes founders: 99 of 100 alleles are exactly 15, none is 22 or more; `HOXD13-population-scans.jsonl`). The program adds the locus to the tool's catalog in `data/repeat/extra_catalog_loci.json`.

## Table

| Gene | Disease | Inheritance | Catalog motif | Bands | Status |
|---|---|---|---|---|---|
| AFF2 | FRAXE-associated intellectual developmental disorder (FRAXE; X-linked, mild) | X-linked | `(GCC)*` | 0-5 indeterminate; 6-25 normal; 26-200 indeterminate; 201+ full_mutation | partial |
| AR | Spinal and bulbar muscular atrophy (SBMA; Kennedy disease) | X-linked | `(GCA)*` | 0-34 normal; 35 no_consensus; 36-37 reduced_penetrance; 38+ pathogenic | read_directly |
| ATN1 | Dentatorubral-pallidoluysian atrophy (DRPLA) | AD | `(CAG)*` | 0-5 indeterminate; 6-34 normal; 35 no_consensus; 36-47 reduced_penetrance; 48+ pathogenic | read_directly |
| ATXN1 | Spinocerebellar ataxia type 1 (SCA1) | AD | `(TGC)*` | 0-5 indeterminate; 6-35 normal; 36+ indeterminate | read_directly |
| ATXN10 | Spinocerebellar ataxia type 10 (SCA10) | AD | `(ATTCT)*` | 0-9 indeterminate; 10-32 normal; 33-279 indeterminate; 280-799 reduced_penetrance; 800-850 no_consensus; 851+ pathogenic | read_directly |
| ATXN2 | Spinocerebellar ataxia type 2 (SCA2) | AD | `(GCT)*` | 0-31 normal; 32 indeterminate; 33-34 reduced_penetrance; 35+ pathogenic | read_directly |
| ATXN3 | Spinocerebellar ataxia type 3 / Machado-Joseph disease (SCA3/MJD) | AD | `(GCT)*` | 0-11 indeterminate; 12-44 normal; 45-59 intermediate; 60 no_consensus; 61+ pathogenic | read_directly |
| ATXN7 | Spinocerebellar ataxia type 7 (SCA7) | AD | `(GCA)*(GCC)+` | 0-6 indeterminate; 7-27 normal; 28-33 intermediate; 34-36 reduced_penetrance; 37+ pathogenic | read_directly |
| ATXN8OS | Spinocerebellar ataxia type 8 (SCA8) | AD | `(CTA)*(CTG)*` | 0-14 indeterminate; 15-50 normal; 51-53 indeterminate; 54+ reduced_penetrance (apply to: sum of the catalog's two segments (ATXN8OS_CTA + ATXN8OS)) | read_directly |
| C9ORF72 | C9orf72-related frontotemporal dementia and/or amyotrophic lateral sclerosis (C9orf72-FTD/ALS) | AD | `(GGCCCC)*` | 0-1 indeterminate; 2-24 normal; 25-60 indeterminate; 61+ pathogenic | read_directly |
| CACNA1A | Spinocerebellar ataxia type 6 (SCA6) | AD | `(CTG)*` | 0-18 normal; 19 indeterminate; 20+ pathogenic | read_directly |
| CBL | FRA11B rare fragile site; expansion linked to Jacobsen (11q-) syndrome chromosome deletions in some families | Not established in what was read | `(CGG)*` | 0+ indeterminate | not_found |
| CNBP | Myotonic dystrophy type 2 (DM2; PROMM) | AD | `(CAGG)*(CAGA)*(CA)*` | 0-10 indeterminate; 11-26 normal; 27-30 no_consensus; 31-54 premutation; 55-74 indeterminate; 75+ pathogenic (apply to: the CAGG segment only (catalog variant CNBP)) | read_directly |
| CSTB | Progressive myoclonic epilepsy type 1 (EPM1; Unverricht-Lundborg disease) | AR | `(CGCGGGGCGGGG)*` | 0-1 indeterminate; 2-3 normal; 4-29 indeterminate; 30+ pathogenic | read_directly |
| DIP2B | FRA12A fragile site (rare folate-sensitive), associated with neurodevelopmental impairment | Unclear; expanded alleles were found in affected people and in unaffected carriers | `(GGC)*` | 0-5 indeterminate; 6-23 normal; 24+ indeterminate | partial |
| DMPK | Myotonic dystrophy type 1 (DM1; Steinert disease) | AD | `(CAG)*` | 0-4 indeterminate; 5-34 normal; 35-49 premutation; 50 no_consensus; 51+ pathogenic | read_directly |
| FMR1 | Fragile X syndrome (FXS) | X-linked | `(CGG)*` | 0-4 indeterminate; 5-44 normal; 45-54 intermediate; 55-200 premutation; 201+ full_mutation | read_directly |
| FXN | Friedreich ataxia (FRDA) | AR | `(A)*(GAA)*` | 0-4 indeterminate; 5-33 normal; 34-43 intermediate; 44-65 no_consensus; 66+ pathogenic (apply to: the GAA segment only (catalog variant FXN), evaluated per allele; interpretation needs BOTH alleles) | read_directly |
| GIPC1 | Oculopharyngodistal myopathy type 2 (OPDM2) | AD or AR pattern reported | `(CCG)*` | 0-11 indeterminate; 12-32 normal; 33-72 indeterminate; 73+ pathogenic | partial |
| GLS | Glutaminase deficiency (GLS 5' UTR GCA repeat expansion) | Reported in three unrelated patients; the expanded allele was maternally inherited in at least the proband tested; mode of inheritance not established in the text read | `(GCA)*` | 0-4 indeterminate; 5-26 normal; 27+ indeterminate | partial |
| HTT | Huntington disease (HD) | AD | `(CAG)*CAACAG(CCG)*` | 0-26 normal; 27-35 intermediate; 36-39 reduced_penetrance; 40+ pathogenic (apply to: the first segment only (catalog variant HTT)) | read_directly |
| JPH3 | Huntington disease-like 2 (HDL2) | AD | `(CTG)*` | 0-5 indeterminate; 6-28 normal; 29-39 indeterminate; 40+ pathogenic | read_directly |
| NIPA1 | Amyotrophic lateral sclerosis susceptibility (NIPA1 polyalanine repeat; a risk factor, not a Mendelian disease cause) | Not Mendelian in the sources read | `(GCG)*` | 0-8 normal; 9+ indeterminate | partial |
| NOP56 | Spinocerebellar ataxia type 36 (SCA36; Asidan) | AD | `(GGCCTG)*(CGCCTG)*` | 0-2 indeterminate; 3-14 normal; 15-649 indeterminate; 650+ pathogenic (apply to: the GGCCTG segment only (catalog variant NOP56)) | partial |
| NOTCH2NL | Neuronal intranuclear inclusion disease (NIID) and related NOTCH2NLC GGC repeat expansion disorders | AD | `(GGC)*` | 0-4 indeterminate; 5-38 normal; 39-65 indeterminate; 66+ pathogenic | partial |
| PABPN1 | Oculopharyngeal muscular dystrophy (OPMD) | AD in about 95% | `(GCG)*` | 0-5 indeterminate; 6 normal; 7+ pathogenic (catalog GCG units; chapter GCN = GCG + 4, derived) | read_directly |
| PHOX2B | Congenital central hypoventilation syndrome (CCHS; Ondine curse), including late-onset CCHS | AD | `(GCN)*` | 0-19 indeterminate; 20 normal; 21-23 indeterminate; 24+ pathogenic | read_directly |
| PPP2R2B | Spinocerebellar ataxia type 12 (SCA12) | AD | `(GCT)*` | 0-29 normal; 30-42 indeterminate; 43-51 no_consensus; 52+ pathogenic | partial |
| RFC1 | CANVAS and other RFC1-related disorders (cerebellar ataxia, neuropathy, vestibular areflexia syndrome; RFC1 spectrum disorder) | AR | `(AARRG)*` | 0-8 indeterminate; 9-11 normal; 12+ indeterminate | read_directly |
| TBP | Spinocerebellar ataxia type 17 (SCA17; Huntington disease-like 4) | AD | `(GCA)*` | 0-24 indeterminate; 25-40 normal; 41-48 reduced_penetrance; 49+ pathogenic | read_directly |
| TCF4 | Fuchs endothelial corneal dystrophy (FECD), late-onset, CTG18.1 expansion type | AD with incomplete | `(CAG)*` | 0-39 normal; 40-50 no_consensus; 51-103 reduced_penetrance; 104+ pathogenic | partial |

## Loci with no usable source, or only a weak one

* **CBL (FRA11B): not_found.** No clinical or cytogenetic threshold was found. Only an observed unexpanded cohort range (6-52 units, Sci Rep 2021 table) and the abstract-level link to the CBL CCG repeat were read. Bands are a single indeterminate band by design.
* **NOP56 (SCA36): partial.** The only GeneReviews chapter is **retired** ("for historical reference only", 2014). Its normal range (3-14) and pathogenic floor (650) were read, and Kobayashi 2011 (controls 3-8, patients about 1500-2500) corroborates the picture but does not define 650. A current non-retired source was not found.
* **GLS, GIPC1, NOTCH2NL, DIP2B, AFF2, NIPA1, PPP2R2B, TCF4: partial.** No guideline, consensus statement or GeneReviews chapter exists for these. Each file says exactly what was read. GLS has only three patients and no usable cutoff. DIP2B defines no pathogenic count. NIPA1 is a risk factor (more than 8 repeats, odds ratio about 1.5), not a disease threshold. AFF2 has a normal range and a full-mutation floor but no premutation range. PPP2R2B was read from abstracts only. TCF4 has several conflicting cutoffs, which the bands preserve as `no_consensus`.

## Where authorities disagree or a source overlaps itself (banded `no_consensus`, never rounded)

AR 35 (existing rule, re-confirmed in the January 2026 chapter); ATN1 35 (chapter's normal 6-35 and intermediate 35-47 both include 35); ATXN3 60; DMPK 50 (text says >50, Table 2 says 50-~150); CNBP 27-30; FXN 44-65 ("intermediate" and "borderline" overlap, plus an affected 56-repeat case); SCA10 (ATXN10) 800-850; TCF4 40-50; PPP2R2B 43-51 (the same abstract says both 'more than 51' and 'threshold length of 51').

## Loci where a repeat count alone cannot classify (see each file's `caveats`)

* **RFC1:** motif identity (AAGGG, ACAGG, AGGGC pathogenic; AAAAG, AAGAG and about 30-110 AAAGG not) and two alleles decide; the catalog's degenerate AARRG cannot tell them apart. Bands past normal are indeterminate by design; a `conditional_bands` block holds the motif rules for use with long-read data.
* **FXN, CSTB:** recessive; both alleles are needed. FXN also needs a pure GAA tract.
* **FMR1:** methylation, AGG interruptions, X-linked sex handling, size mosaicism, and plus or minus 2-3 repeat laboratory imprecision at 55.
* **ATXN1:** CAT interruptions decide 36-44; top-level bands mark 36+ indeterminate, with `conditional_bands` for the uninterrupted reading.
* **DMPK:** the 35-49 "premutation" is the chapter's term and is **reproductive only**, unlike FMR1's.
* **AR:** X-linked; a female carrier must not be reported with the male phenotype.
* **PHOX2B:** non-polyalanine variants (frameshifts, deletions) also cause CCHS and are invisible to a count.

## Mapping rules the caller must apply (catalog segments versus the source's count)

* **ATXN8OS:** the chapter's ranges are on the **sum** CTA + CTG units (catalog variants `ATXN8OS_CTA` + `ATXN8OS`).
* **HTT, NOP56, ATXN7, CNBP, FXN:** categorize only the named disease segment (HTT's first `(CAG)*`; NOP56's GGCCTG; ATXN7's GCA; CNBP's CAGG; FXN's GAA). Never categorize `HTT_CCG`, `NOP56_CGCCTG`, `ATXN7_GCC`, `CNBP_CAGA`, `CNBP_CA` or `FXN_A`.
* **PABPN1:** the chapter counts total GCN codons (normal 10); the catalog counts only the GCG run. The offset +4 was derived from the hg38 reference, not quoted from a source: **calibrate with a known control.**
* **Possible one-unit offsets between the catalog reference tract and the source's own reference allele, not resolved:** ATXN3 (catalog 11 versus chapter's smallest normal 12), GIPC1 (11 versus 12), TCF4 (24 versus 25).
* **Strand:** for 12 loci the catalog's hg38-forward motif is the reverse complement (or the opposite-strand frame) of the source's motif: ATXN1, ATXN2, ATXN3, C9ORF72 (GGCCCC versus GGGGCC), CACNA1A, CBL, CNBP (CAGG = CCTG), CSTB, DMPK, GIPC1, PPP2R2B, TCF4. Unit counts map 1:1; each file states the relationship.

## How the sources were read (and what was not)

* **GeneReviews (NCBI Bookshelf) blocks scripted clients** (curl and WebFetch both received a reCAPTCHA or browser-check page). I did not try to defeat it. The Browser pane, a real browser, loaded each chapter after the site's automatic check cleared with no interaction, and the threshold text was extracted from the live page. Each quote records the chapter's Last Update or Revision date. The 640 MB GeneReviews archive on the NCBI FTP host was **not** downloaded (it needs the project's go-ahead).
* **Europe PMC full text** was used for the ExpansionHunter validation paper (PMID 28887402), Dolzhenko 2019 (PMID 31134279), the TCF4 paper (PMID 23185296), the NOTCH2NLC paper (PMID 31178126) and the FRAXE population paper (PMID 40708890). PMC pages were read in the Browser pane for GIPC1, GLS, DIP2B, NIPA1, FRAXE 1994, and SCA36 (Kobayashi 2011).
* **The ACMG fragile X guideline** (PMID 23765048, title checked against PubMed) loaded as full text on nature.com in the Browser pane (about 76k characters), so it was read directly; it was not a paywall case.
* **Not readable:** Oxford Academic (Brain 2017, SCA12) returned a Cloudflare interstitial and was not pursued; the Holmes 1999 SCA12 discovery paper has no abstract or PMC copy; Sone 2019 (NOTCH2NLC) and the 2025 Delphi FECD consensus were not read.
* **PMIDs were checked against returned titles.** Two PMIDs I recalled were wrong and were caught by that check: 23743551 is the eMERGE network paper, not the ACMG fragile X guideline (which is 23765048); 31294792 is a clinical-text NER paper, not Dolzhenko 2019 (which is 31134279).
* **Read-length notes:** the general ExpansionHunter mechanism was read in PMID 28887402 (spanning and flanking reads below the read length; in-repeat reads up to about the fragment length; a lower bound beyond that) and the HTT locus note in Dolzhenko 2019 (PMID 31134279). Per-locus unit counts for a 150 bp read are arithmetic from the motif length. EH's actual interval at each locus, the program's fragment length, and how EH counts interrupted tracts were **not** examined and are marked as such. The only locus-specific EH evidence read is the GLS paper, where EH reported only "more than 90 GCAs" for alleles PCR sized at about 680-1500.

## Conventions used

* Counts below a source's lowest stated allele get an `indeterminate` floor band (the source is silent, not a clinical statement).
* A gap that a source itself calls "uncertain significance" or "not observed" is `indeterminate`; an overlap or conflict between sources is `no_consensus`.
* Where a chapter labels a range "intermediate" but describes it as reduced penetrance (DRPLA 36-47), it is banded `reduced_penetrance`. Where the evidence shows reduced penetrance at every size (SCA8, TCF4 51-103), the band is `reduced_penetrance`, not `pathogenic`.
* Quotes are the shortest threshold clauses, not whole passages.

## Notes for wiring this into `core/repeat_calls.py`

* The existing HTT and AR rules were **re-read against the live chapters** (HTT, Last Update February 12, 2026; AR, Last Revision January 8, 2026) and are **unchanged**: HTT 26 / 27-35 / 36-39 / 40+, AR 34 / 35 no_consensus / 36-37 / 38+.
* `REPEAT_RULES_NOT_YET_SOURCED` is keyed `C9orf72`, but the catalog's `LocusId` is `C9ORF72`; the lookup keys must agree.
* The existing rules store `motif="CAG"` (the source's motif). The catalog counts `GCA` for AR and `(CAG)*` for HTT. Decide whether `motif` means the source motif or the catalog motif, and store both; each JSON file gives `catalog_motif` and `source_motif_and_strand`.
* Several loci need extra fields the current `RepeatLocusRule` cannot express and which the JSON carries: `count_to_apply` (which catalog segment, or a sum for ATXN8OS), `conditional_bands` (ATXN1, RFC1), `bands_source_units` (PABPN1) and `band_basis` (observed-range bands).
