# Urologic / neuro-urologic genetic framework (evidence stage 2026-10-05; engine and report section 2026-10-09 and 10)

> **Disclaimer.** For Research Use Only — Not for Clinical Decision-Making. Research-grade software, not clinically validated. Nothing here is medical advice: take any result to a practicing physician or a certified genetic counselor or clinical geneticist before acting on it. Provided as is and used at your own risk; the author accepts no liability for decisions made from these results (see LICENSE Sections 18–19). See [DISCLAIMER.md](../DISCLAIMER.md) and [LICENSE](../LICENSE) Sections 18–20.

**Status: implemented.** The evidence table below is read by the gene-detection engine. Every production-eligible record has an authored, source-checked *reading*
(`data/urologic/readings/`); `tools/builders/build_urologic_conditions.py` turns the readings into 35 conditions of the registry and the report section "Urinary Tract Genetics"
(`report/urologic_detection_html.py`). How the engine reads a genome is in `docs/GENE_DETECTION.md`; this document is the evidence and the rules behind the readings.
The research stage was first (2026-10-05, nothing in production changed); the implementation list that closed it is at the end, with what is done and what is not.

What exists:

| item | path |
|---|---|
| Pre-registered grading, gate, routing rules (written before any dossier returned; deviations logged at the bottom) | `docs/research/urologic/PREREGISTRATION.md` |
| Dated source snapshots: ClinGen gene-validity download, PanelApp panels | `docs/research/urologic/sources/` |
| Ten dossiers (evidence rows with PMID/DOI/year, records, variants, exclusions, notes): the seven of the first wave and g9, and three second-wave groups that are partial by design (g10a cystinuria genes, g11a HOXB13, g11b VHL, FLCN, FH, MET, BAP1) | `docs/research/urologic/dossiers/g1..g7, g9, g10a, g11a, g11b` |
| Machine-readable gene-disease evidence table (63 records, 61 exclusion rows, 19 category-E loci) | `data/urologic/gene_disease_evidence.json` (built by `tools/builders/compile_urologic_evidence.py`) |
| The authored readings (plain-language text, the variant class that counts, the evidence rows each sentence rests on), their checker and the builder | `data/urologic/readings/` (37 files; 35 become registry conditions, the two dosage-only readings are not built), `tools/builders/uro_readings.py`, `tools/builders/build_urologic_conditions.py` |
| Clinician-review document, generated from the readings (the filter, which ClinVar records it counts and leaves out, the state, the author's judgment calls) | `docs/research/urologic/READINGS_REVIEW.md` |
| The report section and its manifest | `report/urologic_detection_html.py`, `data/urologic/section.json` |
| Human-readable matrix (gene x disease x inheritance x mechanism x validity x route) | `docs/research/urologic/EVIDENCE_MATRIX.md` |
| HPO concept map, six phenotype classes, verified against hp/releases/2026-09-01 | `data/urologic/hpo.json` (built by `tools/builders/build_urologic_hpo.py`) |

## Scope and categories

Germline genes behind urinary-tract, bladder, voiding, renal-developmental, autonomic and neuro-urologic disease, and (second wave, deviation D3) single-gene kidney stones and hereditary urologic cancer. Seven categories, never merged: **A** structural/developmental, **B** functional bladder, **C** neuro-urologic, **D** syndromic, **E** common-variant susceptibility, **F** kidney stones, nephrocalcinosis and renal tubular disease, **G** hereditary predisposition to a urologic cancer. Category E is never a monogenic explanation.

## Validity and the production gate

Grades: DEFINITIVE, STRONG, MODERATE, LIMITED, EMERGING, DISPUTED, REFUTED. ClinGen's own class is used wherever ClinGen has curated the pair; otherwise the grade is derived with the written rubric and the record says "derived". Animal-only and association-only evidence grade nothing.
A pair is `production_eligible` only if: grade >= MODERATE, not MODERATE-on-low-quality (deviation D1), and a quantified urinary phenotype (neuro-urologic pairs: defining, common or late-stage in a cited cohort; every other category: defining or common, deviations D5 and D8). 37 of 63 records pass; 26 are research-only. Categories B and D no longer admit the occasional bin (deviation D8). "Eligible" means these gates pass, not that a variant is detectable or ClinVar-classified at >= 2 stars (checked per variant at run time).
A finding additionally needs a compatible variant mechanism, compatible inheritance, sufficient variant evidence and a reasonable phenotype relationship; any missing component downgrades or refuses the interpretation.

## What the research found (the claims most likely to be assumed wrong)

* **ClinGen has not curated HPSE2, LRIG2, CHRM3, CHRNA3, ROBO2, ACTG2, LMOD1, MYOCD**, and curates PAX2 only for focal segmental glomerulosclerosis 7, not renal-coloboma syndrome. HNF1B is Definitive. Those grades are derived: HPSE2 STRONG; LRIG2, CHRNA3 MODERATE; PAX2 renal coloboma STRONG; ROBO2 **LIMITED**.
* **ROBO2 is LIMITED even though PanelApp lists it green.** Segregating variants exist (Lu 2007 and others) but non-replication, a benign-classified missense with 19 gnomAD homozygotes, no truncating variant in any VUR series and no deletion in any case argue against a monogenic reading. Not routed.
* **CHRM3 is MODERATE by derivation but research-only (D1).** Two homozygous families, biallelic disease required, heterozygous carriers unaffected, pupil involvement in every reported individual. No ClinVar allele reaches 2 stars. Pharmacology is not used.
* **HPSE2 and LRIG2 (urofacial syndrome) are autosomal recessive.** One allele is a carrier finding. Bladder-limited disease without the facial sign is documented for LRIG2; for HPSE2 a genotyped case is not found, so absence of the facial sign must not exclude HPSE2 disease. HPSE2 exon-level deletions are common enough (21% of distinct alleles in one table; a 56 kb deletion missed by an exome pipeline) that the gene is flagged CNV-dominant.
* **HNF1B: the 17q12 deletion is 67% (340/508) of the largest registry cohort**, so a negative small-variant screen is not a negative HNF1B result. The 17q12 deletion carries a neurodevelopmental signal (8/20 deletion carriers vs 0/18 intragenic in one cohort) that belongs to the deletion, not to HNF1B alone.
* **PAX2 whole-gene deletions are about 3%**, not CNV-dominant. ClinVar writes the exon-2 hotspot as `c.76dup`; the older name `c.70delG` is not a ClinVar name.
* **Isolated functional voiding symptoms were not found for HNF1B or PAX2** (NOT_FOUND). Their disease is structural; a PAX2 or HNF1B variant is not an explanation for isolated urinary symptoms.
* **MYH11/MYLK**: ClinVar attaches the megacystis, visceral-myopathy and aortic conditions to the same loss-of-function records, so a call must be routed by variant class and zygosity, not by the condition string. Heterozygous MYLK loss of function is itself an aortic-dissection cause (ClinGen Strong).
* **Second wave (2026-10-10).** Cystinuria (SLC3A1, SLC7A9; ClinGen Definitive, recessive) and hereditary papillary kidney cancer (MET; gain-of-function kinase-domain missense) have a defining feature and are read. SLC3A1 carriers are biochemically silent; SLC7A9 is the one cystinuria gene with a cited heterozygous phenotype (raised urinary cystine; stones reported in some carriers), so one copy reads as `risk`, never as cystinuria. HOXB13 G84E (derived STRONG, no ClinGen row) is read only as the named variant, for a male file; a female file is told the studied risk is prostate cancer in men. VHL, FLCN, FH (occasional on the cohort-share measure) and BAP1 (rare) are listed in the "not read" table with their figures because the gate follows section 5 as written (D5); VHL is 29.6 percent against the 30 percent line and 0.69 cumulative by age 60 in the same dossier; the author ruled on 2026-10-13 that it stays research-only (D8).
* **Category E**: no common locus or polygenic score meets a clinical-validation bar. No OAB-specific GWAS locus is significant; the replicated loci are enuresis (PRDM13, OR about 1.2) and incontinence. **CHRM3 rs2229870**: dbSNP withdrew the rsID in 2016; no study of it was found. **ADRB3 rs4994**: association meta-analyses with false-positive and null studies; no human data tie it to mirabegron response or dose.
* **HPO**: there is no HPO term for urinary frequency, detrusor underactivity, dysfunctional voiding or CAKUT in release 2026-09-01. The map records these as gaps (`fit: none`) rather than borrowing a neighbor's id. "Overactive bladder" is an exact synonym of HP:0000012 Urinary urgency.

## Inheritance routing (the rule the engine must implement)

AR: one P/LP allele = carrier, "insufficient to establish the condition"; two different P/LP alleles = "biallelic possible, phase not determinable from this callset"; homozygous = consistent. AD: one allele consistent, penetrance wording per record, never a number when unknown. X-linked: sex-specific wording. CNV-dominant conditions: the none-detected sentence is replaced by "not assessed" (the capability matrix lists CNV and SV as UNSUPPORTED). Phenotype never overrides inheritance incompatibility. Repeat-expansion and mitochondrial-genome conditions are not assessable by the screen and never produce a negative.

## Penetrance

No numeric penetrance was found for HNF1B, PAX2, HPSE2, LRIG2 or CHRM3; the records say "unknown". Reported figures (SPAST age-dependent, 90% complete after 70 in one cohort and 97.8% at 80 in another) are kept as cohort statements, not converted to a probability. No reading rests on a cohort that documents near-complete penetrance, so dominant readings and recessive readings below a DEFINITIVE grade use the amber `risk` state (deviation D7). By the project's ruling of 2026-10-13 (D8) two copies of a DEFINITIVE recessive gene (FRAS1, GRIP1, SPG11, CYP7B1, WFS1, SLC3A1, SLC7A9) read red `affected`; that color rests on the gene-disease grade, not on a penetrance figure, and the wording stays "consistent with".

## Limits

* Small variants only; CNV/SV not assessed. 26 of the 35 conditions are flagged `deletions_not_assessed` (a cohort figure of at least 10 percent, or no figure at all), so none of them prints a clean negative; they print "no pathogenic small variant was found; deletions and rearrangements were not assessed". The two dosage-only records (the 17q12 deletion and the WAGR deletion) are listed as conditions the screen cannot read.
* ClinVar snapshots hold CLNSIG, CLNREVSTAT and CLNSIGCONF only; submitter count and assertion date are not stored ("not available in snapshot").
* Numbers inside free-text `statement` fields are not machine-checked; `value`/`n` are, row by row, against saved PubMed records.
* GeneReviews and several full texts were bot-checked and used for no number. OMIM was not queried; MIM numbers come from ClinVar/PanelApp cross-references and some are `null`.
* Derived grades are judgment within a written rubric: four boundary pairs (ROBO2, TNXB, TBX18, DSTYK-CAKUT) sit where a literal count gives MODERATE and were held LIMITED. A reviewer may override.

## Economics

Every record carries `NO VALIDATED ECONOMIC MODEL CURRENTLY AVAILABLE`. Nothing here creates an economic pathway. The audit of `econ/totals/health_economics.py` `UROLOGIC_ECONOMICS` (2026-10-09) found its rows price common-variant susceptibility findings with unsourced figures; they cannot be reached from the product (their keys never match the panel's category names, and a test pins that no real panel finding reaches them), and they stay only because two tests feed them synthetic findings. The comment above the table says so.

## Done and not done

Done: the engine reads the table (validity gate, CNV-not-assessed, AR carrier and "biallelic possible" routing, consequence-restricted rules, coverage-aware negatives, phase when the file has it, sex-limited readings); `wellness/urologic.py` is rewritten as research-only common-variant markers (CHRM3 rs2229870 removed, HOXB13 moved to the gene-level section, the mislabelled "PKD1 rs2072499" removed, no number, drug response or action keyed to a genotype); an independent semantic review of all readings was applied.

Not done:

1. Second-wave research that was never finished: the other stone genes (AGXT, GRHPR, HOGA1, APRT, XDH, MOCOS, SLC22A12, SLC2A9, HPRT1, HGD, SLC26A1; the tubular and phosphate/calcium genes, group g10b, nothing usable), the other urologic-cancer genes (ATM, CHEK2, PALB2, NBN, BRIP1, urothelial and testicular genes; TSC1, TSC2, SDH genes, DICER1, PTEN and the Wilms predisposition genes), and the CAKUT additions of g12 (ZEB2, HOXA13, LRP4, GLI3, RET were researched and are archived, not compiled; see D5).
2. The audit of the common-variant panel loci other than ADRB3 (group g9b was never written); their text says what is not in dispute and nothing more.
3. A variant-position filter (GLI3 Pallister-Hall versus Greig) and a rule that splits gain-of-function from loss-of-function variants of one gene (RET) are not in the engine, which is why those records are not compiled.
4. Not researched: TFAP2A, TBX18, ROR2, GPC3, ZIC3, NIPBL, REN/ACE (renal tubular dysgenesis beyond AGT/AGTR1); ciliopathies (BBS, Meckel, Joubert); AAAS, DBH, TTR, PHOX2B, GLA, PMP22/MPZ/GJB1; leukodystrophies and spinal-developmental disorders (X-ALD, MNX1/Currarino, neural-tube genes); repeat-expansion neurology (route `not_assessable_by_screen`); SPG20/21, KIF1A, FA2H, DDHD1/2, BSCL2, NIPA1, RTN2, L1CAM, PLP1.

## Raw responses

The saved PubMed/ClinVar/gnomAD/PMC responses and the dossier build/verify scripts (`<group>.scripts.tgz`, or inside `raw` for g1 and g4; the production-reachability gate walks every `.py` in the tree, so research scripts are kept out of it) that each dossier's verifier checks against (about 127 MB uncompressed, 17 MB gzipped for the first wave; the second-wave groups add about 115 MB, 24 MB gzipped, including the three that were not compiled) are NOT in git: the repository ignores `*.tar.gz` and `*.tgz`. They are kept outside the repository (archives and extracted copies), with SHA-256 hashes in `docs/research/urologic/RAW_ARCHIVE_MANIFEST.sha256`. To re-run a verifier, extract the archive to `dossiers/<group>/raw/`. The dossier scripts, evidence rows (with PMID, DOI, first author, year, location in source) and the saved ClinGen/PanelApp snapshots are in git.

<!-- SPDX-FileCopyrightText: 2026 Conall R. Aque -->
<!-- SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0 -->
<!-- Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19). -->
