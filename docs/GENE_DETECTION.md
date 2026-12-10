# Gene detection: the condition-detection section of the report

> **Disclaimer.** For Research Use Only — Not for Clinical Decision-Making. Research-grade software, not clinically validated. Nothing here is medical advice: take any result to a practicing physician or a certified genetic counselor or clinical geneticist before acting on it. Provided as is and used at your own risk; the author accepts no liability for decisions made from these results (see LICENSE Sections 18–19). See [DISCLAIMER.md](../DISCLAIMER.md) and [LICENSE](../LICENSE) Sections 18–20.

What it is: a screen that reads the genes behind a named condition directly from a sequencing VCF and lists every small variant the file
carries there, named on the standard transcript, matched to ClinVar, with a verdict flag. BRCA1 is the first condition; the structure takes
more genes and conditions as data (`data/gene_detection/genes.json`, `conditions.json`).

It is a deeper look, not a second opinion. The clinical-variants section lists pathogenic and likely pathogenic ClinVar matches across the
genome; this section lists everything in the gene (benign, uncertain, unclassified) with names a clinician can read.

## The verdict, and where it deliberately differs from a plain filter

* **Pathogenic? = TRUE** when ClinVar classifies the variant pathogenic or likely pathogenic AND the record has two or more review stars.
* A pathogenic classification with one star is shown, labeled "under two review stars", and the headline is NOT the clean sentence. A
  conflicting record in which one submitter says pathogenic is surfaced the same way. The sentence "No pathogenic BRCA1 variant detected."
  is printed only when no variant is pathogenic at any review level and the gene was read.
* **"Not assessed" instead of a negative** when the file is not a GRCh38 sequencing VCF, when more than a fifth of the variants read have a
  reference base that is not GRCh38, or when the file holds no record in the gene and no declared callable region or reference block covers
  it. A GRCh37 file read with GRCh38 coordinates would otherwise print the reassuring sentence.
* The classification comes from the same ClinVar table the clinical-variants section reads; the vendored snapshot supplies what that table
  does not hold. The inheritance reading comes from the same `_classify`. A variant the two sections both cover cannot be judged differently.

## How a variant is named

One transcript per gene (MANE Select). All naming is done in a transcript-oriented coordinate system, where the HGVS 3' rule is "shift toward
higher coordinates" and a minus-strand gene is just the same code on reversed, complemented bases. A VCF allele is GRCh38 plus strand; the
HGVS allele is on the transcript strand, so for BRCA1 they are complements of each other, and the table shows both. Consequence terms are the
Sequence Ontology names Ensembl VEP and ClinVar use. A frameshift outranks a stop-gained; splice-region is a flag, not a type.

## Validation (2026-10-04, ClinVar release 2026-09-23)

For the first gene, BRCA1, against ClinVar's own variant names for every record in the snapshot (13,286 records); every shipped gene is recorded the same way in `data/gene_detection/validation.json` and pinned by a test (single-base c. names agree for 100% of records in all 82 genes, 219,068 of 219,068; ClinVar's repeat-count notation is counted apart):

| check | result |
|---|---|
| single-base variants whose c. name equals ClinVar's | 9,608 of 9,608 |
| single-base variants whose p. name equals ClinVar's (start-lost and stop-lost notation excepted) | 7,614 of 7,623 |
| indels whose c. name equals ClinVar's | 3,536 of 3,644 (97.0%) |
| strongest consequence present in ClinVar's molecular-consequence list | 99.5% (13,204 of 13,265) |

The 108 indel differences are ClinVar's own notation (68 use repeat counts such as `GA[5]`, six an explicit deleted sequence or length), 28 duplications deep in introns (more than 1,000 bases from an exon, outside the vendored sequence), and six insertions or small duplications where ClinVar's name differs by a rotation or a one-base shift. In the one case checked against the sequence, this module's name reproduces the allele in the file and ClinVar's does not. A strand-symmetry test builds one random transcript
on both strands and requires identical names and classes for more than 1,500 variants.

Full pipeline runs, 2026-10-04: a public GIAB HG002 30x callset (none detected, 10 intronic variants read), the same callset with a synthetic
BRCA1 c.68_69del added (detected, flagged TRUE with VCV000017662 and its RCV accessions, listed as actionable by the clinical-variants section
too), a GRCh37-labeled VCF ("Not run" block), and a chip file (no section, as for the clinical-variants screen).

## The twenty-one conditions (BRCA1 plus twenty selected by a pre-registered rule, in two batches of ten)

BRCA1 was built first. The other ten were chosen as "the ten most common" by a rule written before any evidence was gathered
(`~/genomelens-conditions/conditions/_ranking/SELECTION_RULE.md`, a separate repository): the share of ALL people who hold the condition's defining genotype,
weighted to the US population by ancestry, then screens for an established condition, detectability from short variants, and a ClinVar basis. The ten:
APOL1 kidney-disease risk genotype, factor V Leiden, prothrombin G20210A, G6PD deficiency, von Willebrand disease, TTR V142I amyloid risk, Alport / COL4A3-A5
kidney disease, hypertrophic cardiomyopathy (eight sarcomere genes), dilated cardiomyopathy (ten genes, TTN truncations), HFE hemochromatosis. The second ten, taken in
the same order: BRCA2, familial hypercholesterolemia, Lynch syndrome, ADPKD, arrhythmogenic cardiomyopathy (ARVC), acute intermittent porphyria, Marfan syndrome, hereditary
hemorrhagic telangiectasia, sickle cell disease and trait, MODY. Next in line (reserve): RET/MEN2, alpha-1 antitrypsin deficiency, cystic fibrosis. Every sentence a condition prints about a number, a risk or a limit carries claim ids that
resolve to rows of that condition's dossier, each checked against PubMed (PMID, first author, year, DOI, and every figure against the abstract or record);
`conditions.json` stores the claim ids and the PMIDs, and a test refuses a reading, a how-common line or a blind-spot sentence without a source.

Genotype readings (`genotype_rules`) are written in `conditions.json`: `requires`/`excludes` over a gene or a list of genes, a variant (`hgvs_c`), a zygosity
(including `hemizygous` for a male on X), `classification: "P/LP"` for any pathogenic variant of the gene, `count` of distinct variants (alleles when
`count_unit` says so; an exclusion with a `count` applies from that many), `consequence_in`, `trait_any` (a regex over ClinVar's condition names, so an SCN5A
variant filed for Brugada syndrome is not a cardiomyopathy finding), and `{"rule_fires": id}` to make one reading yield to another. A rule may name a gene of
another condition (factor V Leiden with prothrombin). A reading the registry does not count as a finding (a carrier, a low-risk compound genotype) is shown, and
the condition's headline then says "carrier" or "reading only", never "pathogenic". With several conditions on the page, one with nothing to report folds to a
single line. A condition marked `rules_only` (familial hypercholesterolemia: APOB truncations that lower cholesterol are ClinVar-pathogenic too) headlines only what a reading covers and lists any other pathogenic variant without calling it the condition; `hgvs_c` may be a list (an allowlist). Tests on synthetic genotypes cut from the vendored snapshots: `tests/unit/test_gene_detection_conditions.py`.

Known limits stated by the dossiers and carried into the page: factor V Leiden and F2 are ClinVar "drug response" / "risk factor" records, so their readings
come from the cited literature, not from ClinVar's class; APOL1 G1 is two variants in cis and the screen counts it by c.1024A>G alone; TTN truncations are
counted without a per-exon usage table (the text says so); a carrier or compound reading assumes the other site was read (an unread site in a plain VCF looks
like reference); the HFE H63D position is a conflicting ClinVar record.

## Report sections, and the urologic section (2026-10-09)

A condition belongs to one report **section**, named in the registry (`"section"`; absent means the original `condition-detection`). `analyze_gene_detection(...)` reads one
section's conditions by default, so existing callers are unchanged, and `section="all"` reads every section in one pass over the file (the pipeline does this). The original
section's HTML is byte-identical whether or not the other sections were read, and a test pins it.

The second section, **Urinary Tract Genetics** (`urologic`, `report/urologic_detection_html.py`), reads the genes behind inherited conditions of the kidney and urinary tract:
structural and developmental disease, functional bladder disease, neuro-urologic disease, syndromes in which the urinary tract is one feature, kidney stones from a single-gene cause
(cystinuria) and hereditary predisposition to a urologic cancer (inherited prostate cancer risk from HOXB13 G84E, hereditary papillary kidney cancer from MET). Its conditions are the
production-eligible records of the urologic evidence table (`data/urologic/gene_disease_evidence.json`; the framework, its pre-registered gate and what was and was not
researched are in `docs/UROLOGIC_FRAMEWORK.md`). It groups them by category, shows the evidence grade beside each, lists the gene-condition pairs the framework studied but does not
read as findings (so an absence is never mistaken for a clean result), lists conditions a screen of small variants cannot read at all, and points to the conditions of the
original section that also involve the kidney (Alport, polycystic kidney disease, APOL1, and the cancer-predisposition genes).

**How a condition is made.** Nothing in `conditions.json` for this section is typed by hand. Each condition comes from an authored *reading*
(`data/urologic/readings/uro_<gene>.json`): plain-language text, the variant class that counts as the condition, and the evidence rows each sentence rests on.
`tools/builders/uro_readings.py` checks every reading (a claim must belong to the record and exist in the dossier's `evidence.csv`; every number in a sentence must appear in a cited
row; no identifier, no "mutation", no probability for a person; a recessive condition's two-variant reading must say one file cannot show which copy each variant is on; a
condition that deletions may cause must say so), and `tools/builders/build_urologic_conditions.py` turns the readings into registry entries and `data/urologic/section.json`.
Routing comes from the inheritance in the evidence table, by code: dominant, one variant is consistent with the condition; recessive, two copies are consistent, two different
variants "may lie on different copies" and one is a carrier; X-linked, a hemizygous male and a heterozygous female are read separately. A dominant condition whose feature
belongs to one sex (prostate cancer risk from HOXB13) says so in its reading (`readings.affected.when.sex`) and must also say what a file of the other sex is told; a file whose sex
could not be determined gets no reading and the message that the condition is read differently for males and females. A test pins the registry and the section manifest against
the readings, and pins a digest of the original 21 conditions so this build can never alter them.

**The variant filter.** A reading names which pathogenic variants count as the condition: `any_plp`, `lof_only` (frameshift, stop-gain, splice-site), `missense_only`,
`allowlist` (exact c. names that are pathogenic two-star records of the vendored snapshot) or `trait_gated` (ClinVar's condition names tell two diseases of one gene apart). Every
condition is `rules_only`: a pathogenic variant the filter leaves out is listed in the table and the page says it is "not one this screen reads as" the condition. Narrowing a
filter is therefore always safe; widening it is the risk. `python3 -m tools.uro_readings preview FILE` shows, by the engine's own matcher, which of the gene's pathogenic
records a filter counts and which it leaves out.

**Four behaviors the original section did not have** (all opt-in per condition, so the original conditions behave exactly as before):

* **Deletions are never "none detected" unless a cohort shows they are rare.** A condition that deletions or rearrangements may cause (`deletions_not_assessed`: a cohort
  figure of at least 10%, or a share nobody has measured) has the status `small_variants_only` and the result "No pathogenic X small variant was found; deletions and
  rearrangements were not assessed." (PREREGISTRATION section 7). A missing figure downgrades the result, it never rounds it up: only a condition whose cohort shows
  deletions are rare keeps the clean sentence. The rule is `tools/build_urologic_conditions.py:deletions_not_assessed`.
* **A clean result is earned by coverage.** With `min_exon_fraction` (0.9 here), a clean result needs at least that share of the gene's coding exon bases covered at adequate
  depth (a gVCF reference block's `MinDP`, a sample's `MIN_DP` or `DP`, at least 10, or a declared callable region) whenever the file shows reference blocks or a callable-region
  list at all. Less than that gives "not fully assessed" with the figures. A file that records variants only shows neither, so the original rule applies to it (a record in
  the gene means the caller ran there) and the page says coverage could not be measured. The per-gene figures are in `gene_detection.json` (`coverage`) and in the section's
  "How much of each gene was read" table.
* **Phase, when the file has it.** A recessive condition needs a variant on both copies of the gene. Two different heterozygous pathogenic variants fit it only if they lie on different
  copies, which an unphased file cannot show ("may lie on different copies"). Each variant row carries `phase` (`phase_of`: whether the call is phased, its phase set, which haplotype
  carries the allele; the same function and shape the supplement safety layer reads). Only a NAMED phase set is trusted: two calls phased into the same set (a `PS` tag, or GATK's `PID`)
  with the alleles on different haplotypes mean both copies carry a variant (the headline says so, in the same state as two copies of one variant); on the same haplotype they mean the
  other copy is intact, and the carrier reading applies (both variants are listed on that one copy). Phased genotypes with no named set are never compared: callers differ on what a
  missing tag means, and a wrong "different copies" call would put an affected-consistent headline on a possible carrier. Two different alleles at one position (a `1/2` genotype)
  are on different copies whatever the phasing. The page adds one sentence saying what the file shows; conditions that do not opt in (every original condition) never use phase.
* **A declared start codon.** A few MANE Select transcripts start translation on a codon other than ATG (WT1's is CTG, read as the initiator methionine). The codon is declared per
  gene in `genes.json` (`start_codon`), checked by the model's self-test and used for start-loss; it is never inferred from the sequence, and a test pins that WT1 is the only
  exception.

**Rebuilding.** `python3 -m tools.build_gene_detection_data --offline GENE ...` for the genes (the Ensembl and ClinVar responses are cached; a gene not in the cache needs the
network, with the pacing the builder applies), then `python3 -m tools.build_urologic_conditions` for the registry and the section manifest, then the tests.

## Copy-number and structural-variant files (2026-10-10)

A provider's `*.cnv.vcf.gz` and `*.sv.vcf.gz` (named with `--cnv-vcf` / `--sv-vcf`, or found next to the main VCF by `core/sv_calls.sibling_paths`) are read by `core/sv_calls.py`
(DRAGEN, Manta, GATK gCNV, CNVnator and other spellings of type, end, length and copy number) and applied by `risk/gene_detection/sv.py`. The rule is `core/sv_identity.py`'s: an overlap
with a gene is not a pathogenic finding. An event is described by what it does to the **coding exons** of the transcript the screen uses (all of them, k of n, or a breakend inside one);
intron-only and distant events are counted but not listed; a call that failed the caller's own filter is never counted.

* A deletion or duplication of coding exons turns a clean or small-variants-only result into `structural_call`: "No pathogenic X small variant was found, but the file's CALLER calls include a deletion
  of k of n coding exons in GENE. This is a call to review, not a classified finding." It never becomes a condition headline and never changes a finding that was already made, a carrier reading or a
  limited-review result; those keep their status and gain a note (for a recessive condition: a deletion could be the second change, and the screen does not say whether it is).
* A condition that deletions may cause and whose genes have no coding-exon event in the file becomes `no_deletion_called`: "...the file's CALLER calls show no deletion or duplication of its coding exons.
  Events smaller than the caller can detect are not excluded." The result names the caller and never says "no deletion".
* Without such a file nothing changes: the result carries no `structural` block and the report prints exactly as before (tests/unit/test_sv_calls.py, tests/unit/test_urologic_engine.py).
* Not done: dosage-only entries (the 17q12 and WAGR recurrent deletions) are still listed as conditions the screen cannot read; sex-specific copy number (X, Y) is reported as stated by the caller;
  breakends are judged only by their own position, not paired with their partner.

## What it cannot see

Deletions and duplications of whole exons, repeat expansions, structural variants, variants in regulatory regions, and any variant ClinVar has
not classified (unclassified protein-altering variants are listed for attention but not judged). Variants more than 50 bases inside an intron
are counted on the page and kept in `gene_detection.json`. Intronic indels more than 1,000 bases from an exon are named without the 3'
normalization the vendored sequence cannot support.

## Adding a gene

Add it to `data/gene_detection/genes.json` (Ensembl transcript and its expected version, the RefSeq name) and to a condition in
`conditions.json`; run `python3 -m tools.build_gene_detection_data GENE`. The builder refuses a transcript that is not MANE Select, whose
CDS does not translate to the Ensembl protein, or whose exon sequence differs from Ensembl's. Then run the ClinVar-name comparison in
`tests/unit/test_gene_detection_annotator.py` on the new gene before trusting its names.

## Maple syrup urine disease and E3 deficiency (2026-11-28, lane B)

Four conditions were added, one per gene, each a recessive reading of a pathogenic ClinVar variant (two copies of one variant; two different variants, which are "possible" until the file's phasing puts one on each copy; one copy is a carrier state):

| Condition | Gene | ClinGen gene-disease validity (file read 2026-11-28) |
|---|---|---|
| Maple syrup urine disease type 1A | BCKDHA | Definitive (Aminoacidopathy expert panel, 2018-09-14) |
| Maple syrup urine disease type 1B | BCKDHB | Definitive (Aminoacidopathy expert panel, 2019-02-08) |
| Maple syrup urine disease type 2 | DBT | Definitive (Aminoacidopathy expert panel, 2018-10-30) |
| Dihydrolipoamide dehydrogenase (E3) deficiency | DLD | Definitive for pyruvate dehydrogenase E3 deficiency (Aminoacidopathy panel, 2019-03-08) and for Leigh syndrome (Mitochondrial Diseases panel, 2021-03-11) |

**DLD is kept apart.** ClinGen curates DLD for E3 deficiency and Leigh syndrome and not for maple syrup urine disease; the E3 enzyme is shared by three complexes, one of them the MSUD enzyme (Ambrus and Adam-Vizi, Neurochem Int 2018, PMID 28579060), but the disease is lactic acidosis with nervous-system, heart or liver involvement. A variant in one gene and a variant in another is two carrier readings, never an affected one: each condition counts only its own gene.
Data: the four genes' MANE Select transcripts (BCKDHA ENST00000269980.7, BCKDHB ENST00000320393.9, DBT ENST00000370132.8, DLD ENST00000205402.10) and their ClinVar snapshots (release 2026-09-23, the registry's own) were built with `tools/build_gene_detection_data.py`; the annotator's names agree with ClinVar's for every single-base variant (BCKDHA 720 of 720, BCKDHB 723 of 723, DBT 675 of 675, DLD 647 of 647). Sources of the text, each carried with the sentence it supports: Blackburn 2017 (PMID 28919799), Morton 2002 (PMID 12042535), Edelmann 2001 (PMID 11509994), Puffenberger 2003 (PMID 12888983), Ambrus and Adam-Vizi 2018 (PMID 28579060), Quinonez 2013 (PMID 23290025). The only population figures printed are the sources' own and are labeled as one population: Old Order Mennonites 1 in 358 births and a 7.96% carrier frequency (BCKDHA c.1312T>A, p.Tyr438Asn, called Y393N in older papers); Ashkenazi Jews a BCKDHB R183P carrier frequency of about 1 in 113 and a DLD carrier rate of 1 in 94 to 1 in 110. No birth frequency was found for DBT, so none is printed.
**Not done here:** deletions and duplications (the page says so), the carrier panel's MSUD variants (the panel's old BCKDHA row was retired, E-422; its replacement is BCKDHA c.1312T>A, rs137852870, and BCKDHB c.548G>C, rs79761867, both ClinVar Pathogenic or Likely pathogenic), and a cost for the finding.

## Pulmonary arterial hypertension (2026-11-28, lane B)

Two conditions were added from the ClinGen pulmonary hypertension expert panel's gene-disease review (Welch et al., Genet Med 2023;25:100925, PMID 37422716), whose curations ran from 2019 to 2021:

| Condition | Genes read | ClinGen rating for PAH (total score) |
|---|---|---|
| `pah`, pulmonary arterial hypertension (dominant, incomplete penetrance) | BMPR2, GDF2, SMAD9, SOX17, ATP13A3, CAV1, KCNK3, KDR, TBX4 | Definitive: BMPR2 18, GDF2 18, SMAD9 14.1, SOX17 13.3, ATP13A3 13 (dominant or recessive), TBX4 13 (syndromic), KDR 12.5, CAV1 12, KCNK3 12 |
| `pah_eif2ak4`, pulmonary veno-occlusive disease and capillary hemangiomatosis (recessive) | EIF2AK4 | Definitive, 12.5 |

**What is deliberately not read.** ACVRL1 and ENG are also Definitive for PAH (with hereditary hemorrhagic telangiectasia, scores 16 and 13.6) but stay under the HHT condition, whose rule text now says PAH is a rare complication of HHT, so a variant is never reported twice. The three Moderate genes (ABCC8, GGCX, TET2) are research tier and are not read: ClinGen advises testing them only when the Definitive genes find nothing, and the built tables showed why a reading would only add noise (ABCC8 has 167 pathogenic two-star variants in ClinVar, almost all for hyperinsulinism and diabetes and none labeled PAH; GGCX 10, none PAH; TET2 2, unlabeled). TET2 is a blood-clone (CHIP) driver in `data/chip/chip_drivers.json`; a TET2 variant at a low allele fraction is that scan's, never PAH. The six Limited genes are not reported, and the five Disputed genes (BMPR1A, BMPR1B, NOTCH3, SMAD1, SMAD4) and TOPBP1 are never attached to PAH: SMAD4, BMPR1A and NOTCH3 keep their juvenile polyposis, HHT and CADASIL meanings.

**How a variant is matched.** A pathogenic or likely pathogenic ClinVar record at two or more review stars, as everywhere here. BMPR2 and TBX4 accept an unlabeled record (almost every pathogenic variant of BMPR2 is PAH, and TBX4 reads under small patella syndrome too); the other seven genes need a PAH label in ClinVar's condition (for example a GDF2 variant filed only as HHT type 5, or a SOX17 variant filed only for vesicoureteral reflux, is listed and not read). Most of these genes have few such variants (BMPR2 83, TBX4 15, SMAD9 6, GDF2 5, SOX17 2, ATP13A3 2, KCNK3 1, CAV1 and KDR none, EIF2AK4 8 in release 2026-09-23), and the page says a clean result is much weaker for every gene but BMPR2. `tests/unit/test_pah_conditions.py` pins those counts to the vendored tables.

**Cost.** Each condition carries a labeled annual US cost (`data/gene_detection/condition_costs.json`): PAH about $206,700 a year in 2026 dollars, calculated from Watzker 2025 (PMID 39395085); PVOD/PCH takes the PAH figure as a labeled estimate (no published US cost). It is printed in the condition description and as its own line under each finding, and is not added to any economics total.

Data: the ten genes' MANE Select transcripts (BMPR2 ENST00000374580.10, GDF2 ENST00000581492.3, SMAD9 ENST00000379826.5, SOX17 ENST00000297316.5, ATP13A3 ENST00000645319.2, CAV1 ENST00000341049.7, KCNK3 ENST00000302909.4, KDR ENST00000263923.5, TBX4 ENST00000644296.1, EIF2AK4 ENST00000263791.10) and their ClinVar snapshots (release 2026-09-23, the registry's own) were built with `tools/build_gene_detection_data.py`; the annotator's names agree with ClinVar's for every single-base variant of all ten genes (and for all but a handful of the indel names and consequences, listed in `validation.json`).

**Not done here:** deletions and duplications (the page says so), and a research-tier reading of the Moderate genes.

## Output files

`gene_detection.json` beside `report.html`: every variant in the gene span with its annotation and ClinVar record, including the ones the
page does not list.

<!-- SPDX-FileCopyrightText: 2026 Conall R. Aque -->
<!-- SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0 -->
<!-- Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19). -->
