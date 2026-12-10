# Repeat expansions, mitochondrial DNA and clonal hematopoiesis from the reads (decision D-040)

> **Disclaimer.** For Research Use Only — Not for Clinical Decision-Making. Research-grade software, not clinically validated. Nothing here is medical advice: take any result to a practicing physician or a certified genetic counselor or clinical geneticist before acting on it. Provided as is and used at your own risk; the author accepts no liability for decisions made from these results (see LICENSE Sections 18–19). See [DISCLAIMER.md](../../DISCLAIMER.md) and [LICENSE](../../LICENSE) Sections 18–20.

**Date:** 2026-11-07. **Owner request (2026-11-07):** "add these into the program", after being told the program could not size repeat expansions, call mitochondrial
heteroplasmy or look for clonal hematopoiesis from a BAM. **Owner choices the same day:** report every repeat locus including Huntington disease and the other adult-onset,
untreatable ones ("Always report them"); price the new findings in this build ("Price them in this build"); download the pinned tools and the public validation data ("Approve all");
download NCBI's GeneReviews package to read the mitochondrial chapters ("Approve"). After a review the author said "please fix this dont skip over it" about the stale capability rows and
the weaker sources; both are fixed below.

## What runs

With `--bam`, stage 3 (`pipeline/stages/reads.py`, through `pipeline/read_scans.py`) runs three scans after CYP2D6 and HLA, each a pinned, permissively licensed external
caller behind a typed adapter (`core/external_callers.py` runs it with a minimal environment, no shell and no network; the installer is the only code that downloads):

| Scan | Tool at its pinned tag | Adapter | Result type |
|---|---|---|---|
| Repeat expansions at the 31 loci of ExpansionHunter's GRCh38 catalog, plus HOXD13 (the one locus this program adds, `data/repeat/extra_catalog_loci.json`, E-176) | ExpansionHunter v5.0.0 (Apache-2.0 at the tag, PolyForm Strict on master) | `core/repeat_eh.py` | `RepeatScan` of `core/repeat_calls.RepeatCall` |
| Mitochondrial variants with their heteroplasmy, haplogroup, contamination | mutserve v2.0.3, HaploGrep 3 v3.3.2, Haplocheck v1.3.3 (all MIT; Java 17) | `core/mito_reads.py` | `MitoScan` |
| Clonal hematopoiesis driver variants in the 74 genes of the consensus list | GATK 4.7.0.0 Mutect2 and FilterMutectCalls (Apache-2.0; Java 17) | `core/chip_reads.py`, `core/chip_consequence.py` | `ChipScan` |

A scan that cannot run (tool, Java, reference or reads missing; a tool failure) is `not_assessed` with its reason and never a negative. One scan failing does not stop the others or the run.
`risk/read_findings.py` interprets the three (`risk/repeat_interpret.py`, `risk/mito_interpret.py`, `risk/chip_interpret.py`); `report/pages/read_scans.py` renders the section "From your reads".
A run without an alignment prints no such section and its golden output is unchanged.

## What each result may say, and where its rules come from

* **Repeats.** A count is a repeat count and nothing more: it does not measure methylation (fragile X) or interruptions (ATXN1, ATXN2, FMR1 AGG). An allele no read spans is a lower bound ("at least"); a low-confidence
  call prompts confirmatory testing; only a confident call may say "no expansion". Every locus is reported, with its count, including HTT, C9orf72 and the ataxias (project choice); the untreatable adult-onset ones carry a
  counseling note. A locus is given a category (normal, intermediate, pathogenic) from one of two tiers (`tools/builders/build_repeat_rules.py`):
  1. a primary source read directly (GeneReviews or a guideline), one file per locus in `docs/evidence/repeats/` with the quoted sentence: 15 loci, plus HTT and AR, whose rules are written in `core/repeat_calls.py`;
  2. otherwise STRchive (Hiatt et al., Genome Med 2025, doi 10.1186/s13073-025-01454-4; CC BY 4.0; the fields for these loci vendored at commit 84a798a3 in `docs/evidence/repeats/STRCHIVE-SUBSET.json`), only where its
     evidence grade is Definitive or Moderate: 8 loci. Where STRchive's reference tract differs from the catalog's by d units, the top ceil(d) units of the normal band are "indeterminate", so a count that might be misplaced is never called normal.
  Both tiers must also agree with healthy public genomes: the median confident allele lies in the normal band and no confident allele lies in a pathogenic band. Not given a category, each with its reason in
  `data/repeat/repeat_rules.json` (`not_applied`): AFF2 (the two sources count different spans), ATXN8OS, PABPN1 and RFC1 (unit mapping), DIP2B and NIPA1 (STRchive grades them Disputed). The shipped file carries each source's name and link only;
  GeneReviews wording stays in the evidence files, because GeneReviews permits reuse for noncommercial purposes only.
* **Mitochondrial DNA.** Every level is a blood level (McCormick 2020: blood does not bound muscle or brain), and every result says that finding no variant in blood does not rule one out (GeneReviews, Primary Mitochondrial Disorders Overview:
  the mutant share in blood "may be undetectable"). Findings are single-base variants on a curated ClinVar list (`data/mito/pathogenic_variants.json`, 52 variants, each with its ClinVar classification and review status,
  mostly ClinGen expert-panel reviewed; MITOMAP is not a data source). Large deletions are not looked for. Each variant carries a note on what its level means, in this program's own words, read from the GeneReviews
  mitochondrial chapters (`docs/evidence/mito/GENEREVIEWS-HETEROPLASMY.md`): level-specific for m.8993T>G, m.8993T>C, the three LHON variants and m.1555A>G, otherwise the general statement that a blood level does not predict symptoms;
  m.3243A>G and m.8993T>C keep their McCormick 2020 levels. MT-RNR1 m.1555A>G, m.1494C>T and m.1095T>C raise the risk of permanent hearing loss from aminoglycoside antibiotics (CPIC, Strong): any detected level triggers "avoid",
  the level is printed and never softens it (`data/mito/aminoglycoside.json`, in this program's own words from the CPIC paper; the ClinPGx annotation text is not used because ClinPGx data carries a no-sale term).
* **Clonal hematopoiesis.** A 30-35x alignment sees only large clones: `min_detectable_vaf` is the share of blood cells at which five supporting reads are expected at the target's median depth. "No driver found" is stated only
  for clones above it, never as "no CHIP". The driver rules (`data/chip/chip_drivers.json`, `tools/builders/build_chip_drivers.py`) are the consensus list itself: Bick et al., Nature 2020;586:763-768 (PMID 33057201),
  Supplementary Table 2, the prespecified list TOPMed used to call CHIP in 97,691 genomes and the one Jaiswal et al. introduced, transcribed cell for cell from the publisher's supplementary file into
  `docs/evidence/chip/BICK2020-SUPPLEMENTARY-TABLE-2.tsv`: 74 genes, 549 hotspot residues, truncating rules in 46 genes, missense ranges (TET2, CBL, CBLB) and in-frame changes at named codons. Positions are on the RefSeq transcript the
  table names for each gene, whose coding exons are built from UCSC's curated RefSeq track (`tools/builders/build_chip_regions.py`, `data/chip/chip_regions_grch38.json`). Three readings are recorded in the rules:
  CSF3R's "truncating c.741-791" is read as codons 741-791; GATA3's "ZNF domain" names no positions, so its truncating rule is withheld rather than widened; and the table counts ASXL1 and ASXL2 exons the older way, without the 3-base
  exon 3 the RefSeq transcripts have carried since 2009, so its "exon 11-12" is today's exons 12-13 (the last two, which hold G646fs; a paper using both counts for the same region: Cancer Med 2023, PMC10315855). A test fails if a new
  transcript version breaks that reading. The risk figures printed beside a finding are in `data/chip/chip_risk.json` with their sources.

## The maternal lineage uses the reads (project: "Yes, fix it here", 2026-11-07)

A variant-only VCF lists no reference mitochondrial sites, so the mtDNA haplogroup section said the maternal lineage was not callable while
"From your reads" named a haplogroup. Stage 6 now combines them (`ancestry/mt_haplogroup.combine_with_reads`, `pipeline/stages/tier1.py`): when the file
cannot call the lineage and an alignment is attached, the section shows the program's own marker panel read from the alignment
(`ancestry/ancient_dna_reads.mt_from_reads`, the call the ancient-DNA page already made), labeled "Called from your reads", and every later consumer
(the console summary, deep ancestry, the ancestral story, the ancient-DNA page) sees that call. A call the file did make is kept. The read scan's whole-genome
haplogroup (HaploGrep 3, PhyloTree 17.3) is printed beside it as a finer call, with whether it falls within the panel call, a disagreement in red, and
Haplocheck's contamination flag; it is never substituted for the panel call, whose migration and ancient-DNA texts are written per major lineage. A run
without an alignment is unchanged. The ancient-DNA page names the same whole-genome call in place of its old sentence that the call was not made yet; its comparison stays at the panel's call. On NA12878's reads: panel H (moderate confidence, 19 of 20 positions read), whole genome H13a1a1a, within H.

**The call the report shows (2026-11-12).** A whole-genome run's read scan named a deeper subclade at about 14,000x with no contamination, and every
maternal-lineage surface still showed the panel's call: only one line of the mtDNA section read the whole-genome call. `combine_with_reads` now also
states the call to show, `reported_haplogroup`, with `reported_from` ("whole_genome" or "panel") and a plain-words `reported_note`. The
whole-genome call is shown when the read scan named one, Haplocheck found no mix of two genomes, the mean depth reaches
`core.mito_reads.MIN_DEPTH_FOR_CALLS`, and it does not contradict the panel call; otherwise the panel call is shown and the note says which
check stopped the finer one (or the read scan's own reason when it named none). `haplogroup` stays the panel call, so `within_call`, the
migration and ancient-DNA texts and the ancient-DNA comparisons still run at the panel's depth. The surfaces that print the call read
`ancestry.mt_haplogroup.reported_mt_haplogroup`: the mtDNA section's headline and badge, the deep-ancestry timeline, the ancestry
cross-check card, the ancestral story and its prompt, the narrative context and the console summary; the ancient-DNA page shows it as
the call, "compared at" the panel lineage. HaploGrep's match quality is printed and not gated on, for want of a sourced cut-off.

## Pricing (project: "price them in this build")

Two prices, both from the CMS Clinical Laboratory Fee Schedule public use file as the agency publishes it (`PUF_CLFS_CY2026_Q3V1.csv`, CY2026 Q3, July 2026; `tools/builders/build_read_assay_rates.py` writes `data/econ/read_assay_rates.json`
and refuses a code whose description no longer matches):

1. **Replacement cost** (the existing arm of `econ/pathways/testing/test_substitution.py`, never added to a total): a run claims the clinical "abnormal alleles" assay of a repeat locus only when its scan produced a confident or
   lower-bound call there, and the whole-mitochondrial-genome sequence (CPT 81460) only at 100x or more. Characterization codes, the mitochondrial large-deletion code, loci with no code of their own and clonal hematopoiesis claim nothing.
   For a run with an alignment this raises the replacement-cost figure by up to $137 per scanned locus with a dedicated code (about $2,500 across the 19 loci that have one: $137.00 each except FMR1's $57.04) plus $1,287.00 for the mitochondrial sequence. It is conditional on the assays being clinically indicated,
   as the arm always says.
2. **Cost of the next step** on every finding that needs confirming (an abnormal repeat, a pathogenic mitochondrial variant, a clonal-hematopoiesis driver): the CLFS rate of the confirming test, shown beside the finding
   (for a clonal-hematopoiesis driver, the myeloid gene panel, CPT 81450, $759.53). It is a cost, not a benefit, and is added to no total.

**What GenomeLens calculates (decision D-041, 2026-11-08).** D-040 priced no benefit, because none of these findings has a reviewed anchor. The project's reply, "i want the calculated results to show up", applies his standing rule of 2026-10-21 and 2026-10-31: show the calculated value beside the caveat. Every finding now gets an entry in the projected-value vocabulary (`econ/pathways/read_scan_value.py`, inputs in `data/econ/read_finding_values.json`, research notes in `docs/evidence/read-values/`). It is shown in the "From your reads" section and in the appraisal tables, and never in the evidence-supported total or a headline:

* **Clonal hematopoiesis, coronary risk.** A clone (hazard ratio 2.2 at 10% of blood cells or more) is valued by the CAD polygenic score's statin decision under the same gate. It is a sound zero when conventional risk decides, conditional when the risk band cannot be measured, and counted elsewhere when the score's own row fires. The blood-cancer risk is a sound zero, because no action is known to change it.
* **MT-RNR1 carrier.** Conditional on an aminoglycoside prescription (the cochlear-implant pathway's cost and utility), weighted by a derived ten-year chance of one.
* **LHON.** Valued by not smoking. It is conditional when smoking is not stated and a sound zero for a non-smoker. From 50, only the remaining risk counts.
* **Other mitochondrial variants.** A sound zero where no action has a measured effect. Variants not yet researched are shown as having no model.
* **DM1.** Valued by cardiac surveillance and electrophysiology-guided pacing.
* **Untreatable conditions.** Huntington disease, the ataxias, DRPLA, C9orf72, SBMA, NIID and Fuchs are a sound zero to the person. A prospective child's value, per planned pregnancy, is a separate reproductive entry, shown and never in the personal total. The dominant ataxias use Huntington disease's inputs, labeled as a transfer.
* **FMR1 premutation in a woman.** A reproductive entry by repeat size.
* **Friedreich ataxia.** Counted as zero (project, 2026-11-08: "Count it as zero"): at today's price, treating costs about $2.3 million per QALY gained (ICER's draft report), so not treating is the cost-effective choice. What treating would be worth, about −$2.7 million, is shown beside it and never summed.
* **Values at an assumed age.** A value computed at an age the run did not observe is shown and never summed.

## Validation on public genomes

PUBLIC DATA ONLY, from the 1000 Genomes high-coverage CRAMs and the GIAB HG001 benchmark; no person's genome was read (`tools/benchmark/validate_read_scans.py`).

* **Repeats, Mendelian consistency in 12 trios** (a child's two alleles must be one from each parent; a son's X allele one of his mother's): 324 of 326 evaluable locus-trios exactly Mendelian, 325 within one unit; no confident call
  fell in a pathogenic band in any of the 36 healthy genomes (the builder's population test refuses a rule that would put one there).
* **Mitochondria, maternal inheritance in 24 trios** (a child's haplogroup and homoplasmic variants must be the mother's; the father is the negative control): all 24 trios scored. The child's haplogroup equals the mother's in 24 of 24 and the father's in 2 of 24; the child's homoplasmic variants overlap the mother's at a mean Jaccard index of 0.982 and the father's at 0.405; no sample was flagged as contaminated; median 9 heteroplasmic calls per child.
* **Clonal hematopoiesis, spike-in on NA12878** (driver bases written into a chosen share of the real reads at 12 drivers covering every rule shape, 6 shares x 3 seeds; and three changes the rules exclude: an ASXL1 stop in exon 5, a PPM1D stop
  in exon 1, a TET2 missense outside its ranges). Detection by the share of reads really changed: under 10%, 0 of 62; 10-15%, 15 of 33; 15-20%, 32 of 39; 20-30%, 53 of 56; 30-35%, 8 of 19; 35% and over, 0 of 7 (by design: a change in a third
  or more of the reads at about 35x cannot be told from an inherited one, so the germline guard holds it back). With 8 or more supporting reads below 30%, 64 of 67. The excluded changes: 54 of 54 not reported. False positives in the unmodified genome: 0.
* **End to end** (GIAB HG001 GRCh38 v4.2.1 benchmark VCF with NA12878's reads over the scan targets): all three scans ran. Repeats: 31 of 31 loci sized, 25 confidently normal, 6 counted with no sourced rule, none flagged, sex female, 41x. Mitochondria: haplogroup H13a1a1a (quality 100%), 12,800x, 19 variants (5 heteroplasmic), no contamination, nothing on the pathogenic or aminoglycoside lists. Clonal hematopoiesis: 74 genes at a median 34x, no driver above about 15% of blood cells. The "From your reads" section rendered with its table-of-contents link.

Two defects were found by the end-to-end run and fixed with tests: a read whose mate sat on a contig a slice leaves out (a decoy) was written with mate contig id -1, which ExpansionHunter read as the last contig and aborted on
(`core/read_slices.py`; `tests/unit/test_read_slices_header.py`); and the repeat scan called the reads' measured sex as a method when it is a property (`pipeline/read_scans.py`; `tests/unit/test_read_scans_stage.py`, whose stand-ins had hidden it).

## Known limits

* Short reads size alleles up to about a read length (150 bases); longer expansions are lower bounds.
* The catalog counts the units of a rotation or the other strand of some motifs, and some sources count a different unit; `build_repeat_rules.py` withholds the rule where the offset is unresolved or the population disagrees.
* The mitochondrial list is single-base variants; the detection floor is 1%; a variant at a few percent near the floor can be an artifact or a nuclear copy of mtDNA. When four mitochondrial scans ran side by side on 10,000-23,000x public genomes,
  8 of 72 failed inside mutserve; each passed run alone, so the validation scored them from single runs. A person's run scans one genome.
* Clonal hematopoiesis at 30-35x: clones below about 15% of reads are mostly missed, and drivers at 30-35% are held back as possibly inherited.
* Public-genome validation of MT-RNR1 carriers: none of the public genomes scanned carries one, so the carrier path is covered by synthetic reads and the CPIC text only.
* The capability matrix rows for HLA and CYP2D6 were stale (they described the state before the 2026-10-20 read callers); they now say what a run with an alignment does: T1K types HLA class I and `pgx/hla.py` reads it, and Cyrius calls CYP2D6 including ultrarapid.
