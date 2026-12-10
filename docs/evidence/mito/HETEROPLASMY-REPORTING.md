# Reporting heteroplasmy from about 30x short-read WGS of blood

> **Disclaimer.** For Research Use Only — Not for Clinical Decision-Making. Research-grade software, not clinically validated. Nothing here is medical advice: take any result to a practicing physician or a certified genetic counselor or clinical geneticist before acting on it. Provided as is and used at your own risk; the author accepts no liability for decisions made from these results (see LICENSE Sections 18–19). See [DISCLAIMER.md](../../../DISCLAIMER.md) and [LICENSE](../../../LICENSE) Sections 18–20.

Date read: 2026-11-07. All quotes are short and verbatim from the cited paper's text (read through the NCBI PMC efetch XML, which keeps italics). "My calculation" and "my proposal" mark anything that is not a literature statement.

## Bottom line

1. The literature gives two numbers that matter for blood WGS: a **detection floor of about 1% VAF** for a purpose-built mtDNA caller (mutserve, which grew out of mtDNA-Server), and a **conservative reporting floor of 10% VAF** in the largest short-read WGS mtDNA resource (gnomAD).
2. Depth is not the limit. A typical blood WGS at 30x nuclear coverage has about 2,700x mtDNA coverage. Below roughly 10% VAF, calls are limited by nuclear-mitochondrial pseudogene (NUMT) misalignment and sequencing error, not by read count.
3. A blood heteroplasmy level never bounds the level in muscle, brain or other post-mitotic tissue, and for some variants (m.3243A>G is the standard example) blood level falls with age.
4. No source I read gives a heteroplasmy level below which a pathogenic variant is "safe to ignore". CPIC explicitly declines to set one for MT-RNR1 and aminoglycosides (see aminoglycoside.json).

## What the sources say about detection limits

### mutserve / mtDNA-Server (Weissensteiner 2016, Nucleic Acids Research)
Citation: Weissensteiner H, Forer L, Fuchsberger C, et al. mtDNA-Server: next-generation sequencing data analysis of human mitochondrial DNA in the cloud. Nucleic Acids Res 2016;44(W1):W64-W69. PMID 27084948, DOI 10.1093/nar/gkw247, PMC4987870 (title verified against the PMID).

- "The increased coverage of mtDNA NGS studies allows analyzing heteroplasmy levels down to 1% VAF."
- "For all remaining sites showing (i) a VAF of ≥ 1% (strand independent) and (ii) an allele coverage of three bases per strand, an ML model is applied"
- "All sites with a log likelihood ratio (LLR) of ≥5 are tagged as heteroplasmic sites."
- "Sites showing coverage <10 bases per strand are filtered."
- "mitochondrial hotspots around 309 and 315 as well as 3107 according to the rCRS are excluded" (the paper's heteroplasmy filters exclude these positions).
- Context on older methods: "interpretation of results still needs consideration when analyzing variant allele frequencies (VAF) below 10%, the detection limit for Sanger-based sequencing."

Naming note: this 2016 paper is the mtDNA-Server paper. The word "mutserve" does not appear in it. The tie to mutserve comes from the Haplocheck paper below: "For this work, we developed a multithreaded version of mtDNA-Server and integrated it into haplocheck ( https://github.com/seppinho/mutserve )." So "mutserve's published detection limit" is, strictly, the mtDNA-Server 1% VAF figure plus the Haplocheck restatement.

### Haplocheck paper (Weissensteiner 2021, Genome Research)
Citation: Weissensteiner H, Forer L, Fuchsberger C, et al. Contamination detection in sequencing studies using the mitochondrial phylogeny. Genome Res 2021;31:309-316. PMID 33452015, DOI 10.1101/gr.256545.119, PMC7849411.

- "Depending on the sequencing coverage, heteroplasmic positions are reliably detectable down to the 1% variant level"
- "In general, haplocheck works by identifying polymorphic sites down to 1% within an input sample."

### gnomAD mtDNA (Laricchia 2022, Genome Research), the large WGS reference point
Citation: Laricchia KM, Lake NJ, Watts NA, et al. Mitochondrial DNA variation across 56,434 individuals in gnomAD. Genome Res 2022;32:569-582. PMID 35074858, DOI 10.1101/gr.276013.121, PMC8896463.

- "A typical blood sample with 30× nuclear coverage shows ∼2700× mtDNA coverage."
- "In the remaining 56,434 samples, we conservatively report only mtDNA variants with VAF ≥ 0.10"
- "Given these large numbers of false positive calls for variants with VAF < 0.10, for the initial release we chose to exclude samples with mtCN < 50 and to report only variants with VAF ≥ 0.10, as we have greater confidence that such variants represent genuine heteroplasmies and not NUMT-derived false positives"
- "Our analyses show that misalignment of polymorphic NUMTs contributes to high false-positive mtDNA variant calls in WGS, particularly for variants with low putative heteroplasmy and for samples with low mtDNA copy number"
- "The dark gray line at the 95% heteroplasmy level represents the threshold used to define homoplasmic variant calls."
- Caller comparison: "Compared to the mtDNA-Server algorithm, GATK Mutect2 had higher precision at all heteroplasmies, similar sensitivity for VAF 0.05–0.99, but reduced sensitivity for VAF 0.01 variants"

### Independent depth figure (1000 Genomes)
Ye K et al., PNAS 2014;111:10654-10659, PMID 25002485, DOI 10.1073/pnas.1403521111: "A total of 1,085 human individuals from 14 global populations have been sequenced by the 1000 Genomes Project to a mean coverage of ∼2,000× on mtDNA."

### My calculation (not from a source)
At 2,700x mtDNA coverage, a 1% variant is expected on about 27 reads and a 10% variant on about 270 reads. Sampling noise at those counts is small, so the practical floor is set by error profile, NUMT reads and strand bias, as gnomAD found. For samples with low mtDNA copy number (for example cell-line-derived or low-input DNA) the same arithmetic gives far fewer reads and the floors above do not hold.

## Tissue and age caveats (use these in report wording)

- Tissue: "The heteroplasmic load of specific mtDNA variants varies among tissue types, such that the heteroplasmy observed in a readily sampled tissue source (such as blood or urine) may not always represent the heteroplasmy load in a symptomatic tissue (such as brain, gastrointestinal tract, or muscle)." McCormick EM et al., Hum Mutat 2020;41:2028-2057, PMID 32906214, DOI 10.1002/humu.24107.
- Same paper on thresholds: "The exact heteroplasmic threshold is not usually known for novel or uncommon pathogenic variants and may vary greatly based on the functional impact of a given variant."
- gnomAD: "pathogenic variants can sometimes be observed at lower heteroplasmy levels and even absent in blood versus affected tissue and can decrease over time"
- Age and blood, m.3243A>G: "post-mitotic tissues such as muscle have higher levels of mutant mtDNA, whilst levels in blood decrease significantly over time" (Grady JP et al., EMBO Mol Med 2018, PMID 29735722, DOI 10.15252/emmm.201708262). The same paper proposes a blood age-correction formula, "a compound decline of ~2.3% a year with an added age adjuster to account for a rapid reduction in mutation load in early life".
- Mechanism for the same variant: "the percentage of mutant mtDNA in blood decreases exponentially over time" and blood level "is almost invariably lower than in nondividing (postmitotic) tissues such as skeletal muscle" (Rajasimha HK et al., Am J Hum Genet 2008;82:333-343, PMID 18252214, DOI 10.1016/j.ajhg.2007.10.007; abstract read).
- A variant can cause different diseases at different levels: m.3243A>G "leads to MELAS at 50–70% heteroplasmy levels, Leigh syndrome at levels above 90%, and maternally-inherited diabetes and deafness (MIDD) at levels below 40%" and m.8993T>C "typically only causes disease manifestations in individuals with variant heteroplasmy levels in blood that exceed 90%" (McCormick 2020).
- Somatic mtDNA mutation burden rises with age in brain tissue: "the frequency of point mutations increases ~5-fold over the course of 80 years of life" (Kennedy SR et al., PLoS Genet 2013;9:e1003794, PMID 24086148, DOI 10.1371/journal.pgen.1003794; abstract only, and this is brain, not blood, using Duplex Sequencing). Treat it as context for why a low-level call in an older person is not automatically a germline pathogenic finding.

## My proposal for the program (design choice, not a literature statement)

| VAF in blood WGS | Suggested handling |
|---|---|
| 95% or higher | Call homoplasmic (gnomAD threshold). |
| 10% to under 95% | Report as heteroplasmic, with the level and read counts. |
| 1% to under 10% | Detectable by mutserve-class callers but within the NUMT/error zone; if shown at all, label "low-level, not confirmed" and do not attach a disease message to it. |
| Under 1% | Do not report. |

For a disease variant, always print the sentence that blood level does not bound muscle or brain level and that the level can fall with age. For MT-RNR1 aminoglycoside variants the rule is different: CPIC says to follow the homoplasmic guidance at any detected level, so any real call (not an artifact) should trigger the message.

## Gaps
- No source I read states mutserve's own sensitivity or false-positive rate at 30x WGS of blood; the 1% figure is a stated analysis limit, not a validated performance number. Not found.
- GeneReviews chapters could not be read (Bookshelf returned a bot check to scripted requests, which I did not bypass), so no GeneReviews threshold is quoted.
