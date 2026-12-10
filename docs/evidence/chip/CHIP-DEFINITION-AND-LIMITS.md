# CHIP: operational definition, cautions, and what 30x WGS can detect

> **Disclaimer.** For Research Use Only — Not for Clinical Decision-Making. Research-grade software, not clinically validated. Nothing here is medical advice: take any result to a practicing physician or a certified genetic counselor or clinical geneticist before acting on it. Provided as is and used at your own risk; the author accepts no liability for decisions made from these results (see LICENSE Sections 18–19). See [DISCLAIMER.md](../../../DISCLAIMER.md) and [LICENSE](../../../LICENSE) Sections 18–20.

Date read: 2026-11-07. Every quote is short and verbatim from the cited text. Paper full texts were read through the NCBI PMC efetch XML (italics kept) unless marked "abstract only". "My calculation" and "my note" mark anything that is not a source statement.

## 0. Two corrections to the brief

1. **PMID error.** The brief gives PMID 33177708 for Bick 2020 (Nature). That PMID is a different paper (Chen MB et al., "Persistent transcriptional programmes are associated with remote memory", Nature 2020). The Bick paper, "Inherited causes of clonal haematopoiesis in 97,691 whole genomes", Nature 2020;586:763-768, is **PMID 33057201** (PMC7944936, DOI 10.1038/s41586-020-2819-2). All other PMIDs in the brief matched their titles: 25426837 (Jaiswal 2014), 25426838 (Genovese 2014), 28636844 (Jaiswal 2017), 25931582 (Steensma 2015). The Vlasschaert 2023 paper is 36652671.
2. **Read-depth arithmetic.** The brief says a 2% clone is "about 1 alt read in 25 at 50x". That is not right. A variant allele fraction (VAF) of 2% is 1 alt read in 50, so at 50x the expected count is 1.0, and P(at least 1 alt read) is only 0.64 (my calculation). "1 in 25" would be a 4% VAF. Also, for a heterozygous variant, a VAF of 2% means about 4% of cells carry it (the JCI 2024 review says exactly that, quoted below).

## 1. The operational definition

The concept (Steensma 2015, abstract only; the PMC record has no readable body): "acquisition of somatic mutations that drive clonal expansion in the absence of cytopenias and dysplastic hematopoiesis can be considered clonal hematopoiesis of indeterminate potential (CHIP), analogous to monoclonal gammopathy of undetermined significance and monoclonal B-cell lymphocytosis". Steensma DP et al., Blood 2015;126:9-16, PMID 25931582, DOI 10.1182/blood-2015-03-631747.

The numeric threshold, from sources I could read (the original Steensma full text could not be read, so I do not quote its 2% sentence):
- "clonal hematopoiesis of indeterminate potential" (CHIP) "describes the presence of a CH clone that has expanded to a variant allele fraction of ≥2% (i.e., involving ≥4% of nucleated blood cells), an arbitrary threshold chosen to signify clones large enough to be of potential clinical significance" (Dunn WG et al., J Clin Invest 2024;134, PMID 39352393, DOI 10.1172/JCI180065, PMC11444162).
- "CH of indeterminate potential (CHIP) is operationally defined as pathogenic variants in oncogenic driver genes occurring in HSPCs at variant allele frequencies ≥ 2%." (Mangaonkar AA, Bolton KL, Patnaik MM, Am J Hematol 2026;101:550-565, PMID 41508691, DOI 10.1002/ajh.70205; abstract only.)
- Bick 2020 used a strict-inequality version in its calling pipeline: "Samples were annotated as having CHIP if the Mutect2 output contained one or more of a pre-specified list of putative CHIP variants as previously described , () at a VAF >2%." (">2%", not "≥2%".)

No malignancy or cytopenia:
- "CHIP is distinguished from other clonal hematologic disorders based on the absence of cytopenia, dysplasia, and neoplasia." (Bick 2020.)
- "CHIP ... is defined as the presence of an expanded somatic blood-cell clone in persons without other hematologic abnormalities" (Jaiswal 2017, abstract, PMID 28636844).
- "By definition, CHIP does not significantly affect blood cell counts but can progress to do so, with the terms clonal cytopenia of undetermined significance (CCUS) ... used to describe cytopenia(s) ... in the presence of a CH mutation, in individuals without overt neoplasia" (Dunn 2024).

What this means for a genome report: a WGS call can show the molecular part (a driver variant at a measurable VAF). It cannot show the clinical part (no cytopenia, no dysplasia, no neoplasia), which needs a blood count and, if abnormal, a marrow exam. Label the finding "clonal hematopoiesis, CHIP-type variant" and state that the clinical criteria were not assessed.

## 2. Age

- Jaiswal 2014 (whole-exome of 17,182 people): "Detectable somatic mutations were rare in persons younger than 40 years of age but rose appreciably in frequency with age. Among persons 70 to 79 years of age, 80 to 89 years of age, and 90 to 108 years of age, these clonal mutations were observed in 9.5% (219 of 2300 persons), 11.7% (37 of 317), and 18.4% (19 of 103), respectively." Body text adds "5.6% (95% confidence interval [CI], 5.0 to 6.3) of persons 60 to 69 years of age". (PMID 25426837, DOI 10.1056/NEJMoa1408617. The detection limit there was about 3.5% VAF, so these are conservative prevalences.)
- Genovese 2014 (whole-exome of 12,380 people): "Clonal hematopoiesis with somatic mutations was observed in 10% of persons older than 65 years of age but in only 1% of those younger than 50 years of age." (PMID 25426838, DOI 10.1056/NEJMoa1409405.)
- McKerrell 2015 (very sensitive hotspot assay, VAF of 0.8% or more): DNMT3A R882 "incidence rose with age from 0.2% (1/489) in the 17–25 to a peak of 3.1% (11/355) in the 80–89 age group"; spliceosome-gene hotspots (SRSF2 P95, SF3B1 K666, K700) "were exclusively observed in people aged over 70 years". (Cell Rep 2015;10:1239-1245, PMID 25732814, DOI 10.1016/j.celrep.2015.02.005.) A more sensitive assay finds clones at younger ages, so prevalence depends on the VAF floor.
- Practical rule for the program: a CHIP-type finding under age 40 is rare and deserves extra scrutiny for artifact or germline origin; above 60 it is common (roughly 6% to 18% across the older age bands above at the VAF limits of those studies).

## 3. Detectability at about 30x WGS

### What the literature measured
- Bick 2020 (TOPMed WGS, median depth about 40x), a down-sampling experiment on 30 CHIP samples originally sequenced to more than 400x: "Across this range of sequencing depths we observe robust ability to call CHIP with VAF >10%, which is the most clinically actionable subset of CHIP. We also capture approximately half of the CHIP calls in the VAF 5–10% range. To reliably capture CHIP in the 5–10% range requires ~100x sequencing depth commonly done in whole exome sequencing, but even at this sequencing depth the majority of the VAF 2–5% CHIP calls are not reliably detected."
- Bick 2020 validation: "All 76 of 76 CHIP mutations identified with WGS were also identified with targeted deep sequencing."
- Jaiswal 2014 (exome, median 84 reads over the 160 genes): "At a sequencing depth of 84 reads, the limit of detection for SNVs was at a variant allele fraction of 0.035; the limit of detection for indels was 0.070."
- McKerrell 2015 (deep targeted hotspot assay): reliably detected clones "with a variant allele fraction (VAF) ≥ 0.008" (0.8%).
- A published example of caller minimums (Jakobsen 2024, Cell Stem Cell, PMID 38917807): "Minimum of 5 variant reads for SNVs (with at least 2 reads in forward and reverse directions), or minimum of 10 variant reads for indels (with at least 4 reads in forward and reverse directions)."

### My calculation (binomial, independent reads, no sequencing error, no strand or quality filters)
Depth needed so that at least k alt reads are seen with the stated probability:

| True VAF | k = 3 alt reads | k = 4 | k = 5 |
|---|---|---|---|
| 2%, 80% power | 213x | 275x | 335x |
| 2%, 95% power | 313x | 386x | 456x |
| 5%, 80% power | 85x | 110x | 134x |
| 5%, 95% power | 124x | 153x | 181x |
| 10%, 80% power | 42x | 54x | 66x |
| 10%, 95% power | 61x | 76x | 89x |

Probability of seeing at least 3 alt reads at typical depths:

| True VAF | 30x | 40x | 50x | 100x | 200x |
|---|---|---|---|---|---|
| 2% | 0.02 | 0.05 | 0.08 | 0.32 | 0.77 |
| 5% | 0.19 | 0.32 | 0.46 | 0.88 | 0.998 |
| 10% | 0.59 | 0.78 | 0.89 | 0.998 | 1.00 |

At 5 or more alt reads (the Jakobsen minimum for SNVs) at 30x: 5% VAF gives 0.016 and 10% gives 0.175.

Reading of the two: a 30x WGS (this program's input) can reasonably call CHIP only at VAF of about 10% or more, and even then only a fraction (about 59% at 30x for 3 alt reads; far fewer for 5). Calls at 5% are unreliable and calls at 2% essentially impossible. This agrees with Bick's empirical finding. The program should therefore: (a) never report absence of CHIP from a 30x WGS; (b) set its reporting floor near 5% to 10% VAF and state the floor; (c) state that the 2% definition cannot be applied at this depth; (d) use per-site depth, since coverage of any one gene exon can be well below the genome mean.

## 4. Germline versus somatic

- Near 50% (or near 100%) VAF suggests a germline variant, not a clone. Published rules: "Variant allele frequency (VAF) between 0.4–0.6 or >0.9 unless recurrent in COSMIC >5 times, or previously reported in clonal hematopoiesis" are flagged as likely germline or artifact (Jakobsen 2024). Arends 2024 (Leukemia, PMID 38637689): "Variants with VAF > 45% were classified as germline mutations."
- Population frequency: Jakobsen 2024 flags "Variant allele with a population allele frequency >1 in 1,000 according to any of three large polymorphism databases ... that is not a hotspot driver mutation".
- A real clone cannot exceed about 50% VAF for a heterozygous autosomal variant (a clone of all cells). Mean VAF of CHIP calls is far lower: Bick 2020 reports "The median variant allele fraction (VAF) of the CHIP mutations observed was 16%."
- Germline variants in leukemia-predisposition genes can masquerade as CHIP: Abelson 2018 (Nature, PMID 29988082): "Our driver curation strategy inevitably runs a small risk of including germline variants in familial AML genes." Mangaonkar 2026 lists, among clinical uses of CH testing, "to work-up potentially germline mosaic variants".
- Whole-genome data have no matched normal. Bick 2020 used a "panel of normal samples" of 100 people under 40 plus "an external reference of germline variants". A single-sample WGS report should do the same (panel of normals, population-frequency filter) and cannot prove somatic origin.

## 5. Known false-positive sources

Sources that name them:
- Oxidative damage and strand artifacts: Jaiswal 2014 analyzed SNVs "using MuTect with OxoG filtering" and removed false positives with "filters for known artifacts such as strand-bias and clustered reads, as well as by performing additional filtering for rare error modes using a 'panel of normals'". Their negative control: "found only 10 such variants in these genes, indicating that the rate of false discovery due to technical artifacts was low."
- Recurrent artifactual variants in specific genes: Vlasschaert 2023 (abstract only): "differentiating true CHIP mutations from sequencing artifacts and germ line variants is a considerable bioinformatic challenge" and the large call set "unmasks recurrent artifactual variants and highlights the importance of specialized filtering approaches for several genes, including TET2 and ASXL1." Also: "small changes in filtering parameters can considerably increase CHIP misclassification and reduce the effect size of epidemiological associations."
- Clustered and recurrent calls: Abelson 2018 flags "Any mutant allele reported within 75bp of another variant", "Mutations that were present in > 10% of the control cohort but not recurrent in COSMIC", and "As artifactual indels tend to be recurrent, any indels occurring in >2 samples were flagged". My note: the 75-bp rule is the practical proxy for mismapped or locally misaligned reads; I found no CHIP source that states "mismapped reads" in those words.
- Germline variants at VAF near 50%: see section 4.
- Gene-specific: the PMC text for Jaiswal 2014 notes that TET2 exon capture covered only part of the gene and that "the portion of exon 12 of ASXL1 that accounts for approximately 50% of the mutations in this gene had poor coverage depth", a coverage problem rather than a false positive; the same low-coverage regions matter for 30x WGS.
- Not found in a source I read: a numeric false-positive rate for CHIP calling from 30x WGS, and a named description of the ASXL1 homopolymer artifact. Do not state either.

## 6. Quick checklist for the program
1. Report only variants matching the driver rules in genes.json, at VAF at or above the program's floor (5% to 10% at 30x), with alt-read count, depth and strand counts.
2. Drop or flag calls with VAF 0.4 to 0.6 or above 0.9, population frequency above 1 in 1,000 (unless a known hotspot), calls within 75 bp of another variant, and low-complexity or homopolymer indels.
3. Print: "Detected from a 30x genome; clones below about 5% to 10% are not reliably seen, so absence of a finding does not exclude clonal hematopoiesis" and "Whether this meets the clinical definition (no cytopenia, no dysplasia, no neoplasia) was not assessed."
4. Show age with the finding; a call under 40 is rare and should be flagged for confirmation.
