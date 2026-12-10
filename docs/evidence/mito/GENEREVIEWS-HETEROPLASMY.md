# GeneReviews on mitochondrial heteroplasmy levels (read 2026-11-07)

> **Disclaimer.** For Research Use Only — Not for Clinical Decision-Making. Research-grade software, not clinically validated. Nothing here is medical advice: take any result to a practicing physician or a certified genetic counselor or clinical geneticist before acting on it. Provided as is and used at your own risk; the author accepts no liability for decisions made from these results (see LICENSE Sections 18–19). See [DISCLAIMER.md](../../../DISCLAIMER.md) and [LICENSE](../../../LICENSE) Sections 18–20.

**Why this file exists.** The mitochondrial findings in "From your reads" print a blood heteroplasmy level. Before 2026-11-07 a level-to-disease note came only from McCormick 2020
(m.3243A>G, m.8993T>C). The author approved downloading NCBI's literature-archive package of GeneReviews (`gene_NBK1116.tar.gz`, about 640 MB) so the
mitochondrial chapters could be read in full. They were read from that package's XML, and the package was deleted afterwards; the six chapters stay as a local reading copy outside the repository.

**License.** Each chapter carries the University of Washington copyright and grants reproduction, distribution and translation only for noncommercial research purposes.
This program may be sold, so `data/mito/pathogenic_variants.json` ships only this program's own wording (`heteroplasmy_note.text`). The short quotes below are kept
only here, as the record of what was read.

## Chapters read

| Chapter (GeneReviews; file in the package) | Last update | Used for |
|---|---|---|
| Mitochondrial DNA-Associated Leigh Syndrome Spectrum (`narp`) | 2024-05-09 | m.8993T>G, m.8993T>C, other Leigh-associated variants |
| Leber Hereditary Optic Neuropathy (`lhon`, NBK1174) | 2021-03-11 | m.3460G>A, m.11778G>A, m.14484T>C |
| Nonsyndromic Hearing Loss and Deafness, Mitochondrial (`mt-deafness`, NBK1422) | 2018-06-14 | m.1555A>G |
| Primary Mitochondrial Disorders Overview (`mt-overview`) | 2021-07-29 | every other variant; the blood-negative caveat |
| MELAS (`melas`) | 2018-11-29 | read; states no heteroplasmy level, so McCormick 2020 stays the source for m.3243A>G |
| MERRF (`merrf`) | 2021-01-07 | read; states no heteroplasmy level, so the general note applies to m.8344A>G |

## What each note says and the sentence behind it

* **m.8993T>G.** Note: at about 70-90% the usual picture is NARP, above about 90% Leigh syndrome; carriers below about 60% usually have no symptoms or mild ones.
  Source sentences: "Individuals with a heteroplasmy level below 60% are usually asymptomatic"; "moderate heteroplasmy levels (70%-90%) ... may present with the milder phenotype of NARP,
  while those with more than 90% abnormal mtDNA typically present with LSS". The chapter adds that asymptomatic adults with up to 75% have been reported; the note says "usually".
* **m.8993T>C.** Note: people with symptoms generally carry more than 90%, and some carriers above 90% have none. Source: "generally all symptomatic individuals with m.8993T>C have a heteroplasmy
  level greater than 90%"; "some asymptomatic individuals ... greater than 90%". The shipped `heteroplasmy_disease_level` from McCormick 2020 already says this and is the one printed.
* **LHON (m.3460G>A, m.11778G>A, m.14484T>C).** Note: affected people generally carry more than 70% in blood cells; about 10-15% of carriers are heteroplasmic. Source: "affected individuals
  generally have more than 70% mutated mtDNA in leukocytes"; "Heteroplasmy is present in 10%-15% of individuals with a LHON-causing mtDNA variant."
* **m.1555A>G.** Note: in one family study the risk of hearing loss rose with the level; for aminoglycosides any detected level counts (CPIC). Source: the level "correlated with hearing loss penetrance
  in five families" (Zhu et al 2014, as cited by the chapter). The aminoglycoside rule is CPIC's and is unchanged (`data/mito/aminoglycoside.json`).
* **Other Leigh-associated variants** (disease text names Leigh syndrome). Note: outside levels near 0% or near 100% the level does not predict outcome. Source: "It is not possible to use heteroplasmy level to predict outcome
  ... unless the value is near 0% or near 100%."
* **Every other variant.** Note: the sources read give no level for this variant; disease depends on the share in each tissue and a threshold effect, and the share differs between tissues and relatives,
  so a blood level does not predict symptoms. Source: "the proportion of mtDNA pathogenic variants must exceed a critical threshold level"; "may vary among individuals within the same family, and also among organs and tissues".
* **Caveat added to every mitochondrial result** (`risk/mito_interpret.CAVEATS`): finding no variant in blood does not rule one out. Source: "the proportion of mutated mtDNA in blood may be undetectable".

Counts in the shipped file: 5 variant-specific notes (m.8993T>G and the four above), 45 general notes; m.3243A>G and m.8993T>C keep their McCormick 2020 levels, which the report prints first.

NBK numbers are given only where the chapter's own XML shows its link; the others are named by their file in the package.
