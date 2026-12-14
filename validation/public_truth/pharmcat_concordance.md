# PharmCAT and GenomeLens against GeT-RM: concordance by input type

> **Disclaimer.** For Research Use Only — Not for Clinical Decision-Making. Research-grade software, not clinically validated. Nothing here is medical advice: take any result to a practicing physician or a certified genetic counselor or clinical geneticist before acting on it. Provided as is and used at your own risk; the author accepts no liability for decisions made from these results (see LICENSE Sections 18–19). See [DISCLAIMER.md](../../DISCLAIMER.md) and [LICENSE](../../LICENSE) Sections 18–20.

GenomeLens and PharmCAT, a widely used open-source pharmacogenomics caller, were each run on the same public genomes and scored against the same independent truth with the same rules. This page reports how often each tool's stated star-allele pair equals the reference, for three forms of the same sequencing data. These are benchmark counts on public genomes. They are not clinical validation and they do not show that either tool is better than the other.

## What these numbers describe

The counts were measured on a frozen research build of GenomeLens (program revision `b76a6bb1`, setup manifest `29c8ec0d`) and PharmCAT v3.4.0. **They were reproduced on this release's code (commit `cab55b3`) on December 13, 2026: all 148 of 148 samples gave identical drug-gene results for the gVCF and the variant-sites-only forms.** The gVCF-plus-reads row was not rerun; it comes from the measured build. The method, the truth tables and the scoring code are in this repository, so anyone can measure it again.

## The setup

- **Samples.** 148 public 1000 Genomes samples at 30x with GeT-RM reference genotypes: 93 in a development set and 55 in a held-out set. The held-out set was chosen by a fixed rule that picks no sample by hand (`tools/benchmark/public_truth_split.py`), but its samples had been run and seen before that rule existed and it was scored during development, so it is *less exposed, not unseen*.
- **Pairs.** One sample and one gene make a pair. Development has 536 pairs and held-out 302. Pairs whose truth names an allele that CPIC does not define (33 and 17) and one structural DPYD row in each set are left out, which leaves **502 compared pairs in development and 284 in held-out**.
- **Genes.** CYP2B6, CYP2C9, CYP2C19, CYP3A5, DPYD, NUDT15, SLCO1B1, TPMT, UGT1A1 and VKORC1.
- **Truth.** The CDC GeT-RM consensus genotypes (consolidated PGx and HLA table V4, 2025-01-22). Where GeT-RM lists alternatives, any of them counts.
- **Scoring.** A tool's own stated pair, as an unordered pair of allele names, must equal a pair the consensus allows. A gene with no stated pair, a list of alternatives, an allele outside a tool's panel or an unread defining position all count as misses, for both tools alike. The full rules are in `tools/benchmark/public_truth_fair.py`.
- **Three input forms of the same genomes.** (1) A whole-genome gVCF, which records the positions that matched the reference as well as the variants. (2) The gVCF together with the sequencing reads, so a tool can phase nearby variants. PharmCAT cannot use reads, so its gVCF result stands for it. (3) A VCF with only the variant sites, made by removing the reference records, where a position that is not listed cannot be told apart from a position that was never read.

## Exact star-allele pair, by input form

| Input form and tool | Development | Held-out |
|---|---|---|
| gVCF: PharmCAT | 423 of 502 (84.3%) | 244 of 284 (85.9%) |
| gVCF: GenomeLens | 422 of 502 (84.1%) | 250 of 284 (88.0%) |
| gVCF plus reads: GenomeLens | 423 of 502 (84.3%) | 250 of 284 (88.0%) |
| Variant sites only: PharmCAT, treating an unlisted site as reference | 423 of 502 (84.3%) | 244 of 284 (85.9%) |
| Variant sites only: PharmCAT, without that assumption | 275 of 502 (54.8%) | 146 of 284 (51.4%) |
| Variant sites only: GenomeLens | 403 of 502 (80.3%) | 240 of 284 (84.5%) |

What the table shows:

- **On a gVCF the two tools are close.** They differ by 1 pair in the development set (PharmCAT 423, GenomeLens 422) and by 6 in the held-out set (PharmCAT 244, GenomeLens 250) of 502 and 284 compared pairs.
- **Reads changed 1 development pair and 0 held-out pairs** for GenomeLens.
- **A file that lists only the variant sites is harder.** GenomeLens never assumes an unlisted site is reference, because it cannot know the site was read. It lost 19 exact pairs in development and 10 in held-out against its own gVCF result, and states "not determined" more often instead.
- **PharmCAT matches its gVCF result on that file only when it is told to treat an unlisted site as reference.** Without that setting, its exact counts fall to the last PharmCAT row. The setting is a choice about missing data, and a report should say which one was used.

## Wrong phenotype and no phenotype stated

A tool's stated metabolizer phenotype is compared with the phenotype CPIC assigns to the consensus pair. "No phenotype" counts pairs where a tool states none, including a gene it does not give a phenotype for or a pair it left undetermined.

| Input form and tool | Wrong phenotype (development; held-out) | No phenotype stated (development; held-out) |
|---|---|---|
| gVCF: PharmCAT | 5; 0 | 46; 18 |
| gVCF: GenomeLens | 5; 2 | 8; 1 |
| Variant sites only: PharmCAT, treating an unlisted site as reference | 5; 0 | 46; 18 |
| Variant sites only: PharmCAT, without that assumption | 29; 11 | 175; 107 |
| Variant sites only: GenomeLens | 5; 2 | 77; 38 |

The "no phenotype" columns are not like for like. PharmCAT states no phenotype for VKORC1 and for many DPYD pairs, so its counts there are high for a reason that has nothing to do with accuracy.

## DPYD, where a miss matters most

DPYD carries the fluoropyrimidine-toxicity risk. A **missed carrier** is a sample whose truth is an intermediate or poor metabolizer and whose call says normal. A **false carrier** is the reverse. A **withheld** call is a pair where a tool states no phenotype although the truth is an intermediate or poor metabolizer.

| Input form and tool | Missed carriers (development; held-out) | False carriers (development; held-out) | Withheld carrier calls (development; held-out) |
|---|---|---|---|
| gVCF: PharmCAT | 0; 0 | 1; 0 | 9; 6 |
| gVCF: GenomeLens | 0; 0 | 1; 2 | 0; 0 |
| Variant sites only: PharmCAT, without the reference assumption | 0; 0 | 1; 0 | 9; 6 |
| Variant sites only: GenomeLens | 0; 0 | 1; 2 | 6; 3 |

No tool and no input form missed a DPYD carrier in either set (0 missed carriers across every row above). On variant sites only, GenomeLens withholds a DPYD phenotype rather than guess, which avoids a false normal call but is not a correct call. The false-carrier and withheld columns are not like for like, because the tools name and report DPYD states differently: read them as a description of each tool's behavior, not as a ranking. Two of the DPYD truths are contested (cell lines NA07048 and NA07055); leaving them out changes no exact count and lowers GenomeLens's wrong-phenotype count by one in each set.

## Limits

- **Counts, not rates.** The samples are an enriched public benchmark of 1000 Genomes cell lines, not a population, and ten genes. The numbers say how often the calls match a reference in this set. They do not estimate how often a person's result is right.
- **The reference is an assay, not the biology.** GeT-RM consensus genotypes come from the assays used to characterize each sample. An allele an assay did not test is reported as *1, so a correct call of an untested allele can look like a miss for both tools.
- **DPYD phenotype truth is partly circular.** It is derived from the CPIC activity-score source that GenomeLens also uses.
- **Held-out is less exposed, not unseen.** It was scored while the calling was being improved.
- **Cell-line DNA and 30x sequencing are the easy case.** A person's blood or saliva sample, and a consumer genotyping chip, will do worse, and the program says so in its reports.
- **No claim of superiority and no clinical use.** Drug-gene results need confirmation by a clinical laboratory before any treatment decision.

## Run it yourself

The truth tables, the scoring rules and the runners ship in this repository. The commands are in [validation/public_truth/README.md](README.md); the scorer is `tools/benchmark/public_truth_fair.py`; `tests/unit/test_public_truth_scoring.py` checks the rules on synthetic samples. The counts above are in `validation/public_truth/results/tier_concordance.json`, and this page is written from that file by `python3 -m tools.benchmark.public_truth_tiers_doc`.

## Credits

This comparison uses the work of others, credited here. It is GenomeLens's own analysis, and it is not endorsed by, affiliated with or certified by any of these projects or organizations.

- **PharmCAT.** Developed by the PharmGKB/ClinPGx team at Stanford University with the University of Pennsylvania and collaborators. https://github.com/PharmGKB/PharmCAT, MPL-2.0. Sangkuhl K, et al. Pharmacogenomics Clinical Annotation Tool (PharmCAT). *Clin Pharmacol Ther.* 2020;107(1):203–210. https://doi.org/10.1002/cpt.1568
- **GeT-RM.** CDC Genetic Testing Reference Material Coordination Program, with Coriell Cell Repositories and the testing laboratories that characterized the samples. https://www.cdc.gov/lab-quality/php/get-rm/. Pratt VM, et al. Characterization of 137 genomic DNA reference materials for 28 pharmacogenetic genes: a GeT-RM collaborative project. *J Mol Diagn.* 2016;18(1):109–123. https://doi.org/10.1016/j.jmoldx.2015.08.005
- **1000 Genomes Project** and the high-coverage DRAGEN reprocessing of its samples, for the sequencing data.
- **CPIC** (Clinical Pharmacogenetics Implementation Consortium), for allele definitions and phenotype tables, CC0 1.0.
- **PharmVar**, for the star-allele site table the benchmark uses (CC BY-SA 4.0; see [THIRD_PARTY_NOTICES.md](../../THIRD_PARTY_NOTICES.md)).

Copyright © 2026 Conall R. Aque. All rights reserved except as expressly granted.
