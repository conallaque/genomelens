# What v2.0 changes

> **Disclaimer.** For Research Use Only — Not for Clinical Decision-Making. Research-grade software, not clinically validated. Nothing here is medical advice: take any result to a practicing physician or a certified genetic counselor or clinical geneticist before acting on it. Provided as is and used at your own risk; the author accepts no liability for decisions made from these results (see LICENSE Sections 18–19). See [DISCLAIMER.md](../DISCLAIMER.md) and [LICENSE](../LICENSE) Sections 18–20.

GenomeLens turns one person's genome file into reports on their own computer, and prices what each finding is worth for decisions about care. **v2.0 is the next release after v1.11; it is a release
candidate, not yet final.** This page says what it changes for someone who has not followed the work. It was first written on November 25, 2026, after the first integration batch, and checked again on November 26 and 27 against the second, the third and the fourth; it is not medical advice.

## What a person running it sees

- **A report that is easier to read.** The main report has five parts and a contents column, four decision tiles on the first page, the medicine-by-gene findings in one grid, and the long lists folded, in a light and a dark theme.
- **Every recommendation says how well it is supported.** A grade from one evidence hierarchy sits on each recommendation line, and a value of zero says which kind of zero it is. The pages of general lifestyle advice, which record no grade, say so in a line. The tables fit the printed page, the report prints light whatever the browser's color scheme, and the first page says how much of the gene panel the file could read.
- **Three lengths of report.** One run can write a short summary (the key findings, how far to trust them and what to do), a professional report (the economics, the evidence and the medicine findings in one compact table) or the comprehensive report, which is the default; the option is `--report-mode`, and the report-modes page says what each holds.
- **Pages for particular readers.** A plain-language page called "start here", a one-page pharmacist list and a wallet card for the medicines that matter, and an index page that lists everything a run wrote.
- **Re-checks without the genome.** When ClinVar reclassifies a variant, a saved run can be checked again without opening the genome file, and the re-check writes a page of what changed. A run can start from an alignment file alone, and with one, two variants in the same gene are phased from the reads that span both, so a compound heterozygote is told from two unrelated carriers.
- **A language model chosen by measurement.** The local model that writes the plain-language text is picked from a comparison of the models installed on the author's Mac, each sent the same prompts and checked against the findings; the default is the one that comparison recommends, and another installed model is one option away.
- **A local web page and, for Apple silicon Macs, an unsigned app.** Both run on the machine and send nothing about the person; they ask before downloading public reference data. The app comes with a checksum to check, and macOS asks the person to confirm the first opening.

## What changes in the numbers

- **All money is in 2026 US dollars**, and the willingness to pay is $118,891 per quality-adjusted life year. A cost is restated from the year its source gives.
- **Whose money a figure is** is part of the figure: a total adds only the reference-case rows, and rows from other viewpoints are held out and listed.
- **A finding the evidence does not support gets no value.** A DPYD genotype that rests on a single variant, or an allopurinol result with no published stratum for the person's ancestry, is shown but not priced.
- **Checks against published work are reported as found.** The models are compared with published outputs; where a check misses, the report says so. A standard reporting checklist (CHEERS 2022) is answered from the report's own data.
- **A polygenic percentile is an exact rank, and a locus counts once.** The percentile is read from the exact distribution of the score under the panel's own model, not from a normal curve, and variants that travel together count as one signal. A score near a threshold can land on the other side of it, and the value of a decision that fired on the threshold moves with it.
- **A price is not a value.** What a person would pay for tests on the market is a section of its own, "Commercial cost", apart from the values of findings.
- **Gene panels follow newer standards:** the ACMG list of genes to report (version 3.3), and the DPYD variants that EMA names.

## What changes for partners and builders

- **A documented partner record.** Version 2.0 of the contract adds the clinical and carrier decisions; a closed validator and a JSON Schema define it. A local interface with a job queue and a typed client lets a program submit a genome and read the record.
- **A documentation site** built from the repository's own documents, and a locked, checked set of software dependencies.
- **Intended use and limits in writing.** A statement of intended use and a list of limits, each limit with its number recomputed by a test, are in the documents and on the documentation site. Both are drafts for the author and counsel to review, and a test holds the outward-facing texts to the claims the program supports.
- **A Linux recipe.** A build recipe for Linux comes with a proof that runs the product and its launcher in a Debian container; the proof passed on its second run.

## How it is checked

Before release, v1.11 and v2.0 are run on the **same 50 public genomes**, and every difference between their results must have a named cause; a difference nobody can explain is an error. On the first batch the two differed in about 34,000 places in the seven
main result files, and 54 had no cause: two known mistakes, each a cost left in 2019 dollars (a screening row for men with a BRCA2 variant, and a cardiovascular statin row). On the fourth batch they differ in about 38,000 places and every one has a named cause. Both 2019-dollar mistakes are fixed, a separate rule that looks in every row of the results for a past year's dollars with no restatement finds none, and the partner record of each of the 50 runs passes its validator. The polygenic percentiles and the longevity score, which moved in many genomes, were recomputed from the saved genotypes to confirm their cause. A cause can be broad, so each candidate is also compared with the one before it, without causes: between the third and the fourth batch no priced total moves in any of the 50 genomes, and the differences that remain are the fourth batch's own changes. The check is run again at the freeze. Each fixed error is recorded in the changelog by number.

## What does not change

- **Everything stays on the person's machine.** There is no cloud service, and a language model, if used, runs locally and is checked against the findings.
- **It is research software, not a medical device.** It does not diagnose, and the reports say what they are not.
- **The report format version is unchanged**, and the files it read before still work. v2.0 adds one starting point, an alignment file alone, and reads a genotyping array exported as a VCF as the chip it is, not as a whole genome.

For the full list, see the [changelog](../CHANGELOG.md).

<!-- SPDX-FileCopyrightText: 2026 Conall R. Aque -->
<!-- SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0 -->
<!-- Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19). -->
