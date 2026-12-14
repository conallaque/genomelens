# Limitations

> **Disclaimer.** For Research Use Only — Not for Clinical Decision-Making. Research-grade software, not clinically validated. Nothing here is medical advice: take any result to a practicing physician or a certified genetic counselor or clinical geneticist before acting on it. Provided as is and used at your own risk; the author accepts no liability for decisions made from these results (see LICENSE Sections 18–19). See [DISCLAIMER.md](../DISCLAIMER.md) and [LICENSE](../LICENSE) Sections 18–20.

What the program does not do, with its numbers where it has them. The numbers are measured on the committed synthetic test chip, a made-up consumer-array file
made for testing. Most of its 200,027 rows sit away from the program's loci, so it answers far fewer of them than a real file does: a public
array file (1000 Genomes sample NA12878, Illumina Omni 2.5, 713,653 rows in consumer-chip text form) answered 108 of 246 loci (43.9%) on this
release's code (measured December 14, 2026; no test rechecks it). A real file's report gives that file's own numbers on its first page. A test recomputes every number below, so this
page cannot drift. Like [INTENDED_USE.md](INTENDED_USE.md), it is a draft for the author and for counsel.

| # | Limit | What it means for a reader | Measured on the test chip | Where the report shows it |
|---|---|---|---|---|
| 1 | A consumer array answers a fraction of what the program asks | A finding that depends on a locus the file lacks is "not read", never "not present" | 31 of 246 panel loci answered (12.6%); panel by panel below | the coverage block on page one; the data-quality section |
| 2 | Copy number and ultrarapid status at CYP2D6 are not read from an array | A normal-metabolizer call from an array does not rule out a gene duplication or ultrarapid metabolism | CYP2D6: ultrarapid status not assessed; copy number not assessed | the pharmacogenomics section, and the professional report's table (flags beside the phenotype) |
| 3 | No model is validated against observed outcomes | The economic results are research values: conditional on their assumptions, matched to a published model where one exists, never tested against what happened to people | not applicable: no such validation has been done | the model-grade line under every research value; the model-audit appendix |
| 4 | Lifestyle guidance carries no evidence grade | A reader cannot tell strong support from weak for these lines, so none of them is a graded recommendation | 4 report sections and 3 pages carry one line that says so | the first line of each: "These are general lifestyle guidance with no evidence grade; the graded lines are in the report's recommendation list." |
| 5 | Polygenic scores are curated-variant approximations | A score here is not a clinical-grade polygenic score: it is built from a curated list of variants, so it approximates what a full score would say | the report header says so in one sentence | the report header |
| 6 | The exploratory research part is not a set of findings | It holds research-stage genetics kept apart from the medical summary; none of it is a clinical finding | one section (neurodevelopment and cognitive genetics) in its own part | Part 5, "Exploratory research" |
| 7 | An unvalued finding is not a zero | "Not established" or "none supported" means nothing was valued; "A measured zero" means a trial or a guideline measured no change in care | not applicable | the economics part (the headline tile and the modeled-total card) |
| 8 | Prices are 2026 US dollars on a preliminary index | Every dollar is restated to 2026 with an index that is still preliminary (the mean of January to September 2026); a test fails if it is not re-recorded after January 31, 2027 | not applicable | the CHEERS checklist in the economic report (currency and price year) |
| 9 | Accessibility has been checked by programs, not by people | The reports pass automated structure checks, but nobody has used them with a screen reader or with the keyboard alone, and some text is below the contrast the checks ask for; no conformance with any accessibility standard is claimed | not applicable: the checks, their measured results and what was not checked are in [ACCESSIBILITY.md](ACCESSIBILITY.md) | not shown in the report |
| 10 | A very large report may not print to PDF | Printing or exporting a very large comprehensive report to PDF can fail; open the HTML report instead, or use the summary or professional length. | not applicable (seen on a 4.3 MB comprehensive whole-genome report, not on the test chip) | `--pdf` and the browser's print; `--report-mode summary` or `professional` |

## Panel by panel (the first limit)

Each panel is a list of loci the program asks the file about; "answered" means the file held a call there. These are the synthetic test chip's counts.

<!-- panel-table:start -->
| Panel | Answered | Asked | Percent answered |
|---|---|---|---|
| Genetic longevity proxy | 3 | 8 | 37.5% |
| Supplements | 5 | 16 | 31.2% |
| PheWAS | 11 | 85 | 12.9% |
| PGx | 3 | 26 | 11.5% |
| PRS/PGS | 7 | 66 | 10.6% |
| Y-DNA | 2 | 41 | 4.9% |
| ABO / blood type | 0 | 4 | 0% |
| **All panels** | **31** | **246** | **12.6%** |
<!-- panel-table:end -->

<!-- SPDX-FileCopyrightText: 2026 Conall R. Aque -->
<!-- SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0 -->
<!-- Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19). -->
