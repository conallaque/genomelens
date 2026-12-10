# Report modes

> **Disclaimer.** For Research Use Only — Not for Clinical Decision-Making. Research-grade software, not clinically validated. Nothing here is medical advice: take any result to a practicing physician or a certified genetic counselor or clinical geneticist before acting on it. Provided as is and used at your own risk; the author accepts no liability for decisions made from these results (see LICENSE Sections 18–19). See [DISCLAIMER.md](../DISCLAIMER.md) and [LICENSE](../LICENSE) Sections 18–20.

One run of GenomeLens makes one analysis. A report mode decides how much of that analysis the main report (`report.html`) writes. There are three, and the
default is the report as it has always been.

| Mode | For | What it holds | Printed pages on the test chip |
|---|---|---|---|
| `summary` | you: what was found, what to do about it, how far to trust it | the coverage and confidence block, the key findings, the executive summary, the recommendations, what this report read, consultation triggers, carrier status, a short pharmacogenomics block and the quality-control sections | 12 (measured) |
| `professional` | a clinician or a research partner reading the evidence | everything the summary holds, and the economics part, the clinical variants and condition detection, the pharmacogenomics section as one table, the medicine and risk-score sections, family planning, the methodology and the references | 50 (measured) |
| `comprehensive` | everyone; the default | every section, including wellness, ancestry, allergy genetics, traits and the model-audit appendix: the report as it was before modes existed | 136 (measured) |

The page counts are A4 pages printed by the program's own PDF function from a run on the committed synthetic test chip (a small consumer-array file made for testing); a genome
with more findings prints more pages in every mode. How they were taken is at the end of this page; the professional report is ten pages over the 20 to 40 the external review asked for.

## How to ask for one

```bash
python analyze.py my_dna.txt --no-ai --report-mode summary
python analyze.py my_dna.txt --no-ai --report-mode professional --pdf
python analyze.py my_dna.txt --no-ai                    # comprehensive, as before
```

One run writes one `report.html`; `--pdf` prints the mode you chose. To keep two lengths, run again and give the second run its own `--output`: the other pages
(`economics.html`, `supplements.html`, and the rest) are written beside it, as on any run. The page header and the PDF cover say which mode a file is, so a
short report is never mistaken for the whole analysis:

- summary: "Summary report: the comprehensive report holds every section, and the economics are on the economics page (economics.html)."
- professional: "Professional report: the comprehensive report holds every section."

## What a mode never does

- **It never changes a number, a verdict or an evidence grade.** There is one analysis and one set of results; a mode is a filter over the report's sections.
- **A section it keeps reads exactly as in the comprehensive report**, except the pharmacogenomics section, which has a shorter form in the other two modes
  (next heading). A test builds all three reports and compares them section by section.
- **It never shortens a section by dropping findings.** The professional pharmacogenomics section has a row for every finding; its detail is in the same page,
  folded.
- **It never renumbers.** Part numbers are the comprehensive report's. A mode that leaves a whole part out leaves a gap (the summary shows Parts 1, 3 and 6;
  the professional report Parts 1, 2, 3 and 6), so "Part 3" means the same thing in every mode.
- **It never leaves a dead link.** The links inside a kept section follow the mode; a test checks that none points at a section the mode does not hold.

## The pharmacogenomics section in each mode

The pharmacogenomics section is a third of the comprehensive report's printed length, because its gene-by-gene cards and the drug-database list print open.

- `comprehensive`: the full section.
- `professional`: one table with a row for each finding of a gene (gene, genotype read, phenotype, finding, verdict, evidence grade). The gene-by-gene cards,
  the drug-database list and the non-clinical panels stay in the same page as folds: they open on screen and do not print. Every actionable finding, every
  gene with its phenotype and every drug each gene's guideline names is a row; a test compares the table to the engine's own lists.
- `summary`: a short block, "what applies to you": the genes where a guideline recommends a change for your phenotype.

## Section by section

Each row is a section; "yes" means the mode holds it. This table is checked against the program on every test run, so it cannot go stale: change which
sections a mode holds and the test fails and prints the table to paste here.

<!-- sections-table:start -->
| Section | Summary | Professional | Comprehensive |
|---|---|---|---|
| **Part 1: Summary** | | | |
| Coverage and confidence | yes | yes | yes |
| Key findings | yes | yes | yes |
| Executive summary | yes | yes | yes |
| Actionable recommendations | yes | yes | yes |
| What this report read | yes | yes | yes |
| **Part 2: Economics** | | | |
| Other modeled values | no | yes | yes |
| Reference case and modeled value | no | yes | yes |
| Health economics per finding | no | yes | yes |
| Value of information | no | yes | yes |
| Commercial cost | no | yes | yes |
| Payer view (hypothetical) | no | yes | yes |
| **Part 3: Health and medicines** | | | |
| Supplement stack | no | no | yes |
| APOE genotype | no | yes | yes |
| Clinical variants | no | yes | yes |
| Condition detection | no | yes | yes |
| Urinary tract genetics | no | yes | yes |
| Novel variants | no | yes | yes |
| From your reads | no | yes | yes |
| Carrier status | yes | yes | yes |
| Consultation triggers | yes | yes | yes |
| Variant interactions | no | yes | yes |
| Eye health: keratoconus | no | yes | yes |
| Allergies and hypersensitivity | no | no | yes |
| Pharmacogenomics | short block (what applies to you) | table (a row for every finding) | full section |
| PGx variant annotations | no | yes | yes |
| Top drugs screen | no | yes | yes |
| Medication review | no | yes | yes |
| Drug-response simulation | no | yes | yes |
| Polygenic risk scores | no | yes | yes |
| Expanded polygenic risk scores | no | no | yes |
| Predicted biomarker and trait profile | no | no | yes |
| Mendelian randomization | no | no | yes |
| Genetic longevity profile | no | no | yes |
| Family planning | no | yes | yes |
| Reproductive genetics simulator | no | yes | yes |
| Separate arms | no | yes | yes |
| Wellness | no | no | yes |
| Detoxification | no | no | yes |
| Urologic panel | no | no | yes |
| Metal handling and oxidative defense | no | no | yes |
| Immunogenetics | no | no | yes |
| Immune genotype (HLA) | no | no | yes |
| Neurochemistry | no | no | yes |
| Addiction genetics | no | no | yes |
| Holistic synthesis | no | no | yes |
| Environmental optimization | no | no | yes |
| Life-stage playbook | no | no | yes |
| Category tables (every variant, by category) | no | no | yes |
| Cross-category interactions | no | no | yes |
| **Part 4: Ancestry and traits** | | | |
| Ancestry | no | no | yes |
| Deep ancestry | no | no | yes |
| Ancient DNA | no | no | yes |
| Ancestral story | no | no | yes |
| Y-DNA haplogroup | no | no | yes |
| mtDNA haplogroup | no | no | yes |
| Local ancestry | no | no | yes |
| Runs of homozygosity | no | no | yes |
| Blood type | no | no | yes |
| Trait genetics | no | no | yes |
| Trait predictions | no | no | yes |
| **Part 5: Exploratory research** | | | |
| Neurodevelopment and cognitive genetics | no | no | yes |
| **Part 6: Data quality and methods** | | | |
| Data quality and callability | yes | yes | yes |
| What the file contained | yes | yes | yes |
| Imputation | no | yes | yes |
| References and evidence | no | yes | yes |
| Methodology | no | yes | yes |
| Appendix: model audit | no | no | yes |
| Interpretation by the local AI (only when that step runs) | no | yes | yes |
<!-- sections-table:end -->

## How the page counts were taken

Each mode was run on the committed synthetic test chip (`analyze.py` with `--no-ai` and `--pdf`, and `--report-mode` set to each mode in turn) on the Lane E stack over batch 3's main `defd9a36` (2026-11-26) and printed to A4 by the program's own PDF
function (Chromium). **Summary 12 pages, professional 50, comprehensive 136**: measured. The measurement before batch 3 (build `d4e52ce6`) was 11, 45 and 122, and the comprehensive report was 163 pages before the print fit; the growth is
the content other lanes added in batch 3, since the changes this page's own lane made after that measurement move no page (a test prints the same document tagged and untagged and compares). A genome with more findings prints more pages in every mode, and a whole-genome file more than a chip.

**The professional report is ten pages over the 20 to 40 the external review asked for, and no finding was dropped to shorten it.** Where its 50 pages go on this file (from the PDF's own outline, which the export now carries): the economics part 26
(other modeled values 10, the by-category tables 3, the pooled reference case and the modeled total 9, health economics per finding 3, commercial cost 1), pharmacogenomics 4 (the compact table 3 and the top-drugs screen 1; the full section is about 20),
data quality 2, methodology 3, and 15 for the cover, the contents, the key findings, the coverage block, the recommendations, carrier status, consultation triggers, eye health, polygenic scores, family planning, reproduction and references.
Printing the economics tables more compactly, as was done for pharmacogenomics, is the next lever; it has not been done.

**The payer view adds pages (D3, 2026-11-28).** The author put the payer view (a hypothetical plan's budget and the value of information about adopting the program, under "Hypothetical, based on assumptions") into the professional and the comprehensive report and left it out of the summary. Printed by the program's own PDF function from the golden harness's synthetic report, the professional report went from 51 to 55 pages and the comprehensive report from 130 to 135 (measured on the main of batch 10, on that report, which is smaller than the committed chip's full run above): four and five pages. The section is the same in every report, so the added pages do not grow with the genome. The economics parity audit reads the section as a separate, unsummed illustration (it carries the audit's mark for one and the badge "HYPOTHETICAL:"), so none of its figures is a canonical result and none is in any total.

<!-- SPDX-FileCopyrightText: 2026 Conall R. Aque -->
<!-- SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0 -->
<!-- Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19). -->
