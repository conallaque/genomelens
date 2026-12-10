# Intended use

> **Disclaimer.** For Research Use Only — Not for Clinical Decision-Making. Research-grade software, not clinically validated. Nothing here is medical advice: take any result to a practicing physician or a certified genetic counselor or clinical geneticist before acting on it. Provided as is and used at your own risk; the author accepts no liability for decisions made from these results (see LICENSE Sections 18–19). See [DISCLAIMER.md](../DISCLAIMER.md) and [LICENSE](../LICENSE) Sections 18–20.

*A draft for the author and for counsel to review. It states what the repository supports. It is not legal advice, and it does not decide any regulatory
question.*

GenomeLens is a privacy-first genomic interpretation and health economics research program. It runs on the user's own computer, reads a raw genotype file (a
consumer array or a whole-genome file) and writes reports: findings with an evidence grade, pharmacogenomic guideline matches, and economic models that put a
conditional value on acting on a finding, with every assumption shown and a plain statement where the evidence is not enough to value one.

## What it is for

- Research and education about how genetic findings, the quality of the evidence and the cost of acting on them fit together.
- A research collaboration in which a partner's reviewers read the evidence grades, the economic states and the model audit, and say where they disagree.

## What it is not

- **Not a diagnostic test.** The report's header says it is informational and educational use only and is not a CLIA/CAP-certified clinical laboratory
  result, and that findings should be confirmed by a clinical laboratory before any medical decision.
- **Not validated against observed outcomes.** *Verified* means the code does what its notes say, under tests. *Source-checked* means the authors checked rows
  against their sources. A model that *reproduces a published model* matched that model's output. None of these is an outside validation, and no model has been
  validated against observed outcomes.
- **Not medical advice.** The lifestyle sections carry no evidence grade, and say so.
- **Not certified or compliant with a privacy or security framework.** No such review exists. The program runs on the user's machine (its optional AI step
  talks to a local model server only); that is a property of the design, not a certification.
- **Not a market claim.** Nothing in the program measures a market, a return on investment or a commercial advantage, and nothing outward-facing says otherwise.

## How to read each kind of output

| Output | What it is | What it is not |
|---|---|---|
| An evidence grade: Discuss with clinician, Potentially relevant finding, Informational, Exploratory or Cannot assess | The strongest source the program records for that line | A probability, or a recommendation to act |
| An economic result | A conditional value under the assumptions listed beside it | A forecast for one person, or a price anyone will pay |
| "Not established", "NOT AVAILABLE" or "none supported" | No evidence-supported model prices this finding, so nothing was valued | Zero dollars |
| "A measured zero" | A trial or a guideline measured no change in care | Missing evidence |
| A pharmacogenomic guideline line | A published guideline applies to the phenotype this file allows reading | A dosing instruction; where a file cannot support a call (copy number or ultrarapid status at CYP2D6 from an array, for example) the line says so |
| The coverage block | How many of the program's panel loci this file answered | A statement about loci the file does not contain |
| A report mode: `summary`, `professional` or `comprehensive` | The same analysis at a different length | A different analysis |

## Who may use it, and on what

Research use on the user's own data, or on public or synthetic data (the committed test genome, public genomes). A pilot that handles other people's data needs
its own consent, ethics and legal review; this repository cannot supply them.

## Where the limits are written

The report's header disclaimer; the coverage block on its first page; the model-grade line under every research value; the model-audit appendix; the glossary.

<!-- SPDX-FileCopyrightText: 2026 Conall R. Aque -->
<!-- SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0 -->
<!-- Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19). -->
