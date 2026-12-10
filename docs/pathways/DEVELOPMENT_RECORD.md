# Development record: rare-disease and pediatric pathways

> **Disclaimer.** For Research Use Only — Not for Clinical Decision-Making. Research-grade software, not clinically validated. Nothing here is medical advice: take any result to a practicing physician or a certified genetic counselor or clinical geneticist before acting on it. Provided as is and used at your own risk; the author accepts no liability for decisions made from these results (see LICENSE Sections 18–19). See [DISCLAIMER.md](../../DISCLAIMER.md) and [LICENSE](../../LICENSE) Sections 18–20.

<!-- historical-record -->
> **Historical record**, written 2026-10-03. It describes the program as it was then: paths, line numbers, counts and test results may no longer match the code. For the current program read [`ARCHITECTURE.md`](../../ARCHITECTURE.md) and [`docs/reference/PROGRAM_INDEX.md`](../../docs/reference/PROGRAM_INDEX.md).

A technical record of how the pathway work in GenomeLens v1.1 was built: its sources and capabilities.

- Built on the v1 commit `4eaf729`.
- Built from: public peer-reviewed literature and guidelines (each source is listed with its PMID/DOI/URL in
  `docs/pathways/EVIDENCE_LEDGER.md`, generated from `data/evidence/pathway_evidence.json`); public databases where
  licensing permits (ClinVar, NCBI, CMS payment files, NADAC, the USRDS Annual Data Report, CDC growth charts, BLS CPI);
  the GenomeLens architecture as it stood at `4eaf729`; and synthetic test fixtures written for this purpose.
- Fixtures are synthetic profiles with invented parameters and arbitrary values; public genomes are used only
  where their manifests say so.
- Model documents are generated from code (`scripts/render_alport_methods.py`,
  `scripts/render_pathway_evidence_ledger.py`) so they cannot drift from it; tests check that.

## Capabilities
| Area | What changed |
|---|---|
| X-linked findings | COL4A5 and BTK read by sex and zygosity; heterozygous COL4A5 women described as having X-linked Alport syndrome; a heterozygous call in a male flagged discordant |
| No silent drops | every ClinVar P/LP finding is priced or listed with a reason (unpriced rows are not counted as sequencing-only); the carrier cap of six removed |
| Children | no adult carrier value is given to a child; relatives' value is a separate, research-tier row |
| BRCA1 | an explicit model range with "outside the model's range, not clinically irrelevant" beyond it |
| CYP2D6 | CPIC activity values and bins; a normal call needs every defining site; structural classes stated as not assessed; a child excluded from adult decisions; no claim to replace a copy-number assay |
| Licensing | a restricted drug-gene file is refused in a commercial build |
| Alport | a research-tier model of earlier RAAS blockade (structure, assumptions and range in ALPORT_METHODS.md) and a life-course model (library only: not reachable from a production run) |
| BTK | actionable, value not established, with the reason |
| Inputs | multi-sample and genotype-less VCFs refused; assay scope declared; full SHA-256 recorded |
| Life-course toolkit | annual value streams, counterfactual worlds, diagnosis-timing distributions, deferred option value, family ledgers, exposure bounds, confirmatory information, a fail-closed population bridge, PSA tools, value statuses, claim tracing, case-input schema (library only) |

<!-- SPDX-FileCopyrightText: 2026 Conall R. Aque -->
<!-- SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0 -->
<!-- Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19). -->
