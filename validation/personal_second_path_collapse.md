# Personal-sheet second paths: collapsed

> **Disclaimer.** For Research Use Only — Not for Clinical Decision-Making. Research-grade software, not clinically validated. Nothing here is medical advice: take any result to a practicing physician or a certified genetic counselor or clinical geneticist before acting on it. Provided as is and used at your own risk; the author accepts no liability for decisions made from these results (see LICENSE Sections 18–19). See [DISCLAIMER.md](../DISCLAIMER.md) and [LICENSE](../LICENSE) Sections 18–20.

<!-- historical-record -->
> **Historical record**, written 2026-09-23. It describes the program as it was then: paths, line numbers, counts and test results may no longer match the code. For the current program read [`ARCHITECTURE.md`](../ARCHITECTURE.md) and [`docs/reference/PROGRAM_INDEX.md`](../docs/reference/PROGRAM_INDEX.md).

**Date:** 2026-09-23. **Inputs:** synthetic only.

## What was wrong

`analyze_personal_economics` computes `total_net`, which the pipeline logs as
"modeled net benefit" and the main report prints as "Curated individual
subset". Seven of its blocks priced findings that their upstream producers
already emit into `findings_with_economics`. Each multiplied a curated figure
by a bare constant and bypassed every refusal the registry loop applies:

| Block | Rule it applied | Upstream state of the same finding |
|---|---|---|
| Compound interactions | `outcome_value × 0.25` | curated row (legacy id) |
| Expanded PGS | `outcome_value × 0.10`, `QALY × 0.5` | registry row (legacy id) |
| Addiction genetics | `outcome_value × 0.12`, `QALY × 0.3` | **hypothetical source: refused** |
| Neurochemistry (COMT) | `outcome_value × 0.10`, `QALY × 0.3` | **source-genre mismatch: refused** |
| Mendelian randomization | `excess risk × cost × 0.3` | curated row (legacy id) |
| PheWAS | `outcome_value × 0.08`, `QALY × 0.3` | curated row when the producer emits one |
| Wellness (pooled) | flat 2,000 USD per variant, called "an assumption" in its own text | **source-genre mismatch: refused** (vitamin D) |

This is the fifth instance of a pattern the file already fixed for the HLA,
carrier and clinical-variant paths: a policy enforced at one call site is
bypassed by the next path that reaches monetization.

The biological-age block had two further defects:

- It booked the absolute value of the excess risk, so a biologically
  *younger* clock was credited as a benefit of acting.
- It read no PhenoAge state, so a conditional test computed from synthetic
  labs could book value.

## What changed

- **The seven blocks price nothing.** Where the upstream producer, run on the
  same item, emits a row, that row is the single valuation and stays visible.
  Where it emits nothing, the finding is listed in the not-monetized ledger
  with the reason and no cost. It is never dropped.
- **Biological age** is booked only for a `PHENOAGE_MEASURED` result with a
  positive excess. A younger clock is recorded as information only. A
  conditional or unstated state is recorded as not measured.

## Wiring table: synthetic reference profile

The BEFORE column is taken at `f42014b`. Removed amounts are item net values
over 10 years.

| Removed item | Before | Now carried by | State |
|---|---|---|---|
| Expanded PGS: hypertension | $24,186 | `legacy:expanded_polygenic_score:elevated_hyperte…` | registry row, visible |
| Compound interaction: MTHFR 677TT | $23,915 | `legacy:mthfr:mthfr_677tt_methylfolate_supplement` | curated row, visible |
| PheWAS: LDL | $8,893 | no upstream row for this input shape | not-monetized ledger |
| Addiction: alcohol | $7,719 | no upstream row for this input shape; the source is hypothetical upstream | not-monetized ledger |
| Neurochemistry: COMT | $4,170 | real analyzer: COMT row, source-genre mismatch | refused, visible |
| Wellness (pooled) | $3,639 | real analyzer: nutrition row, source-genre mismatch | refused, visible |
| Mendelian randomization: LDL → CAD | $1,140 | `legacy:mendelian_randomization:mr_elevated_ldl_c…` | curated row, visible |
| Biological age −4 years (younger variant only) | $12,024 | — | information only |

| Profile | `total_net` before | after | Removed |
|---|---|---|---|
| Biological age +4 years | $89,250 | $15,588 | $73,662 |
| Biological age −4 years | $100,019 | $14,333 | $85,686 |

Two items survive: the prediabetes DPP item ($14,333) and, in the older
variant, biological age ($1,255). Both rest on unsourced parameters and are
qualified as ASSUMPTION in the canonical surface.

**Public GIAB trio.** The identical individual total of $5,937 for HG002,
HG003 and HG004 was COMT ($4,170) plus pooled wellness ($1,767). Both items
are collapsed, so the trio's individual arm now books nothing and says so.

## The five monetized/no-value contradictions (commit `33f6473`)

CCR5-delta32, OPRM1 A118G, vitamin D synthesis, HFE H63D and MEFV carrier
were reproduced from real analyzers on synthetic genotypes. All five are
refused upstream (signal-only, source-genre mismatch, eligibility). The
payload's parametric loop marked every row monetized, because `_f` turns a
missing NMB into 0.0 and the flag tested `is not None`.

The findings-first pages printed "$0" as each row's expected NMB, and the
validator raised five "Monetized flag without a value" errors. The flag is
now derived from canonical state: the upstream refusal, or the inert flag
the parametric table now carries. All five are now not monetized, carry
`None` and a reason, and raise no validator error.
