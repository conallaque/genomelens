# SSA 2023 period life table: pinning and validation

> **Disclaimer.** For Research Use Only — Not for Clinical Decision-Making. Research-grade software, not clinically validated. Nothing here is medical advice: take any result to a practicing physician or a certified genetic counselor or clinical geneticist before acting on it. Provided as is and used at your own risk; the author accepts no liability for decisions made from these results (see LICENSE Sections 18–19). See [DISCLAIMER.md](../../DISCLAIMER.md) and [LICENSE](../../LICENSE) Sections 18–20.

<!-- historical-record -->
> **Historical record**, written 2026-09-15. It describes the program as it was then: paths, line numbers, counts and test results may no longer match the code. For the current program read [`ARCHITECTURE.md`](../../ARCHITECTURE.md) and [`docs/reference/PROGRAM_INDEX.md`](../../docs/reference/PROGRAM_INDEX.md).

Generated during the mortality-hardening phase. Every figure here was
computed from the vendored artifact, not quoted from memory.

## What was pinned

| field | value |
|---|---|
| dataset id | `ssa_period_life_table_2023_TR2026` |
| artifact | `data/econ/mortality/ssa_period_life_table_2023_TR2026.csv` |
| provenance | `…provenance.json` |
| agency | US Social Security Administration, Office of the Chief Actuary |
| vintage stamp, verbatim | `Period Life Table, 2023, as used in the 2026 Trustees Report` |
| source page | `https://www.ssa.gov/oact/STATS/table4c6.html` |
| measure | `QX_ANNUAL_PROBABILITY` |
| unit, source's own words | "Probability of dying within one year." |
| ages | 0–119, single year, contiguous |
| rows | 240 (120 ages x 2 sexes) |
| sha256 | `d8957ba12ab28321c468a6b04234b878c1ce5a09985477baa326203464e81d77` |
| license | `US_GOVERNMENT_WORK_INFERRED_NOT_EXPLICITLY_VERIFIED` |
| extraction | `tools/pin_ssa_life_table.py` |

### How vintage was established

Not from the filename and not from the retrieval year. The page's own
body text was captured and contains the string above. The retrieved
year selector also confirms the trap that makes this necessary:

| option label | href |
|---|---|
| 2023 (2026 TR) | `table4c6.html` ← the rolling slot |
| 2022 (2025 TR) | `table4c6_2022_TR2025.html` |
| 2021 (2024 TR) | `table4c6_2021_TR2024.html` |

Older vintages get pinned addresses; the **current** vintage does not.
`table4c6_2023_TR2026.html` is a 404. So at the next Trustees Report
this same URL serves 2024 data with no error and no redirect. The pin
is therefore the vendored file, its digest and the vintage stamp —
never the URL. `tools/pin_ssa_life_table.py --check-source` prints the
manual confirmation procedure; it is deliberately not wired into any
test, because the CDN answers automated fetchers with HTTP 403.

### Why `l_x` was not vendored

It is exactly derivable from `q_x`: iterating `l ← l·(1−q_x)` from
100,000 reproduces the published column, reaching 0 survivors at age
119 as printed. `e_x` **was** kept, because it is the external
validation target and is not derivable from `q_x` alone at the
terminal age.

## Validation: reconstructed `e_x` against published `e_x`

Method — no hazard conversion, because the source is already a
probability: `S(x+1) = S(x)·(1 − q_x)`, integrated trapezoidally,
which is the life-table `L_x` under deaths uniformly distributed
within each year of age.

### Variant A — open final interval closed with the published `e_119`

| sex | max abs err | worst age | mean abs err | RMSE |
|---|---|---|---|---|
| Male | 0.0050 | 46 | 0.0026 | 0.0029 |
| Female | 0.0049 | 27 | 0.0022 | 0.0026 |
| **both** | **0.0050** | | **0.0024** | **0.0028** |

### Variant B — `q_x` alone, truncated at 119, borrowing nothing

| sex | max abs err | worst age | mean abs err | RMSE |
|---|---|---|---|---|
| Male | 0.0433 | **119** | 0.0030 | 0.0050 |
| Female | 0.0433 | **119** | 0.0026 | 0.0048 |
| **both** | **0.0433** | | **0.0028** | **0.0049** |

Spot checks, Variant A, in years:

| age | sex | published | reconstructed | abs err |
|---|---|---|---|---|
| 0 | Male | 75.79 | 75.792 | 0.002 |
| 20 | Male | 56.69 | 56.686 | 0.004 |
| 40 | Male | 38.59 | 38.588 | 0.002 |
| 60 | Male | 21.79 | 21.793 | 0.003 |
| 80 | Male | 8.50 | 8.496 | 0.004 |
| 100 | Male | 2.04 | 2.039 | 0.001 |
| 0 | Female | 81.06 | 81.062 | 0.002 |
| 40 | Female | 42.64 | 42.642 | 0.002 |
| 80 | Female | 9.82 | 9.820 | 0.000 |

### Reading the residual

Variant A's 0.005-year ceiling is at the scale of the published
column's own 2-decimal rounding, so parsing, `q_x` semantics, age
indexing and the survival integration are all confirmed against the
publisher's own answer.

**The open-ended final interval cannot be reproduced from `q_x`
alone.** That is Variant B's finding and it is quantified rather than
asserted: truncation costs 0.0433 years, and the error is concentrated
at age 119, decaying to immaterial below age 100. No tail mortality was
invented to close the gap; Variant A borrows exactly one published
value, `e_119`, and says so. The terminal `q_x` is **not** assumed to
be 1: this vintage publishes 0.926604 where the 2022 vintage publishes
1.000000, so an equality assertion there would fail on an equally
correct table.

## Limitations that travel with this dataset

1. **Population is not the US resident population.** It is the Social
   Security *area* population: the 50 states and DC adjusted for net
   census undercount, plus Puerto Rico and the territories, federal
   civilian employees and armed forces abroad and their dependents,
   insured non-citizens abroad, and all other US citizens abroad.
   Identified as `US_SSA_AREA_POPULATION_2023` and never described as
   interchangeable with an NCHS resident-population table.
2. **Sex-specific only through age 108.** Male and female `q_x` are
   identical from 109 upward as published.
3. **Period, not cohort.** Assumes one calendar year's mortality holds
   for the whole modeled lifetime, biasing life-years downward
   relative to a cohort projection.
