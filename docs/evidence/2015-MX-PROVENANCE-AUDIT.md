# `LifeTable_USA_Mx_2015.csv`: provenance audit

> **Disclaimer.** For Research Use Only — Not for Clinical Decision-Making. Research-grade software, not clinically validated. Nothing here is medical advice: take any result to a practicing physician or a certified genetic counselor or clinical geneticist before acting on it. Provided as is and used at your own risk; the author accepts no liability for decisions made from these results (see LICENSE Sections 18–19). See [DISCLAIMER.md](../../DISCLAIMER.md) and [LICENSE](../../LICENSE) Sections 18–20.

<!-- historical-record -->
> **Historical record**, written 2026-09-15. It describes the program as it was then: paths, line numbers, counts and test results may no longer match the code. For the current program read [`ARCHITECTURE.md`](../../ARCHITECTURE.md) and [`docs/reference/PROGRAM_INDEX.md`](../../docs/reference/PROGRAM_INDEX.md).

## Verdict

```
VERIFIED_SECONDARY_SOURCE
MORTALITY_MEASURE_SEMANTICS: VERIFIED_VIA_METHOD_REFERENCE
```

**A correction is recorded here deliberately.** An earlier pass in this
phase concluded the file had "no source URL, retrieval date, license or
extraction script recorded when it was committed," and classified its
origin `UNVERIFIED`. That was wrong. `data/PROVENANCE.md` recorded all
of it at commit time, and the structural inference that this is a Human
Mortality Database extract — made from the column layout before the
record was found — turned out to be correct and unnecessary.

## What the record says

| field | value |
|---|---|
| first committed | `ea81d16`, 2026-08-22 |
| retrieved | 2026-08-19 |
| immediate source | `https://raw.githubusercontent.com/DARTH-git/cohort-modeling-tutorial-timedep/main/data/LifeTable_USA_Mx_2015.csv` |
| primary source, as claimed by that repository | Human Mortality Database |
| modified | no — vendored byte-for-byte |
| method reference | Alarid-Escudero F, Krijkamp EM, Enns EA, et al. *A Tutorial on Time-Dependent Cohort State-Transition Models in R Using a Cost-Effectiveness Analysis Example.* Med Decis Making 2023;43(1):21-41. PMID 35924564 |
| population | `US_RESIDENT_POPULATION_HMD_2015` |
| sha256 | `b6599a1521081ae7630ef79d81f93c01d8884153fdbba045566f8c9dd6802390` |

Structure, measured: 111 rows, ages 0–110 contiguous, columns
`Year, Age, Female, Male, Total`, all values within [0,1], data year
2015 throughout.

## Why secondary rather than primary

1. The immediate source is a **GitHub tutorial repository**, not the
   Human Mortality Database. The HMD-to-CSV derivation is the tutorial
   authors' work and has not been independently reproduced here.
2. The HMD sits behind a registration wall. Its redistribution terms
   were **not retrieved**, so the license position for an HMD-derived
   table redistributed through a third party is `UNRESOLVED` for
   commercial use. This is the same class of open question already
   recorded against `y_phylogeny.tsv`.

## `Mx` semantics

Not taken from the variable name. `Mx` is the central death rate, and
the peer-reviewed tutorial the file ships with applies it as a **rate**
via `1 − exp(−m_x)`. `econ/engine.py:918` does exactly that:

```python
mx = lt.get(age, 0.02)
p_die = 1.0 - math.exp(-mx)                # rate → probability
p_die_sick = 1.0 - math.exp(-mx * excess_mortality_rr)
```

So the conversion is not merely defensible in principle — it matches
the published method the data was distributed with, and the excess
ratio is applied to the **hazard**, which is the correct place. There
is **no** unit error here: the engine does not use `Mx` directly as a
probability.

The `lt.get(age, 0.02)` fallback on that same line is a separate defect
and is addressed in `MORTALITY-SOURCE-RECONCILIATION.md`.

## The structural disqualification

**This file carries no life-expectancy column.** A reconstruction from
it therefore has nothing published to be checked against, so it can
never satisfy the external-validation condition of the promotion rule.
That is a property of the artifact, not of its vintage — obtaining the
HMD's 2023 `Mx` would not fix it.

## Role

```
CURRENT_PRODUCTION_PENDING_AUDIT
```

Distinct from `PRODUCTION` so that the incomplete promotion case stays
visible rather than implied by the fact that it is the one being
loaded.
