# Canonical survival engine, and what is quarantined

> **Disclaimer.** For Research Use Only — Not for Clinical Decision-Making. Research-grade software, not clinically validated. Nothing here is medical advice: take any result to a practicing physician or a certified genetic counselor or clinical geneticist before acting on it. Provided as is and used at your own risk; the author accepts no liability for decisions made from these results (see LICENSE Sections 18–19). See [DISCLAIMER.md](../DISCLAIMER.md) and [LICENSE](../LICENSE) Sections 18–20.

<!-- historical-record -->
> **Historical record**, written 2026-09-11. It describes the program as it was then: paths, line numbers, counts and test results may no longer match the code. For the current program read [`ARCHITECTURE.md`](../ARCHITECTURE.md) and [`docs/reference/PROGRAM_INDEX.md`](../docs/reference/PROGRAM_INDEX.md).

Status as of 2026-09-11. Written after a full audit of both Markov
implementations and a measured test of every degradation path in the
canonical one.

## The canonical foundation

```
data/LifeTable_USA_Mx_2015.csv  +  econ/engine.py::run_markov
```

is the canonical foundation for **baseline mortality**, **age/sex-specific
mortality** and **competing mortality**. Nothing else in this repository may
serve those roles.

| concept | where | notes |
|---|---|---|
| baseline all-cause mortality | `data/LifeTable_USA_Mx_2015.csv` | Real vendored table. 111 rows, ages 0–110, columns `Female`/`Male`/`Total`. Not a Gompertz approximation. |
| rate → probability | `engine.py` `p_die = 1 - exp(-mx)` | Correct conversion for a central death rate under a constant within-year hazard. |
| excess mortality while diseased | `p_die_sick = 1 - exp(-mx × rr)` | The ratio is applied to the **hazard**, which is the right place. |
| competing risk | `new_sick = well × (1 - p_die) × inc` | You must survive the cycle to become sick. Verified: cohort closure holds to 2.22e-16 over 51 cycles. |
| within-cycle correction | `simpson_weights` | Simpson's 1/3, transcribed from `darthtools::gen_wcc`. Registered as `cycle_correction`. |
| discount rate | `econ/params.py::value("discount_rate")` | Read from the registry, not a literal. |

Measured behavior confirming the competing-risk structure is real and not
decorative:

| start age | ΔQALY | ΔLY | reading |
|---|---|---|---|
| 40 | +0.6826 | +0.2226 | |
| 60 | +0.4102 | +0.1861 | |
| 80 | +0.1262 | +0.0727 | preventing an event at 80 is worth a third of preventing it at 40 |

Sex stratification moves the answer as it should: at age 60, Female 16.12
life-years against Male 14.59.

## The one unregistered input, now quarantined

`excess_mortality_rr = 1.5` was a bare function default. It appears in no
registry, carries no citation and no tier, and it is one of only **two**
channels through which this model can produce a survival gain. Measured:

| excess mortality RR | ΔLY | ΔQALY |
|---|---|---|
| 1.0 | +0.0000 | +0.4146 |
| 1.5 | +0.2163 | +0.5552 |
| 3.0 | +0.5997 | +0.8044 |

At RR = 1.0 the ΔLY is exactly zero while the ΔQALY is not — confirming this
parameter is the *sole* survival mechanism, and that the morbidity channel is
genuinely independent of it.

It also reached production silently: `incremental_analysis` called
`run_markov` twice without passing the argument at all, and that function is
reached from `econ/decision.py:380` and `econ/value_of_information.py:1737`.

### The contract that replaced it

Three routes, exactly one of which is evidence-qualified:

```
evidence_qualified_pathway="…"     -> econ/survival_evidence.registered_mortality()
                                      gated on evaluate_dly_readiness + tier
                                      MAY back a ΔLY

excess_mortality_rr= / mortality=  -> synthetic_mortality(), tier "synthetic"
                                      MAY execute, always marked, never qualified

nothing supplied                   -> LEGACY_DEFAULT_MORTALITY, tier
                                      "legacy_default", the 1.5, never qualified
```

The gate routes through `econ/survival_evidence.py`, **not** `econ/params.py`.
`params.value()` returns a bare float and cannot enforce a tier, so a future
assumption-tier registration would have opened the gate.

`MarkovResult.evidence_qualified` is a computed property
(`mortality.evidence_qualified and not warnings`), never a caller-supplied
flag, so a caller cannot forget to set it.

## Degradations: warnings versus notes

`warnings` disqualify a survival claim. `notes` are disclosed modeling
choices and do not. Both were measured.

| condition | class | measured effect |
|---|---|---|
| life-table file missing | **warning** | 17.84 LY against 19.12 — a 6.7% swing, previously invisible |
| life-table rows unparseable | **warning** | per-row corruption used to be silent while total absence was loud |
| gaps in the age sequence | **warning** | |
| unrecognized `sex` string | **warning** | silently collapsed to `Total`; `econ/decision.py` iterates `("Female","Male")` to build a stratified table, so a typo there was invisible |
| `start_age < 18` | **warning** | clamped to 18; G6PD and PKU are pediatric-onset and in scope |
| horizon beyond the table's last age | **warning** | every age past 110 gets the flat 2% default against a real hazard of 0.568 — **inflates** life-years |
| empty horizon | **warning** | differences to a clean, valid-looking 0.0 ΔLY that reads as "no benefit" |
| horizon truncated at 100 | *note* | 0.011 LY from age 50; deliberate |

## Legacy: `econ/markov.py`

**Quarantined, not deleted.** It remains useful as a structural cross-check.

It is genuinely production-reachable — its life-years render into
`report.html` via `report/renderers.py::build_voi_html`, reached from
`econ/value_of_information.py:1444`. Until now the only thing preventing that
number from being read as a genomic survival claim was a renderer **label**
("Incremental (management, NOT genome-attributable)") and a `Severity.INFO`
finding in `report/validate.py`. Honest by convention, enforced by nothing.

Why it cannot be the canonical engine:

* background mortality is a closed-form Gompertz, `a=1e-4`, `b=0.085`,
  anchored at age 20. At age 110 that yields ≈0.20/yr against the vendored
  table's **0.56768** — understating old-age mortality roughly threefold,
  which **inflates** life-years.
* **26 policy-bearing hardcoded numbers, none registered, none tiered, none
  cited.**
* two of them have silently **desynchronised** from the registry:

  | markov.py | value | registry | value |
  |---|---|---|---|
  | `utility_well` | 0.90 | `utility_healthy` | 0.85 |
  | `utility_disease` | 0.68 | `utility_post_event` | 0.70 |

  plus a method desync: trapezoidal half-cycle correction against the
  registry's Simpson's 1/3.
* `excess_mortality_rate = 0.035` is hardcoded in **two** places — `markov.py:97`
  and again as a live named Excel cell in `tools/cea_excel_export.py:72`.

### What the quarantine enforces

1. Every result from `run_markov` and `markov_cost_effectiveness` carries
   `life_years_evidence_qualified: False` — a **literal**, not a computed
   flag, because this engine can never be qualified — plus a
   `life_years_basis` dict naming the canonical engine to use instead.
2. `assert_not_evidence_qualified(result)` raises when the marker is
   **absent**. Absence is the real risk: not that this module forgets the
   marker, but that a future refactor swaps the engine behind a consumer that
   still trusts the old dict shape.
3. `report/validate.py` now raises **`Severity.ERROR`**, not INFO, when a
   life-year figure reaches the payload without the marker.

The markers are **additive**. Nothing was renamed or removed, because
`tools/cea_excel_export.py:414,417` reads the per-arm `total_life_years` keys
and `report/payload.py:1199` copies the arm dicts wholesale.

`budget_impact` is deliberately **not** quarantined: it claims dollars and
PMPM, not survival.

## Still open

* `excess_mortality_rr` has no registered value for any pathway, so no real
  pathway can pass the gate. That is the correct state — see
  `docs/evidence/first-dly-pathway-manifest.md`.
* The pediatric floor at 18 is a warning, not a fix. A pediatric mortality
  structure is a real modeling task.
* `markov.py`'s desynced utilities are documented here but not rebound to the
  registry; rebinding would change the rendered cross-check and needs its own
  review.

<!-- SPDX-FileCopyrightText: 2026 Conall R. Aque -->
<!-- SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0 -->
<!-- Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19). -->
