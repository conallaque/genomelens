# PSA / tornado reachability, and the two-layer parameter freeze

> **Disclaimer.** For Research Use Only — Not for Clinical Decision-Making. Research-grade software, not clinically validated. Nothing here is medical advice: take any result to a practicing physician or a certified genetic counselor or clinical geneticist before acting on it. Provided as is and used at your own risk; the author accepts no liability for decisions made from these results (see LICENSE Sections 18–19). See [DISCLAIMER.md](../../DISCLAIMER.md) and [LICENSE](../../LICENSE) Sections 18–20.

<!-- historical-record -->
> **Historical record**, written 2026-09-11. It describes the program as it was then: paths, line numbers, counts and test results may no longer match the code. For the current program read [`ARCHITECTURE.md`](../../ARCHITECTURE.md) and [`docs/reference/PROGRAM_INDEX.md`](../../docs/reference/PROGRAM_INDEX.md).

`tests/unit/test_psa_reachability.py` · required pattern: **perturb parameter
→ result changes**, not "parameter exists in registry".

## The defect, measured

`econ/health_economics.py` declared:

```python
def calculate_npv(cost, outcome_value, recurring_cost=False,
                  horizon: int = NPV_HORIZON_YEARS,
                  rate: float = DISCOUNT_RATE) -> float:
```

Python evaluates default arguments **once, at function-definition time**, so
`0.03` was baked into `calculate_npv.__defaults__` — measured as
`(False, 3, 0.03)`. The number was therefore frozen twice over:

| attempt | result |
|---|---|
| `ep.overridden({"discount_rate": 0.30})` | `-559.95` — **unchanged** |
| patch `he.DISCOUNT_RATE = 0.30` | `-559.95` — **unchanged** |
| `calculate_npv(..., rate=0.30)` | `-910.72` — **moved 63%** |

So the arithmetic *was* rate-sensitive and the PSA and tornado were blind to
it anyway. `npv_3year` is rendered to the user at
`report/renderers.py:5881`.

Fixing only the module constant would not have been enough — that is the part
worth noting. A lazy accessor at module level still loses to a default
argument bound at `def` time. The sentinel (`rate: float | None = None`, read
inside) is what actually works.

### After the fix, on the booked user-visible rows

| key | baseline | `discount_rate` ×10 |
|---|---|---|
| `npv_3year` | −559.96 | **−910.73** |
| `payback_months` | 183.0 | **288.0** |
| `outcome_value` | 1244.0 | 1244.0 (not rate-dependent) |
| `roi` | 5.7 | 5.7 (undiscounted by design) |

Direction is asserted too, not just movement: discounting harder must lower
present value, and a test that only checked "changed" would pass on a sign
error.

## The scan under-reported by 17, and why

The first pass built a `{value: key}` dictionary and reported **2** frozen
defaults. A value→key dict silently drops collisions, and `0.03` maps to both
`discount_rate` and `penetrance_celiac_given_dq` — so the name-match then
failed against the wrong key and 17 of 19 hits vanished.

Kept as `{value: [keys]}`, the real count is **19**.
`test_the_freeze_scan_is_not_undercounting` asserts a floor of 15 so the
collision bug cannot come back quietly.

## All 19, with the two fixed ones marked

| function | frozen default | registry key |
|---|---|---|
| `econ.engine.discount_weights` | `cycle_length=1.0` | `cycle_correction` |
| `econ.frontier.value_based_price` | `wtp=100000.0` | `wtp_per_qaly` |
| `econ.frontier.cost_effectiveness_frontier` | `wtp=100000.0` | `wtp_per_qaly` |
| `econ.frontier.distributional_cea` | `wtp=100000.0` | `wtp_per_qaly` |
| `econ.markov.rate_to_prob` | `cycle_length=1.0` | `cycle_correction` |
| `econ.markov.run_markov` | `incidence_rate=0.01` | `subgroup_annual_incidence` |
| `econ.markov.run_markov` | `rrr_intervention=0.3` | `actionable_rrr` |
| `econ.markov.run_markov` | `discount_rate=0.03` | `discount_rate` |
| `econ.markov.markov_cost_effectiveness` | `wtp=100000.0` | `wtp_per_qaly` |
| `econ.pathway.net_monetary_benefit` | `wtp=100000.0` | `wtp_per_qaly` |
| `econ.pathway.present_value` | `rate=0.03` | `discount_rate` |
| `econ.reproductive_canonical.scenarios` | `wtp=100000.0` | `wtp_per_qaly` |
| `econ.reproductive_canonical.waterfall` | `wtp=100000.0` | `wtp_per_qaly` |
| `econ.reproductive_value._annuity_pv` | `rate=0.03` | `discount_rate` |
| `econ.reproductive_value.averted_value` | `wtp=100000.0` | `wtp_per_qaly` |
| `econ.reproductive_value.averted_value` | `rate=0.03` | `discount_rate` |
| `econ.reproductive_value.value_carrier_findings` | `wtp=100000.0` | `wtp_per_qaly` |

**Fixed in this tranche:** `calculate_npv` and `calculate_payback_months` —
the two that feed a rendered row. `__defaults__` is now `(False, None, None)`
and both read the registry at call time.

**NOT fixed, and not claimed to be:** the remaining 17. They are recorded
here rather than silently tolerated. Several are legitimately
caller-supplied (`econ/frontier.py`'s `wtp=` is passed explicitly by its
callers), so a blanket signature change would be churn without a measured
defect. The discriminating question for each is the one this document
answers for `calculate_npv`: **does a booked, user-visible figure move when
the registry moves?** That must be measured per function, not assumed.

## Module-level frozen copies — 16, separate from the above

A value match alone is not evidence: `CLINIC_REVENUE_MONTHLY = 500.0`
coincides with `cost_statin_10yr` and means nothing. Requiring a **semantic
name overlap** as well leaves 16:

| registry key | copies |
|---|---|
| `discount_rate` | 7 — `frontier.py:38`, `health_economics.py:55`, `hfe_iron_pathways.py:67`, `markov.py:44`, `pathway.py:33`, `pgx_triggers.py:87`, `value_of_information.py:45` |
| `wtp_per_qaly` | 4 — `frontier.py:39`, `health_economics.py:3132`, `hfe_iron_pathways.py:66`, `pathway.py:32` |
| `horizon_years_personal` | 2 — `health_economics.py:3133`, `pgx_triggers.py:78` |
| `cost_partner_carrier_panel` | 1 — `health_economics.py:762` |
| `cost_genetic_counseling` | 1 — `health_economics.py:763` |
| `marginal_cost_fraction` | 1 — `value_of_information.py:94` |

These matter only where something reads them *instead of* the registry. Each
needs the same per-function reachability measurement. Two prior instances
(`lipid_pathways.STATIN_RRR`, `MACE_COST`) were converted to lazy accessors
in the previous tranche.
