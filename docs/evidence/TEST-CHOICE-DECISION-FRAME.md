# The test-choice decision, stated as a decision problem

> **Disclaimer.** For Research Use Only — Not for Clinical Decision-Making. Research-grade software, not clinically validated. Nothing here is medical advice: take any result to a practicing physician or a certified genetic counselor or clinical geneticist before acting on it. Provided as is and used at your own risk; the author accepts no liability for decisions made from these results (see LICENSE Sections 18–19). See [DISCLAIMER.md](../../DISCLAIMER.md) and [LICENSE](../../LICENSE) Sections 18–20.

<!-- historical-record -->
> **Historical record**, written 2026-09-15. It describes the program as it was then: paths, line numbers, counts and test results may no longer match the code. For the current program read [`ARCHITECTURE.md`](../../ARCHITECTURE.md) and [`docs/reference/PROGRAM_INDEX.md`](../../docs/reference/PROGRAM_INDEX.md).

Every field below is filled from the current source. Where a field
cannot be filled, it says so and says why — an empty field is a finding,
not an omission.

---

## Decision context

**Three different decisions are conflated under one figure.** They have
different comparators and different decision-makers, and the code runs
all three through `analyze_value_of_information`
(`econ/value_of_information.py:1311`).

| # | Decision | Comparator | Who decides | Where in the code |
|---|---|---|---|---|
| 1 | **Pre-test choice** — which assay to buy | no testing | a prospective buyer | `voi.py:1795-1813` (`decision.frontier`) |
| 2 | **Marginal choice after WGS** — was sequencing worth it | the chip arm | someone who already sequenced | `voi.py:1497` `marginal_chip_to_wgs`, `:1822-1834` `wgs_decision` |
| 3 | **Replacement cost** — what would this information cost otherwise | market price of equivalent tests | nobody; it is a valuation, not a choice | `pipeline.py` `substitution_econ` |

Decision 1 is **prospective** and must not use this genome's findings as
its evidence. Decision 2 is **retrospective and conditional on the file
in hand**. The module's own note at `voi.py:1817-1821` states this
distinction correctly — and then `voi.py:1481` computes one
`voi_expost_point` that both surfaces read.

Decision 3 is a different construct entirely
(`econ/double_counting.py:260-262`,
`VALUE_OF_INFORMATION_EX_POST` — *"A different decision problem"*).
`voi.py` never imports `double_counting`, so nothing structurally
prevents it being added to the others.

---

## Alternatives

| Alternative | Represented? | Evidence |
|---|---|---|
| **No additional testing** | YES | `voi.py:1799` — `{"name": "No testing", "cost": 0.0, "qaly": 0.0}` |
| **Genotyping chip** | YES | `voi.py:1800` — `_arm("Genotyping chip", _chip_only, TEST_COST["chip"])` |
| **WGS** | CONDITIONALLY | `voi.py:1803-1806` — the arm is appended **only `if _wgs_extra`**, i.e. only if this file already contains sequencing-only findings |
| **WES** | **NO — it does not exist anywhere in the tree** | `TEST_COST` (`voi.py:47`) has two keys. A repo-wide grep for `\bwes\b|exome` in `econ/ report/ pipeline.py` returns three hits, all prose in docstrings (`params.py:420`, `acmg_secondary_findings.py:50`, `renderers.py:2276`). No arm, no cost, no yield model. |

Two consequences:

1. **WES is not "omitted as dominated" — it was never a candidate.** A
   frontier that never had an option on it cannot have ruled it out.
   Reporting an efficient option from a three-arm frontier while a
   fourth clinically standard alternative was never constructed
   overstates what the analysis compared.
2. **`test_cost = TEST_COST.get(input_type, TEST_COST["wgs"])`
   (`voi.py:1422`) fails open.** An `input_type` of `"wes"` silently
   takes the **WGS price**. It does not raise, and it does not refuse.

---

## Costs considered

**Assay acquisition only.** `TEST_COST = {"chip": 100.0, "wgs": 300.0}`
(`voi.py:47`), commented *"consumer chip vs WGS promo"* — a
**promotional price**, not a list price, and not dated in the constant.

Costs the frame does **not** carry into the arms:

| Cost | Exists in the tree? | Reaches the test-choice arms? |
|---|---|---|
| Genetic counseling | YES — `cost_genetic_counseling = $400`, tier `derived` (`params.py:251`) | **No** |
| Confirmatory workup | YES — folded into the per-finding intervention cost (`params.py:771, 802`) | Only per finding, never per arm |
| Incidental / secondary-finding follow-up | Partially — `voi.py:378` notes ascertainment overstates risk for an incidental finding | **No costed arm effect** |
| False-positive follow-up | **No** — no false-positive rate and no cost anywhere | No |
| Cascade testing in relatives | YES — `voi.py:1872-1877` (Hampel 2016), keyed to 3 COI keys | As a separate figure, not in the frontier |
| Re-analysis / VUS reclassification over time | **No** | No |

So the arms compare a $100 assay against a $300 assay while the
per-finding intervention costs that dominate both are attributed
elsewhere. A sequencing arm's larger incidental burden — the main real
cost difference between WES/WGS and a chip — is **structurally absent**.

---

## Expected incremental information

**This is the field the analysis cannot currently fill, and the reason
is verifiable.**

`wgs_only` is a **hardcoded literal on each catalog entry**, at six
sites: `voi.py:278` (pgx, False), `:352` (curated/ACMG, False), `:410`
(phase-2 clinical variants, True), `:508` (unanchored predicted, True),
`:544` (anchored predicted, True), `:585` (the summary row, True).

`input_type` is read in exactly three places — `voi.py:1422`
(`test_cost`), `:1490` (echoed into the result), `:2990` (a methods
string). **It never touches `wgs_only`.**

Therefore, for one fixed set of findings:

> A chip run and a WGS run produce a **byte-identical `wgs_only`
> partition**. The only difference in `voi_expost_point` is `$100` vs
> `$300`.

The partition expresses **which code branch built the finding**, not
what the assay could detect. `pipeline.py:1754` does derive
`_input_type` from the file — and that signal reaches only `test_cost`.

One consequence is already visible in the code's own output:
`wgs_not_estimable` (`voi.py:1809-1813`) fires on genuine WGS input
whenever the findings happened to come from the pgx/ACMG branches, and
the message — *"only asserted… left out rather than invented"* — is
correct behavior reached for the wrong reason.

**What a defensible version needs, and does not have:** a per-assay
detection capability (which variant classes each platform can call),
joined to each finding's variant class. `core/assay.py:30-37` collapses
every input to three values, and `core/assay.py:75-82` folds `wes`,
`exome`, `gvcf` and `genome` all into `WGS` — so the distinction WES-vs-
WGS is erased before economics ever sees it.

---

## Expected health/economic consequence

`voi.py:1481-1483`:

```python
total_expost = sum(r["nmb"] for r in nmb_rows) - test_cost
wgs_only_value = sum(r["nmb"] for r in nmb_rows if r["wgs_only"])
chip_value = sum(r["nmb"] for r in nmb_rows if not r["wgs_only"]) - TEST_COST["chip"]
```

**A flat sum over one row per finding, keyed on a display label**, with
no decision key between `:1426` and `:1483`. Each finding independently
claims `p × rrr` of the **same** `COI[coi_key]["cost"]`.

Ten genes collide on three anchors (`gene_anchors.py:70-164`):
BRCA1/BRCA2/PALB2 → `BreastOvarian`; MLH1/MSH2/MSH6/PMS2 →
`Colorectal`; LDLR/APOB/PCSK9 → `CAD`.

Worked, from constants in the tree (`coi_colorectal = $120,000`,
`params.py:396`; `MARGINAL_COST_FRACTION = 0.60`; `WTP = $100,000`;
horizon 25 → `disc = 0.7069738`):

```
MLH1  p=0.50 rrr=0.50   averted $12,726   dQALY 0.0884   nmb $21,063
MSH2  p=0.45 rrr=0.50   averted $11,453   dQALY 0.0795   nmb $18,906
FLAT SUM                          nmb $39,969
                       averted cost $24,179   dQALY 0.1679
fraction of ONE colorectal case claimed averted = 0.475
```

**$24,179 of averted colorectal-cancer cost is booked against a
$120,000 cost-of-illness figure for one colon.** Lynch syndrome is one
syndrome and one colon; MLH1 and MSH2 are summed as two people.

The same function pools correctly 300 lines later — `voi.py:1795-1796`
calls `_ee.pool_findings` / `_ee.evaluate_pools`, which group by
`coi_key` and apply complement-of-products capped at
`max_combined_rrr = 0.60` (`params.py:850-858`) — and
`engine.py:350-352` publishes `double_count_avoided`. **The module
computes the magnitude of the double-count that its own headline
declines to apply**, and both numbers reach the same payload.

**No interval travels with the total.** `voi_expost_point` is a point
from point inputs; an interval exists only under numpy
(`voi.py:1506-1508`). Without it, `voi.py:2126-2128` sets
`lo = hi = mean` — a zero-width interval asserting certainty — then
divides by `sd = max(1e-9, (hi-lo)/3.92)` to publish a
reward-to-variability ratio, and `report/renderers.py:3319` renders
**`$0 – $0`** beside a non-zero mean. And the interval that does exist
draws `p_event` and `rrr` per finding (`voi.py:1277-1279`), so the PSA
gives the two Lynch genes two independent colons as well.

---

## Efficient option

**The frontier machinery is correct. Its inputs are not.**

`econ/decision.py:259 efficiency_frontier` applies strict dominance
(`:279-285`) **and extended dominance** (`:288-303`), iteratively,
which is the step usually skipped. That implementation is defensible as
written.

But the efficient option it reports is not currently interpretable as a
test-choice recommendation, for four reasons already established above:

1. The WGS arm's incremental QALY comes from findings whose `wgs_only`
   flag is a catalog literal, so **the arms differ by assay price and
   by a fixed partition, not by detection capability**.
2. The **WGS arm is absent entirely** whenever `_wgs_extra == 0`
   (`voi.py:1803`), so on chip input the frontier has two arms and the
   answer is structurally "chip".
3. **WES was never a candidate**, so "efficient" means efficient among
   three options, one of which is doing nothing.
4. Each arm's QALY total is the flat sum above, so the more findings an
   arm carries, the more its double-counting accumulates — which
   **biases the frontier toward the broader assay** by construction.

The whole block sits in `try: … except Exception as _de:` setting
`{"available": False}` (`voi.py:1815-1817`), so a failure yields an
absent frontier rather than a wrong one. That part is correct.

**Honest statement of the efficient option today:** the analysis can
say which of {no testing, chip, WGS-if-present} has the lowest ICER
under its own assumptions. It cannot say whether to buy sequencing,
because the incremental information term is a constant.

---

## Population percentile

**Benchmark population:** none exists. There is no cohort. The reference
is a **synthetic null constructed analytically from hardcoded allele
frequencies**, assuming Hardy-Weinberg and linkage equilibrium.
`wellness/genetic_age.py:7` describes it in its own docstring as an
*"assumed European reference distribution"*. `voi.py:922-927` says the
same of the Expanded Polygenic Score: *"computed against a synthetic
null assembled from allele frequencies rather than an empirical
reference population, so it does not correspond to the strata any
published ICER was estimated at"* — and adds that panels whose scoring
file carries no allele frequencies **fall back on a default, which then
builds the entire null**.

**Metric being percentile-ranked:** a weighted allele-dose sum over the
panel's own 2–5 variants — i.e. **the score**, not the trait. Being at
the 95th percentile of a 2-variant telomere score is not being at the
95th percentile of telomere length.

**N:** **0 individuals.** No person other than the subject is scored at
any point. `n_used` (`genetic_age.py:95`) counts **variants**, not
people: 2 for the telomere panel, 3 for skin aging. Any report field
implying a sample size is reporting a variant count.

**Calculation method:** `wellness/genetic_age.py:87-95` —

```python
exp_mean += beta * 2.0 * af
exp_var  += (beta ** 2) * 2.0 * af * (1.0 - af)
z = (raw - exp_mean) / sqrt(exp_var)
pct = _norm_cdf(z) * 100
```

A z-score against a normal approximation to the sum of independent
binomials, converted by the normal CDF.

**Validity status: NOT A POPULATION PERCENTILE.** Stated precisely,
because two candidate criticisms differ and only one holds:

*The arithmetic is acceptable.* Enumerating the exact discrete
distribution under the module's own HWE model and comparing to
`Φ(z)×100`, the largest error is **5.2 percentage points** (telomere
panel, genotype (2,0)) and **3.7 pp** (skin-aging panel). The normal
approximation is not the defect, and saying so would be wrong.

*The reference is.* Four failures, in order of severity:

1. **No population was sampled.** A percentile against a model is a
   statement about the model. It cannot be validated against anything.
2. **The frequencies are European and applied regardless of the
   subject's ancestry.** The module computes an ancestry estimate
   elsewhere in the same pipeline (`ancestry/`) and this ranking does
   not consult it.
3. **Linkage equilibrium is assumed** — `exp_var` sums per-variant
   variances with no covariance term. Panel variants within one locus
   (TERT, OBFC1) are treated as independent.
4. **The reported figure is continuous over a distribution with 9
   possible values** (telomere) or 21 (skin aging). A percentile printed
   to one decimal implies a resolution the underlying discreteness
   cannot support.

**What is already handled correctly, and should not be undone:** the
longevity percentile **is no longer monetized**.
`econ/health_economics.py:1516-1539` records that a flat
`$10,000`-per-percentile rate previously made it the single largest line
— `voi.py:952-959` adds that on one measured genome it produced **54% of
the entire modeled benefit** — and it now emits
`evidence="Longevity percentile: … (not monetized)"` with no dollar
figure. That is the correct treatment of a quantity with no cost-of-
illness anchor, and it is the model for what the remaining percentiles
need.

---

## The narrowest change that makes this frame fillable

1. `wgs_only` must be **derived from a declared per-assay detection
   capability joined to each finding's variant class**, not written as a
   literal in the producing branch. Until then, decision 1 has no
   evidence and should refuse rather than report.
2. `total_expost` must be computed through `pool_findings` /
   `evaluate_pools` — the path the same function already uses at
   `voi.py:1795-1796` — so findings sharing a `coi_key` share one
   denominator.
3. A missing interval must serialize as `None`, never as `mean`
   (`voi.py:2127-2128`) and never as `0` (`renderers.py:3319`).
4. Add WES as an alternative, or state in the output that the frontier
   compared three options and WES was not among them. Silence reads as
   exclusion.
5. Every percentile that reaches a report must carry its reference: the
   population (or the word **synthetic**), the N, and the ancestry the
   frequencies describe. A percentile without a named reference
   population should not render.
