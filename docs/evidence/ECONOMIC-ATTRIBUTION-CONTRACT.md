# The economic attribution contract

> **Disclaimer.** For Research Use Only — Not for Clinical Decision-Making. Research-grade software, not clinically validated. Nothing here is medical advice: take any result to a practicing physician or a certified genetic counselor or clinical geneticist before acting on it. Provided as is and used at your own risk; the author accepts no liability for decisions made from these results (see LICENSE Sections 18–19). See [DISCLAIMER.md](../../DISCLAIMER.md) and [LICENSE](../../LICENSE) Sections 18–20.

<!-- historical-record -->
> **Historical record**, written 2026-09-15. It describes the program as it was then: paths, line numbers, counts and test results may no longer match the code. For the current program read [`ARCHITECTURE.md`](../../ARCHITECTURE.md) and [`docs/reference/PROGRAM_INDEX.md`](../../docs/reference/PROGRAM_INDEX.md).

## The rule

> No economic number may be rendered, aggregated, or credited unless it
> has a typed `EconomicConstruct` carrying identity, perspective,
> valuation status, COI/provenance, applicable population/stratum,
> uncertainty specification, and aggregation compatibility.

Implemented in `econ/economic_attribution.py`. Refusal type is
`UnattributedEconomicNumber(BaseException)` — `except Exception` cannot
convert it into a log line, and `audit_handler_shapes` asserts there
are **0 bare handlers and 0 `except BaseException`** across the
production tree, so the guarantee is checked rather than assumed.

## Why these seven, and not a methodology checklist

Each axis corresponds to a defect found in this engine, in production
code, with a line number. Eight independent forensic scans
(`docs/evidence/opportunities/`) produced them.

| Axis | The defect it makes unrepresentable |
|---|---|
| **identity** | `EconomicIdentity` is reachable through **exactly one production doorway** (`qualified_surface.py:218`, `:272`). EVPI, EVPPI, budget impact, distributional CEA, the dual perspective, real options and employer value all emit **bare dicts**, so `additive_with` cannot refuse a quantity it never sees |
| **perspective** | `EconomicIdentity` has **no perspective field**, while four incompatible `Perspective` enums exist elsewhere — and `engine.py:1085` computes societal as `healthcare + extra`, so the societal figure **contains** the healthcare one |
| **valuation status** | The PRS path emits records with no `econ_status`, no `not_valued_reason` and no `declared_coi_key`, so the registry loop falls through to substring matching and anchors a **refused** pathway to a cost-of-illness figure |
| **COI / provenance** | `MonetaryKind` distinguishes submitted charge from program payment — *"these differ by about 12x"* — and the headline sums a societal threshold, a health-system offset and a self-pay retail price **while declaring a healthcare-sector reference case** |
| **population / stratum** | `HLA_ECONOMICS` charges every genome a flat **$45,000** for HLA-B\*58:01 while the US analysis reports the test cost-effective in two ancestry groups and not the other two. The engine already refuses exactly this for polygenic risk (`voi.py:912-919`) |
| **uncertainty** | `GENE_ANCHORS` has **no interval field at all**, so penetrance and RRR never reach the tornado; and `voi.py:2127` sets `lo = hi = mean` when the PSA does not run, which `renderers.py:3319` prints as **`$0 – $0`** beside a non-zero mean |
| **aggregation compatibility** | **Derived, never stored.** A stored flag is one more thing that can disagree with the construct it describes |

## Fail closed on every axis

Each axis has an `UNSTATED` member and each `UNSTATED` refuses.
Non-declaration is a wiring defect, and a wiring defect that renders a
number is worse than one that stops the run — because only the second
is visible.

## Three construction-time rules that make a defect unrepresentable

1. **`source_stratified=True` + `applies_without_stratum=True` →
   refuse.** The HLA-B\*58:01 defect cannot be expressed. The converse
   is permitted: an unstratified source may apply to everyone.
2. **`POINT_WITH_DECLARED_ABSENCE` requires an `absence_reason`.**
   Otherwise an omission is indistinguishable from a considered
   refusal — the "absent is not zero" rule applied to intervals.
3. **`REFUSED` may not carry a number; `VALUED` may not carry `None`.**
   Absent is not a valuation, and a refusal with a figure attached is
   not a refusal.

## Aggregation: three necessary conditions

`additive_with` requires construct **and** perspective **and** unit.
Construct because unlike quantities are not the same kind of thing;
perspective because the societal figure contains the healthcare-sector
one; unit because a dollar and a QALY do not sum. `assert_aggregatable`
additionally refuses a subtotal mixing `MonetaryKind`.

`CONDITIONAL_ON_SCENARIO` renders but never enters a headline.

## Verification

31 permanent tests in `tests/unit/test_economic_attribution.py`, named
for the defect rather than the field, so a reader who deletes one can
see what they are re-admitting. **10 mutations, 10 caught, each by its
own named test:**

| Mutation | Caught by |
|---|---|
| stratum gate removed (re-admits HLA-B\*58:01) | `test_a_stratified_source_may_not_be_charged_to_everyone` |
| refusal derives from `Exception` | `test_a_refusal_cannot_be_downgraded_to_a_log_line` |
| nested perspectives allowed | `test_the_societal_figure_may_not_be_summed_with_the_one_it_contains` |
| perspective dropped from additivity | `test_out_of_pocket_is_not_additive_with_the_healthcare_sector` |
| zero-width interval permitted | `test_a_zero_width_interval_is_refused_at_the_renderer` |
| refused pathway may carry a number | `test_a_refused_pathway_carries_no_number` |
| price year no longer required | `test_a_monetary_figure_must_declare_its_price_year` |
| declared-absence needs no reason | `test_declaring_no_interval_exists_requires_saying_why` |
| mixed monetary kinds in a subtotal | `test_a_subtotal_may_not_mix_monetary_kinds` |
| `UNSTATED` perspective permitted | `test_a_figure_must_declare_whose_money_it_is` |

## The producer migration

`econ/producer_attribution.py`. Nine bare-dict producers routed through
the contract, with 16 tests and **7 mutations, 7 caught**.

| | |
|---|---|
| Producers declared | **9** |
| Attributable today | **4** (2 headline-eligible, 2 scenario-only) |
| Blocked | **5** |
| **Distinct root causes for all 5** | **1** |
| Carrying an interval | 3 |
| Declaring no interval exists, with a reason | 6 |

**Nothing is deleted that cannot be attributed.** A blocked producer
yields an `AttributionFailure` naming the axis and the reason, keeps its
number, and is marked not headline-eligible — excluded and counted,
never silently dropped. A migration that quietly removed the figures it
could not certify would look like progress and would be a loss of
information.

### The result is informative rather than clean, and that is the point

All five blocked producers — `decision.evpi`, `decision.evppi`,
`decision.population_evpi`, `value_of_information.real_option`,
`value_of_information.employer_value` — fail on **one** shared defect:
they are computed from the per-person NMB at
`econ/value_of_information.py:1287`, which sums a societal WTP threshold
(`:44`), a health-system cost offset (`:1281`) and a self-pay retail
intervention price (`params.py:757,790`). Three payers in one numerator.

> Before the migration that was a sentence in an audit document. It is
> now a count the engine computes about itself, and fixing one line
> unblocks five producers.

### The double-count that is now structurally refused

`engine.py:1085` computes the societal figure as
`healthcare_cost_averted + societal_extra`. The two are nested, **both
are individually correct**, and nothing could refuse their sum because
neither carried a perspective. Each now renders alone;
`assert_aggregatable` on the pair raises `NESTED_PERSPECTIVES`.

### Two constructs added, with the argument for each

`VALUE_OF_INFORMATION_EX_ANTE` — cannot be folded into the ex-post
member, which answers *"what was the testing decision worth given what
was found"* rather than *"what is it worth before we look"*. EVPI is
bounded by the loss from decision error, not by the health gain; for
anyone whose management would not change it is zero while the ex-post
figure is not, so adding them books the same averted event twice for
every non-flipping decision.

`BUDGET_IMPACT_NET_CASH` — not `NET_CASH_FLOW_NO_HEALTH_TERM`, which is
per-person lifetime net cash with a benefit inside it. Budget impact is
population-level, undiscounted and short-horizon, and answers
affordability rather than efficiency.

### Two producers attributed as scenario-only, not as results

`markov.budget_impact` — a plan-sized figure in a single-person report.
Every input is a bare default literal outside the `_p()` registry, so
`assumption_burden()` cannot see any of them. Declared
`CONDITIONAL_ON_SCENARIO`: renders, never totals.

`decision.distributional_cea` — runs on a synthetic five-group cohort
whose constants are labeled *Illustrative* with no citation. Declared
`source_stratified=True`, so it cannot be charged to an unstratified
person.

### The staleness check had to be made able to fire

The mutation that disables the registry comparison initially broke **no
test**, because a test asserting `stale == []` passes either way. Two
tests now plant a spec naming a function and a module that do not exist
and require the audit to surface them.

## The curated-table migration

`GENE_ANCHORS` (10 genes) and `HLA_ECONOMICS` (3 alleles) — **13 live
entries, 13 with declared facts, 0 orphans.** The anchor facts are
**derived from the live table** rather than hand-listed, so a gene added
later cannot acquire an attribution nobody wrote; what cannot be
derived (penetrance ascertainment) is looked up and falls to `unstated`,
which refuses.

### The uniform finding: no curated monetary figure is dated

**All 13 entries fail `PRICE_YEAR_NOT_DECLARED`.** A publication year is
not a price year — a 2015 paper may report 2012 dollars, and inferring
one from the other would be invention. This is recorded as a test so it
cannot quietly change.

Because the first gap shadows the rest, `probe_curated_gaps` probes each
axis independently and the audit reports **every** gap on every entry,
not just the one that raised.

### The stratum finding, measured rather than asserted

All three HLA alleles are declared `source_stratified=True,
applies_without_stratum=False` — carrier frequency spans an order of
magnitude by ancestry, and the published US ICER for allopurinol
(PMID 27916277) is below threshold for two groups and above it for the
other two.

**But a declared scope is only a gate if production can honor it.**
`scope_enforceability` checks that against the source and reports:

| Table | Consumer | Parameters | Enforceable? |
|---|---|---|---|
| `HLA_ECONOMICS` | `econ/health_economics.py::_hla_findings` | `['hla_result']` | **NO** |
| `GENE_ANCHORS` | `econ/gene_anchors.py::anchor_for` | `['gene']` | yes (no stratum declared) |

`_hla_findings` takes `hla_result` and nothing else;
`analyze_health_economics` receives fourteen producer results and none
is an ancestry result; the whole of `econ/health_economics.py` mentions
ancestry **once**. So the ancestry signal never reaches the economics
module, and the flat $45,000 cannot be gated without threading it
there.

> Declaring the scope without this check would have been worse than not
> declaring it: it would read as a guarantee.

### Penetrance ascertainment, declared per gene

Family-ascertained penetrance is inflated relative to
population-ascertained and the direction is known, so each anchor
declares which it is: PALB2 `family_clinic_ascertained` (Antoniou 2014);
MLH1/MSH2/MSH6 `surveilled_prospective_cohort` (PLSD 2020 — prospective,
but the cohort is under surveillance, so observed incidence is already
net of it); LDLR/APOB/PCSK9 `unsourced`.

## Wired into the pipeline

`pipeline.py` emits `economic_attribution` into
`economics-payload.json` on every run — producer counts, curated-table
gaps, and scope enforceability. An unattributed figure is now visible in
the artifact, not only in a test.

The audit block is wrapped in a handler that records
`{"available": False, "reason": ...}` rather than being absent, because
absence reads as "nothing to report". That is deliberate and it is the
opposite of the treatment `EmissionDenied` gets: swallowing an emission
refusal would **permit an unsafe write**, whereas a failed reporting
audit that records its own failure is visible and harmless.

## Verification, both tranches

28 tests, **14 mutations, 14 caught**. Two of them initially survived —
the producer-registry staleness check and the curated orphan check —
because a test asserting `stale == []` passes whether or not the
comparison runs. Both now have a test that plants a stale entry and an
orphan row and requires the audit to surface them.

## What this does NOT yet claim

**The contract reports; it does not yet refuse a run.** Every producer
and every curated entry is attributed or carries named gaps, and the
state is emitted on every run — but a run that renders an unattributed
number still completes. Turning the report into a gate is one line and
is deliberately not taken yet: **13 of 13 curated entries and 5 of 9
producers currently fail**, so enabling it today would stop every run.

The gate becomes available when those gaps close, and they close in a
known order: one line at `value_of_information.py:1287` unblocks five
producers; a price year on each curated source unblocks thirteen
entries; threading ancestry into `analyze_health_economics` makes the
HLA scope enforceable. Until then the honest state is a count, not a
refusal — and the count is in the artifact where a reader can see it.
