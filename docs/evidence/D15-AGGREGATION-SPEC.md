# D15 — Economic Aggregation Semantic Contract

> **Disclaimer.** For Research Use Only — Not for Clinical Decision-Making. Research-grade software, not clinically validated. Nothing here is medical advice: take any result to a practicing physician or a certified genetic counselor or clinical geneticist before acting on it. Provided as is and used at your own risk; the author accepts no liability for decisions made from these results (see LICENSE Sections 18–19). See [DISCLAIMER.md](../../DISCLAIMER.md) and [LICENSE](../../LICENSE) Sections 18–20.

<!-- historical-record -->
> **Evidence record**, written 2026-09-15. The code cites it as the source of a value or a rule, so its findings stand; its paths, line numbers, counts and test results describe the program as it was then. For the current program read [`ARCHITECTURE.md`](../../ARCHITECTURE.md) and [`docs/reference/PROGRAM_INDEX.md`](../../docs/reference/PROGRAM_INDEX.md).

**Status:** §§2-5 FROZEN. No code change in the D15 series may land
before this document exists, and any code change that contradicts the
frozen sections is a defect in the code, not in the document.

§1 is a DIAGNOSIS and §6 is EVIDENCE; both are revisable by findings.
§1 was in fact revised — the trace showed its framing was correct but
incomplete, and §6.1 records how. A diagnosis that cannot be corrected
by evidence is not a diagnosis.

**Scope:** what may be added to what, under what identity, exactly once.
Nothing in this document licenses a new economic estimate, relaxes an
evidence gate, or changes numeric coverage.

---

## 0. The question this contract answers

> Can the portfolio guarantee that each valid economic consequence is
> credited exactly once?

Everything below exists to make that question decidable by a hostile
reviewer reading code, not by trusting a docstring.

---

## 1. The actual defect: two operations wearing one name

D15 was filed as "two economic aggregation / deduplication authorities
still exist." That framing is close but wrong in a way that matters,
because it invites the wrong fix — choosing one of two dedup algorithms.

There are not two dedup algorithms. There are **two different
operations**, one of which was misnamed as the other:

| | Operation | What it does | Discipline | Where it lives |
|---|---|---|---|---|
| **A** | **Quantity composition** | Combines several genomic findings that act on the same condition into ONE risk reduction, then charges ONE cost of illness | Epidemiology | `econ/engine.py`, pooling on `coi_key` |
| **B** | **Credit attribution** | Decides which validated economic results may enter a total, and refuses a second claim on the same consequence | Accounting | `econ/double_counting.py` ledger, clustering on `(intervention, outcome)` |

Operation A is not deduplication. Composing two relative risk reductions
on the risk scale is a modeling choice about how effects combine in one
body. Its output — `naive_cost_averted` minus `pooled_cost_averted` — is
a **modeling diagnostic**: how much additive summation would have
overstated the risk arithmetic. It is not a ledger, it has no concept of
a competing value claim, and it cannot detect an intervention that spans
two conditions.

Operation B is not composition. It never combines two claims; it decides
which single claim is credited and records the rest as reportable-but-not-
valued.

**The illusion of two authorities was created by naming Operation A
`"double_counting"`.** Correcting that name is the single highest-value
change in this defect.

> **CORRECTED BY THE TRACE — read §6.1 before acting on this section.**
> The framing above is right about A and B, and wrong that they are the
> whole defect. There are **six** dedup mechanisms, the production
> headline is in neither A nor B, and the canonical authority has no
> production callers. The rename still matters; it is no longer the
> highest-value change.

### 1.1 Consequences of the conflation

- The engine's key `double_counting` reaches the report payload and the
  renderer. A reader sees "double counting removed: $X" and reasonably
  infers a deduplication authority ran. What ran was risk-scale
  composition within a condition.
- The two operations use **different identity keys**: `coi_key`
  (condition only, one dimension) versus `(intervention, outcome)` (two
  dimensions). The first cannot express "one intervention, two
  conditions"; the second cannot express "two interventions, one
  condition, composing on the risk scale."
- The two operations use **different collision arithmetic**: risk-scale
  composition versus evidence-rank winner-take-all.
- The two operations **disagree about the unresolved case**. Operation A
  lets value flow. Operation B returns `None` and excludes the cluster,
  counting it separately.

### 1.2 The resolution

Separate them and name them honestly.

1. **Operation A stays in the engine, renamed, and demoted.** It is the
   *quantity contract* of the legacy cohort engine. It keeps producing
   its diagnostic. It carries `AggregationRole.LEGACY_COMPATIBILITY` so
   that it structurally cannot become a portfolio headline.
2. **Operation B becomes the single credit-attribution authority**, and
   is the only code path that may produce a portfolio total.
3. **There is exactly one path into the report payload**, and the
   renderer renders it. The renderer performs no arithmetic on an
   economic quantity.

---

## 2. Definitions

These are the contract. Where prose elsewhere in the repo conflicts,
this section governs.

### 2.1 Economic consequence

A change in resource use or health, attributable to a management change,
occurring in one person, that can happen a bounded number of times. One
averted myocardial infarction in one person is one economic consequence
however many genomic findings point at it.

### 2.2 Canonical economic identity

Six fields. All six are required for a record to be aggregation-eligible. (The sixth, `perspective`, was added by A17 on
2026-11-23; it has no default, so a site that builds an identity must say whose money the record is, `UNSTATED` included.)

| Field | Meaning | Must be |
|---|---|---|
| `economic_pathway_id` | Which of the 36 portfolio pathways produced this | A stable pathway id, e.g. `pgx:dpyd_fluoropyrimidine` |
| `intervention_id` | The management change being valued | A stable id, never a display label |
| `clinical_outcome_id` | The consequence being credited | A stable id, never a display label |
| `economic_construct` | What kind of quantity this is (§2.5) | An `EconomicConstruct` member |
| `aggregation_role` | What this record is permitted to do (§2.6) | An `AggregationRole` member |
| `perspective` | Whose money this is: the health-care sector, society, the person's own costs, a program's payment, an employer, or not stated | A `Perspective` member (`UNSTATED` is one) |

**Perspective is part of the cluster key.** Two records identical in everything but perspective are different quantities, so they are not
duplicate credit; and they may not share a construct subtotal either: `aggregate_credits` raises `MixedPerspectiveSubtotal` when the
records of one subtotal state two different perspectives (a record that states none is disclosed, never counted as a second one).
`aggregate_by_perspective` returns one subtotal for each.

**A gene symbol is not an identity.** Three familial-hypercholesterolemia
genes carry one `intervention_id` (lipid lowering) and one
`clinical_outcome_id` (atherosclerotic event). Two cytochrome genes
affecting one tricyclic-antidepressant dose carry one `intervention_id`.

**A display name is not an identity.** Any grouping key built by string
formatting, `.title()`, `.replace()`, or a human-readable condition label
is a defect under this contract.

### 2.3 Duplicate economic credit

Two aggregation-eligible records share `(intervention_id,
clinical_outcome_id)` and both contribute to the same subtotal.

Stated as the test a reviewer applies: *would acting on the second record
change anything the person would not already be doing because of the
first?* If no, the second record's incremental economic value is zero,
and it must not aggregate.

**Not duplicate credit:**

- Same `clinical_outcome_id`, different `intervention_id` — two genuinely
  different management changes preventing the same class of event. These
  may coexist and may both aggregate, but see §2.4 on composition.
- Same `intervention_id`, different `clinical_outcome_id` — one
  management change with two distinct consequences (lipid lowering
  averting both coronary events and ischemic stroke). These may both
  aggregate.
- A `COMPONENT` alongside other components of the same parent (§2.6).
- A `BENCHMARK_ALTERNATE` displayed beside a `PRIMARY` (§2.6).

### 2.4 The composition boundary

Where two admissible `intervention_id`s act on the same
`clinical_outcome_id`, their **effects** must be composed on the hazard or
risk scale before either is monetized. Their **costs** must not be summed
after independent monetization of the same averted event.

This is the seam between Operation A and Operation B, and it runs in one
direction only: **composition happens upstream, attribution happens
downstream.** A record arriving at the ledger is already composed. The
ledger never composes; the engine never attributes.

### 2.5 Economic construct

A construct is the *kind* of quantity. The governing rule:

> **Quantities of different constructs may not be added.**

This closes the "three different things named `nmb`" problem by making
the difference structural rather than documentary. A cost offset is not a
net monetary benefit; a cost-consequence arm has no NMB at all; an
ex-post value-of-information NMB answers a different question from a
lifetime NMB.

There is therefore **no single portfolio total**. See §3.2.

### 2.6 Aggregation role

Authored per record. Six roles, and only one of them adds to a subtotal.

| Role | May enter a subtotal? | Meaning |
|---|---|---|
| `PRIMARY` | **Yes** | The one estimate this pathway contributes for this identity |
| `COMPONENT` | Only within its parent's decomposition, and never in the same subtotal as its parent | A part of a PRIMARY, published for transparency |
| `BENCHMARK_ALTERNATE` | No — display only | A second model of the same identity, retained for comparison |
| `EXTERNAL_REFERENCE` | No — never | A number reported by a source, not produced by this engine |
| `NON_AGGREGATABLE` | No | A refusal, or a record excluded for a stated reason |
| `LEGACY_COMPATIBILITY` | No | Retained for output stability; structurally quarantined from any headline |

**Role is authored, not inferred.** In particular:

> `evidence_rank` MAY inform which record an author designates `PRIMARY`.
> `evidence_rank` MUST NOT be read at aggregation time.

Two role-pickers is D15 reappearing inside its own fix. The ledger's
existing `credited()` selects a winner by evidence rank; under this
contract that function's output is an *authoring aid*, not an
aggregation decision. The live counter-example is PALB2: it outranks the
breast-cancer polygenic score, carries no registered value, and the
cluster correctly resolves to UNRESOLVED rather than zero. A rank-based
aggregator would have credited zero and silently lost the cluster.

### 2.7 Alternate model

Two records share the full `(intervention_id, clinical_outcome_id)` pair
and estimate the same consequence by different methods or from different
sources. Exactly one is `PRIMARY`; every other is `BENCHMARK_ALTERNATE`.

An alternate model is **not** a duplicate-credit violation and must not
raise. Refusing to represent alternates is why a fail-closed dedup gate
alone is insufficient: it would reject a legitimate sensitivity
comparison as though it were double counting.

Live instance: the clopidogrel pathway, adjudicated
`ABSORBED_AS_ALTERNATE`.

### 2.8 Decomposition

A `PRIMARY` record's value split into named parts. Parts carry
`COMPONENT`.

Invariant: **a parent and its components never appear in the same
subtotal.** Either the parent aggregates and components display, or the
components aggregate and the parent is the displayed sum. Which of the
two is in force is a property of the subtotal, declared explicitly, not
inferred from what happens to be present in the list.

### 2.9 External reference

A monetary or health quantity **reported by a cited source**, carried so
the reader can see what the literature says. It is not a GenomeLens
output, it may never aggregate, and it may never be presented as a
result of this engine.

Live instances: the two source-reported values relocated out of refused
rows (F11/F12), held in `SourceReportedEconomicValue` with
`role="EXTERNAL_REFERENCE"`, `is_a_genomelens_output=False`,
`may_aggregate=False`.

A refusal that nonetheless has a number attached to it in the literature
is the highest-risk leakage path in the portfolio, because the number is
real, the citation is real, and only the attribution is wrong.

### 2.10 Unresolved versus zero

A cluster whose best-authored record carries no registered value is
**UNRESOLVED**. It is excluded from the subtotal and reported separately.

It is not zero. Falling back to a lower-ranked record's value is worse
than excluding it, because that substitutes one pathway's economics for
another's — the source substitution this project refuses everywhere else.

---

## 3. Aggregation rules

### 3.1 Fail closed on missing identity

A record lacking any of the five canonical identity fields is refused,
not skipped and not passed through. Rationale: a record that cannot be
deduplicated cannot be *shown* not to double count, and an unverifiable
contribution in a total is indistinguishable from a verified one.

### 3.2 There is no scalar total

The aggregation result is a **mapping from `economic_construct` to
subtotal**, each subtotal independently absent when nothing qualifies for
it. The result type carries **no field named `total`**.

Rationale: §2.5 forbids adding across constructs, and the qualifying set
generally spans constructs. A scalar plus a construct label invites the
first caller to render one construct as "the number."

### 3.3 Absent is not zero

When no record qualifies for a subtotal, that subtotal is `None` /
`NOT_AVAILABLE`, never `0` and never `$0`.

`$0` asserts a measured consequence of no monetary value. `NOT_AVAILABLE`
asserts nothing. Every downstream consumer — payload, renderer,
serializer — must be able to represent the difference.

### 3.4 Exclusion is always explained

Every record not entering a subtotal carries a structured exclusion
reason from a closed enumeration. There is no generic option. A count of
exclusions with no reasons is not an audit.

### 3.5 Canonical order, and independence from it

Aggregation applies a deterministic canonical order. The **result must
not depend on it**, which is a stronger claim and is what gets tested:

- **Permutation invariance** — shuffling the input yields an identical result.
- **Idempotence** — aggregating an already-aggregated result changes nothing.
- **Determinism** — identical input yields a byte-identical serialization.

Any first-wins or last-wins dedup, or any cap or clamp applied during
accumulation, violates this and is a defect.

### 3.6 One path into the payload, and the renderer renders

There is exactly one function that produces the aggregation result, and
exactly one call site that places it into the report payload.

**The renderer performs no arithmetic on an economic quantity.** No
addition, no multiplication, no scaling, no percentage. A renderer that
recomputes a total is a second authority regardless of whether it
currently agrees — agreement is not sourcing, and two paths that agree
today diverge silently tomorrow.

### 3.7 Headline eligibility is a separate gate

`numeric_valid` and `headline_eligible` are different properties and are
never collapsed.

A record may be numerically valid **within its own declared frame** — a
conditional, scenario, or cost-consequence frame — and still be
ineligible for a headline, because a headline is precisely where the
frame's condition gets dropped.

Aggregation therefore runs on a set already filtered by the headline
gate for headline purposes, and may run on the wider validated-frame set
for in-frame reporting. These two runs produce different results and
neither is licensed to be labeled as the other.

---

## 4. Acceptance criteria

These are the conditions under which D15 may be declared closed. Each is
falsifiable.

1. **One credit-attribution authority.** Exactly one function in the
   repository decides whether a record may enter an economic subtotal,
   established by tracing importers and call sites — never from a
   filename, a directory name, a docstring, or a status label.
2. **One path into the payload**, and no arithmetic on an economic
   quantity in any renderer or template.
3. **Fail closed on missing identity**, proven by a test that feeds a
   record with an incomplete identity and asserts a raise.
4. **Every one of the 36 pathways classified** into exactly one
   `AggregationRole`, with no generic or defaulted role.
5. **No silent default zero** on any economic quantity: no `or 0`,
   `.get(k, 0)`, or default-zero dataclass field that could turn missing
   evidence into a contributing value.
6. **Permutation invariance, idempotence, determinism** all tested.
7. **The engine's quantity diagnostic is renamed** away from
   `double_counting`, and every consumer is updated in the same commit.
8. **THE DISCRIMINATING CHECK — the headline comes out absent.**

   Portfolio state as established before this defect: 36 of 36 pathways
   terminal, 8 rows numeric within a validated frame across 4 distinct
   pathways, and **0 headline-eligible**.

   Therefore the only correct headline result after consolidation is
   `None` / `NOT_AVAILABLE`.

   **If consolidation produces a headline number, the fix has failed.**
   The specific way it fails: the ledger's nine literal credits carry
   round unsourced values (250,000; 200,000; 180,000; 120,000; 60,000)
   keyed to internal registry names (`PRS_ECONOMICS`, `GENE_ANCHORS`,
   `EXPANDED_PGS_ECONOMICS`) rather than to citations. Its own audit
   returns a naive total of **$1,190,000** and a deduplicated total of
   **$260,000**. Promoting the ledger's *data* along with its
   *machinery* would make one of those two invented figures the
   portfolio headline — trading a duplicate-credit defect for a
   fabricated-headline defect, and violating the standing mandate
   against round effect assumptions.

   Note which number is the larger hazard. The $260,000 is the more
   dangerous of the two, because it arrives wearing the word
   "deduplicated" and therefore looks like it has already survived a
   correctness check.

   **Promote the machinery. Do not promote the data.** Those nine
   records must either be reconstructed from validated sources or carry a
   role that structurally cannot aggregate. A comment is not a control.

9. **Numeric coverage unchanged** at 4 of 36 distinct pathways unless a
   prior *misclassification* is discovered, in which case the correction
   is documented as a correction and not as new coverage.

---

## 5. Explicitly out of scope

Stated so that scope creep is visible rather than convenient:

- No new economic estimate, cost, or utility.
- No change to any evidence gate's strictness in either direction.
- No increase in numeric coverage (see §4.9).
- No work on the BRCA1, DPYD, or FH disease models.
- No refactor of code that does not participate in economic aggregation.

---

## 6. Live aggregation surface

Filled from an AST import-graph trace and an adversarial bypass audit.
Reachability below is established by tracing import statements and call
sites, never from a filename, a directory name, or a docstring.

### 6.1 The correction to §1's framing

§1 said the defect was two operations wearing one name. That is true and
the rename still matters, but it was **not the whole defect and not the
worst part of it**. The trace found:

- **Six deduplication mechanisms, not two.** `econ/health_economics.py`
  records this itself at line 3219: the only dedup that runs in a report
  build, and "the weakest of the six in this repository."
- **The canonical authority has no production callers.** An AST
  breadth-first walk from `cli.py` reaches 168 repo-local modules.
  `econ.double_counting` is not one of them. Neither is
  `econ.lifetime.outputs`, whose fail-closed `aggregate()` is reached
  only by tests.
- **The engine's `coi_key` pooling is not the production headline.**
  It feeds a pooled CEA that the report renders, but the number the
  code itself calls "THE authoritative headline" is elsewhere.

### 6.2 The production headline

Traced from the one console entry point
(`pyproject.toml [project.scripts] dna-analyze = "cli:main"`), and it is
reached twice — once for JSON, once for HTML, which is why a divergence
between the two would not have shown up as a mismatch:

```
cli.py:325 -> analyze.py:1952 -> pipeline.py:429
  JSON arm: pipeline.py:2083 -> report/payload.py:1251
  HTML arm: pipeline.py:1932 -> report/renderers.py:7245
    both -> econ/qualified_surface.py:542   collect()
         -> econ/qualified_surface.py:411   QualifiedEconomics.total()
         -> econ/qualified_surface.py:430   round(sum(...), 2)
         -> econ/qualified_surface.py:433   _contributions()  [dedup]
```

`total()`'s own docstring: "THE authoritative headline. Fails closed."
It did not fail closed. See 6.3.

### 6.3 Confirmed defects in the headline's identity — FIXED

Three layers, all in `econ/qualified_surface.py`, all on the live path.

**(a) A memory address as a dedup key.** Both the headline and all five
buckets keyed on:

```python
pathway = str(r.benefit_id or f"anon:{id(r)}")
```

`EconomicResult.benefit_id` defaults to `""`
(`econ/economic_result.py:340`), and three producers can leave it empty.
`id(r)` is a CPython memory address: unique by construction. So a row
with no identity was **guaranteed never to collide** and therefore
always contributed. The guard read as a deduplication and behaved as a
bypass.

The history matters. An earlier tranche introduced that fallback
deliberately, to stop unkeyed rows collapsing into one bucket — a real
defect in the *opposite* direction. Both directions are wrong. Fixing
over-collapse by guaranteeing under-collapse trades a visible error for
an invisible one.

Fixed: one shared `headline_key()` returns `None` for an unkeyed row,
both summation paths exclude it, and `unkeyed_excluded_rows` /
`unkeyed_excluded_count` report it. The headline is now understated by a
**reported** amount rather than overstated by a hidden one.

**(b) An identity fabricated from a gene symbol.**

```python
if not bid and f.get("gene"):
    bid = f"benefit:{mechanism}:{str(f['gene']).lower()}"
```

This is §2.2's violation exactly: a gene symbol is not an identity. It
over-splits, and the over-split had a measurable price. `CYP2C9` and
`VKORC1` both inform **one** warfarin dose, so one averted bleed was
credited twice. The repository already contained the correct
decision-keyed registry — `econ/pgx_pathways.SECONDARY_BENEFIT_IDS`
maps both genes to one `benefit:pgx:warfarin_dosing`, and its docstring
states the rule — and the headline never consulted it.

Fixed: the decision registry is consulted before any gene fabrication,
for pharmacogenomic rows only (the map is keyed on the drug decision a
gene informs; a monogenic finding in the same gene is not that
decision). Where no decision id exists the key is now prefixed
`provisional:gene:` and counted in `provisional_gene_keyed_count`, so
the residual over-split risk is a number in the output rather than a
caveat in a docstring.

**Prefix-change impact, checked.** The new prefix means a provisional
key no longer begins `benefit:`. One site in the repository matches on
that prefix — `report/econ_report.py:1223`, which strips it for
display — and no site branches on it in logic. A provisional key
therefore renders in full rather than trimmed, which surfaces its
provisional status to the reader instead of hiding it. No other
consequence.

**What the fix is proven to do, and what it is not.** The regression
test proves `from_pgx_rows` emits ONE key from the two warfarin rows.
It does **not** prove the rendered headline changed, because that
requires running the production pipeline, and the only genome on the
development machine is the user's own. So: the keying defect is fixed
at the producer and pinned by a test; the resulting change to a
rendered total is **unmeasured**.

**Evidence, stated precisely.** A local `economics-payload.json` shows
`pgx:cyp2c9:warfarin:bleeding` and `pgx:vkorc1:warfarin:bleeding` each
booking $210 inside a $7,142 total. That file is **untracked and dated
2026-09-08**, predating this week's gate commits, so it is week-old
evidence of what the keying produces — not proof of today's output. The
*keying defect* was verified against today's source; the artifact is
corroboration, not the finding.

**(c) The same expression, twice.** `_contributions()` and
`bucket()._sum()` each carried their own copy. Two copies of a dedup key
is how the headline and its buckets drifted apart before, and a comment
in `bucket()` records that it happened. Fixed: one definition, asserted
by a test that counts definitions in the source.

### 6.4 Other unstable identity keys, still live

Recorded, not fixed — see 6.6 for why.

| file:line | Key | Problem |
|---|---|---|
| `econ/health_economics.py:3271` | `key = bid or ("display:" + f["finding"].lower().split("—")[0].strip())` | Em-dash-split display string. The file's own comment records the measured cost: `"HFE C282Y homozygous"` vs `"HFE C282Y/C282Y"` booked $1,560 twice. |
| `econ/health_economics.py:4325` | `key = item["finding"].lower().split("—")[0].strip()` | Same, with **no** canonical-id branch at all. |
| `econ/health_economics.py:3260` | `bid = f"benefit:monogenic:{gene.lower()}"` | Gene-fabricated id; over-splits LDLR/APOB/PCSK9. |
| `econ/engine.py:473` | `... or _extract_target(text, vocab) or f"unique:{i}"` | Gene symbols matched by free-text scan; falls back to **list index**. |
| `econ/engine.py:369` | `pools.setdefault(f.coi_key, ...)` | One dimension, condition only. Cannot express one intervention across two conditions. |

### 6.5 Fixed: a self-check that passed on a name collision

`econ/portfolio_closure.py` previously asserted the dedup architecture
like this:

```python
live = _pl.Path("econ/engine.py").read_text()
ledger_is_consulted = "double_counting" in live
```

A substring search on source text, satisfied by `engine.py`'s own
unrelated dict key of the same name. The only automated check that the
ledger governed the engine **passed for the wrong reason**. The path was
also relative, so it degraded silently to an exception string whenever
the working directory was not the repository root.

A check that can pass for the wrong reason is worse than no check: it
converts an open question into a recorded answer.

Replaced by `production_reachable_modules()`, an AST import-graph
breadth-first walk from the real entry point that resolves relative and
function-local imports. It reports 168 reachable modules and that
`econ.double_counting` is not among them — so the blocker now fires, and
fires for the traced reason.

### 6.6 Outside D15's boundary — recorded, not fixed

These are real and some are severe. They are named here with file:line
so that not fixing them is a decision on the record rather than an
oversight. Fixing them inside D15 would turn a defect closure into the
portfolio-wide refactor this work was scoped to exclude.

| Severity | file:line | Defect |
|---|---|---|
| SEVERE | `report/renderers.py:3302, 3622` | Renders Markov incremental life-years from the **raw** `voi_result` dict, bypassing `report/validate.py:897-909`, which exists to block an unqualified life-year figure. Two consumption paths, one validated. `econ/markov.py`'s quarantine is enforced by a label only; five importers and a chain from `pipeline.py:1717` reach it. |
| SEVERE | `econ/health_economics.py:3304` vs `:4326` | Two dedup loops in one file with **contradictory tie-breaks**. `:4326` keeps the higher value, which `:3210` explicitly names as "precisely how a duplicate wins." |
| SEVERE | `econ/value_of_information.py:334` | `"qaly": float(f.get("qaly_gain") or 0.5)` — fabricates a QALY from a missing one. A default that is not zero and not sourced. |
| MODERATE | `report/payload.py:826-848` | A dict (last-wins) and a list (keeps both) built from the same loop, then iterated from the list. Two rows sharing a pathway id emit the surviving row **twice**. |
| MODERATE | `report/payload.py:838` | One `seen` set holds three key namespaces: pathway ids, `unkeyed:`-prefixed labels, and raw ids. |
| MODERATE | `report/findings_first.py:1135-1138` | Rendering code deriving money: re-splits the engine's single correction into two deltas the engine never emitted. |
| MODERATE | `report/payload.py:97-103` | `_f()` coerces `None` to `0.0`, feeding four default-zero economic fields. Turns a degraded Markov run into real zeros, after which `validate.py:922`'s divergence check is guarded by `if ref_q and ...` and so **fails open**. |
| MODERATE | `econ/health_economics.py:126-139` | TPMT and NUDT15 carry byte-identical parameters and the same drug string. The thiopurine analogue of the warfarin double-count, latent until one genome carries both. |
| LOW | `econ/gateway.py:805` | `max(best.get(key, 0.0), value)` clamps at zero, so an all-negative group returns `0.0` rather than its true maximum. |

### 6.7 Acceptance criteria: current status

| § | Criterion | Status |
|---|---|---|
| 4.1 | One credit-attribution authority, traced | **NOT MET.** `econ.double_counting` is unreachable from `cli.py`; six mechanisms remain. Blocker fires. |
| 4.2 | One path into the payload, no renderer arithmetic | **NOT MET.** See 6.6. |
| 4.3 | Fail closed on missing identity | **PARTIAL, and the two forms differ.** The canonical authority fails closed on the TOTAL: `aggregate_credits` raises. The headline fails closed on the ROW: `total()` excludes an unkeyed row and reports it, rather than refusing to produce a total. Exclude-and-report was chosen because refusing the total would crash a report build on one bad row, and understating by a reported amount is the direction this project prefers. `total()` does **not** raise. Not met for the five keys in 6.4. |
| 4.4 | All 36 classified into one role | Roles exist and adjudications carry them; classification of all 36 not yet asserted by a test. |
| 4.5 | No silent default zero | **NOT MET.** See 6.6. |
| 4.6 | Permutation invariance, idempotence, determinism | **MET** for the canonical authority, tested. |
| 4.7 | Engine diagnostic renamed | **MET.** `double_counting` -> `risk_scale_composition`, producer and all three consumers in one commit, guarded by `tests/unit/test_d15_quantity_contract_naming.py`. |
| 4.8 | Headline absent, not a number | **MET** for the legacy ledger: all nine rows carry `LEGACY_COMPATIBILITY` and contribute nothing; `naive_total()` of $1,190,000 and `deduplicated_total()` of $260,000 both stay out. |
| 4.9 | Numeric coverage unchanged | **MET.** No coverage change in this work. |

**D15 is not closed.** The semantic contract exists, the canonical
authority exists and is tested, three live defects in the production
headline are fixed, and a fake self-check is replaced by a real one. The
remaining gap is wiring: see 6.9.

### 6.8 Consumers of the `double_counting` key rename

**DONE.** `double_counting` -> `risk_scale_composition`.

The blast radius was smaller than first estimated, and the reason is
worth recording: `report/validate.py:229-237` and
`report/findings_first.py:1136-1139` read the `Corrections` **dataclass
fields**, not the raw dict key, so they were unaffected. The boundary at
`report/payload.py:1186-1198` already renamed the fields crossing it
(`inflation_removed` becomes `duplicate_signal_removed`), which
absorbed the change.

Six sites, one commit: `econ/engine.py:677` (producer), `:1221`;
`report/payload.py:739`; `report/renderers.py:2836`;
`tests/unit/test_econ_engine.py:86,102`.

`tools/economics_dossier.py:101,258` also uses the string
`double_counting` and was deliberately **not** changed: there it
correctly names the ledger module, which is the operation that key
actually refers to.

### 6.9 What wiring the canonical authority requires

Stated plainly, because it is the reason 4.1 is still open rather than
something to attempt in a hurry.

`aggregate_credits` needs the six-field canonical identity (§2.2).
`EconomicResult` carries `benefit_id`, `mechanism`, `arm`, `beneficiary`
and `comparator` — but **no `intervention_id` and no
`clinical_outcome_id`**. So the canonical identity cannot be built from
an `EconomicResult` as it stands.

Deriving the pair from `benefit_id` would be fabricating an identity
from a label, which is the defect in 6.3(b) with the direction reversed.
The honest path is to thread `intervention_id` and
`clinical_outcome_id` through the producers, which is a separate tranche
with its own regression surface.

### 6.10 Migration rule for the rename


Fixed now, because the rule must not be chosen after seeing how
inconvenient it is:

Rename the engine's diagnostic key and update **every** consumer in the
**same commit**. A compatibility alias is permitted only if a consumer
outside this repository reads the serialized key, and if so the alias is
registered as `LEGACY_COMPATIBILITY` with a removal condition — not left
open-ended.

Two names for one field is how a second authority is born.

---

## 7. Canonical Identity Provenance

**Status:** FROZEN. Added before the production-integration tranche, and
frozen for the same reason §§2-5 are: a rule chosen after seeing how
inconvenient it is is not a rule.

### 7.1 The principle

> **The causal-economic identity must originate where the decision model
> is created.** Not where the result is displayed. Not where it is
> aggregated. Not where it is rendered.

No downstream layer may invent identity. This is not a style
preference. An identity invented downstream is an identity invented
from whatever the downstream layer happens to have — which is a label,
a gene symbol, or a display string — and §2.2 already establishes that
none of those is an identity. Deriving the missing fields downstream
would recreate the exact defect this work exists to eliminate, with the
sign reversed: instead of one consequence splitting into several, several
consequences would merge into one, or worse, would split on a string
that changes the next time someone edits it for readability.

### 7.2 The required pipeline

```
genomic evidence
      ↓
clinical decision
      ↓
economic model
      ↓
EconomicResult          ← CANONICAL IDENTITY AUTHORED HERE
      ↓
quantity contract       ← is this quantity admissible at all?
      ↓
CreditRecord            ← adapter: reads identity, never invents it
      ↓
ONE canonical credit ledger
      ↓
EconomicAggregationResult
      ↓
payload / renderer      ← serialize and format; decide nothing
```

Two distinct questions are answered at two distinct stages, and
conflating them is how an inadmissible quantity acquires a total:

- The **quantity contract** answers *mathematical and economic
  admissibility*. Is this a well-formed NMB at all?
- **Aggregation** answers *uniqueness and additivity*. May this
  admissible quantity enter this subtotal, and has it already?

An invalid NMB does not become valid because its identity is unique.
The contract therefore runs first, always.

### 7.3 The six fields, defined

| Field | Identifies |
|---|---|
| `economic_pathway_id` | The economic **decision problem** — the question being answered |
| `intervention_id` | The **management or intervention strategy** whose consequences are being credited |
| `clinical_outcome_id` | The **health or resource consequence** produced by that intervention |
| `economic_construct` | The **mathematical/economic quantity** being reported |
| `aggregation_role` | Whether this result may **contribute, decompose, benchmark, reference, or remain excluded** |
| `perspective` | **Whose money** the quantity is, so that a societal figure (which contains the health-care-sector one) and a person's own costs (a transfer from the payer's side) are never added to it |

### 7.4 What is not an identity

Stated as a closed list so that a future author cannot reach for one of
these and call it a near-enough substitute:

- **`benefit_id` is not sufficient by itself.** It names the decision
  but not the intervention/outcome pair, so it cannot distinguish one
  intervention's two consequences from two interventions' one
  consequence.
- **A gene is not identity.** `CYP2C9` and `VKORC1` inform one warfarin
  dose. `LDLR`, `APOB` and `PCSK9` inform one lipid-lowering decision.
  `CYP2D6` and `CYP2C19` inform one tricyclic dose.
- **A variant is not identity.** Compound heterozygosity is not two
  preventions.
- **A condition is not identity.** A condition has no intervention
  dimension, so two different management changes on one condition
  collapse and one management change across two conditions splits.
- **A display label is not identity.** It drifts the moment it is edited
  for readability, and the drift is silent. The repository already
  measured this: two spellings of one iron-overload finding booked
  $1,560 twice.
- **A `mechanism` string is not identity.** It is a taxonomy of how
  value arises, not a name for which consequence arose.

### 7.5 Identity-source classification

Every producer's identity source is classified as exactly one of:

| Class | Admissible for aggregation? |
|---|---|
| `AUTHORITATIVE_REGISTRY` | Yes |
| `AUTHORITATIVE_MODEL_SPEC` | Yes |
| `DIRECT_MODEL_CONSTANT` | Yes |
| `DERIVED_FROM_TYPED_CLINICAL_OBJECT` | Yes |
| `PROVISIONAL_LABEL_BASED` | **No — fail closed** |
| `MISSING` | **No — fail closed** |

`DERIVED_FROM_TYPED_CLINICAL_OBJECT` is admissible and
`PROVISIONAL_LABEL_BASED` is not, and the distinction is the whole
point: deriving from a *typed* object reads a field whose meaning is
declared; deriving from a *label* parses prose whose meaning is
incidental.

### 7.6 Fail-closed, and what it does not license

A result that cannot say **what intervention caused what clinical
consequence under what economic decision** is not safe to aggregate. It
is excluded and the exclusion is reported.

Three things this explicitly does **not** license:

1. **Fabricating identity to preserve a historical total.** If wiring
   the canonical identity changes a published number, the number was
   wrong. Correctness outranks continuity.
2. **Inventing an intervention/outcome pair for a refusal.** A pathway
   whose causal chain was explicitly rejected has no intervention and no
   outcome to name. It carries enough pathway identity to explain the
   refusal, carries `NON_AGGREGATABLE`, and stops there. Forcing a
   causal pair onto it to satisfy a schema would assert a causal claim
   the evidence review specifically refused.
3. **Requiring identity from non-economic rows.** Of 36 terminal
   pathways only a subset produce numeric economic results. Identity
   completeness is required in proportion to aggregation eligibility.
   *Pathway classified* and *numeric credit identity complete* are two
   different statements, and a dashboard that conflates them to reach
   36/36 is measuring the wrong thing.

### 7.7 Variants are not pathways

A parameterization of one result is one result. None of the following
may be summed, and each has been the shape of a real double-count
somewhere:

| Dimension | Example | Status |
|---|---|---|
| Willingness to pay | $50k / $100k / $150k per QALY | Parameterizations of one result |
| Perspective | healthcare payer / societal | Mutually alternative viewpoints |
| Time horizon | 13 weeks / 26 weeks | Alternatives |
| Scenario | conditional activation frames | Alternatives; `headline_eligible = False` by default |

Where two estimates of one decision coexist and one is intended as a
comparison, the **producer or model registry** declares
`BENCHMARK_ALTERNATE`. Aggregation never infers that from evidence rank
— §2.6 already forbids reading rank at aggregation time, and this is the
case that would tempt it.

### 7.8 Components require an explicit parent relation

If an integrated model reports cases avoided, deaths avoided,
life-years, QALYs and an NMB, and the NMB is `PRIMARY`, then the others
are `COMPONENT` and carry the parent relation. No component is monetized
alongside its parent.

This is stated now, before any cancer model exists, because the BRCA1
architecture will produce exactly this shape — risk-reducing mastectomy,
risk-reducing salpingo-oophorectomy and intensified screening as
components of one information-timing model. If that model yields one
integrated NMB, those components must not also enter the portfolio
independently. The representation has to exist before the model does, or
the model will be built to whatever the aggregator happens to accept.

---

## 8. The six-mechanism map (Phase 38)

The trace found six mechanisms that could be mistaken for a
deduplication authority. Each must finish as exactly one role, and
exactly one may be `CANONICAL_CREDIT_AUTHORITY`.

| Mechanism | file | Purpose | Production reachable? | Dedup authority? | Status after D15 |
|---|---|---|---|---|---|
| `aggregate_credits` / `aggregate_results` | `econ/double_counting.py` | Decides which validated results may enter a subtotal, exactly once each | **YES** (via `econ.economic_result` and `econ.qualified_surface`) | **YES** | `CANONICAL_CREDIT_AUTHORITY` |
| `ConditionPool` / `evaluate_pools` | `econ/engine.py` | Combines findings on one condition on the RISK scale, charges one cost of illness | YES | No — epidemiology, not accounting | `RISK_COMPOSITION_NOT_DEDUP` (renamed to `risk_scale_composition`) |
| `CONTRACTS` / `is_headline_admissible` | `econ/quantity_contract.py` | Whether a quantity is mathematically admissible at all | YES | No — runs **before** aggregation | `QUANTITY_CONTRACT` |
| `QualifiedEconomics` | `econ/qualified_surface.py` | Qualification, selection context, presentation grouping | YES | No — delegates credit to the ledger | `QUALIFICATION_ONLY` |
| `LEDGER` / `deduplicated_total` / `audit` | `econ/double_counting.py` (historical half) | Nine illustrative credits, reached by one dossier tool | No (tool only) | No | `LEGACY_QUARANTINED` |
| `lifetime.outputs.aggregate` | `econ/lifetime/outputs.py` | Admits lifetime results, refusing duplicates | No — tests only | No — delegates to `assert_unique_credit` | `TEST_ONLY` |

Four further typed sites — `cross_modal.deduplicate_benefits`,
`ValueLedger.add`, `value_mechanism.resolve_overlaps` and
`gateway.resolve_economic_pathway` — are `UNREACHABLE-BY-TRACE` from
`cli.py`. `econ/health_economics.py`'s own comment named them, and an
independent call-site trace confirmed all four.

### 8.1 What remains a second authority, and is named as such

`econ/health_economics.py:3304` still performs a dedup that runs in a
report build, keyed on a benefit id with an **em-dash-split display
string** fallback, and `:4326` performs another with a contradictory
tie-break. These are recorded in §6.6 as non-D15 release blockers and
are enforced as such by `econ/portfolio_closure.NON_D15_RELEASE_BLOCKERS`
— so `release_ready` stays `False` for that named reason rather than
flipping to `True` when D15's own blocker retired.

They are not the authority for the **headline**: that path is
`qualified_surface` → `aggregate_results` → `aggregate_credits`, traced
and spy-tested. They govern a different surface (the curated personal
sheet), and consolidating them is the next tranche.

---

## 9. Hostile review findings and dispositions (Phases 67–71)

Four independent reviewers were run on the finished wiring, each given
the adversarial premise and none given the implementation rationale:
HEOR double-counting, causal ontology, software bypass, aggregation
numerics.

They found real defects, and **most of the serious ones were in code
written during this tranche.** That is the expected yield from a review
that is allowed to assume the work is wrong.

### 9.1 CONFIRMED and FIXED — defects introduced by this tranche

| Finding | What was wrong | Fix |
|---|---|---|
| **A refused pathway asserted the outcome its trial missed** | `DECISION_IDENTITY` named `warfarin_major_bleeding` as the canonical outcome for a pathway whose own adjudication says attaching a major-bleeding cost "would monetize a component the trial looked for and did not establish". Four `VALIDATED_REFUSAL` pathways carried an authored causal pair — the exact thing §7.6 forbids. | The pair is now asserted **only when the role permits credit**. `DECISION_IDENTITY` remains the registry of *nameable* pairs; naming is conditional on the role, so the two cannot drift apart. |
| **Sentinel and role were authored independently** | Nothing cross-checked them. A pair written once, a role changed years later when an adjudication reopens, and the engine credits a consequence its own review refused — silently, because nothing rechecks the pair. | `EconomicIdentity.__post_init__` now refuses a refusal sentinel with any aggregating role, and refuses a half-sentinel. Coupled at **construction**. |
| **Two different quantities shared one dedup key** | The sentinel was a single shared string, so the pooled analysis's ΔLY and ΔQALY refusals — same construct — had byte-identical dedup keys. Nothing broke, because refusals never contribute, but that is safety by ordering; the natural "fix" for the resulting false positive would be loosening the uniqueness rule. | Sentinels are **pathway-scoped and ground-specific**. Not added to `cluster_key`: that would let two pathways credit the same (intervention, outcome) pair, which is the duplicate credit the key exists to catch. |
| **`identity_source` failed OPEN** | An identity supplied without a stated source was silently upgraded to `AUTHORITATIVE_MODEL_SPEC`, which is admissible. Absence of an identity failed closed; absence of its *provenance* did not. | New `IdentitySource.UNSTATED`, inadmissible. An omitted dimension must never read as a satisfied one. |
| **The duplicate check was flag-dependent** | It ran on the final contributing set, so a duplicate could hide behind an unrelated exclusion and surface later on a pure parameter change — and `total()` could return a number where `bucket()` raised, turning a credit guard into a report crash. | The check now runs over the **role- and mode-admitted** set. Two PRIMARY records on one identity is an authoring error: wrong whoever asks and whatever they ask for. |
| **The adapter dropped quantity, unit and parent id** | The authority could not check what it could not see: no unit guard (life-years and QALYs share one construct), no access to the sign convention (keyed on quantity name), and parent/component reconciliation *undetectable* rather than merely undetected. | All three carried. New `MixedUnitSubtotal` refuses two units in one construct subtotal. |
| **Buckets summed across constructs** | `bucket()._sum` added the per-construct subtotals — the exact addition `additive_with` exists to forbid — four keys below the method that correctly refuses to. Two admissible quantities have **opposite sign conventions**. | Buckets use `sole_subtotal`, the same cross-construct rule as the headline. |
| **No arm filter in the summation path** | This module claimed the reproductive arm was "excluded by ARM rather than by qualification". That was **false as implemented**: no aggregation path read `arm`, and `bucket()` passes `headline_only=False`, switching off the only arm check that existed. The arm was held out by a hardcoded `value=None` and a hardcoded role — two one-line edits from a family-cascade value entering a personal medical total. | `_is_individual_health_arm` now filters in both summation paths. |
| **`VALUE_NOT_REGISTERED` was unreachable** | The surface pre-filtered `value is not None`, so the "excluded rather than credited zero" reasoning never reached a payload and an unresolved pathway was invisible rather than reported. Independently, the reason ordering reported the less informative of two true reasons. | Unvalued rows pass to the ledger; value is checked **before** headline eligibility. |
| **A measured `0.0` rendered as both `$0` and "NOT AVAILABLE"** | `if not total` put a measured zero down the absent branch, so the page printed a `$0` card above prose asserting no figure was rounded to zero. A measured zero is reachable: one +5,000 and one −5,000 credit in one construct. | `is None`, not falsiness. |
| **A dead second authority remained** | `_contributions` — a complete second dedup with its own key and its own precedence — was left with zero callers when `total()` began delegating. A second authority with no caller is still a second authority: the next person needing a total finds it. | Deleted. |
| **My own architecture check tested source text** | The replacement for the `"double_counting" in engine.py` check read the surface's source and tested whether `"aggregate_results"` appeared in it — which a *comment* satisfies. The same weakness class, reintroduced one layer up while fixing it. | `_surface_delegates_to_the_ledger()` substitutes the ledger with a function returning a sentinel and asks the surface for a headline. Behavioral, not textual. |
| **The audit counted rows, not pathways** | `closure_rows()` has several rows per economic pathway — clopidogrel appears five times — so identity coverage was inflated ~2.4× (17 reported, 8 true). The metric certifying the ontology was itself miscounted, in the reassuring direction. | Distinct pathways counted; `rows` reported separately. |
| **The lump guard was keyed on an unused spelling** | `LUMPED_DECISIONS` used `benefit:pgx:codeine_antidepressant_metabolism` while the portfolio registry uses `benefit:pgx:tricyclic_dosing`. The audit reported `lumped_decisions: 0` for the declared limitation it exists to report, and the guard was bypassable by the spelling the registry actually uses. | `DECISION_ALIASES` + spelling-robust `is_lumped()`. The audit now reports 1. |
| **JSON and HTML called the converter with different arguments** | `payload.py` claimed "`collect()` is the one converter, so JSON and HTML cannot drift apart" — while passing a shorter argument list, omitting the replacement-testing and reproductive surfaces the HTML carried. A shared function called differently is two result sets. | Both surfaces threaded through `build_report_payload`; a test asserts the two call sites pass the same set. |
| **The rendered "NOT AVAILABLE" prose claimed an evidence conclusion** | It told the reader "no pathway derives end to end … at the evidence standard this report requires". What the code establishes is that no pathway carries a role permitting it to contribute, and `_role_for_decision` fails closed on every decision nobody has adjudicated. Those are different statements. | The sentence now says what is true: a statement about what has been adjudicated. |
| **Three guards had no sensitive test** | A mutation battery showed the sentinel scoping, the arm filter and the unit guard could all be removed with **zero** test failures. The arm test in particular asserted on the headline, where `headline_eligible` catches the arm anyway — so it never exercised the bucket path where the check was actually missing. | Tests added for each; all six mutations now caught. |

### 9.2 CONFIRMED and OUT OF SCOPE — recorded as named release blockers

These are real, mostly severe, and outside the ledger. They are enforced
as blockers in `econ/portfolio_closure.NON_D15_RELEASE_BLOCKERS`, so
`release_ready` stays `False` for a named reason rather than flipping to
`True` when D15's own blocker retired.

1. **The personal sheet pools on a gene regex.** `health_economics.py:4358,4373-4379`. `_COI_ROUTES` routes both `ischemic-stroke` and `hypertension polygenic` to one CAD anchor; this path pools neither, so two polygenic panels book two averted events on one cardiovascular system. The correct pooling exists in the same repo (`engine.pool_findings`) and this surface does not call it.
2. **The VOI total is a flat per-finding sum.** `value_of_information.py:1481`. Two genes on one anchor — BRCA1+PALB2, two of the Lynch genes, two of LDLR/APOB/PCSK9 — are both priced and both summed.
3. **Cross-modal dedup is unreachable.** `cross_modal.py:101` keys correctly on `(benefit_id, arm, beneficiary)` and has no production caller. `health_economics.py:3218-3231` states this in its own comment.
4. **The Markov renderer bypasses its validator.** `renderers.py:3302,3622` vs `validate.py:897-909`.
5. **Contradictory dedup tie-breaks in one file.** `health_economics.py:3304` vs `:4326`.
6. **A fabricated QALY default.** `value_of_information.py:334`, `or 0.5`.
7. **The unqualified sheet has no privacy gate.** `pipeline.py:2381-2389` writes `economic_analysis.html` with no execution-mode check, so an unqualified headline ships even in the mode built to suppress unqualified figures.

### 9.3 CONFIRMED and ACCEPTED as a stated limitation

**Harms are not representable in a single `clinical_outcome_id`.** Six of
nine PGx decisions declare a countervailing harm in
`econ/multi_outcome.py` — clopidogrel's bleeding, warfarin's VTE,
tacrolimus's nephrotoxicity, irinotecan's efficacy loss, thiopurine
under-dosing — and the identity names the benefit direction in every
case. `AggregationRole.COMPONENT` is not a home for them: a component
shares its parent's credit key, so it is a *part of* the parent, not a
countervailing outcome. `multi_outcome.Direction` exists and never
reaches `EconomicIdentity`.

This is a genuine modeling limitation, not an oversight, and it is
accepted rather than papered over for one reason: the producing formula
is **structurally non-negative** (`health_economics.py:1362`,
`p_rx × p_adr × rrr × adr_cost`, four non-negative factors), so there is
no harm term to carry even if the schema had a slot. Fixing it means one
identity per declared outcome plus a direction field plus a rule that a
decision may not aggregate until every declared outcome has a registered
identity — a modeling tranche with its own evidence requirements.

It is safe today only because nothing is `PRIMARY`. It must be closed
before the first pathway is made creditable, and that ordering is the
point: authoring one adjudication `PRIMARY` without it would turn a
one-sided identity into a published number.

### 9.4 The legacy quarantine, scoped honestly

The nine illustrative ledger rows are a **description** of live
production tables, not the tables. `PRS_ECONOMICS`,
`EXPANDED_PGS_ECONOMICS` and `GENE_ANCHORS` still hold the same round
figures, and those tables feed the personal sheet, the clinic and payer
scaling, and the VOI total. Quarantining the ledger's copy keeps them
out of the **canonical headline**. It does not keep them out of the
report. The module comment was corrected to say so.
