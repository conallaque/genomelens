# D15 — `EconomicResult` Producer Inventory

> **Disclaimer.** For Research Use Only — Not for Clinical Decision-Making. Research-grade software, not clinically validated. Nothing here is medical advice: take any result to a practicing physician or a certified genetic counselor or clinical geneticist before acting on it. Provided as is and used at your own risk; the author accepts no liability for decisions made from these results (see LICENSE Sections 18–19). See [DISCLAIMER.md](../../DISCLAIMER.md) and [LICENSE](../../LICENSE) Sections 18–20.

<!-- historical-record -->
> **Historical record**, written 2026-09-15. It describes the program as it was then: paths, line numbers, counts and test results may no longer match the code. For the current program read [`ARCHITECTURE.md`](../../ARCHITECTURE.md) and [`docs/reference/PROGRAM_INDEX.md`](../../docs/reference/PROGRAM_INDEX.md).

Phase 2. Written before the dataclass changed, so that "every production
producer is accounted for" is a checked statement rather than an
assumption.

## The finding that made this tractable

There is **one constructor** and **seven production build sites**, and
all seven live in one file.

- `econ/economic_result.py:485` — the only direct `EconomicResult(...)`
  construction in production, inside `EconomicResultGateway.build`.
- `EconomicResultGateway.refused` and `.unresolved` are factories that
  delegate to `build`. `.unresolved` has **zero** production callers.
- Every production producer is in `econ/qualified_surface.py`.

The migration surface was therefore one file, not a repo-wide sweep.
That mattered: it is the difference between threading an identity and
rewriting the economics layer.

## Producers, and what each could author

`AUTHORITATIVE_REGISTRY` and `AUTHORITATIVE_MODEL_SPEC` are admissible
for aggregation; `PROVISIONAL_LABEL_BASED` and `MISSING` fail closed
(§7.5).

| Producer | Model family | Numeric? | Identity source after migration | Role |
|---|---|---|---|---|
| `from_pgx_rows` — `EXPECTED_COST_OFFSET` | pgx / monogenic / carrier (mixed list, discriminated by `kind`) | numeric | `AUTHORITATIVE_REGISTRY` for pgx decisions; `PROVISIONAL_LABEL_BASED` or `MISSING` for monogenic and carrier rows | from adjudication, else `NON_AGGREGATABLE` |
| `from_pgx_rows` — `NPV_BENEFIT_MINUS_SPEND` | same | numeric | same | same |
| `from_pooled_economics` | pooled-cohort CEA | numeric-or-None, all `UNRESOLVED` | `AUTHORITATIVE_MODEL_SPEC` (refusal) | `NON_AGGREGATABLE` |
| `from_voi` | value-of-information | always `None` | `AUTHORITATIVE_MODEL_SPEC` (refusal) | `NON_AGGREGATABLE` |
| `from_replacement_testing` | price substitution | numeric-or-None, `UNRESOLVED` | `AUTHORITATIVE_MODEL_SPEC` (refusal) | `NON_AGGREGATABLE` |
| `from_reproductive` | carrier-reproductive | always `None` | `AUTHORITATIVE_MODEL_SPEC` (refusal) | `NON_AGGREGATABLE` |
| `from_prevent` | polygenic / absolute-risk | always `None` (policy refusal) | `AUTHORITATIVE_MODEL_SPEC` (refusal) | `NON_AGGREGATABLE` |

One non-production construction site exists and was deliberately left
alone: `core/personal_readiness.py:314` builds a result with a
non-null value and unestablished dimensions, as a self-test probe that
the qualification gate refuses it. Giving that an identity would defeat
its purpose.

## Why six of seven needed no causal pair

Four producers always emit `value=None` or a policy refusal, and two
more emit numbers that derive `UNRESOLVED` and are published "for
reconciliation only; not bookable". Under §7.6 none of them may be
given an invented intervention/outcome pair. They carry the pathway id,
the reserved `REFUSED_NO_CAUSAL_CHAIN` sentinel, and
`NON_AGGREGATABLE`.

`REFUSED_NO_CAUSAL_CHAIN` is not `""`. "Explicitly not applicable" and
"missing" are different facts with different fixes, and collapsing them
would make a completed refusal indistinguishable from an unmigrated
producer — the same confusion the earlier work removed between a cost
blocker retired because the cost was found and one retired because an
upstream gate failed.

Collision safety: the sentinel is shared by every refusal, but
`aggregate_credits` checks uniqueness only over **contributing**
records, and nothing carrying `NON_AGGREGATABLE` ever contributes. Two
refusals therefore never meet. This is asserted by a test rather than
argued here.

## Where the identity came from for the one numeric producer

`DrugGenePathway` already declared `avoided_event`, but its values are
prose — *"severe or fatal fluoropyrimidine toxicity (myelosuppression,
mucositis, diarrhea)"*. Prose is not an identity: it cannot be
compared and it changes when someone improves the wording.

So `econ/pgx_pathways.DECISION_IDENTITY` was authored at the model
definition, **keyed on the decision id, not the gene**. A gene-keyed
table is the defect being closed; a decision-keyed table cannot
reintroduce it regardless of who edits it next. The slugs restate the
same declared clinical content in a stable form and assert nothing new.

Two convergences are visible in `audit_decision_identity()` and are the
regression to watch: `CYP2C9` + `VKORC1` → one warfarin decision, and
`TPMT` + `NUDT15` → one thiopurine decision. If either ever shows one
gene, the double-count is back.

## What is still unmigrated, and honestly so

Monogenic and carrier rows inside `from_pgx_rows` have no authored
causal identity. Their benefit ids are gene-keyed
(`benefit:monogenic:<gene>`) or clinical-state-keyed
(`benefit:<context>:<state>`), and **neither names an intervention**.
Three familial-hypercholesterolemia genes are one lipid-lowering
decision; a gene-keyed id would split them into three credits.

These rows therefore resolve to `PROVISIONAL_LABEL_BASED` or `MISSING`
and are excluded and reported — not guessed. Closing that gap requires
authoring identity at the monogenic producers and deciding whether
cascade screening of relatives is a distinct intervention from enhanced
screening. That is a clinical-modeling decision with its own evidence
requirements, not a renaming, and it is the next tranche.

## Judgment calls made, and why

Four things could not be looked up and had to be decided. Each is
recorded so a reviewer can disagree with the decision rather than
discover it.

1. **`NPV_BENEFIT_MINUS_SPEND` got a new construct**,
   `NET_CASH_FLOW_NO_HEALTH_TERM`. Both existing candidates would have
   authorized a wrong addition: `NET_MONETARY_BENEFIT_QALY_BASED` is
   wrong because the row's own comment says there is no ΔQALY term at
   all, and `COST_OFFSET_ONLY` is wrong because this is a net figure
   with the benefit already inside it. Mapping it to either would have
   made a real double-count type-check.

2. **Pure health quantities got `HEALTH_QUANTITY_NOT_MONETISED`.** ΔQALY
   and ΔLY standing alone are not money, and `is_monetary` now says so,
   so they cannot enter a currency subtotal by accident.

3. **PREVENT got no causal pair.** The pathway is adjudicated `REFUTED`
   with structurally zero incremental attribution. Choosing between
   lipid-lowering and blood-pressure control would have been a
   judgment made to fill a schema field, and naming either would
   assert the causal link the refusal rejects.

4. **The lumped CYP2D6 decision cannot be `PRIMARY`.** The existing
   registry merges codeine analgesia with tricyclic antidepressant
   dosing under one id. They share a gene and a metabolic mechanism;
   they do not share a comparator, a population, or an outcome. The
   merge deduplicates correctly and still describes a union, so it is
   recorded in `LUMPED_DECISIONS` and barred from carrying a single
   credit. Splitting it is a modeling change, not a rename.

## Clinical enums deliberately NOT extended

`Outcome` has no member for an affected-child / cystic-fibrosis outcome
and none for iron overload, and `Intervention` has no member for
cascade screening of relatives. All three were left alone: the
producers that would need them are refusals today, and extending a
closed clinical enumeration speculatively is how a schema acquires
members no model uses.
