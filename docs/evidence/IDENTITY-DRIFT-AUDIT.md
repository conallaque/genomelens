# Economic benefit identity: drift audit

> **Disclaimer.** For Research Use Only — Not for Clinical Decision-Making. Research-grade software, not clinically validated. Nothing here is medical advice: take any result to a practicing physician or a certified genetic counselor or clinical geneticist before acting on it. Provided as is and used at your own risk; the author accepts no liability for decisions made from these results (see LICENSE Sections 18–19). See [DISCLAIMER.md](../../DISCLAIMER.md) and [LICENSE](../../LICENSE) Sections 18–20.

<!-- historical-record -->
> **Historical record**, written 2026-09-11. It describes the program as it was then: paths, line numbers, counts and test results may no longer match the code. For the current program read [`ARCHITECTURE.md`](../../ARCHITECTURE.md) and [`docs/reference/PROGRAM_INDEX.md`](../../docs/reference/PROGRAM_INDEX.md).

Complete enumeration of every `economic_benefit_id` producer in the repository,
and the answer the incomplete 16-id sample could not give.

**The headline is not the one the mandate expected.** `benefit_id ->
(arm, beneficiary, mechanism)` **holds wherever it can be measured, and for
most of the population it cannot yet be asked.** Of 784 distinct ids, only
**22** have an arm, beneficiary and mechanism *declared by their producer*;
the function holds across all 22, and 9 of those have two or more independent
producers that all agree, which is a real test rather than a tautology. The
other **762 — including all 750 `benefit:ctx:*` and all 11 `benefit:hla:*` —
declare no mechanism anywhere**, so their tuple was assigned by this audit and
the function holds for them only vacuously. No violation exists.
`econ/benefit_identity.py`'s premise survives; its coverage does not yet reach
97% of the id population. What the full enumeration found instead is worse in
one specific way and better in another:

* **Worse.** The four deduplication sites the mandate names — `cross_modal.py:57`,
  `value_ledger.py:124-127`, `value_mechanism.py:282`, `gateway.py:609,772` —
  are **all unreachable from `pipeline.py`**. Not one of them runs in a report
  build. The dedup that actually executes is a **fifth site**,
  `econ/health_economics.py:2786-2806`, which keys on the benefit id **alone**
  — no arm, no beneficiary, no mechanism — and **falls back to a display
  string** at `:2790` when no canonical id is declared. A **sixth**,
  `interpret/ownership.py:129-148`, keys on an HLA decision id built by
  interpolating a free-text drug label.
* **Better.** The `benefit:pgx:*` gene-vs-drug collision the mandate
  foregrounded is **not live and cannot double-book**. The gene-keyed producer
  sits on a non-booking early return in a function with **zero production
  callers**. The real `benefit:pgx:*` defect is a different one: **three
  incompatible keying conventions** produce **three distinct ids for the
  abacavir decision**.

Scope note: counts exclude `.claude/worktrees/`. Reachability is traced from
`pipeline.py`, the orchestration body reached from `cli.py:281 main()` and the
only path that writes `report.html` (`pipeline.py:384`).

Line numbers are as read on **2026-09-11**. `econ/value_mechanism.py`,
`econ/value_ledger.py`, `econ/cross_modal.py` and `econ/gateway.py` were being
edited concurrently while this audit ran, and some references shifted by a few
lines mid-audit (`cross_modal.py`'s `dedup_key` moved from `:57` to `:64`).
Every citation below was re-checked against the file at the end of the run;
prefer the symbol name over the number if they disagree.

---

## 0. Where deduplication actually happens

Six sites, and the mandate's list covers neither of the two that run.

| # | site | key | reachable from `pipeline.py`? | evidence |
|---|---|---|---|---|
| 1 | `econ/cross_modal.py:64-65,101-111` `deduplicate_benefits` | `(benefit_id, analysis_arm, beneficiary)` | **NO** | `BenefitClaim(` is constructed **nowhere** outside `tests/unit/test_whole_genome_modalities.py`. `deduplicate_benefits` has no non-test caller. |
| 2 | `econ/value_ledger.py:137-141` `ValueLedger.add` | `benefit_id` AND `beneficiary` AND `mechanism` | **NO** | Only callers are `tools/coverage_frontier_v4.py:85+` and `v5.py:61+`. v5 is reached by `econ/report_payload.py:79`, whose `build_payload()` is imported only by `tests/unit/test_econ_report.py:12`. `report/econ_report.py` names it in a **docstring** (`:6`) and does not import it. |
| 3 | `econ/value_mechanism.py:271,282` `resolve_overlaps` | `(benefit_id, beneficiary)` | **NO — effectively dead** | Sole caller is `total_by_mechanism` (`:315`), whose sole non-test caller is `tools/economic_coverage_frontier.py:347`, which passes `[]`. `MechanismClaim(` is constructed only in tests. |
| 4 | `econ/gateway.py:609-610` and `:771-773` | `(benefit_id, arm.value, mechanism.beneficiary)` | **NO** | `resolve_economic_pathway` callers: `pgx/state.py:394` (itself uncalled outside tests), `econ/pgx_medication_context.py:757` (synthetic fixture), `tools/coverage_frontier_v2/v3`, tests. |
| 5 | **`econ/health_economics.py:2786-2806`** | **`canonical_benefit_id` ALONE, falling back to a display string** | **YES — LIVE** | `pipeline.py:1549` calls `analyze_health_economics` (`econ/health_economics.py:2719`). |
| 6 | **`interpret/ownership.py:129-148`** `resolve_cross_route_duplicates` | `decision_id` = `canonical_hla_benefit_id(allele, drug)` | **YES — LIVE**, behind `GENOMELENS_BATCHED_INTERPRETATION` | `pipeline.py:31` -> `interpret/run.py:22` -> `interpret/candidates.py:36,393,511,571`. |

Site 5 is the one to read closely:

```python
# econ/health_economics.py:2789-2790
bid = f.get("canonical_benefit_id") or ""
key = bid or ("display:" + f["finding"].lower().split("—")[0].strip())
```

The `or` is the live drift surface. The module's own comment at `:2774-2777`
records that the display-string key cost **$1,560 booked twice** for one HFE
C282Y homozygote — and the display-string key is **still the fallback** for
every finding without a declared canonical id. The fix moved the defect from
"always" to "whenever a producer forgets to declare", which is a smaller
target and the same failure.

Consequence for the registry work: because site 5 keys on the **id alone**,
`benefit_id -> (arm, beneficiary, mechanism)` being a function is not a nicety
there, it is load-bearing. Two arms under one id would be collapsed into one
record by site 5 regardless of arm — the opposite failure from sites 1-4,
where two spellings survive separately. `econ/benefit_identity.py`'s contract
protects sites 1-4; nothing yet protects site 5's fallback branch.

---

## 1. Dynamic producers, enumerated

Every site that assembles a benefit id at runtime. "Inputs" classifies what
feeds each interpolation: **enum/constant** (cannot drift without a code
change that a type checker or test sees) versus **display string** (drifts
when someone improves the wording).

### 1.1 `econ/pgx_pathways.py:104-109` — drug-slug keyed

```python
@property
def economic_benefit_id(self) -> str:
    return f"benefit:pgx:{_slug(self.drug)}"
```

`_slug` (`:114-116`) lowercases and collapses non-alphanumerics to `_`.
`self.drug` is a **free-text label**, not a token. Actual emitted values:

| gene | `drug` (raw) | emitted id |
|---|---|---|
| CYP2C19 | `clopidogrel` | `benefit:pgx:clopidogrel` |
| HLA-B*57:01 | `abacavir` | `benefit:pgx:abacavir` |
| DPYD | `fluoropyrimidines (5-fluorouracil / capecitabine)` | `benefit:pgx:fluoropyrimidines_5_fluorouracil_capecitabine` |
| TPMT | `thiopurines (azathioprine / 6-mercaptopurine)` | `benefit:pgx:thiopurines_azathioprine_6_mercaptopurine` |
| NUDT15 | `thiopurines (azathioprine / 6-mercaptopurine)` | `benefit:pgx:thiopurines_azathioprine_6_mercaptopurine` |

**The docstring's claim holds and is worth stating plainly**: TPMT and NUDT15
do collapse onto one id, so a carrier of both books thiopurine dosing once.
That is the correct behavior and it is verified, not asserted.

**The identifier is still 45 characters of display text.** Rewording the DPYD
parenthetical to `(5-FU / capecitabine)` silently changes the id, and nothing
would fail — the new id simply lands in a new dedup bucket. `econ/identity.py`
opens with exactly this lesson ("IDENTIFIERS ARE NOT DISPLAY TEXT",
`econ/identity.py:17-23`) and `pgx_pathways.py` does not use it. Verdict:
**drift-prone, correct today**.

### 1.2 `pgx/state.py:362` — GENE keyed, and not reachable

```python
"economic_benefit_id": f"benefit:pgx:{gene}",
```

Three facts, all of which have to hold for this to be harmless, and all three
do:

1. It is on the `if not pathways:` branch (`pgx/state.py:360`) — reached only
   when the gene has **no declared drug-gene pathway at all**, so the
   drug-keyed id for that gene does not exist to collide with.
2. That branch returns `"eligible": False` and
   `"status": MechanismStatus.NOT_ASSESSED.value`. It books nothing.
3. `resolve_pgx_value` has **no production caller**. Grep for it outside
   `pgx/state.py` returns `econ/gateway.py:9` and
   `econ/eligibility_surfaces.py:19,82` (both **string mentions in prose**),
   and three test files.

`gene` is also **not slugified** — `benefit:pgx:CYP2D6`, uppercase — so even
if a gene name did equal a drug slug, the case would keep them apart by
accident rather than by design.

**Verdict on the mandate's priority question:** the gene-keyed and drug-keyed
ids **cannot both reach a dedup site in one run**, because the gene-keyed one
cannot reach a dedup site in *any* run. Latent namespace collision, not a live
double-book. See §1.9 for the `benefit:pgx:*` defect that *is* real.

### 1.3 `core/hla_state.py:205-214` — allele x drug, unslugified

```python
base = f"benefit:hla:{allele}"
return f"{base}:{drug}" if drug else base
```

Both interpolations are unslugified. `allele` is a canonical key of
`HLA_CAPABILITY` (safe). `drug` is `HlaAlleleCapability.drug`, a **display
string**. All eleven emitted values:

| id | owner_route | consequence |
|---|---|---|
| `benefit:hla:HLA-B*57:01:abacavir` | pgx | drug_contraindication |
| `benefit:hla:HLA-B*58:01:allopurinol` | pgx | drug_contraindication |
| `benefit:hla:HLA-A*31:01:carbamazepine` | pgx | drug_contraindication |
| **`benefit:hla:HLA-B*15:02:carbamazepine, oxcarbazepine`** | pgx | drug_contraindication |
| `benefit:hla:HLA-B*27` | hla | disease_susceptibility |
| `benefit:hla:HLA-DQ2.5` | gut | disease_rule_out |
| `benefit:hla:HLA-DQ8` | gut | disease_rule_out |
| `benefit:hla:HLA-DRB1*15:01` | hla | disease_susceptibility |
| `benefit:hla:HLA-DQB1*06:02` | hla | disease_susceptibility |
| `benefit:hla:HLA-C*06:02` | hla | disease_susceptibility |
| `benefit:hla:HLA-B*51` | hla | disease_susceptibility |

**`benefit:hla:HLA-B*15:02:carbamazepine, oxcarbazepine` contains a comma and
a space.** This is a production identifier — `interpret/ownership.py:78`
builds it as the cross-route `decision_id` and `resolve_cross_route_duplicates`
(site 6) groups on it. Two consequences:

* It is **not parseable**. Any registry or report that splits an id on `:`
  gets `['benefit','hla','HLA-B*15','02','carbamazepine, oxcarbazepine']`.
  The allele's own internal colons already break `namespace:key` parsing for
  all four drug-associated alleles; the comma-space adds a second problem.
* It is **display text in an identifier**. Reordering to
  `"oxcarbazepine, carbamazepine"`, or switching the separator to `" / "` to
  match `pgx_pathways.py`'s house style, changes the decision id and silently
  splits the dedup bucket.

`core/hla_state.py:207-212` calls this function "THE CROSS-MODAL
DEDUPLICATION POINT". It is, and its key is a rendered drug list.

### 1.4 `risk/carrier_clinical.py:1650-1666` — context x state, LIVE

```python
return f"benefit:{finding.context_id}:{finding.clinical_state.value}"
```

Both inputs are **enums/declared constants** — `context_id` is a key of
`CLINICAL_CONTEXTS`, `clinical_state` is a `ClinicalState` member. This is the
best-behaved dynamic producer in the repository and the only live one whose
inputs cannot drift from a wording change.

Cardinality: **50 contexts x 15 `ClinicalState` members = 750 constructible
ids**, e.g. `benefit:ctx:ACADM-mcadd:recessive_carrier`,
`benefit:ctx:HFE-HH1:recessive_affected`. Only a handful materialize per
sample — one per (record, resolved context) — but all 750 are in the namespace
and the registry has to decide whether to enumerate them or derive them.

Live chain, each link verified: `pipeline.py:738 analyze_carriers` ->
`risk/carrier.py:787,801 cc.canonical_benefit_id(r)` -> record field
`canonical_benefit_id` -> `pipeline.py:1549 analyze_health_economics` ->
`econ/health_economics.py:1365,1409` -> dedup at `:2789`.

### 1.5 `risk/carrier.py:838` — compound, order-dependent join

```python
"canonical_benefit_id": f"benefit:compound:{c.gene}:" + "+".join(c.canonical_ids),
```

`gene` and `canonical_ids` are declared identifiers (safe in content), but
**the join is order-sensitive and the order is not declared anywhere in this
expression**. `HFE:p.C282Y+HFE:p.H63D` and `HFE:p.H63D+HFE:p.C282Y` are
different ids for one compound genotype. Whatever `cc.resolve_sample` happens
to emit is the id. No `sorted()`.

Reachability is partial: `compound_states` (`risk/carrier.py:735`) is read by
`core/finding_adapters.py:145` (no production caller — only
`tools/coverage_frontier_v2/v3` and tests) and by
`interpret/candidates.py:418`, which consumes the bucket for interpretation
units but resolves decision ids only through `decision_for_row`, i.e. HLA
only. So the **dynamically built compound id does not currently reach a dedup
site**. Its hardcoded twin does — see §1.6.

### 1.6 `econ/health_economics.py:1490-1494` — two hardcoded copies of §1.4 and §1.5

```python
INTERACTION_BENEFIT_IDS: dict[str, str] = {
    "HFE C282Y Homozygous — Classical Hemochromatosis Risk":
        "benefit:ctx:HFE-HH1:recessive_affected",
    "HFE Compound Heterozygous (C282Y/H63D)":
        "benefit:compound:HFE:HFE:p.C282Y+HFE:p.H63D",
}
```

These are **string literals of what two dynamic producers generate**. Both
currently match, verified by generating them:

```
dynamic  : benefit:ctx:HFE-HH1:recessive_affected          MATCH: True
dynamic  : benefit:compound:HFE:HFE:p.C282Y+HFE:p.H63D     MATCH: True
```

They match **today**, and nothing enforces it. Three ways the literal goes
stale with no error raised:

1. `ClinicalState.RECESSIVE_AFFECTED.value` is renamed.
2. `CLINICAL_CONTEXTS` re-keys `ctx:HFE-HH1`.
3. `c.canonical_ids` changes order — `benefit:compound:HFE:HFE:p.H63D+HFE:p.C282Y`.

The failure mode is exactly the defect this table was written to fix. When the
literal drifts, the interaction record and the carrier record stop sharing a
key at `:2789`, the interaction record falls to the **display-string
fallback** at `:2790`, and the HFE homozygote books twice again. The dict's
own comment (`:1476-1488`) says the strings "hfe c282y homozygous" and
"hfe c282y/c282y" never collided; a stale literal reinstates that state.

Low-cost hardening, stated for the main agent rather than applied here: derive
these two values by calling the producers instead of transcribing them, or
assert equality in a test.

### 1.7 `econ/mendelian_pathways.py:128-130` — declared key

```python
return f"benefit:{self.key}"
```

`self.key` is a declared field. One instance: `MENDELIAN_PATHWAYS` contains
only `HFE_C282Y_HOMOZYGOUS` with `key="hfe_hh1_management"` ->
`benefit:hfe_hh1_management`. Safe. Note the **missing namespace segment**:
every other producer emits `benefit:<ns>:<key>`, this one emits
`benefit:<key>`. Any registry that parses a namespace will mis-bucket it.

### 1.8 The frontier tools

`tools/coverage_frontier_v4.py` — **no importer at all** outside its own
`__main__` docstring and `tests/unit/test_expected_value_and_ledger.py`.
Superseded by v5, whose header (`v5.py:7-9`) says so. Its ids are a **stale
naming generation** and should not be carried into the registry.

`tools/coverage_frontier_v5.py` — imported by `econ/report_payload.py:79`,
which is imported by `tests/unit/test_econ_report.py:12` only. Reachable from
the econ document generator, **not** from `pipeline.py`.

| producer | template | inputs | emits |
|---|---|---|---|
| `v5.py:62` | `f"benefit:pgx:{a.pathway}"` | `ATTRIBUTIONS` keys, declared constants | `benefit:pgx:cyp2c19_clopidogrel`, `:dpyd_fluoropyrimidine`, `:tpmt_nudt15_thiopurine`, `:hla_b_5701_abacavir` |
| `v5.py:97` | `f"benefit:replace:{a.pathway}"` | same | `benefit:replace:cyp2c19_clopidogrel`, `:dpyd_fluoropyrimidine`, `:tpmt_nudt15_thiopurine`, `:hla_b_5701_abacavir` |
| `v4.py:86` | `f"benefit:pgx:{cf_key}"` | `COUNTERFACTUALS` keys (same four) | identical to `v5.py:62` |
| `v4.py:116` | `f"benefit:{p.pathway_id}"` | `REPLACEMENT_PATHWAYS[*].pathway_id` | `benefit:replace:cyp2c19_assay`, `:dpyd_assay`, `:dpd_enzyme_activity`, `:hla_b_5701_typing`, `:tpmt_nudt15_assay` |

`v4.py:116` was the highest-risk candidate for a Part 4 violation — a bare
`pathway_id` under `REPLACEMENT_TESTING`/`payer` colliding with `v4.py:86`'s
`benefit:pgx:{cf_key}` under `PHARMACOGENOMIC`/`individual`. **It does not
collide**: the `pathway_id`s are `replace:*_assay`, not `pgx:*`. Checked
explicitly because it would have been the one genuine function violation.

What it *is* is a **fragmentation across tool generations**: v4 books five
replacement ids keyed on the avoided assay, v5 books four keyed on the drug
pathway. `benefit:replace:dpyd_assay` + `benefit:replace:dpd_enzyme_activity`
(two distinct avoided tests) versus `benefit:replace:dpyd_fluoropyrimidine`
(one id for both). A run holding both ledgers would book the DPYD avoided
assay twice. No such run exists today because nothing builds both.

### 1.9 The `benefit:pgx:*` verdict

Three keying conventions in one namespace:

| convention | producer | live? | example |
|---|---|---|---|
| drug slug | `econ/pgx_pathways.py:109` | reachable from `econ/pgx_medication_context.py:82` and the gateway — **not from `pipeline.py`** | `benefit:pgx:abacavir` |
| gene_drug composite | `tools/coverage_frontier_v4.py:86`, `v5.py:62` | v5 reachable from the econ document generator only | `benefit:pgx:hla_b_5701_abacavir` |
| bare uppercase gene | `pgx/state.py:362` | **NO — no caller, non-booking branch** | `benefit:pgx:CYP2D6` |

**The real defect is not gene-vs-drug. It is that one clinical decision —
"do not prescribe abacavir" — has three ids in two namespaces:**

```
benefit:pgx:abacavir                  econ/pgx_pathways.py:109
benefit:pgx:hla_b_5701_abacavir       tools/coverage_frontier_v5.py:62
benefit:hla:HLA-B*57:01:abacavir      core/hla_state.py:213-214   <- LIVE (site 6)
```

This is the same class as `benefit:hfe:iron_overload` vs
`benefit:hfe_hh1_management`, with one more spelling. Only the third is live,
so it cannot double-book **today**; it will the moment any second one is wired
into the report. `interpret/ownership.py:1-31` and `core/hla_state.py:207-212`
both explain at length why one decision must have one id, and the two modules
chose different ids for the same decision.

The same pattern covers three more decisions:
`benefit:pgx:clopidogrel` / `benefit:pgx:cyp2c19_clopidogrel`;
`benefit:pgx:fluoropyrimidines_5_fluorouracil_capecitabine` /
`benefit:pgx:dpyd_fluoropyrimidine`;
`benefit:pgx:thiopurines_azathioprine_6_mercaptopurine` /
`benefit:pgx:tpmt_nudt15_thiopurine`. **Four decisions, eight ids, plus a
ninth for abacavir.**

---

## 2. Reconciliation table

Every distinct raw value found for `beneficiary`, `analysis_arm` and
`value_mechanism`, across the enumeration of §4 plus a repository-wide grep.
"Live?" is traced to `pipeline.py`; sites 1-4 are marked `econ layer` because
they are real code with tests that `pipeline.py` never calls.

### 2.1 `beneficiary`

| raw value | canonical value | files using it | live? | potential dedup impact |
|---|---|---|---|---|
| `individual` | `individual` | `econ/cross_modal.py:43`, `econ/gateway.py:186`, `econ/value_ledger.py:295,303,369,396,436`, `econ/cascade_value.py:75`, `econ/reproductive_state.py:449`, `econ/value_mechanism.py:71`, `tools/coverage_frontier_v4.py:90,159,208`, `v5.py:66` | econ layer; `_WHO` map at `report/econ_report.py:174` renders it | Default on two dataclasses (`cross_modal.py:43`, `gateway.py:186`). A row built without an explicit beneficiary silently claims the individual arm. |
| `payer` | `payer` | `econ/value_mechanism.py:70`, `tools/coverage_frontier_v4.py:120`, `v5.py:102` | econ layer | None found. Single spelling, derived from `ValueMechanism.REPLACEMENT_TESTING.beneficiary`. |
| `relative` | `relative` | `econ/value_mechanism.py:50`, `econ/cascade_value.py:70` | econ layer | None. `CascadePathway.beneficiary` defaults to `"relative"` as a **literal**, not `ValueMechanism.FAMILY_CASCADE.beneficiary` — it agrees today by transcription, not by construction. |
| `prospective_child` | `prospective_child` | `econ/value_mechanism.py:68`, `econ/reproductive_value.py:263,379`, `econ/reproductive_state.py:87,437` (via `REPRODUCTIVE_BENEFICIARY`) | econ layer | The **previously fixed** double-book. Now one spelling in four places. |
| `prospective_offspring_and_couple` | **retired** -> `prospective_child` | `report/econ_report.py:178` (`_WHO` display map only); `tests/unit/test_multimodal_coverage.py:134` (regression test) | **display only** | Was the live contradiction: a `LedgerRow` whose `beneficiary` disagreed with its own mechanism. Correctly demoted to a display label. **The `_WHO` map still accepts it as a key**, so a resurrected producer would render plausibly instead of failing. |

**Why every row above says "econ layer".** `beneficiary` and `mechanism` do
appear in the production interpretation path — `interpret/schema.py:37` lists
`"beneficiary", "mechanism", "economic_benefit_id"` and `interpret/` is
reachable from `pipeline.py:31`. Followed, and it is the opposite of a
counter-example: that list is **`PROTECTED_FIELDS`**
(`interpret/schema.py:31-38`), a **denylist of fields the model is forbidden
to emit**. A repository-wide grep confirms nothing anywhere in `interpret/`
reads or writes either field on a unit. The interpretation layer names these
three only to forbid them, which strengthens the verdict rather than
weakening it: no production code path outside `econ/health_economics.py`
carries a beneficiary or a mechanism at all.

**Synonym clusters — the finding is that there are none.** A repository-wide
grep for the expected drift set (`patient`, `proband`, `self`, `subject`,
`sequenced_person`, `family_member`, `insurer`, `health_plan`, `offspring`,
`fetus`, `couple`, `partner`, `person`, `you`) assigned as a beneficiary value
returns **nothing**.
Four raw values collapse to **four canonical concepts** — a 1:1 mapping, plus
one retired spelling. This is the strongest result in the audit and it has a
structural cause: `ValueMechanism.beneficiary` (`econ/value_mechanism.py:46-71`)
is a **derived property**, so most producers never write the string at all.
The three that do write literals (`cascade_value.py:70`,
`coverage_frontier_v4.py:90,120,159,208`, `v5.py:66,102`) transcribe it
correctly.

### 2.2 `analysis_arm`

| raw value | canonical value | files using it | live? | potential dedup impact |
|---|---|---|---|---|
| `individual_health` | `EconArm.INDIVIDUAL_HEALTH` | enum `econ/pathway.py:75`; **bare literals** at `econ/cross_modal.py:42,96`, `econ/gateway.py:185` | econ layer | Three literals that are not the enum. `cross_modal.py:96` `total(arm: str = "individual_health")` compares a **string parameter** to a **string field** — an enum rename leaves both sides wrong and silently returns 0.0. |
| `reproductive` | `EconArm.REPRODUCTIVE` | enum `econ/pathway.py:78`; **constant literal** `REPRODUCTIVE_ARM = "reproductive"` at `econ/reproductive_state.py:86`, used at `:436` | econ layer | `REPRODUCTIVE_ARM` is spelled out rather than `EconArm.REPRODUCTIVE.value`. One place to get wrong, and it is at least a named constant. |
| `replacement_testing` | `EconArm.REPLACEMENT_TESTING` | enum `econ/pathway.py:82` only | econ layer | None. |
| `family_cascade` | `EconArm.FAMILY_CASCADE` | enum `econ/pathway.py:87` only | econ layer | None. |

`LedgerRow` (`econ/value_ledger.py:44-62`) **has no arm field at all** — arm is
implied by `mechanism`, which is the design `econ/benefit_identity.py:34-36`
formalizes. Correct, and it means the v5 ledger cannot produce an
arm/mechanism contradiction by construction.

### 2.3 `value_mechanism`

| raw value | canonical value | files using it | live? | potential dedup impact |
|---|---|---|---|---|
| `individual_health` | `ValueMechanism.INDIVIDUAL_HEALTH` | `econ/value_mechanism.py:34` | econ layer | **Collides by string with `EconArm.INDIVIDUAL_HEALTH`** (`econ/pathway.py:75`) — identical value on two unrelated enums. Any dict keyed on `.value` that mixes arms and mechanisms merges them. Same for `reproductive`, `replacement_testing`, `family_cascade`. |
| `pharmacogenomic` | `ValueMechanism.PHARMACOGENOMIC` | `:35` | econ layer | No `EconArm` twin; maps to `INDIVIDUAL_HEALTH` arm (`benefit_identity.py:66`). |
| `diagnostic_odyssey` | `ValueMechanism.DIAGNOSTIC_ODYSSEY` | `:40` | econ layer | Same. |
| `replacement_testing` | `ValueMechanism.REPLACEMENT_TESTING` | `:41` | econ layer | String twin of the arm. |
| `reproductive` | `ValueMechanism.REPRODUCTIVE` | `:42` | econ layer | String twin of the arm. |
| `family_cascade` | `ValueMechanism.FAMILY_CASCADE` | `:43` | econ layer | String twin of the arm. |
| `future_option` | `ValueMechanism.FUTURE_OPTION` | `:44` | **unused** — no producer emits it | dead | Maps to `INDIVIDUAL_HEALTH` arm at `benefit_identity.py:68`. If it is ever used, it will aggregate into individual health while `aggregates_into_individual_health` (`value_mechanism.py:82-83`) returns `False` for it. Those two answers disagree; see §3. |

Mechanism is an enum everywhere. No string literal is ever compared to a
mechanism. This field is clean.

---

## 3. Arm and mechanism drift

**Is `analysis_arm` an enum everywhere?** No, and the split is by layer.
`PathwaySpec.arm` is `EconArm`; `EconResolution.analysis_arm`
(`econ/gateway.py:185`) and `BenefitClaim.analysis_arm`
(`econ/cross_modal.py:42`) are `str`, defaulting to the bare literal
`"individual_health"`. Both are populated correctly at every construction site
that matters (`gateway.py:313` and `:652` both write `spec.arm.value`), so the
default never fires in practice — but the default exists, and a future
producer that omits the field gets the individual-health bucket for free.

**Does any code compare an arm string to a literal?** One:

```python
# econ/cross_modal.py:96-98
def total(self, arm: str = "individual_health") -> float:
    return sum(c.amount or 0.0 for c in self.kept
               if c.analysis_arm == arm and c.eligible)
```

String-to-string, with a literal default. Test-only reachable.
`tests/unit/test_whole_genome_modalities.py:125` calls it with the literal.

**Does any `LedgerRow` or `BenefitClaim` get an arm that disagrees with its
mechanism's natural arm?** **No.** Enumerated across all 806 producer rows
in §4: zero contradictions. Two structural reasons — `LedgerRow` has no arm
field, and `BenefitClaim` has no mechanism field. The two classes that could
contradict themselves each carry only one half of the pair. The one class that
carries both, `EconResolution`, is only ever built from a `PathwaySpec`
(`gateway.py:313,652`), which carries both and is constructed from matched
literals in six places.

**One latent inconsistency, flagged rather than fixed.** For
`ValueMechanism.FUTURE_OPTION`:

* `econ/benefit_identity.py:68` maps it to `EconArm.INDIVIDUAL_HEALTH`;
* `econ/value_mechanism.py:82-83` `aggregates_into_individual_health` returns
  **`False`** for it.

So its arm says "individual health" and its aggregation rule says "do not add
to individual health". Harmless today because no producer emits
`FUTURE_OPTION` — confirmed by the enumeration, which found zero rows. It
becomes a real disagreement the moment option value is modeled. The honest
reading is that `FUTURE_OPTION` needs either its own arm or an explicit
"individual-health arm, excluded from the individual-health total" state; the
current pair of answers cannot both be acted on.

**Precedence tables are complete.** `_PRECEDENCE`
(`econ/value_mechanism.py:260-268`) and `MECHANISM_ARM`
(`econ/benefit_identity.py:64-72`) both cover all seven members. Neither can
silently default.

---

## 4. Is `benefit_id -> (arm, beneficiary, mechanism)` a function across the full population?

**Yes where it can be measured; unaskable for 97% of the ids.** That
distinction is the finding, so the denominator is reported before the answer.

Method: a read-only script imports every producer found in §1, records
`(id, arm, beneficiary, mechanism, producer)` for every id each can emit —
including building both frontier ledgers for real — and groups by id. Arm and
beneficiary are **read** from the producer where the producer declares them
(`PathwaySpec.arm`, `mechanism.beneficiary`, explicit `LedgerRow` arguments)
and derived through `MECHANISM_ARM` from a declared mechanism. Where a
producer declares **no** mechanism, the script assigns one and the row is
tagged `ASSIGNED-BY-AUDIT`, because an assigned tuple cannot falsify anything.

```
rows recorded                : 806
distinct benefit ids         : 784
  MEASURED (tuple read from the producer)   :  22
  ASSIGNED-BY-AUDIT (producer declares none): 762
      of which combinatorial ctx x state    : 750
  ids with >1 producing site (discriminating):  9

PART 4 -- is benefit_id -> (arm, beneficiary, mechanism) a FUNCTION?
No id maps to two tuples. But read the denominator:
  MEASURED    22 ids -- tuple READ from PathwaySpec.arm /
                        mechanism.beneficiary / LedgerRow args.
              The function HOLDS here, and it is a real test:
              9 of them have >1 producing site.
  ASSIGNED   762 ids -- producer declares NO arm, beneficiary or mechanism.
              One producer, one tuple assigned by this script, so the
              function holds VACUOUSLY. Not yet askable. See 5.2.

DISTINCT RAW VALUES
beneficiary:  individual (786)  payer (14)  prospective_child (3)  relative (3)
arm:          individual_health (786)  replacement_testing (14)
              reproductive (3)  family_cascade (3)
mechanism:    individual_health (759)  pharmacogenomic (25)
              replacement_testing (14)  family_cascade (3)
              reproductive (3)  diagnostic_odyssey (2)
```

**The nine discriminating cases** — ids reached by two or more *distinct*
producing sites, where disagreement was possible and did not occur. v4's two
entry points to the same line are collapsed, so `benefit:replace:*_assay`
does not appear: one site is not agreement.

| id | producing sites | agreed tuple (arm / mechanism / beneficiary) |
|---|---|---|
| `benefit:hfe_hh1_management` | `econ/expression_state.py:239`, `econ/hfe_iron_pathways.py:295`, `:343`, `econ/mendelian_pathways.py:130+189`, v4, v5 | individual_health / individual_health / individual |
| `benefit:pgx:clopidogrel` | `econ/pgx_pathways.py:109+257`, `econ/pgx_medication_context.py:82` | individual_health / pharmacogenomic / individual |
| `benefit:cascade:fh_relative_identification` | `econ/cascade_value.py:134`, v4, v5 | family_cascade / family_cascade / relative |
| `benefit:reproductive:cftr_partner_screening` | `econ/reproductive_state.py:309`, v4, v5 | reproductive / reproductive / prospective_child |
| `benefit:odyssey:carrier_panel` | v4, v5 | individual_health / diagnostic_odyssey / individual |
| `benefit:pgx:cyp2c19_clopidogrel` | v4, v5 | individual_health / pharmacogenomic / individual |
| `benefit:pgx:dpyd_fluoropyrimidine` | v4, v5 | individual_health / pharmacogenomic / individual |
| `benefit:pgx:tpmt_nudt15_thiopurine` | v4, v5 | individual_health / pharmacogenomic / individual |
| `benefit:pgx:hla_b_5701_abacavir` | v4, v5 | individual_health / pharmacogenomic / individual |

`benefit:hfe_hh1_management` is the strongest: **six sites, one tuple**.
`econ/hfe_iron_pathways.py:268-282` documents why the surveillance and
treatment arms deliberately share an id, and the comments at
`econ/expression_state.py:232-236` and `econ/mendelian_pathways.py:176-183`
record the alignment. The convergence is the product of a fix already applied,
not of luck.

**What the 762 are, and why they do not count.**

1. `benefit:ctx:*` (§1.4), 750 ids. No declared arm or mechanism **anywhere**.
   `EconEligibility` (`econ/health_economics.py:1355-1371`) carries
   `canonical_benefit_id` but **no** `mechanism`, and the live dedup at
   `:2789` never looks at one. The script assigns
   `INDIVIDUAL_HEALTH / individual_health / individual`, which is what a
   carrier-route health benefit means in this codebase — assigned, not read.
2. `benefit:hla:*` (§1.3), 11 ids. `interpret/ownership.py` uses them as
   decision ids and attaches no mechanism. The audit assigns
   `PHARMACOGENOMIC`, which is defensible for the four drug-associated
   alleles and **wrong** for the other seven — see §5.2.
3. The two `INTERACTION_BENEFIT_IDS` literals
   (`econ/health_economics.py:1491-1493`). The dict declares an id and no
   mechanism.
4. Reachability is by static import graph plus grep, not by instrumented run.
   A caller assembled through `getattr`, or an entry point outside
   `pipeline.py`, would be missed.

Script: `scratchpad/enumerate_identity.py` (written outside the repo; nothing
added to `tools/`).

**No violation found, and the reason §5 matters is the denominator, not the
numerator.** The registry does not have to resolve a conflict; it has to
prevent one. The thing most likely to create one is the undeclared 750-member
`benefit:ctx:*` family reaching a live dedup site that keys on the id alone
(§0, site 5) with no mechanism to check against.

---

## 5. Proposed declared identity table

`econ/benefit_identity.py:143` `declare()` is first-writer-wins and therefore
order-dependent; `:39-42` says so. The table below is the explicit
declaration. Only `mechanism` and `pathway_owner` need declaring — arm and
beneficiary are derived (`benefit_identity.py:34-36`), which is the right call
and removes two thirds of the drift surface at a stroke.

### 5.1 Ids whose canonical values are determined

Seventeen rows restate a mechanism the producer already declares. **Six are
proposed by this audit**, because their producer declares none — the four
drug-associated `benefit:hla:*`, `benefit:ctx:HFE-HH1:recessive_affected` and
`benefit:compound:HFE:...`. They are proposed rather than flagged because in
each case the clinical action is unambiguous: a drug contraindication is
pharmacogenomic, an HFE management pathway is individual health. Every id
whose mechanism is *genuinely* undetermined is in §5.2 instead.

| benefit id | mechanism | derived arm | derived beneficiary | pathway_owner | declaring site |
|---|---|---|---|---|---|
| `benefit:hfe_hh1_management` | `INDIVIDUAL_HEALTH` | individual_health | individual | `carrier` | `econ/hfe_iron_pathways.py:268` |
| `benefit:lipid:ldl_lowering_management` | `INDIVIDUAL_HEALTH` | individual_health | individual | `clinical_variants` | `econ/lipid_pathways.py:49` |
| `benefit:pgx:clopidogrel` | `PHARMACOGENOMIC` | individual_health | individual | `pgx` | `econ/pgx_pathways.py:109` |
| `benefit:pgx:abacavir` | `PHARMACOGENOMIC` | individual_health | individual | `pgx` | `econ/pgx_pathways.py:109` |
| `benefit:pgx:fluoropyrimidines_5_fluorouracil_capecitabine` | `PHARMACOGENOMIC` | individual_health | individual | `pgx` | `econ/pgx_pathways.py:109` |
| `benefit:pgx:thiopurines_azathioprine_6_mercaptopurine` | `PHARMACOGENOMIC` | individual_health | individual | `pgx` | `econ/pgx_pathways.py:109` |
| `benefit:cascade:fh_relative_identification` | `FAMILY_CASCADE` | family_cascade | relative | `clinical_variants` | `econ/cascade_value.py:134` |
| `benefit:reproductive:cftr_partner_screening` | `REPRODUCTIVE` | reproductive | prospective_child | `reproductive` | `econ/reproductive_state.py:309` |
| `benefit:odyssey:carrier_panel` | `DIAGNOSTIC_ODYSSEY` | individual_health | individual | `carrier` | `tools/coverage_frontier_v5.py:183` |
| `benefit:ctx:HFE-HH1:recessive_affected` | `INDIVIDUAL_HEALTH` | individual_health | individual | `carrier` | `risk/carrier_clinical.py:1666` |
| `benefit:compound:HFE:HFE:p.C282Y+HFE:p.H63D` | `INDIVIDUAL_HEALTH` | individual_health | individual | `carrier` | `risk/carrier.py:838` |
| `benefit:hla:HLA-B*57:01:abacavir` | `PHARMACOGENOMIC` | individual_health | individual | `pgx` | `core/hla_state.py:213` |
| `benefit:hla:HLA-B*58:01:allopurinol` | `PHARMACOGENOMIC` | individual_health | individual | `pgx` | `core/hla_state.py:213` |
| `benefit:hla:HLA-A*31:01:carbamazepine` | `PHARMACOGENOMIC` | individual_health | individual | `pgx` | `core/hla_state.py:213` |
| `benefit:hla:HLA-B*15:02:carbamazepine, oxcarbazepine` | `PHARMACOGENOMIC` | individual_health | individual | `pgx` | `core/hla_state.py:213` |
| `benefit:pgx:cyp2c19_clopidogrel` | `PHARMACOGENOMIC` | individual_health | individual | `pgx` | `tools/coverage_frontier_v5.py:62` |
| `benefit:pgx:dpyd_fluoropyrimidine` | `PHARMACOGENOMIC` | individual_health | individual | `pgx` | `tools/coverage_frontier_v5.py:62` |
| `benefit:pgx:tpmt_nudt15_thiopurine` | `PHARMACOGENOMIC` | individual_health | individual | `pgx` | `tools/coverage_frontier_v5.py:62` |
| `benefit:pgx:hla_b_5701_abacavir` | `PHARMACOGENOMIC` | individual_health | individual | `pgx` | `tools/coverage_frontier_v5.py:62` |
| `benefit:replace:cyp2c19_clopidogrel` | `REPLACEMENT_TESTING` | replacement_testing | payer | `pgx` | `tools/coverage_frontier_v5.py:97` |
| `benefit:replace:dpyd_fluoropyrimidine` | `REPLACEMENT_TESTING` | replacement_testing | payer | `pgx` | `tools/coverage_frontier_v5.py:97` |
| `benefit:replace:tpmt_nudt15_thiopurine` | `REPLACEMENT_TESTING` | replacement_testing | payer | `pgx` | `tools/coverage_frontier_v5.py:97` |
| `benefit:replace:hla_b_5701_abacavir` | `REPLACEMENT_TESTING` | replacement_testing | payer | `pgx` | `tools/coverage_frontier_v5.py:97` |

**Deliberately excluded: the five v4 `benefit:replace:*_assay` ids.** v4 has no
importer and v5 supersedes it. Declaring them would enter a stale naming
generation into a registry that raises on conflict, for no live benefit.
`benefit:replace:dpd_enzyme_activity` is the only one with no v5 equivalent —
v5 collapses both DPYD avoided tests into
`benefit:replace:dpyd_fluoropyrimidine`. If the DPD enzyme assay is a
genuinely separate avoided test, v5 is under-counting; if it is not, v4 was
double-counting. Settle it before declaring either.

### 5.2 Ids where the canonical values are NOT determined

| benefit id(s) | what is undetermined | what would settle it |
|---|---|---|
| `benefit:ctx:*` — **750 ids**, `risk/carrier_clinical.py:1666` | `mechanism`. The family covers 50 contexts x 15 states with owners spanning `carrier`, `clinical_variants`, `pgx`, `hla`, `gut`, `immunogenetics`, `none`. A `pgx`-owned context and a `carrier`-owned one are not the same mechanism. | Add a declared `mechanism` to `ClinicalContext` — the one thing `EconEligibility` (`health_economics.py:1355`) does not carry. Or derive it from the existing `ClinicalContext.owner` via a declared `PathwayOwner -> ValueMechanism` map, which is a six-row table and defensible. **Do not enumerate 750 rows by hand.** |
| `benefit:ctx:*:not_observed`, `:identity_blocked`, `:uncertain` | Whether these are benefits at all. A benefit id for a state that books nothing is a registry entry describing an absence. | Decide whether `canonical_benefit_id` should return `""` for non-valuing states. Cheap, and it removes 150 of the 750. |
| `benefit:hla:HLA-B*27`, `:HLA-DQ2.5`, `:HLA-DQ8`, `:HLA-DRB1*15:01`, `:HLA-DQB1*06:02`, `:HLA-C*06:02`, `:HLA-B*51` | `mechanism`. These are `disease_susceptibility` / `disease_rule_out`, not drug decisions. `PHARMACOGENOMIC` is wrong; `INDIVIDUAL_HEALTH` asserts a health benefit none of them has (`core/hla_state.py:181-199` says each one changes no management). | `core/hla_state.py:206-212` says the id exists for **cross-modal dedup**, not for pricing. Either give them a `NOT_VALUED` mechanism, or — cleaner — recognize that a decision id and an economic benefit id are **different things** and stop the two namespaces from sharing the `benefit:` prefix. |
| `benefit:compound:*` for genes other than HFE | The id is order-dependent (§1.5), so the canonical string itself is undetermined until the join order is fixed. | `sorted(c.canonical_ids)` at `risk/carrier.py:838`. One-line change, and it makes every compound id canonical by construction. |

### 5.3 Two recommendations that fall out of the audit

**Declare the fifth site.** `econ/health_economics.py:2790`'s display-string
fallback is the only live path by which two spellings of one benefit can still
both survive. A registry that no production code path consults does not close
it. Either route that dedup through `benefit_identity.resolve()`, or make an
absent `canonical_benefit_id` a hard failure instead of a silent downgrade to
display text.

**Decide whether `decision_id` and `economic_benefit_id` are one namespace.**
Right now `benefit:hla:*` is both — a cross-route interpretation key
(`interpret/ownership.py:78`, live) and, by prefix, an economic benefit id
(never priced). Nine of the eleven are not economic benefits in any sense. If
they share a prefix they must share a registry, and then seven of them need a
mechanism they do not have.

---

## Appendix: what this audit changed about the stated problem

| the mandate said | the audit found |
|---|---|
| four dedup sites, on free-form strings | six; **the four named are all unreachable from `pipeline.py`**; the two live ones are `econ/health_economics.py:2786-2806` and `interpret/ownership.py:129-148` |
| `benefit:pgx:*` gene-vs-drug is the priority | not live — `pgx/state.py:362` sits on a non-booking branch of a function with no production caller. The live `benefit:pgx:*` defect is **three ids for the abacavir decision across two namespaces** |
| the sample of 16 is incomplete | **784** distinct ids; 750 are one combinatorial family (`risk/carrier_clinical.py:1666`) with **no declared mechanism anywhere** |
| `benefit_id -> (arm, beneficiary, mechanism)` may not be a function | it **is** — but only **22 of 784** ids declare a tuple to test. The function holds across all 22, with 9 discriminating multi-site cases. The other **762 declare no mechanism at all**, so the question is not yet askable of them |
| expect beneficiary synonym clusters | **none exist**. Four raw values, four canonical concepts, 1:1. Cause: `ValueMechanism.beneficiary` is a derived property, so most producers never write the string |
| the registry needs an explicit declared table | agreed, and it needs **23 rows, not 784** — plus a `PathwayOwner -> ValueMechanism` map for the `benefit:ctx:*` family, which must not be enumerated by hand |
