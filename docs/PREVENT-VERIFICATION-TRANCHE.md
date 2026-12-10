# PREVENT primary-source verification + live identity promotion

> **Disclaimer.** For Research Use Only — Not for Clinical Decision-Making. Research-grade software, not clinically validated. Nothing here is medical advice: take any result to a practicing physician or a certified genetic counselor or clinical geneticist before acting on it. Provided as is and used at your own risk; the author accepts no liability for decisions made from these results (see LICENSE Sections 18–19). See [DISCLAIMER.md](../DISCLAIMER.md) and [LICENSE](../LICENSE) Sections 18–20.

<!-- historical-record -->
> **Historical record**, written 2026-09-11. It describes the program as it was then: paths, line numbers, counts and test results may no longer match the code. For the current program read [`ARCHITECTURE.md`](../ARCHITECTURE.md) and [`docs/reference/PROGRAM_INDEX.md`](../docs/reference/PROGRAM_INDEX.md).

Tranche report. Commits `73dbf97`, `3f19d82`, `e1bb30f`, `6671fd0`, building on
`5e3c07e`, `479faf1`, `fa8c6e0`, `e4fe450`.

Suite at close: **13 failed, 2608 passed, 5 skipped**. The 13 are the
intentionally-red genomic determinism tests, unchanged in number and identity
from the start of the tranche.

---

## The two headline results

**1. PREVENT's risk equation is verified against its primary source.** All 40
coefficients match Supplemental Table S12.A of Khan SS et al., *Circulation*
2024;149:430–449 by exact float equality, zero mismatches. The repository's own
transformation code reproduces the worked example in Supplemental Appendix 4 to
**every printed digit**. One real discrepancy was found and fixed.

**2. That verified nothing downstream, exactly as the chain predicted.** Before
verification, `econ/prevent_chain.py` named three links that would remain
unverified even after PREVENT was verified. After promoting the risk equation,
those three are precisely the ones still blocking, and the endpoint is still
not bookable. The prediction held without modification.

---

## Deliverables

### 1. Coefficient verification table — 40/40, primary source

Full table, per-term, both sexes, with sheet row and column for each value:
`docs/evidence/PREVENT-PRIMARY-SOURCE.md` Part 2.

Retrieved by: PubMed → PMC ID → the publisher's supplemental workbook
(`Table S12A base 10yr`, columns D = ASCVD Women, E = ASCVD Men). Independently
corroborated by Supplemental Appendix 4, which prints the same equations in
closed algebraic form, and by the authors' own `AHAprevent` v1.0.0 R package
(DESCRIPTION names Khan, Petito, Huang, Krishnan).

Not taken on the subagent's word. Re-verified from a freshly downloaded copy
(`shasum -a 256 = 25d10e0c…e74f`, 177,212 B), keyed by **the sheet's own row
labels** rather than the agent's row numbers, compared with
`float(a) == float(b)`. Column identity read from rows 2–3 rather than assumed.
Method and results: Part 8 of the same document.

**Not obtained:** the publisher-hosted copy of the supplement. PMC serves a
proof-of-work bot challenge on the direct download path; it was not solved,
because solving it is bot-detection circumvention. The workbook used is a
vendored copy in a third-party repository, authenticated four ways — embedded
`docProps/core.xml` naming PREVENT co-author Shoshana Ballew with a
pre-publication editing history (created 2023-08-10, printed 2023-11-03), sheet
structure matching the captions the paper cites by number, agreement with the
authors' own R package, and agreement with four reimplementations of unrelated
lineage. That is strong, and it is not the same as opening the publisher's own
file. Stated as a residual gap, closable by a human in one click.

### 2. Source independence, graded

The question that decides whether any of this counts: the repository's
coefficients came from `preventr`, so a `preventr`-derived source corroborates
nothing. Every source retrieved is graded for independence in
`PREVENT-PRIMARY-SOURCE.md` Part 5. Two implementations that self-declare
`preventr` as their coefficient source (`mazieri/calculadora_aha`,
`polascin/nefro`) are listed and **excluded from the count**.

### 3. The monotonicity findings — faithful, not errors

Both behaviors are **properties of the published equation**, derivable from
the coefficients themselves:

* **Age protective on 5.2% of a 15,360-profile grid.** PREVENT carries six
  negative age×risk-factor interactions. On the audit's adverse female profile
  they sum to **−0.826** against a main age effect of **+0.720**, for a net age
  slope of **−0.10605**. Age is harmful on clean profiles and protective only
  on adverse ones — which is the discriminator between an interaction structure
  and a wrong sign.
* **Statin raising the estimate.** The sign flips at exactly
  `−statin / statinNonHdlC` = **162.5 mg/dL** non-HDL-C (F) and **164.6** (M),
  matching the ~163 the audit found empirically. The `statin` term is
  observational: it marks a treated high-baseline patient, not a treatment
  effect.

Both pinned in `tests/unit/test_prevent_structure.py`. Splines verified
continuous at both knots.

### 4. The one discrepancy, found and fixed

The mg/dL→mmol/L constant. The repository divided by `38.67`; the paper's
Appendix 4 footnote and the authors' `AHA_prevent_equations.R:35` both multiply
by `0.02586` (`1/0.02586 = 38.66976`). `38.67` appears **zero times** in the
supplement.

Relative error 6.2×10⁻⁶; worst measured impact **1.1×10⁻⁴ percentage points**.
Clinically nil — and enough to miss the published worked example in its last
printed digit:

| conversion factor | worked-example result | published |
|---|---|---|
| `× 0.02586` | **0.146839** | 0.146839 ✓ |
| `÷ 38.67` | 0.146840 | ✗ |

`wellness/bloodwork.py` now multiplies by `0.02586`. The case for the change is
not that anyone was harmed; it is that the paper prints a number and the
repository can now hit it exactly.

`_UNIT_CONV` at `wellness/bloodwork.py:163-165` also carries `38.67`, for three
display conversions. **Deliberately left alone** — it is not the equation.

### 5. The worked example is now the regression oracle

`tests/unit/test_prevent_primary_source.py::test_the_published_worked_example_reproduces`
is the only test in the repository anchored to a number the authors published
rather than to the repository's own behavior. It exercises centring, both
splines, both unit conversions, every interaction, the logistic link and the
×100 in one assertion.

Mutation-checked: reverting the constant fails it and one other. The
coefficient-parity test is labeled in its own docstring as a **change
detector**, not an independent derivation — it compares two transcriptions of
one table, and its job is to make an edit impossible to make silently.

### 6. Risk validity separated from economic validity

`PREVENT_EVIDENCE_STATE` changed from `"UNVERIFIED_IMPLEMENTATION"` to
`"RISK_VERIFIED_ECONOMIC_LINKAGE_UNVERIFIED"`. **Monetization stays withheld**,
and the reason it states is now the true one. The old reason told a reader to go
verify coefficients against Khan et al. — work that is now done, and that does
not lift the gate.

`tests/unit/test_prevent_gating.py::test_the_reason_names_the_verification_that_would_lift_the_gate`
now asserts the phrase `"third-party package"` is **absent** and that the three
live blockers are named.

### 7. The chain, re-measured after promotion

```
risk_equation              evidence_qualified   <- was refused
risk_reclassification      unresolved           <- now the weakest link
intervention_eligibility   unresolved
treatment_effect           partially_supported
absolute_risk_reduction    assumption_driven
qaly_effect                partially_supported
cost_effect                partially_supported
net_monetary_benefit       partially_supported

endpoint: unresolved   bookable: False   unverified links: 3 (was 4)
```

The three still-unverified links are unverified for reasons independent of the
coefficients: no reclassification analysis exists in this repository, the 7.5%
threshold is unregistered, and composing a relative risk reduction onto an
absolute risk is an assumption.

This is the strongest available evidence that separating the eight links was
worth doing rather than decorative. A chain that collapsed them into "blocked
upstream" would now be reporting the dollars as unblocked.

### 8. Live identity promotion — completed on the PGx surface

Measured before: **2 of 7** live rows canonical, **5** keying on a rendered
label. Measured after: **6 of 6 canonical, 0 display-string fallbacks.**

Five secondary benefit ids were declared for the `PGX_ECONOMICS` genes that have
no `DrugGenePathway` (`econ/pgx_pathways.py::SECONDARY_BENEFIT_IDS`). Building
full pathways for them would have required `p_event_given_exposure`,
`relative_risk_reduction` and `qaly_loss_per_event` — clinical effect sizes this
tranche is not permitted to introduce. **An identity is not an effect size:**
naming the decision a finding informs asserts nothing about how well the
intervention works.

### 9. A real double-book, found and collapsed

The row count went **7 → 6**. CYP2C9 and VKORC1 are one warfarin dosing
decision; each was keying on its own rendered label — `"CYP2C9 Poor Metabolizer
(warfarin)"` and `"VKORC1 Poor Metabolizer (warfarin)"` — and both survived the
dedup as separate benefits. They now share `benefit:pgx:warfarin_dosing`.

Keying the new ids on the **gene** would have encoded that double-book
permanently. Keying them on the **decision** is what `DRUG_GENE_PATHWAYS`
already does for TPMT and NUDT15.

Honest limit on this claim: the de-duplication is measured as a **row count**,
not as a dollar delta. Through this entry point the rows carry no monetary
value, so no figure moved that could be quoted.

### 10. The display-string fallback is no longer reachable from production

It still exists and still downgrades — it is the guard for the next undeclared
producer. But no live PGx producer reaches it:
`test_no_live_pgx_producer_reaches_the_fallback` asserts that every gene
`PGX_ECONOMICS` prices resolves to a declared id and that the fallback count is
zero across the full gene set.

Three tests that used SLCO1B1 as their "undeclared" example now **force** the
branch with a monkeypatch, and say so in their docstrings. What is being tested
is the counting, not whether today's fixture happens to be undeclared.

### 11. All 784 benefit ids classified — and deliberately not converted

`docs/evidence/BENEFIT-ID-CLASSIFICATION.md`, reproducible via
`python3 -m tools.classify_benefit_ids`, pinned by
`tests/unit/test_benefit_id_classification.py`.

| | |
|---|---|
| census | **798** (superset of the audit's 784: the combinatorial family is enumerated exhaustively and the `decision:*` aliases are included) |
| one enumerated family | **750** = 50 clinical contexts × 15 clinical states, `benefit:{context}:{state}` |
| cannot be economic by construction | **150** — `not_observed`, `identity_blocked`, `uncertain` |
| test-only | 25 |
| analysis-tool only | 1 |
| aliases | 9 → 4 decisions |
| **actually economic** | **13** |
| **of those, undeclared** | **0** |

The brief said not to force all 784 into the mechanism system. They should not
be: 750 are **finding identity keys**, and giving the 150 an economic mechanism
would assert that this repository can price the absence of a finding. The
mechanism system's real coverage of its real obligation is **13 of 13**. The
"762 undeclared" figure was measuring a population the contract was never meant
to govern.

### 12. The classification nearly passed vacuously, and was caught

First run reported `economic: 0, undeclared: 0` — a clean bill of health
produced by introspection that found nothing, because it guessed attribute
names (`pgx.pathways`, `PATHWAY_SPECS`) that do not exist. Second correction:
it called any id outside `tests/` `live_production`, promoting an
analysis-tool-only id into the live surface.

`econ_surfaces()` now **raises** on an empty result, and
`test_the_economic_surface_scan_finds_something` asserts a floor with a
non-empty mechanism on each. This repository has hit the same failure before,
when a state-collapse audit passed because `dir()` on an `Enum` returns only
member names. A classifier that cannot fail is not a classifier.

### 13. Fixed published coefficients vs. parameters that must vary

`tests/unit/test_registry_sensitivity.py`. The distinction the brief asked for:

* **Must vary.** `statin_rrr_primary`, `coi_mace`, `qaly_loss_mace` — estimates
  with intervals. Each accessor is verified reachable by `ep.overridden`, which
  is what the PSA (`econ/decision.py:79`) and the tornado (`:218`) use. An
  accessor an override cannot reach is invisible to both.
* **Must not vary.** The 40 PREVENT coefficients. Perturbing one would not widen
  an interval; it would silently evaluate a **different equation** than the one
  Khan et al. published. Asserted absent from the registry, by key and by value
  collision.
* **The honest half.** Excluding them means their sampling uncertainty is
  nowhere. No published standard errors were retrieved. The chain link says so
  rather than implying a verified equation is a certain one, and a test asserts
  the link says it.

### 14. Two more frozen copies of registered parameters, removed

`econ/lipid_pathways.py` carried `STATIN_RRR = 0.27` and
`MACE_COST = 85_000.0` — literals sitting next to `_SOURCE` strings naming the
very registry keys they had been copied out of. Nothing consumed them yet, which
is the only reason this was not a live defect: the identical pattern in
`health_economics.py` **did** book money, and zeroing `statin_rrr_primary` left
the figure unchanged at $3,895.76.

Now `statin_rrr()` and `mace_cost()`, reading lazily — a module-level read would
freeze the value at import time and reintroduce the bug with extra steps.

### 15. Cross-surface uniqueness re-checked for the new ids

A shared id removes a double-book only if no other surface names the same
decision differently. The earlier measurement — ledger ids ∩ health_economics
ids = empty — predated these five declarations, so it was re-run against them:
intersection **empty**, and `warfarin` appears under exactly one benefit id
repo-wide. Pinned by
`test_the_new_ids_are_not_emitted_by_a_second_surface` and
`test_the_warfarin_decision_has_exactly_one_id`, so the check does not have to
be remembered next time.

The test oracle's own column was also verified rather than assumed: S12.A
column B (Total CVD, Women), all 20 terms by exact float equality, zero
mismatches. The worked example is therefore not resting on an unchecked
transcription.

### 16. No new clinical effect sizes

No new PMIDs, no new hazard ratios, no guessed effect sizes. The only numeric
constant changed is a **unit conversion** the paper prints (`0.02586`). The five
new benefit ids are identities, not effects. Where evidence is required and
absent, it is queued with the exact source needed:
`docs/evidence/EXTERNAL-EVIDENCE-QUEUE.md`, where **P0-1 is now closed** and
**P0-6** is new — the PREVENT input-domain guards.

---

## The five questions

**1. Is the AHA PREVENT implementation now independently validated against its
primary source? — YES.**

40 of 40 coefficients, exact float equality, zero mismatches, against the
publisher's own supplemental Table S12.A; corroborated by Appendix 4's
algebraic form and the authors' own R package; the published worked example
reproduced to every printed digit by the repository's own code. Verified twice,
the second time from a fresh download keyed on the sheet's row labels.

The one qualifier worth stating plainly: the workbook came from a vendored
mirror, not from `ahajournals.org`. It is authenticated four ways and I judge it
genuine. A human can close that last gap in one click.

**2. Are the two monotonicity behaviors faithful to the published equation, or
coding errors? — FAITHFUL. Both.**

Derived arithmetically from the published coefficients, not argued from
plausibility. The statin flip point is exactly `−statin / statinNonHdlC`; the
age slope on the adverse profile is exactly +0.720 − 0.826 = −0.106. Age is
protective *only* on adverse profiles, which a sign error would not produce.
"Mis-transcribed" is off the table of live explanations.

**3. Is PREVENT reconnected to the registry so PSA, tornado and scenario
analysis can see it? — PARTIALLY.**

The three economic parameters are registry-live and override-reachable, tested.
Two more frozen copies were found and removed in `lipid_pathways.py`. But
**PREVENT economics are withheld, so there is no booked PREVENT result for a
perturbation to move.** The sensitivity requirement is satisfied at the
parameter layer and is vacuous at the booking layer, by design — and it will
stay vacuous until the chain's three unverified links are resolved. Reporting
this as YES would overstate it.

**4. Does live production dedup now route through the canonical identity
contract, with the display-string fallback removed from authority? — YES on the
PGx surface; the fallback is retained as a guard and is unreachable from it.**

6 of 6 live rows canonical, 0 fallbacks, measured across the full
`PGX_ECONOMICS` gene set. The fallback no longer has authority: it stamps
`legacy_display_string` / `legacy_unqualified` and the row is not bookable as a
distinct benefit. A genuine double-book was collapsed on the way.

Scope limit: this is measured on the PGx producer, which is the surface the
live report path reaches. The 600 `display_only` combinatorial ids have no
declared mechanism and should not get one; what they lack is a **type** that
forbids an economic surface from ever keying on them. That is true by
construction today and unenforced.

**5. Is result qualification now emitted by production for every economic
result? — NO.**

Measured, not estimated. Production emits `identity_qualification` **per row**
and nothing at the result level: `[k for k in res if "qualif" in k]` is empty,
and no `ResultQualification` object appears anywhere in the payload. The
seven-level machinery, the weakest-link derivation and the identity ceiling all
exist and are tested; production consults exactly one dimension of it and emits
a string.

This is the largest remaining gap in the tranche and it should not be read as
fixed because PREVENT was verified. The two are orthogonal.

---

## What a reader must not conclude

**"PREVENT is verified" does not mean "PREVENT economics are usable."** The risk
equation is verified. The chain from that percentage to a dollar has three
unverified links, the endpoint is `unresolved`, and monetization is withheld.
Everything in `PREVENT-AUDIT.md` Part 3 stands in full.

**Open, and named:** the publisher-hosted supplement (one click); the
input-domain guards for TC/HDL-C/SBP, deliberately not bundled with a unit fix
because they change live output from a number to a refusal (P0-6);
result-level qualification emission; a type that forbids economic keying on
the 600 display-only ids.

<!-- SPDX-FileCopyrightText: 2026 Conall R. Aque -->
<!-- SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0 -->
<!-- Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19). -->
