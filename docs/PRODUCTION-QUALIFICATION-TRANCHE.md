# Production economic qualification + PREVENT hardening

> **Disclaimer.** For Research Use Only — Not for Clinical Decision-Making. Research-grade software, not clinically validated. Nothing here is medical advice: take any result to a practicing physician or a certified genetic counselor or clinical geneticist before acting on it. Provided as is and used at your own risk; the author accepts no liability for decisions made from these results (see LICENSE Sections 18–19). See [DISCLAIMER.md](../DISCLAIMER.md) and [LICENSE](../LICENSE) Sections 18–20.

<!-- historical-record -->
> **Historical record**, written 2026-09-11. It describes the program as it was then: paths, line numbers, counts and test results may no longer match the code. For the current program read [`ARCHITECTURE.md`](../ARCHITECTURE.md) and [`docs/reference/PROGRAM_INDEX.md`](../docs/reference/PROGRAM_INDEX.md).

Tranche report. Commits `c94b521` … `d1a90b1`.
Suite at close: **13 failed / 2754 passed / 14 skipped** — the 13 intentionally-red
genomic determinism tests, unchanged.

---

## 1. Starting baseline — verified, and one claim corrected

| claim | verified? |
|---|---|
| private HEAD `a1fd0eef79bd459392d9f6d68f2ee3f320d3b3c7` | **YES** — matched local and remote |
| public repo untouched | **YES** — `main` at `2a335d9`, push URL a disabled placeholder |
| all 8 preserved findings | **YES** — each re-measured (conversion `×0.02586`; `risk_equation` = `evidence_qualified`; endpoint `unresolved`/not bookable; 3 unverified links; `RISK_VERIFIED_ECONOMIC_LINKAGE_UNVERIFIED`; PGx canonical with 0 fallbacks; one warfarin id; no result-level qualification) |
| suite `13 / 2610 / 5` | **NO — measured `13 / 2601 / 14`** |

Nine tests had moved from **passing to skipping**: the 30x WGS benchmark
they need had been deleted. The suite total stayed the same size, so nothing
announced it. Fixed architecturally — see `docs/BENCHMARK-FIXTURES.md`.

---

## 2. `EconomicResultQualification` — design

Built on the **existing** `ResultQualification` family rather than beside it, per
§1's instruction not to assume names blindly. The enum gained one member:
`UNVERIFIED_IMPLEMENTATION`, ranked between `LEGACY_UNQUALIFIED` and
`ASSUMPTION_DRIVEN` — a declared guess is at least visible, while an unchecked
implementation looks identical to a correct one from the inside. Eight levels:

```
0 refused  1 unresolved  2 legacy_unqualified  3 unverified_implementation
4 assumption_driven  5 synthetic  6 partially_supported  7 evidence_qualified
```

New in `econ/economic_result.py`: the **result-level dimensional aggregate**.
Eight dimensions, each separately readable, because collapsing them loses the
actionable part — *which claim to go fix*:

`identity · clinical_state · decision · comparator · health_effect ·
attribution · provenance · survival_evidence`

`survival_evidence` is required only for survival quantities; demanding it of a
cost-only result would report a false gap.

### Typed unestablished reasons (§8)

`DimensionStatus` refuses `established=False` without a **typed** reason. The
five §8 categories stay separate, plus two more:

| reason | meaning | data gap? |
|---|---|---|
| `missing` | nobody supplied it | **yes** |
| `unknown` | supplied as an explicit unknown — somebody looked and could not say | **yes** |
| `out_of_domain` | supplied, valid, outside the fitted range | **no** |
| `invalid_type` | not the kind of thing the field takes | **no** |
| `biologically_impossible` | in range for its type, impossible for a human | **no** |
| `not_modelled` | the concept has no model here at all | no |
| `policy_refusal` | deliberately withheld — a statement about evidence | no |

`is_a_data_gap` is the distinction that changes what a user is told. A supplied,
correct SBP of 225 is not a missing measurement; asking the user to re-measure
would be wrong. Without a typed reason the five would have landed in free-text
`detail` — the free-form-string failure this repository spent three passes
removing from economic dedup.

---

## 3. Derivation rules

**Weakest dimension decides. Never the presence of a value.** Enforced three ways:

| forgery route | blocked by |
|---|---|
| `EconomicResultQualification(status=EVIDENCE_QUALIFIED, …)` | `__post_init__` recomputes and raises `QualificationForged` |
| `dataclasses.replace(q, status=…)` | same — the route a frozen dataclass leaves open |
| omitting a dimension so it reads as satisfied | `EconomicResultGateway.build()` raises `UnqualifiedResult` naming every missing dimension |

There is no `qualification=` or `status=` parameter on the gateway, asserted by
`test_there_is_no_qualification_keyword_on_the_gateway`. `synthetic` cannot be
laundered by `replace` either.

---

## 4. Complete live call graph

`docs/evidence/LIVE-ECON-CALL-GRAPH.md` (474 lines), traced by **callers and
`sys.settrace` execution**, never imports.

**The headline was worse than expected.** Before this tranche:

```
result_qualification.py::            -> NOT EXECUTED (zero calls)
economic_result.py::                 -> NOT EXECUTED (zero calls)
gateway.py::resolve_economic_pathway -> NOT EXECUTED (zero calls)
prevent_chain.py::prevent_chain      -> NOT EXECUTED (zero calls)
```

`econ/gateway.py` — which I had assumed was the gateway to promote — **never
executes in production**. Every one of the eleven result types shows
`GATEWAY USED? NO`.

| result type | qualification before | user visible |
|---|---|---|
| dLY (legacy Markov) | bespoke boolean, hardcoded `False` | YES |
| dLY (canonical engine) | computed, **dropped at the render boundary** | YES |
| dQALY / dCost / NMB (×4) | **nothing** | YES |
| VOI | nothing | YES |
| replacement testing | nothing at any depth; reaches the reader as `991` | YES |
| reproductive | bespoke `display` object — the best in production | YES |
| PGx | only `identity_qualification`, **0 occurrences in the rendered HTML** | YES |
| PREVENT economics | bespoke refusal — the only structural one | refused |
| future / conditional value | no live producer (dead) | NO |

**Two structural findings.** `report.html` (2.3 MB, the PDF source) does **not**
pass through `build_report_payload` — so there are two economics stacks and the
larger one has no schema. And `econ/report_payload.py` + `report/econ_report.py`
(1,672 lines), where `conditional_payoff`, `expected_future`, `replacement` and
`cascade` are actually implemented, are reachable only from tests.

---

## 5. Production gateway status — the chokepoint, wired

The audit's shortest path was `econ/health_economics.py::_econ_record` — the only
point in production that already knows **both** the provenance tier and the
identity state, and whose rows both stacks read. Wired via
`_row_result_qualification`, stamped in the dedup loop on every row:

```
result_qualification, result_bookable, result_qualification_reason,
result_unresolved_dimensions, result_qualification_detail
```

Measured after: **8/8 live rows carry a result-level qualification; all derive to
`UNRESOLVED`; 0 bookable.** Per-dimension:

```
identity           evidence_qualified
clinical_state     evidence_qualified
decision           evidence_qualified
comparator         unresolved   (not_modelled)
attribution        unresolved   (not_modelled)
health_effect      unresolved
provenance         unresolved   (missing)
```

**This is a truthful downgrade, not a regression** — those figures previously
rendered with no result-level statement at all. Two dimensions are honestly
unestablished on this path: no usual-care arm is modeled for curated PGx rows,
and `econ/attribution_v2.py` is never called. It also surfaces the contradiction
the audit found: a row shipping `provenance_tier: "unresolved"` beside
`identity_qualification: "evidence_qualified"` and `confidence: "high"`, with
nothing combining them.

---

## 6. PREVENT domain audit — ten inputs, not three

Read out of `AHAprevent` v1.0.0, every bound carrying its source line
(`econ/prevent_domain.py`). The prior pass recorded **three**; there are **ten**.

| input | rule | source |
|---|---|---|
| age | 30–79 | `:356-361` |
| total cholesterol | 130–320 mg/dL | `:364` |
| HDL-C | 20–100 mg/dL | `:367` |
| SBP | 90–200 mmHg | `:370` |
| **eGFR** | **`> 0`** — *not* the 60/90 knots | `:379` |
| diabetes / smoking / bp_treated / statin | numeric, ∈ {0,1} | `:373,376,382,385` |
| sex | numeric ∈ {0,1}; "F"/"M" also accepted here | `:99` |
| **BMI** | **HF model only — does NOT constrain ASCVD** | `:388` |

Two facts guessing would have got wrong: the eGFR knots are a *functional form*,
not a domain (an eGFR of 15 is in-domain and must be computed), and enforcing
BMI on ASCVD would have refused valid estimates.

**A real bug found:** `prevent_ascvd_10yr` normalized sex with
`(sex or "").upper()[:1]`, so `"Fnord"` became `"F"` and was silently scored as
female. A prefix match on an unrecognized token is a guess wearing a
normalization's clothes.

---

## 7. PREVENT refusal behavior

Out-of-domain **refuses and names the offender**; nothing is clipped,
extrapolated or replaced by a boundary value, because the published source
specifies no such handling.

```
SBP = 225 → None, out_of_domain, "PREVENT was fitted on 90.0-200.0"
```

`prevent_ascvd_10yr_detailed()` returns `(value, DomainCheck)`.
An impossible value (SBP 900) reports `biologically_impossible` and is **not
also** reported as out-of-domain — that would tell a reader to consult the
fitted range for a value no human has. `missing` outranks `out_of_domain` in the
summary while both are still listed individually.

The two tests that previously *recorded* the gap have been flipped. 40 tests in
`tests/unit/test_prevent_domain.py`.

---

## 8. PREVENT transformation parity

Established in the prior tranche and preserved: the repository's own
transformation code reproduces the Supplemental Appendix 4 worked example to
**all six printed decimals** (0.146839) with the paper's `×0.02586`, and misses
in the last digit with `÷38.67`. That test is the only one in the repository
anchored to a number the authors published; it was mutation-checked.

One test-quality fix this tranche:
`test_sbp_is_a_piecewise_spline_with_a_knot_at_110` grepped
`inspect.getsource(risk)` and broke when `risk` became a thin wrapper over the
domain check — the arithmetic had moved one function down and nothing about the
spline had changed. **Fifth** source-text assertion in this repository to measure
the wrong thing. Now asserted behaviorally: opposite slopes either side of the
knot, and continuity at it.

---

## 9. PREVENT downstream chain, and the exact remaining blockers

Eight links, each with status / source / provenance / uncertainty. Verifying the
risk equation moved the weakest link and unblocked nothing — **predicted in
advance, and the prediction held.**

```
risk_equation              evidence_qualified
risk_reclassification      unresolved          <- weakest
intervention_eligibility   unresolved
treatment_effect           partially_supported
absolute_risk_reduction    assumption_driven
qaly_effect                partially_supported
cost_effect                partially_supported
net_monetary_benefit       partially_supported
endpoint: unresolved   bookable: False
```

Named precisely in `docs/evidence/EXTERNAL-EVIDENCE-QUEUE.md` as **P0-7a/b/c**,
each with module, parameter, current source, qualification, downstream effect and
the exact evidence needed:

- **P0-7a `risk_reclassification`** — the load-bearing one. No reclassification
  analysis exists in this repository. If PREVENT moves nobody across a threshold
  they were not already on the right side of, the entire economic arm is worth
  **zero** regardless of the equation. Needs a **decision yield**, not an NRI
  statistic.
- **P0-7b `intervention_eligibility`** — the 7.5% cut is unregistered, so PSA
  cannot see it, and it was reused as a **confidence** label, which does not
  follow. No external evidence needed: a registration and semantics task.
- **P0-7c `absolute_risk_reduction`** — assumes relative and absolute scales
  compose. The most dangerous of the three because it produces a number and
  therefore looks computed.

PREVENT ΔQALY / ΔCost / NMB remain **withheld**.

---

## 10. PSA / tornado reachability — a two-layer freeze

`docs/evidence/PSA-REACHABILITY.md`. Required pattern honored: *perturb
parameter → result changes*, not *parameter exists*.

`calculate_npv` declared `rate: float = DISCOUNT_RATE`. Python evaluates default
arguments **once, at definition time**, so `0.03` was baked into
`__defaults__ = (False, 3, 0.03)`:

| attempt | result |
|---|---|
| `ep.overridden({"discount_rate": 0.30})` | −559.95 — **unchanged** |
| patch `he.DISCOUNT_RATE = 0.30` | −559.95 — **unchanged** |
| `calculate_npv(…, rate=0.30)` | −910.72 — **moved 63%** |

The arithmetic *was* rate-sensitive and the PSA was blind anyway. `npv_3year` is
rendered to the user. **Fixing only the module constant would not have worked** —
a lazy accessor still loses to a default argument bound at `def` time.

After the sentinel fix, on booked user-visible rows: `npv_3year`
−559.96 → **−910.73**, `payback_months` 183 → **288**. Direction asserted too, so
a sign error cannot pass.

**My first scan reported 2 frozen defaults; the real number is 19.** A
`{value: key}` dict silently drops collisions and `0.03` maps to both
`discount_rate` and `penetrance_celiac_given_dq`, so 17 were lost. Kept as
`{value: [keys]}` it is 19, with a floor test so the bug cannot return quietly.

---

## 11. Frozen module-level copies

16, after requiring **semantic name overlap** as well as a value match — a value
match alone is not evidence (`CLINIC_REVENUE_MONTHLY = 500.0` coincides with
`cost_statin_10yr` and means nothing).

`discount_rate` ×7 · `wtp_per_qaly` ×4 · `horizon_years_personal` ×2 ·
`cost_partner_carrier_panel` · `cost_genetic_counseling` ·
`marginal_cost_fraction`.

**Fixed: 2** (`calculate_npv`, `calculate_payback_months` — the ones feeding a
rendered row). **Not fixed: 17, and not claimed to be.** Several are legitimately
caller-supplied. Each needs the same per-function measurement: *does a booked,
user-visible figure move when the registry moves?*

---

## 12. Dual-run and reconciliation

`econ/dual_run.py`. Three modes (`legacy` / `qualified` / `dual`),
`payload_version: "economics_v2"`, and the legacy headline **unchanged by
default**.

Measured: legacy total `1244.0` (unchanged), qualified total `0` (0 bookable),
`headline_changed: False`, **0 defects**, categories
`{unresolved_evidence: 6, duplicate_eliminated: 2}`.

Eight difference categories, and **only two are defects** —
`legacy_over_attribution` and `bug`. Treating every legacy/qualified gap as a bug
would make the reconciliation useless as a triage tool. The classifier's ordering
is the policy: `BUG` is unreachable while any other category applies, asserted by
a reachability test.

---

## 13. Rendering — the distinction is visible

The economics table's last column rendered `confidence` alone — the bespoke
"high"/"moderate" string the audit found beside `provenance_tier: "unresolved"`
and *"carries no citation"*. A reader saw **"high"**.

Now the derived qualification leads, looked up from `DISPLAY_LABEL` and never
inferred from a field name or from the presence of a value, with the binding
reason as a tooltip and ROI confidence kept beneath it — the two say different
things and conflating them was the defect. Verified in rendered HTML:
`UNRESOLVED` present, `comparator` present, `ROI confidence` present. A distinct
CSS class per status, so the distinction is not rendered in identical gray.

---

## 14. Qualified coverage funnel

Each stage a separate numerator, never collapsed:

```
findings_interpreted 8
  identity_established        8
  clinical_state_established  8
  decision_established        8
  comparator_established      0
  health_effect_established   0
  attribution_established     0
  provenance_established      0
evidence_qualified_economics  0
fully_qualified_coverage      0.0
```

`fully_qualified_coverage` counts **only** `EVIDENCE_QUALIFIED`. A negative
control proves 0.0 is a measurement rather than a stuck value. The
interpretation rule travels with the number: *a low figure does not mean a
low-risk genome.*

---

## 15. Benchmark fixtures (the baseline discrepancy, fixed properly)

`docs/BENCHMARK-FIXTURES.md`. Resolution: explicit `path=` →
`$GENOMELENS_BENCHMARK_DIR` → `benchmarks/fixtures/`, **then stop**. No
filesystem search — enforced by construction, since `_load()` rejects any
`expected_filename` that is not a bare filename. Metadata tracked in
`data_manifests/`; payload in the already-ignored `benchmarks/` tree with **zero
new un-ignore rules**. Checksums are the ones already recorded in the run
manifest. Size checked always, sha256 under 32 MB; a mismatch never resolves to
`AVAILABLE`.

**Carried forward: the WGS file's public status is operator-attested and not
verifiable in-file.** A full header scan found zero public-cohort identifiers;
*"PGP appears only in the filename, not in the file."* Its per-locus
tests are withheld from this release. No installer ships: neither benchmark has both
a documented public URL and a published checksum.

---

## 16. Preserved without change

Benefit-identity invariant (`benefit_id → one mechanism → one arm → one
beneficiary`, contradictions fail at construction); display-string identity
eliminated from the economic surfaces (**0 fallbacks**); the 784-id
classification (13 economic, all declaring a mechanism; 750 enumerated
context×state keys; 150 states that cannot denote a benefit — **not** forced into
the contract); modifier saturation as *algebraic determination*, tests passing.

**Multimodal benchmark re-run.** Non-monotonic preserved: 1 increase, 1 decrease,
4 neutral, contains a reduction **and** a retraction. More data does not
mechanically increase value. `bookable=False` now appears on the PGx payoff.

---

## 17. What I did NOT do

Stated plainly rather than implied:

- **§3 result-level qualification covers the PGx surface only.** dLY, dQALY,
  dCost, NMB (×4), VOI, replacement-testing and reproductive values still carry
  no result-level qualification. They are user-visible. This is the largest
  remaining gap and `econ/dual_run.py` is the mechanism for closing it.
- **§4 no single production gateway exists.** `econ/gateway.py` is dead; the
  chokepoint I wired is `_econ_record`'s dedup loop. The second chokepoint the
  audit says must be *created* — `build_html_report` consuming the payload — is
  not built, so five blockers in `report/renderers.py` remain unreachable by any
  payload-side fix, including the PDF-blocking gate at `report/validate.py:897`.
- **§13 the canonical payload is not migrated.** Rows carry the new fields;
  `report/payload.py` does not yet emit `payload_version`.
- **§19 rendering covers `build_economics_html` only** — not `findings_first.py`
  and not the dLY renderer that drops a qualification production already computes.
- **17 of 19 default-arg parameter freezes remain**, recorded not fixed.

One process note: a `git add -A` while the audit agent was writing swept its
in-progress file into `7d4bb10`, whose message describes something else. Content
is correct; history stands (no rewriting). Targeted `git add` from then on.

<!-- SPDX-FileCopyrightText: 2026 Conall R. Aque -->
<!-- SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0 -->
<!-- Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19). -->
