# LIVE PRODUCTION CALL GRAPH FOR ECONOMIC RESULTS

> **Disclaimer.** For Research Use Only — Not for Clinical Decision-Making. Research-grade software, not clinically validated. Nothing here is medical advice: take any result to a practicing physician or a certified genetic counselor or clinical geneticist before acting on it. Provided as is and used at your own risk; the author accepts no liability for decisions made from these results (see LICENSE Sections 18–19). See [DISCLAIMER.md](../../DISCLAIMER.md) and [LICENSE](../../LICENSE) Sections 18–20.

<!-- historical-record -->
> **Evidence record**, written 2026-09-11. The code cites it as the source of a value or a rule, so its findings stand; its paths, line numbers, counts and test results describe the program as it was then. For the current program read [`ARCHITECTURE.md`](../../ARCHITECTURE.md) and [`docs/reference/PROGRAM_INDEX.md`](../../docs/reference/PROGRAM_INDEX.md).

Audit date: 2026-09-11. Method: callers + execution, never imports.
Every claim below is traceable to a `file:line` I opened and re-read, or to an
observed execution result from a synthetic-input probe.

**AUDIT BASIS — the tree moved underneath this audit.** It began at `3bc5f22`
and three commits landed while it ran (`c94b521`, `878dd2d`, `7d4bb10`),
touching 11 files including two that are central here. So:

- `econ/economic_result.py` (469 lines) was **committed during this audit**, in
  `c94b521` "derive result level economic qualification from eight dimensions".
  Where this document says it has zero production consumers, that is a
  measurement of *now*, not an accusation of neglect: it is hours old. Read
  every "not wired in" below as "not yet wired in".
- `econ/result_qualification.py` was modified in the same commit — it gained an
  `UNVERIFIED_IMPLEMENTATION` member and re-ranked `_RANK` from 6 levels to 7.
  All line citations into it were re-verified against the post-commit file.
- `econ/prevent_domain.py` (251 lines) is also new, and it is the one new
  qualification surface that **is** wired in: `wellness/bloodwork.py:1202-1203`
  calls `econ.prevent_domain.check_domain`. It gates the PREVENT *risk input*
  rather than an economic result, so it adds no row to the table below, but it
  means the PREVENT chain now has live gating at both ends — domain check at the
  input, policy refusal at the monetization step.

The execution traces below were captured against the tree as it stood when each
probe ran. The static citations are all verified against the current worktree.

## THE HEADLINE, STATED FIRST

**`econ/result_qualification.py` has ZERO production consumers, and so does
`econ/economic_result.py`.** Not "few". Zero. Both modules are imported by
exactly one thing each, and in one case that thing is itself dead:

- `econ/result_qualification.py` is imported by `econ/prevent_chain.py:34-35`
  and by tests. Nothing else in the repository imports it.
- `econ/prevent_chain.py:145 prevent_chain()` has **no production caller**. Its
  only callers are `tests/unit/test_prevent_chain.py:21,27,33,48,84,142` and
  `tests/unit/test_registry_sensitivity.py:110-111`. Two files mention it in
  prose only (`econ/health_economics.py:3195,3553`).
- `econ/economic_result.py` — which contains `EconomicResultGateway.build()`,
  the eight-dimension `Dimension` enum and the module docstring declaring
  itself "the one constructor" — is imported by exactly
  `tests/unit/test_economic_result_qualification.py:15`. Nothing else.

So the transitive consumer count of `ResultQualification` in production is
**zero**, and the `QualifiedResult` dataclass is never constructed on any path a
user's output travels.

Observed, not inferred. Executing the real chain
(`analyze_health_economics` → `analyze_value_of_information` →
`analyze_personal_economics` → `build_report_payload` → `render_findings_first`)
under `sys.settrace` with a `/econ/|/report/` filename filter:

```
result_qualification.py::   -> NOT EXECUTED (zero calls)
economic_result.py::        -> NOT EXECUTED (zero calls)
prevent_chain.py::prevent_chain -> NOT EXECUTED (zero calls)
gateway.py::resolve_economic_pathway -> NOT EXECUTED (zero calls)
gateway.py::resolve_all     -> NOT EXECUTED (zero calls)
```

And the exact check that `econ/economic_result.py:9-10` says it exists to fix
still returns the same empty list it did before that module was written:

```
economics_result   top-level 'qualif' keys -> ZERO — []
voi_result         top-level 'qualif' keys -> ZERO — []
personal_econ      top-level 'qualif' keys -> ZERO — []
payload_json       top-level 'qualif' keys -> ZERO — []
```

`econ/economic_result.py` was written to close that gap and is not yet wired in
(see AUDIT BASIS — it is hours old). The gap it names is therefore still open,
and closing it is wiring work, not design work.

## THE TWO USER-VISIBLE ARTIFACT STACKS, AND WHICH ONE IS LIVE

`pipeline.py` renders economics through **two independent stacks**, and they do
not share a qualification story because only one of them has a schema at all.

| Artifact | Entry point | Goes through `report/payload.py`? |
|---|---|---|
| `report.html` (2.3 MB — the main report, and the PDF source) | `pipeline.py:1805` → `report/renderers.py:6218 build_html_report` | **NO** |
| `economics-findings-first.html` | `pipeline.py:2239` → `report/findings_first.py:1661` | YES (`pipeline.py:1955`) |
| `economics-payload.json` | `pipeline.py:2216,2235` | YES, plus a bypass (below) |
| `economic_analysis.html` / `economics.html` | `pipeline.py:2258`, `pipeline.py:2266` | **NO** |

Observed: executing `build_html_report` with synthetic input produced 100,299
bytes of HTML and the trace reported

```
### DID the payload builder run inside the main report?
NO — report.html never touches report/payload.py
```

The econ renderers that **did** execute inside the live main report:

```
report/renderers.py::build_economics_html          (called at renderers.py:6797)
report/renderers.py::build_voi_html                (called at renderers.py:6758)
report/renderers.py::build_separate_arms_html      (called at renderers.py:6795)
report/renderers.py::_render_pooled_economics      (called at renderers.py:3311)
report/renderers.py::_build_personalized_voi_html  (called at renderers.py:3656)
```

Qualification vocabulary in the two rendered artifacts, counted on the
observed HTML strings:

| term | `report.html` | `economics-findings-first.html` |
|---|---|---|
| `qualification` | 0 | 0 |
| `evidence_qualified` | 0 | 0 |
| `legacy_unqualified` | 0 | 0 |
| `assumption_driven` | 0 | 0 |
| `identity_qualification` | 0 | 0 |
| `provenance_tier` | 0 | 0 |
| `unresolved` | 0 | 0 |
| `not genome-attributable` | **1** | 0 |

That single hit is prose in a renderer label, `report/renderers.py:3543`.
It is the only qualification statement that reaches a reader of `report.html`,
and it is a string literal in an f-string table cell.

## THE TABLE

`GATEWAY USED?` = did `econ/gateway.py::resolve_economic_pathway` /
`resolve_all` execute on this path? `QUALIFICATION EMITTED?` uses the three
requested codes: **(a)** result-level qualification object/string,
**(b)** only `identity_qualification`, **(c)** nothing.

| RESULT TYPE | LIVE CALLER (file:line) | GATEWAY USED? | QUALIFICATION EMITTED? | USER VISIBLE? |
|---|---|---|---|---|
| **dLY** (legacy structural) | `econ/markov.py:277 markov_cost_effectiveness` → `report/payload.py:1201` → `report/renderers.py:3545` | NO (observed zero) | **(a) bespoke boolean**, not `ResultQualification`: `life_years_evidence_qualified: False` hardcoded at `econ/markov.py:215,277` + `life_years_basis` + `incremental_life_years_caveat` | **YES** — rendered `+0.322` at `report/renderers.py:3545` in `report.html`. Qualified only by the prose label at `:3543`. Not rendered by `findings_first.py` (grep for `life_years` there: zero hits). |
| **dLY** (canonical engine) | `econ/engine.py:976-983 incremental_analysis` → `econ/value_of_information.py:1736-1743` (`_pooled["structural"]`) → `report/renderers.py:3311` → `report/renderers.py:2895` | NO | **(a) computed boolean + a caveat string**: `qualified = act.evidence_qualified and base.evidence_qualified` at `econ/engine.py:976`, from `econ/survival_evidence.py::evidence_qualified` (observed 78 calls) | **YES, and its qualification is DROPPED at the render boundary.** Observed end-to-end — see blocker 1. Producer row carries `life_years_gained=0.0759`, `life_years_evidence_qualified=False` **and** a `life_years_caveat` naming the defect; the live renderer emitted `0.076` and none of the three. |
| **dQALY** | `report/payload.py:755 ReferenceCase(incremental_qalys=…)` from `voi_result["pooled_economics"]["cea"]["incremental_qaly"]` | NO | **(c) nothing** — payload census found `binding_input: ZERO`, `bookable: ZERO`, `refused: ZERO` | **YES** — `report/findings_first.py:578-579` |
| **dCost** | `report/payload.py:754 ReferenceCase(incremental_cost=…)` | NO | **(c) nothing** | **YES** — `report/findings_first.py:583-584` |
| **NMB** (deterministic reference case) | `report/payload.py:759 nmb=_f(cea.get("inmb"))` | NO | **(c) nothing** | **YES** — `report/findings_first.py:589` (`fmt.money(r.nmb)`). Observed value `-300.0`. |
| **NMB** (probabilistic) | `Uncertainty.psa_mean_nmb`, `report/payload.py` (`psa` block) | NO | **(c) nothing** | **YES** — `report/findings_first.py:538-540` (CI band) |
| **NMB** (legacy Markov cross-check) | `econ/markov.py` `nmb_at_wtp` → `report/renderers.py:3548` | NO | **(c) nothing** for the NMB specifically — the `life_years_*` markers cover LY only | **YES** — `report/renderers.py:3548` in `report.html` |
| **NMB** (per-finding rows) | `econ/value_of_information.py` `nmb_rows` → `report/renderers.py:3252-3256` | NO | **(c) nothing** | **YES** — `report/renderers.py:3256` |
| **VOI** | `pipeline.py:1594 analyze_value_of_information` → `report/payload.py` `TestingDecision` | NO | **(c) nothing.** Observed `testing_decision` keys carry `observed_basis` / `prospective_basis` (an *analysis basis*, i.e. which population the number describes) and a `caveat` string — neither is an evidence qualification. | **YES** — `report/renderers.py:6758 build_voi_html` into `report.html`, plus the payload `testing_decision` block |
| **Replacement testing value** | `econ/test_substitution.py:101 substitution_value`, called at `pipeline.py:1367` / `pipeline.py:1378` | NO | **(c) nothing.** Observed top-level keys: `basis, callset_usd, clfs_effective, conditional_on_indication, n_tests, note, read_level_usd, tests, total_usd`. Recursive scan for `qualif`/`bookable`/`refused`/`binding_input`: **ZERO anywhere**. | **YES, twice.** Rendered at `report/renderers.py:5611` — observed: `total_usd = 990.6` appears as the string `991` in the generated `report.html`. Also logged to the terminal at `pipeline.py:1382`. Also written to `economics-payload.json` at `pipeline.py:2233` (persisted by `pipeline.py:2235`). |
| **Reproductive value** | `econ/reproductive_value.py:302 value_carrier_findings`, called at `pipeline.py:1366`/~1430 | NO | **(a) bespoke, and the best in production.** `pipeline.py:1475-1488` builds a `display` object carrying `reference_case: None`, `reference_case_status: "not_defensible"`, `qaly_evidence_tier: "exploratory"`, `upper_basis: "current-treatment/list-price"`, `show_legacy_value: False`. Not a `ResultQualification`. The *function's own* return carries nothing: recursive scan of `value_carrier_findings` output for qualification keys → **ZERO**. | **YES** — observed: `report/renderers.py:5561` rendered `$2,464–$60,948` and the word `exploratory` was present in the HTML. The superseded point estimate `total_nmb = 59,346.96` was correctly *not* rendered (`report/renderers.py:5441-5455` refuses the fallback). |
| **PGx value** | `econ/health_economics.py:2797 _pgx_findings` → `_econ_record` → `report/renderers.py:6797 build_economics_html` | NO | **(b) only `identity_qualification`** — stamped at `econ/health_economics.py:2865` / `:2868`. **Dropped before the reader:** `identity_qualification`, `identity_state` and `provenance_tier` each appear **0 times** in the observed `report.html` *and* in the observed `findings-first.html`. | **YES** — `report/renderers.py:5848-5856`, and `report/findings_first.py` pages 2/3/7/8 |
| **PREVENT-derived economic value** | `econ/health_economics.py:3521-3554` inside `analyze_personal_economics` | NO | **(a) bespoke refusal** — `withheld_by_policy: True`, `evidence_state: PREVENT_EVIDENCE_STATE`, plus a `reason` string naming three unevidenced links. This is the only *refusal* in production, and it is a dict literal, not `result_qualification.refused()`. | **Refused, so no dollar figure is visible.** The risk *percentage* is still shown (`analyze.py:1060-1062`). This row is the one place the repo's own policy is enforced structurally. |
| **Future / option value** | **NONE — no live producer.** `econ/value_mechanism.py:174 FutureOptionValue` is referenced only by its own class definition and `tests/unit/test_whole_genome_modalities.py:27,567`. `expected_future` exists only in `econ/report_payload.py:54,331,389` and `report/econ_report.py:1024`, both dead (below). | n/a | **(c) nothing** — nothing to qualify | **NO.** Guarded/dead. |
| **Conditional value** | **NONE on the live path.** `econ/value_mechanism.py:414 ConditionalValue` is constructed only at `econ/gateway.py:542` and `:571`, and the gateway never executes (observed zero). `conditional_payoff` lives only in `econ/value_ledger.py:183,251,412` → `econ/report_payload.py:93,97,116`, both dead. | NO (gateway dead) | **(c) nothing** | **NO.** Reachable-but-dead: the only constructor sits behind a function with no production caller. |
| **Cascade value** (not on your list; found live, reporting it) | `econ/value_of_information.py:1755-1779`, inside the live VOI call | NO | **(c) nothing.** Two load-bearing inputs are inline literals with comments instead of registry entries: `econ/value_of_information.py:1756 _n_relatives = 3  # first-degree relatives assumed` and `:1757 _p_relative = 0.5`. | **YES** — reaches the VOI plain-language summary and `build_voi_html` |
| **Personal 10-yr net benefit** (not on your list; found live) | `econ/health_economics.py:3298 analyze_personal_economics`, called at `pipeline.py:1927` | NO | **(c) nothing** — observed `personal_econ` top-level `qualif` keys: ZERO | **YES** — `pipeline.py:2258` writes `economic_analysis.html`, `pipeline.py:2266` writes `economics.html`, and `pipeline.py:2277` logs `modeled net benefit` to the terminal |

### Reachability classification, explicitly

**Reachable-and-executed (I observed the call):**
`econ/health_economics.py` (`analyze_health_economics`, `analyze_personal_economics`),
`econ/value_of_information.py`, `econ/markov.py::run_markov` (2 calls),
`econ/engine.py::run_markov` (26 calls), `econ/engine.py::run_psa`,
`econ/survival_evidence.py::evidence_qualified` (78 calls),
`econ/decision.py` (16 funcs), `econ/params.py` (18 funcs),
`econ/identity.py` (10 funcs), `econ/finding_provenance.py` (3 funcs),
`econ/frontier.py::cost_effectiveness_frontier`, `econ/plain.py`,
`report/payload.py::build_report_payload`, `report/findings_first.py`,
and the five `report/renderers.py` econ renderers listed above.

**Reachable-but-not-exercised-by-my-probe:**
`econ/reproductive_value.py` and `econ/test_substitution.py` showed zero in the
payload-chain trace **only because my probe called them after `settrace(None)`** —
a probe artifact, not a finding. I executed both directly in a separate probe
(observed `total_nmb = 59346.96`, `total_usd = 990.6`) and their call sites are
`pipeline.py:1366-1367`. Also in this bucket: `econ/psa.py` (zero calls in my
run; `econ/engine.py::run_psa` ran instead), and the bloodwork-gated branches of
`analyze_personal_economics` including the PREVENT refusal — my probe passed no
`bloodwork_result`, so the refusal path was not exercised. Establishing it would
need a synthetic `bloodwork_result` with
`clinical.advanced.indices[].id == "prevent_ascvd"`.

**Guarded/dead (no production caller found):**
`econ/gateway.py::resolve_economic_pathway` / `resolve_all` / `total_present_value`
(callers: only `tests/` and `tools/coverage_frontier_v2.py:37`, `v3.py:52`);
`econ/result_qualification.py` (all of it);
`econ/economic_result.py` (all of it);
`econ/prevent_chain.py::prevent_chain`;
`econ/value_ledger.py`, `econ/cross_modal.py`, `econ/value_mechanism.py::resolve_overlaps`,
`econ/replacement_testing.py`, `econ/cascade_value.py`, `econ/value_of_knowing_earlier.py`,
`econ/model_coverage.py`, `econ/coverage_ledger.py`, `econ/pgx_triggers.py`,
`econ/pgx_medication_context.py`, `econ/eligibility_surfaces.py`,
`econ/benefit_identity.py`, `econ/attribution_model.py`, `econ/attribution_v2.py`,
`econ/absolute_risk_bridge.py`, `econ/reproductive_state.py`,
`econ/discovery_modifiers.py` — all observed zero function calls in the live chain.

**An entire second report stack is dead.** `econ/report_payload.py:77 build_payload()`
and `report/econ_report.py:1263 render_econ_report()` are a matched pair whose only
callers are `tests/unit/test_econ_report.py:12,23` and
`tests/unit/test_live_identity_promotion.py:245`. Together that is 1,672 lines.
Per your instruction not to call code dead on a static grep alone: I also
searched for dynamic dispatch and found none — no `getattr`, `importlib`, or
string-keyed renderer map references either name, and `render_econ_report`
appears in the repo only at its `def`, in `__all__` (`report/econ_report.py:30`),
and in that one test. It is also the stack that *does* model
`conditional_payoff`, `expected_future`, `replacement` and `cascade` — i.e. four
of your eleven result types are implemented, correctly, in code no user reaches.

## BLOCKERS: USER-VISIBLE ECONOMIC RESULTS THAT BYPASS EVERY QUALIFICATION PATH

Ordered by severity. "Bypass" means no `ResultQualification`, no
`QualifiedResult`, and no bespoke result-level marker either.

1. **`report/renderers.py:2895` — canonical dLY rendered with its computed
   qualification, its caveat, and the name of its own defect all discarded.**
   This is the worst one, because the qualification *exists, was computed, and
   is sitting in the same dictionary*. Established by executing the producer and
   the live renderer end-to-end (`econ/engine.py::incremental_analysis`
   → `report/renderers.py::_render_pooled_economics`, the exact call
   `report/renderers.py:3311` makes):

   ```
   incremental_analysis(coi_key='Alzheimer') returned, at TOP level:
     life_years_gained               = 0.0759
     life_years_evidence_qualified   = False
     life_years_caveat = 'NOT EVIDENCE-QUALIFIED: this life-year difference
        rests on legacy_default excess mortality (1.5). Model arithmetic,
        not a survival claim.'

   _render_pooled_economics([that row]) produced 7,793 bytes in which:
     '0.076'                          present: True
     'life_years_evidence_qualified'  present: False
     'NOT EVIDENCE-QUALIFIED'         present: False
     the life_years_caveat text       present: False
     'False'                          present: False
   ```

   The row is not nested — `life_years_evidence_qualified` is a top-level key
   beside `life_years_gained`, and `grep -c life_years_evidence_qualified
   report/renderers.py` returns **0**. The renderer reads one key and ignores
   the two adjacent ones that say what it means.

   **Note what the caveat says**: `legacy_default excess mortality (1.5)`.
   That is the *first* of the three defects
   `econ/result_qualification.py:12-15` was written to prevent — a life-year
   difference "driven entirely by `excess_mortality_rr = 1.5` — an uncited
   function default in no registry". `econ/engine.py:843-861` fixed the
   *producer* (the value is now tiered `legacy_default` and carries a caveat
   instead of being a bare float). The renderer then drops the tier and the
   caveat, so the number reaches the reader in the same state the docstring
   describes. Secondary defect on the same line: the `,0` default in
   `s.get('life_years_gained',0):.3f` renders an absent life-year as `0.000`,
   indistinguishable from a measured zero.

   Scope of what I observed vs. did not: I exercised the producer and the
   renderer directly and observed both. I did **not** observe the full
   `pipeline.py` → `report.html` join, because in my run
   `voi["pooled_economics"]["structural"]` was an empty list — my synthetic
   input was PGx-only, and `econ/value_of_information.py:1743` filters to
   conditions in `econ.engine.COI_KEY_TO_PARAM` (`Alzheimer, Autoimmune,
   BreastOvarian, CAD, Celiac, Colorectal, Depression, IronOverload,
   Parkinsons, Pathogenic, SubstanceUse, T2D, Urologic`). What would establish
   the last link: a synthetic `economics_result` containing a finding whose
   `coi_key` is one of those thirteen, which would populate `structural` and
   drive `report/renderers.py:2895` from inside `build_html_report`.

2. **`report/renderers.py:3545` — legacy Markov dLY qualified by prose only.**
   The marker is structural upstream (`econ/markov.py:277`) and is enforced by
   `report/validate.py:897-909` (an ERROR that blocks the PDF) — but only on the
   *payload* path. `report.html` does not go through the payload, so the only
   thing standing between a reader and an unqualified 0.322 life-years is the
   string literal at `report/renderers.py:3543`:
   `<td>Incremental (management, NOT genome-attributable)</td>`.
   `econ/result_qualification.py:17-18` names this exact defect as already
   having happened once. It is still how `report.html` works.

3. **`report/renderers.py:5611` — replacement-testing dollars, zero
   qualification anywhere in the producer.** Observed: `$990.60` → the string
   `991` in `report.html`. `econ/test_substitution.py`'s return has no
   qualification key at any depth. Also terminal-visible at `pipeline.py:1382`
   and persisted at `pipeline.py:2233`.

4. **`pipeline.py:2224-2233` — `separately_reported_arms` written outside the
   payload dataclass.** `_pdoc["separately_reported_arms"]` injects
   `reproductive_econ` and `substitution_econ` into `economics-payload.json`
   *after* `payload_to_json` has run. They therefore acquire no schema, no
   validation from `report/validate.py`, and no qualification. The block does
   correctly set `additive_to_reference_case: False`, which prevents
   double-booking — but non-additivity is not qualification.

5. **`report/findings_first.py:578, 583, 589` — the three headline figures.**
   dQALY, dCost and NMB are the largest type on the page and carry code **(c)**.
   Payload census: `binding_input: ZERO`, `bookable: ZERO`, `refused: ZERO`.

6. **`report/renderers.py:5848` — "Top high-confidence interventions".** Rows are
   promoted into this headline block by `report/renderers.py:5835`
   (`f.get("confidence") == "high"`). My observed PGx row was promoted while
   carrying `provenance_tier: "unresolved"` and
   `provenance_basis: "priced from a curated table row that carries no citation
   on this record"`. Both fields were present on the row and neither is read by
   the renderer. See the inference section below.

7. **`pipeline.py:2258` / `:2266` / `:2277` — `economic_analysis.html`,
   `economics.html`, and the terminal `modeled net benefit` line.** All three
   publish `personal_econ` figures and none passes through
   `build_report_payload`. Observed `personal_econ` top-level `qualif` keys:
   ZERO.

8. **`econ/value_of_information.py:1756-1757` — cascade value on two inline
   literals.** `_n_relatives = 3` and `_p_relative = 0.5` are load-bearing
   inputs to a user-visible multiplier, declared as comments rather than
   registry entries. Under `econ/result_qualification.py`'s weakest-link rule
   these are `assumption` tier, which would cap the result at
   `ASSUMPTION_DRIVEN`. Nothing computes that.

**Definition used for "user visible":** either (i) a figure in a written
artifact — `report.html`, `report.pdf`, `economics-findings-first.html`,
`economics-payload.json`, `economic_analysis.html`, `economics.html` — or
(ii) a dollar/life-year figure printed to the terminal by a `log()` call.
Rows 3 and 7 are visible by both routes.

## PRODUCERS: DIRECT CONSTRUCTION vs `econ/gateway.py`

**Via the gateway (`resolve_economic_pathway` / `EconResolution`): zero live
producers.** Observed zero calls in every probe. The gateway's real callers:

- `tests/unit/test_economic_gateway.py` (many), `test_genome_phenotype_economics.py`,
  `test_whole_genome_modalities.py`
- `tools/coverage_frontier_v2.py:37`, `tools/coverage_frontier_v3.py:52` (analysis tools)
- `pgx/state.py:354,394` — a documented wrapper (`pgx/state.py:340`: "WRAPPER
  ONLY. Delegates to `econ.gateway.resolve_economic_pathway`"). NOT ESTABLISHED
  whether `pgx/state.py`'s `resolve_pgx_value` is itself on a production path; it
  did not execute in any of my probes. What would establish it: a caller trace
  from `analyze_pgx` / `pipeline.py`'s pgx block to `pgx.state.resolve_pgx_value`.
- `econ/pgx_medication_context.py:757` — zero function calls observed.

**Direct construction (every live producer):** `econ/health_economics.py`
(`_econ_record` and the ~18 `_*_findings` builders at `:2797-2811`),
`econ/value_of_information.py`, `econ/markov.py`, `econ/engine.py`,
`econ/test_substitution.py`, `econ/reproductive_value.py`, `econ/frontier.py`.
All of them build plain dicts.

**On `econ/health_economics.py:2843`.** It asserts the four typed dedup sites
"are unreachable from pipeline.py". You told me not to accept prose, so I
verified it independently rather than citing it: observed zero function calls
for `gateway.resolve_economic_pathway`, `value_ledger`, `cross_modal`, and
`value_mechanism::resolve*` across three separate probes. **The comment is
accurate.** It is also load-bearing documentation for a defect nobody has fixed.

## RENDERERS AND PAYLOAD BUILDERS THAT INFER EVIDENCE STATUS

Five sites. Quoted verbatim.

1. **`report/renderers.py:5835` — evidence status from a curated string, then
   promoted to a headline.**
   ```python
   f for f in findings if f.get("confidence") == "high"
   ```
   Feeds the block titled `Top high-confidence interventions`
   (`report/renderers.py:5848`). The observed row promoted by this line had
   `confidence: "high"` *and* `provenance_tier: "unresolved"`. The string
   `"high"` came from a curated table cell; it is not derived from the
   parameters. This is the clinical-vs-epistemic conflation that
   `econ/result_qualification.py:20-23` says produced the repo's worst numbers,
   reproduced at a different site.

2. **`report/payload.py:643` — monetization inferred from non-null, non-zero
   values in three name-matched fields.**
   ```python
   for k in ("net", "avoided", "qaly_value"):
   ```
   `_has_value` (`report/payload.py:636`) drives `is_monetized=_has_value(it)`
   at `report/payload.py:999`, which then decides page placement at
   `report/payload.py:613` and the labels at `report/findings_first.py:624,875,979`.
   The docstring is explicit that this replaced a literal `True` — a real
   improvement — but the rule is still "non-null field named `net` ⇒ has a
   value", which is precisely the inference
   `econ/result_qualification.py:5-6` forbids: *"A result does not become
   evidence-qualified because all of its fields are non-null."*

3. **`report/payload.py:609-612` — clinical category inferred from the display
   name.**
   ```python
   name = (f.display_name or "").lower()
   is_pgx = ("pharmacogenom" in cat or "pgx" in cat
             or f.economic_pathway_id.startswith("pgx:")
             or "metabolizer" in name or "function" in name)
   ```
   `"metabolizer" in name or "function" in name` is substring matching on a
   **rendered label** to decide whether a row belongs in "Medication &
   prescribing" — the top group. A row whose declared identity is absent can
   still reach the top group by being *spelled* like a PGx result. This is the
   same class of error as the display-string dedup fallback at
   `econ/health_economics.py:2857`, which `econ/cross_modal.py` records costing
   $1,560.

4. **`report/findings_first.py:480` — an evidence badge from a free-text string
   with a silent default.**
   ```python
   key = (f.evidence_confidence or "ungraded").lower()
   ```
   Any unrecognized value survives `normalize_confidence`
   (`report/payload.py:133-137` returns `raw` unchanged when it matches neither
   the vocabulary nor the alias map) and becomes a badge at
   `report/findings_first.py:518,737,914,1030`.

5. **`econ/identity.py:165-166` — legacy identity decided by string prefix.**
   ```python
   def is_legacy(pathway: str) -> bool:
       return str(pathway or "").startswith(LEGACY_PREFIX)
   ```
   Imported into the payload boundary at `report/payload.py:44`. This is the
   mildest of the five — an id-scheme convention rather than prose inference —
   but it is still a `startswith` on a string standing in for a declared
   property, and it is the only identity signal that survives into the payload:
   the payload census found `identity: ZERO` keys, i.e. `identity_state` and
   `identity_qualification` are both dropped by `build_report_payload`, leaving
   only the derived boolean `pathway_id_is_legacy`.

## AN INCONSISTENCY WORTH FIXING REGARDLESS

The observed live PGx row carries, simultaneously:

```json
"provenance_tier": "unresolved",
"provenance_basis": "priced from a curated table row that carries no citation on this record",
"identity_qualification": "evidence_qualified",
"confidence": "high"
```

Under `econ/result_qualification.py:205-217` the weakest input decides, and
`TIER_CEILING["missing"] → UNRESOLVED`. A `QualifiedResult` over these inputs
would be **UNRESOLVED** and `bookable == False`. Nothing combines them, so the
row ships as high-confidence and evidence-qualified. `identity_qualification`
is computed from `identity_state` **alone** (`econ/health_economics.py:2863-2868`),
which is correct for what it names and dangerously close in wording to a claim
it does not make.

## THE SHORTEST PATH TO FULL COVERAGE

**One chokepoint does not exist yet, and that is the finding.** The repo has
been building toward `build_report_payload` as the boundary, but `report.html` —
the largest artifact, the PDF source, and the one carrying both dLY figures and
the replacement-testing dollars — does not pass through it. Observed:
`report/payload.py::build_report_payload` was NOT EXECUTED during
`build_html_report`.

So the answer is two-part, in this order:

**1. The single highest-yield chokepoint that exists today:
`econ/health_economics.py::_econ_record`** (the row constructor, called from the
~18 builders at `econ/health_economics.py:2797-2811`). It already stamps
`provenance_tier`, `provenance_basis`, `identity_state` and
`identity_qualification` on every row. If it instead assembled
`QualifiedInput`s and attached a `QualifiedResult.as_dict()` — combining the
provenance tier it already has with the identity state it already has, under the
weakest-link rule — then **every per-finding figure in both stacks** would carry
a result-level qualification, because both `build_economics_html`
(`report/renderers.py:6797`) and `build_report_payload`
(`report/payload.py:960-1000`) read those same rows. That is one function, and it
is the only place in production that both knows the tier and touches every row.
It would also immediately surface the `provenance_tier: "unresolved"` /
`confidence: "high"` contradiction instead of shipping it.

**2. The chokepoint that has to be created:
`report/renderers.py:6218 build_html_report` must consume the payload.** Rows
1, 2, 3, 6 and 7 of the blocker list all live in `report/renderers.py` and are
unreachable by any payload-side fix, including `report/validate.py:897`'s
PDF-blocking ERROR gate — that gate reads
`structural_crosscheck.markov_ly_evidence_qualified`, which only exists on the
payload path. Until `report.html` is built from `EconomicsReportPayload`, the
repo has two economics reports with one schema between them, and the
schema-less one is the one with 2.3 MB and the PDF.

**What full coverage does NOT require:** writing new qualification machinery.
`econ/result_qualification.py` and `econ/economic_result.py` are already written,
already tested (`tests/unit/test_result_qualification.py`,
`tests/unit/test_economic_result_qualification.py`,
`tests/unit/test_live_identity_promotion.py`), and already enforce
derived-not-asserted. The gap is entirely wiring.
