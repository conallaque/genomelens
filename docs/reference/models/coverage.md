# Coverage and findings

> **Disclaimer.** For Research Use Only — Not for Clinical Decision-Making. Research-grade software, not clinically validated. Nothing here is medical advice: take any result to a practicing physician or a certified genetic counselor or clinical geneticist before acting on it. Provided as is and used at your own risk; the author accepts no liability for decisions made from these results (see LICENSE Sections 18–19). See [DISCLAIMER.md](../../../DISCLAIMER.md) and [LICENSE](../../../LICENSE) Sections 18–20.

[Back to the front page](../ECONOMIC_MODELS.md) · [Sources](../SOURCES.md)

Written while documenting the models, from the code at commit 7e5bc53b. Nothing here has been changed in the code: these are
places where two parts of the program disagree, or where a comment disagrees with the code, listed for the project's review.
Each was found and checked against the code by the drafting pass named in brackets (A = [engine and decisions](engine-and-decisions.md),
B = [pediatric and conditions](pediatric-and-conditions.md), C = [reproductive, VOI and wellness](reproductive-voi-wellness.md)).

> **2026 dollars (D-038, 2026-11-06).** These findings describe commit 7e5bc53b. D-038 since moved every dollar to 2026 and, on the way, fixed the price-year findings it touched (costs read as already in the price year, a cost restated twice, a 2026 price restated as if the index ended at 2024); the decision log's D-038 row lists them.

## Figures that differ between two places in the program

| # | Finding | Pass |
|---|---|---|
| 1 | **Two price years.** The modeled total restates costs to 2019 dollars. The PGx chains, `PGX_ECONOMICS`, keratoconus and `currency.TARGET_YEAR` use 2024. `PGX_ECONOMICS` costs in 2024 dollars flow into the 2019 total through `drug_response_rows`. The medical-care CPI series is also defined twice, with rounding differences. | A, C |
| 2 | **The registry and the engine print different full-cost NMB for the same pediatric row.** The registry subtracts 2024-dollar costs from a willingness to pay stated on a 2019 basis. The engine restates costs to 2019 (factor 0.88396). Retinoblastoma shows 31,840 in the registry and 38,769.18 in the engine, and the engine also rounds the QALY to 4 decimals. | B |
| 3 | **Fixed exchange rates skip the price-year restatement** (AUD 0.65, EUR 1.107). The house convention would give \$405.94, not \$386.75, for the partner screen, and \$175,908.71, not \$159,451.66, for the lifetime cost per affected child in the ROH value. | C |
| 4 | **HFE penetrance may be applied twice.** The per-pregnancy risk ladder multiplies the ped111 per-boy value by penetrance 0.425. The monitor pathway does not, and its comment says that value already contains it (0.005844 against 0.01375). | C |
| 5 | **PKU has two figures:** \$1,079,758.78 (`AVERTED_OUTCOMES`, flattened) and \$993,763.67 (the canonical record's age bands, which says flattening overstates). | C |
| 6 | **Two pricing tables disagree.** HBB gene therapy is \$2.2 million in `AVERTED_OUTCOMES` and refused in `HBB_SCD_RECORD`; SMN1 is \$2.1 million in one and \$2.125 million in the other. The risk ladder and `value_carrier_findings` therefore price CFTR, HBB and PAH from different tables. | C |
| 7 | **Test costs disagree.** A comment says `cost_wgs` is \$300 and the registry holds \$599. `CONSOLIDATED_PRICE` and `budget_impact` use \$300, the personalized panel hard-codes \$100 and \$600, the cohort WGS cost is 600 in one place and 599 in another, and the ACMG yield is 0.030 in one place and 0.02 in another. | A, C |
| 8 | **The personalized panel charges the test cost twice** (its starting value is already net of the test), and its percentile reference prices recessive carriers at \$1,087 each with literals production refuses and leaves its PGx lines undiscounted. | C |
| 9 | **Two NF2 scenarios labeled "benefit held at the base-case size" still hard-code the old effect of 0.01.** Since the 2026-10-30 base of 0.00014 they run about 49 times the base effect. | B |
| 10 | **The legacy PSA's spreads are unsourced** (the 200/50/10 concentrations and a lognormal(0, 0.15) cost environment), and every framing built on `voi_expost_mean` inherits them. EVPI is called "sign stable" by a check that covers only the cited interval box; a synthetic row reverses in 0.8% of unclamped draws. | C |
| 11 | **Pediatric and adult HFE rows share a decision key but discount differently** (3% to birth against the source's 5%). The ACVRL1 hemorrhagic telangiectasia row is priced with a negative person value (-140). The congenital hyperinsulinism saturation delay (11 days) is below both result days (34 and 13), so only late presenters ever benefit. | B |
| 12 | **Small numerical issues:** `_lifetime_split` never passes `top_open`, so it counts to 110, not 111 (effect about 2e-8); the legacy Markov weights in `engine.run_markov` sum to cycles minus 1; two `distributional_cea` methods exist; Claassens is dated 2021 in one module and 2022 in another. | A |

## Comments and documentation that disagree with the code (the code is right in each case unless noted)

| Where | The text says | The code gives | Pass |
|---|---|---|---|
| PCE docstring | 5.3% for a white man | 5.38% | A |
| composed-mortality equation string | multiplies by (1 minus the effect) | 0.0207; that string would give 0.0023 | A |
| lipid docstring | 0.27 and 0.79% | 0.275 and 0.774% | A |
| lipid EVSI comment | does not renormalize | it does | C |
| GUT comment | valued through the Celiac anchor | a guideline no-change | A |
| DPYD comment | not restated | the comment is wrong (the entry in the engine part says how it is priced) | A |
| `hema.model_comparisons` | \$150 act cost | 728.75 | A |
| `decision_registry` docstring | clopidogrel switching does not pay | NMB +139.36 | A |
| CHEERS text | no inflation adjustment | the text is wrong (the engine part says how costs are restated) | A |
| `modeled_uncertainty` | draws are independent | they share one quantile | A |
| cascade comment | 1.5 | 1.33 | C |
| PALB2 docstring | about \$285,000 per QALY at age 30 | \$310,433 | B |
| `calculate_npv` docstring (first paragraph) | the benefit accrues each year | the entry in the engine part gives the actual timing | A |
| the "Family Planning" policy text and the "deliberately qualitative" ROH comment | predate decisions D-036 and D-037 | the ROH finding now has a labeled value | C |
| `validation/production_reachability.json`, DPYD note | stale | | A |

## Code that never produces a figure, and unused code

- `analyze_evppi` always returns unavailable. `employer_value._pgx_count` reads keys the rows do not carry, so it is always 0. The real option's knowledge-growth term is raised to the power 0. Health capital multiplies by an unexplained 0.10. (C)
- Unused: `CAD_PER_USD_2020`, `_FRB_G5A`, `_live_npv_horizon`; `_CLFS_EFFECTIVE` is assigned twice; the "sex taken as" branch and the Lynch branch of `window_cost` are unreachable (`refusal_reason` refuses Lynch rows). (A)
- UROLOGIC is valued at the \$525 anchor even for CASR (found by running the producer with synthetic inputs). (A)
- Parameters never read: CTX `horizon`, NF2 `result_day`, the informational uptake and sensitivity inputs. (B)
- `DISCOUNT_RATE` and the willingness to pay are each defined in more than one place; `intervention_effect`'s `registered_rrr` is stale; `PERSON_APPLICABILITY` overwrites the reason on the CYP2C19 clopidogrel finding; the carbamazepine and irinotecan rows are nominal; several literals are hard-coded (`dual_perspective`, `wgs_marginal_value`, `analyze_decision_layer`, the personal sheet). (A)

## Governance

- **No model has the project's formula sign-off:** `data/pediatric_registry/formula_review.json` is null for all 29 researched models. (B)
- `data/pediatric_registry/research_grade_audit.json` (2026-10-05) is stale next to the current grade file, which grades 0 models research-grade, 11 unvalidated and 18 developmental. (B)
- Two citations carry a year that disagrees with `citations.json`: [PMID 39400486](../SOURCES.md#pmid-39400486) is cited as Olson 2024 (the record says 2025) and [PMID 24076416](../SOURCES.md#pmid-24076416) as Beinhardt 2013 (the record says 2014). Both are also on the [audit page](../sources/audit.md) where the author or year disagrees with PubMed. (B)
- Two correct PMIDs point at the wrong kind of source: the generic \$100,000 cost of illness cites a gene list, and the iron-overload cost cites a screening study. About 80 PMIDs were checked against PubMed and all were correct; the three wellness PMIDs and a few prose-only ones were not checked. (C)

## Spelling

British spellings remain in user-facing strings and identifiers (`deprioritise`, `revenue_maximising_price`, `LICENCE`, `genetic_counselling`, `RANDOMISED`, `unit_not_recognised`). The program's rule is American English. These are listed here and left unchanged because some are identifiers that tests and outputs depend on.

## What was not reproduced

- Seeded Monte Carlo methods (PSA, CEAC, tornado, EVPPI, `modeled_uncertainty`, the cohort simulator): the formulas are documented, but a random draw has no hand value.
- The full lipid EVSI (it needs PREVENT run on every NHANES state; its threshold step matched), the Kastrinos and BRCA1 lifetime numbers in the engine part, supplement stack pricing (its prices live in `data/supplements`, which the drafting pass was not allowed to read) and the Alport life-course model (it defines no base case).
- Alport and PALB2 are partly reproduced: each reads a life-table data file inside the code, which the pass did not open.
- The reachability of `value_carrier_findings`, `reproductive_risk_costs` and `personalize_for_report` was checked afterward: they are called from `pipeline/stages/separate_arms.py`, `pipeline/stages/family.py` and `pipeline/stages/synthesis.py` respectively, so they are on the production path.

## Checklist A. The engine and the decision models

This checklist covers the code as of the model review, with one line per model-bearing function, class or table in slice A.

**Reachability** gives the module class from `validation/production_reachability.json` (`module_seed_class`): PROD = PROD_IMPORTED (production), TOOL = TOOL_ONLY, TEST = TEST_ONLY. A traced capability status is added where the JSON lists one. An import is not reachability: where no `econ/` call site was found, the line says so.

**Documented** points to the section of [engine-and-decisions.md](engine-and-decisions.md) (A1–A15), or says why an item is not documented. Items owned by the other drafters (pediatric registry, cancer, iron, kidney, life-course, reproductive, value of information, supplements) are marked "other drafter".

### econ/methods/engine.py (PROD; `uncertainty_psa` ACTIVE_UNDECLARED)

| Item | Reachability | Documented | Oddity |
|---|---|---|---|
| `econ/methods/engine.py`: `COI_KEY_TO_PARAM` | PROD | A1 Condition pool | Celiac's COI 14,000 and QALY loss 0.6 are assumption-tier. |
| `econ/methods/engine.py`: `ADHERENCE_BY_COI_KEY`, `EFFECT_ALREADY_NET_OF_ADHERENCE`, `adherence_for` | PROD | A1 Finding effectiveness | — |
| `econ/methods/engine.py`: `adherence_citation_collisions` | PROD | not documented (an audit helper with no arithmetic) | — |
| `econ/methods/engine.py`: `Finding` (`efficacy_rrr`, `effective_rrr`) | PROD | A1 | — |
| `econ/methods/engine.py`: `ConditionPool` (`_combine`, `combined_rrr`, `pooled_efficacy_rrr`, `baseline_risk`, `intervention_cost`, `qaly_loss`, `coi_cost`, `naive_sum_rrr`) | PROD | A1 | The reference rule (penalty 0.5, cap 0.6) and the modeled total's `ONE_ACTION_PER_DISEASE` (0, 1) price the same rows two ways. The code declares this. |
| `econ/methods/engine.py`: `pool_findings` | PROD | A1 | — |
| `econ/methods/engine.py`: `DEFAULT_GENE_VOCABULARY`, `DEFAULT_TOPIC_TARGETS`, `_extract_target`, `deduplicate_by_target` | PROD | A1 Correlated-target deduplication | — |
| `econ/methods/engine.py`: `CEAResult` (`icer`, `inmb`, `verdict`) | PROD | A1 | — |
| `econ/methods/engine.py`: `evaluate_pools` | PROD | A1 | The per-condition row `inmb` excludes the test cost; only the portfolio `cea` includes it. |
| `econ/methods/engine.py`: `life_table` | PROD | A1 Markov | A flat 0.02 hazard stands in for a missing age; this is disclosed through `_LIFE_TABLE_DEGRADATION`. |
| `econ/methods/engine.py`: `simpson_weights`, `discount_weights` | PROD | A1 Markov | The weights sum to n − 2/3 rather than n. The code documents this and labels results `LEGACY_NONVALIDATED_INTEGRATION`. |
| `econ/methods/engine.py`: `MarkovResult` | PROD | A1 | `evidence_qualified` is permanently False, by design. |
| `econ/methods/engine.py`: `run_markov` | PROD (no JSON capability; JSON `markov_cohort_model` names `econ.markov` only) | A1 | The 1.5 excess-mortality multiplier is an unregistered legacy default (`LEGACY_DEFAULT_MORTALITY`). |
| `econ/methods/engine.py`: `incremental_analysis` | PROD; called by `decision.subgroup_analysis`, `validate_model` and VOI | A1 | Every condition gets the same disutility (`utility_healthy − utility_post_event`). Its docstring points at a caller by file and line number, which goes stale. |
| `econ/methods/engine.py`: `dual_perspective` | PROD; called by VOI | A1 | The 0.35 working-life share and the 3 caregiving years are bare literals, not registry entries. |
| `econ/methods/engine.py`: `impact_inventory` | PROD | A1 validation (a counted / not-counted table) | — |
| `econ/methods/engine.py`: `NMB_THRESHOLDS`, `nmb_at_thresholds` | PROD | A1 thresholds | — |
| `econ/methods/engine.py`: `nmb_at_thresholds_from_payload` | PROD; no `econ/` call site found | A1 thresholds | — |
| `report/economic_cheers.py`: `checklist`, `counts`, `alignment` | PROD | A1 validation | Replaces `engine.cheers_checklist` and its helper `burton_pct` (both removed 2026-11-22, A4), the static `economic_views.CHEERS` and, in its items 20 and 24, `hema.cheers_voi`: one CHEERS 2022 checklist answered from the payload, beside a reference-case alignment table. |
| `econ/methods/engine.py`: `validate_model` | PROD; called by VOI | A1 validation | — |
| `econ/methods/engine.py`: `run_psa`, `_resolve_test_cost` | PROD, ACTIVE_UNDECLARED | A1 PSA | — |
| `econ/methods/engine.py`: `ceac` | PROD, ACTIVE_UNDECLARED | A1 PSA | — |
| `econ/methods/engine.py`: `tornado` | PROD; called by VOI | A1 PSA | — |
| `econ/methods/engine.py`: `run_psa_coupled` | PROD; called by VOI | A1 PSA | — |
| (in `econ/parameters/params.py`) `sampleable`, `draw`, `sample_all`, `draw_quantile` | PROD (outside the slice; used by the PSA) | A1 PSA | The lognormal is drawn as exp(N(ln μ, SE/μ)), so μ is the median and the draws' mean is μ·exp(σ²/2) > μ. Two assumptions that decide a sign, `bia_annual_offset_per_actionable` and `pgx_value_per_person`, are never sampled. The code documents this. |

### econ/methods/decision.py (PROD)

| Item | Reachability | Documented | Oddity |
|---|---|---|---|
| `econ/methods/decision.py`: `_inmb_draws`, `evpi` | PROD; called by `analyze_decision_layer` | A2 EVPI | — |
| `econ/methods/decision.py`: `evppi` | PROD | A2 EVPPI | — |
| `econ/methods/decision.py`: `population_evpi` | PROD; also used by `hema.population_scale` | A2 EVPI | N = 1,000,000 and 10 years are literal defaults, spread as N/Y arrivals a year. |
| `econ/methods/decision.py`: `breakeven` | PROD | A2 | When no range is registered it falls back to 0.1·μ to 3·μ, a literal. |
| `econ/methods/decision.py`: `efficiency_frontier` | PROD; called by VOI | A2 | It is one of three frontier implementations, with `frontier.cost_effectiveness_frontier` and `modeled_total._classify`. The recommendation rules differ: max NMB in this one, the last ICER ≤ λ in the HTA version. |
| `econ/methods/decision.py`: `budget_impact` (wrapper) | PROD | A3 budget impact | The docstring names `markov_model`, an old module name; the delegate is `econ.methods.markov`. |
| `econ/methods/decision.py`: `subgroup_analysis` | PROD | A2 | — |
| `econ/methods/decision.py`: `distributional_cea` (Atkinson EDE) | PROD | A2 | This is a different method from `frontier.distributional_cea` (power-law weights, ε = 2) under the same function name. |
| `econ/methods/decision.py`: `analyze_decision_layer` | PROD; called by VOI | A2 | The baseline QALY by age is the literal max(0.5, 0.2·(100 − age)). |
| `econ/methods/decision.py`: `wgs_marginal_value` | PROD; called by VOI | A2 | rrr = 0.45 and the 30-year horizon are literals inside the function. |

### econ/methods/markov.py (PROD; `markov_cohort_model` ACTIVE_UNDECLARED)

| Item | Reachability | Documented | Oddity |
|---|---|---|---|
| `econ/methods/markov.py`: `DISCOUNT_RATE`, `STATES` | PROD | A3 | `DISCOUNT_RATE` = 0.03 is redefined here, and again in `frontier.py`, `health_economics.py` and `keratoconus_wgs.py`, rather than read from the registry. |
| `econ/methods/markov.py`: `rate_to_prob`, `_gompertz_mortality`, `build_transition_matrix` | PROD, ACTIVE_UNDECLARED | A3 | The Gompertz a = 1e−4, b = 0.085 and the excess rate 0.035 are unregistered. The code documents this (`LEGACY_LY_BASIS`). |
| `econ/methods/markov.py`: `run_markov`, `markov_cost_effectiveness` | PROD, ACTIVE_UNDECLARED | A3 | The half-cycle weights cover the cycles start-of-cycle points (0.5 at t = 0 and t = cycles − 1), so they sum to cycles − 1. The end-state occupancy after the final transition is never valued, although the docstring calls the scheme trapezoidal. |
| `econ/methods/markov.py`: `validate_markov`, `assert_not_evidence_qualified`, `LEGACY_LY_CAVEAT` | PROD | A3 (quarantine) | — |
| `econ/methods/markov.py`: `budget_impact` | PROD, ACTIVE_UNDECLARED | A3 | `year5_net` and `year5_pmpm` are the last row whatever `horizon_years` is. The offset of 900 is an unsampled assumption. |

### econ/methods (other modules, all PROD unless stated)

| Item | Reachability | Documented | Oddity |
|---|---|---|---|
| `econ/methods/pce.py`: `risk`, `risk_interval`, `in_domain`, `_P` | PROD; called by `modeled_total.cad_statin_gate` | A4 PCE | The computed white-male worked case is 5.38%; the docstring prints the guideline's 5.3%. The other three cells round to the printed figures. |
| `econ/methods/penetrance_horizon.py`: `to_horizon`, `quoted_penetrance`, `PENETRANCE_WINDOWS`, `CURVES`, `QUOTED`, `QUOTE_IS_UNASCERTAINED`, `ONSET_AGE` | PROD | A4 | The code flags three things: the anchors' Nherera 2011 and "Kazi 2017" citations carry no penetrance window (Kazi 2017 "does not exist as a CEA"; [PMID 28903137](../SOURCES.md#pmid-28903137) is a Part D letter), and Manchanda 2015 reports no BRCA window. The BRCA quote covers breast cancer only. |
| `econ/methods/pool_inputs.py`: `prepare`, `refusal_reason`, `NATURAL_HISTORY_OWNED` | PROD | A4 (BRCA2 example matched) | The local `_corrected` that this row once named was deleted on 2026-11-24 (A18): the penetrance each pooled gene is run at now comes from `econ/parameters/penetrance_table.py`, one resolver for every consumer. |
| `econ/methods/pool_inputs.py`: `window_cost`, `protocol_span` | PROD | A4 | (1) The full protocol is charged, not the increment over average-risk screening; the code documents this. (2) The Lynch branch is never reached through `prepare`: `refusal_reason` refuses every MLH1/MSH2/MSH6/PMS2 row first, as "priced per carrier identified", and `_clinical_variant_findings` also refuses first. (3) `protocol_span` uses 200 as an open upper age. |
| `econ/methods/survival_evidence.py`: `SurvivalParam`, `evaluate_dly_readiness`, `require_ready`, `registered_mortality`, `synthetic_mortality`, `MortalityInput`, `LEGACY_DEFAULT_MORTALITY`, `TIERS` | PROD | A4 | `TIERS` has three values; `synthetic` and `legacy_default` are separate mortality-only tiers, not members of `TIERS` as NOTATION's table implies. No pathway is READY_FOR_DLY at this commit. |
| `econ/methods/intervention_effect.py`: `EFFECTS`, `EffectEvidence.gate`, `effective_rrr`, `gate_for`, `may_publish`, `audit` | PROD | A4 | `registered_rrr` is stale against `PGX_ECONOMICS`: clopidogrel 0.50 against the table's 0.34; warfarin 0.60 against 0.76; thiopurines 0.70 against 0.89; abacavir 0.95 against 1.0. |
| `econ/methods/incremental_information.py`: `IncrementalAttribution`, `attribution_totals`, `AttributionFactor`, `IncrementalInformationRole` | PROD; imported by `qualification/gateway.py` (`canonical_econ_pathway_compute` DEAD) | A4 | No production computation of `genomic_incremental_nmb` was found. |
| `econ/methods/modeled_uncertainty.py`: `summarize`, `RANGES`, `_value`, `_tri_ppf`, `_draw`, `_lynch_spec`, `_lynch_nmb`, `_tornado` | PROD; called by `modeled_total._build` | A4 | **Comment vs code:** the docstring says QALY and cost "are drawn independently", but clopidogrel draws both from one shared quantile. That is perfect rank correlation, while the comment says Limdi's CEAC is reproduced "only with rho ~0.95". `RANGES["prs_cad_statin"]` is the unmeasured-band (`PRS_DECISIONS`) value; it is applied as a ratio to `CAD_IN_BAND` rows of the same key. `dpyd_breast` has no range. |
| `econ/methods/exposure_semantics.py`: `PROPOSED_TEN_YEAR_P_RX`, `PRX_SEMANTICS`, `UTILIZATION`, `ANCHORS`, `registered_over_annual`, `audit` | PROD | A4 | The production `PGX_ECONOMICS` p_rx values keep the old round numbers (0.10 for clopidogrel against the proposed 0.02). The code declares this in `pgx_cea_resolution.p_rx_divergences`. |
| `econ/methods/expression_state.py`: `resolve_expression`, `HFE_SPEC` | PROD | A4 (support, no arithmetic) | Iron content belongs to another drafter. |
| `econ/methods/uncertainty_register.py`: `load`, `validate`, `complete`, `outside_psa`, `correlation_groups`, `scenarios` | PROD | A4 (support, no arithmetic) | — |
| `econ/methods/frontier.py`: `value_based_price` | PROD; no `econ/` call site found | A5 | — |
| `econ/methods/frontier.py`: `cost_effectiveness_frontier` | PROD; called by `cohort_simulator.personalize_for_report` | A5 | `WTP_BASE` and `DISCOUNT_RATE` are duplicated as module constants. |
| `econ/methods/frontier.py`: `frontier_psa` | PROD; called by `cohort_simulator.personalize_for_report` | A5 | The cost SD (0.3·C + 25) and the QALY SD (0.04) are literals. |
| `econ/methods/frontier.py`: `distributional_cea` | PROD; no `econ/` call site found | A5 | This is the second distributional method (see `decision.distributional_cea`). |
| `econ/methods/frontier.py`: `validate_against_published`, `_pgx_icer`, `_lynch_icer` | PROD; no `econ/` call site found | A5 | The inputs are "approximated", and the code says so. |
| `econ/methods/hema.py`: `at_threshold` | PROD; called by VOI (through `summarize`) | A5 HEMA (matched) | — |
| `econ/methods/hema.py`: `stability` | PROD | A5 HEMA | The stability rule (MCSE < 5%, 10 batches) is a stated reporting convention. |
| `econ/methods/hema.py`: `deterministic_comparison` | PROD | A5 HEMA | — |
| `econ/methods/hema.py`: `value_based_test_price` | PROD | A5 HEMA | — |
| `econ/methods/hema.py`: `population_scale` | PROD | A5 HEMA | — |
| `econ/methods/hema.py`: `summarize`, `scenario_summary` | PROD; called by VOI | A5 HEMA | — |
| `econ/methods/hema.py`: `price_range` | PROD; called by VOI | A5 HEMA | — |
| `econ/methods/hema.py`: `cost_components` | PROD; called by VOI | A5 HEMA | — |
| `econ/methods/hema.py`: `model_average` | PROD; called by VOI | A5 HEMA | — |
| `econ/methods/hema.py`: `model_comparisons` | PROD | A5 HEMA | **Comment vs code:** the reading text says "the GenomeLens act cost (\$150) is a placeholder", but the abacavir chain's act cost is `ABACAVIR_ACT_COST` = \$728.75 (HLA typing plus the switch drug). |
| `econ/methods/cohort_simulator.py`: `simulate_cohort`, `_sample_persona`, `_persona_findings`, `_score`, `PREVALENCE`, `AGE_DIST`, `ANCESTRY_MIX` | PROD; no `econ/` call site found | A5 | `PREVALENCE["acmg_secondary"]` is 0.030, while the registry's `wgs_yield_acmg_secondary` is 0.02 for the same quantity. Persona effects (penetrance 0.45 / 0.32, rrr, annual QALY) are literals. |
| `econ/methods/cohort_simulator.py`: `segment_analysis` | PROD; no `econ/` call site found | A5 | — |
| `econ/methods/cohort_simulator.py`: `demand_curve` | PROD; no `econ/` call site found | A5 | — |
| `econ/methods/cohort_simulator.py`: `adoption_curve` | PROD; no `econ/` call site found | A5 (Bass) | p = 0.03, q = 0.38 and drag 0.30 are category averages, labeled illustrative. |
| `econ/methods/cohort_simulator.py`: `data_asset_ltv` | PROD; no `econ/` call site found | A5 | g = 0.07 and V0 = 4,463 are literal defaults. |
| `econ/methods/cohort_simulator.py`: `personalize_for_report` | PROD; no `econ/` call site found | A5 | It prices WGS at a literal 600 against the registry's `cost_wgs` 599, and the chip at a literal 100. |

### econ/totals/modeled_total.py (PROD; reached through VOI's `modeled_total.build`)

| Item | Reachability | Documented | Oddity |
|---|---|---|---|
| `econ/totals/modeled_total.py`: `Input`, `_cited`, `_assumed`, `_param`, `GAP_*` | PROD | Overview §7 | — |
| `econ/totals/modeled_total.py`: `VERIFIED_ANCHOR_FIELDS`, `_anchor_field` | PROD | A6 disease pools | PMS2's rrr is the source's own assumption (equal to MSH6); the code says so. |
| `econ/totals/modeled_total.py`: `basis_of`, `status_of`, `STATUS_*`, `EVIDENCE_SUPPORTED`, `RESEARCH`, `_PLAIN_STATUS` | PROD | Overview §7 | The literal "Hypothetical, based on assumptions" is used only for `HEREDITARY_PANEL_LABEL`. Other default-basis rows read "hypothetical, resting on stated assumptions". |
| `econ/totals/modeled_total.py`: `CPI_MEDICAL_CARE`, `PRICE_YEAR`, `price_factor`, `_price_input` | PROD | Overview §5 | `price_factor` silently returns 1.0 for any year outside 2006–2024, including 2025–2026 prices and `None`. Rows using a 2026 NADAC price restate it manually with the 2024 index. |
| `econ/totals/modeled_total.py`: `ReviewedAnchor`, `REVIEWED_ANCHORS`, `_anchor_value`, `_reviewed_anchor` | PROD | A6 disease pools | `REVIEWED_ANCHORS` is empty, on purpose. |
| `econ/totals/modeled_total.py`: `_over_horizon` | PROD | A6 decisions | — |
| `econ/totals/modeled_total.py`: `_QALE_DISC3`, `qale_at`, `_QALE_INPUT` | PROD | A6 decisions / lifetime routes | `_QALE_INPUT` always displays QALE(55), even when a row is valued at another age. |
| `econ/totals/modeled_total.py`: `lifetime_exposure`, `_lifetime_bands`, `_lifetime_split`, `_LIFETIME`, `_held`, `_window_inputs`, `_BAND_TABLES` | PROD | A6 lifetime routes | (1) For the eight lifetime decisions, `exposure_at`, `exposure_window` and `exposure_inputs` are computed but superseded: the published 10-year value comes from `lifetime_exposure(years=10)`, and `exposure_inputs` are not listed on those rows. (2) `_lifetime_split` receives `_open` from `_lifetime_bands` and never passes it, so an open top band stops at 110 instead of the life table's end. The effect is negligible (about 2e−8 in the discounted count). |
| `econ/totals/modeled_total.py`: `CAD_PER_USD_2020`, `_FRB_G5A` | PROD | not documented (unused) | Both are defined and never referenced in `econ/`. |
| `econ/totals/modeled_total.py`: `Decision` | PROD | A6 | — |
| `econ/totals/modeled_total.py`: `DECISIONS["opioid_analgesia"]` | PROD | A6 table | — |
| `econ/totals/modeled_total.py`: `DECISIONS["antidepressant_selection"]` | PROD | A6 table | Moved to the testing-strategy ledger by `PERSON_APPLICABILITY`. |
| `econ/totals/modeled_total.py`: `DECISIONS["antidepressant_long_horizon"]` | PROD | A6 table | Moved to the testing-strategy ledger. The source's 1.5% discount rate is not restated (an assumption input). |
| `econ/totals/modeled_total.py`: `DECISIONS["tacrolimus"]`, `["naltrexone"]` | PROD | A6 table | — |
| `econ/totals/modeled_total.py`: `DECISIONS["isoniazid"]` | PROD | A6 table | — |
| `econ/totals/modeled_total.py`: `DECISIONS["clopidogrel"]` | PROD | A6 table / lifetime routes | — |
| `econ/totals/modeled_total.py`: `DECISIONS["clopidogrel_stroke"]` | PROD | A6 table / lifetime routes | — |
| `econ/totals/modeled_total.py`: `DECISIONS["warfarin"]` | PROD | A6 table | Moved to the testing-strategy ledger. The \$400 test price removed as sunk is an assumption. |
| `econ/totals/modeled_total.py`: `DECISIONS["allopurinol"]` | PROD | A6 table / lifetime routes | — |
| `econ/totals/modeled_total.py`: `DECISIONS["abacavir"]` | PROD | A6 table | Moved to the testing-strategy ledger; the person's outcome is NO_CHANGE. |
| `econ/totals/modeled_total.py`: `DECISIONS["irinotecan"]` | PROD | A6 table | Moved to the testing-strategy ledger. The cost is nominal (no price year; USD/EUR 1.10 assumed). |
| `econ/totals/modeled_total.py`: `DECISIONS["statin_slco1b1"]` | PROD | A6 table | Removed as `NOT_A_CARRIER_NULL`. |
| `econ/totals/modeled_total.py`: `DECISIONS["thiopurine"]` | PROD | A6 table | Moved to the testing-strategy ledger; not established for NUDT15 alone. |
| `econ/totals/modeled_total.py`: `DECISIONS["dpyd"]` | PROD | A6 table / lifetime routes | — |
| `econ/totals/modeled_total.py`: `DECISIONS["dpyd_breast"]` | PROD | A6 table / lifetime routes (worked example) | — |
| `econ/totals/modeled_total.py`: `DECISIONS["carbamazepine_b1502"]` | PROD | A6 table | The cost has no price year, so the row is nominal and outside both totals. |
| `econ/totals/modeled_total.py`: `DECISIONS["ryr1_anesthesia"]`, `_ryr1_bands`, `_ASC_PROC`, `_GA_PER_PROC`, `_RYR1_*` | PROD | A6 malignant hyperthermia | `start_drugs` lists "general anesthe" twice. |
| `econ/totals/modeled_total.py`: `GENE_DECISIONS`, `DRUG_DECISION`, `routed_genes`, `resolve_gene_route` | PROD | A6 decisions | **Comment vs code:** the `DRUG_DECISION` comment and the `_routed` docstring both say CYP2C19/clopidogrel "keeps its own curated pricing", but `"clopidogrel": "clopidogrel"` is listed, so that row is routed to the decision. The synthetic build confirmed this. |
| `econ/totals/modeled_total.py`: `PERSON_APPLICABILITY`, `_antidepressant_outcome`, `testing_strategy_value` | PROD | A6 testing strategy | In a build for a CYP2C19 poor metabolizer naming clopidogrel, the clopidogrel finding's `excluded` reason is overwritten with the antidepressant "person-level value not quantified" text, although the clopidogrel decision prices that finding. The update matches any routed row whose genes fall within {CYP2C19}. |
| `econ/totals/modeled_total.py`: `hereditary_panel_ex_ante`, `HEREDITARY_PANEL_LABEL`, `HEREDITARY_PANEL_ICER` | PROD | A6 testing strategy | The per-person result exists only at age 30 and is applied to ages 20–60; it is labeled. |
| `econ/totals/modeled_total.py`: `NOT_A_CARRIER_NULL`, `NOT_ESTABLISHED_FOR_GENE`, `technically_unresolved_pgx`, `_awareness_row`, `NOT_US_MARKETED` | PROD | A6 decisions (gates) | — |
| `econ/totals/modeled_total.py`: `PHENOTYPE_ZERO`, `DRUG_PHENOTYPE_ZERO`, `UNROUTED_ACTION`, `unreached_duplicate_reason` | PROD | A6 decisions (gates) | — |
| `econ/totals/modeled_total.py`: `_exposure`, `_per_exposed`, `_per_exposed_health`, `_scaled_health`, `_intake_names`, `decision_rows` | PROD | A6 decisions | — |
| `econ/totals/modeled_total.py`: `PRS_DECISIONS`, `CAD_IN_BAND`, `cad_statin_gate`, `_MUJWARA_*`, `_ARAGAM_*` | PROD | A6 CAD polygenic | The two values share the key `prs_cad_statin`; see `modeled_uncertainty`. |
| `econ/totals/modeled_total.py`: `POLYGENIC_EXPECTED`, `PolygenicExpected`, `polygenic_rows`, `TOP_DECILE_PERCENTILE`, `PRS_REFERENCE_AGES`, `PRS_AGE_TOLERANCE` | PROD | A6 other polygenic | In `polygenic_rows`, the branch that appends "sex taken as …" is unreachable: the same condition `continue`s earlier. The values are stored as dollars at λ = 100,000 and are not rescaled at the alternative WTP; the code declares this. |
| `econ/totals/modeled_total.py`: `WELLNESS_NULLS`, `WELLNESS_TRIAL`, `wellness_outside_trial` | PROD | Overview §1; A6 | — |
| `econ/totals/modeled_total.py`: `NO_CHANGE_IN_CARE`, `guideline_no_change`, `_NO_CHANGE_ONLY_IF`, `BENIGN_CURATED`, `_benign_curated`, `_no_model_route` | PROD | Overview §1; A8 curated routes | — |
| `econ/totals/modeled_total.py`: `QUEUE_RESEARCH`, `GENOTYPE_FIRST_GAP`, `UNANCHORED_ACTIONABLE`, `QUEUE_CONDITIONS`, `_unanchored_exclusion` | PROD | not documented (exclusion text, no arithmetic) | — |
| `econ/totals/modeled_total.py`: `PAYER_KEYS`, `NOT_HEADLINED`, `NOT_HEADLINED_REASON` | PROD | Overview §6 | — |
| `econ/totals/modeled_total.py`: `CarrierValue` (`at`, `interp`) | PROD | A7 carrier value | — |
| `econ/totals/modeled_total.py`: `_carrier_value` | PROD | A7 | — |
| `econ/totals/modeled_total.py`: `carrier_rows`, `_copy_number_gate`, `_allele_gate`, `_lof_evidence`, `_null_genotype`, `_identity_ok`, `_refused`, `_state` | PROD | A7 | — |
| `econ/totals/modeled_total.py`: `held_rows`, `HELD_VALUES` | PROD | A7 (display only) | The pediatric model content belongs to another drafter. |
| `econ/totals/modeled_total.py`: `_age_refusal`, `_within_max_age`, `_cv_within`, `_reference_at_birth`, `PEDIATRIC_MAX_AGE` | PROD | A7 | — |
| `econ/totals/modeled_total.py`: `model_basis`, `BASIS_PUBLISHED`, `BASIS_HYPOTHETICAL` | PROD | Overview §7 | — |
| `econ/totals/modeled_total.py`: `CARRIER_VALUES["carrier_fh"]` | PROD | A7 FH | — |
| `econ/totals/modeled_total.py`: `CARRIER_VALUES` Bennette `carrier_hcm_b45`, `carrier_arvc_b45`, `carrier_lqt_b45`, `carrier_mh_b45`; `_bennette` | PROD | A7 Bennette | All four are conditional, so they enter no total. |
| `econ/totals/modeled_total.py`: `CARRIER_VALUES["carrier_hboc"]`, `["carrier_lynch"]`, `["carrier_hboc_b45"]`, `["carrier_lynch_b45"]`, `carrier_msh6_gyn`, `carrier_pms2_gyn`, `_lynch_cv` rows, `_bp_cv` rows (BRCA2 prostate), `carrier_palb2_surveillance` | PROD | other drafter (cancer); the mechanism is reproduced in A7 | — |
| `econ/totals/modeled_total.py`: `CARRIER_VALUES["carrier_hh_male"]` | PROD | other drafter (iron) | — |
| `econ/totals/modeled_total.py`: `CARRIER_VALUES["carrier_xl_alport_early_raas"]` | PROD | other drafter (kidney) | — |
| `econ/totals/modeled_total.py`: `CARRIER_VALUES` `carrier_ped_*` (60 rows) | PROD | other drafter (pediatric registry) | — |
| `econ/totals/modeled_total.py`: `brca_age_scenario`, `_GUZ2020_ETABLE` | PROD | A7 HBOC scenario | Repeats the prevalence 0.00495 and the test price 200 as literals rather than reading `carrier_hboc`. |
| `econ/totals/modeled_total.py`: `_classify`, `lynch_published_strategy_comparison`, `_printed_icer`, `_strategy_name` | PROD | A7 (helper); the Lynch content belongs to another drafter | — |
| `econ/totals/modeled_total.py`: `brca_men_rows` | PROD | other drafter (cancer) | — |
| `econ/totals/modeled_total.py`: `classify_disease_rows`, `_finding`, `_haircut`, `_qaly_override`, `disease_inputs`, `ONE_ACTION_PER_DISEASE` | PROD | A6 disease pools | — |
| `econ/totals/modeled_total.py`: `drug_response_rows`, `pgx_inputs`, `_pgx_basis`, `_pgx_effect_citation` | PROD | A6 curated gene-drug rows | It reads the `PGX_ECONOMICS` event costs, which are 2024 USD, and applies no `price_factor`, inside a total declared in 2019 USD. |
| `econ/totals/modeled_total.py`: `structure_inputs` | PROD | Overview §3–4 | — |
| `econ/totals/modeled_total.py`: `prepare_scenario`, `_PREPARE_P_ANY` | PROD | A6 PREPARE | The P(any index drug) figure is an assumption, and is labeled as one. |
| `econ/totals/modeled_total.py`: CYP2C19 de-escalation block in `_build` | PROD | A6 de-escalation | — |
| `econ/totals/modeled_total.py`: `highest_defensible_scenario`, `one_per_decision`, `_model_rank`, `_lost_on`, `_cand`, `_PENETRANCE_RANK`, `_VALIDITY_CAVEATS`, `_APPLICABILITY_CAVEATS`, `_DECISION_GROUP`, `_EXPOSURE_GENES` | PROD | A6 selection | — |
| `econ/totals/modeled_total.py`: `build`, `_build`, `_attach_scenario_at_stated_age`, `ALT_WTP` | PROD | Overview §8 (end-to-end example) | — |
| `econ/totals/modeled_total.py`: `reproductive_information`, `reproductive_unresolved` | PROD | other drafter (reproductive) | — |

### econ/totals/health_economics.py (PROD; `pgx_economics` ACTIVE; `cohort_refusal_invariant` ACTIVE; `source_genre_refusal` ACTIVE; `signal_only_refusal` CONDITIONAL)

| Item | Reachability | Documented | Oddity |
|---|---|---|---|
| `econ/totals/health_economics.py`: `calculate_roi`, `calculate_npv`, `calculate_payback_months`, `NPV_HORIZON_YEARS` | PROD | A8 record | **Comment vs code:** the first paragraph of `calculate_npv`'s docstring says the benefit "accrues each year and is discounted"; the code books it once at the 3-year midpoint. The NPV horizon is 3 years while the personal sheet's is 10. |
| `econ/totals/health_economics.py`: `_live_discount_rate` | PROD | A8 record | — |
| `econ/totals/health_economics.py`: `_live_npv_horizon` | PROD | not documented (unused) | Defined and never called. |
| `econ/totals/health_economics.py`: `_econ_record` | PROD | A8 record | — |
| `econ/totals/health_economics.py`: `PGX_ECONOMICS` | PROD, ACTIVE | A8 PGx tree | (1) The DPYD entry holds two contradictory comments: the inline one says the costs are restated to 2024 (189.54 = 174.42 × 1.0867), and a later one says "Costs are Brooks's 2020 USD, not restated". The values are restated. (2) The CYP2C19 "SYNCED 2026-10-14" comment still describes `adr_cost` \$27,840 and `qaly_gain` 0.12, which the 2026-10-15 lifetime values (23,847.18 and 1.9957) replaced. (3) VKORC1 and CYP2D6 cite only CPIC dosing guidelines, which carry no cost or utility. (4) `p_rx` keeps round numbers that `econ/methods/exposure_semantics.py` (`PROPOSED_TEN_YEAR_P_RX`) has superseded; the code declares this. (5) The event costs are 2024 USD. |
| `econ/totals/health_economics.py`: `_pgx_findings`, `_is_actionable_pgx`, `PGX_NO_DECISION_DELTA`, `PGX_JOINT_DECISION`, `PGX_CONDITION`, `_pathway_effect_missing`, `_canonical_pgx_benefit_id` | PROD, ACTIVE | A8 PGx tree | — |
| `econ/totals/health_economics.py`: `analyze_health_economics` (dedup, refusal loop, registry rewrite, shared-cost allocation) | PROD | A8 | It deduplicates on a display string when no canonical id exists; the code documents this. |
| `econ/totals/health_economics.py`: `coi_key_for_finding`, `_COI_ROUTES`, `is_signal_only`, `_COI_SIGNAL_ONLY`, `_withheld_value` | PROD (`signal_only_refusal` CONDITIONAL) | A8 registry rewrite | `_COI_ROUTES` lists ("celiac", "Celiac") twice. |
| `econ/totals/health_economics.py`: `PRS_ECONOMICS`, `_prs_findings`, `_voi_not_valued` | PROD | A8 tables | All rows are refused; the figures are kept beside the refusal. |
| `econ/totals/health_economics.py`: `EXPANDED_PGS_ECONOMICS`, `_expanded_pgs_findings` | PROD | A8 tables | The table is keyed by label and the producer by slug, so no production row matches; the code says so. |
| `econ/totals/health_economics.py`: `HLA_ECONOMICS`, `_hla_findings`, `_hla_unvalued_reason`, `_HLA_TREE_INPUTS` | PROD | A8 tables | The code flags two citations: "Stamp 2016 CEA does not exist ([PMID 29272508](../SOURCES.md#pmid-29272508) is a review)", and "Chen 2011 CEA does not exist ([PMID 21428768](../SOURCES.md#pmid-21428768) is a screening cohort)". |
| `econ/totals/health_economics.py`: `CARRIER_ECONOMICS`, `_carrier_findings`, `_carrier_context_record`, `_carrier_coi_key`, `_unsupported_carrier_record`, `_is_reproductive_action`, `_is_carrier_state` | PROD (`identity_eligibility_gate` ACTIVE) | A8 tables (**inferred from code, not run**) | From the code order, an eligible carrier keeps its curated outcome (for example HH affected, \$60,000 and 1.5 QALY): the canonical gate (`econ_status`) `continue`s before the registry rewrite. This is unconfirmed by a run. |
| `econ/totals/health_economics.py`: `INTERACTION_ECONOMICS`, `_interaction_findings`, `INTERACTION_BENEFIT_IDS`, `_MTHFR_NOT_VALUED` | PROD | A8 tables | MTHFR's genre mismatch is code-flagged: [PMID 23288205](../SOURCES.md#pmid-23288205) is the guideline against testing. |
| `econ/totals/health_economics.py`: `APOE_E4_ECONOMICS`, `_apoe_findings` | PROD | A8 tables | It meets a guideline no-change (\$0) through `NO_CHANGE_IN_CARE["APOE"]`. |
| `econ/totals/health_economics.py`: `VO2MAX_ECONOMICS`, `_exercise_longevity_findings` | PROD | A8 tables (run) | When the caller supplies `vo2max_tier`, the flat curated figure is **booked**: \$40,000 outcome and \$2,000 a year, with no refusal and no anchor. No source field is present on the table. |
| `econ/totals/health_economics.py`: `ADDICTION_ECONOMICS`, `_addiction_findings`, `_match_econ_category`, `HYPOTHETICAL_SOURCES` | PROD | A8 tables | — |
| `econ/totals/health_economics.py`: `METAL_OXIDATIVE_ECONOMICS`, `_metal_oxidative_findings`, `_g6pd_not_valued` | PROD | A8 tables | — |
| `econ/totals/health_economics.py`: `MR_OUTCOME_COSTS`, `_MR_OUTCOME_KEY`, `_mr_outcome_costs`, `_mr_findings`, `_MR_NOT_VALUED` | PROD | A8 tables | — |
| `econ/totals/health_economics.py`: `NEUROCHEMISTRY_ECONOMICS`, `_neurochemistry_findings` | PROD | A8 tables | — |
| `econ/totals/health_economics.py`: `UROLOGIC_ECONOMICS`, `_urologic_findings`, `SHARED_BENEFIT_IDS` | PROD | A8 tables (run) | The record carries no `gene` field, so `guideline_no_change` never sees it. A CASR stone finding is booked at the Urologic anchor's \$525 here, while the modeled total values CASR at \$0 under `NO_CHANGE_IN_CARE`: two surfaces, two answers. |
| `econ/totals/health_economics.py`: `PHEWAS_CATEGORY_ECONOMICS`, `_phewas_findings`, `_PHEWAS_NOT_VALUED` | PROD | A8 tables | — |
| `econ/totals/health_economics.py`: `IMMUNOGENETICS_ECONOMICS`, `_immunogenetics_findings` | PROD | A8 tables | — |
| `econ/totals/health_economics.py`: `WELLNESS_ECONOMICS`, `_wellness_findings` | PROD (`source_genre_refusal` ACTIVE) | A8 tables | The JSON's `source_genre_refusal` note calls the Nutrition entry unverified. |
| `econ/totals/health_economics.py`: `DETOX_ECONOMICS`, `_detox_findings` | PROD | A8 tables | — |
| `econ/totals/health_economics.py`: `GUT_ECONOMICS`, `_gut_findings` | PROD | A8 tables | **Comment vs code:** the table says "valued through the registry Celiac anchor". The record's genes HLA-DQA1 and HLA-DQB1 are in `NO_CHANGE_IN_CARE`, so it becomes a guideline no-change (\$0) before the registry rewrite. A synthetic run confirmed this. |
| `econ/totals/health_economics.py`: `_clinical_variant_findings` | PROD | A8 tables | `outcome_value` is the anchor figure × a literal zygosity factor (0.50 homozygous, 0.25 otherwise). The field `prevalence` carries p × RRR, against the field contract that says prevalence is a population frequency. |
| `econ/totals/health_economics.py`: `_family_planning_findings`, `PARTNER_TESTING_COST`, `GENETIC_COUNSELING_COST`, `_AFFECTED_CHILD_COST_RETIRED` | PROD | other drafter (reproductive) | The retired table is frozen and unused; the code says so. |
| `econ/totals/health_economics.py`: `_top_drugs_findings` | PROD | A8 tables (a hypothetical source) | — |
| `econ/totals/health_economics.py`: `_corrected_cohort_items`, `_cohort_totals`, `_cohort_credited_ids`, `_row_benefit_id`, `scale_to_clinic`, `scale_to_payer`, `CLINIC_*`, `DEFAULT_*`, `COHORT_NOT_VALUED` | PROD (`cohort_refusal_invariant` ACTIVE) | A8 cohort projection | — |
| `econ/totals/health_economics.py`: `generate_economics_summary` | PROD | not documented (no production consumer; the code says so) | — |
| `econ/totals/health_economics.py`: `personal_terms`, `curated_projection`, `_adherence_for_category`, `_CATEGORY_ADHERENCE`, `cash_perspectives`, `analyze_personal_economics` | PROD | A8 personal sheet | Fixed 2026-11-22 (review Q10): `_midpoint_discount()` and `personal_horizon_years()` read the registry at call time, so registry overrides (PSA, tornado) reach the personal sheet; until then `_MIDPOINT_DISCOUNT` was frozen at import. |
| `econ/totals/health_economics.py`: `_T2D_COST`, `_T2D_QALY`, `_DPP_RRR`, `_DPP_COST_10YR`, `_PREDIAB_PROGRESSION_10YR`, `_STATIN_COST_10YR`, `_ANALYSIS_COST`, PhenoAge literals (15; 40,000; 1,500) | PROD | A8 personal sheet | These are unbound literals. `_T2D_COST` 85,000 and `_T2D_QALY` 2.0 duplicate the registry's `coi_t2d` and `qaly_loss_t2d` without reading them. |
| `econ/totals/health_economics.py`: `_mace_cost`, `_mace_qaly`, `_statin_rrr` | PROD | not documented (accessors; their consumer, PREVENT, is withheld) | — |
| `econ/totals/health_economics.py`: `PREVENT_EVIDENCE_STATE` | PROD | A8 personal sheet | — |
| `econ/totals/health_economics.py`: `build_cost_consequence_analysis` | PROD | A8 (no aggregation) | — |
| `econ/totals/health_economics.py`: `_qaly_decrement_for`, `_pen_posterior` | PROD | A8 tables | — |

### econ/totals/projected_value.py (PROD; no `econ/` call site found)

| Item | Reachability | Documented | Oddity |
|---|---|---|---|
| `econ/totals/projected_value.py`: `projected_values`, `entry_for`, `held_entry`, `_population_projection`, `_decisions_for`, `_no_change_for`, `_conditionals_for`, `STATES`, `INPUT_QUALITY`, `assumption_effect` | PROD | A9 | It mixes a 2019-USD evidence total with conditional values from `PROPOSED_TEN_YEAR_P_RX` and curated (unrestated) figures in one "projected" sum. It is labeled not the headline. |

### econ/decisions/ (PROD)

| Item | Reachability | Documented | Oddity |
|---|---|---|---|
| `econ/decisions/decision_economics.py`: `Valuation`, `Action`, `Decision`, `CandidateInformation`, `CostCeiling`, `InformationSet` | PROD | A10 | — |
| `econ/decisions/decision_registry.py`: `pgx_decisions`, `all_decisions` | PROD; called by VOI | A10 | **Comment vs code:** the docstring says that where switching "does NOT pay for itself -- clopidogrel at its sourced inputs" the information value is zero. At this commit the clopidogrel chain NMB is +139.36 per carrier, so switching pays and IV_G = 13.94 (scaled by p_rx 0.1). |
| `econ/decisions/decision_registry.py`: `hfe_decision` | PROD | other drafter (iron) | — |
| `econ/decisions/decision_registry.py`: `cascade_decision` | PROD | other drafter (reproductive) | — |

### econ/pathways/pgx/, econ/research/ (PGx)

| Item | Reachability | Documented | Oddity |
|---|---|---|---|
| `econ/pathways/pgx/pgx_pathways.py`: `DrugGenePathway`, `DRUG_GENE_PATHWAYS`, `CLOPIDOGREL_COMPONENTS`, `CLOPIDOGREL_*`, `ABACAVIR_*`, `DPYD_*`, `_usd2024` | PROD | A11 chain | All figures are in 2024 USD (`currency.TARGET_YEAR`), but λ is on a 2019 basis and the modeled total is in 2019 USD. Two price years run in one repository. |
| `econ/pathways/pgx/pgx_pathways.py`: `dpyd_variant_payoffs`, `DPYD_VARIANT_EFFECTS` | PROD | A11 scenarios | *13's rrr of 1.0 is a zero-event artifact; the code says so. |
| `econ/pathways/pgx/pgx_pathways.py`: `clopidogrel_lifetime_scenarios`, `abacavir_switch_scenarios` | PROD | A11 scenarios | — |
| `econ/pathways/pgx/pgx_pathways.py`: `is_actionable_phenotype`, `spec_for`, `summary_table`, `DECISION_IDENTITY`, `LUMPED_DECISIONS`, `canonical_decision`, `audit_decision_identity` | PROD | not documented (identity and routing, no arithmetic) | — |
| `econ/pathways/pgx/pgx_value_qualification.py`: `QUALIFICATION`, `resolve_cea_status`, `economic_value_must_be_refused`, `audit` | PROD | A11 gates | — |
| `econ/pathways/pgx/pgx_cea_resolution.py`: `KEYS`, `resolve`, `priceable`, `may_monetise_health`, `may_monetise_cost`, `divergences`, `p_rx_divergences`, `audit` | PROD | A11 gates | — |
| `econ/pathways/pgx/usual_care_comparator.py`: `COMPARATOR_ARMS`, `US_P2Y12_MIX`, `compare_to_popular_genetics`, `Comparability` | PROD | A11 comparators | It cites the POPular Genetics CEA as "Claassens … 2021", while `modeled_total` cites the same [PMID 34490590](../SOURCES.md#pmid-34490590) as "Claassens 2022". |
| `econ/research/conditional_pgx_model.py`: `build`, `Arm`, `ConditionalPgxResult`, `_effect_status` | **TOOL** | A11 (imported to verify; TPMT matched) | The module docstring says "used by tools only", consistent with the JSON. |
| `econ/research/linked_evidence.py`: `evaluate`, `LinkedDecision`, `Component` | **TEST** | A11 | — |

### econ/pathways/cardio/, testing/, eye/ (PROD)

| Item | Reachability | Documented | Oddity |
|---|---|---|---|
| `econ/pathways/cardio/lipid_evsi.py`: `evaluate`, `stratum_key`, `LipidEvsi` | PROD; called by VOI | A12 | (1) The docstring derives the threshold as 500/(0.27 × 235,000) = 0.79%; the code uses `statin_rrr_primary` 0.275, giving 0.774%. (2) `as_dict` lists [PMID 22607822](../SOURCES.md#pmid-22607822) ("statin relative risk reduction") as a source, but the parameter it reads, `statin_rrr_primary`, cites [PMID 35997724](../SOURCES.md#pmid-35997724). (3) The figure is an EVPPI on TC and HDL, not an EVSI; the code says so. |
| `econ/pathways/cardio/lipid_evsi.py`: `design_uncertainty` | PROD | A12 | It always raises NotImplementedError; the code says so. |
| `econ/pathways/cardio/prevent_domain.py`: `check_domain` | PROD (called from `wellness/bloodwork.py`) | A12 (support) | — |
| `econ/pathways/testing/test_substitution.py`: `substitution_value`, `SUBSTITUTED_TESTS` | PROD, `replacement_testing_economics` ACTIVE_UNDECLARED | A12 | `_CLFS_EFFECTIVE` is assigned twice. The rates are an "unverified transcription" of the CLFS; the code says so. |
| `econ/pathways/eye/keratoconus_wgs.py`: `calibrate`, `tier_risks`, `risk_at_percentile`, `ceiling_value`, `programme_cost`, `schedule`, `impact`, `person_assessment`, `INPUTS`, `CPT` | PROD; no `econ/` call site found | A12 | The CXL saving is restated to 2024 USD, and Rapuano's 2025 USD is not restated, both against a 2019-basis λ. `WTP` and `DISCOUNT` are module literals. The model's top-decile OR (4.31) differs from the published 3.85, which the code reports beside it. |
| `econ/pathways/eye/keratoconus_wgs.py`: `rare_variant_flags`, `_brittle_cornea`, `_polygenic`, `RARE_GENES`, `BCS` | PROD | not documented (reporting, no arithmetic) | — |

### econ/lifetime/ (TOOL / TEST; capability `lifetime_brca1_model` TOOL_ONLY)

| Item | Reachability | Documented | Oddity |
|---|---|---|---|
| `econ/lifetime/mortality.py`: `dataset`, `qx_table`, `qx_for_age`, `published_ex` | **TOOL** | A13 | — |
| `econ/lifetime/integration.py`: `weights`, `integrate`, `validate_weights`, `CycleCorrection`, `TailTreatment` | **TOOL** | A13 | — |
| `econ/lifetime/survival.py`: `survival_curve`, `life_years`, `delta_life_years`, `tail_treatment` | **TEST** | A13 (e50 matched) | — |
| `econ/lifetime/outputs.py`: `net_monetary_benefit`, result types, `headline_only`, `aggregate` | **TEST** | A13 | — |
| `econ/lifetime/composed_mortality.py`: `ComposedMortalityEffect`, `DPYD_TREATMENT_RELATED_DEATH` | **TEST** | A13 | **Comment vs code:** the `equation` string reads "per_carrier_case_fatality x (1 - dose_reduction_effect)", which would give 0.0023. `point_estimate` multiplies the components, 0.023 × 0.90 = 0.0207, which matches the stated outcome "death averted". |
| `econ/lifetime/dataset_registry.py`: `DATASETS`, `production_dataset`, `get` | **TOOL** | A13 (registry) | — |
| `econ/lifetime/archetype_scorecard.py`: `CANDIDATES`, `SELECTED` | **TOOL** | A13 (registry) | — |
| `econ/lifetime/brca1/penetrance.py`: (`cumulative_to`, `conditional_remaining_risk`, `annual_hazard`, `BREAST`, `OVARIAN`) | **TEST** | A13 (summary); cancer content belongs to another drafter | — |
| `econ/lifetime/brca1/states.py`: (`advance`, `hazard_to_probability`, `CycleHazards`) | **TOOL** | A13 (summary) | — |
| `econ/lifetime/brca1/decision_problem.py` and `econ/lifetime/brca1/mortality_hr_audit.py` (the typed decision problem; the hazard-ratio audit) | **TEST** | A13 (summary) | — |

### econ/qualification/additivity.py, double_counting.py (PROD)

| Item | Reachability | Documented | Oddity |
|---|---|---|---|
| `econ/qualification/additivity.py`: `assess`, `_assess`, `claim_of`, `_overlaps`, `_groups`, `_subtotal`, `total`, `rounded`, `refusal_text`, `perspective_parse`, `perspective_of`, `cost_scope_of`, `stage_class_of`, `BASIS_REFUSES`, `UNVERIFIABLE_BY_TIER` | PROD; called by `modeled_total._build` | A14 | — |
| `econ/qualification/double_counting.py`: `LEDGER`, `clusters`, `collisions`, `credited`, `cluster_value`, `unresolved_clusters`, `deduplicated_total`, `naive_total`, `suppressed`, `audit` | PROD | A14 | The ledger's claimed values (PRS CAD 250,000, LDLR 200,000 and others) are static copies of legacy curated figures, not read from the current tables. |
| `econ/qualification/double_counting.py`: `EconomicConstruct`, `AggregationRole`, `EconomicIdentity`, `CreditRecord`, `assert_unique_credit`, `aggregate_credits`, `aggregate_results`, `credit_record_from_result` | PROD | A14 | — |

### econ/attribution/ (PROD)

| Item | Reachability | Documented | Oddity |
|---|---|---|---|
| `econ/attribution/economic_attribution.py`: `economic_attribution` (`Perspective`, `AttributedQuantity`, `assert_renderable`, `assert_aggregatable`, `attribution_audit`) | PROD | A15 (contracts) | Its docstring cites code defects by file and line number, references that go stale. |
| `econ/attribution/producer_attribution.py`: `producer_attribution` (`PRODUCERS`, `attribute`, `CURATED_FACTS`, `probe_curated_gaps`, `curated_migration_audit`, `scope_enforceability`) | PROD | A15 (contracts) | — |
| `econ/attribution/attribution_status.py`: `attribution_status` (`REFUTED_PATHWAYS`, `verdict_for`, `is_refuted`) | PROD | A15 (contracts) | — |

### Cross-cutting findings

1. **Two price years.** `econ/totals/modeled_total.py` (`PRICE_YEAR` = 2019) restates source costs to 2019. `econ/parameters/currency.py` (`TARGET_YEAR` = 2024) moves the PGx chains, the `PGX_ECONOMICS` event costs and the keratoconus saving to 2024. `drug_response_rows` then puts the 2024-USD `PGX_ECONOMICS` costs into the 2019-USD modeled total without restatement.
2. **Duplicated constants.** The discount rate 0.03 is set in `engine` (from the registry), `markov.DISCOUNT_RATE`, `frontier.DISCOUNT_RATE`, `health_economics.DISCOUNT_RATE` and `keratoconus_wgs.DISCOUNT`. WTP 100,000 is set in the registry, `frontier.WTP_BASE`, `decision_registry.WTP`, `health_economics.VALUE_PER_QALY`, `keratoconus_wgs.WTP`, the `markov` default and the `conditional_pgx_model` default. Only the registry copy moves under a sensitivity override.
3. **Stale reachability note.** The JSON's `dpyd_fluoropyrimidine_pathway` note says "PGX_ECONOMICS has no DPYD key, so _pgx_findings skips it". At this commit `PGX_ECONOMICS["DPYD"]` exists (added 2026-10-15) and books \$55 per intermediate metabolizer, so the JSON is stale. The JSON's `markov_cohort_model` names `econ.markov` only; the life-table Markov in `econ.methods.engine.run_markov` is also production-imported and has no capability entry.
4. **PMIDs.** Only the PMIDs the code itself flags are listed, and none was verified externally:
   - `econ/parameters/params.py` records that [PMID 32229578](../SOURCES.md#pmid-32229578) (removed from `coi_breast_ovarian` and `coi_colorectal`) and [PMID 16855125](../SOURCES.md#pmid-16855125) (removed from the utility parameters) were wrong elements. The "reported correct values" 32522832 and 16855129 were deliberately not adopted, and the utilities now cite a DOI only.
   - `HLA_ECONOMICS` and `penetrance_horizon` record the nonexistent "Stamp 2016", "Chen 2011" and "Kazi 2017" CEAs (see the rows above).
   - The only internal inconsistency found: the same paper ([PMID 34490590](../SOURCES.md#pmid-34490590)) is dated 2021 in one module and 2022 in another.
5. **NOTATION alignment.**
   - NOTATION's perspective row ("payer, person, full") maps to `payer_cost`, the person's `nmb`, and `nmb_full_cost` on pediatric registry rows only.
   - NOTATION's tier row lists `synthetic` beside the three tiers; in code, `synthetic` is a mortality-input tier only.
   - The label "Hypothetical, based on assumptions" is not stamped on every assumption-based modeled-total row. The status vocabulary carries that meaning instead.
6. **Reading scope.** I read beyond the allowed directories by mistake. Repository-wide greps looked for callers in `tools/`, `pipeline/` and `tests/`, and I opened one test file to check a tolerance. Nothing from those reads is cited here; call sites are given for `econ/` only, and reachability comes from the JSON.


## Checklist B. The pediatric registry and the condition models

Commit 7e5bc53b, read-only. Reachability is the `module_seed_class` entry of `validation/production_reachability.json` for the item's module (PROD_IMPORTED = in the production import closure, not individually traced as ACTIVE). Every root-level `econ/<name>.py` file that only re-exports a moved module (`# GENOMELENS-MOVED-MODULE-SHIM`) is classed TEST_ONLY there and holds no code of its own; the aliases are `econ.pediatric_models`, `econ.pediatric_models_wave1`, `econ.pediatric_models_hh`, `econ.pediatric_registry_values`, `econ.alport_lifecourse`, `econ.alport_pathway`, `econ.hfe_degraaff2017`, `econ.hfe_induction_course`, `econ.hfe_iron_pathways`, `econ.hfe_joint_decision`, `econ.lynch_surveillance`, `econ.palb2_surveillance`, `econ.brca_men`, `econ.brca2_male_prostate`, `econ.monogenic_comparator`. "Doc" names the section of [pediatric-and-conditions.md](pediatric-and-conditions.md). One line per function, class or table; a model's one-line private getters (such as `_gv`, `_hht_v`, `_otc_v`, `_hfi_g`) are listed on the line of the model they serve, and constant families written with `*` (for example `SENS_*`) are one line.

### Summary of oddities (details in the rows below)

1. `data/pediatric_registry/formula_review.json`: all 29 models have `reviewed_by`, `reviewed_on`, `checks_passed` and `notes` null. No model has the project's formula sign-off.
2. `data/pediatric_registry/research_grade_audit.json` (2026-10-05, 18 researched models "research grade (practical)") predates and disagrees with `research_grade.json` (0 / 11 / 18: no `RESEARCH_GRADE`, 11 `RESEARCH_GRADE_UNVALIDATED`, 18 `DEVELOPMENTAL`). The older file is stale.
3. The registry's `net_monetary_benefit_full_cost` subtracts 2024-dollar costs from a λ stated on a 2019 basis; the engine's `nmb_full_cost` restates the payer cost by $f_p(2024) = 0.88396$. Same row, two figures (retinoblastoma 31,840 against 38,769.18). The engine also reads the QALY rounded to 4 decimals (91,520 against 91,516).
4. Discounting conventions differ by model (end-of-year, start-of-year, mid-year, continuous at a nominal 3%, survival-folded rate, none for Dravet).
5. PMID 39400486 is cited as "Olson 2024" (long QT and CPVT `surveillance_cost_year`); `citations.json` has Olson M 2025. PMID 24076416 is "Beinhardt 2013" in Wilson `transplant_age` and "Beinhardt 2014" elsewhere; `citations.json` has 2014. Not corrected.
6. `NF2_SCENARIOS` hard-code `effect_per_year` = 0.01 × 18/26 and 0.01 × 18/23, written when the base was 0.01. The 2026-10-30 base is 0.00014, so the two scenarios labeled "benefit held at the base-case size" run about 49 times the base effect.
7. `econ/pathways/cancer/palb2_surveillance.py` docstring: "roughly \$285,000 per QALY at 30"; the code's `per_carrier(30)` gives an ICER of 310,433.
8. Parameters a function never reads: CTX `horizon`; NF2 `result_day` and five yield-chain inputs; informational `uptake`, `assay_sensitivity`, `sens_short_variant`, `screen_uptake`, `indirect_saving_pv`, `programme_cost_per_newborn_gbp` in eight models; TP53's ten adult-block keys. TP53's other adult keys are read but multiplied out (no effect), while the round-3 comment says "no term reads them".
9. OTC: at the registry-wide 34-day result every neonatal-onset crisis (by day 28) comes first, so the neonatal-male group is inert at base; the round-2 basis of `early_start_male` says "break-even about 0.036", the current one-way break-even is 0.0415.
10. CHI: `delay_saturation_days` (11, set 2026-10-30) is below both the base result day (34) and the rapid scenario's (13), so the delayed-presenter term is zero in both and only late presenters benefit.
11. HHT ACVRL1 is a priced engine row with a negative person value (−140).
12. Gaucher: `d_sym` (0.10) < `d_iv` (0.16), so every treated year lowers QALYs; the held row is negative by construction at base.
13. The pediatric HFE row (3% to birth) and the adult `carrier_hh_male` row (the source's 5% to the identification age) share the decision key `hfe_venesection`.
14. Analyst scenarios charge `assay_cost` in the per-100,000-births figures (`scenario_results`) but not in the per-child slot (sequencing sunk).
15. `econ/parameters/pediatric_registry_values.py`: the Kunst 2022 TP53 fallback row is built only when rank 11 is not modeled; ped011 is modeled at this commit, so the path is inert.

### econ/research/pediatric_models.py (TOOL_ONLY)

| Item | Kind | Reachability | Status | Oddity |
|---|---|---|---|---|
| `annuity` | helpers | TOOL_ONLY | documented (B.0.4, B.0.2) | none |
| `nmb` | helpers | TOOL_ONLY | documented (B.0.4, B.0.2) | none |
| `R` | helpers | TOOL_ONLY | documented (B.0.4, B.0.2) | none |
| `LAMBDA` | helpers | TOOL_ONLY | documented (B.0.4, B.0.2) | none |
| `cost_factor` | price restatement | TOOL_ONLY | documented (B.0.3) | `restate` restates every tagged cost whatever the model's registration; the legacy rule is enforced in `_research` |
| `cost_factor` (one shared index since P2.0) | price restatement | TOOL_ONLY | documented (B.0.3) | `restate` restates every tagged cost whatever the model's registration; the legacy rule is enforced in `_research` |
| `COST_YEAR` | price restatement | TOOL_ONLY | documented (B.0.3) | `restate` restates every tagged cost whatever the model's registration; the legacy rule is enforced in `_research` |
| `restate` | price restatement | TOOL_ONLY | documented (B.0.3) | `restate` restates every tagged cost whatever the model's registration; the legacy rule is enforced in `_research` |
| `evaluate` | price restatement | TOOL_ONLY | documented (B.0.3) | `restate` restates every tagged cost whatever the model's registration; the legacy rule is enforced in `_research` |
| `sources_of` | citation parser | TOOL_ONLY | documented (used for the parameter tables) | none |
| `split` | perspective split | TOOL_ONLY | documented (B.0.2) | only GLUT1 and HFI carry a household cost |
| `HOUSEHOLD` | perspective split | TOOL_ONLY | documented (B.0.2) | only GLUT1 and HFI carry a household cost |
| `_glut1_household` | perspective split | TOOL_ONLY | documented (B.0.2) | only GLUT1 and HFI carry a household cost |
| `with_` | one-way analysis | TOOL_ONLY | documented (B.0.6) | the break-even is in the stored (unrestated) units of the parameter |
| `breakeven` | one-way analysis | TOOL_ONLY | documented (B.0.6) | the break-even is in the stored (unrestated) units of the parameter |
| `psa` | PSA and HEMA quantities | TOOL_ONLY | documented (B.0.6) | triangular draws, independent; ranges "mostly assume a benefit exists" (the code's own caveat) |
| `_hema_from_nmbs` | PSA and HEMA quantities | TOOL_ONLY | documented (B.0.6) | triangular draws, independent; ranges "mostly assume a benefit exists" (the code's own caveat) |
| `YIELD_PARAMS` | yield-paired value per newborn | TOOL_ONLY | documented (B.0.6) | Gorlin only |
| `_nmb_at_yield` | yield-paired value per newborn | TOOL_ONLY | documented (B.0.6) | Gorlin only |
| `run` | build the economist models and registry slots | TOOL_ONLY | documented (B.0.1, B.0.2) | live outputs equal the frozen JSON for all 29 models at 7e5bc53b |
| `slots` | build the economist models and registry slots | TOOL_ONLY | documented (B.0.1, B.0.2) | live outputs equal the frozen JSON for all 29 models at 7e5bc53b |
| `retinoblastoma` | model | TOOL_ONLY | documented (B.1) | none |
| `RB_BASE` | table | TOOL_ONLY | documented (B.1) | none |
| `long_qt` | model | TOOL_ONLY | documented (B.1) | PMID 39400486 "Olson 2024" vs 2025 in `citations.json` |
| `LQT_BASE` | table | TOOL_ONLY | documented (B.1) | PMID 39400486 "Olson 2024" vs 2025 in `citations.json` |
| `neonatal_diabetes` | model | TOOL_ONLY | documented (B.1) | `qaly_loss_dka` re-tiered twice (gap closure proxy 0.05, then assumption 0.05) |
| `NDM_BASE` | table | TOOL_ONLY | documented (B.1) | `qaly_loss_dka` re-tiered twice (gap closure proxy 0.05, then assumption 0.05) |
| `ctx` | model | TOOL_ONLY | documented (B.1) | `horizon` never read; `qaly_gain` 6.0 literal, 3.4 gap closure, 3.0 from the 2026-10-30 pass |
| `_ctx_dose_share` | model | TOOL_ONLY | documented (B.1) | `horizon` never read; `qaly_gain` 6.0 literal, 3.4 gap closure, 3.0 from the 2026-10-30 pass |
| `CTX_CHILD_WEIGHT_KG` | table | TOOL_ONLY | documented (B.1) | `horizon` never read; `qaly_gain` 6.0 literal, 3.4 gap closure, 3.0 from the 2026-10-30 pass |
| `CTX_BASE` | table | TOOL_ONLY | documented (B.1) | `horizon` never read; `qaly_gain` 6.0 literal, 3.4 gap closure, 3.0 from the 2026-10-30 pass |
| `apc` | model | TOOL_ONLY | documented (B.1) | its two costs replaced 2026-10-30 (decision D-020) |
| `APC_BASE` | table | TOOL_ONLY | documented (B.1) | its two costs replaced 2026-10-30 (decision D-020) |
| `cpvt` | model | TOOL_ONLY | documented (B.1) | same surveillance-cost proxy and PMID year issue as long QT |
| `CPVT_BASE` | table | TOOL_ONLY | documented (B.1) | same surveillance-cost proxy and PMID year issue as long QT |
| `glut1` | model | TOOL_ONLY | documented (B.1) | one midpoint discount factor $v^{y/2}$ for all flows |
| `GLUT1_BASE` | table | TOOL_ONLY | documented (B.1) | one midpoint discount factor $v^{y/2}$ for all flows |
| `xlh` | model | TOOL_ONLY | documented (B.1) | X-linked: held and never built by the engine |
| `XLH_BASE` | table | TOOL_ONLY | documented (B.1) | X-linked: held and never built by the engine |
| `wilson` | model | TOOL_ONLY | documented (B.1) | PMID 24076416 "Beinhardt 2013" in `transplant_age` vs "Beinhardt 2014" elsewhere |
| `WILSON_BASE` | table | TOOL_ONLY | documented (B.1) | PMID 24076416 "Beinhardt 2013" in `transplant_age` vs "Beinhardt 2014" elsewhere |
| `vhl` | model | TOOL_ONLY | documented (B.1) | `horizon` cancels algebraically (read, no effect) |
| `VHL_BASE` | table | TOOL_ONLY | documented (B.1) | `horizon` cancels algebraically (read, no effect) |
| `dravet` | model | TOOL_ONLY | documented (B.1) | no discounting in any term |
| `DRAVET_BASE` | table | TOOL_ONLY | documented (B.1) | no discounting in any term |
| `tsc` | model | TOOL_ONLY | documented (B.1) | spasms term overstated about 1.75 times (the code's own batch-2 note); `_fix_tsc_citation` corrected a Lo 2021/2022 mix-up in a basis |
| `TSC_BASE` | table | TOOL_ONLY | documented (B.1) | spasms term overstated about 1.75 times (the code's own batch-2 note); `_fix_tsc_citation` corrected a Lo 2021/2022 mix-up in a basis |
| `rpe65` | model | TOOL_ONLY | documented (B.1) | `price_drug` deliberately nominal (not restated); `k_vf_loss` inert at base (`w_vf` 0); three informational keys unread |
| `_rpe65_gain` | model | TOOL_ONLY | documented (B.1) | `price_drug` deliberately nominal (not restated); `k_vf_loss` inert at base (`w_vf` 0); three informational keys unread |
| `RPE65_BASE` | table | TOOL_ONLY | documented (B.1) | `price_drug` deliberately nominal (not restated); `k_vf_loss` inert at base (`w_vf` 0); three informational keys unread |
| `_revise_rpe65` | model | TOOL_ONLY | documented (B.1) | `price_drug` deliberately nominal (not restated); `k_vf_loss` inert at base (`w_vf` 0); three informational keys unread |
| `tp53` | model | TOOL_ONLY | documented (B.1) | adult block computed and multiplied out (comment says "no term reads them"); start-of-year discounting |
| `tp53_child` | model | TOOL_ONLY | documented (B.1) | adult block computed and multiplied out (comment says "no term reads them"); start-of-year discounting |
| `_pv_years` | model | TOOL_ONLY | documented (B.1) | adult block computed and multiplied out (comment says "no term reads them"); start-of-year discounting |
| `TP53_BASE` | table | TOOL_ONLY | documented (B.1) | adult block computed and multiplied out (comment says "no term reads them"); start-of-year discounting |
| `TP53_ADULT_ONLY` | table | TOOL_ONLY | documented (B.1) | adult block computed and multiplied out (comment says "no term reads them"); start-of-year discounting |
| `_revise_tp53` | model | TOOL_ONLY | documented (B.1) | adult block computed and multiplied out (comment says "no term reads them"); start-of-year discounting |
| `gorlin` | model | TOOL_ONLY | documented (B.1) | three of the paired caps never bind at base; `mri_cost_*` price year removed in round 3 |
| `gorlin_by_gene` | model | TOOL_ONLY | documented (B.1) | three of the paired caps never bind at base; `mri_cost_*` price year removed in round 3 |
| `_gorlin_ptch1` | model | TOOL_ONLY | documented (B.1) | three of the paired caps never bind at base; `mri_cost_*` price year removed in round 3 |
| `_gorlin_sufu` | model | TOOL_ONLY | documented (B.1) | three of the paired caps never bind at base; `mri_cost_*` price year removed in round 3 |
| `_gl_unknown_only` | model | TOOL_ONLY | documented (B.1) | three of the paired caps never bind at base; `mri_cost_*` price year removed in round 3 |
| `_gl_pmb_sufu` | model | TOOL_ONLY | documented (B.1) | three of the paired caps never bind at base; `mri_cost_*` price year removed in round 3 |
| `_gl_pmb_ptch1` | model | TOOL_ONLY | documented (B.1) | three of the paired caps never bind at base; `mri_cost_*` price year removed in round 3 |
| `_gl_pbcc_ptch1` | model | TOOL_ONLY | documented (B.1) | three of the paired caps never bind at base; `mri_cost_*` price year removed in round 3 |
| `_ann` | model | TOOL_ONLY | documented (B.1) | three of the paired caps never bind at base; `mri_cost_*` price year removed in round 3 |
| `_gv` | model | TOOL_ONLY | documented (B.1) | three of the paired caps never bind at base; `mri_cost_*` price year removed in round 3 |
| `GORLIN_BASE` | table | TOOL_ONLY | documented (B.1) | three of the paired caps never bind at base; `mri_cost_*` price year removed in round 3 |
| `_revise_gorlin` | model | TOOL_ONLY | documented (B.1) | three of the paired caps never bind at base; `mri_cost_*` price year removed in round 3 |
| `marfan` | model | TOOL_ONLY | documented (B.1) | `share_known_family` 0.5 (round 2) replaced by 0.163 (2026-10-30) |
| `_disc` | model | TOOL_ONLY | documented (B.1) | `share_known_family` 0.5 (round 2) replaced by 0.163 (2026-10-30) |
| `MARFAN_BASE` | table | TOOL_ONLY | documented (B.1) | `share_known_family` 0.5 (round 2) replaced by 0.163 (2026-10-30) |
| `aadc` | model | TOOL_ONLY | documented (B.1) | continuous discounting $e^{-0.03t}$ (an effective 3.05%); UK utilities and caregiver terms inert at base; `u_bsc` negative |
| `_aadc_path` | model | TOOL_ONLY | documented (B.1) | continuous discounting $e^{-0.03t}$ (an effective 3.05%); UK utilities and caregiver terms inert at base; `u_bsc` negative |
| `_aadc_pv` | model | TOOL_ONLY | documented (B.1) | continuous discounting $e^{-0.03t}$ (an effective 3.05%); UK utilities and caregiver terms inert at base; `u_bsc` negative |
| `AADC_BASE` | table | TOOL_ONLY | documented (B.1) | continuous discounting $e^{-0.03t}$ (an effective 3.05%); UK utilities and caregiver terms inert at base; `u_bsc` negative |
| `pde` | model | TOOL_ONLY | documented (B.1) | mid-year discounting; `u_life` inert (`p_death_pre_dx` 0) |
| `_pde_pv` | model | TOOL_ONLY | documented (B.1) | mid-year discounting; `u_life` inert (`p_death_pre_dx` 0) |
| `_pde_ncdf` | model | TOOL_ONLY | documented (B.1) | mid-year discounting; `u_life` inert (`p_death_pre_dx` 0) |
| `_pde_dw_mean` | model | TOOL_ONLY | documented (B.1) | mid-year discounting; `u_life` inert (`p_death_pre_dx` 0) |
| `_pde_p_id` | model | TOOL_ONLY | documented (B.1) | mid-year discounting; `u_life` inert (`p_death_pre_dx` 0) |
| `PDE_BASE` | table | TOOL_ONLY | documented (B.1) | mid-year discounting; `u_life` inert (`p_death_pre_dx` 0) |
| `chi` | model | TOOL_ONLY | documented (B.1) | see oddity 10; start-of-year discounting; diabetes branch inert (`p_subtotal_avoided` 0) |
| `_chi_pv` | model | TOOL_ONLY | documented (B.1) | see oddity 10; start-of-year discounting; diabetes branch inert (`p_subtotal_avoided` 0) |
| `_chi_exp` | model | TOOL_ONLY | documented (B.1) | see oddity 10; start-of-year discounting; diabetes branch inert (`p_subtotal_avoided` 0) |
| `CHI_BASE` | table | TOOL_ONLY | documented (B.1) | see oddity 10; start-of-year discounting; diabetes branch inert (`p_subtotal_avoided` 0) |
| `hht` | model | TOOL_ONLY | documented (B.1) | the `p_ich_untreated` basis itself says it is inconsistent with `age_ich`; `cost_early_mgmt_shift` 0 at base; ACVRL1 negative |
| `hht_eng` | model | TOOL_ONLY | documented (B.1) | the `p_ich_untreated` basis itself says it is inconsistent with `age_ich`; `cost_early_mgmt_shift` 0 at base; ACVRL1 negative |
| `hht_acvrl1` | model | TOOL_ONLY | documented (B.1) | the `p_ich_untreated` basis itself says it is inconsistent with `age_ich`; `cost_early_mgmt_shift` 0 at base; ACVRL1 negative |
| `hht_smad4` | model | TOOL_ONLY | documented (B.1) | the `p_ich_untreated` basis itself says it is inconsistent with `age_ich`; `cost_early_mgmt_shift` 0 at base; ACVRL1 negative |
| `_hht_gene` | model | TOOL_ONLY | documented (B.1) | the `p_ich_untreated` basis itself says it is inconsistent with `age_ich`; `cost_early_mgmt_shift` 0 at base; ACVRL1 negative |
| `_hht_u_share` | model | TOOL_ONLY | documented (B.1) | the `p_ich_untreated` basis itself says it is inconsistent with `age_ich`; `cost_early_mgmt_shift` 0 at base; ACVRL1 negative |
| `_hht_sev_factor` | model | TOOL_ONLY | documented (B.1) | the `p_ich_untreated` basis itself says it is inconsistent with `age_ich`; `cost_early_mgmt_shift` 0 at base; ACVRL1 negative |
| `_hht_qaly_loss_pavm_event` | model | TOOL_ONLY | documented (B.1) | the `p_ich_untreated` basis itself says it is inconsistent with `age_ich`; `cost_early_mgmt_shift` 0 at base; ACVRL1 negative |
| `_hht_qaly_loss_ich` | model | TOOL_ONLY | documented (B.1) | the `p_ich_untreated` basis itself says it is inconsistent with `age_ich`; `cost_early_mgmt_shift` 0 at base; ACVRL1 negative |
| `_hht_ann` | model | TOOL_ONLY | documented (B.1) | the `p_ich_untreated` basis itself says it is inconsistent with `age_ich`; `cost_early_mgmt_shift` 0 at base; ACVRL1 negative |
| `_hht_df` | model | TOOL_ONLY | documented (B.1) | the `p_ich_untreated` basis itself says it is inconsistent with `age_ich`; `cost_early_mgmt_shift` 0 at base; ACVRL1 negative |
| `_hht_v` | model | TOOL_ONLY | documented (B.1) | the `p_ich_untreated` basis itself says it is inconsistent with `age_ich`; `cost_early_mgmt_shift` 0 at base; ACVRL1 negative |
| `HHT_BASE` | table | TOOL_ONLY | documented (B.1) | the `p_ich_untreated` basis itself says it is inconsistent with `age_ich`; `cost_early_mgmt_shift` 0 at base; ACVRL1 negative |
| `_revise_hht` | model | TOOL_ONLY | documented (B.1) | the `p_ich_untreated` basis itself says it is inconsistent with `age_ich`; `cost_early_mgmt_shift` 0 at base; ACVRL1 negative |
| `otc` | model | TOOL_ONLY | documented (B.1) | see oddity 9; `_OTC_R` hard-codes 0.03 rather than reading `R` |
| `_otc_groups` | model | TOOL_ONLY | documented (B.1) | see oddity 9; `_OTC_R` hard-codes 0.03 rather than reading `R` |
| `_otc_p_onset_after` | model | TOOL_ONLY | documented (B.1) | see oddity 9; `_OTC_R` hard-codes 0.03 rather than reading `R` |
| `_otc_loss` | model | TOOL_ONLY | documented (B.1) | see oddity 9; `_OTC_R` hard-codes 0.03 rather than reading `R` |
| `_otc_annuity` | model | TOOL_ONLY | documented (B.1) | see oddity 9; `_OTC_R` hard-codes 0.03 rather than reading `R` |
| `_otc_v` | model | TOOL_ONLY | documented (B.1) | see oddity 9; `_OTC_R` hard-codes 0.03 rather than reading `R` |
| `otc_by_group` | model | TOOL_ONLY | documented (B.1) | see oddity 9; `_OTC_R` hard-codes 0.03 rather than reading `R` |
| `_OTC_R` | model | TOOL_ONLY | documented (B.1) | see oddity 9; `_OTC_R` hard-codes 0.03 rather than reading `R` |
| `OTC_BASE` | table | TOOL_ONLY | documented (B.1) | see oddity 9; `_OTC_R` hard-codes 0.03 rather than reading `R` |
| `_revise_otc` | model | TOOL_ONLY | documented (B.1) | see oddity 9; `_OTC_R` hard-codes 0.03 rather than reading `R` |
| `YIELD` | birth yields | TOOL_ONLY | documented (B.0.6; per model in the outputs) | per-birth genotype frequencies, mostly adult gnomAD carriers |
| `MODELS` | registry of model functions | TOOL_ONLY | documented (B.0.1) | 29 entries after wave 1 and HH register |
| `RANGES` | one-way and PSA tables | TOOL_ONLY | documented (B.0.6) | edited by many passes; `_research` widens a one-way range to contain the PSA range |
| `PSA_RANGES` | one-way and PSA tables | TOOL_ONLY | documented (B.0.6) | edited by many passes; `_research` widens a one-way range to contain the PSA range |
| `SCENARIOS` | labeled scenarios | TOOL_ONLY | documented (per model) | NF2 entries stale (oddity 6) |
| `BY_GENE` | per-gene reporting | TOOL_ONLY | documented (Gorlin, HHT, OTC, Stickler) | none |
| `SLOT_META` | decision, comparator, gates, status | TOOL_ONLY | documented (per model) | engine gates for CHI, neonatal diabetes, Marfan, HHT, Gorlin |
| `REPLACED` | change ledger and replacement | TOOL_ONLY | documented (B.0.5) | none |
| `_replace` | change ledger and replacement | TOOL_ONLY | documented (B.0.5) | none |
| `_apply_gap_closure` | revision pass 2026-10-05 | TOOL_ONLY | documented (B.0.5) | overrides 30+ literals in the first twelve models |
| `_set_range` | range repair | TOOL_ONLY | documented (B.0.5) | none |
| `_repair_ranges` | range repair | TOOL_ONLY | documented (B.0.5) | none |
| `PRICE_YEARS` | price-year registry | TOOL_ONLY | documented (B.0.3) | 22 of 29 models registered; the legacy seven carry only 2024-2026 tags |
| `PRICE_YEAR_UNSTATED` | price-year registry | TOOL_ONLY | documented (B.0.3) | 22 of 29 models registered; the legacy seven carry only 2024-2026 tags |
| `_stamp_price_years` | price-year registry | TOOL_ONLY | documented (B.0.3) | 22 of 29 models registered; the legacy seven carry only 2024-2026 tags |
| `_revise_round2` | revision pass | TOOL_ONLY | documented (B.0.5) | one 34-day turnaround for every model |
| `RESULT_DAY_US` | revision pass | TOOL_ONLY | documented (B.0.5) | one 34-day turnaround for every model |
| `RESULT_DAY_RAPID` | revision pass | TOOL_ONLY | documented (B.0.5) | one 34-day turnaround for every model |
| `RESULT_DAY_PARAM` | revision pass | TOOL_ONLY | documented (B.0.5) | one 34-day turnaround for every model |
| `_result_day_value` | revision pass | TOOL_ONLY | documented (B.0.5) | one 34-day turnaround for every model |
| `_retag` | revision pass | TOOL_ONLY | documented (B.0.5) | one 34-day turnaround for every model |
| `_drop_range` | revision pass | TOOL_ONLY | documented (B.0.5) | one 34-day turnaround for every model |
| `_revise_round3` | revision pass 2026-10-09 | TOOL_ONLY | documented (B.0.5) | sets `MODELS["tp53"]` to the child-only function |
| `_retag3` | revision pass 2026-10-09 | TOOL_ONLY | documented (B.0.5) | sets `MODELS["tp53"]` to the child-only function |
| `_note3` | revision pass 2026-10-09 | TOOL_ONLY | documented (B.0.5) | sets `MODELS["tp53"]` to the child-only function |
| `_floor3` | revision pass 2026-10-09 | TOOL_ONLY | documented (B.0.5) | sets `MODELS["tp53"]` to the child-only function |
| `_unstamp3` | revision pass 2026-10-09 | TOOL_ONLY | documented (B.0.5) | sets `MODELS["tp53"]` to the child-only function |
| `scenario_params` | analyst-scenario model | TOOL_ONLY | documented (B.2) | uses the scenario's own `lam` (100,000 in all 50) |
| `scenario_slot` | analyst-scenario model | TOOL_ONLY | documented (B.2) | uses the scenario's own `lam` (100,000 in all 50) |
| `SCEN_META` | scenario tables | TOOL_ONLY | documented (B.2) | a sourced value always beats a scaled one |
| `ADDED_BESIDE` | scenario tables | TOOL_ONLY | documented (B.2) | a sourced value always beats a scaled one |
| `SCEN_SOURCED` | scenario tables | TOOL_ONLY | documented (B.2) | a sourced value always beats a scaled one |
| `SCEN_GATES` | scenario tables | TOOL_ONLY | documented (B.2) | a sourced value always beats a scaled one |
| `SCEN_PARAM_NAMES` | scenario tables | TOOL_ONLY | documented (B.2) | a sourced value always beats a scaled one |
| `SCEN_SCALE` | scenario tables | TOOL_ONLY | documented (B.2) | a sourced value always beats a scaled one |
| `SCEN_SEARCHED` | scenario tables | TOOL_ONLY | documented (B.2) | a sourced value always beats a scaled one |
| `SCEN_BY_DESIGN` | scenario tables | TOOL_ONLY | documented (B.2) | a sourced value always beats a scaled one |
| `SCEN_RESEARCHED_RANKS` | scenario tables | TOOL_ONLY | documented (B.2) | a sourced value always beats a scaled one |
| `_research` | research helpers | TOOL_ONLY | documented (B.0.5) | `_scen` appends CMS and gnomAD citation tokens automatically |
| `_searched` | research helpers | TOOL_ONLY | documented (B.0.5) | `_scen` appends CMS and gnomAD citation tokens automatically |
| `_scen` | research helpers | TOOL_ONLY | documented (B.0.5) | `_scen` appends CMS and gnomAD citation tokens automatically |
| `_not_researched` | research helpers | TOOL_ONLY | documented (B.0.5) | `_scen` appends CMS and gnomAD citation tokens automatically |
| `_relabel` | research helpers | TOOL_ONLY | documented (B.0.5) | `_scen` appends CMS and gnomAD citation tokens automatically |
| `_relabel_printed` | research helpers | TOOL_ONLY | documented (B.0.5) | `_scen` appends CMS and gnomAD citation tokens automatically |
| `_time_boxed` | research helpers | TOOL_ONLY | documented (B.0.5) | `_scen` appends CMS and gnomAD citation tokens automatically |
| `_note_once` | research helpers | TOOL_ONLY | documented (B.0.5) | `_scen` appends CMS and gnomAD citation tokens automatically |
| `_research_batch1` | research passes 2026-10-12 | TOOL_ONLY | documented (B.0.5; values in the tables) | none |
| `_research_batch2` | research passes 2026-10-12 | TOOL_ONLY | documented (B.0.5; values in the tables) | none |
| `_research_batch3` | research passes 2026-10-12 | TOOL_ONLY | documented (B.0.5; values in the tables) | none |
| `RESEARCH_BATCHES` | research passes 2026-10-12 | TOOL_ONLY | documented (B.0.5; values in the tables) | none |
| `RESEARCHED_2026_10_12` | research passes 2026-10-12 | TOOL_ONLY | documented (B.0.5; values in the tables) | none |
| `CMS26` | CY2026 Medicare bundles | TOOL_ONLY | documented through the parameter values | bundle composition assumed except MLD and Krabbe (the code says so) |
| `_bundle` | CY2026 Medicare bundles | TOOL_ONLY | documented through the parameter values | bundle composition assumed except MLD and Krabbe (the code says so) |
| `_bundle_text` | CY2026 Medicare bundles | TOOL_ONLY | documented through the parameter values | bundle composition assumed except MLD and Krabbe (the code says so) |
| `_research_confirmation_costs` | CY2026 Medicare bundles | TOOL_ONLY | documented through the parameter values | bundle composition assumed except MLD and Krabbe (the code says so) |
| `_CITED_WORKUP` | CY2026 Medicare bundles | TOOL_ONLY | documented through the parameter values | bundle composition assumed except MLD and Krabbe (the code says so) |
| `_research_gates` | scenario gates, harms, branch alignment | TOOL_ONLY | documented (B.2) | not opened line by line beyond their effects on `SCEN_*`; outputs verified for all 50 rows |
| `_research_harms` | scenario gates, harms, branch alignment | TOOL_ONLY | documented (B.2) | not opened line by line beyond their effects on `SCEN_*`; outputs verified for all 50 rows |
| `_research_align` | scenario gates, harms, branch alignment | TOOL_ONLY | documented (B.2) | not opened line by line beyond their effects on `SCEN_*`; outputs verified for all 50 rows |
| `_research_step3` | scenario gates, harms, branch alignment | TOOL_ONLY | documented (B.2) | not opened line by line beyond their effects on `SCEN_*`; outputs verified for all 50 rows |
| `_research_step4` | scenario gates, harms, branch alignment | TOOL_ONLY | documented (B.2) | not opened line by line beyond their effects on `SCEN_*`; outputs verified for all 50 rows |
| `CMS24` | cost passes 2026-10-15 | TOOL_ONLY | documented through the parameter values | not read line by line; their final values are in the tables |
| `CMS24_B` | cost passes 2026-10-15 | TOOL_ONLY | documented through the parameter values | not read line by line; their final values are in the tables |
| `CMS24_D` | cost passes 2026-10-15 | TOOL_ONLY | documented through the parameter values | not read line by line; their final values are in the tables |
| `RESEARCHED_2026_10_15` | cost passes 2026-10-15 | TOOL_ONLY | documented through the parameter values | not read line by line; their final values are in the tables |
| `_searched_2026_10_15` | cost passes 2026-10-15 | TOOL_ONLY | documented through the parameter values | not read line by line; their final values are in the tables |
| `_research_costs_2026_10_15` | cost passes 2026-10-15 | TOOL_ONLY | documented through the parameter values | not read line by line; their final values are in the tables |
| `_research_costs_2026_10_15_b` | cost passes 2026-10-15 | TOOL_ONLY | documented through the parameter values | not read line by line; their final values are in the tables |
| `_research_costs_2026_10_15_c` | cost passes 2026-10-15 | TOOL_ONLY | documented through the parameter values | not read line by line; their final values are in the tables |
| `_research_costs_2026_10_15_d` | cost passes 2026-10-15 | TOOL_ONLY | documented through the parameter values | not read line by line; their final values are in the tables |
| `RESEARCHED_2026_10_16` | research pass (CHI, NF1, Gaucher, HFI, HHT) | TOOL_ONLY | documented (B.0.5) | the CHI `p_onset_after_return` was corrected 2026-10-18 to the 34-day band |
| `_searched_2026_10_16` | research pass (CHI, NF1, Gaucher, HFI, HHT) | TOOL_ONLY | documented (B.0.5) | the CHI `p_onset_after_return` was corrected 2026-10-18 to the 34-day band |
| `_research_2026_10_16` | research pass (CHI, NF1, Gaucher, HFI, HHT) | TOOL_ONLY | documented (B.0.5) | the CHI `p_onset_after_return` was corrected 2026-10-18 to the 34-day band |
| `RESEARCHED_2026_10_18` | research pass (NF1, Gaucher, HFI) | TOOL_ONLY | documented (B.0.5) | `credit_split` set to 1 for HFI |
| `_research_2026_10_18` | research pass (NF1, Gaucher, HFI) | TOOL_ONLY | documented (B.0.5) | `credit_split` set to 1 for HFI |
| `_apply_research` | runs every research pass once | TOOL_ONLY | documented (B.0.5) | depends on import order (`_WAVE1_REGISTERED`) |
| `_RESEARCH_APPLIED` | runs every research pass once | TOOL_ONLY | documented (B.0.5) | depends on import order (`_WAVE1_REGISTERED`) |

### econ/research/pediatric_models_wave1.py (TOOL_ONLY)

| Item | Kind | Reachability | Status | Oddity |
|---|---|---|---|---|
| `hfi` | model | TOOL_ONLY | documented (B.1) | returns payer + household so `split` recovers the author's payer cost |
| `_hfi_payer_model` | model | TOOL_ONLY | documented (B.1) | returns payer + household so `split` recovers the author's payer cost |
| `_hfi_household` | model | TOOL_ONLY | documented (B.1) | returns payer + household so `split` recovers the author's payer cost |
| `_hfi_shares` | model | TOOL_ONLY | documented (B.1) | returns payer + household so `split` recovers the author's payer cost |
| `_hfi_undiagnosed_at_result` | model | TOOL_ONLY | documented (B.1) | returns payer + household so `split` recovers the author's payer cost |
| `_hfi_g` | model | TOOL_ONLY | documented (B.1) | returns payer + household so `split` recovers the author's payer cost |
| `HFI_BASE` | table | TOOL_ONLY | documented (B.1) | returns payer + household so `split` recovers the author's payer cost |
| `hfi_implied_p_die` | diagnostics | TOOL_ONLY | not documented (not part of the value; a check against the gnomAD depletion bound) | none |
| `hfi_genotype_death_share` | diagnostics | TOOL_ONLY | not documented (not part of the value; a check against the gnomAD depletion bound) | none |
| `HFI_GNOMAD_DEPLETION_UPPER_95` | diagnostics | TOOL_ONLY | not documented (not part of the value; a check against the gnomAD depletion bound) | none |
| `HFI_RANGES` | tables | TOOL_ONLY | documented (B.1) | `assay_sensitivity` and `uptake` ranges removed (unread) |
| `HFI_PSA_RANGES` | tables | TOOL_ONLY | documented (B.1) | `assay_sensitivity` and `uptake` ranges removed (unread) |
| `HFI_YIELD` | tables | TOOL_ONLY | documented (B.1) | `assay_sensitivity` and `uptake` ranges removed (unread) |
| `HFI_SLOT_META` | tables | TOOL_ONLY | documented (B.1) | `assay_sensitivity` and `uptake` ranges removed (unread) |
| `HFI_PRICE_YEARS` | tables | TOOL_ONLY | documented (B.1) | `assay_sensitivity` and `uptake` ranges removed (unread) |
| `HFI_PRICE_YEAR_UNSTATED` | tables | TOOL_ONLY | documented (B.1) | `assay_sensitivity` and `uptake` ranges removed (unread) |
| `pcd` | model | TOOL_ONLY | documented (B.1) | `life` inert at base (min with 50) |
| `PCD_BASE` | table | TOOL_ONLY | documented (B.1) | `life` inert at base (min with 50) |
| `PCD_RANGES` | table | TOOL_ONLY | documented (B.1) | `life` inert at base (min with 50) |
| `PCD_PSA_RANGES` | table | TOOL_ONLY | documented (B.1) | `life` inert at base (min with 50) |
| `PCD_YIELD` | table | TOOL_ONLY | documented (B.1) | `life` inert at base (min with 50) |
| `PCD_SLOT_META` | table | TOOL_ONLY | documented (B.1) | `life` inert at base (min with 50) |
| `PCD_PRICE_YEARS` | table | TOOL_ONLY | documented (B.1) | `life` inert at base (min with 50) |
| `nf2` | model | TOOL_ONLY | documented (B.1) | `result_day` unread; `effect_cap` and the below-cut sedation inputs inert |
| `_nf2_detail` | model | TOOL_ONLY | documented (B.1) | `result_day` unread; `effect_cap` and the below-cut sedation inputs inert |
| `_nf2_burden` | model | TOOL_ONLY | documented (B.1) | `result_day` unread; `effect_cap` and the below-cut sedation inputs inert |
| `_nf2_effect` | model | TOOL_ONLY | documented (B.1) | `result_day` unread; `effect_cap` and the below-cut sedation inputs inert |
| `_nf2_surv_pv` | model | TOOL_ONLY | documented (B.1) | `result_day` unread; `effect_cap` and the below-cut sedation inputs inert |
| `NF2_BASE` | table | TOOL_ONLY | documented (B.1) | `result_day` unread; `effect_cap` and the below-cut sedation inputs inert |
| `NF2_RANGES` | table | TOOL_ONLY | documented (B.1) | `result_day` unread; `effect_cap` and the below-cut sedation inputs inert |
| `NF2_PSA_RANGES` | table | TOOL_ONLY | documented (B.1) | `result_day` unread; `effect_cap` and the below-cut sedation inputs inert |
| `NF2_YIELD` | table | TOOL_ONLY | documented (B.1) | `result_day` unread; `effect_cap` and the below-cut sedation inputs inert |
| `NF2_SLOT_META` | table | TOOL_ONLY | documented (B.1) | `result_day` unread; `effect_cap` and the below-cut sedation inputs inert |
| `NF2_SCENARIOS` | scenarios | TOOL_ONLY | documented (B.1) | stale after the 2026-10-30 base change (oddity 6) |
| `gaucher` | model | TOOL_ONLY | documented (B.1) | see oddity 12; over-treatment inputs inert at the project's `p_overtreat` 0 |
| `_gaucher_annuity` | model | TOOL_ONLY | documented (B.1) | see oddity 12; over-treatment inputs inert at the project's `p_overtreat` 0 |
| `GAUCHER_BASE` | table | TOOL_ONLY | documented (B.1) | see oddity 12; over-treatment inputs inert at the project's `p_overtreat` 0 |
| `GAUCHER_RANGES` | table | TOOL_ONLY | documented (B.1) | see oddity 12; over-treatment inputs inert at the project's `p_overtreat` 0 |
| `GAUCHER_PSA_RANGES` | table | TOOL_ONLY | documented (B.1) | see oddity 12; over-treatment inputs inert at the project's `p_overtreat` 0 |
| `GAUCHER_YIELD` | table | TOOL_ONLY | documented (B.1) | see oddity 12; over-treatment inputs inert at the project's `p_overtreat` 0 |
| `GAUCHER_SLOT_META` | table | TOOL_ONLY | documented (B.1) | see oddity 12; over-treatment inputs inert at the project's `p_overtreat` 0 |
| `alagille` | model | TOOL_ONLY | documented (B.1) | vascular and IBAT branches inert at base by design (scenarios only) |
| `_alagille_share_after` | model | TOOL_ONLY | documented (B.1) | vascular and IBAT branches inert at base by design (scenarios only) |
| `ALAGILLE_BASE` | table | TOOL_ONLY | documented (B.1) | vascular and IBAT branches inert at base by design (scenarios only) |
| `ALAGILLE_RANGES` | table | TOOL_ONLY | documented (B.1) | vascular and IBAT branches inert at base by design (scenarios only) |
| `ALAGILLE_PSA_RANGES` | table | TOOL_ONLY | documented (B.1) | vascular and IBAT branches inert at base by design (scenarios only) |
| `ALAGILLE_YIELD` | table | TOOL_ONLY | documented (B.1) | vascular and IBAT branches inert at base by design (scenarios only) |
| `ALAGILLE_SLOT_META` | table | TOOL_ONLY | documented (B.1) | vascular and IBAT branches inert at base by design (scenarios only) |
| `ALAGILLE_SCENARIOS` | table | TOOL_ONLY | documented (B.1) | vascular and IBAT branches inert at base by design (scenarios only) |
| `nf1` | model | TOOL_ONLY | documented (B.1) | none |
| `NF1_BASE` | table | TOOL_ONLY | documented (B.1) | none |
| `NF1_RANGES` | table | TOOL_ONLY | documented (B.1) | none |
| `NF1_PSA_RANGES` | table | TOOL_ONLY | documented (B.1) | none |
| `NF1_YIELD` | table | TOOL_ONLY | documented (B.1) | none |
| `NF1_SLOT_META` | table | TOOL_ONLY | documented (B.1) | none |
| `stickler` | model | TOOL_ONLY | documented (B.1) | `couple_fellow` = 1 overrides the author's draft (review F6) |
| `stickler_col2a1` | model | TOOL_ONLY | documented (B.1) | `couple_fellow` = 1 overrides the author's draft (review F6) |
| `stickler_col11a1` | model | TOOL_ONLY | documented (B.1) | `couple_fellow` = 1 overrides the author's draft (review F6) |
| `_stickler_model` | model | TOOL_ONLY | documented (B.1) | `couple_fellow` = 1 overrides the author's draft (review F6) |
| `_stickler_view` | model | TOOL_ONLY | documented (B.1) | `couple_fellow` = 1 overrides the author's draft (review F6) |
| `_stickler_build_base` | model | TOOL_ONLY | documented (B.1) | `couple_fellow` = 1 overrides the author's draft (review F6) |
| `_STICKLER_COMMON` | model | TOOL_ONLY | documented (B.1) | `couple_fellow` = 1 overrides the author's draft (review F6) |
| `_STICKLER_T1` | model | TOOL_ONLY | documented (B.1) | `couple_fellow` = 1 overrides the author's draft (review F6) |
| `_STICKLER_T2` | model | TOOL_ONLY | documented (B.1) | `couple_fellow` = 1 overrides the author's draft (review F6) |
| `STICKLER_BASE` | table | TOOL_ONLY | documented (B.1) | `couple_fellow` = 1 overrides the author's draft (review F6) |
| `STICKLER_AUTHORED_OVERRIDES` | tables | TOOL_ONLY | documented (B.1) | the `pen` cap binds (1.0) |
| `STICKLER_COL2A1_YIELD` | tables | TOOL_ONLY | documented (B.1) | the `pen` cap binds (1.0) |
| `STICKLER_COL2A1_YIELD_LOW` | tables | TOOL_ONLY | documented (B.1) | the `pen` cap binds (1.0) |
| `STICKLER_COL2A1_YIELD_HIGH` | tables | TOOL_ONLY | documented (B.1) | the `pen` cap binds (1.0) |
| `STICKLER_T1_INCIDENCE` | tables | TOOL_ONLY | documented (B.1) | the `pen` cap binds (1.0) |
| `_STICKLER_PEN` | tables | TOOL_ONLY | documented (B.1) | the `pen` cap binds (1.0) |
| `STICKLER_YIELD` | tables | TOOL_ONLY | documented (B.1) | the `pen` cap binds (1.0) |
| `STICKLER_YIELD_BY_CLASS` | tables | TOOL_ONLY | documented (B.1) | the `pen` cap binds (1.0) |
| `STICKLER_RANGES` | tables | TOOL_ONLY | documented (B.1) | the `pen` cap binds (1.0) |
| `STICKLER_PSA_RANGES` | tables | TOOL_ONLY | documented (B.1) | the `pen` cap binds (1.0) |
| `STICKLER_SLOT_META` | tables | TOOL_ONLY | documented (B.1) | the `pen` cap binds (1.0) |
| `_cite_tokens` | label repair | TOOL_ONLY | not documented (adds citation tokens only; no number changes) | none |
| `_WAVE1` | registration | TOOL_ONLY | documented (B.0.5) | none |
| `_RESULT_DAY` | registration | TOOL_ONLY | documented (B.0.5) | none |
| `register` | registration | TOOL_ONLY | documented (B.0.5) | none |

### econ/research/pediatric_models_hh.py (TOOL_ONLY)

| Item | Kind | Reachability | Status | Oddity |
|---|---|---|---|---|
| `hh` | model | TOOL_ONLY | documented (B.1) | see oddity 13 |
| `_gain` | model | TOOL_ONLY | documented (B.1) | see oddity 13 |
| `HH_BASE` | table | TOOL_ONLY | documented (B.1) | see oddity 13 |
| `CALIBRATION` | model | TOOL_ONLY | documented (B.1) | see oddity 13 |
| `MODEL_LIFETIME_DISEASE_SHARE` | model | TOOL_ONLY | documented (B.1) | see oddity 13 |
| `HEALTHIRON_MEN` | model | TOOL_ONLY | documented (B.1) | see oddity 13 |
| `HH_RANGES` | tables and gates | TOOL_ONLY | documented (B.1) | `mech` and `util_flat` are switches, inert under perturbation |
| `HH_PSA_RANGES` | tables and gates | TOOL_ONLY | documented (B.1) | `mech` and `util_flat` are switches, inert under perturbation |
| `HH_YIELD` | tables and gates | TOOL_ONLY | documented (B.1) | `mech` and `util_flat` are switches, inert under perturbation |
| `HH_SLOT_META` | tables and gates | TOOL_ONLY | documented (B.1) | `mech` and `util_flat` are switches, inert under perturbation |
| `HH_PRICE_YEARS` | tables and gates | TOOL_ONLY | documented (B.1) | `mech` and `util_flat` are switches, inert under perturbation |
| `HH_SCENARIOS` | tables and gates | TOOL_ONLY | documented (B.1) | `mech` and `util_flat` are switches, inert under perturbation |
| `C282Y` | tables and gates | TOOL_ONLY | documented (B.1) | `mech` and `util_flat` are switches, inert under perturbation |
| `H63D` | tables and gates | TOOL_ONLY | documented (B.1) | `mech` and `util_flat` are switches, inert under perturbation |
| `S65C` | tables and gates | TOOL_ONLY | documented (B.1) | `mech` and `util_flat` are switches, inert under perturbation |
| `register` | tables and gates | TOOL_ONLY | documented (B.1) | `mech` and `util_flat` are switches, inert under perturbation |

### econ/research/pediatric_research_2026_10_30.py (TOOL_ONLY)

| Item | Kind | Reachability | Status | Oddity |
|---|---|---|---|---|
| `_VALUES` | parameter replacements (decision D-003) | TOOL_ONLY | documented (values in the tables) | overrides every earlier pass (it runs last) |
| `_RANGES` | range re-anchoring and search notes | TOOL_ONLY | documented through the tables | none |
| `_SEARCHED` | range re-anchoring and search notes | TOOL_ONLY | documented through the tables | none |
| `_WEIGHTS` | range re-anchoring and search notes | TOOL_ONLY | documented through the tables | none |
| `_DECIDED` | owner policy weights (decision D-011) | TOOL_ONLY | documented (OTC, CHI, Alagille, Gaucher) | `otc.early_start_male` 0, `chi.w_causal` 0.22, `alagille.w_kasai` 0.43, `gaucher.p_overtreat` 0 |
| `_decide` | owner policy weights (decision D-011) | TOOL_ONLY | documented (OTC, CHI, Alagille, Gaucher) | `otc.early_start_male` 0, `chi.w_causal` 0.22, `alagille.w_kasai` 0.43, `gaucher.p_overtreat` 0 |
| `_PRICE_YEARS` | price years (decision D-012) | TOOL_ONLY | documented (B.0.3) | registers dravet, neonatal diabetes, CPVT, long QT |
| `_PRICE_YEAR_UNSTATED` | price years (decision D-012) | TOOL_ONLY | documented (B.0.3) | registers dravet, neonatal diabetes, CPVT, long QT |
| `_RESTATED` | price years (decision D-012) | TOOL_ONLY | documented (B.0.3) | registers dravet, neonatal diabetes, CPVT, long QT |
| `_price_years` | price years (decision D-012) | TOOL_ONLY | documented (B.0.3) | registers dravet, neonatal diabetes, CPVT, long QT |
| `_APC_COSTS` | APC US costs (decision D-020) | TOOL_ONLY | documented (B.1 APC) | none |
| `_apc_us_costs` | APC US costs (decision D-020) | TOOL_ONLY | documented (B.1 APC) | none |
| `_glut1_avoided_cost` | GLUT1 cost converted from CAD (decision D-021) | TOOL_ONLY | documented (B.1 GLUT1) | uses `econ.parameters.currency.to_usd` |
| `_SCEN_VALUES` | scenario event inputs (decision D-004) | TOOL_ONLY | documented (B.2) | reads `registry.json`; anchored values enter as `SCEN_SCALE` factors |
| `_SCEN_ANCHORED` | scenario event inputs (decision D-004) | TOOL_ONLY | documented (B.2) | reads `registry.json`; anchored values enter as `SCEN_SCALE` factors |
| `_SCEN_SEARCHED_NOTES` | scenario event inputs (decision D-004) | TOOL_ONLY | documented (B.2) | reads `registry.json`; anchored values enter as `SCEN_SCALE` factors |
| `_scenarios` | scenario event inputs (decision D-004) | TOOL_ONLY | documented (B.2) | reads `registry.json`; anchored values enter as `SCEN_SCALE` factors |
| `_apply_scenarios` | scenario event inputs (decision D-004) | TOOL_ONLY | documented (B.2) | reads `registry.json`; anchored values enter as `SCEN_SCALE` factors |
| `_record` | helpers and ledgers | TOOL_ONLY | documented (B.0.5) | none |
| `_relabel` | helpers and ledgers | TOOL_ONLY | documented (B.0.5) | none |
| `_range` | helpers and ledgers | TOOL_ONLY | documented (B.0.5) | none |
| `_note` | helpers and ledgers | TOOL_ONLY | documented (B.0.5) | none |
| `_psa_within` | helpers and ledgers | TOOL_ONLY | documented (B.0.5) | none |
| `_fix_tsc_citation` | helpers and ledgers | TOOL_ONLY | documented (B.0.5) | none |
| `apply` | helpers and ledgers | TOOL_ONLY | documented (B.0.5) | none |
| `RESEARCHED_2026_10_30` | helpers and ledgers | TOOL_ONLY | documented (B.0.5) | none |
| `SCEN_RESEARCHED_2026_10_30` | helpers and ledgers | TOOL_ONLY | documented (B.0.5) | none |

### econ/parameters/pediatric_registry_values.py (PROD_IMPORTED) and risk/pediatric_registry.py (PROD_IMPORTED)

| Item | Kind | Reachability | Status | Oddity |
|---|---|---|---|---|
| `build` | slot to `CarrierValue` | PROD_IMPORTED | documented (B.0.1, B.0.2, B.0.8) | X-linked rows not built; per-gene rows for `by_gene` models |
| `_inputs` | engine inputs from parameters | PROD_IMPORTED | documented (B.0.8) | `proxy_published` rides the derived tier with a "PROXY" prefix |
| `_age_limit` | age rules | PROD_IMPORTED | documented (B.0.7) | none |
| `load_age_rules` | age rules | PROD_IMPORTED | documented (B.0.7) | none |
| `AGE_RULES` | age rules | PROD_IMPORTED | documented (B.0.7) | none |
| `CHILD_MAX_AGE` | age rules | PROD_IMPORTED | documented (B.0.7) | none |
| `_states` | gates | PROD_IMPORTED | documented (B.0.8, B.2) | none |
| `_cn_gate` | gates | PROD_IMPORTED | documented (B.0.8, B.2) | none |
| `_held_on_evidence` | gates | PROD_IMPORTED | documented (B.0.8, B.2) | none |
| `skipped` | gates | PROD_IMPORTED | documented (B.0.8, B.2) | none |
| Kunst 2022 TP53 fallback inside `build`, `TP53_COST_YEAR_ASSUMED` | fallback row | PROD_IMPORTED | documented (oddity 15) | inert at this commit |
| `risk/pediatric_registry.py` `scenario_results` | per-100,000-births arithmetic | PROD_IMPORTED | documented (B.2) | the module docstring calls it "not used by the engine"; oddity 14 |
| `risk/pediatric_registry.py` `problems`, `citation_problems` | registry validator | PROD_IMPORTED | not documented (validation, no economics) | none |

### Registry data files (JSON, read only)

| Item | Kind | Reachability | Status | Oddity |
|---|---|---|---|---|
| `data/pediatric_registry/registry.json` | 111 conditions and their slots | data (read by `pediatric_registry_values`) | documented (B.0.1) | 58 modeled, 21 held, 32 awaiting; frozen values equal the live models |
| `data/pediatric_registry/economist_models.json` | 29 model outputs, one-way and PSA | data | documented (inventory and outputs) | equal to the live `run()` for the fields checked |
| `data/pediatric_registry/formula_review.json` | owner sign-off | data | documented (B.0.8) | all null (oddity 1) |
| `data/pediatric_registry/research_grade.json` | grades | data (read by `grade_labels`) | documented (B.0.8) | none |
| `data/pediatric_registry/research_grade_audit.json` | 2026-10-05 audit | data | documented (B.0.8) | stale (oddity 2) |
| `data/pediatric_registry/age_rules.json` | age rules | data | documented (B.0.7) | Marfan and HFE are `childhood_independent` with `closes_at` 19 and 30; by design `_age_limit` gives such rows the 18-year ceiling, so `closes_at` is not used for them |

### econ/pathways/kidney and econ/research/alport_lifecourse.py

| Item | Kind | Reachability | Status | Oddity |
|---|---|---|---|---|
| `alport_pathway.PARAMS` | parameters | PROD_IMPORTED | documented (B.3) | `cost_monitoring_year` 0 (omitted; raises the value, the module says so) |
| `alport_pathway.Param` | parameters | PROD_IMPORTED | documented (B.3) | `cost_monitoring_year` 0 (omitted; raises the value, the module says so) |
| `alport_pathway.RCT_HR` | parameters | PROD_IMPORTED | documented (B.3) | `cost_monitoring_year` 0 (omitted; raises the value, the module says so) |
| `alport_pathway.BAYES_HR` | parameters | PROD_IMPORTED | documented (B.3) | `cost_monitoring_year` 0 (omitted; raises the value, the module says so) |
| `alport_pathway.RESTATE_TO_2022` | parameters | PROD_IMPORTED | documented (B.3) | `cost_monitoring_year` 0 (omitted; raises the value, the module says so) |
| `alport_pathway._p` | parameters | PROD_IMPORTED | documented (B.3) | `cost_monitoring_year` 0 (omitted; raises the value, the module says so) |
| `alport_pathway.progression_delay` | model | PROD_IMPORTED | documented (B.3) | the cohort reads a life-table data file in `mx_male`; cohort sums not hand-reproduced |
| `alport_pathway._weibull_scale` | model | PROD_IMPORTED | documented (B.3) | the cohort reads a life-table data file in `mx_male`; cohort sums not hand-reproduced |
| `alport_pathway._cum_hazard` | model | PROD_IMPORTED | documented (B.3) | the cohort reads a life-table data file in `mx_male`; cohort sums not hand-reproduced |
| `alport_pathway._cohort` | model | PROD_IMPORTED | documented (B.3) | the cohort reads a life-table data file in `mx_male`; cohort sums not hand-reproduced |
| `alport_pathway.value_per_identified` | model | PROD_IMPORTED | documented (B.3) | the cohort reads a life-table data file in `mx_male`; cohort sums not hand-reproduced |
| `alport_pathway.cumulative_cost_difference` | rows and budget view | PROD_IMPORTED | documented (B.3) | none |
| `alport_pathway.carrier_rows` | rows and budget view | PROD_IMPORTED | documented (B.3) | none |
| `alport_pathway.scenario_rows` | rows and budget view | PROD_IMPORTED | documented (B.3) | none |
| `alport_pathway.AGES` | rows and budget view | PROD_IMPORTED | documented (B.3) | none |
| `alport_pathway.MAX_AGE` | rows and budget view | PROD_IMPORTED | documented (B.3) | none |
| `alport_pathway.nmb` | rows and budget view | PROD_IMPORTED | documented (B.3) | none |
| `alport_pathway.sensitivity` | uncertainty | PROD_IMPORTED | documented (B.3: `expected_nmb`, `prob_benefit`; the others named) | none |
| `alport_pathway.grid_hr_by_shape` | uncertainty | PROD_IMPORTED | documented (B.3: `expected_nmb`, `prob_benefit`; the others named) | none |
| `alport_pathway.expected_nmb` | uncertainty | PROD_IMPORTED | documented (B.3: `expected_nmb`, `prob_benefit`; the others named) | none |
| `alport_pathway.prob_benefit` | uncertainty | PROD_IMPORTED | documented (B.3: `expected_nmb`, `prob_benefit`; the others named) | none |
| `alport_pathway.threshold_hr` | uncertainty | PROD_IMPORTED | documented (B.3: `expected_nmb`, `prob_benefit`; the others named) | none |
| `alport_pathway.threshold_delay` | uncertainty | PROD_IMPORTED | documented (B.3: `expected_nmb`, `prob_benefit`; the others named) | none |
| `alport_lifecourse.Inputs` | model | TOOL_ONLY | documented (B.3), no worked example | no base case in the module; callers are in `tools/` |
| `alport_lifecourse.CohortResult` | model | TOOL_ONLY | documented (B.3), no worked example | no base case in the module; callers are in `tools/` |
| `alport_lifecourse.cohort` | model | TOOL_ONLY | documented (B.3), no worked example | no base case in the module; callers are in `tools/` |
| `alport_lifecourse.world_a` | model | TOOL_ONLY | documented (B.3), no worked example | no base case in the module; callers are in `tools/` |
| `alport_lifecourse.world_b` | model | TOOL_ONLY | documented (B.3), no worked example | no base case in the module; callers are in `tools/` |
| `alport_lifecourse.incremental_value` | model | TOOL_ONLY | documented (B.3), no worked example | no base case in the module; callers are in `tools/` |
| `alport_lifecourse.to_stream` | model | TOOL_ONLY | documented (B.3), no worked example | no base case in the module; callers are in `tools/` |
| `alport_lifecourse.speed_from_progression_hr` | model | TOOL_ONLY | documented (B.3), no worked example | no base case in the module; callers are in `tools/` |
| `alport_lifecourse.speed_from_registry_medians` | model | TOOL_ONLY | documented (B.3), no worked example | no base case in the module; callers are in `tools/` |
| `alport_lifecourse.male_mortality` | model | TOOL_ONLY | documented (B.3), no worked example | no base case in the module; callers are in `tools/` |
| `alport_lifecourse._cum_hazard` | model | TOOL_ONLY | documented (B.3), no worked example | no base case in the module; callers are in `tools/` |

### econ/pathways/iron and econ/research/hfe_induction_course.py

| Item | Kind | Reachability | Status | Oddity |
|---|---|---|---|---|
| `hfe_degraaff2017.P12` | parameters | PROD_IMPORTED | documented (B.4) | none |
| `hfe_degraaff2017.P23` | parameters | PROD_IMPORTED | documented (B.4) | none |
| `hfe_degraaff2017.P34` | parameters | PROD_IMPORTED | documented (B.4) | none |
| `hfe_degraaff2017.P32_TREATED` | parameters | PROD_IMPORTED | documented (B.4) | none |
| `hfe_degraaff2017.C4_MORTALITY_MULTIPLIER` | parameters | PROD_IMPORTED | documented (B.4) | none |
| `hfe_degraaff2017.START` | parameters | PROD_IMPORTED | documented (B.4) | none |
| `hfe_degraaff2017.UTILITY` | parameters | PROD_IMPORTED | documented (B.4) | none |
| `hfe_degraaff2017.DISCOUNT` | parameters | PROD_IMPORTED | documented (B.4) | none |
| `hfe_degraaff2017.ADHERENCE` | parameters | PROD_IMPORTED | documented (B.4) | none |
| `hfe_degraaff2017.SENS_*` | parameters | PROD_IMPORTED | documented (B.4) | none |
| `hfe_degraaff2017.PREVALENCE` | parameters | PROD_IMPORTED | documented (B.4) | none |
| `hfe_degraaff2017.MORTALITY` | parameters | PROD_IMPORTED | documented (B.4) | none |
| `hfe_degraaff2017.PUBLISHED` | parameters | PROD_IMPORTED | documented (B.4) | none |
| `hfe_degraaff2017.mortality` | Markov cohort | PROD_IMPORTED | documented (B.4), independently re-implemented | none |
| `hfe_degraaff2017.adherence` | Markov cohort | PROD_IMPORTED | documented (B.4), independently re-implemented | none |
| `hfe_degraaff2017._step` | Markov cohort | PROD_IMPORTED | documented (B.4), independently re-implemented | none |
| `hfe_degraaff2017._accrue` | Markov cohort | PROD_IMPORTED | documented (B.4), independently re-implemented | none |
| `hfe_degraaff2017.run` | Markov cohort | PROD_IMPORTED | documented (B.4), independently re-implemented | none |
| `hfe_degraaff2017.p_status_quo` | outputs | PROD_IMPORTED | documented (B.4) | the docstring's "1.64 QALY" is before the status-quo factor; the row value is 1.572 |
| `hfe_degraaff2017.distribution_at` | outputs | PROD_IMPORTED | documented (B.4) | the docstring's "1.64 QALY" is before the status-quo factor; the row value is 1.572 |
| `hfe_degraaff2017.per_identified_qaly` | outputs | PROD_IMPORTED | documented (B.4) | the docstring's "1.64 QALY" is before the status-quo factor; the row value is 1.572 |
| `hfe_degraaff2017.state_years_identified` | outputs | PROD_IMPORTED | documented (B.4) | the docstring's "1.64 QALY" is before the status-quo factor; the row value is 1.572 |
| `hfe_degraaff2017.lifetime_share_category2` | outputs | PROD_IMPORTED | documented (B.4) | the docstring's "1.64 QALY" is before the status-quo factor; the row value is 1.572 |
| `hfe_degraaff2017.validation` | outputs | PROD_IMPORTED | documented (B.4) | the docstring's "1.64 QALY" is before the status-quo factor; the row value is 1.572 |
| `hfe_iron_pathways.Penetrance` | penetrance ladder | PROD_IMPORTED | documented (B.4) | none |
| `hfe_iron_pathways.PenetranceLadder` | penetrance ladder | PROD_IMPORTED | documented (B.4) | none |
| `hfe_iron_pathways.HFE_LADDER` | penetrance ladder | PROD_IMPORTED | documented (B.4) | none |
| `hfe_iron_pathways.BIOCHEMICAL_PENETRANCE` | penetrance ladder | PROD_IMPORTED | documented (B.4) | none |
| `hfe_iron_pathways.CLINICAL_PENETRANCE` | penetrance ladder | PROD_IMPORTED | documented (B.4) | none |
| `hfe_iron_pathways.CLINICAL_ABSOLUTE_DIRECT` | penetrance ladder | PROD_IMPORTED | documented (B.4) | none |
| `hfe_iron_pathways.CLINICAL_ABSOLUTE_BY_SEX` | penetrance ladder | PROD_IMPORTED | documented (B.4) | none |
| `hfe_iron_pathways.clinical_absolute_for_sex` | penetrance ladder | PROD_IMPORTED | documented (B.4) | none |
| `hfe_iron_pathways.IRON_PANEL_CLFS_2025` | costs and course | PROD_IMPORTED | documented (B.4) | the surveillance cost is a labeled lower bound |
| `hfe_iron_pathways.IRON_SURVEILLANCE_LAB_COST` | costs and course | PROD_IMPORTED | documented (B.4) | the surveillance cost is a labeled lower bound |
| `hfe_iron_pathways.INDUCTION_PHLEBOTOMIES` | costs and course | PROD_IMPORTED | documented (B.4) | the surveillance cost is a labeled lower bound |
| `hfe_iron_pathways.induction_course` | costs and course | PROD_IMPORTED | documented (B.4) | the surveillance cost is a labeled lower bound |
| `hfe_iron_pathways.HfeIronModel` | model | PROD_IMPORTED | documented (B.4) | `point_estimate` is None by design; the phlebotomy-cost source text repeats one sentence |
| `HfeIronModel._nmb` | model | PROD_IMPORTED | documented (B.4) | `point_estimate` is None by design; the phlebotomy-cost source text repeats one sentence |
| `HfeIronModel.point_estimate` | model | PROD_IMPORTED | documented (B.4) | `point_estimate` is None by design; the phlebotomy-cost source text repeats one sentence |
| `HfeIronModel.scenario_range` | model | PROD_IMPORTED | documented (B.4) | `point_estimate` is None by design; the phlebotomy-cost source text repeats one sentence |
| `HfeIronModel.observed_expression_range` | model | PROD_IMPORTED | documented (B.4) | `point_estimate` is None by design; the phlebotomy-cost source text repeats one sentence |
| `HfeIronModel.discount_factor` | model | PROD_IMPORTED | documented (B.4) | `point_estimate` is None by design; the phlebotomy-cost source text repeats one sentence |
| `hfe_iron_pathways.HFE_MODEL` | model | PROD_IMPORTED | documented (B.4) | `point_estimate` is None by design; the phlebotomy-cost source text repeats one sentence |
| `hfe_iron_pathways.decomposition` | model | PROD_IMPORTED | documented (B.4) | `point_estimate` is None by design; the phlebotomy-cost source text repeats one sentence |
| `hfe_iron_pathways.surveillance_spec` | pathway specs | PROD_IMPORTED | documented (B.4, named) | one benefit id for both arms |
| `hfe_iron_pathways.treatment_spec` | pathway specs | PROD_IMPORTED | documented (B.4, named) | one benefit id for both arms |
| `hfe_iron_pathways.BENEFIT_ID` | pathway specs | PROD_IMPORTED | documented (B.4, named) | one benefit id for both arms |
| `hfe_joint_decision.breakeven` | breakeven and grid | PROD_IMPORTED | documented (B.4) | none |
| `hfe_joint_decision.clinical_probability` | breakeven and grid | PROD_IMPORTED | documented (B.4) | none |
| `hfe_joint_decision.treatment_effect_applies` | breakeven and grid | PROD_IMPORTED | documented (B.4) | none |
| `hfe_joint_decision.decision_grid` | breakeven and grid | PROD_IMPORTED | documented (B.4) | none |
| `hfe_joint_decision.Breakeven` | breakeven and grid | PROD_IMPORTED | documented (B.4) | none |
| `hfe_joint_decision.Probability` | breakeven and grid | PROD_IMPORTED | documented (B.4) | none |
| `hfe_joint_decision.Cell` | breakeven and grid | PROD_IMPORTED | documented (B.4) | none |
| `hfe_joint_decision.Action` | breakeven and grid | PROD_IMPORTED | documented (B.4) | none |
| `hfe_joint_decision.INFORMATION_VALUE_ORDERING` | reporting | PROD_IMPORTED | not documented (no computation beyond lookups; the information-value ordering is marked not reportable) | none |
| `hfe_joint_decision.overlap_claimants` | reporting | PROD_IMPORTED | not documented (no computation beyond lookups; the information-value ordering is marked not reportable) | none |
| `hfe_joint_decision.report` | reporting | PROD_IMPORTED | not documented (no computation beyond lookups; the information-value ordering is marked not reportable) | none |
| `hfe_induction_course.Stratum` | distribution of course length | TOOL_ONLY | documented (B.4) | none |
| `hfe_induction_course.STRATA` | distribution of course length | TOOL_ONLY | documented (B.4) | none |
| `hfe_induction_course.PenetranceEstimand` | distribution of course length | TOOL_ONLY | documented (B.4) | none |
| `hfe_induction_course.conflation_factor` | distribution of course length | TOOL_ONLY | documented (B.4) | none |
| `hfe_induction_course.expected_units` | distribution of course length | TOOL_ONLY | documented (B.4) | none |
| `hfe_induction_course.guideline_adjusted_units` | distribution of course length | TOOL_ONLY | documented (B.4) | none |
| `hfe_induction_course.audit` | distribution of course length | TOOL_ONLY | documented (B.4) | none |
| `hfe_induction_course.FERRITIN_PER_EXTRA_UNIT` | distribution of course length | TOOL_ONLY | documented (B.4) | none |
| `hfe_induction_course.REGRESSION_R_SQUARED` | distribution of course length | TOOL_ONLY | documented (B.4) | none |
| `hfe_induction_course.MAINTENANCE_PER_YEAR` | distribution of course length | TOOL_ONLY | documented (B.4) | none |
| `hfe_induction_course.IRREVERSIBLE_MANIFESTATIONS` | distribution of course length | TOOL_ONLY | documented (B.4) | none |
| `hfe_induction_course.UNMODELLED` | distribution of course length | TOOL_ONLY | documented (B.4) | none |

### econ/pathways/cancer

| Item | Kind | Reachability | Status | Oddity |
|---|---|---|---|---|
| `lynch_surveillance.lifetime_value` | model | PROD_IMPORTED | documented (B.5), independently re-implemented | comparator "no surveillance" overstates (labeled) |
| `lynch_surveillance.lifetime_rows` | model | PROD_IMPORTED | documented (B.5), independently re-implemented | comparator "no surveillance" overstates (labeled) |
| `lynch_surveillance.lifetime_ly_rows` | model | PROD_IMPORTED | documented (B.5), independently re-implemented | comparator "no surveillance" overstates (labeled) |
| `lynch_surveillance._cum_hazard` | model | PROD_IMPORTED | documented (B.5), independently re-implemented | comparator "no surveillance" overstates (labeled) |
| `lynch_surveillance._alive` | model | PROD_IMPORTED | documented (B.5), independently re-implemented | comparator "no surveillance" overstates (labeled) |
| `lynch_surveillance._ex` | model | PROD_IMPORTED | documented (B.5), independently re-implemented | comparator "no surveillance" overstates (labeled) |
| `lynch_surveillance.crc_death_risk` | model | PROD_IMPORTED | documented (B.5), independently re-implemented | comparator "no surveillance" overstates (labeled) |
| `lynch_surveillance._os5` | model | PROD_IMPORTED | documented (B.5), independently re-implemented | comparator "no surveillance" overstates (labeled) |
| `lynch_surveillance.hazard_ratio` | model | PROD_IMPORTED | documented (B.5), independently re-implemented | comparator "no surveillance" overstates (labeled) |
| `lynch_surveillance.lynch_adherence` | model | PROD_IMPORTED | documented (B.5), independently re-implemented | comparator "no surveillance" overstates (labeled) |
| `lynch_surveillance.KANG_NONE` | parameters | PROD_IMPORTED | documented (B.5) | PMS2's hazard ratio is the source's own assumption (labeled) |
| `lynch_surveillance.KANG_3Y` | parameters | PROD_IMPORTED | documented (B.5) | PMS2's hazard ratio is the source's own assumption (labeled) |
| `lynch_surveillance.KANG_HR_3Y` | parameters | PROD_IMPORTED | documented (B.5) | PMS2's hazard ratio is the source's own assumption (labeled) |
| `lynch_surveillance.KANG_HR_ASSUMED` | parameters | PROD_IMPORTED | documented (B.5) | PMS2's hazard ratio is the source's own assumption (labeled) |
| `lynch_surveillance.JARVINEN_HR` | parameters | PROD_IMPORTED | documented (B.5) | PMS2's hazard ratio is the source's own assumption (labeled) |
| `lynch_surveillance.KANG_ADHERENCE_*` | parameters | PROD_IMPORTED | documented (B.5) | PMS2's hazard ratio is the source's own assumption (labeled) |
| `lynch_surveillance.LX_US2024` | parameters | PROD_IMPORTED | documented (B.5) | PMS2's hazard ratio is the source's own assumption (labeled) |
| `lynch_surveillance.EX_US2024` | parameters | PROD_IMPORTED | documented (B.5) | PMS2's hazard ratio is the source's own assumption (labeled) |
| `lynch_surveillance.STAGE_MIX_*` | parameters | PROD_IMPORTED | documented (B.5) | PMS2's hazard ratio is the source's own assumption (labeled) |
| `lynch_surveillance.OS5_LYNCH` | parameters | PROD_IMPORTED | documented (B.5) | PMS2's hazard ratio is the source's own assumption (labeled) |
| `lynch_surveillance.KASTRINOS_NONE` | parameters | PROD_IMPORTED | documented (B.5) | PMS2's hazard ratio is the source's own assumption (labeled) |
| `lynch_surveillance.COLONOSCOPY_*` | parameters | PROD_IMPORTED | documented (B.5) | PMS2's hazard ratio is the source's own assumption (labeled) |
| `lynch_surveillance.CRC_TREATMENT_*` | parameters | PROD_IMPORTED | documented (B.5) | PMS2's hazard ratio is the source's own assumption (labeled) |
| `lynch_surveillance.SURVEILLANCE_STOP_AGE` | parameters | PROD_IMPORTED | documented (B.5) | PMS2's hazard ratio is the source's own assumption (labeled) |
| `lynch_surveillance.TOP_PRINTED_AGE` | parameters | PROD_IMPORTED | documented (B.5) | PMS2's hazard ratio is the source's own assumption (labeled) |
| `lynch_surveillance.KANG_HR_REDUCED_EFFECT` | uncertainty | PROD_IMPORTED | not documented in detail (named only; a range for the sensitivity) | none |
| `lynch_surveillance.hazard_ratio_range` | uncertainty | PROD_IMPORTED | not documented in detail (named only; a range for the sensitivity) | none |
| `lynch_surveillance.KASTRINOS_TABLE2` | published comparator | PROD_IMPORTED | documented (B.5) | its discounting is unresolved (the code's note) |
| `lynch_surveillance.KASTRINOS_TABLE2_ICER` | published comparator | PROD_IMPORTED | documented (B.5) | its discounting is unresolved (the code's note) |
| `lynch_surveillance.KASTRINOS_SETTING` | published comparator | PROD_IMPORTED | documented (B.5) | its discounting is unresolved (the code's note) |
| `lynch_surveillance.KASTRINOS_DISCOUNT_NOTE` | published comparator | PROD_IMPORTED | documented (B.5) | its discounting is unresolved (the code's note) |
| `lynch_surveillance.GeneRisk` | evidence summary | PROD_IMPORTED | documented in part (`OPTIMAL` gives the protocol); the rest is an audit summary with no model | none |
| `lynch_surveillance.RISKS` | evidence summary | PROD_IMPORTED | documented in part (`OPTIMAL` gives the protocol); the rest is an audit summary with no model | none |
| `lynch_surveillance.OptimalStrategy` | evidence summary | PROD_IMPORTED | documented in part (`OPTIMAL` gives the protocol); the rest is an audit summary with no model | none |
| `lynch_surveillance.OPTIMAL` | evidence summary | PROD_IMPORTED | documented in part (`OPTIMAL` gives the protocol); the rest is an audit summary with no model | none |
| `lynch_surveillance.SURVEILLANCE_VS_NONE` | evidence summary | PROD_IMPORTED | documented in part (`OPTIMAL` gives the protocol); the rest is an audit summary with no model | none |
| `lynch_surveillance.INTERVAL_INTENSITY_EFFECT` | evidence summary | PROD_IMPORTED | documented in part (`OPTIMAL` gives the protocol); the rest is an audit summary with no model | none |
| `lynch_surveillance.ASPIRIN` | evidence summary | PROD_IMPORTED | documented in part (`OPTIMAL` gives the protocol); the rest is an audit summary with no model | none |
| `lynch_surveillance.UNRESOLVED` | evidence summary | PROD_IMPORTED | documented in part (`OPTIMAL` gives the protocol); the rest is an audit summary with no model | none |
| `lynch_surveillance.uniform_protocol_overspend` | evidence summary | PROD_IMPORTED | documented in part (`OPTIMAL` gives the protocol); the rest is an audit summary with no model | none |
| `lynch_surveillance.risk_spread` | evidence summary | PROD_IMPORTED | documented in part (`OPTIMAL` gives the protocol); the rest is an audit summary with no model | none |
| `lynch_surveillance.audit` | evidence summary | PROD_IMPORTED | documented in part (`OPTIMAL` gives the protocol); the rest is an audit summary with no model | none |
| `palb2_surveillance.per_carrier` | model | PROD_IMPORTED | documented (B.5), partially reproduced | oddity 7; `_female_ex` reads a life-table data file |
| `palb2_surveillance.carrier_rows` | model | PROD_IMPORTED | documented (B.5), partially reproduced | oddity 7; `_female_ex` reads a life-table data file |
| `palb2_surveillance.start_age_for` | model | PROD_IMPORTED | documented (B.5), partially reproduced | oddity 7; `_female_ex` reads a life-table data file |
| `palb2_surveillance.age_for_remaining_le` | model | PROD_IMPORTED | documented (B.5), partially reproduced | oddity 7; `_female_ex` reads a life-table data file |
| `palb2_surveillance._female_ex` | model | PROD_IMPORTED | documented (B.5), partially reproduced | oddity 7; `_female_ex` reads a life-table data file |
| `palb2_surveillance._avg_discount` | model | PROD_IMPORTED | documented (B.5), partially reproduced | oddity 7; `_female_ex` reads a life-table data file |
| `palb2_surveillance.LOWRY_PALB2` | model | PROD_IMPORTED | documented (B.5), partially reproduced | oddity 7; `_female_ex` reads a life-table data file |
| `palb2_surveillance.MRI_COST_2019` | model | PROD_IMPORTED | documented (B.5), partially reproduced | oddity 7; `_female_ex` reads a life-table data file |
| `palb2_surveillance.DIAG_MRI_2010` | model | PROD_IMPORTED | documented (B.5), partially reproduced | oddity 7; `_female_ex` reads a life-table data file |
| `palb2_surveillance.MRI_BIOPSY_2010` | model | PROD_IMPORTED | documented (B.5), partially reproduced | oddity 7; `_female_ex` reads a life-table data file |
| `palb2_surveillance.CPI_2010_TO_2019` | model | PROD_IMPORTED | documented (B.5), partially reproduced | oddity 7; `_female_ex` reads a life-table data file |
| `palb2_surveillance.UPTAKE` | model | PROD_IMPORTED | documented (B.5), partially reproduced | oddity 7; `_female_ex` reads a life-table data file |
| `palb2_surveillance.SCREEN_END` | model | PROD_IMPORTED | documented (B.5), partially reproduced | oddity 7; `_female_ex` reads a life-table data file |
| `palb2_surveillance.surgery_if_chosen` | surgery strategy | PROD_IMPORTED | documented (B.5, values) | event ages assumed (the code says so) |
| `palb2_surveillance.surgery_us_reconstructed` | surgery strategy | PROD_IMPORTED | documented (B.5, values) | event ages assumed (the code says so) |
| `palb2_surveillance.WEI_*` | surgery strategy | PROD_IMPORTED | documented (B.5, values) | event ages assumed (the code says so) |
| `palb2_surveillance.US_*` | surgery strategy | PROD_IMPORTED | documented (B.5, values) | event ages assumed (the code says so) |
| `palb2_surveillance.EVENT_AGES` | surgery strategy | PROD_IMPORTED | documented (B.5, values) | event ages assumed (the code says so) |
| `palb2_surveillance._df` | surgery strategy | PROD_IMPORTED | documented (B.5, values) | event ages assumed (the code says so) |
| `brca2_male_prostate.SCENARIO1` | printed strategies | PROD_IMPORTED | documented (B.5) | discounting held at the source's age-45 origin, not restated |
| `brca2_male_prostate.SCENARIO4_BIENNIAL_45_61` | printed strategies | PROD_IMPORTED | documented (B.5) | discounting held at the source's age-45 origin, not restated |
| `brca2_male_prostate.USD_PER_GBP_2022` | printed strategies | PROD_IMPORTED | documented (B.5) | discounting held at the source's age-45 origin, not restated |
| `brca2_male_prostate.PRICE_YEAR_GBP` | printed strategies | PROD_IMPORTED | documented (B.5) | discounting held at the source's age-45 origin, not restated |
| `brca2_male_prostate.check_printed` | printed strategies | PROD_IMPORTED | documented (B.5) | discounting held at the source's age-45 origin, not restated |
| `brca_men.pancreas_strategies` | strategies and cascade | PROD_IMPORTED | documented (B.5) | a man's male relatives are not counted (the code says so) |
| `brca_men.cascade_row` | strategies and cascade | PROD_IMPORTED | documented (B.5) | a man's male relatives are not counted (the code says so) |
| `brca_men.PANCREAS_MEN` | strategies and cascade | PROD_IMPORTED | documented (B.5) | a man's male relatives are not counted (the code says so) |
| `brca_men.CASCADE_ROWS` | strategies and cascade | PROD_IMPORTED | documented (B.5) | a man's male relatives are not counted (the code says so) |
| `brca_men.HBOC_PREVALENCE` | strategies and cascade | PROD_IMPORTED | documented (B.5) | a man's male relatives are not counted (the code says so) |
| `monogenic_comparator.ManagementArm` | comparator registry | PROD_IMPORTED | documented (B.5), no equation | none |
| `monogenic_comparator.MANAGEMENT_ARMS` | comparator registry | PROD_IMPORTED | documented (B.5), no equation | none |
| `monogenic_comparator.PALB2_LIFETIME_BREAST_RISK` | comparator registry | PROD_IMPORTED | documented (B.5), no equation | none |
| `monogenic_comparator.PALB2_OVARIAN_MANAGEMENT_CONFLICT` | comparator registry | PROD_IMPORTED | documented (B.5), no equation | none |
| `monogenic_comparator.arm_for` | comparator registry | PROD_IMPORTED | documented (B.5), no equation | none |
| `monogenic_comparator.arms_for_gene` | comparator registry | PROD_IMPORTED | documented (B.5), no equation | none |
| `monogenic_comparator.comparability_for` | comparator registry | PROD_IMPORTED | documented (B.5), no equation | none |
| `monogenic_comparator.penetrance_disagreement_span` | comparator registry | PROD_IMPORTED | documented (B.5), no equation | none |

### Engine consumers of these models (`econ/totals/modeled_total.py`, PROD_IMPORTED), documented here only as far as they value them

| Item | Status | Oddity |
|---|---|---|
| `_carrier_value` | documented (B.0.2, B.0.8) | oddity 3 |
| `price_factor` | documented (B.0.2, B.0.8) | oddity 3 |
| `PRICE_YEAR` | documented (B.0.2, B.0.8) | oddity 3 |
| `CPI_MEDICAL_CARE` | documented (B.0.2, B.0.8) | oddity 3 |
| `PAYER_KEYS` | documented (B.0.2, B.0.8) | oddity 3 |
| `NOT_HEADLINED` | documented (B.0.2, B.0.8) | oddity 3 |
| `CARRIER_VALUES` | documented (B.0.2, B.0.8) | oddity 3 |
| `HELD_VALUES` | documented (B.0.2, B.0.8) | oddity 3 |
| `held_rows` | documented (B.0.2, B.0.8) | oddity 3 |
| `carrier_xl_alport_early_raas` | documented (B.3) | counseling charge added (`charges_disclosure`) |
| `carrier_hh_male` | documented (B.4) | oddity 13; `cost_year` 2015 on a zero cost |
| `_lynch_cv` | documented (B.5) | none |
| `_lynch_kwargs` | documented (B.5) | none |
| `_lynch_lifetime` | documented (B.5) | none |
| `_lynch_trace` | documented (B.5) | none |
| `qale_at` | documented (B.5) | none |
| `carrier_palb2_surveillance` | documented (B.5) | uptake 0.474 applied to both QALYs and cost |
| `_bp_cv` | documented (B.5) | none |
| `brca_men_rows` | documented (B.5) | none |

### econ/lifecourse (no production use)

| Item | Kind | Reachability | Status | Oddity |
|---|---|---|---|---|
| `__init__.py` | package docstring | TOOL_ONLY | documented (B.6) | none |
| `streams.Stream` | streams | TOOL_ONLY | documented (B.6) | mid-cycle discounting, unlike most pediatric models |
| `streams.discount_factors` | streams | TOOL_ONLY | documented (B.6) | mid-cycle discounting, unlike most pediatric models |
| `streams.present_value` | streams | TOOL_ONLY | documented (B.6) | mid-cycle discounting, unlike most pediatric models |
| `streams.nmb` | streams | TOOL_ONLY | documented (B.6) | mid-cycle discounting, unlike most pediatric models |
| `streams.incremental` | streams | TOOL_ONLY | documented (B.6) | mid-cycle discounting, unlike most pediatric models |
| `streams.shift_start` | streams | TOOL_ONLY | documented (B.6) | mid-cycle discounting, unlike most pediatric models |
| `streams.horizon_capture` | streams | TOOL_ONLY | documented (B.6) | mid-cycle discounting, unlike most pediatric models |
| `streams.value_timing` | streams | TOOL_ONLY | documented (B.6) | mid-cycle discounting, unlike most pediatric models |
| `streams.check_temporal_causality` | streams | TOOL_ONLY | documented (B.6) | mid-cycle discounting, unlike most pediatric models |
| `streams.check_no_benefit_before` | streams | TOOL_ONLY | documented (B.6) | mid-cycle discounting, unlike most pediatric models |
| `streams.TIME_TO_VALUE_CLASSES` | streams | TOOL_ONLY | documented (B.6) | mid-cycle discounting, unlike most pediatric models |
| `counterfactual.Action` | worlds | TEST_ONLY | documented (B.6) | none |
| `counterfactual.World` | worlds | TEST_ONLY | documented (B.6) | none |
| `counterfactual.Counterfactual` | worlds | TEST_ONLY | documented (B.6) | none |
| `diagnosis_timing.DiagnosisTiming` | timing distribution | TOOL_ONLY | documented (B.6) | none |
| `option_value.deferred_option_value` | option value | TOOL_ONLY | documented (B.6) | none |
| `family_ledger.RelativeGroup` | relatives' value | TOOL_ONLY | documented (B.6) | none |
| `family_ledger.family_ledger` | relatives' value | TOOL_ONLY | documented (B.6) | none |
| `exposure_tree.DrugOption` | PGx exposure | TOOL_ONLY | documented (B.6) | none |
| `exposure_tree.summarize` | PGx exposure | TOOL_ONLY | documented (B.6) | none |
| `confirmatory.confirmatory_threshold` | threshold | TOOL_ONLY | documented (B.6) | none |
| `confirmatory.InformationItem` | threshold | TOOL_ONLY | documented (B.6) | none |
| `confirmatory.rank_information` | threshold | TOOL_ONLY | documented (B.6) | none |
| `population.ProgramInputs` | program value | TEST_ONLY | documented (B.6) | none |
| `population.program_value` | program value | TEST_ONLY | documented (B.6) | none |
| `population.max_justifiable_test_price` | program value | TEST_ONLY | documented (B.6) | none |
| `population.min_actionable_yield` | program value | TEST_ONLY | documented (B.6) | none |
| `population.budget_impact` | program value | TEST_ONLY | documented (B.6) | none |
| `uncertainty.beta_from_mean_se` | distributions | TEST_ONLY | documented (B.6) | none |
| `uncertainty.gamma_from_mean_se` | distributions | TEST_ONLY | documented (B.6) | none |
| `uncertainty.lognormal_from_ci` | distributions | TEST_ONLY | documented (B.6) | none |
| `uncertainty.Dist` | distributions | TEST_ONLY | documented (B.6) | none |
| `uncertainty.draw_all` | distributions | TEST_ONLY | documented (B.6) | none |
| `uncertainty.summarize` | distributions | TEST_ONLY | documented (B.6) | none |
| `uncertainty.convergence` | distributions | TEST_ONLY | documented (B.6) | none |
| `uncertainty.ceac` | distributions | TEST_ONLY | documented (B.6) | none |
| `status.ValueStatus` | display rules | TOOL_ONLY | documented (B.6), no equation | none |
| `status.ZeroKind` | display rules | TOOL_ONLY | documented (B.6), no equation | none |
| `status.display_step` | display rules | TOOL_ONLY | documented (B.6), no equation | none |
| `status.fmt_money` | display rules | TOOL_ONLY | documented (B.6), no equation | none |
| `status.render_value` | display rules | TOOL_ONLY | documented (B.6), no equation | none |
| `claims.Claim` | report checks | TEST_ONLY | documented (B.6), no equation | none |
| `claims.extract_figures` | report checks | TEST_ONLY | documented (B.6), no equation | none |
| `claims.validate_report` | report checks | TEST_ONLY | documented (B.6), no equation | none |
| `claims.lint_language` | report checks | TEST_ONLY | documented (B.6), no equation | none |
| `case_input.FIELDS` | input record | TEST_ONLY | documented (B.6), no equation | none |
| `case_input.validate_case` | input record | TEST_ONLY | documented (B.6), no equation | none |
| `case_input.require` | input record | TEST_ONLY | documented (B.6), no equation | none |
| `case_input.data_dictionary_rows` | input record | TEST_ONLY | documented (B.6), no equation | none |


## Checklist C. The reproductive arm, value of information and wellness

Repository at commit 7e5bc53b, read-only. One line per model-bearing function, class or table found in this slice.

**Reachability column.** The status comes from `validation/production_reachability.json`. `module_seed_class` is a module-level import closure and does not prove a function is called (the file's own `_corrections` says so). Labels used:

- **production (traced):** a capability entry records the producer as CALLED on the traced runs. The entries used are `sign_stability` (ACTIVE, `analyze_evpi`), `economic_refusal_predicate` (ACTIVE, consumer `_collect`), `markov_cohort_model` (ACTIVE_UNDECLARED) and `source_genre_refusal` (ACTIVE).
- **production (inferred):** the module is PROD_IMPORTED and a call chain from a traced function was read in the code. The main case is `analyze_value_of_information`, which calls the ACTIVE `analyze_evpi` and runs its other blocks unconditionally in sequence.
- **PROD_IMPORTED, caller unconfirmed:** no production caller was found inside the folders this draft may read. `pipeline/` and `report/` were not read.
- **tests only / tools only:** the module or its only readable caller is TEST_ONLY or TOOL_ONLY.

The old `econ.*` alias shims (for example `econ.reproductive_value`) are classed TEST_ONLY, but each is the same module object as its canonical module. Every line below uses the canonical module's class.

**PMIDs.** About 80 PMIDs cited in this slice were looked up on PubMed (2026-11-06). Every one that was looked up resolves to the paper, journal and year the code names, so none of those looks wrong. Not looked up: the three `WELLNESS_ECONOMICS` PMIDs (17634462, 21183627, 30696823) and some prose-only PMIDs (for example 38153868 and 32533132). Where a correct PMID points at a source of the wrong *kind* for the number it carries, that is noted as an oddity.

### Reproductive arm: `econ/pathways/reproductive/reproductive_value.py` (PROD_IMPORTED)

| # | Location | Reachability | Documented | Oddities |
|---|---|---|---|---|
| R1 | `reproductive_value.py` (`AVERTED_OUTCOMES`, `AvertedOutcome`) | PROD_IMPORTED; read by `reproductive_risk_costs._child_cost` and `value_carrier_findings` | documented (C.2.1) | **SMN1:** a one-time $2,100,000 here, $2,125,000 in `reproductive_canonical.SMN1_RECORD`. **HBB:** exa-cel is priced here at a $2,200,000 list price, but `HBB_SCD_RECORD` declares curative gene therapy "deliberately not priced" for want of an uptake rate. **PAH:** here a flattened $37,949 a year over 65 years (PV $1,079,758.78). The canonical record's banded PV is $993,763.67, and that record's own comment says flattening overstates. The GBA note says "2009 currency, no deflator applied", although `econ/parameters/currency.py` has a CPI-U medical series. |
| R2 | `reproductive_value.py` (`_annuity_pv`) | as R1 | documented (C.2.1) | This is NOTATION's $a(n)$, an ordinary annuity. It is not the trapezoidal factor of the same name in the VOI module. The rate defaults to a 0.03 literal, not the registry `discount_rate` (also listed in `docs/evidence/PSA-REACHABILITY.md`). |
| R3 | `reproductive_value.py` (`averted_value`) | as R1 | documented (C.2.1) | `wtp=100_000.0` and `rate=0.03` are literal defaults, not registry reads. |
| R4 | `reproductive_value.py` (`P_AVERT_GIVEN_SCREENED`, `P_AFFECTED_BOTH_CARRIERS`, `COST_PARTNER_SCREEN_USD`) | as R1 | documented (C.2.2) | USD/AUD is an assumed 0.65. The repository's own convention (`currency.to_usd`, AUD 2023 at the G.5A rate 0.6644, moved to 2024) gives $405.94, not $386.75, for AUD 595. The comment says the difference "moves the result by under a percent". |
| R5 | `reproductive_value.py` (`ReproductiveFinding`: `p_affected_child`, `expected_qaly`, `expected_cost_averted`, `gross_benefit`, `expected_avert_episodes`, `nmb`, `breakeven_avert_cost`) | as R1 | documented (C.2.2) | `expected_qaly` is rounded to 6 dp and `expected_cost_averted` to 2 dp before `gross_benefit` is formed. CFTR gross is $58,483.43 against an unrounded $58,483.45. |
| R6 | `reproductive_value.py` (`AVERT_COST_USD`, `AVERT_COST_UNSOURCED`) | as R1 | documented (C.2.2) | The string contains the British "LICENCE" ("THIS IS NOT A LICENCE TO CHARGE A NUMBER") and reaches the payload as `avert_cost_blocker`. |
| R7 | `reproductive_value.py` (`MONITOR_PATHWAYS`, `_monitor_rows`, `_monitor_row`) | as R1, conditional on a modeled ped111 row; `_monitor_rows` reads `data/pediatric_registry/registry.json` | documented (C.2.3) | ped111 currently gives 0.2842 QALY and a $142.19 payer cost per boy. The risk ladder (R15) also multiplies this row by HFE penetrance 0.425; this pathway does not (see R15). |
| R8 | `reproductive_value.py` (`_modifier_block`) | as R1 | documented (C.2.2, refusal rule) | Calls `core.cftr_panel`, which is outside read scope; behavior was read from the call only. |
| R9 | `reproductive_value.py` (`P_PLANNING_PREGNANCY`, `P_PLANNING_WITHIN_2Y_BY_UNION`, `ROUTINE_SCREENING_UPTAKE_RANGE`, `ATTRIBUTION_BLOCKED_REASON`) | as R1 | documented (C.2.2) | The NCHS Data Brief numbers are cited without a PMID; none exists. |
| R10 | `reproductive_value.py` (`value_carrier_findings`) | PROD_IMPORTED, caller unconfirmed. The only readable caller is `econ/audit/report_payload.py`, which is TEST_ONLY. `docs/evidence/LIVE-ECON-CALL-GRAPH.md`, dated 2026-09-11 and older than this commit, reports a `pipeline.py` call. | documented (C.2.2) | **Total:** `total_nmb` is None whenever any avert-birth finding is present, so `expected_value` is None too. **Comment overstates:** the comment says the $29,048.34 path was "LIVE ... in `build_payload()`", but `build_payload` is now in a TEST_ONLY module. **Fallback table:** the `_GENE_CONDITION` fallback reads `CARRIER_ECONOMICS`, whose CF figure the module's own comment calls a pre-modulator placeholder. |

### Reproductive arm: `reproductive_risk_costs.py`, `reproductive_information.py`, `reproductive_canonical.py`, `cascade_value.py`, `roh_panel_value.py` (all PROD_IMPORTED)

| # | Location | Reachability | Documented | Oddities |
|---|---|---|---|---|
| R11 | `reproductive_risk_costs.py` (`_klass`, `_partner_frequency`, `_penetrance`) | PROD_IMPORTED, caller unconfirmed (no readable caller of `reproductive_risk_costs`) | documented (C.2.5) | `GENERIC_PARTNER_FREQ = 0.01` is a fallback "1 in 100" with no source. |
| R12 | `reproductive_risk_costs.py` (`_child_cost`, the five-rung ladder) | as R11 | documented (C.2.5) | The canonical record outranks `AVERTED_OUTCOMES`, so this ladder and `value_carrier_findings` price CFTR, HBB and PAH from different tables. CFTR: $499,902 to $8.22M here, against $7.72M modulator-only there. HBB: $722,266 here, against $2.2M there. |
| R13 | `reproductive_risk_costs.py` (`_test_cost`, `KNOWN_VARIANT_TEST`) | as R11 | documented (C.2.5) | CPT 81403 at $185.20 is used "as the price of a known-variant test", a stated proxy. |
| R14 | `reproductive_risk_costs.py` (`_not_a_disease_allele`, `_no_risk_to_resolve`) | as R11 | documented (C.2.5, refusal rule) | none |
| R15 | `reproductive_risk_costs.py` (`risk_row`, `reproductive_risk_costs`) | as R11 | documented (C.2.5) | **HFE:** `p_child` multiplies the ped111 row by the HFE penetrance midpoint 0.425 and by 0.5 for boys, giving 0.005844. `ReproductiveFinding` uses penetrance 1.0 for the same row (0.01375 before uptake). `MONITOR_PATHWAYS` says the per-boy value already contains the disease probability, so the ladder appears to apply penetrance twice (conservative direction). **Constants:** `WTP` and `RATE` are module literals. |
| R16 | `reproductive_information.py` (`partner_testing`) | production (inferred: `analyze_value_of_information` → `modeled_total.build` → `modeled_total.reproductive_information` → `partner_testing`) | documented (C.2.6) | The module docstring calls CPT 81220 "the one partner test with a sourced US price in this repository". `MONITOR_PATHWAYS` (CPT 81256, $65.36), `KNOWN_VARIANT_TEST` (CPT 81403) and the ROH module (CPT 81443, 81329) now carry others. `econ/research/reproductive_state.py` (`ResidualRisk`) says "no panel detection rate is registered anywhere in this repository", but this module computes residual risk at detection 0.90 and 0.99. |
| R17 | `reproductive_information.py` (`_priced_part`, `_ABCA3_PARTS`, `CONDITION_EVIDENCE`, `_implied_one_in`) | as R16 | documented (C.2.6) | The ABCA3 floor mixes a 2011 HCUP cost (inflated to 2024) with a 2024 Medicare payment. The mix is stated in the code. |
| R18 | `reproductive_canonical.py` (`CostComponent.present_value`, `HealthComponent.present_value`, `ProbabilityBasis.carrier_freq/weight_for/weight`, `ReproductiveRecord.evaluate`) | PROD_IMPORTED; `evaluate` is called by R12. LIVE-ECON-CALL-GRAPH (2026-09-11) reports the rendered CFTR range $2,464 to $60,948, which equals `scenarios()` here. | documented (C.2.4) | `_INFLATION_NOTE` says "no sourced medical-CPI series is registered in this repo". `econ/parameters/currency.py` now carries CPI-U medical care (BLS CUUR0000SAM). |
| R19 | `reproductive_canonical.py` (`CFTR_RECORD`, `SMN1_RECORD`, `HBB_SCD_RECORD`, `PAH_RECORD`, `CANONICAL_RECORDS`) | as R18 | documented (C.2.4) | **Counseling cost:** `genetic_counselling` is $400 uncited. `cost_utility_registry.COSTS["genetic_counselling_visit"]` holds a sourced $213.67 (CPT 99205). Both labels use the British spelling. **Exchange rate:** EUR 2016 at 1.107 is a module literal. G.5A gives 1.1072 and the CPI factor to 2024 is 1.216, which is not applied. |
| R20 | `reproductive_canonical.py` (`conservative_labels`, `all_known_labels`, `scenarios`) | as R18 (caller in `pipeline/` per LIVE-ECON-CALL-GRAPH, unconfirmed here) | documented (C.2.4) | none |
| R21 | `reproductive_canonical.py` (`waterfall`) | PROD_IMPORTED, caller unconfirmed (no readable caller) | documented (C.2.4) | none |
| R22 | `cascade_value.py` (`CascadePathway`, `MENDELIAN_FIRST_DEGREE_SHARING`, `APOB_FH_CASCADE`, `CASCADE_PATHWAYS`) | PROD_IMPORTED. The only readable consumer of `CASCADE_PATHWAYS` is `econ/audit/report_payload.py` (TEST_ONLY). | documented (C.2.8) | `expected_value` and `scenario_range` are None for the only registered pathway. The `scenario_range` uptake defaults (0.15, 0.70) are stipulated in the code. |
| R23 | `cascade_value.py` (`DiagnosticOdysseyEvaluation`, `evaluate_odyssey_for_carrier_panel`) | as R22 | documented (C.2.8) | Returns None for every listed finding, by design. |
| R24 | `roh_panel_value.py` (`_per_couple`, `_expected`, `_breakeven`, `roh_panel_value`) | production (inferred; the tier value is conditional on an assessed ROH, otherwise the not-assessed expectation is used: `analyze_value_of_information` → `assess_carrier_panel_prior` → `roh_panel_value`). D-036 names `report/pages/economics/voi.py` (`roh_value_card`) and `report/pages/roh.py` (`_roh_value_html`). | documented (C.2.7) | **Exchange rate:** the lifetime cost A$245,310.25 (2021-22) is converted at an assumed 0.65 and not restated, giving $159,451.66. `currency.to_usd(…, "AUD", 2022)` gives $175,908.71, about 10% higher. The NOTES say "none is restated". **Mixed sources:** Haque 2016 (94 conditions) yield is combined with Schofield 2025 (569 conditions) value, as the NOTES state. |
| R25 | `roh_panel_value.py` (`partner_relationship_risk`) | as R24 (D-037) | documented (C.2.7) | Not in the dollar value, by design. |
| R26 | `econ/research/reproductive_state.py` (state machine, `ResidualRisk`, `DecisionCostComponent`) | tools only (TOOL_ONLY) | not documented as a model: it prices nothing by construction (its docstring) | Its residual-risk docstring writes the posterior as `prior x (1 - detection_rate)`, not the Bayes form $p(1-d)/(1-pd)$ that `reproductive_information` uses. It also contradicts R16 on whether a detection rate exists. |

### Value of information: `econ/voi/value_of_information.py` (PROD_IMPORTED; `analyze_evpi` ACTIVE)

| # | Location | Reachability | Documented | Oddities |
|---|---|---|---|---|
| V1 | `value_of_information.py` (`WTP`, `DISCOUNT_RATE`, `DISCOUNT_SENSITIVITY`) | production (inferred) | documented (C.3.1) | `WTP` is a module literal, low/base/high $50,000/$100,000/$150,000, cited "Neumann NEJM 2014". The registry `wtp_per_qaly` is the same $100,000 cited to Vanness 2021 (PMID 33136426) with range $51,000 to $209,000. The two sensitivity ranges differ. `DISCOUNT_RATE` is a literal, so registry overrides of `discount_rate` do not reach `_finding_nmb`. |
| V2 | `value_of_information.py` (`_TEST_COST_PARAM`, `test_cost_for`) | production (inferred) | documented (C.3.1) | The comment says "`cost_wgs` is 300.0, the same number the literal carried". The registry `cost_wgs` is $599 at this commit. |
| V3 | `value_of_information.py` (`COI`, `_COI_PARAM_SOURCE`) | production (inferred) | documented (C.3.1) | `coi_pathogenic_generic` ($100,000) is cited to the ACMG SF v3.2 gene list (PMID 37347242, a practice guideline). `coi_iron_overload` ($40,000) is cited to the HEIRS screening study (PMID 15858186). Both PMIDs are correct, but neither paper is a cost-of-illness source. |
| V4 | `value_of_information.py` (`MARGINAL_COST_FRACTION`) | production (inferred) | documented (C.3.1) | A 0.60 literal duplicates the registry `marginal_cost_fraction` (0.6, beta 0.4 to 0.8). The pooled engine samples the registry value; `_finding_nmb`, `_psa` and `analyze_evpi` use the pinned literal. |
| V5 | `value_of_information.py` (`PGX_CEA`) | production (inferred) | documented (C.3.2); the per-pair evidence belongs to the PGx drafter | `voi_priors.resolve` refuses every PGx quantity (no intervals), so PGx rows are always SCENARIO_ONLY in EVPI. |
| V6 | `value_of_information.py` (`_annuity_pv`) | production (inferred) | documented (C.3.2) | Trapezoidal: $\tfrac12+\sum_{t=1}^n v^t-\tfrac12v^n$. This is not NOTATION's $a(n)$; for n=25 it gives 17.674 against 17.413. Only its average, `_annuity_pv(H)/H`, is used. |
| V7 | `value_of_information.py` (`_collect`, `_xlinked_candidates`, `_registry_candidates`, `_refusal_semantics`) | production (traced: `economic_refusal_predicate` names `_collect`) | documented (C.3.2, routing summary) | The per-path horizons set here (PGx 20, curated 25, ClinVar 30, predicted 25) are overwritten to 10 for gene-specific rows by `econ/methods/pool_inputs.prepare`. The curated and PGx horizons survive. |
| V8 | `value_of_information.py` (`_gene_penetrance`, `_gene_rrr`, `_gene_cost`, `_gene_to_econ`, `_BASELINE_PARAM_FOR_COI`, `_RRR_PARAM_FOR_COI`, `_baseline_for_condition`, `_rrr_for_condition`, `_qaly_decrement_for`) | production (inferred) | documented (C.3.2) | none |
| V9 | `value_of_information.py` (`CANONICAL_CONDITION_TO_COI`, `NON_MONOGENIC_CONSTRUCTS`, `_coi_for_condition`, `_classify_category`) | production (inferred) | documented (C.3.2, routing summary) | The generic tokens ("genotype", "exercise", "lifestyle", "wellness") still route to the CAD anchor. The code says this is left on purpose and flagged. |
| V10 | `value_of_information.py` (`EVIDENCE_HAIRCUT`, `_evidence_haircut`, `_pool_haircut`, `_poolable`) | production (inferred) | documented (C.3.2) | The haircuts are judgment calls with no citation; the code says so. |
| V11 | `value_of_information.py` (`NOT_VALUED`, `_not_valued_reason`) | production (inferred) | documented (C.3.2) | `NOT_VALUED["Family Planning"]` says "Reproductive findings are deliberately never monetized ... surfaced as a recommendation rather than a dollar value". D-036/D-037 (ROH value) and the risk ladder (R15) now attach labeled dollar figures, so the text is stale. |
| V12 | `value_of_information.py` (`missing_pathway_fields`, `_finding_nmb`) | production (inferred) | documented (C.3.2) | Under `registry_draw` the row's own `p_event`, `rrr`, `qaly` and `coi` are replaced by draws of the condition-level registry parameter. The EVPI corners therefore concern the anchor's interval, not the row's point value; a T2D row with rrr 0.30 has its corners at 0.48 and 0.66. |
| V13 | `value_of_information.py` (`hypothetical_terms`) | production (inferred) | documented (C.3.3) | none |
| V14 | `value_of_information.py` (`analyze_value_of_information`: `voi_expost_point`, `voi_expost_undiscounted`, `marginal_chip_to_wgs`, `chip_value_point`) | production (traced, by the `sign_stability` chain); the stage-18 caller is named in `econ/contracts.py` | documented (C.3.3) | `n_mc` defaults to 5,000. `docs/METHODS.md` section 5 states N = 10,000. The pipeline's argument is outside read scope. |
| V15 | `value_of_information.py` (`_beta`, `_gamma`, `_CONFIDENCE_CONC`, `_psa`) | production (inferred) | documented (C.3.4) | **Unsourced spreads:** the headline `voi_expost_mean`, CI, `prob_cost_effective`, CEAC, VaR and CVaR still use the `_CONFIDENCE_CONC` spreads (200/50/10) and a lognormal(0, 0.15) cost environment. `voi_priors` calls these unsourced. The real option, utility, behavioral and welfare framings inherit them through `voi_expost_mean`. **Fixed inputs:** QALY, intervention cost, test cost and λ are not drawn. **Attribution:** the `uncertainty_psa` capability names `econ.engine.run_psa`, not this function. |
| V16 | `value_of_information.py` (`_tornado`) | production (inferred) | documented (C.3.4) | Only λ and r are swung. |
| V17 | `value_of_information.py` (`analyze_evpi`) | production (traced: `sign_stability` ACTIVE) | documented (C.3.5) | The corner sign-stability check covers the cited box $[low, high]$. The Monte Carlo draws come from unbounded fitted distributions (the clamp was removed 2026-10-14). A row can therefore be "sign stable" while `prob_decision_reversal` is above 0: the synthetic costly-T2D example gives 0.8%. |
| V18 | `econ/parameters/voi_priors.py` (`licensed`, `_registry_keys_for`, `resolve`, `draw_overrides`, `corner_overrides`, `coverage`, `SHAPES`) | production (inferred, through V17) | documented (C.3.5) | The `corner_overrides` docstring gives `nmb = p_event * rrr * disc * haircut * (qaly * wtp + coi * mcf) - interv`, which matches `_finding_nmb`. |
| V19 | `value_of_information.py` (`analyze_evppi`) | production (inferred) | documented (C.3.6) | Always returns `available: False` (NOT_A_RESEARCHABLE_PARAMETER), because the only stratified parameter is λ. It still draws n × findings NMBs before returning, and the code after the early return is unreachable. |
| V20 | `value_of_information.py` (`_lipid_panel_candidate`) → `econ/pathways/cardio/lipid_evsi.py` (`evaluate`, `stratum_key`, `LipidEvsi`, `design_uncertainty`) | production, conditional on observed age 30 to 79, sex, SBP and eGFR with no lipid panel on record (`lipid_evsi` PROD_IMPORTED) | documented (C.3.7) | **Docstring constants:** the docstring threshold uses 0.27 (0.79%); the code reads `statin_rrr_primary` 0.275, giving 0.774%. **Renormalization:** the `TC_RANGE` comment says dropped weight is reported "rather than renormalized away", but `evaluate` divides by the kept weight, which renormalizes. **Unfinished:** `design_uncertainty` always raises NotImplementedError. **Naming:** the quantity is EVPPI on (TC, HDL), not EVSI, as its own `as_dict` says. **Duplicated price:** the test cost $13.09 is a literal that duplicates `cost_utility_registry.COSTS["lipid_panel"]`. |
| V21 | `value_of_information.py` (pooled block: `_mk`, `_mk_all`, `_prep_for_reference`, `_rebuild`, `_arm`, `structural` inputs) | production (inferred); internals in `econ/methods/engine.py` (engine drafter) | documented (C.3.8, with the engine equations as called) | **Structural inputs:** the annual incidence is `baseline_risk/25` and the annual intervention is `intervention_cost/10`. Both are literals with no stated basis. |
| V22 | `econ/methods/engine.py` (`pool_findings`, `ConditionPool`, `evaluate_pools`, `run_psa`, `ceac`, `tornado`, `incremental_analysis`) | production (traced: `uncertainty_psa` names `run_psa` and `ceac`) | cross-referenced only (engine drafter); equation given in C.3.8 | none checked beyond the equation |
| V23 | `econ/methods/markov.py` (`rate_to_prob`, `_gompertz_mortality`, `build_transition_matrix`, `run_markov`, `markov_cost_effectiveness`, `validate_markov`, `budget_impact`) | production (traced: `markov_cohort_model` ACTIVE_UNDECLARED) | documented (C.3.9) | **Unregistered constants:** Gompertz a=1e-4, b=0.085, excess mortality 0.035, incidence 0.010, RRR 0.30, costs $250 and $12,000, utilities 0.90 and 0.68. All are function defaults, unregistered, and labeled LEGACY_STRUCTURAL. **Test cost:** `budget_impact(test_cost=300.0)`, against registry `cost_wgs` $599. **Stale path:** `LEGACY_LY_BASIS` names `econ/engine.py`, which is now `econ/methods/engine.py`. |
| V24 | `value_of_information.py` (`GROSSMAN`, `analyze_health_capital`) | production (inferred) | documented (C.3.10) | **Unexplained factor:** `monetized_gain = pv_gap × WTP × 0.10`; the 0.10 has no comment or source. **Hardcoded:** the investment of 0.012 per year is a hardcoded literal. |
| V25 | `value_of_information.py` (`REAL_OPTIONS`, `analyze_real_option`) | production (inferred) | documented (C.3.11) | `knowledge_growth` k enters only as $(1+k)^0$ and `vol` is unused; both appear in the output. |
| V26 | `value_of_information.py` (`_risk_adjusted`) | production (inferred) | documented (C.3.12) | **Two CE formulas:** this certainty equivalent uses $\mu-\tfrac{\gamma}{2}\sigma^2/\max(|\mu|,1)$, while `analyze_utility` uses $/(W+\mu)$. Both are called "certainty equivalent". **SD source:** the SD is recovered from the `_psa` CI (unsourced spreads, V15). |
| V27 | `value_of_information.py` (`analyze_utility`, `WEALTH_REFERENCE`) | production (inferred) | documented (C.3.12) | Reference wealth is $60,000, a modeling reference agent. |
| V28 | `value_of_information.py` (`analyze_behavioral`) | production (inferred) | documented (C.3.13) | The prospect-theory parameters (0.88, 2.25, 0.61) are cited to Tversky & Kahneman 1992; there is no PMID (economics literature). The present-bias β = 0.7 is a literal. |
| V29 | `value_of_information.py` (`analyze_welfare_comparison`) | production (inferred) | documented (C.3.14) | All inputs are function defaults (premium 0.15, breach 0.02 per year, horizon 40, loss $25,000, participation 0.85 against 0.60). Only the participation figures carry a citation (Miller & Tucker 2018, no PMID). |
| V30 | `value_of_information.py` (`analyze_insurance_economics`) | production (inferred) | documented (C.3.14) | Text only; no computation. |
| V31 | `value_of_information.py` (`analyze_penetrance_posterior`) | production (inferred; the pooled engines' own call of it was removed on 2026-11-24, A18) | documented (C.3.15) | The ascertainment inflation 2.0 and Bayes factors 2.5 and 0.8 are literals; the cited papers (Begg 2002, Gabai-Kapara 2014) carry no PMID in the code. |
| V32 | `value_of_information.py` (`shrink_effect_size`) | PROD_IMPORTED; no readable caller in this module | documented (C.3.15) | The 0.5 factor below threshold and the 0.55 and 0.35 constants are not derived from Zhong & Prentice; the code states no derivation. |
| V33 | `value_of_information.py` (`ROH_FOUNDER_F_THRESHOLD`, `ROH_PANEL_TIERS`, `assess_carrier_panel_prior`) | production (inferred) | documented (C.3.16) | The comment before the call says "Deliberately qualitative ... contributes nothing to any dollar total". Since D-036 the block carries a labeled dollar valuation (still in no total), so "qualitative" is stale. The fallback on error sets `monetized: False`; the normal path sets True. |
| V34 | `value_of_information.py` (cascade proxy, `_RELATIVES_TESTED_PER_POSITIVE_INDEX`) | production (inferred) | documented (C.2.8) | The comment says "The multiplier is n_relatives * p_relative by construction (1.5 at default values)". The code uses 1.33 and no $p_{\text{relative}}$. |
| V35 | `value_of_information.py` (`employer_value` block) | production (inferred) | documented (C.3.17) | `_pgx_count` calls `_classify_category(f.get("category"), f.get("finding"))`. The rows from `_collect` carry `source_category` and `label`, not `category` and `finding`, so by static reading `_pgx_count` is always 0 and the PGx employer line never prints. |
| V36 | `value_of_information.py` (`MARKET_PRICE_ITEMS`, `CONSOLIDATED_PRICE`, `_price_panel`) | production (inferred) | documented (C.3.17) | `CONSOLIDATED_PRICE` = $300 against `cost_wgs` $599. `shared_test_cost.CONSOLIDATED_GENOME_PRICE` "mirrors" the same $300. |
| V37 | `value_of_information.py` (`_resolve_age`, `DEFAULT_HORIZON_AGE`) | production (inferred) | documented (C.3.1) | With no observed age, every age-dependent framing (health capital, real option, Markov) runs at 35. |
| V38 | `value_of_information.py` (`genomic_corrections` and `longevity` blocks) | production (inferred); computed in `risk/genomic_statistics.py` | not documented (computed outside this slice, on illustrative inputs: PRS 90th percentile, prevalence 0.06) | `penetrance_brca2_population` is not in `PARAMS`, so the 0.55 fallback always applies. |
| V39 | `value_of_information.py` (`_decision_analysis`, the HEMA block, `modeled_total` call) | production (inferred) | not documented (decision structures, HEMA and the modeled total belong to the other drafters) | none checked |
| V40 | `econ/methods/cohort_simulator.py` (`personalize_for_report`) | PROD_IMPORTED, caller unconfirmed (`econ/contracts.py` says stage 18 adds `personalized`; the pipeline is outside read scope); conditional on an established `voi_state` | documented (C.3.18) | **Hard-coded prices:** chip and WGS strategy costs are $100 and $600 literals (registry: $100 and $599). **Test cost charged twice:** the value `total` is already net of the run's test cost, and the strategy cost is subtracted again. **Identical-QALY strategies:** with no sequencing-only value, chip and WGS have identical mean QALYs and independent noise, so the CEAC is a coin flip (the code notes this). |
| V41 | `econ/methods/cohort_simulator.py` (`simulate_cohort`, `_sample_persona`, `_persona_findings`, `_score`, `_reference_totals`, `PREVALENCE`) | as V40 (feeds the percentile) | documented (C.3.18) | **Refused carrier construct:** the reference population prices a "Recessive carrier status" line (p 0.04, rrr 0.5, QALY 0.2, $400, `Pathogenic` anchor) at $1,087 per carrier. Those are the hardcoded carrier literals `_collect` says were removed because carriers are "reported, never priced". 60% of personas carry one. **Generic PGx, undiscounted:** persona PGx rows use `PGx-generic` with no horizon, so they are undiscounted ($162 each), unlike production's 20-year PGx rows. The person's percentile is placed against a population priced on constructs the person's own analysis refuses. **Spelling:** `"revenue_maximising_price"` and "deprioritise" are British spellings in output strings. |
| V42 | `econ/methods/cohort_simulator.py` (`data_asset_ltv`) | as V40 | documented (C.3.18) | Knowledge growth is 0.07 here and 0.08 in `REAL_OPTIONS`. |
| V43 | `econ/methods/cohort_simulator.py` (`segment_analysis`, `demand_curve`, `adoption_curve`, `explain_cohort`) | PROD_IMPORTED, caller unconfirmed | not documented (market-level analyses, not part of the personalized panel) | `adoption_curve` Bass p=0.03 and q=0.38 are "category averages, not fitted"; the code says so. |
| V44 | `econ/methods/frontier.py` (`cost_effectiveness_frontier`, `frontier_psa`) | PROD_IMPORTED, called by V40 | documented (C.3.18) | `frontier_psa` defaults the cost SD to $0.30 \cdot c + 25$, unsourced. |

### Wellness and supplement economics

| # | Location | Reachability | Documented | Oddities |
|---|---|---|---|---|
| W1 | `wellness/supplement_economics.py` (`compare_strategies`) | production (inferred: `wellness.supplements.build_supplement_stack` → `price_stack`; both modules PROD_IMPORTED; `pipeline.stages.wellness` and `supplements_novel` are PROD_IMPORTED); conditional on a positive-tier stack | documented (C.4.1) | none |
| W2 | `supplement_economics.py` (`test_first_rows`, `_prevalence`, `_sensitivity`, `_status`, `_card_cost`, `_price_of`, `_test_input`, `tier_of`) | as W1 | documented (C.4.1) | The prices, prevalences and need lines live in `data/supplements/economics.json` and `product_evidence.json`, outside this draft's read scope, so the worked examples use labeled illustrative inputs. The state string `"unit_not_recognised"` is British. |
| W3 | `supplement_economics.py` (`_k2_rows`) | as W1 | documented (C.4.2) | The extra INR checks fall back to `default` or 1.0 when not sourced, and the row is then labeled DEFAULT. |
| W4 | `supplement_economics.py` (`_withheld_rows`, `_avoid_row`) | as W1 | documented (C.4.2) | none |
| W5 | `supplement_economics.py` (`_iron_units`) | as W1 | documented (C.4.2, a quantity, not a price) | none |
| W6 | `supplement_economics.py` (`_interaction_rows`, `decision_rows`, `price_stack`, `log_line`, `money_figures`) | as W1 | documented (C.4.2, the NOT CALCULATED rule) | none |
| W7 | `wellness/supplements.py` (`_price_at_dose`, `_price_d3_only`, `attach_product_evidence`, the stack totals, `CATALOG_COST_BASIS`, catalog `monthly_cost_usd`) | production (inferred: `wellness.supplements` PROD_IMPORTED) | documented (C.4.3) | The catalog monthly prices ($7 to $28) are labeled "default assumption, not sourced" in the code. |
| W8 | `wellness/supplement_intelligence.py` (`_cost_per_day`, `DAYS_PER_MONTH`) | production (inferred) | documented (C.4.3) | none |
| W9 | `wellness/supplement_dashboard.py` (per-day fallback `monthly / 30.4`, `render_dashboard_html`, `render_report_section`) | production (inferred) | documented (C.4.3) | 30.4 is retyped here rather than imported from `DAYS_PER_MONTH`. |
| W10 | `wellness/vitamin_d_dosing.py` | production (inferred) | not documented as a price: it computes a dose and prices nothing. The dose is priced by W7 `_price_at_dose`. | none |
| W11 | `econ/totals/health_economics.py` (`WELLNESS_ECONOMICS`, `_wellness_findings`, `_src_declares_genre_mismatch`, `_withheld_value`) | production (traced: `source_genre_refusal` ACTIVE; the Nutrition entry is recorded there as "not reproduced ... unverified") | documented (C.4.4) | All three rows (Nutrition, Fitness, Sleep) declare SOURCE-GENRE MISMATCH, so the curated figures ($8,000/0.15, $12,000/0.20, $6,000/0.10) are withheld as `curated_outcome_value` and `curated_qaly_gain`. |

### Cost machinery: `econ/parameters/` (all PROD_IMPORTED)

| # | Location | Reachability | Documented | Oddities |
|---|---|---|---|---|
| P1 | `currency.py` (`usd_per_unit`, `ppp`, `us_medical_index`, `inflate_usd`, `to_usd`, `Converted`, `TARGET_YEAR`, `PPP_COUNTRY`) | production (inferred: `inflate_usd` via R17; `to_usd` callers are the pediatric models, TOOL_ONLY) | documented (C.5.1) | **Two target years:** this module's target year is 2024 (`TARGET_YEAR`), while `econ/totals/modeled_total.py` restates to 2019 (`PRICE_YEAR`, $f_p(2024)=0.88396$). Whether the 2024-dollar `inflate_usd` outputs of `pgx_pathways` are restated before entering a total is unconfirmed (PGx drafter). **Duplicated index:** the CPI series is duplicated (`modeled_total.CPI_MEDICAL_CARE` against `data/econ/currency_conversion.json`), with third-decimal rounding differences in 2006, 2011, 2013, 2020 and 2022. **Not used:** three reproductive modules (R4, R19, R24) convert AUD at an assumed 0.65 and EUR at 1.107 without this function or a price-year restatement. **Ordering:** the docstring says the CCEMG converter deflates first, while this module converts first; the code says so. |
| P2 | `shared_test_cost.py` (`AcquisitionContext`, `allocate`, `Allocation`, `pgx_booking`, `audit_pgx_table`, `CONFIRMATORY_REQUIRED`, `CONSOLIDATED_GENOME_PRICE`, `INTERPRETATION_AND_CONSULT`) | production (inferred: `pgx_booking` is called from `econ/totals/health_economics.py`) | documented (C.5.2) | **Stale count:** the docstring says "ten registered genes ... 2100 dollars". `audit_pgx_table()` now finds 11 pathways at a naive $2,309.44. **Unsourced:** `INTERPRETATION_AND_CONSULT` = $200 has no source. |
| P3 | `cost_utility_registry.py` (`COSTS`, `COST_GAPS`, `UTILITIES`, `UTILITY_GAPS`, `US_NORMS_SAME_TARIFF`, `norm_for_age`, `transferred`, `MORTALITY_*`, `decrement_is_below_instrument_resolution`, `price_years_conflict`, `audit`) | production (inferred: `COSTS` is read by `pool_inputs.window_cost` and `gene_anchors`) | documented (C.5.3) | **Unused helpers:** `transferred()` is defined but no entry uses it (`audit()["transferred_costs"]` is empty), and `norm_for_age` has no readable caller. **Gap:** it returns None at 70 or older because the tariff-matched bands stop at 69. **Spelling:** the British `genetic_counselling_visit` and `MORTALITY_LICENCE`. |
| P4 | `external_cea.py` (`EXTERNAL_CEAS`, `ExternalCEA.transferable_without_rebasing`, `OutcomeMetric`, `Denominator`, `for_pathway`, `audit`) | production (inferred: read by `econ/methods/hema.py`); also `econ/audit/monetization.py` (TOOL_ONLY) | documented (C.5.4) | **No entry transferable:** `transferable_without_rebasing` is True for 0 of 9 entries. **Spelling:** the enum value `PER_PATIENT_RANDOMISED` is British. |

### Not counted as models in this slice

- `econ/parameters/params.py`: the registry itself. Values are cited where used. It belongs to the engine drafter.
- `econ/parameters/gene_anchors.py`, `pediatric_registry_values.py`, `reference_versions.py`: other drafters' areas.
