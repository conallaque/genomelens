# B. The pediatric registry and the condition models

> **Disclaimer.** For Research Use Only — Not for Clinical Decision-Making. Research-grade software, not clinically validated. Nothing here is medical advice: take any result to a practicing physician or a certified genetic counselor or clinical geneticist before acting on it. Provided as is and used at your own risk; the author accepts no liability for decisions made from these results (see LICENSE Sections 18–19). See [DISCLAIMER.md](../../../DISCLAIMER.md) and [LICENSE](../../../LICENSE) Sections 18–20.

[Back to the front page](../ECONOMIC_MODELS.md) · [Sources](../SOURCES.md) · [Coverage and findings](coverage.md)

Drafted 2026-11-06 against commit 7e5bc53b (private main), read-only. Every equation below was checked against the code by an independent re-implementation (written from the equation as printed here, not by calling the model function) run on the live base values after all revision passes. Where a step could not be re-implemented, the section says so.

> **2026 dollars (D-038).** The worked examples in this part were computed before D-038, in 2019 dollars at \$100,000 per QALY. The equations still hold; the front page says how each kind of term scales to the program's 2026 dollars.

<a id="b001"></a>
## B.0 How a pediatric registry row is valued

<a id="b002"></a>
### B.0.1 What is valued, and where the numbers come from

The registry (`data/pediatric_registry/registry.json`) holds 111 conditions, ranks 1 to 111. Each condition has a `calculation` slot whose status is `modeled` (58 rows), `modelled_not_wired` (21 rows) or `awaiting_calculation` (32 rows). Two kinds of model fill a slot:

1. **Researched models** (29): one function per condition, each with its own structure, registered in `econ/research/pediatric_models.py` (`MODELS`). Twenty-one are defined in that file, seven in `econ/research/pediatric_models_wave1.py` (`_WAVE1`), and one (hereditary hemochromatosis, key `hfe`) in `econ/research/pediatric_models_hh.py` (`register`). Of the 29, 19 are `modeled` and 10 are `modelled_not_wired`.
2. **Analyst scenarios** (50): one generic three-factor formula, `econ/research/pediatric_models.py` (`scenario_slot`), applied to each scenario's stated parameters after the sourced replacements (B.2). Of the 50, 39 are `modeled` and 11 are `modelled_not_wired`.

The unit is **one child with a reported pathogenic or likely pathogenic result from a genomic newborn screen**, valued against usual care. The sequencing is sunk (no test cost is charged), outcomes and costs are discounted at $r = 0.03$ to birth, and the horizon is lifetime for the researched models (the analyst scenarios carry the horizon embedded in their inputs, 20 or 40 years).

The pipeline has three steps, and they sit in different reachability classes:

| Step | Code | Reachability (`validation/production_reachability.json`, `module_seed_class`) |
|---|---|---|
| The models compute the slot | `econ.research.pediatric_models`, `econ.research.pediatric_models_wave1`, `econ.research.pediatric_models_hh`, `econ.research.pediatric_research_2026_10_30`, and their shared helpers in `econ.research.pediatric_models_base` | TOOL_ONLY (tools only). The old-name aliases `econ.pediatric_models`, `econ.pediatric_models_wave1`, `econ.pediatric_models_hh` are classed TEST_ONLY. |
| A tool writes the slot into JSON | `tools/builders/build_pediatric_models.py` (named in the module docstring; not opened) writes `data/pediatric_registry/economist_models.json` and the registry slots | tools only |
| Production reads the frozen numbers | `econ/parameters/pediatric_registry_values.py` (`build`) turns each slot into a `CarrierValue`; `econ/totals/modeled_total.py` prices it | `econ.parameters.pediatric_registry_values` PROD_IMPORTED (production, imported, not individually traced); the alias `econ.pediatric_registry_values` TEST_ONLY |

So a registry figure reaches a report only through the JSON a tool froze. I checked the freeze at 7e5bc53b: for all 29 researched models the live `split(name)` output equals the registry's `incremental_qaly`, `payer_cost` and `net_monetary_benefit_full_cost` and the `economist_models.json` entries to the stored digits, and for all 50 scenario rows `scenario_slot` equals the stored outputs. Nothing is stale at this commit.

PROD_IMPORTED is the static import closure, not a traced ACTIVE status: the reachability file's own rule is that "an import is not reachability", and no audited capability names these rows.

<a id="b003"></a>
### B.0.2 The three perspectives (confirmed in code)

A researched model returns `(qaly, cost)`: $\Delta Q$ per child and the total incremental cost $C_{tot}$ in 2024 USD. `split(name)` separates the part a fully insured household still pays, $C_{hh}$ (the `HOUSEHOLD` table: only GLUT1's ketogenic food and HFI's diet foods and supplements; zero for every other model), from the payer's part:

$$
C_{payer} = C_{tot} - C_{hh}
$$

The registry slot (`slots`) then records, with $\lambda = 100{,}000$ (`LAMBDA`):

$$
NMB_{person} = \lambda\,\Delta Q - C_{hh}
$$

$$
NMB_{full} = \lambda\,\Delta Q - C_{tot}
$$

stored as `net_monetary_benefit` and `net_monetary_benefit_full_cost`, and `icer` $= C_{payer}/\Delta Q$ when both are positive (otherwise None, with an `icer_label` such as "dominant"). The slot's `perspective` text says the person's value assumes full insurance: the payer cost is "recorded beside the value and not charged to the person". An analyst-scenario slot has $C_{hh} = 0$ and the same two lines (B.2).

The engine restates the costs before showing them. `econ/totals/modeled_total.py` (`_carrier_value`) values a per-identified row as $q\cdot wtp - c\cdot f_p(y)$ with $c$ = the slot's `cost_to_individual` and $y$ = `cost_year` = 2024, so:

$$
nmb_{engine} = \lambda\,\Delta Q_{(4\,dp)} - C_{hh}\,f_p(2024), \qquad f_p(2024) = \frac{CPI_{med}[2019]}{CPI_{med}[2024]} = \frac{498.413}{563.841} = 0.88396
$$

$$
C_{payer,engine} = C_{payer}\,f_p(2024), \qquad NMB_{full,engine} = nmb_{engine} - C_{payer}\,f_p(2024)
$$

(the row's `payer_cost` and `nmb_full_cost` fields).

Two consequences a reader will meet:

- **The registry and the engine print different full-cost figures for the same row.** The registry subtracts 2024-dollar costs from a λ stated on a 2019 basis; the engine subtracts 2019-dollar costs. Retinoblastoma: registry `net_monetary_benefit_full_cost` 31,840; engine `nmb_full_cost` 91,520 − 59,675.56 × 0.88396 = 38,769.18. Both are code output.
- **The engine reads the QALY rounded to four decimals** (the slot's `incremental_qaly`), so its person value can differ from the registry's: retinoblastoma 0.9152 × 100,000 = 91,520 against the registry's 91,516 (from 0.915158).

`PAYER_KEYS` (`perspective`, `payer_cost`, `payer_cost_note`, `nmb_full_cost`, `citations`, `headline_refused`) travel with the row onto every surface. Only the person value `nmb` can become a term of a total (B.0.8).

<a id="b004"></a>
### B.0.3 Prices

Inside the pediatric models every cost tagged with a `price_year` is restated to 2024 dollars before the model runs (`restate`), and the stored `value` stays the number printed in the source:

$$
c_{2024} = c \cdot \frac{CPI_{med}[2024]}{CPI_{med}[y]}
$$

with the engine's BLS CPI-U medical-care table (`econ/totals/modeled_total.py`, `CPI_MEDICAL_CARE`, read from `data/econ/currency_conversion.json`, 1990 to 2024 at the BLS's 3 decimals since P2.0; `cost_factor`). A cost dated 2025 or 2026, or with no price year, is not restated (factor 1); any other uncovered year raises an error. `restate` restates every tagged cost of every model; the "legacy model" rule (built before 2026-10-07) is enforced by `_research`, which refuses a price year outside 2024 to 2026 for a model not registered in `PRICE_YEARS`. At this commit 22 of the 29 models are registered (all but retinoblastoma, CTX, GLUT1, XLH, Wilson, VHL and TSC), and the seven unregistered ones carry only 2024 to 2026 tags, so their slots say "legacy model: costs are NOT restated". The parameter tables below show each tagged cost's price year and, where it differs, its 2024 value.

<a id="b005"></a>
### B.0.4 Discounting conventions

All rates are 3%, but the timing conventions differ by model. One notation is used throughout:

- $v = 1/(1+r)$; $a(n) = \frac{1 - (1+r)^{-n}}{r}$ (end-of-year annuity, `annuity`); $a(s \to n) = a(n) - a(s)$.
- $A(n, s) = a(n)\,v^{s}$: $n$ years beginning at age $s$, end of year (`_ann`, `_hht_ann`, `_otc_annuity`); the same as $a(s \to s+n)$.

| Helper | Used by | Convention |
|---|---|---|
| `annuity(end, start)` | most models | $a(\text{start} \to \text{end})$, end of year |
| `_ann`, `_hht_ann`, `_otc_annuity` | Gorlin, HHT, OTC | $A(n, s)$, end of year |
| `_pv_years(start, n)` | TP53 | $\sum_{t=0}^{n-1} v^{start+t}$, start of year |
| `_chi_pv(rate, n)` | CHI | $\sum_{t=0}^{n-1} (1+r)^{-t}$, start of year |
| `_pde_pv(n, r)` | PDE | mid-year: $\sum_{t=0}^{\lfloor n \rfloor - 1} v^{t+0.5}$ plus a fractional last year |
| `_aadc_pv` | AADC | continuous: $e^{-rt}$ with $r = 0.03$ used as a continuous rate (an effective 3.05% a year) |
| `_nf2_surv_pv` | NF2 | survival folded into an effective rate $(1+r)/(1-h) - 1$ |
| `_gaucher_annuity` | Gaucher | $a(\text{start} \to \text{end})$, 0 when end $\le$ start |
| point events | APC, Wilson, Marfan, Alagille, HHT and others | $v^{age}$ at the event age |
| none | Dravet (all terms), GLUT1 (one midpoint factor $v^{y/2}$), XLH (one factor $v^{a}$) | undiscounted or approximately discounted |

<a id="b006"></a>
### B.0.5 The order in which the base values are set

The base dictionaries are written once as literals (`*_BASE`) and then edited by passes that run at import, in this order. A literal is therefore often not the value the model uses; the tables below give the final value.

1. `_apply_gap_closure` (2026-10-05): sourced replacements for assumption-tier parameters of the first twelve models (`_replace`, which records each change in `REPLACED`).
2. `_repair_ranges`: one-way ranges made to contain their base and PSA ranges.
3. `_stamp_price_years`: `PRICE_YEARS` tags.
4. `_revise_rpe65`, `_revise_gorlin`, `_revise_hht`, `_revise_tp53`, `_revise_otc` (2026-10-07 adversarial review).
5. `_revise_round2`: one result turnaround for the registry (`RESULT_DAY_US` = 34 days, `RESULT_DAY_RAPID` = 13 days as a scenario), HHT's epistaxis effect set to 0, PDE's modern diagnosis mix, `share_known_family` for Marfan and HHT, then two re-tiers (neonatal diabetes `qaly_loss_dka`, CTX `qaly_gain`).
6. `_revise_round3` (2026-10-09): TP53 becomes `tp53_child`; HHT, Gorlin, RPE65, AADC, PDE, CHI and OTC labels and price years corrected.
7. `pediatric_models` imports the wave-1 module and calls its `register`, which registers HFI, Stickler, PCD, NF2, Gaucher, Alagille and NF1; then `pediatric_models_hh.register` registers `hfe`.
8. `_apply_research`, once: `_relabel_printed`, `_research_batch1` to `_research_batch3`, `_research_gates`, `_research_step3`, `_research_step4`, `_research_harms`, `_research_align`, the four 2026-10-15 cost passes, `_research_2026_10_16`, `_research_2026_10_18`, and last `pediatric_research_2026_10_30.apply`, whose values override everything before it.

Example of why this matters: CTX `qaly_gain` is 6.0 in the literal, 3.4 after the gap closure, and 3.0 in the model as run.

<a id="b007"></a>
### B.0.6 Uncertainty machinery shared by every researched model

- **One-way ranges** `RANGES[model]` (low, high), chosen to find break-evens. `breakeven(name, key, lo, hi)` bisects $NMB_{full} = 0$ for 80 steps and rounds to 8 significant digits; it returns None when the sign does not change.
- **PSA ranges** `PSA_RANGES[model]`, the modeler's 95% bounds. `psa(name, n=20000, seed=20261005)` draws each ranged parameter from a triangular distribution (low, base, high), independently; unranged parameters stay at base. It reports the mean NMB, the 2.5th and 97.5th percentiles, $P(NMB > 0)$, and each parameter's share of variance as its squared Spearman correlation with the output, normalized to sum to 1. `perspective="individual"` uses $NMB_{person}$; `"full"` uses $NMB_{full}$. `_hema_from_nmbs` adds the expected net health benefit $\bar{NMB}/\lambda$, the expected losses $E[\max(NMB,0)] - \bar{NMB}$ (screening) and $E[\max(NMB,0)]$ (no screening), and EVPI as the smaller of the two, with the caveat that the ranges mostly assume a benefit exists. (Value of information proper is in another section.)
- **Value per newborn**: $NMB \times y$ with $y$ the birth yield `YIELD[model][0]`; at the yield's low and high ends `_nmb_at_yield` rescales the paired penetrance first for a model in `YIELD_PARAMS` (Gorlin only).
- **Scenarios** `SCENARIOS[model]`: labeled overrides reported beside the base, never in it.

<a id="b008"></a>
### B.0.7 Age rules

`data/pediatric_registry/age_rules.json` (`newborn_result_age` 0.1, `pediatric_ceiling` 18.0) gives each of the 58 priced rows a kind: `lead_window` (39), `newborn_only` (8), `model_start` (7), `existing_max_age` (2) and `childhood_independent` (2). `econ/parameters/pediatric_registry_values.py` (`_age_limit`) turns the rule into the row's `max_age`: a registry `max_age` wins (TP53 and Stickler, 1.0); a `lead_window` row stands to `min(closes_at, 18)`; a `model_start` or `newborn_only` row to `min(valued_through, 18)`; otherwise 18. The 18-year ceiling is exclusive (`modeled_total._within_max_age`), so a person aged exactly 18 belongs to the adult rows. Example: retinoblastoma is `newborn_only`, valued through 0.1 years.

<a id="b009"></a>
### B.0.8 Grades, labels and what reaches a total

- **Tiers.** Parameters carry `published`, `derived`, `assumption`, or a fifth tier, `proxy_published` (a printed figure measured in another population or condition). `pediatric_registry_values._inputs` hands a `proxy_published` parameter to the engine at the derived tier with the text "PROXY, a published figure for a different population or condition". Any assumption makes the row "Hypothetical, based on assumptions".
- **Model grade.** `data/pediatric_registry/research_grade.json` (written by `econ/audit/research_grade.py`, a developer tool) grades the 29 researched models: 0 `RESEARCH_GRADE`, 11 `RESEARCH_GRADE_UNVALIDATED` (APC, CPVT, GLUT1, HFE, long QT, neonatal diabetes, retinoblastoma, Stickler, TP53, TSC, VHL) and 18 `DEVELOPMENTAL`. `econ/qualification/grade_labels.py` prints the one-line label under the value: "Research-grade model, not externally validated", "Developmental model, not externally validated: it rests on ...", and for a scenario row "Analyst scenario, not externally validated: N of its M inputs are assumptions". The older audit `data/pediatric_registry/research_grade_audit.json` (dated 2026-10-05) counts 18 researched models as "research grade (practical)" and 3 as "near"; it predates the grading rule and is superseded.
- **Formula sign-off.** `data/pediatric_registry/formula_review.json` has an entry for each of the 29 models with `reviewed_by`, `reviewed_on`, `checks_passed` and `notes` all null. No model has the project's formula sign-off at this commit.
- **Held and never headlined.** A `modelled_not_wired` model whose reason says "kept as research" is built into `HELD_VALUES` (shown beside its reason by `held_rows`, never priced); a gene of a priced model listed in `gene_not_wired` is held the same way. An X-linked row (XLH, OTC) is not built at all, because `pediatric_registry_values` reads only AD and AR states. `modeled_total.NOT_HEADLINED` keeps three gene-therapy rows (RPE65 `ped069`, AADC `ped093`, MLD `ped074`) out of any headline.
- **What enters a total.** At this commit `modeled_total.CARRIER_VALUES` carries 60 priced pediatric rows and `HELD_VALUES` 10. A priced row that fires joins the decision list (`one_per_decision`) and, as a research-tier row, the research-value sum, which `econ.qualification.additivity` may refuse. A row with a `conditional_context` goes to the conditional ledger with `in_total` False: CTX (`ped048`), HHT SMAD4 (`ped018_smad4`) and SMA (`ped028`, gated on SMN1 copy number). The full-cost figure and the payer cost are display fields only.
- **Report surfaces.** `econ/qualification/grade_labels.py` states that every surface reads the same row record with its one-line grade label: "the category pages, the opportunity page, the economic analysis, the findings-first sheets, the payload and the model-grade table". A priced row appears there with its `PAYER_KEYS` (payer cost and full-cost NMB) beside the person value; a conditional row appears in the conditional ledger with `in_total` False; a held row appears only through `held_rows`, beside its reason; a `NOT_HEADLINED` row is never the figure a page leads with. The `report/` renderers are outside the readable scope of this section, so the surfaces are named here as `econ/` names them. Each model's outputs block refers to this paragraph.
- **The Kunst 2022 fallback.** `pediatric_registry_values.build` also builds a TP53 row from Kunst 2022's cohort totals (life-years counted as QALYs, price year assumed 2021), but only when rank 11 has no `modeled` or `validated` slot. TP53 (`ped011`) is modeled at this commit, so the fallback is inert.


<a id="b010"></a>
## B.1 The researched pediatric models

Each subsection gives the decision, the code location, the governing equations with every symbol mapped to its code key, the parameters as the model runs them, a worked example, and the outputs. "Reachability: tools only; frozen slot in production" means the function is in a TOOL_ONLY module and its frozen output reaches production through `econ.parameters.pediatric_registry_values` (PROD_IMPORTED), as described in B.0.1. In every parameter table a cost's 2024 value is shown in parentheses when restatement changes it; "(not read by the function)" and "(read; no effect at the base case)" were found mechanically, by logging which parameters the function reads and by perturbing each one.

<a id="b011"></a>
### Retinoblastoma (RB1)

**Decision:** surveillance eye examinations from birth after a genomic result, against symptom-led diagnosis (familial infants are screened already), for non-familial RB1 carriers.

**Where:** `econ/research/pediatric_models.py` (`retinoblastoma`, `RB_BASE`, `RANGES["retinoblastoma"]`, `PSA_RANGES["retinoblastoma"]`). Reachability: tools only; frozen slot in production.

**Equations.** Symbols: $p$ `penetrance`; $e_u$, $e_s$ `enucleation_unscreened`, `enucleation_screened`; $L_e$ `qaly_loss_per_enucleation`; $d$ `rb_death_risk`; $s$ `death_preventable_share`; $L_d$ `qaly_loss_per_death`; $C_s$ `surveillance_cost` (already a present value at birth); $C_c$ `counselling_cost`.

$$
\Delta Q = p\,\big[(e_u - e_s)\,L_e + d\,s\,L_d\big], \qquad \Delta C = C_s + C_c
$$

No term is discounted inside the function: the losses are stated as discounted QALYs and the surveillance cost as a present value.

| Symbol (code key) | Value | Tier | Price year (value in 2024 USD) | One-way range | PSA range | Source as the code cites it |
|---|---|---|---|---|---|---|
| `penetrance` | 0.75 | published | none | 0.02 to 0.9 | 0.25 to 0.9 | [PMID 33767345](../SOURCES.md#pmid-33767345), [PMID 42760334](../SOURCES.md#pmid-42760334) |
| `enucleation_unscreened` | 0.59 | derived | none | 0.2 to 0.9 | 0.35 to 0.65 | [PMID 42586985](../SOURCES.md#pmid-42586985) |
| `enucleation_screened` | 0.087 | published | none | none | none | [PMID 21921957](../SOURCES.md#pmid-21921957) |
| `qaly_loss_per_enucleation` | 1.07 | proxy_published | none | 0.012 to 2.03 | 0.012 to 1.45 | [PMID 20697731](../SOURCES.md#pmid-20697731), [PMID 41661677](../SOURCES.md#pmid-41661677), [PMID 32577540](../SOURCES.md#pmid-32577540), [PMID 29528176](../SOURCES.md#pmid-29528176) |
| `rb_death_risk` | 0.044 | derived | none | none | none | [PMID 42586985](../SOURCES.md#pmid-42586985) |
| `death_preventable_share` | 0.62 | published | none | 0 to 0.929 | 0.375 to 0.929 | [PMID 33767345](../SOURCES.md#pmid-33767345), [PMID 42586985](../SOURCES.md#pmid-42586985) |
| `qaly_loss_per_death` | 25 | assumption | none | none | none | none named |
| `surveillance_cost` | 59,313 | derived | 2024 | 5,000 to 300,000 | 27,886 to 62,695 | [PMID 28674118](../SOURCES.md#pmid-28674118), `web:cms-physician-by-service-2024`, `web:cms-outpatient-by-service-2024` |
| `counselling_cost` | 362.56 | derived | 2026 | none | 177.36 to 500 | `web:repo-cms-rates-md`, `web:cms-clfs-2026` |

**Worked example.** $\Delta Q = 0.75 \times [(0.59 - 0.087) \times 1.07 + 0.044 \times 0.62 \times 25] = 0.75 \times (0.53821 + 0.68200) = 0.915158$. $\Delta C = 59{,}313 + 362.56 = 59{,}675.56$. Code: 0.915158 and 59,675.56. Match.

**Outputs.**
- Registry row `ped044` (rank 44); slot status `modeled`.
- Code output per child with a reported result (2024 USD): incremental QALY 0.915158; total cost 59,675.56; household cost 0.00; payer cost 59,675.56.
- Registry figures (2024 USD, λ = 100,000): person NMB `net_monetary_benefit` = 91,516; full-cost NMB `net_monetary_benefit_full_cost` = 31,840.
- Engine row `carrier_ped_ped044` (2019 USD, payer cost × f_p(2024) = 0.88396): person `nmb` = 91,520.00; `nmb_full_cost` = 38,769.18; `max_age` 0.1; priced: when the row fires, its `nmb` joins the decisions and the research-value sum, subject to `one_per_decision` and the additivity guard; decision key `ped_ped044`.
- Grade (`data/pediatric_registry/research_grade.json`): `RESEARCH_GRADE_UNVALIDATED`; top drivers `surveillance_cost`, `penetrance`, `death_preventable_share`, `qaly_loss_per_enucleation`; unsourced drivers none; sign-crossing inputs `surveillance_cost`, `penetrance`, `death_preventable_share`, `qaly_loss_per_enucleation`.
- Largest one-way swings (`one_way`, full-cost NMB; break-evens in the stored, unrestated units): `surveillance_cost` 5,000 to 300,000: full-cost NMB 86,153 to -208,847, break-even 91,153.19; `penetrance` 0.02 to 0.9: full-cost NMB -57,235 to 50,143, break-even 0.48906; `death_preventable_share` 0 to 0.929: full-cost NMB -19,310 to 57,333, break-even 0.234058.
- PSA, 20,000 triangular draws (`psa_full_cost`): mean full-cost NMB 18,250, 95% interval -20,007 to 60,143, P(NMB > 0) 0.798; person perspective (`psa`): mean 68,606, P(> 0) 1.0.
- Value per newborn screened (NMB × yield 3.093e-05): person 2.8302, full cost 0.9847; full cost at the yield's low and high ends 0.6181 and 2.8796.
- Surfaces: see B.0.8 (the engine row's surfaces and ledger).
- The death term is 0.682 of the 1.220 QALYs before penetrance (56%); enucleation avoided is the rest. The full-cost sign turns inside the one-way range of the surveillance cost (break-even \$91,153) and of penetrance (0.489).

<a id="b012"></a>
### Congenital long QT syndrome (KCNQ1, KCNH2, SCN5A)

**Decision:** beta-blocker and trigger avoidance started after a genomic result, against family-history, symptom and ECG-led diagnosis with cascade testing.

**Where:** `econ/research/pediatric_models.py` (`long_qt`, `LQT_BASE`, `RANGES["long_qt"]`, `PSA_RANGES["long_qt"]`). Reachability: tools only; frozen slot in production. Registered in `PRICE_YEARS` by the 2026-10-30 pass (`_RESTATED`).

**Equations.** Symbols: $m$ `penetrance_multiplier`; $r_{18}$ `untreated_event_risk_18`; $m_L$ `lifetime_multiplier`; $f_u$ `not_treated_before_event`; $\rho$ `beta_blocker_rrr`; $h$ `adherence`; $L$ `qaly_loss_per_event`; $c_y$ `surveillance_cost_year` (2024 value); $n$ `surveillance_years`; $f_a$ `diagnosed_anyway`; $C_c$ `counselling_cost`.

$$
E = m\,r_{18}\,m_L\,f_u\,\rho\,h, \qquad \Delta Q = E\,L, \qquad \Delta C = c_y\,a(n)\,(1 - f_a) + C_c
$$

| Symbol (code key) | Value | Tier | Price year (value in 2024 USD) | One-way range | PSA range | Source as the code cites it |
|---|---|---|---|---|---|---|
| `penetrance_multiplier` | 0.267 | derived | none | 0.05 to 1 | 0.2 to 0.5 | [PMID 21185501](../SOURCES.md#pmid-21185501) |
| `untreated_event_risk_18` | 0.183 | derived | none | none | none | [PMID 40599130](../SOURCES.md#pmid-40599130) |
| `lifetime_multiplier` | 1 | derived | none | 0.9 to 3 | 0.9 to 2 | [PMID 21185501](../SOURCES.md#pmid-21185501) |
| `not_treated_before_event` | 0.313 | published | none | 0.15 to 0.5 | 0.15 to 0.5 | [PMID 40599130](../SOURCES.md#pmid-40599130) |
| `beta_blocker_rrr` | 0.53 | published | none | none | none | [PMID 18427136](../SOURCES.md#pmid-18427136) |
| `adherence` | 0.57 | published | none | 0.3 to 1 | 0.4 to 0.84 | [PMID 41140029](../SOURCES.md#pmid-41140029), [PMID 27516460](../SOURCES.md#pmid-27516460) |
| `qaly_loss_per_event` | 11 | derived | none | 4.4 to 60 | 4.4 to 27 | [PMID 16968849](../SOURCES.md#pmid-16968849) |
| `surveillance_cost_year` | 1,819.5 | published | 2020 (1,977.18) | 0 to 3,761 | 0 to 3,761 | [PMID 39400486](../SOURCES.md#pmid-39400486) |
| `surveillance_years` | 70 | assumption | none | none | none | none named |
| `diagnosed_anyway` | 0.42 | proxy_published | none | 0 to 0.5 | 0.2 to 0.42 | [PMID 40599130](../SOURCES.md#pmid-40599130) |
| `counselling_cost` | 362.56 | derived | 2026 | none | 177.36 to 500 | `web:cms-clfs-2026`, `web:cms-pfs-2026-rvu` |

**Worked example.** $E = 0.267 \times 0.183 \times 1.0 \times 0.313 \times 0.53 \times 0.57 = 0.0046202$; $\Delta Q = 0.0046202 \times 11 = 0.050822$. $a(70) = 29.1234$; $\Delta C = 1{,}977.18 \times 29.1234 \times 0.58 + 362.56 = 33{,}760.18$ (1,819.50 in 2020 dollars restated by 563.841/518.876). Code: 0.050822 and 33,760.18. Match.

**Outputs.**
- Registry row `ped005` (rank 5); slot status `modeled`.
- Code output per child with a reported result (2024 USD): incremental QALY 0.050822; total cost 33,760.18; household cost 0.00; payer cost 33,760.18.
- Registry figures (2024 USD, λ = 100,000): person NMB `net_monetary_benefit` = 5,082; full-cost NMB `net_monetary_benefit_full_cost` = -28,678.
- Engine row `carrier_ped_ped005` (2019 USD, payer cost × f_p(2024) = 0.88396): person `nmb` = 5,080.00; `nmb_full_cost` = -24,762.66; `max_age` 0.1; priced: when the row fires, its `nmb` joins the decisions and the research-value sum, subject to `one_per_decision` and the additivity guard; decision key `ped_ped005`.
- Grade (`data/pediatric_registry/research_grade.json`): `RESEARCH_GRADE_UNVALIDATED`; top drivers `surveillance_cost_year`, `diagnosed_anyway`, `qaly_loss_per_event`; unsourced drivers none; sign-crossing inputs `surveillance_cost_year`.
- Largest one-way swings (`one_way`, full-cost NMB; break-evens in the stored, unrestated units): `surveillance_cost_year` 0 to 3,761: full-cost NMB 4,720 to -64,315, break-even 257.125; `diagnosed_anyway` 0 to 0.5: full-cost NMB -52,862 to -24,071; `qaly_loss_per_event` 4.4 to 60: full-cost NMB -31,727 to -6,039.
- PSA, 20,000 triangular draws (`psa_full_cost`): mean full-cost NMB -27,659, 95% interval -61,911 to 4,746, P(NMB > 0) 0.053; person perspective (`psa`): mean 11,207, P(> 0) 1.0.
- Value per newborn screened (NMB × yield 0.0003946): person 2.0056, full cost -11.3173; full cost at the yield's low and high ends -6.5926 and -50.1364.
- Surfaces: see B.0.8 (the engine row's surfaces and ledger).
- Lifelong surveillance (70 years at \$1,977) is the whole cost; the full-cost NMB is negative unless the annual surveillance cost falls below \$257 in the stored 2020 dollars (one-way break-even; `breakeven` varies the stored value and restates it inside the evaluation).

<a id="b013"></a>
### Neonatal diabetes (KCNJ11, ABCC8, activating)

**Decision:** glucose monitoring and an immediate sulfonylurea switch after a genomic result, against hyperglycemia-led diagnosis with genetic referral about 10 weeks later.

**Where:** `econ/research/pediatric_models.py` (`neonatal_diabetes`, `NDM_BASE`, `RANGES["neonatal_diabetes"]`, `PSA_RANGES["neonatal_diabetes"]`). Reachability: tools only; frozen slot in production. Engine gate: `SLOT_META["neonatal_diabetes"]` requires a neonatal-diabetes trait token, excludes hyperinsulinism tokens and sets `activating_only`.

**Equations.** Symbols: $p$ `penetrance`; $w$ `weeks_saved`; $s$ `switch_success`; $\Delta u$ `utility_gain_su`; $k$ `dka_share_usual`; $a_v$ `dka_avoided_share`; $L$ `qaly_loss_dka`; $c_D$ `dka_cost` (2024 value); $C_m$ `monitoring_cost`; $C_c$ `counselling_cost`.

$$
\Delta Q = p\,\Big[s\,\frac{w}{52}\,\Delta u + k\,a_v\,L\Big], \qquad \Delta C = C_m + C_c - p\,k\,a_v\,c_D
$$

| Symbol (code key) | Value | Tier | Price year (value in 2024 USD) | One-way range | PSA range | Source as the code cites it |
|---|---|---|---|---|---|---|
| `penetrance` | 0.654 | published | none | 0.4 to 0.9 | 0.4 to 0.9 | [PMID 17446535](../SOURCES.md#pmid-17446535) |
| `weeks_saved` | 10 | published | none | none | none | [PMID 26231457](../SOURCES.md#pmid-26231457) |
| `switch_success` | 0.9 | published | none | none | none | [PMID 16885550](../SOURCES.md#pmid-16885550) |
| `utility_gain_su` | 0.1 | published | none | none | none | [PMID 21273495](../SOURCES.md#pmid-21273495) |
| `dka_share_usual` | 0.788 | published | none | 0.3 to 1 | 0.662 to 0.875 | [PMID 28779000](../SOURCES.md#pmid-28779000) |
| `dka_avoided_share` | 0.8 | proxy_published | none | 0 to 1 | 0.5 to 1 | [PMID 40439773](../SOURCES.md#pmid-40439773) |
| `qaly_loss_dka` | 0.05 | proxy_published | none | 0 to 0.2 | 0 to 0.1 | [PMID 41362419](../SOURCES.md#pmid-41362419), [PMID 32327420](../SOURCES.md#pmid-32327420) |
| `dka_cost` | 6,522 | proxy_published | 2016 (7,930.92) | 0 to 40,000 | 6,522 to 20,000 | [PMID 31575641](../SOURCES.md#pmid-31575641) |
| `monitoring_cost` | 853.08 | derived | 2024 | 439.64 to 2,612.89 | 439.64 to 2,612.89 | `web:cms-physician-by-service-2024` |
| `counselling_cost` | 177 | derived | 2026 | none | 177 to 500 | `web:cms-pfs-2026-mirror` |

**Worked example.** $\Delta Q = 0.654 \times [0.9 \times 10/52 \times 0.10 + 0.788 \times 0.8 \times 0.05] = 0.654 \times (0.017308 + 0.031520) = 0.031933$. $\Delta C = 853.08 + 177.00 - 0.654 \times 0.788 \times 0.8 \times 7{,}930.92 = 1{,}030.08 - 3{,}269.77 = -2{,}239.69$. Code: 0.031933 and −2,239.69. Match.

**Outputs.**
- Registry row `ped099` (rank 99); slot status `modeled`.
- Code output per child with a reported result (2024 USD): incremental QALY 0.031933; total cost -2,239.69; household cost 0.00; payer cost -2,239.69.
- Registry figures (2024 USD, λ = 100,000): person NMB `net_monetary_benefit` = 3,193; full-cost NMB `net_monetary_benefit_full_cost` = 5,433.
- Engine row `carrier_ped_ped099` (2019 USD, payer cost × f_p(2024) = 0.88396): person `nmb` = 3,190.00; `nmb_full_cost` = 5,169.80; `max_age` 0.1; priced: when the row fires, its `nmb` joins the decisions and the research-value sum, subject to `one_per_decision` and the additivity guard; decision key `ped_ped099`.
- Grade (`data/pediatric_registry/research_grade.json`): `RESEARCH_GRADE_UNVALIDATED`; top drivers `dka_cost`, `qaly_loss_dka`, `dka_avoided_share`; unsourced drivers none; sign-crossing inputs none.
- Largest one-way swings (`one_way`, full-cost NMB; break-evens in the stored, unrestated units): `dka_cost` 0 to 40,000: full-cost NMB 2,163 to 22,217; `qaly_loss_dka` 0 to 0.2: full-cost NMB 3,372 to 11,617; `dka_avoided_share` 0 to 1: full-cost NMB 102 to 6,766.
- PSA, 20,000 triangular draws (`psa_full_cost`): mean full-cost NMB 6,690, 95% interval 2,765 to 12,211, P(NMB > 0) 1.0; person perspective (`psa`): mean 3,072, P(> 0) 1.0.
- Value per newborn screened (NMB × yield 4.54e-06): person 0.0145, full cost 0.0247; full cost at the yield's low and high ends 0.0179 and 0.0331.
- Surfaces: see B.0.8 (the engine row's surfaces and ledger).
- Dominant at the base case: the avoided ketoacidosis admissions exceed the monitoring and confirmation cost.

<a id="b014"></a>
### Cerebrotendinous xanthomatosis (CYP27A1)

**Decision:** chenodiol started in childhood after a genomic result, against diagnosis at a mean of 32 years and the same treatment then.

**Where:** `econ/research/pediatric_models.py` (`ctx`, `_ctx_dose_share`, `CTX_CHILD_WEIGHT_KG`, `CTX_BASE`, `RANGES["ctx"]`, `PSA_RANGES["ctx"]`). Reachability: tools only; frozen slot in production. The slot carries a `conditional_context` (the only product is labeled for adults and a payer policy requires symptoms), so the engine row goes to the conditional ledger, never a total.

**Equations.** Symbols: $Q_g$ `qaly_gain` (a fixed discounted QALY gain); $P$ `annual_price`; $s_0$ `start_age`; $T$ `usual_start_age`; $k$ `child_mg_per_kg`; $W_a$ the median weight at age $a$ (`CTX_CHILD_WEIGHT_KG`, ages 0 to 17); $C_c$ `counselling_cost`. The dose share at whole age $a$ (decision D-017) is

$$
\sigma(a) = \begin{cases} \dfrac{\min\big(750,\ 250\,\lfloor k W_a / 250 \rfloor\big)}{750} & k W_a \ge 250,\ a < 18 \\[4pt] \dfrac{k W_a}{750} & k W_a < 250 \\[4pt] 1 & a \ge 18 \end{cases}
$$

$$
\Delta Q = Q_g, \qquad \Delta C = P \sum_{a = s_0}^{T-1} \sigma(a)\,\big[a(a+1) - a(a)\big] + C_c
$$

The sum is written for a whole-year start age; the code walks year by year from $s_0$, so a fractional start gives a partial first year. Only the drug years between the early start and the usual start are incremental, because usual care gives the same drug from $T$; `horizon` (75) is therefore never read.

| Symbol (code key) | Value | Tier | Price year (value in 2024 USD) | One-way range | PSA range | Source as the code cites it |
|---|---|---|---|---|---|---|
| `annual_price` | 697,663 | derived | 2026 | 20,000 to 856,000 | 100,000 to 856,000 | `web:singlecare-ctexli` |
| `start_age` | 5 | assumption | none | 0 to 20 | 0 to 20 | [PMID 34362411](../SOURCES.md#pmid-34362411) |
| `usual_start_age` | 32 | published | none | none | none | [PMID 30017468](../SOURCES.md#pmid-30017468) |
| `horizon` (not read by the function) | 75 | assumption | none | none | none | none named |
| `qaly_gain` | 3 | assumption | none | 1.2 to 6 | 1.2 to 6 | [PMID 21645175](../SOURCES.md#pmid-21645175), [PMID 37324245](../SOURCES.md#pmid-37324245) |
| `counselling_cost` | 201.45 | derived | 2026 | none | 151.09 to 500 | `web:cms-clfs-2026`, `web:cms-pfs-2026-rvu` |
| `child_mg_per_kg` | 15 | proxy_published | none | 5 to 15 | 5 to 15 | `web:ema-chenodiol-2017` |

**Worked example.** At 15 mg/kg the median child takes one 250 mg tablet a day at ages 5 to 9 ($\sigma = 1/3$), two at 10 to 13 ($2/3$) and the adult 750 mg from 14. The dose-weighted present value of the years 5 to 31 is 12.25344, so $\Delta C = 697{,}663 \times 12.25344 + 201.45 = 8{,}548{,}971.63$. $\Delta Q = 3.0$. Code: 3.0 and 8,548,971.63. Match.

**Outputs.**
- Registry row `ped048` (rank 48); slot status `modeled`.
- Code output per child with a reported result (2024 USD): incremental QALY 3.000000; total cost 8,548,971.63; household cost 0.00; payer cost 8,548,971.63.
- Registry figures (2024 USD, λ = 100,000): person NMB `net_monetary_benefit` = 300,000; full-cost NMB `net_monetary_benefit_full_cost` = -8,248,972.
- Engine row `carrier_ped_ped048` (2019 USD, payer cost × f_p(2024) = 0.88396): person `nmb` = 300,000.00; `nmb_full_cost` = -7,256,950.62; `max_age` 5.0; conditional ledger (not in any total); decision key `ped_ped048`.
- Grade (`data/pediatric_registry/research_grade.json`): `DEVELOPMENTAL`; top drivers `annual_price`, `start_age`, `child_mg_per_kg`; unsourced drivers `start_age`; sign-crossing inputs `annual_price`.
- Largest one-way swings (`one_way`, full-cost NMB; break-evens in the stored, unrestated units): `annual_price` 20,000 to 856,000: full-cost NMB 54,730 to -10,189,144, break-even 24,466.49; `start_age` 0 to 20: full-cost NMB -9,045,219 to -3,545,225; `child_mg_per_kg` 5 to 15: full-cost NMB -5,872,248 to -8,248,972.
- PSA, 20,000 triangular draws (`psa_full_cost`): mean full-cost NMB -5,192,231, 95% interval -8,558,686 to -1,627,721, P(NMB > 0) 0.0; person perspective (`psa`): mean 339,188, P(> 0) 1.0.
- Value per newborn screened (NMB × yield 3.25e-06): person 0.975, full cost -26.8092; full cost at the yield's low and high ends -13.3633 and -251.594.
- Surfaces: see B.0.8 (the engine row's surfaces and ledger).
- The full-cost result is about −\$8.2 million per child at the listed price; the one-way break-even price is \$24,466 a year.

<a id="b015"></a>
### Familial adenomatous polyposis (APC)

**Decision:** adolescent colonoscopy and prophylactic colectomy timed by phenotype after a genomic result, against family-history, symptom-led and cascade diagnosis.

**Where:** `econ/research/pediatric_models.py` (`apc`, `APC_BASE`, `RANGES["apc"]`, `PSA_RANGES["apc"]`); its two costs at US prices come from `econ/research/pediatric_research_2026_10_30.py` (`_APC_COSTS`, decision D-020). Reachability: tools only; frozen slot in production.

**Equations.** Symbols: $s_c$ `share_classic_polyposis`; $s_u$ `share_not_otherwise_known`; $k = s_c s_u$; $p_D$ `crc_death_unscreened`; $s_p$ `share_prevented`; $u$ `utility`; $a_D$ `age_at_crc_death`; $LE$ `life_expectancy`; $n_c$, $c_c$, $a_c$ `n_colonoscopies`, `colonoscopy_cost`, `colonoscopy_age`; $p_X$ `crc_at_diagnosis_unscreened`; $c_X$ `crc_treatment_cost`; $a_X$ `age_at_crc_diagnosis`; $c_K$ `colectomy_cost`; $a_K$ `colectomy_age`; $a_U$ `usual_dx_age`; $C_c$ `counselling_cost`.

$$
\Delta Q = k\,p_D\,s_p\,u\,a(a_D \to LE)
$$

$$
\Delta C = n_c\,c_c\,v^{a_c} + k\,c_K\big[v^{a_K} - (1 - p_X)\,v^{a_U}\big] + C_c - k\,p_X\,c_X\,v^{a_X}
$$

The colectomy term charges the screened arm's prophylactic colectomy at $a_K$ and credits usual care's colectomy at diagnosis for the probands without cancer (decision D-022); for those with cancer the resection is inside the first-year cancer cost.

| Symbol (code key) | Value | Tier | Price year (value in 2024 USD) | One-way range | PSA range | Source as the code cites it |
|---|---|---|---|---|---|---|
| `share_classic_polyposis` | 0.08 | published | none | 0 to 0.5 | 0.05 to 0.3 | [PMID 37542411](../SOURCES.md#pmid-37542411) |
| `share_not_otherwise_known` | 0.3 | derived | none | 0 to 1 | 0.1 to 0.6 | [PMID 39932215](../SOURCES.md#pmid-39932215) |
| `crc_at_diagnosis_unscreened` | 0.69 | published | none | none | none | [PMID 8545620](../SOURCES.md#pmid-8545620) |
| `crc_death_unscreened` | 0.5 | derived | none | 0.1 to 0.6 | 0.3 to 0.53 | [PMID 8545620](../SOURCES.md#pmid-8545620) |
| `share_prevented` | 0.9 | derived | none | none | 0.85 to 0.95 | [PMID 8545620](../SOURCES.md#pmid-8545620), [PMID 12692062](../SOURCES.md#pmid-12692062) |
| `age_at_crc_death` | 49.6 | published | none | none | none | [PMID 39932215](../SOURCES.md#pmid-39932215) |
| `life_expectancy` | 81.8 | published | none | none | 78.4 to 82 | [PMID 41661677](../SOURCES.md#pmid-41661677) |
| `utility` | 0.82 | proxy_published | none | none | 0.81 to 0.85 | [PMID 33025373](../SOURCES.md#pmid-33025373) |
| `n_colonoscopies` | 5 | derived | none | 0 to 8 | 3 to 7 | [PMID 38722804](../SOURCES.md#pmid-38722804) |
| `colonoscopy_cost` | 1,470.83 | derived | 2026 | 904.83 to 2,125 | 904.83 to 1,516.59 | [PMID 34918589](../SOURCES.md#pmid-34918589), `web:cms-pfs-2026-rvu`, `web:cms-opps-2026-addendum-b` |
| `colonoscopy_age` | 14 | derived | none | none | 12 to 16 | [PMID 38722804](../SOURCES.md#pmid-38722804) |
| `crc_treatment_cost` | 77,280 | derived | 2019 (87,424.75) | 64,400 to 113,152 | 64,400 to 113,152 | [PMID 32522832](../SOURCES.md#pmid-32522832), [PMID 29632060](../SOURCES.md#pmid-29632060), [PMID 41291663](../SOURCES.md#pmid-41291663), [PMID 9935197](../SOURCES.md#pmid-9935197), [PMID 37649281](../SOURCES.md#pmid-37649281) |
| `counselling_cost` | 457.36 | derived | 2026 | none | 177.36 to 500 | `web:cms-clfs-2026`, `web:cms-pfs-2026-rvu` |
| `age_at_crc_diagnosis` | 43 | published | none | 35 to 49.6 | 38 to 48 | [PMID 9935197](../SOURCES.md#pmid-9935197), [PMID 39932215](../SOURCES.md#pmid-39932215) |
| `colectomy_cost` | 24,827.94 | derived | 2024 | 18,923.98 to 34,696.85 | 18,923.98 to 34,696.85 | [PMID 32441460](../SOURCES.md#pmid-32441460), [PMID 33093367](../SOURCES.md#pmid-33093367), `web:cms-inpatient-by-drg-2024`, `web:cms-physician-by-service-2024` |
| `colectomy_age` | 24 | proxy_published | none | 19 to 27 | 19 to 27 | [PMID 31401889](../SOURCES.md#pmid-31401889), [PMID 32441460](../SOURCES.md#pmid-32441460), [PMID 39787348](../SOURCES.md#pmid-39787348) |
| `usual_dx_age` | 35.8 | proxy_published | none | 30 to 39 | 30 to 39 | [PMID 25645574](../SOURCES.md#pmid-25645574), [PMID 11199368](../SOURCES.md#pmid-11199368), [PMID 10636071](../SOURCES.md#pmid-10636071) |

**Worked example.** $k = 0.024$; $u\,a(49.6 \to 81.8) = 0.82 \times 4.7238 = 3.87347$; $\Delta Q = 0.024 \times 0.50 \times 0.90 \times 3.87347 = 0.041834$. Colonoscopies $5 \times 1{,}470.83 \times v^{14} = 4{,}861.96$; colectomy $229.02$; avoided cancer treatment $0.024 \times 0.69 \times 87{,}424.75 \times v^{43} = 406.16$; $\Delta C = 4{,}861.96 + 229.02 + 457.36 - 406.16 = 5{,}142.18$. Code: 0.041834 and 5,142.18. Match.

**Outputs.**
- Registry row `ped027` (rank 27); slot status `modeled`.
- Code output per child with a reported result (2024 USD): incremental QALY 0.041834; total cost 5,142.18; household cost 0.00; payer cost 5,142.18.
- Registry figures (2024 USD, λ = 100,000): person NMB `net_monetary_benefit` = 4,183; full-cost NMB `net_monetary_benefit_full_cost` = -959.
- Engine row `carrier_ped_ped027` (2019 USD, payer cost × f_p(2024) = 0.88396): person `nmb` = 4,180.00; `nmb_full_cost` = -365.48; `max_age` 14.0; priced: when the row fires, its `nmb` joins the decisions and the research-value sum, subject to `one_per_decision` and the additivity guard; decision key `ped_ped027`.
- Grade (`data/pediatric_registry/research_grade.json`): `RESEARCH_GRADE_UNVALIDATED`; top drivers `share_classic_polyposis`, `share_not_otherwise_known`, `n_colonoscopies`, `colonoscopy_cost`; unsourced drivers none; sign-crossing inputs `share_classic_polyposis`, `share_not_otherwise_known`, `n_colonoscopies`, `colonoscopy_cost`.
- Largest one-way swings (`one_way`, full-cost NMB; break-evens in the stored, unrestated units): `share_classic_polyposis` 0 to 0.5: full-cost NMB -5,319 to 21,934, break-even 0.0975912; `share_not_otherwise_known` 0 to 1: full-cost NMB -5,319 to 9,216, break-even 0.365967; `n_colonoscopies` 0 to 8: full-cost NMB 3,903 to -3,876, break-even 4.01395.
- PSA, 20,000 triangular draws (`psa_full_cost`): mean full-cost NMB 3,015, 95% interval -2,737 to 12,905, P(NMB > 0) 0.754; person perspective (`psa`): mean 7,285, P(> 0) 1.0.
- Value per newborn screened (NMB × yield 0.0003675): person 1.5374, full cost -0.3524; full cost at the yield's low and high ends -0.2416 and -0.3524.
- Surfaces: see B.0.8 (the engine row's surfaces and ledger).

<a id="b016"></a>
### Catecholaminergic polymorphic ventricular tachycardia (RYR2)

**Decision:** beta-blocker or flecainide started after a genomic result, against symptom-led and cascade diagnosis (RYR2 only).

**Where:** `econ/research/pediatric_models.py` (`cpvt`, `CPVT_BASE`, `RANGES["cpvt"]`, `PSA_RANGES["cpvt"]`). Reachability: tools only; frozen slot in production.

**Equations.** Symbols: $m$ `penetrance_multiplier`; $e$ `event_by_18_relatives`; $m_L$ `lifetime_multiplier`; $f$ `fatal_given_event`; $g$ `found_only_after_event`; $\rho$ `therapy_rrr`; $h$ `adherence`; $L$ `qaly_loss_per_death`; $c_y$, $n$, $f_a$, $C_c$ as for long QT.

$$
F = m\,e\,m_L\,f\,g\,\rho\,h, \qquad \Delta Q = F\,L, \qquad \Delta C = c_y\,a(n)\,(1 - f_a) + C_c
$$

| Symbol (code key) | Value | Tier | Price year (value in 2024 USD) | One-way range | PSA range | Source as the code cites it |
|---|---|---|---|---|---|---|
| `event_by_18_relatives` | 0.14 | published | none | none | none | [PMID 34333088](../SOURCES.md#pmid-34333088) |
| `penetrance_multiplier` | 0.3 | derived | none | 0.05 to 1 | 0.12 to 0.76 | [PMID 40562455](../SOURCES.md#pmid-40562455) |
| `lifetime_multiplier` | 1.5 | assumption | none | none | none | [PMID 20301466](../SOURCES.md#pmid-20301466) |
| `fatal_given_event` | 0.09 | derived | none | 0.05 to 0.4 | 0.05 to 0.15 | [PMID 34333088](../SOURCES.md#pmid-34333088) |
| `found_only_after_event` | 0.81 | derived | none | 0.3 to 1 | 0.5 to 0.9 | [PMID 25713214](../SOURCES.md#pmid-25713214) |
| `therapy_rrr` | 0.82 | derived | none | 0.14 to 0.96 | 0.14 to 0.96 | [PMID 19398665](../SOURCES.md#pmid-19398665) |
| `adherence` | 0.49 | proxy_published | none | none | 0.4 to 0.84 | [PMID 27516460](../SOURCES.md#pmid-27516460) |
| `qaly_loss_per_death` | 22 | assumption | none | 10 to 40 | 10 to 30 | [PMID 25713214](../SOURCES.md#pmid-25713214) |
| `surveillance_cost_year` | 1,819.5 | published | 2020 (1,977.18) | 0 to 3,761 | 0 to 3,761 | [PMID 39400486](../SOURCES.md#pmid-39400486) |
| `surveillance_years` | 70 | assumption | none | none | none | none named |
| `diagnosed_anyway` | 0.19 | proxy_published | none | 0 to 0.6 | 0.125 to 0.3 | [PMID 25713214](../SOURCES.md#pmid-25713214) |
| `counselling_cost` | 362.56 | derived | 2026 | none | 177.36 to 500 | `web:cms-clfs-2026`, `web:cms-pfs-2026-rvu` |

**Worked example.** $F = 0.3 \times 0.14 \times 1.5 \times 0.09 \times 0.81 \times 0.82 \times 0.49 = 0.0018453$; $\Delta Q = 0.0018453 \times 22 = 0.040598$. $\Delta C = 1{,}977.18 \times 29.1234 \times 0.81 + 362.56 = 47{,}004.06$. Code: 0.040598 and 47,004.06. Match.

**Outputs.**
- Registry row `ped035` (rank 35); slot status `modeled`.
- Code output per child with a reported result (2024 USD): incremental QALY 0.040598; total cost 47,004.06; household cost 0.00; payer cost 47,004.06.
- Registry figures (2024 USD, λ = 100,000): person NMB `net_monetary_benefit` = 4,060; full-cost NMB `net_monetary_benefit_full_cost` = -42,944.
- Engine row `carrier_ped_ped035` (2019 USD, payer cost × f_p(2024) = 0.88396): person `nmb` = 4,060.00; `nmb_full_cost` = -37,489.72; `max_age` 0.1; priced: when the row fires, its `nmb` joins the decisions and the research-value sum, subject to `one_per_decision` and the additivity guard; decision key `ped_ped035`.
- Grade (`data/pediatric_registry/research_grade.json`): `RESEARCH_GRADE_UNVALIDATED`; top drivers `surveillance_cost_year`, `diagnosed_anyway`, `fatal_given_event`; unsourced drivers none; sign-crossing inputs `surveillance_cost_year`.
- Largest one-way swings (`one_way`, full-cost NMB; break-evens in the stored, unrestated units): `surveillance_cost_year` 0 to 3,761: full-cost NMB 3,697 to -92,713, break-even 144.229; `diagnosed_anyway` 0 to 0.6: full-cost NMB -53,885 to -19,336; `fatal_given_event` 0.05 to 0.4: full-cost NMB -44,749 to -28,961.
- PSA, 20,000 triangular draws (`psa_full_cost`): mean full-cost NMB -42,662, 95% interval -80,838 to -5,819, P(NMB > 0) 0.005; person perspective (`psa`): mean 4,516, P(> 0) 1.0.
- Value per newborn screened (NMB × yield 7.463e-05): person 0.303, full cost -3.2048; full cost at the yield's low and high ends -1.5175 and -3.5071.
- Surfaces: see B.0.8 (the engine row's surfaces and ledger).

<a id="b017"></a>
### GLUT1 deficiency (SLC2A1)

**Decision:** ketogenic diet and metabolic confirmation started after a genomic result, against seizure- or movement-led diagnosis.

**Where:** `econ/research/pediatric_models.py` (`glut1`, `_glut1_household`, `HOUSEHOLD["glut1"]`, `GLUT1_BASE`, `RANGES["glut1"]`, `PSA_RANGES["glut1"]`); `efficacy_share` and `avoided_cost_year` from `econ/research/pediatric_research_2026_10_30.py` (`_VALUES`, `_glut1_avoided_cost`). Reachability: tools only; frozen slot in production.

**Equations.** Symbols: $p$ `penetrance`; $y$ `years_earlier`; $q_y$ `qaly_per_year_earlier`; $\epsilon$ `efficacy_share`; $c_F$ `diet_food_extra_year`; $c_S$ `diet_support_year`; $c_A$ `avoided_cost_year`; $C_c$ `counselling_cost`. Every flow over the $y$ years is discounted once at its midpoint, $v^{y/2}$.

$$
\Delta Q = p\,y\,q_y\,\epsilon, \qquad \Delta C = (c_F + c_S)\,y\,v^{y/2} - p\,c_A\,y\,v^{y/2} + C_c, \qquad C_{hh} = c_F\,y\,v^{y/2}
$$

The food term is the household's (food is not a covered benefit); the rest is the payer's.

| Symbol (code key) | Value | Tier | Price year (value in 2024 USD) | One-way range | PSA range | Source as the code cites it |
|---|---|---|---|---|---|---|
| `penetrance` | 0.87 | derived | none | 0.3 to 1 | 0.7 to 1 | [PMID 20574033](../SOURCES.md#pmid-20574033) |
| `years_earlier` | 4.1 | derived | none | 1 to 8 | 2 to 8 | [PMID 41626780](../SOURCES.md#pmid-41626780) |
| `qaly_per_year_earlier` | 0.12 | proxy_published | none | 0 to 0.3 | 0.04 to 0.3 | [PMID 34774333](../SOURCES.md#pmid-34774333) |
| `efficacy_share` | 0.51 | derived | none | 0.13 to 0.69 | 0.13 to 0.69 | [PMID 41830506](../SOURCES.md#pmid-41830506), [PMID 22812641](../SOURCES.md#pmid-22812641), [PMID 20574033](../SOURCES.md#pmid-20574033), [PMID 18577546](../SOURCES.md#pmid-18577546), [PMID 36153584](../SOURCES.md#pmid-36153584) |
| `diet_food_extra_year` | 1,100 | derived | none | 730 to 1,590 | 730 to 1,590 | `web:childrens-mercy-2019` |
| `diet_support_year` | 4,640 | proxy_published | none | 500 to 15,900 | 2,000 to 15,900 | [PMID 28364726](../SOURCES.md#pmid-28364726) |
| `avoided_cost_year` | 2,440.53 | proxy_published | 2024 | 1,921.84 to 6,000 | 1,921.84 to 2,959.22 | [PMID 38205742](../SOURCES.md#pmid-38205742), `web:fed-g5a-archive`, `web:worldbank-ppp` |
| `counselling_cost` | 362.56 | derived | 2026 | none | 271.92 to 500 | `web:cms-clfs-2026`, `web:cms-pfs-2026-rvu` |

**Worked example.** $v^{2.05} = 0.941204$. $\Delta Q = 0.87 \times 4.1 \times 0.12 \times 0.51 = 0.218300$. Diet $5{,}740 \times 4.1 \times 0.941204 = 22{,}150.3$; avoided $0.87 \times 2{,}440.53 \times 4.1 \times 0.941204 = 8{,}193.5$; $\Delta C = 22{,}150.3 - 8{,}193.5 + 362.56 = 14{,}319.32$; $C_{hh} = 1{,}100 \times 4.1 \times 0.941204 = 4{,}244.83$; payer $10{,}074.49$. Code: 0.218300, 14,319.32, 4,244.83. Match.

**Outputs.**
- Registry row `ped058` (rank 58); slot status `modeled`.
- Code output per child with a reported result (2024 USD): incremental QALY 0.218300; total cost 14,319.32; household cost 4,244.83; payer cost 10,074.49.
- Registry figures (2024 USD, λ = 100,000): person NMB `net_monetary_benefit` = 17,585; full-cost NMB `net_monetary_benefit_full_cost` = 7,511.
- Engine row `carrier_ped_ped058` (2019 USD, payer cost × f_p(2024) = 0.88396): person `nmb` = 18,077.74; `nmb_full_cost` = 9,172.29; `max_age` 0.1; priced: when the row fires, its `nmb` joins the decisions and the research-value sum, subject to `one_per_decision` and the additivity guard; decision key `ped_ped058`.
- Grade (`data/pediatric_registry/research_grade.json`): `RESEARCH_GRADE_UNVALIDATED`; top drivers `diet_support_year`, `qaly_per_year_earlier`, `penetrance`, `efficacy_share`; unsourced drivers none; sign-crossing inputs `diet_support_year`, `qaly_per_year_earlier`, `penetrance`, `efficacy_share`.
- Largest one-way swings (`one_way`, full-cost NMB; break-evens in the stored, unrestated units): `diet_support_year` 500 to 15,900: full-cost NMB 23,487 to -35,941, break-even 6,586.32; `qaly_per_year_earlier` 0 to 0.3: full-cost NMB -14,319 to 40,256, break-even 0.0787135; `penetrance` 0.3 to 1: full-cost NMB -12,160 to 11,997, break-even 0.65236.
- PSA, 20,000 triangular draws (`psa_full_cost`): mean full-cost NMB -1,436, 95% interval -39,414 to 37,807, P(NMB > 0) 0.467; person perspective (`psa`): mean 22,522, P(> 0) 0.997.
- Value per newborn screened (NMB × yield 2.95e-05): person 0.5187, full cost 0.2216; full cost at the yield's low and high ends 0.0458 and 0.3104.
- Surfaces: see B.0.8 (the engine row's surfaces and ledger).
- Engine person value: $21{,}830 - 4{,}244.83 \times 0.88396 = 18{,}077.74$ (the only priced row besides HFI whose person value nets a household cost).
- Scenario "half of genome-found carriers mild" (`efficacy_share` 0.29, decision D-024): $\Delta Q$ 0.1241, full-cost NMB −1,906.

<a id="b018"></a>
### X-linked hypophosphatemia (PHEX)

**Decision:** phosphate and active vitamin D started after a genomic result, against family-history or rickets-led diagnosis. Held: `modelled_not_wired` (decision D-005, X-linked, no state reading), and not built by the engine at all.

**Where:** `econ/research/pediatric_models.py` (`xlh`, `XLH_BASE`, `RANGES["xlh"]`, `PSA_RANGES["xlh"]`). Reachability: tools only; no engine row.

**Equations.** Symbols: $s$ `share_no_family_history`; $\Delta h$ `height_sds_gain`; $s_a$ `share_attributable`; $q$ `qaly_per_sds`; $a_U$ `usual_start_age`; $a_E$ `early_start_age`; $c$ `therapy_cost_year`; $C_c$ `counselling_cost`.

$$
\Delta Q = s\,\Delta h\,s_a\,q, \qquad \Delta C = s\,c\,(a_U - a_E)\,v^{a_E} + C_c
$$

| Symbol (code key) | Value | Tier | Price year (value in 2024 USD) | One-way range | PSA range | Source as the code cites it |
|---|---|---|---|---|---|---|
| `share_no_family_history` | 0.334 | published | none | 0.2 to 0.5 | 0.25 to 0.45 | [PMID 41185884](../SOURCES.md#pmid-41185884) |
| `height_sds_gain` | 1 | derived | none | none | none | [PMID 12915641](../SOURCES.md#pmid-12915641) |
| `share_attributable` | 0.5 | assumption | none | 0.5 to 1 | 0.5 to 0.8 | [PMID 22101457](../SOURCES.md#pmid-22101457), [PMID 12915641](../SOURCES.md#pmid-12915641) |
| `qaly_per_sds` | 0.3 | assumption | none | 0 to 1 | 0.1 to 0.6 | [PMID 40050024](../SOURCES.md#pmid-40050024), [PMID 17573903](../SOURCES.md#pmid-17573903) |
| `usual_start_age` | 2.7 | published | none | none | none | [PMID 41185884](../SOURCES.md#pmid-41185884) |
| `early_start_age` | 0.5 | assumption | none | 0 to 1.5 | 0.25 to 1 | none named |
| `therapy_cost_year` | 905.65 | derived | 2024 | 167.75 to 1,710.25 | 167.75 to 1,710.25 | `web:medicaid-nadac-2026` |
| `counselling_cost` | 500 | assumption | none | none | none | none named |

**Worked example.** $\Delta Q = 0.334 \times 1.0 \times 0.5 \times 0.3 = 0.0501$. $\Delta C = 0.334 \times 905.65 \times 2.2 \times v^{0.5} + 500 = 655.71 + 500 = 1{,}155.71$. Code: 0.0501 and 1,155.71. Match.

**Outputs.**
- Registry row `ped052` (rank 52); slot status `modelled_not_wired`; reason: X-linked: no X-linked state reading exists for pediatric rows, although XLH is dominant, so one PHEX allele causes it in either sex; its sign also turns on the assumed QALYs per SDS of adult height (qaly_per_sds 0.3, range 0 to 1, break-even 0.07).
- Code output per child with a reported result (2024 USD): incremental QALY 0.050100; total cost 1,155.71; household cost 0.00; payer cost 1,155.71.
- Registry figures (2024 USD, λ = 100,000): person NMB `net_monetary_benefit` = 5,010; full-cost NMB `net_monetary_benefit_full_cost` = 3,854.
- No engine row: X-linked, so `pediatric_registry_values.build` skips it (no X-linked state reading).
- Grade (`data/pediatric_registry/research_grade.json`): `DEVELOPMENTAL`; top drivers `qaly_per_sds`, `share_attributable`, `share_no_family_history`; unsourced drivers `qaly_per_sds`, `share_attributable`; sign-crossing inputs `qaly_per_sds`.
- Largest one-way swings (`one_way`, full-cost NMB; break-evens in the stored, unrestated units): `qaly_per_sds` 0 to 1: full-cost NMB -1,156 to 15,544, break-even 0.0692041; `share_attributable` 0.5 to 1: full-cost NMB 3,854 to 8,864; `share_no_family_history` 0.2 to 0.5: full-cost NMB 2,107 to 6,018.
- PSA, 20,000 triangular draws (`psa_full_cost`): mean full-cost NMB 5,725, 95% interval 1,751 to 11,053, P(NMB > 0) 1.0; person perspective (`psa`): mean 6,891, P(> 0) 1.0.
- Value per newborn screened (NMB × yield 3.906e-05): person 0.1957, full cost 0.1506; full cost at the yield's low and high ends 0.0642 and 0.1927.
- Surfaces: see B.0.8 (the engine row's surfaces and ledger).

<a id="b019"></a>
### Wilson disease (ATP7B, biallelic)

**Decision:** zinc started in childhood for every biallelic child after a genomic result, against symptom-led and family-screening diagnosis, then the same treatment.

**Where:** `econ/research/pediatric_models.py` (`wilson`, `WILSON_BASE`, `RANGES["wilson"]`, `PSA_RANGES["wilson"]`). Reachability: tools only; frozen slot in production.

**Equations.** Symbols: $p$ `penetrance`; $s_p$ `share_prevented`; $d$ `death_or_transplant`; $L_d$ `qaly_loss_death_or_tx`; $s_n$ `neurologic_share`; $L_n$ `neuro_qaly_loss`; $z$ `zinc_cost_year`; $H$ `horizon`; $a_U$ `usual_start_age`; $t$ `death_or_transplant_tx_share`; $c_T$ `transplant_cost`; $a_T$ `transplant_age`; $C_c$ `counselling_cost`.

$$
\Delta Q = p\,s_p\,(d\,L_d + s_n\,L_n)
$$

$$
\Delta C = z\,a(H) - p\,z\,a(a_U \to H) - p\,t\,s_p\,c_T\,v^{a_T} + C_c
$$

Every genotype-positive child takes zinc for life; usual care treats only the penetrant share, from $a_U$. The avoided transplant is discounted from $a_T$ (decision D-025).

| Symbol (code key) | Value | Tier | Price year (value in 2024 USD) | One-way range | PSA range | Source as the code cites it |
|---|---|---|---|---|---|---|
| `penetrance` | 0.23 | derived | none | 0.1 to 1 | 0.15 to 0.5 | [PMID 23518715](../SOURCES.md#pmid-23518715), [PMID 32248359](../SOURCES.md#pmid-32248359) |
| `share_prevented` | 0.91 | derived | none | 0.3 to 1 | 0.81 to 0.97 | [PMID 24313946](../SOURCES.md#pmid-24313946) |
| `death_or_transplant` | 0.15 | derived | none | none | none | [PMID 24076416](../SOURCES.md#pmid-24076416) |
| `death_or_transplant_tx_share` | 0.08 | published | none | none | none | [PMID 24076416](../SOURCES.md#pmid-24076416) |
| `qaly_loss_death_or_tx` | 4.8 | derived | none | 3 to 15 | 3 to 7 | [PMID 41661677](../SOURCES.md#pmid-41661677), [PMID 24076416](../SOURCES.md#pmid-24076416) |
| `neurologic_share` | 0.393 | published | none | none | 0.35 to 0.45 | [PMID 30232804](../SOURCES.md#pmid-30232804) |
| `neuro_qaly_loss` | 5 | derived | none | none | 2.4 to 7.7 | [PMID 37386576](../SOURCES.md#pmid-37386576) |
| `zinc_cost_year` | 1,575 | published | none | 500 to 15,000 | 800 to 3,000 | [PMID 41718944](../SOURCES.md#pmid-41718944) |
| `horizon` | 80 | assumption | none | none | none | none named |
| `usual_start_age` | 25 | derived | none | 15 to 40 | 15 to 35 | [PMID 24076416](../SOURCES.md#pmid-24076416) |
| `transplant_cost` | 150,836 | published | none | 100,000 to 800,000 | 114,300 to 358,200 | [PMID 38535617](../SOURCES.md#pmid-38535617), [PMID 24056627](../SOURCES.md#pmid-24056627) |
| `counselling_cost` | 177 | derived | 2026 | none | 177 to 500 | `web:cms-pfs-2026-mirror` |
| `transplant_age` | 21.2 | proxy_published | none | 9.2 to 33.2 | 9.2 to 33.2 | [PMID 24076416](../SOURCES.md#pmid-24076416), [PMID 32314442](../SOURCES.md#pmid-32314442) |

**Worked example.** $\Delta Q = 0.23 \times 0.91 \times (0.15 \times 4.8 + 0.393 \times 5.0) = 0.2093 \times 2.685 = 0.561971$. Zinc for all $1{,}575 \times a(80) = 47{,}566.20$; usual-care zinc $0.23 \times 1{,}575 \times a(25 \to 80) = 4{,}632.31$; avoided transplant $0.23 \times 0.08 \times 0.91 \times 150{,}836 \times v^{21.2} = 1{,}349.63$; $\Delta C = 47{,}566.20 - 4{,}632.31 - 1{,}349.63 + 177 = 41{,}761.26$. Code: 0.561971 and 41,761.26. Match.

**Outputs.**
- Registry row `ped064` (rank 64); slot status `modeled`.
- Code output per child with a reported result (2024 USD): incremental QALY 0.561971; total cost 41,761.26; household cost 0.00; payer cost 41,761.26.
- Registry figures (2024 USD, λ = 100,000): person NMB `net_monetary_benefit` = 56,197; full-cost NMB `net_monetary_benefit_full_cost` = 14,436.
- Engine row `carrier_ped_ped064` (2019 USD, payer cost × f_p(2024) = 0.88396): person `nmb` = 56,200.00; `nmb_full_cost` = 19,284.71; `max_age` 0.1; priced: when the row fires, its `nmb` joins the decisions and the research-value sum, subject to `one_per_decision` and the additivity guard; decision key `ped_ped064`.
- Grade (`data/pediatric_registry/research_grade.json`): `DEVELOPMENTAL`; top drivers `zinc_cost_year`, `penetrance`, `share_prevented`; unsourced drivers none; sign-crossing inputs `zinc_cost_year`, `penetrance`, `share_prevented`.
- Largest one-way swings (`one_way`, full-cost NMB; break-evens in the stored, unrestated units): `zinc_cost_year` 500 to 15,000: full-cost NMB 43,740 to -351,524, break-even 2,104.57; `penetrance` 0.1 to 1: full-cost NMB -20,709 to 222,600, break-even 0.176602; `share_prevented` 0.3 to 1: full-cost NMB -24,139 to 20,127, break-even 0.681723.
- PSA, 20,000 triangular draws (`psa_full_cost`): mean full-cost NMB 26,825, 95% interval -20,495 to 84,599, P(NMB > 0) 0.844; person perspective (`psa`): mean 72,123, P(> 0) 1.0.
- Value per newborn screened (NMB × yield 0.0001423): person 7.9984, full cost 2.0546; full cost at the yield's low and high ends 0.4812 and 6.0149.
- Surfaces: see B.0.8 (the engine row's surfaces and ledger).

<a id="b020"></a>
### Von Hippel-Lindau disease (VHL)

**Decision:** eye, metanephrine and MRI surveillance from childhood after a genomic result, against family-history and lesion-led diagnosis.

**Where:** `econ/research/pediatric_models.py` (`vhl`, `VHL_BASE`, `RANGES["vhl"]`, `PSA_RANGES["vhl"]`); `morbidity_qaly_loss` from `econ/research/pediatric_research_2026_10_30.py` (`_VALUES`). Reachability: tools only; frozen slot in production.

**Equations.** Symbols: $p$ `penetrance`; $s_u$ `share_not_otherwise_known`; $s_p$ `share_prevented`; $d$ `vhl_death_share`; $u$ `utility`; $a_D$ `age_at_death`; $LE$ `life_expectancy`; $L_m$ `morbidity_qaly_loss`; $c$ `surveillance_cost_year`; $a_S$ `surveillance_start_age`; $a_U$ `usual_diagnosis_age`; $H$ `horizon`; $C_c$ `counselling_cost`.

$$
\Delta Q = p\,s_u\,s_p\,\big[d\,u\,a(a_D \to LE) + L_m\big]
$$

$$
\Delta C = s_u\,c\,\big[a(a_S \to H) - a(a_U \to H)\big] + C_c = s_u\,c\,a(a_S \to a_U) + C_c
$$

$H$ cancels, so `horizon` has no effect.

| Symbol (code key) | Value | Tier | Price year (value in 2024 USD) | One-way range | PSA range | Source as the code cites it |
|---|---|---|---|---|---|---|
| `penetrance` | 0.87 | published | none | 0.5 to 1 | 0.7 to 0.95 | [PMID 27966541](../SOURCES.md#pmid-27966541) |
| `share_not_otherwise_known` | 0.3 | proxy_published | none | 0.1 to 1 | 0.2 to 0.4 | [PMID 35184155](../SOURCES.md#pmid-35184155), [PMID 27966541](../SOURCES.md#pmid-27966541) |
| `share_prevented` | 0.48 | derived | none | 0 to 0.8 | 0.37 to 0.6 | [PMID 2274658](../SOURCES.md#pmid-2274658), [PMID 27539272](../SOURCES.md#pmid-27539272) |
| `vhl_death_share` | 1 | derived | none | none | none | [PMID 27539272](../SOURCES.md#pmid-27539272) |
| `age_at_death` | 60 | published | none | 50 to 70 | 55 to 67 | [PMID 27539272](../SOURCES.md#pmid-27539272) |
| `life_expectancy` | 79 | published | none | none | none | [PMID 41661677](../SOURCES.md#pmid-41661677) |
| `utility` | 0.75 | proxy_published | none | none | 0.65 to 0.85 | [PMID 22984353](../SOURCES.md#pmid-22984353), [PMID 11222340](../SOURCES.md#pmid-11222340) |
| `morbidity_qaly_loss` | 0.92 | derived | none | 0.12 to 1.45 | 0.3 to 1.45 | [PMID 33025373](../SOURCES.md#pmid-33025373), [PMID 40796357](../SOURCES.md#pmid-40796357), [PMID 27539272](../SOURCES.md#pmid-27539272) |
| `surveillance_cost_year` | 770 | derived | 2026 | 250 to 10,000 | 250 to 2,400 | [PMID 20301636](../SOURCES.md#pmid-20301636), `web:cms-pfs-2026-mirror` |
| `surveillance_start_age` | 5 | published | none | none | none | [PMID 20301636](../SOURCES.md#pmid-20301636) |
| `usual_diagnosis_age` | 34.5 | published | none | none | none | [PMID 42448726](../SOURCES.md#pmid-42448726) |
| `horizon` (read; no effect at the base case) | 75 | assumption | none | none | none | none named |
| `counselling_cost` | 177 | derived | 2026 | none | 177 to 500 | `web:cms-pfs-2026-mirror` |

**Worked example.** $u\,a(60 \to 79) = 1.82342$; $\Delta Q = 0.87 \times 0.30 \times 0.48 \times (1.82342 + 0.92) = 0.343695$. $a(5 \to 34.5) = 16.73113$; $\Delta C = 0.30 \times 770 \times 16.73113 + 177 = 4{,}041.89$. Code: 0.343695 and 4,041.89. Match.

**Outputs.**
- Registry row `ped070` (rank 70); slot status `modeled`.
- Code output per child with a reported result (2024 USD): incremental QALY 0.343695; total cost 4,041.89; household cost 0.00; payer cost 4,041.89.
- Registry figures (2024 USD, λ = 100,000): person NMB `net_monetary_benefit` = 34,370; full-cost NMB `net_monetary_benefit_full_cost` = 30,328.
- Engine row `carrier_ped_ped070` (2019 USD, payer cost × f_p(2024) = 0.88396): person `nmb` = 34,370.00; `nmb_full_cost` = 30,797.13; `max_age` 5.0; priced: when the row fires, its `nmb` joins the decisions and the research-value sum, subject to `one_per_decision` and the additivity guard; decision key `ped_ped070`.
- Grade (`data/pediatric_registry/research_grade.json`): `RESEARCH_GRADE_UNVALIDATED`; top drivers `share_not_otherwise_known`, `share_prevented`, `surveillance_cost_year`; unsourced drivers none; sign-crossing inputs `share_prevented`, `surveillance_cost_year`.
- Largest one-way swings (`one_way`, full-cost NMB; break-evens in the stored, unrestated units): `share_not_otherwise_known` 0.1 to 1: full-cost NMB 9,991 to 101,505; `share_prevented` 0 to 0.8: full-cost NMB -4,042 to 53,241, break-even 0.0564485; `surveillance_cost_year` 250 to 10,000: full-cost NMB 32,938 to -16,001, break-even 6,812.16.
- PSA, 20,000 triangular draws (`psa_full_cost`): mean full-cost NMB 26,195, 95% interval 13,249 to 42,338, P(NMB > 0) 1.0; person perspective (`psa`): mean 32,225, P(> 0) 1.0.
- Value per newborn screened (NMB × yield 2.415e-05): person 0.8302, full cost 0.7326; full cost at the yield's low and high ends 0.5722 and 1.1109.
- Surfaces: see B.0.8 (the engine row's surfaces and ledger).
- The surveillance cost of \$770 a year is a floor (Medicare RVUs for the MRI and eye-exam schedule; labs, visits and sedation excluded, per `_repair_ranges`).

<a id="b021"></a>
### SCN1A Dravet syndrome

**Decision:** syndrome-specific therapy, avoidance of sodium-channel blockers and an emergency plan after a genomic result, against seizure-led diagnosis with gene testing.

**Where:** `econ/research/pediatric_models.py` (`dravet`, `DRAVET_BASE`, `RANGES["dravet"]`, `PSA_RANGES["dravet"]`). Reachability: tools only; frozen slot in production.

**Equations.** Symbols: $p$ `penetrance`; $y$ `years_earlier`; $\Delta u$ `utility_gain_per_year`; $\mu$ `mortality_per_year`; $T$ `years_at_risk`; $s$ `preventable_share`; $L$ `qaly_loss_per_death`; $C_k$ `confirmation_cost`; $C_m$ `monitoring_cost`; $c_d$ `drug_cost_year`; $c_s$ `seizure_cost_year`; $s_a$ `avoided_cost_share`. No term is discounted.

$$
\Delta Q = p\,\big(y\,\Delta u + \mu\,T\,s\,L\big), \qquad \Delta C = C_k + C_m + c_d\,y - p\,s_a\,c_s\,y
$$

| Symbol (code key) | Value | Tier | Price year (value in 2024 USD) | One-way range | PSA range | Source as the code cites it |
|---|---|---|---|---|---|---|
| `penetrance` | 0.97 | derived | none | 0.5 to 1 | 0.7 to 0.975 | [PMID 38410936](../SOURCES.md#pmid-38410936) |
| `years_earlier` | 1.17 | derived | none | 0.5 to 7 | 0.92 to 6.5 | [PMID 42596591](../SOURCES.md#pmid-42596591), [PMID 36849632](../SOURCES.md#pmid-36849632) |
| `utility_gain_per_year` | 0.08 | assumption | none | 0 to 0.3 | 0.04 to 0.12 | [PMID 34774333](../SOURCES.md#pmid-34774333), [PMID 36849632](../SOURCES.md#pmid-36849632), [PMID 28984349](../SOURCES.md#pmid-28984349) |
| `mortality_per_year` | 0.01584 | published | none | none | none | [PMID 27810515](../SOURCES.md#pmid-27810515) |
| `years_at_risk` | 10.7 | derived | none | none | 10 to 20 | [PMID 27810515](../SOURCES.md#pmid-27810515) |
| `preventable_share` | 0.03 | assumption | none | 0 to 0.09 | 0 to 0.09 | [PMID 27810515](../SOURCES.md#pmid-27810515), [PMID 21480880](../SOURCES.md#pmid-21480880) |
| `qaly_loss_per_death` | 16.4 | derived | none | none | 9.4 to 29.2 | [PMID 41661677](../SOURCES.md#pmid-41661677) |
| `confirmation_cost` | 345.22 | derived | 2024 | none | 160.28 to 500 | `web:cms-physician-by-service-2024` |
| `monitoring_cost` | 839.75 | derived | 2024 | 720.04 to 1,079.17 | none | `web:cms-physician-by-service-2024` |
| `drug_cost_year` | 25,949.2 | derived | 2024 | 6,581.46 to 70,770.83 | 6,581.46 to 40,440.48 | [PMID 41388477](../SOURCES.md#pmid-41388477), `web:medicaid-sdud-2024` |
| `seizure_cost_year` | 31,278 | published | 2017 (37,102.89) | none | none | [PMID 30831405](../SOURCES.md#pmid-30831405) |
| `avoided_cost_share` | 0.13 | derived | none | 0 to 0.5 | 0.1 to 0.22 | [PMID 29414539](../SOURCES.md#pmid-29414539) |

**Worked example.** Deaths prevented $0.01584 \times 10.7 \times 0.03 = 0.0050846$; $\Delta Q = 0.97 \times (1.17 \times 0.08 + 0.0050846 \times 16.4) = 0.97 \times 0.176988 = 0.171678$. $\Delta C = 345.22 + 839.75 + 25{,}949.20 \times 1.17 - 0.97 \times 0.13 \times 37{,}102.89 \times 1.17 = 26{,}071.49$. Code: 0.171678 and 26,071.49. Match.

**Outputs.**
- Registry row `ped039` (rank 39); slot status `modeled`.
- Code output per child with a reported result (2024 USD): incremental QALY 0.171678; total cost 26,071.49; household cost 0.00; payer cost 26,071.49.
- Registry figures (2024 USD, λ = 100,000): person NMB `net_monetary_benefit` = 17,168; full-cost NMB `net_monetary_benefit_full_cost` = -8,904.
- Engine row `carrier_ped_ped039` (2019 USD, payer cost × f_p(2024) = 0.88396): person `nmb` = 17,170.00; `nmb_full_cost` = -5,876.16; `max_age` 0.1; priced: when the row fires, its `nmb` joins the decisions and the research-value sum, subject to `one_per_decision` and the additivity guard; decision key `ped_ped039`.
- Grade (`data/pediatric_registry/research_grade.json`): `DEVELOPMENTAL`; top drivers `years_earlier`, `drug_cost_year`, `utility_gain_per_year`, `preventable_share`, `avoided_cost_share`; unsourced drivers `utility_gain_per_year`, `preventable_share`; sign-crossing inputs `years_earlier`, `drug_cost_year`, `utility_gain_per_year`, `preventable_share`, `avoided_cost_share`.
- Largest one-way swings (`one_way`, full-cost NMB; break-evens in the stored, unrestated units): `years_earlier` 0.5 to 7: full-cost NMB 148 to -87,670, break-even 0.510985; `drug_cost_year` 6,581.46 to 70,770.83: full-cost NMB 13,757 to -61,345, break-even 18,339.25; `utility_gain_per_year` 0 to 0.3: full-cost NMB -17,983 to 16,064, break-even 0.158453.
- PSA, 20,000 triangular draws (`psa_full_cost`): mean full-cost NMB -22,421, 95% interval -91,597 to 22,076, P(NMB > 0) 0.215; person perspective (`psa`): mean 34,263, P(> 0) 1.0.
- Value per newborn screened (NMB × yield 4.779e-05): person 0.8205, full cost -0.4255; full cost at the yield's low and high ends -0.2177 and -0.5674.
- Surfaces: see B.0.8 (the engine row's surfaces and ledger).
- Scenario "net of a 30% manufacturer rebate on the Medicaid gross price" (`drug_cost_year` 18,164.44): payer 16,963.32, full-cost NMB +205.

<a id="b022"></a>
### Tuberous sclerosis complex (TSC1, TSC2)

**Decision:** serial EEG from birth and preventive vigabatrin for EEG abnormality after a genomic result, against prenatal, skin, cardiac or seizure-led recognition.

**Where:** `econ/research/pediatric_models.py` (`tsc`, `TSC_BASE`, `RANGES["tsc"]`, `PSA_RANGES["tsc"]`). Reachability: tools only; frozen slot in production.

**Equations.** Symbols: $s_u$ `share_unrecognised`; $p$ `penetrance`; $s_e$ `epilepsy_share`; $\Delta_D$ `dre_reduction`; $w$ `trial_weight`; $\Delta_S$ `spasms_reduction`; $q_D$ `qaly_per_dre_avoided`; $q_S$ `qaly_per_spasms_avoided`; $C_E$ `eeg_monitoring_cost`; $C_V$ `vigabatrin_cost`; $C_D$ `dre_cost_pv`; $C_c$ `counselling_cost`.

$$
D = s_u\,p\,s_e\,\Delta_D\,w, \qquad S = s_u\,p\,\Delta_S\,w
$$

$$
\Delta Q = D\,q_D + S\,q_S, \qquad \Delta C = s_u\,(C_E + p\,C_V) - D\,C_D + C_c
$$

The batch-2 basis records a known limit: the spasms term is not multiplied by the epileptiform-EEG share as the drug-resistant-epilepsy term is, which overstates it about 1.75 times.

| Symbol (code key) | Value | Tier | Price year (value in 2024 USD) | One-way range | PSA range | Source as the code cites it |
|---|---|---|---|---|---|---|
| `share_unrecognised` | 0.54 | proxy_published | none | 0.1 to 0.9 | 0.2 to 0.8 | [PMID 28811058](../SOURCES.md#pmid-28811058) |
| `penetrance` | 0.46 | derived | none | 0.3 to 0.9 | 0.33 to 0.8 | [PMID 42151584](../SOURCES.md#pmid-42151584) |
| `epilepsy_share` | 0.57 | derived | none | 0.5 to 0.78 | 0.5 to 0.78 | [PMID 33180985](../SOURCES.md#pmid-33180985), [PMID 37638552](../SOURCES.md#pmid-37638552) |
| `dre_reduction` | 0.36 | derived | none | none | none | [PMID 33180985](../SOURCES.md#pmid-33180985) |
| `trial_weight` | 0.46 | derived | none | 0 to 0.91 | 0 to 0.91 | [PMID 41135308](../SOURCES.md#pmid-41135308), [PMID 33180985](../SOURCES.md#pmid-33180985) |
| `spasms_reduction` | 0.4 | derived | none | none | none | [PMID 33180985](../SOURCES.md#pmid-33180985) |
| `qaly_per_dre_avoided` | 2.99 | proxy_published | none | 2.1 to 6.5 | 2.1 to 5 | [PMID 34176514](../SOURCES.md#pmid-34176514), [PMID 34524653](../SOURCES.md#pmid-34524653) |
| `qaly_per_spasms_avoided` | 0.3 | assumption | none | none | none | none named |
| `eeg_monitoring_cost` | 7,086 | derived | 2024 | 3,000 to 60,000 | 4,401 to 8,502 | [PMID 36535281](../SOURCES.md#pmid-36535281), [PMID 33180985](../SOURCES.md#pmid-33180985), `web:cms-physician-by-service-2024` |
| `vigabatrin_cost` | 21,104.3 | derived | 2024 | 7,250.46 to 65,310.76 | 7,250.46 to 65,310.76 | [PMID 33180985](../SOURCES.md#pmid-33180985), `web:medicaid-sdud-2024`, `web:cms-physician-by-service-2024` |
| `dre_cost_pv` | 119,908.92 | proxy_published | 2024 | 81,581.49 to 280,277.73 | 81,581.49 to 280,277.73 | [PMID 24561658](../SOURCES.md#pmid-24561658), [PMID 33181900](../SOURCES.md#pmid-33181900) |
| `counselling_cost` | 362.56 | derived | 2026 | none | 271.92 to 500 | `web:cms-clfs-2026`, `web:cms-pfs-2026-rvu` |

**Worked example.** $D = 0.54 \times 0.46 \times 0.57 \times 0.36 \times 0.46 = 0.023447$; $S = 0.54 \times 0.46 \times 0.40 \times 0.46 = 0.045706$; $\Delta Q = 0.023447 \times 2.99 + 0.045706 \times 0.3 = 0.083818$. $\Delta C = 0.54 \times (7{,}086 + 0.46 \times 21{,}104.30) - 0.023447 \times 119{,}908.92 + 362.56 = 6{,}619.81$. Code: 0.083818 and 6,619.81. Match.

**Outputs.**
- Registry row `ped019` (rank 19); slot status `modeled`.
- Code output per child with a reported result (2024 USD): incremental QALY 0.083818; total cost 6,619.81; household cost 0.00; payer cost 6,619.81.
- Registry figures (2024 USD, λ = 100,000): person NMB `net_monetary_benefit` = 8,382; full-cost NMB `net_monetary_benefit_full_cost` = 1,762.
- Engine row `carrier_ped_ped019` (2019 USD, payer cost × f_p(2024) = 0.88396): person `nmb` = 8,380.00; `nmb_full_cost` = 2,528.35; `max_age` 0.1; priced: when the row fires, its `nmb` joins the decisions and the research-value sum, subject to `one_per_decision` and the additivity guard; decision key `ped_ped019`.
- Grade (`data/pediatric_registry/research_grade.json`): `RESEARCH_GRADE_UNVALIDATED`; top drivers `eeg_monitoring_cost`, `trial_weight`, `vigabatrin_cost`, `qaly_per_dre_avoided`, `penetrance`; unsourced drivers none; sign-crossing inputs `eeg_monitoring_cost`, `trial_weight`, `vigabatrin_cost`, `qaly_per_dre_avoided`, `penetrance`.
- Largest one-way swings (`one_way`, full-cost NMB; break-evens in the stored, unrestated units): `eeg_monitoring_cost` 3,000 to 60,000: full-cost NMB 3,968 to -26,812, break-even 10,348.97; `trial_weight` 0 to 0.91: full-cost NMB -9,431 to 12,712, break-even 0.387589; `vigabatrin_cost` 7,250.46 to 65,310.76: full-cost NMB 5,203 to -9,219, break-even 28,197.72.
- PSA, 20,000 triangular draws (`psa_full_cost`): mean full-cost NMB 3,036, 95% interval -11,459 to 20,839, P(NMB > 0) 0.637; person perspective (`psa`): mean 10,864, P(> 0) 1.0.
- Value per newborn screened (NMB × yield 0.0001775): person 1.4877, full cost 0.3127; full cost at the yield's low and high ends 0.2541 and 0.3127.
- Surfaces: see B.0.8 (the engine row's surfaces and ledger).


<a id="b023"></a>
### Leber congenital amaurosis, biallelic RPE65 (voretigene neparvovec)

**Decision:** a newborn genomic screen reporting biallelic RPE65, confirmatory and parental testing, ophthalmic work-up and voretigene from 12 months when retinal criteria are met, against symptom-led diagnosis with the same therapy at the usual-care age when diagnosed and eligible. Never headlined (`NOT_HEADLINED`).

**Where:** `econ/research/pediatric_models.py` (`rpe65`, `_rpe65_gain`, `RPE65_BASE`, `_revise_rpe65`, `RANGES["rpe65"]`, `PSA_RANGES["rpe65"]`). Reachability: tools only; frozen slot in production.

**Equations.** Symbols: $v = 1/(1 + \text{disc})$; $T_s$ = `p_confirm` × `p_accept` × `p_ind` (treated under screening); $p_U$ `p_u_treat`; $R = T_s(1 - p_U)$ (treated only because of screening); $X = T_s\,p_U$ (treated in both arms, earlier with screening); $R_L = R \cdot$ `p_late_treat` (missed children usual care treats late); $a_s$, $a_u$, $a_L$ `a_s`, `a_u`, `a_late`; $\delta$ `durability`; $u_0(t)$ the untreated utility by age band (`u_mod` under 10, `u_sev` 10-19, `u_prof` 20-29, `u_cf` 30-39, `u_hm` from 40); $H$ `horizon`.

The lifelong treatment gain from a start at age $s$ is a sum over whole years:

$$
G(s) = \sum_{t = s,\,s+1,\,\dots\ <\,H} v^{t}\,\delta\,\big(u_{mod} - u_0(t)\big)
$$

With $\Delta A = a_u - a_s$, `forgone` $= \min(1,\ k_{vf}\,w_{vf}\,\Delta A)$ (`k_vf_loss`, `w_vf`; zero at base because `w_vf` = 0), and

$$
\tau = \Delta A\,d_c\,v^{(a_s + a_u)/2} + \text{forgone}\cdot G(a_s) - h_E
$$

(`d_child`, `harm_early`):

$$
\Delta Q = R\,\big(G(a_s) - L_{ae}\big) - R_L\,\big(f_L\,G(a_L) - L_{ae}\big) + X\,\tau - L_{anx}
$$

$$
\Delta C = C_w + T_s D\,\big(v^{a_s} - p_U v^{a_u}\big) - R_L D\,v^{a_L} + R\,(c_{ae} - S) - R_L\,\big(c_{ae} - S\,f_L\,G(a_L)/G(a_s)\big)
$$

with $L_{ae}$ `ae_qaly_loss`, $L_{anx}$ `anxiety_qaly_loss`, $f_L$ `f_late`, $D$ = `price_drug` + `c_admin`, $C_w$ `c_workup`, $c_{ae}$ `c_ae`, $S$ `s_med_pv` (medical cost avoided per patient treated who would otherwise not be, a present value). `indirect_saving_pv` is reported apart and never read.

| Symbol (code key) | Value | Tier | Price year (value in 2024 USD) | One-way range | PSA range | Source as the code cites it |
|---|---|---|---|---|---|---|
| `disc` | 0.03 | published | none | none | none | [PMID 31318398](../SOURCES.md#pmid-31318398) |
| `horizon` | 80 | assumption | none | none | none | [PMID 31318398](../SOURCES.md#pmid-31318398) |
| `assay_sensitivity` (not read by the function) | 0.87 | derived | none | none | none | [PMID 26626312](../SOURCES.md#pmid-26626312), [PMID 40879297](../SOURCES.md#pmid-40879297), [PMID 36007526](../SOURCES.md#pmid-36007526) |
| `screen_uptake` (not read by the function) | 0.72 | proxy_published | none | none | none | [PMID 39446378](../SOURCES.md#pmid-39446378) |
| `p_confirm` | 0.95 | assumption | none | 0.85 to 0.99 | 0.88 to 0.99 | [PMID 40879297](../SOURCES.md#pmid-40879297), [PMID 36007526](../SOURCES.md#pmid-36007526) |
| `p_accept` | 0.85 | assumption | none | 0.5 to 0.95 | 0.65 to 0.95 | [PMID 39446378](../SOURCES.md#pmid-39446378), [PMID 41481309](../SOURCES.md#pmid-41481309) |
| `p_ind` | 0.9 | assumption | none | 0.7 to 0.98 | 0.78 to 0.97 | [PMID 34492281](../SOURCES.md#pmid-34492281), [PMID 41251530](../SOURCES.md#pmid-41251530), [PMID 38627549](../SOURCES.md#pmid-38627549) |
| `p_u_treat` | 0.8 | assumption | none | 0.5 to 0.95 | 0.55 to 0.92 | [PMID 42358619](../SOURCES.md#pmid-42358619), [PMID 30268864](../SOURCES.md#pmid-30268864), [PMID 39596324](../SOURCES.md#pmid-39596324) |
| `a_s` | 1.5 | assumption | none | 1.25 to 3 | 1.25 to 2.5 | [PMID 31725251](../SOURCES.md#pmid-31725251), [PMID 41481309](../SOURCES.md#pmid-41481309) |
| `a_u` | 6.88 | proxy_published | none | 3.27 to 19.5 | 3.5 to 12 | [PMID 41481309](../SOURCES.md#pmid-41481309), [PMID 38254722](../SOURCES.md#pmid-38254722) |
| `k_vf_loss` (read; no effect at the base case) | 0.066 | assumption | none | 0 to 0.203 | none | [PMID 30268864](../SOURCES.md#pmid-30268864), [PMID 28712537](../SOURCES.md#pmid-28712537) |
| `w_vf` | 0 | assumption | none | 0 to 1 | none | [PMID 30658988](../SOURCES.md#pmid-30658988), [PMID 31725251](../SOURCES.md#pmid-31725251), [PMID 42117798](../SOURCES.md#pmid-42117798), [PMID 40757766](../SOURCES.md#pmid-40757766), [PMID 38254722](../SOURCES.md#pmid-38254722) |
| `d_child` | 0.02 | assumption | none | 0 to 0.1 | 0 to 0.06 | [PMID 30658988](../SOURCES.md#pmid-30658988), [PMID 28712537](../SOURCES.md#pmid-28712537) |
| `harm_early` | 0.045 | assumption | none | 0 to 0.3 | 0 to 0.15 | [PMID 42117798](../SOURCES.md#pmid-42117798), [PMID 42486371](../SOURCES.md#pmid-42486371), [PMID 38254722](../SOURCES.md#pmid-38254722), [PMID 41679721](../SOURCES.md#pmid-41679721), [PMID 41379738](../SOURCES.md#pmid-41379738) |
| `ae_qaly_loss` | 0.1 | assumption | none | 0.02 to 0.5 | 0.03 to 0.3 | [PMID 42486371](../SOURCES.md#pmid-42486371), [PMID 38254722](../SOURCES.md#pmid-38254722) |
| `anxiety_qaly_loss` | 0.002 | assumption | none | 0 to 0.02 | 0 to 0.01 | [PMID 39446378](../SOURCES.md#pmid-39446378) |
| `price_drug` | 850,000 | published | none | 510,000 to 1,000,000 | 700,000 to 900,000 | [PMID 30711060](../SOURCES.md#pmid-30711060), [PMID 31318398](../SOURCES.md#pmid-31318398) |
| `c_admin` | 10,568 | derived | 2024 | 4,535 to 60,000 | 4,535 to 13,688 | [PMID 31318398](../SOURCES.md#pmid-31318398), `web:cms-physician-by-service-2024`, `web:cms-outpatient-by-service-2024` |
| `c_workup` | 2,000 | assumption | none | 0 to 6,000 | 500 to 4,500 | [PMID 39446378](../SOURCES.md#pmid-39446378), [PMID 36007526](../SOURCES.md#pmid-36007526) |
| `c_ae` | 1,753.47 | derived | 2024 | 609.78 to 3,506.94 | 609.78 to 1,753.47 | `web:cms-physician-by-service-2024` |
| `s_med_pv` | 66,800 | proxy_published | 2018 (77,705.87) | 5,000 to 89,000 | 10,000 to 80,000 | [PMID 31318398](../SOURCES.md#pmid-31318398), [PMID 26428606](../SOURCES.md#pmid-26428606), [PMID 34234408](../SOURCES.md#pmid-34234408) |
| `indirect_saving_pv` (not read by the function) | 919,600 | proxy_published | 2018 (1,069,735.29) | none | none | [PMID 31318398](../SOURCES.md#pmid-31318398) |
| `u_mod` | 0.709 | published | none | none | none | [PMID 30658988](../SOURCES.md#pmid-30658988) |
| `u_sev` | 0.615 | published | none | none | none | [PMID 30658988](../SOURCES.md#pmid-30658988) |
| `u_prof` | 0.515 | published | none | none | none | [PMID 30658988](../SOURCES.md#pmid-30658988) |
| `u_cf` | 0.354 | published | none | none | none | [PMID 30658988](../SOURCES.md#pmid-30658988) |
| `u_hm` | 0.152 | published | none | none | none | [PMID 30658988](../SOURCES.md#pmid-30658988) |
| `durability` | 0.75 | assumption | none | 0.3 to 1 | 0.5 to 0.95 | [PMID 33798654](../SOURCES.md#pmid-33798654), [PMID 28712537](../SOURCES.md#pmid-28712537) |
| `a_late` | 19.5 | proxy_published | none | 10 to 40 | 12 to 30 | [PMID 38254722](../SOURCES.md#pmid-38254722), [PMID 30268864](../SOURCES.md#pmid-30268864) |
| `p_late_treat` | 0.75 | assumption | none | 0 to 1 | 0.4 to 1 | none named |
| `f_late` | 0.8 | assumption | none | 0 to 1 | 0.4 to 1 | [PMID 28712537](../SOURCES.md#pmid-28712537) |

**Worked example.** $T_s = 0.72675$, $R = 0.14535$, $X = 0.58140$, $R_L = 0.10901$. $G(1.5) = 5.1054$, $G(19.5) = 4.6909$. $\tau = 5.38 \times 0.02 \times v^{4.19} - 0.045 = 0.05007$. $\Delta Q = 0.14535 \times 5.0054 - 0.10901 \times (0.8 \times 4.6909 - 0.1) + 0.58140 \times 0.05007 - 0.002 = 0.356456$. Costs: work-up 2,000; drug in both arms $0.72675 \times 860{,}568 \times (0.95663 - 0.8 \times 0.81598) = 190{,}030.57$; late-treated drug saved $52{,}715.17$; rescued children's adverse events net of medical savings $-11{,}039.68$; the late-treated share's $-6{,}035.35$ (subtracted). $\Delta C = 2{,}000 + 190{,}030.57 - 52{,}715.17 - 11{,}039.68 + 6{,}035.35 = 134{,}311.07$. Code: 0.356456 and 134,311.07. Match.

**Outputs.**
- Registry row `ped069` (rank 69); slot status `modeled`.
- Code output per child with a reported result (2024 USD): incremental QALY 0.356456; total cost 134,311.07; household cost 0.00; payer cost 134,311.07.
- Registry figures (2024 USD, λ = 100,000): person NMB `net_monetary_benefit` = 35,646; full-cost NMB `net_monetary_benefit_full_cost` = -98,665.
- Engine row `carrier_ped_ped069` (2019 USD, payer cost × f_p(2024) = 0.88396): person `nmb` = 35,650.00; `nmb_full_cost` = -83,075.64; `max_age` 1.5; priced: when the row fires, its `nmb` joins the decisions and the research-value sum, subject to `one_per_decision` and the additivity guard; decision key `ped_ped069`.
- Grade (`data/pediatric_registry/research_grade.json`): `DEVELOPMENTAL`; top drivers `a_u`, `w_vf`, `price_drug`; unsourced drivers `w_vf`; sign-crossing inputs `w_vf`.
- Largest one-way swings (`one_way`, full-cost NMB; break-evens in the stored, unrestated units): `a_u` 3.27 to 19.5: full-cost NMB -56,301 to -215,962; `w_vf` 0 to 1: full-cost NMB -98,665 to 6,733, break-even 0.936119; `price_drug` 510,000 to 1,000,000: full-cost NMB -44,414 to -122,600.
- PSA, 20,000 triangular draws (`psa_full_cost`): mean full-cost NMB -89,653, 95% interval -137,008 to -48,434, P(NMB > 0) 0.0; person perspective (`psa`): mean 45,666, P(> 0) 1.0.
- Value per newborn screened (NMB × yield 1.502e-06): person 0.0535, full cost -0.1482; full cost at the yield's low and high ends -0.0722 and -0.3734.
- Surfaces: see B.0.8 (the engine row's surfaces and ledger).
- Scenario "waiting permanently forfeits treatment effect" (`w_vf` = 1): $\Delta Q$ 1.4104, full-cost NMB +6,733. `price_drug` is the nominal 2017-2018 list price, deliberately not restated (`_revise_round3`).

<a id="b024"></a>
### Li-Fraumeni syndrome (TP53), childhood block only

**Decision:** confirmation, counseling, parental testing and Toronto-type surveillance from birth to 18 after a genomic result, against TP53 testing prompted by a cancer or by cascade testing. The engine row is the childhood decision only.

**Where:** `econ/research/pediatric_models.py` (`tp53_child`, which calls `tp53(p, adult_block=False)`; `_pv_years`; `TP53_BASE`; `_revise_tp53`; `_revise_round3` sets `MODELS["tp53"] = (tp53_child, ...)`). Reachability: tools only; frozen slot in production. `max_age` 1.0 (`SLOT_META["tp53"]`).

**Equations.** Symbols: $u = 1 -$ `usual_care_known`; $k$ `uptake_child`; $p_c$ `p_child_cancer`; $s_{adv}$ `adv_share_child`; $g$ `surv_gain_localized`; $\sigma$ `stage_shift`; $S(s, n) = \sum_{t=0}^{n-1} v^{s+t}$ (start of year, `_pv_years`).

$$
D_c = k\,u\,p_c\,s_{adv}\,g\,\sigma \quad\text{(childhood cancer deaths averted)}
$$

$$
\Delta Q = D_c\,S(a_{cd}, Y_c)\,u_s\,\phi \;-\; u\,\big[q_{anx} + k\,d_s\,S(0, 18)\big]
$$

with $a_{cd}$ `age_child_cancer_death`, $Y_c$ `years_lost_child_cancer_death`, $u_s$ `utility_survivor`, $\phi$ `future_cancer_life_factor`, $q_{anx}$ `result_anxiety_qaly`, $d_s$ `surveillance_disutility_year`.

$$
\Delta C = C_k + u\,k\,(c_{s} + f\,c_f)\,S(0, 18) - u\,k\,p_c\,s_{adv}\,\sigma\,(T_L - T_E)\,v^{a_{dx}} + u\,k\,p_c\,o\,T_E\,v^{a_{dx}}
$$

with $C_k$ = `confirm_test_cost` + `parent_test_cost` + `counselling_cost`, $c_s$ `surv_cost_0_17`, $f$ `fp_rate_year`, $c_f$ `fp_workup_cost`, $T_L$, $T_E$ `tx_late_child`, `tx_early_child`, $a_{dx}$ `age_child_cancer_dx`, $o$ `overdx_ratio`. With `adult_block=False` the adult terms are computed but multiplied out, so the fifteen adult parameters in `TP53_ADULT_ONLY` have no effect and carry no range.

| Symbol (code key) | Value | Tier | Price year (value in 2024 USD) | One-way range | PSA range | Source as the code cites it |
|---|---|---|---|---|---|---|
| `birth_yield` (not read by the function) | 0.0002235 | derived | none | none | none | [PMID 35043946](../SOURCES.md#pmid-35043946), [PMID 33767345](../SOURCES.md#pmid-33767345) |
| `usual_care_known` | 0.22 | proxy_published | none | 0.05 to 0.42 | 0.1 to 0.35 | [PMID 26014290](../SOURCES.md#pmid-26014290), [PMID 40840234](../SOURCES.md#pmid-40840234) |
| `uptake_child` | 0.66 | proxy_published | none | 0.45 to 0.95 | 0.5 to 0.85 | [PMID 27501770](../SOURCES.md#pmid-27501770), [PMID 23733769](../SOURCES.md#pmid-23733769), [PMID 42417139](../SOURCES.md#pmid-42417139) |
| `uptake_adult` (read; no effect at the base case) | 0.5 | assumption | none | none | none | [PMID 23733769](../SOURCES.md#pmid-23733769), [PMID 39530238](../SOURCES.md#pmid-39530238) |
| `adv_share_child` | 0.62 | derived | none | 0.45 to 0.7 | 0.55 to 0.68 | [PMID 35043946](../SOURCES.md#pmid-35043946), [PMID 33767345](../SOURCES.md#pmid-33767345) |
| `surv_gain_localized` | 0.359 | derived | none | 0.2 to 0.45 | 0.3 to 0.4 | [PMID 35043946](../SOURCES.md#pmid-35043946) |
| `stage_shift` | 0.53 | proxy_published | none | 0.25 to 1 | 0.35 to 0.8 | [PMID 30719841](../SOURCES.md#pmid-30719841), [PMID 35043946](../SOURCES.md#pmid-35043946), [PMID 27501770](../SOURCES.md#pmid-27501770), [PMID 36609372](../SOURCES.md#pmid-36609372), [PMID 35391548](../SOURCES.md#pmid-35391548) |
| `age_child_cancer_death` | 5 | assumption | none | 3 to 10 | 4 to 7 | [PMID 42586985](../SOURCES.md#pmid-42586985) |
| `years_lost_child_cancer_death` | 75 | assumption | none | 65 to 77 | 70 to 76 | [PMID 35043946](../SOURCES.md#pmid-35043946) |
| `adult_solid_share` (read; no effect at the base case) | 0.57 | derived | none | none | none | [PMID 37777824](../SOURCES.md#pmid-37777824) |
| `adult_effect_retained` (read; no effect at the base case) | 0.4 | assumption | none | none | none | [PMID 27501770](../SOURCES.md#pmid-27501770), [PMID 30719841](../SOURCES.md#pmid-30719841), [PMID 37777824](../SOURCES.md#pmid-37777824) |
| `early_share_adult_usual` (not read by the function) | 0.53 | proxy_published | none | none | none | [PMID 30719841](../SOURCES.md#pmid-30719841) |
| `p_child_cancer` | 0.0775 | derived | none | 0.03 to 0.155 | 0.04 to 0.13 | [PMID 35043946](../SOURCES.md#pmid-35043946), [PMID 33767345](../SOURCES.md#pmid-33767345), [PMID 42586985](../SOURCES.md#pmid-42586985), [PMID 27496084](../SOURCES.md#pmid-27496084) |
| `utility_survivor` | 0.77 | proxy_published | none | 0.6 to 0.85 | 0.7 to 0.82 | [PMID 27102402](../SOURCES.md#pmid-27102402), [PMID 34224073](../SOURCES.md#pmid-34224073) |
| `future_cancer_life_factor` | 0.8 | assumption | none | 0.5 to 1 | 0.6 to 0.95 | [PMID 30719841](../SOURCES.md#pmid-30719841), [PMID 27496084](../SOURCES.md#pmid-27496084) |
| `p_adult_cancer` (read; no effect at the base case) | 0.45 | proxy_published | none | none | none | [PMID 37777824](../SOURCES.md#pmid-37777824), [PMID 27496084](../SOURCES.md#pmid-27496084), [PMID 42607671](../SOURCES.md#pmid-42607671) |
| `case_fatality_adult_usual` (read; no effect at the base case) | 0.51 | proxy_published | none | none | none | [PMID 30719841](../SOURCES.md#pmid-30719841), [PMID 27501770](../SOURCES.md#pmid-27501770), [PMID 40840234](../SOURCES.md#pmid-40840234) |
| `rrr_adult` (read; no effect at the base case) | 0.686 | proxy_published | none | none | none | [PMID 30719841](../SOURCES.md#pmid-30719841), [PMID 27501770](../SOURCES.md#pmid-27501770) |
| `age_adult_cancer_death` (not read by the function) | 50 | assumption | none | none | none | [PMID 37777824](../SOURCES.md#pmid-37777824), [PMID 27496084](../SOURCES.md#pmid-27496084) |
| `years_lost_adult_cancer_death` (not read by the function) | 28 | assumption | none | none | none | [PMID 40059635](../SOURCES.md#pmid-40059635), [PMID 30719841](../SOURCES.md#pmid-30719841) |
| `age_child_cancer_dx` | 3 | derived | none | 1 to 8 | 2 to 5 | [PMID 42586985](../SOURCES.md#pmid-42586985) |
| `age_adult_cancer_dx` (read; no effect at the base case) | 40 | assumption | none | none | none | [PMID 37777824](../SOURCES.md#pmid-37777824), [PMID 27496084](../SOURCES.md#pmid-27496084) |
| `horizon_age` (read; no effect at the base case) | 80 | assumption | none | none | none | [PMID 30719841](../SOURCES.md#pmid-30719841) |
| `surv_cost_0_17` | 2,279 | published | 2015 (2,876.3) | 1,140 to 6,000 | 1,800 to 4,000 | [PMID 30719841](../SOURCES.md#pmid-30719841) |
| `surv_cost_18_30` (not read by the function) | 3,465 | published | 2015 (4,373.14) | none | none | [PMID 30719841](../SOURCES.md#pmid-30719841) |
| `surv_cost_31_plus` (not read by the function) | 2,316 | published | 2015 (2,923) | none | none | [PMID 30719841](../SOURCES.md#pmid-30719841) |
| `fp_rate_year` | 0.12 | proxy_published | none | 0.05 to 0.2 | 0.08 to 0.16 | [PMID 42417139](../SOURCES.md#pmid-42417139), [PMID 28772286](../SOURCES.md#pmid-28772286) |
| `fp_workup_cost` | 1,500 | assumption | none | 300 to 5,000 | 600 to 3,000 | [PMID 37428016](../SOURCES.md#pmid-37428016) |
| `confirm_test_cost` | 329.51 | published | 2026 | 329.51 to 800 | 329.51 to 700 | [PMID 29070607](../SOURCES.md#pmid-29070607) |
| `parent_test_cost` | 308 | published | 2026 | 308 to 700 | 308 to 600 | [PMID 20301488](../SOURCES.md#pmid-20301488), [PMID 29070607](../SOURCES.md#pmid-29070607) |
| `counselling_cost` | 177.36 | derived | 2026 | 150 to 1,000 | 177.36 to 700 | `web:repo-cms-rates-md` |
| `tx_early_child` | 71,872 | proxy_published | 2015 (90,708.9) | 35,936 to 143,745 | 50,000 to 110,000 | [PMID 30719841](../SOURCES.md#pmid-30719841), [PMID 21228314](../SOURCES.md#pmid-21228314) |
| `tx_late_child` | 149,680 | proxy_published | 2015 (188,909.55) | 74,840 to 299,360 | 100,000 to 220,000 | [PMID 30719841](../SOURCES.md#pmid-30719841), [PMID 21228314](../SOURCES.md#pmid-21228314), [PMID 28417587](../SOURCES.md#pmid-28417587) |
| `tx_early_adult` (not read by the function) | 46,209 | proxy_published | 2015 (58,319.89) | none | none | [PMID 30719841](../SOURCES.md#pmid-30719841), [PMID 21228314](../SOURCES.md#pmid-21228314) |
| `tx_late_adult` (not read by the function) | 120,369 | proxy_published | 2015 (151,916.45) | none | none | [PMID 30719841](../SOURCES.md#pmid-30719841), [PMID 21228314](../SOURCES.md#pmid-21228314) |
| `overdx_ratio` | 0.15 | assumption | none | 0 to 0.31 | 0.05 to 0.25 | [PMID 30719841](../SOURCES.md#pmid-30719841), [PMID 27501770](../SOURCES.md#pmid-27501770) |
| `result_anxiety_qaly` | 0.02 | assumption | none | 0 to 0.1 | 0.005 to 0.05 | [PMID 35740610](../SOURCES.md#pmid-35740610), [PMID 38348940](../SOURCES.md#pmid-38348940) |
| `surveillance_disutility_year` | 0.005 | assumption | none | 0 to 0.01 | 0.001 to 0.01 | [PMID 39530238](../SOURCES.md#pmid-39530238), [PMID 42303221](../SOURCES.md#pmid-42303221), [PMID 31719169](../SOURCES.md#pmid-31719169) |
| `test_cost_per_newborn` (not read by the function) | 5 | proxy_published | none | none | none | [PMID 35043946](../SOURCES.md#pmid-35043946), [PMID 33767345](../SOURCES.md#pmid-33767345), [PMID 42153368](../SOURCES.md#pmid-42153368) |
| `panel_cost_share_to_tp53` (not read by the function) | 0 | assumption | none | none | none | [PMID 33767345](../SOURCES.md#pmid-33767345) |

**Worked example.** $D_c = 0.66 \times 0.78 \times 0.0775 \times 0.62 \times 0.359 \times 0.53 = 0.0047070$; $S(5, 75) = 26.3897$ (the basis cross-checks 26.4 against PreEMPT's 25.8); child QALYs $0.0047070 \times 26.3897 \times 0.77 \times 0.8 = 0.076510$; harms $0.78 \times (0.02 + 0.66 \times 0.005 \times 14.1661) = 0.052064$; $\Delta Q = 0.024446$. Costs: confirmation 814.87; surveillance $0.78 \times 0.66 \times (2{,}876.30 + 0.12 \times 1{,}500) \times 14.1661 = 22{,}288.75$; treatment saved 1,178.18; over-diagnosis 496.79; $\Delta C = 22{,}422.23$. The 2015 costs are restated by 563.841/446.752. Code: 0.024446 and 22,422.23. Match.

**Outputs.**
- Registry row `ped011` (rank 11); slot status `modeled`.
- Code output per child with a reported result (2024 USD): incremental QALY 0.024446; total cost 22,422.23; household cost 0.00; payer cost 22,422.23.
- Registry figures (2024 USD, λ = 100,000): person NMB `net_monetary_benefit` = 2,445; full-cost NMB `net_monetary_benefit_full_cost` = -19,978.
- Engine row `carrier_ped_ped011` (2019 USD, payer cost × f_p(2024) = 0.88396): person `nmb` = 2,440.00; `nmb_full_cost` = -17,380.36; `max_age` 1.0; priced: when the row fires, its `nmb` joins the decisions and the research-value sum, subject to `one_per_decision` and the additivity guard; decision key `ped_ped011`.
- Grade (`data/pediatric_registry/research_grade.json`): `RESEARCH_GRADE_UNVALIDATED`; top drivers `surv_cost_0_17`, `p_child_cancer`, `uptake_child`; unsourced drivers none; sign-crossing inputs none.
- Largest one-way swings (`one_way`, full-cost NMB; break-evens in the stored, unrestated units): `surv_cost_0_17` 1,140 to 6,000: full-cost NMB -9,494 to -54,226; `p_child_cancer` 0.03 to 0.155: full-cost NMB -25,085 to -11,645; `uptake_child` 0.45 to 0.95: full-cost NMB -14,377 to -27,712.
- PSA, 20,000 triangular draws (`psa_full_cost`): mean full-cost NMB -24,735, 95% interval -37,837 to -13,971, P(NMB > 0) 0.0; person perspective (`psa`): mean 2,278, P(> 0) 0.773.
- Value per newborn screened (NMB × yield 0.0002235): person 0.5464, full cost -4.465; full cost at the yield's low and high ends -1.9139 and -6.6965.
- Surfaces: see B.0.8 (the engine row's surfaces and ledger).

<a id="b025"></a>
### Gorlin syndrome (PTCH1 and SUFU, modeled apart)

**Decision:** gene-specific care after a genomic result (SUFU: brain MRI every 3-4 months to 3 and every 6 months to 5, skin review from 20, radiotherapy avoidance; PTCH1: skin review from 10, orthopantogram from 8, sun protection), against phenotype- or family-history-led diagnosis. The engine prices SUFU; PTCH1 is held (`gene_not_wired`).

**Where:** `econ/research/pediatric_models.py` (`gorlin`, `gorlin_by_gene`, `_gorlin_ptch1`, `_gorlin_sufu`, `_gl_unknown_only`, `_gl_pmb_*`, `_gl_pbcc_ptch1`, `_ann`, `GORLIN_BASE`, `_revise_gorlin`, `YIELD_PARAMS["gorlin"]`). Reachability: tools only; frozen slots in production (`carrier_ped_ped066_sufu` priced, `carrier_ped_ped066_ptch1` held).

**Equations.** Penetrances are paired with the yield (population mode): $p_{mb}^{P} = \min(\text{p\_mb\_ptch1\_family},\ I^{P}_{mb}/y_P)$, $p_{bcc}^{P} = \min(\text{p\_bcc\_ptch1\_clinical},\ I^{P}_{clin}/y_P)$, $p_{mb}^{S} = \min(\text{p\_mb\_sufu\_family},\ I^{S}_{mb}/y_S)$, with $I$ the per-birth incidences and $y$ the yields. $B = A(H - a_b,\ a_b)$ is the PV of the BCC years ($a_b$ `bcc_start_age`, $H$ `horizon`).

PTCH1, per carrier before the known-family share:

$$
Q_P = p^{P}_{mb}\,r\,L_{rt} + p^{P}_{bcc}\,d_b\,B\,e + q_j
$$

$$
C_P = c_d\,A(\max(a_{ud} - a_{dP}, 0),\,a_{dP}) + c_j\,A(\max(a_j - 8, 0),\,8) - p^{P}_{bcc}\,n_P\,c_b\,\frac{B}{H - a_b}\,e
$$

SUFU:

$$
Q_S = p^{S}_{mb}\,m\,\sigma\,\Delta_{os}\,L_{mb} + p^{S}_{mb}\,s_5\,d_{mb}\,\rho_m\,A(H-5, 5) + p^{S}_{mb}\,r\,L_{rt} + p_{bS}\,d_b\,B\,e_S - n_{mri}\,p_{sed}\,h_{sed}
$$

$$
C_S = n_{mri}\big[c_u + p_{sed}(c_{sd} - c_u)\big]v^{2.5} - p^{S}_{mb}\,m\,\sigma\,\Delta c\,v^{1.5} + c_d\,A(\max(a_{ud} - a_{dS}, 0),\,a_{dS}) - p_{bS}\,n_S\,c_b\,\frac{B}{H - a_b}\,e_S
$$

Only a child not known through an affected parent gains (`_gl_unknown_only`): $q = (1 - k)\,Q$, $c = (1 - k)\,C + C_c$ with $k$ `share_known_family`. The row is the yield-weighted mean, $w = y_P/(y_P + y_S)$.

Symbols: $r$ `p_rt_avoidable_per_mb`; $L_{rt}$ `qaly_loss_rt_exposure`; $d_b$ `bcc_disutility_per_year`; $e$, $e_S$ `bcc_early_effect`, `bcc_early_effect_sufu`; $q_j$ `jaw_qaly_gain`; $c_d$ `derm_visit_cost`; $a_{ud}$ `usual_derm_start_age`; $a_{dP}$, $a_{dS}$ `derm_start_age_ptch1`, `derm_start_age_sufu`; $c_j$ `dental_cost_per_year`; $a_j$ `usual_jaw_age`; $n_P$, $n_S$ `bcc_count_ptch1`, `bcc_count_sufu`; $c_b$ `cost_per_bcc`; $m$ `p_mplus_sufu`; $\sigma$ `shift_to_localised`; $\Delta_{os}$ `os_gap_localised_vs_metastatic`; $L_{mb}$ `qaly_loss_mb_death`; $s_5$ `mb_survival_5y_sufu`; $d_{mb}$ `mb_survivor_disutility`; $\rho_m$ `morbidity_reduction_earlier_detection`; $p_{bS}$ `p_bcc_sufu`; $n_{mri}$ `mri_count`; $p_{sed}$ `p_sedation`; $h_{sed}$ `sedation_harm_qaly`; $c_u$, $c_{sd}$ `mri_cost_unsedated`, `mri_cost_sedated`; $\Delta c$ `cost_late_minus_early`; $C_c$ `counselling_cost`.

| Symbol (code key) | Value | Tier | Price year (value in 2024 USD) | One-way range | PSA range | Source as the code cites it |
|---|---|---|---|---|---|---|
| `yield_ptch1` | 5.447e-05 | derived | none | 1.86e-05 to 0.000433 | 2.5e-05 to 0.0002 | [PMID 20082463](../SOURCES.md#pmid-20082463), [PMID 33860896](../SOURCES.md#pmid-33860896), [PMID 42586985](../SOURCES.md#pmid-42586985) |
| `yield_sufu` | 2.416e-05 | published | none | 1.25e-05 to 8.7e-05 | 1.5e-05 to 6e-05 | [PMID 33860896](../SOURCES.md#pmid-33860896), [PMID 42586985](../SOURCES.md#pmid-42586985) |
| `p_mb_sufu_family` (read; no effect at the base case) | 0.133 | published | none | 0.06 to 0.33 | 0.07 to 0.25 | [PMID 35768194](../SOURCES.md#pmid-35768194), [PMID 20301330](../SOURCES.md#pmid-20301330) |
| `mb_incidence_sufu_per_birth` | 1.663e-06 | derived | none | 1e-06 to 3.5e-06 | 1.2e-06 to 2.6e-06 | [PMID 33860896](../SOURCES.md#pmid-33860896), [PMID 42586985](../SOURCES.md#pmid-42586985) |
| `p_mb_ptch1_family` | 0.017 | published | none | 0.0037 to 0.05 | 0.004 to 0.025 | [PMID 25403219](../SOURCES.md#pmid-25403219) |
| `mb_incidence_ptch1_per_birth` (read; no effect at the base case) | 1.1e-06 | derived | none | 3e-07 to 3e-06 | 5e-07 to 2e-06 | [PMID 33860896](../SOURCES.md#pmid-33860896), [PMID 42586985](../SOURCES.md#pmid-42586985) |
| `clin_incidence_ptch1` (read; no effect at the base case) | 4.64e-05 | derived | none | 2e-05 to 9e-05 | 3e-05 to 7e-05 | [PMID 20082463](../SOURCES.md#pmid-20082463), [PMID 33860896](../SOURCES.md#pmid-33860896) |
| `p_bcc_ptch1_clinical` | 0.8 | published | none | 0.5 to 0.9 | 0.65 to 0.88 | [PMID 33860896](../SOURCES.md#pmid-33860896), [PMID 9096761](../SOURCES.md#pmid-9096761) |
| `p_bcc_sufu` | 0.285 | published | none | 0.13 to 0.41 | 0.15 to 0.4 | [PMID 35768194](../SOURCES.md#pmid-35768194) |
| `p_mplus_sufu` | 0.0909 | derived | none | 0 to 0.3 | 0.03 to 0.2 | [PMID 29186568](../SOURCES.md#pmid-29186568) |
| `os_gap_localised_vs_metastatic` | 0.25 | proxy_published | none | 0.08 to 0.4 | 0.08 to 0.35 | [PMID 32304218](../SOURCES.md#pmid-32304218) |
| `shift_to_localised` | 0.5 | assumption | none | 0 to 1 | 0.1 to 0.9 | [PMID 35768194](../SOURCES.md#pmid-35768194) |
| `p_rt_avoidable_per_mb` | 0.045 | derived | none | 0 to 0.25 | 0.01 to 0.15 | [PMID 29186568](../SOURCES.md#pmid-29186568), [PMID 34888241](../SOURCES.md#pmid-34888241) |
| `qaly_loss_rt_exposure` | 2 | assumption | none | 0.5 to 6 | 0.8 to 4.5 | [PMID 1931625](../SOURCES.md#pmid-1931625), [PMID 34224073](../SOURCES.md#pmid-34224073) |
| `qaly_loss_mb_death` | 28 | assumption | none | 20 to 32 | 22 to 31 | [PMID 35768194](../SOURCES.md#pmid-35768194) |
| `mb_survivor_disutility` | 0.188 | proxy_published | none | 0.14 to 0.237 | 0.14 to 0.237 | [PMID 34224073](../SOURCES.md#pmid-34224073) |
| `morbidity_reduction_earlier_detection` | 0.05 | assumption | none | 0 to 0.25 | 0 to 0.15 | [PMID 29186568](../SOURCES.md#pmid-29186568), [PMID 21636711](../SOURCES.md#pmid-21636711) |
| `mb_survival_5y_sufu` | 0.76 | published | none | none | none | [PMID 35768194](../SOURCES.md#pmid-35768194) |
| `bcc_disutility_per_year` | 0.03 | assumption | none | 0 to 0.08 | 0 to 0.07 | [PMID 23621505](../SOURCES.md#pmid-23621505), [PMID 28328109](../SOURCES.md#pmid-28328109), [PMID 21342158](../SOURCES.md#pmid-21342158), [PMID 29150868](../SOURCES.md#pmid-29150868) |
| `bcc_early_effect` | 0.15 | assumption | none | 0 to 0.4 | 0 to 0.3 | [PMID 27838224](../SOURCES.md#pmid-27838224), [PMID 10475183](../SOURCES.md#pmid-10475183) |
| `bcc_count_ptch1` | 17.5 | published | none | 8 to 207 | 8 to 100 | [PMID 28328109](../SOURCES.md#pmid-28328109), [PMID 9096761](../SOURCES.md#pmid-9096761), [PMID 27054559](../SOURCES.md#pmid-27054559) |
| `bcc_count_sufu` | 5 | assumption | none | 1 to 17.5 | 1 to 12 | [PMID 35768194](../SOURCES.md#pmid-35768194) |
| `bcc_start_age` | 20 | assumption | none | none | none | [PMID 9096761](../SOURCES.md#pmid-9096761), [PMID 27054559](../SOURCES.md#pmid-27054559), [PMID 33860896](../SOURCES.md#pmid-33860896) |
| `cost_per_bcc` | 1,222 | published | 2007 (1,962.7) | 463 to 2,085 | 463 to 2,085 | [PMID 22145798](../SOURCES.md#pmid-22145798) |
| `derm_start_age_ptch1` | 10 | published | none | none | none | [PMID 33860896](../SOURCES.md#pmid-33860896) |
| `derm_start_age_sufu` | 20 | published | none | none | none | [PMID 33860896](../SOURCES.md#pmid-33860896) |
| `usual_derm_start_age` | 25 | assumption | none | none | none | [PMID 9096761](../SOURCES.md#pmid-9096761), [PMID 27054559](../SOURCES.md#pmid-27054559) |
| `derm_visit_cost` | 95.19 | derived | 2026 | 75 to 300 | 95.19 to 135.61 | `web:cms-clfs-2026`, `web:cms-pfs-2026-rvu` |
| `mri_count` | 14 | derived | none | 12 to 17 | 12 to 16 | [PMID 33860896](../SOURCES.md#pmid-33860896), [PMID 35768194](../SOURCES.md#pmid-35768194) |
| `mri_cost_sedated` | 842 | published | none | 775 to 2,500 | 775 to 1,800 | [PMID 36541593](../SOURCES.md#pmid-36541593) |
| `mri_cost_unsedated` | 262 | published | none | 240 to 800 | 240 to 600 | [PMID 36541593](../SOURCES.md#pmid-36541593) |
| `p_sedation` | 0.6 | assumption | none | 0.3 to 1 | 0.35 to 0.95 | [PMID 28325486](../SOURCES.md#pmid-28325486), [PMID 32783551](../SOURCES.md#pmid-32783551) |
| `sedation_harm_qaly` | 0.0001 | assumption | none | none | none | none named |
| `cost_late_minus_early` | 77,808 | proxy_published | 2015 (98,200.66) | 20,000 to 150,000 | 30,000 to 130,000 | [PMID 21228314](../SOURCES.md#pmid-21228314), [PMID 30719841](../SOURCES.md#pmid-30719841) |
| `counselling_cost` | 362.56 | derived | 2026 | 177.36 to 1,500 | 177.36 to 500 | `web:cms-clfs-2026`, `web:cms-pfs-2026-rvu` |
| `jaw_qaly_gain` | 0.01 | assumption | none | 0 to 0.05 | 0 to 0.03 | [PMID 33860896](../SOURCES.md#pmid-33860896) |
| `dental_cost_per_year` | 50.5 | proxy_published | 2023 (51.8572) | 50.5 to 74.5 | 50.5 to 74.5 | `web:scdhhs-dental-2023` |
| `usual_jaw_age` | 16 | derived | none | none | none | [PMID 27054559](../SOURCES.md#pmid-27054559), [PMID 9096761](../SOURCES.md#pmid-9096761) |
| `horizon` | 80 | assumption | none | none | none | none named |
| `uptake` (not read by the function) | 0.72 | proxy_published | none | none | none | [PMID 39446378](../SOURCES.md#pmid-39446378) |
| `sens_short_variant` (not read by the function) | 0.9 | derived | none | none | none | [PMID 16909134](../SOURCES.md#pmid-16909134), [PMID 22508808](../SOURCES.md#pmid-22508808), [PMID 25403219](../SOURCES.md#pmid-25403219) |
| `share_known_family` | 0.5 | assumption | none | 0 to 0.74 | 0.2 to 0.74 | [PMID 33860896](../SOURCES.md#pmid-33860896), [PMID 20082463](../SOURCES.md#pmid-20082463), [PMID 35768194](../SOURCES.md#pmid-35768194) |
| `bcc_early_effect_sufu` | 0.05 | assumption | none | 0 to 0.3 | 0 to 0.15 | [PMID 9096761](../SOURCES.md#pmid-9096761), [PMID 27054559](../SOURCES.md#pmid-27054559), [PMID 35768194](../SOURCES.md#pmid-35768194) |

**Worked example.** Paired penetrances: $p^{P}_{mb} = \min(0.017,\ 1.1\times10^{-6}/5.4466\times10^{-5} = 0.0202) = 0.017$; $p^{P}_{bcc} = \min(0.8,\ 0.852) = 0.8$; $p^{S}_{mb} = \min(0.133,\ 0.06883) = 0.06883$ (so `p_mb_sufu_family`, `clin_incidence_ptch1` and `mb_incidence_ptch1_per_birth` do not bind). $B = 15.3233$. Per gene after the known-family share 0.5: PTCH1 $q$ 0.033347, $c$ 402.71; SUFU $q$ 0.023201, $c$ 4,284.28 (MRI 7,931.67 before the share). $w = 0.6927$; row $\Delta Q = 0.030230$, $\Delta C = 1{,}595.36$. Code: identical per gene and for the row. Match.

**Outputs.**
- Registry row `ped066` (rank 66); slot status `modeled`.
- Code output per child with a reported result (2024 USD): incremental QALY 0.030230; total cost 1,595.36; household cost 0.00; payer cost 1,595.36.
- Registry figures (2024 USD, λ = 100,000): person NMB `net_monetary_benefit` = 3,023; full-cost NMB `net_monetary_benefit_full_cost` = 1,428.
- Engine row `carrier_ped_ped066_sufu` (2019 USD, payer cost × f_p(2024) = 0.88396): person `nmb` = 2,320.00; `nmb_full_cost` = -1,467.13; `max_age` 2.5; priced: when the row fires, its `nmb` joins the decisions and the research-value sum, subject to `one_per_decision` and the additivity guard; decision key `ped_ped066_sufu`.
- Engine row `carrier_ped_ped066_ptch1` (2019 USD, payer cost × f_p(2024) = 0.88396): person `nmb` = 3,330.00; `nmb_full_cost` = 2,974.02; `max_age` 2.5; held (shown by `held_rows` only, never summed); decision key `ped_ped066_ptch1`.
- Grade (`data/pediatric_registry/research_grade.json`): `DEVELOPMENTAL`; top drivers `bcc_early_effect`, `bcc_disutility_per_year`, `bcc_count_ptch1`, `yield_sufu`, `mri_cost_sedated`, `yield_ptch1`; unsourced drivers `bcc_early_effect`, `bcc_disutility_per_year`; sign-crossing inputs `bcc_early_effect`, `bcc_disutility_per_year`, `yield_sufu`, `mri_cost_sedated`, `yield_ptch1`.
- Largest one-way swings (`one_way`, full-cost NMB; break-evens in the stored, unrestated units): `bcc_early_effect` 0 to 0.4: full-cost NMB -848 to 5,220, break-even 0.055886; `bcc_disutility_per_year` 0 to 0.08: full-cost NMB -584 to 4,780, break-even 0.008707; `bcc_count_ptch1` 8 to 207: full-cost NMB 1,230 to 5,376.
- PSA, 20,000 triangular draws (`psa_full_cost`): mean full-cost NMB 1,026, 95% interval -1,515 to 4,920, P(NMB > 0) 0.73; person perspective (`psa`): mean 2,825, P(> 0) 1.0.
- Value per newborn screened (NMB × yield 7.862e-05): person 0.2377, full cost 0.1122; full cost at the yield's low and high ends 0.0638 and -0.5688.
- Surfaces: see B.0.8 (the engine row's surfaces and ledger).
- The top-line figure is a reporting average that no row prices (`top_line_note`).

<a id="b026"></a>
### Marfan syndrome (FBN1)

**Decision:** guideline care after an FBN1 result (annual echocardiography, beta-blocker or ARB, prophylactic root replacement at size thresholds), against diagnosis through family history, Ghent phenotype or echocardiography at the usual age (median 19 years in Denmark).

**Where:** `econ/research/pediatric_models.py` (`marfan`, `_disc`, `MARFAN_BASE`, `RANGES["marfan"]`, `PSA_RANGES["marfan"]`). Reachability: tools only; frozen slot in production. Exclusion tokens for acromicric, geleophysic and stiff-skin disorders.

**Equations.** Symbols: $LE$ `life_expectancy`; $a_e$ `event_age`; $u_b$ `utility_baseline`; $d_p$ `post_dissection_decrement`; $f_m$ `manifest_fraction`; $p_d$ `dissection_prediagnosis`; $\rho$ `residual_dissection`; $h$ `adherence`; $\pi$ `ppv`; $f$ `case_fatality`; $m_e$ `elective_mortality`; $q_h$ `screening_qaly_harm`; $V$ `visits_per_year`; $c_e$, $c_v$ `echo_cost`, `clinic_visit_cost`; $a_U$ `usual_dx_age`; $c_g$ `drug_cost_year`; $c_E$, $c_L$ `cost_emergency`, `cost_elective`; $k$ `share_known_family`; $C_c$ `counselling_cost`.

$$
Q_D = u_b\,a(LE - a_e)\,v^{a_e}, \qquad Q_S = d_p\,a(LE - a_e)\,v^{a_e}, \qquad N = f_m\,p_d\,(1 - \rho)\,h\,\pi
$$

$$
\Delta Q = N\,\big[f\,Q_D + (1 - f)\,Q_S - m_e\,Q_D\big] - q_h
$$

$$
\Delta C = C_c + (1 - k)\Big[h\,V(c_e + c_v)\big((1 - f_m)\,a(LE) + f_m\,a(a_U)\big) + f_m\,h\,c_g\,a(a_U)\Big] - N\,(c_E - c_L)\,v^{a_e}
$$

Only the surveillance and drug costs are scaled by the unknown share $(1-k)$; the benefit is not, because the pre-diagnosis dissection rate already averages over family-screened patients.

| Symbol (code key) | Value | Tier | Price year (value in 2024 USD) | One-way range | PSA range | Source as the code cites it |
|---|---|---|---|---|---|---|
| `manifest_fraction` | 0.34 | published | none | 0.15 to 0.6 | 0.25 to 0.5 | [PMID 32989268](../SOURCES.md#pmid-32989268), [PMID 41277540](../SOURCES.md#pmid-41277540) |
| `dissection_prediagnosis` | 0.1528 | derived | none | 0.072 to 0.286 | 0.1 to 0.215 | [PMID 27550511](../SOURCES.md#pmid-27550511), [PMID 30149886](../SOURCES.md#pmid-30149886) |
| `residual_dissection` | 0.25 | assumption | none | 0.09 to 0.46 | 0.14 to 0.36 | [PMID 22133496](../SOURCES.md#pmid-22133496), [PMID 27550511](../SOURCES.md#pmid-27550511), [PMID 42423277](../SOURCES.md#pmid-42423277), [PMID 37930285](../SOURCES.md#pmid-37930285) |
| `adherence` | 0.68 | proxy_published | none | 0.4 to 1 | 0.5 to 0.85 | [PMID 30393980](../SOURCES.md#pmid-30393980) |
| `ppv` | 0.99 | assumption | none | 0.6 to 1 | 0.95 to 1 | [PMID 32989268](../SOURCES.md#pmid-32989268), [PMID 36007526](../SOURCES.md#pmid-36007526), [PMID 25812041](../SOURCES.md#pmid-25812041) |
| `case_fatality` | 0.377 | derived | none | 0.296 to 0.458 | 0.296 to 0.458 | [PMID 29270375](../SOURCES.md#pmid-29270375), [PMID 38938331](../SOURCES.md#pmid-38938331), [PMID 34446289](../SOURCES.md#pmid-34446289), [PMID 23599348](../SOURCES.md#pmid-23599348) |
| `elective_mortality` | 0.04 | published | none | 0.02 to 0.08 | 0.02 to 0.07 | [PMID 37554715](../SOURCES.md#pmid-37554715), [PMID 30287287](../SOURCES.md#pmid-30287287) |
| `event_age` | 43 | derived | none | 35 to 50 | 38 to 48 | [PMID 34446289](../SOURCES.md#pmid-34446289), [PMID 27550511](../SOURCES.md#pmid-27550511), [PMID 32423364](../SOURCES.md#pmid-32423364) |
| `life_expectancy` | 78.4 | published | none | none | none | [PMID 41661677](../SOURCES.md#pmid-41661677), [PMID 30393980](../SOURCES.md#pmid-30393980) |
| `utility_baseline` | 0.87 | proxy_published | none | 0.72 to 1 | 0.78 to 0.95 | [PMID 33968637](../SOURCES.md#pmid-33968637) |
| `post_dissection_decrement` | 0.05 | assumption | none | 0 to 0.15 | 0.01 to 0.1 | [PMID 39997512](../SOURCES.md#pmid-39997512), [PMID 29474555](../SOURCES.md#pmid-29474555), [PMID 22104675](../SOURCES.md#pmid-22104675), [PMID 33968637](../SOURCES.md#pmid-33968637) |
| `screening_qaly_harm` | 0.005 | assumption | none | 0 to 0.05 | 0 to 0.02 | [PMID 30270167](../SOURCES.md#pmid-30270167), [PMID 18762606](../SOURCES.md#pmid-18762606), [PMID 34424265](../SOURCES.md#pmid-34424265) |
| `visits_per_year` | 1 | proxy_published | none | 0.33 to 1 | 0.5 to 1 | [PMID 36322642](../SOURCES.md#pmid-36322642) |
| `echo_cost` | 196.73 | derived | 2026 | 66.89 to 690.55 | 100 to 350 | `web:cms-clfs-2026`, `web:cms-pfs-2026-rvu` |
| `clinic_visit_cost` | 135.61 | derived | 2026 | 0 to 300 | 50 to 250 | `web:cms-clfs-2026`, `web:cms-pfs-2026-rvu` |
| `usual_dx_age` | 19 | published | none | 5 to 30 | 10 to 25 | [PMID 26631233](../SOURCES.md#pmid-26631233) |
| `drug_cost_year` | 100 | assumption | 2026 | 10 to 600 | 20 to 300 | [PMID 36049495](../SOURCES.md#pmid-36049495) |
| `counselling_cost` | 910.32 | derived | 2026 | 177.36 to 4,000 | 177.36 to 910.32 | `web:cms-clfs-2026`, `web:cms-pfs-2026-rvu` |
| `cost_emergency` | 85,000 | proxy_published | 2024 | 60,000 to 150,000 | 70,000 to 120,000 | [PMID 34331934](../SOURCES.md#pmid-34331934) |
| `cost_elective` | 55,000 | proxy_published | 2024 | 40,000 to 100,000 | 45,000 to 80,000 | [PMID 32423364](../SOURCES.md#pmid-32423364) |
| `assay_sensitivity` (not read by the function) | 0.86 | proxy_published | none | none | none | [PMID 21542060](../SOURCES.md#pmid-21542060), [PMID 24501682](../SOURCES.md#pmid-24501682), [PMID 33059708](../SOURCES.md#pmid-33059708) |
| `uptake` (not read by the function) | 0.72 | proxy_published | none | none | none | [PMID 39446378](../SOURCES.md#pmid-39446378), [PMID 30209271](../SOURCES.md#pmid-30209271) |
| `programme_cost_per_newborn_gbp` (not read by the function) | 1,208 | proxy_published | none | none | none | [PMID 42153368](../SOURCES.md#pmid-42153368) |
| `share_known_family` | 0.163 | derived | none | 0.095 to 0.295 | 0.095 to 0.295 | [PMID 20301510](../SOURCES.md#pmid-20301510), [PMID 32989268](../SOURCES.md#pmid-32989268), [PMID 26631233](../SOURCES.md#pmid-26631233), [PMID 41277540](../SOURCES.md#pmid-41277540) |

**Worked example.** $Q_D = 0.87 \times a(35.4) \times v^{43} = 5.2784$; $N = 0.34 \times 0.1528 \times 0.75 \times 0.68 \times 0.99 = 0.026231$; per dissection converted $0.377 \times 5.2784 + 0.623 \times 0.30336 - 0.04 \times 5.2784 = 1.9678$; $\Delta Q = 0.026231 \times 1.9678 - 0.005 = 0.046617$. Surveillance 5,582.54, drug 331.17, offset 220.76; $\Delta C = 910.32 + 0.837 \times 5{,}913.71 - 220.76 = 5{,}639.33$. Code: 0.046617 and 5,639.33. Match.

**Outputs.**
- Registry row `ped017` (rank 17); slot status `modeled`.
- Code output per child with a reported result (2024 USD): incremental QALY 0.046617; total cost 5,639.33; household cost 0.00; payer cost 5,639.33.
- Registry figures (2024 USD, λ = 100,000): person NMB `net_monetary_benefit` = 4,662; full-cost NMB `net_monetary_benefit_full_cost` = -978.
- Engine row `carrier_ped_ped017` (2019 USD, payer cost × f_p(2024) = 0.88396): person `nmb` = 4,660.00; `nmb_full_cost` = -324.94; `max_age` 18.0; priced: when the row fires, its `nmb` joins the decisions and the research-value sum, subject to `one_per_decision` and the additivity guard; decision key `ped_ped017`.
- Grade (`data/pediatric_registry/research_grade.json`): `DEVELOPMENTAL`; top drivers `echo_cost`, `manifest_fraction`, `dissection_prediagnosis`, `clinic_visit_cost`, `event_age`, `visits_per_year`, `residual_dissection`, `case_fatality`, `post_dissection_decrement`; unsourced drivers `residual_dissection`, `post_dissection_decrement`; sign-crossing inputs `echo_cost`, `manifest_fraction`, `dissection_prediagnosis`, `clinic_visit_cost`, `event_age`, `visits_per_year`, `residual_dissection`, `case_fatality`, `post_dissection_decrement`.
- Largest one-way swings (`one_way`, full-cost NMB; break-evens in the stored, unrestated units): `echo_cost` 66.89 to 690.55: full-cost NMB 848 to -7,921, break-even 127.196; `manifest_fraction` 0.15 to 0.6: full-cost NMB -4,396 to 3,700, break-even 0.394343; `dissection_prediagnosis` 0.072 to 0.286: full-cost NMB -3,824 to 3,714, break-even 0.180553.
- PSA, 20,000 triangular draws (`psa_full_cost`): mean full-cost NMB -110, 95% interval -3,593 to 3,865, P(NMB > 0) 0.455; person perspective (`psa`): mean 4,698, P(> 0) 1.0.
- Value per newborn screened (NMB × yield 0.0004416): person 2.0585, full cost -0.4317; full cost at the yield's low and high ends -0.1835 and -1.3618.
- Surfaces: see B.0.8 (the engine row's surfaces and ledger).

<a id="b027"></a>
### Aromatic L-amino acid decarboxylase deficiency (DDC; eladocagene exuparvovec)

**Decision:** a newborn result, biochemical confirmation and gene therapy by bilateral putaminal infusion at about 16-18 months, against symptom-led diagnosis with gene therapy at a mean 3.8 years if diagnosed, accepted and alive. Never headlined (`NOT_HEADLINED`).

**Where:** `econ/research/pediatric_models.py` (`aadc`, `_aadc_path`, `_aadc_pv`, `AADC_BASE`, `RANGES["aadc"]`, `PSA_RANGES["aadc"]`). Reachability: tools only; frozen slot in production.

**Equations.** Continuous time with constant mortality hazards and discounting $e^{-rt}$ ($r$ = `disc`). The building block is the discounted integral of a flow $x$ from $t_0$ to $t_1$ for a cohort alive with probability $s_0$ at $t_0$ under hazard $h$:

$$
I(x; t_0, t_1, h, s_0) = x\,s_0\,e^{-r t_0}\,\frac{1 - e^{-(r + h)(t_1 - t_0)}}{r + h}
$$

Utilities blend US and UK valuations by $w$ = `w_uk` (0 at base): $u_B = (1-w)u_{bsc} + w\,u_{bsc,uk}$, likewise $u_T$ and the cap $u_{cap}$; caregiver disutility enters with weight `w_care` (0). Untreated: $Q_B = I(u_B; 0, H, h_u, 1)$, $C_B = I(c_B; 0, H, h_u, 1)$. Treated at age $a$ with lag $\ell$, $s_a = e^{-h_u a}$, $s_\ell = s_a e^{-h_t \ell}$, and treated utility $u_t(a) = \min\big(u_{cap},\ u_B + \max(0,\ (u_T - u_B)(1 + k(a_{ref} - a)))\big)$:

$$
Q(a) = I(u_B; 0, a, h_u, 1) + I(u_B; a, a+\ell, h_t, s_a) + I(u_t; a+\ell, H, h_t, s_\ell) - L_{ae}\,s_a\,e^{-ra}
$$

$$
C(a) = I(c_B; 0, a, h_u, 1) + I(c_B; a, a+\ell, h_t, s_a) + I(c_B f_c; a+\ell, H, h_t, s_\ell) + (P + c_{adm} + c_{ae})\,s_a\,e^{-ra}
$$

With $e_l$ = `p_confirm` × `p_ind`, $p_s$ = `p_accept` and $p_u$ = `p_dx` × `p_accept`:

$$
\Delta Q = e_l\big[p_s(Q(a_s) - Q_B) - p_u(Q(a_u) - Q_B)\big] - L_{anx}
$$

$$
\Delta C = e_l\big[p_s(C(a_s) - C_B) - p_u(C(a_u) - C_B)\big] + C_w - e_l\,\text{p\_dx}\,C_o
$$

Symbols: $h_u$, $h_t$ `h_u`, `h_t`; $k$ `k_age`; $a_{ref}$ `a_ref`; $\ell$ `lag`; $f_c$ `f_c_treat`; $c_B$ `c_bsc_year`; $P$ `price_drug`; $c_{adm}$ `c_admin`; $c_{ae}$ `c_ae`; $L_{ae}$ `ae_qaly_loss`; $L_{anx}$ `anxiety_qaly_loss`; $C_w$ `c_workup`; $C_o$ `c_odyssey`; $H$ `horizon`.

| Symbol (code key) | Value | Tier | Price year (value in 2024 USD) | One-way range | PSA range | Source as the code cites it |
|---|---|---|---|---|---|---|
| `disc` | 0.03 | published | none | none | none | [PMID 40991122](../SOURCES.md#pmid-40991122) |
| `horizon` | 80 | assumption | none | none | none | [PMID 40991122](../SOURCES.md#pmid-40991122), [PMID 37803205](../SOURCES.md#pmid-37803205) |
| `p_confirm` | 0.9 | assumption | none | 0.7 to 0.99 | 0.8 to 0.97 | [PMID 42563827](../SOURCES.md#pmid-42563827) |
| `p_ind` | 0.8 | assumption | none | 0.55 to 0.95 | 0.65 to 0.92 | [PMID 37701332](../SOURCES.md#pmid-37701332), [PMID 32369189](../SOURCES.md#pmid-32369189) |
| `p_accept` | 0.8125 | proxy_published | none | 0.6 to 0.95 | 0.65 to 0.92 | [PMID 41724580](../SOURCES.md#pmid-41724580) |
| `p_dx` | 0.56 | proxy_published | none | 0.25 to 0.9 | 0.35 to 0.75 | [PMID 37701332](../SOURCES.md#pmid-37701332) |
| `a_s` | 1.5 | assumption | none | 1.33 to 2.5 | 1.33 to 2 | [PMID 41724580](../SOURCES.md#pmid-41724580), [PMID 40072415](../SOURCES.md#pmid-40072415) |
| `a_u` | 3.8 | proxy_published | none | 2 to 6 | 2.5 to 5.5 | [PMID 37803205](../SOURCES.md#pmid-37803205), [PMID 37701332](../SOURCES.md#pmid-37701332) |
| `h_u` | 0.0447 | proxy_published | none | 0.03 to 0.1 | 0.03 to 0.08 | [PMID 37803205](../SOURCES.md#pmid-37803205), [PMID 37701332](../SOURCES.md#pmid-37701332) |
| `h_t` | 0.0173 | proxy_published | none | 0.01 to 0.03 | 0.01 to 0.025 | [PMID 37803205](../SOURCES.md#pmid-37803205), [PMID 40991122](../SOURCES.md#pmid-40991122), [PMID 34763085](../SOURCES.md#pmid-34763085) |
| `u_bsc` | -0.232 | derived | none | -0.356 to -0.13 | -0.33 to -0.13 | [PMID 40991122](../SOURCES.md#pmid-40991122), [PMID 39849575](../SOURCES.md#pmid-39849575), [PMID 34897562](../SOURCES.md#pmid-34897562) |
| `u_treat` | 0.597 | derived | none | 0.5 to 0.68 | 0.52 to 0.67 | [PMID 40991122](../SOURCES.md#pmid-40991122), [PMID 39849575](../SOURCES.md#pmid-39849575), [PMID 34897562](../SOURCES.md#pmid-34897562), [PMID 34763085](../SOURCES.md#pmid-34763085) |
| `u_bsc_uk` (read; no effect at the base case) | 0.496 | derived | none | none | none | [PMID 34897562](../SOURCES.md#pmid-34897562), [PMID 40991122](../SOURCES.md#pmid-40991122) |
| `u_treat_uk` (read; no effect at the base case) | 0.676 | derived | none | none | none | [PMID 34897562](../SOURCES.md#pmid-34897562), [PMID 40991122](../SOURCES.md#pmid-40991122) |
| `u_cap_uk` (read; no effect at the base case) | 0.73 | published | none | none | none | [PMID 34897562](../SOURCES.md#pmid-34897562) |
| `w_uk` | 0 | assumption | none | 0 to 1 | 0 to 1 | [PMID 39849575](../SOURCES.md#pmid-39849575), [PMID 34897562](../SOURCES.md#pmid-34897562), [PMID 27623463](../SOURCES.md#pmid-27623463) |
| `u_cap` (read; no effect at the base case) | 0.8 | derived | none | none | none | [PMID 39849575](../SOURCES.md#pmid-39849575) |
| `a_ref` | 4.1 | published | none | none | none | [PMID 34763085](../SOURCES.md#pmid-34763085) |
| `k_age` | 0.05 | assumption | none | 0 to 0.15 | 0 to 0.1 | [PMID 34763085](../SOURCES.md#pmid-34763085), [PMID 30689738](../SOURCES.md#pmid-30689738), [PMID 41724580](../SOURCES.md#pmid-41724580) |
| `lag` | 0.5 | assumption | none | 0.25 to 1.5 | 0.25 to 1 | [PMID 34763085](../SOURCES.md#pmid-34763085), [PMID 41724580](../SOURCES.md#pmid-41724580) |
| `w_care` | 0 | assumption | none | 0 to 1 | none | [PMID 40991122](../SOURCES.md#pmid-40991122) |
| `d_care_bsc` (read; no effect at the base case) | 0.166 | proxy_published | none | none | none | [PMID 40991122](../SOURCES.md#pmid-40991122) |
| `d_care_treat` (read; no effect at the base case) | 0.032 | proxy_published | none | none | none | [PMID 40991122](../SOURCES.md#pmid-40991122) |
| `ae_qaly_loss` | 0.01 | published | none | 0 to 0.1 | 0 to 0.05 | [PMID 40991122](../SOURCES.md#pmid-40991122) |
| `anxiety_qaly_loss` | 0.005 | assumption | none | 0 to 0.02 | 0 to 0.01 | [PMID 39446378](../SOURCES.md#pmid-39446378) |
| `price_drug` | 3,950,000 | published | 2024 | 2,500,000 to 4,500,000 | 3,000,000 to 4,100,000 | [PMID 40991122](../SOURCES.md#pmid-40991122) |
| `c_admin` | 106,030 | proxy_published | 2024 | 50,000 to 250,000 | 80,000 to 180,000 | [PMID 40991122](../SOURCES.md#pmid-40991122) |
| `c_ae` | 8,365 | published | 2024 | 5,000 to 60,000 | 5,000 to 30,000 | [PMID 40991122](../SOURCES.md#pmid-40991122) |
| `c_bsc_year` | 25,000 | published | 2020 (27,166.46) | 8,700 to 49,000 | 12,000 to 40,000 | [PMID 42563967](../SOURCES.md#pmid-42563967) |
| `f_c_treat` | 0.57 | derived | none | 0.3 to 1 | 0.4 to 0.8 | [PMID 40991122](../SOURCES.md#pmid-40991122) |
| `c_workup` | 871.09 | derived | 2024 | 812.43 to 6,000 | 812.43 to 3,000 | [PMID 42563827](../SOURCES.md#pmid-42563827), `web:mng-labs-aadc`, `web:cms-physician-by-service-2024` |
| `c_odyssey` | 4,200 | proxy_published | 2013 (5,570.32) | 3,100.6 to 19,100 | 3,100.6 to 19,100 | [PMID 26320197](../SOURCES.md#pmid-26320197), [PMID 25473036](../SOURCES.md#pmid-25473036) |

**Worked example.** $u_t(1.5) = \min(0.8,\ -0.232 + 0.829 \times 1.13) = 0.70477$; $u_t(3.8) = 0.60944$. $Q_B = -3.0979$, $Q(1.5) = 12.2436$, $Q(3.8) = 8.3483$; $C_B = 362{,}751$, $C(1.5) = 3{,}962{,}809$, $C(3.8) = 3{,}393{,}955$. $e_l = 0.72$, $p_s = 0.8125$, $p_u = 0.455$. $\Delta Q = 8.97474 - 3.74978 - 0.005 = 5.219953$; $\Delta C = 2{,}106{,}034.15 - 993{,}022.65 + 871.09 - 2{,}245.95 = 1{,}111{,}636.64$. Code: 5.219953 and 1,111,636.64. Match.

**Outputs.**
- Registry row `ped093` (rank 93); slot status `modeled`.
- Code output per child with a reported result (2024 USD): incremental QALY 5.219953; total cost 1,111,636.64; household cost 0.00; payer cost 1,111,636.64.
- Registry figures (2024 USD, λ = 100,000): person NMB `net_monetary_benefit` = 521,995; full-cost NMB `net_monetary_benefit_full_cost` = -589,641.
- Engine row `carrier_ped_ped093` (2019 USD, payer cost × f_p(2024) = 0.88396): person `nmb` = 522,000.00; `nmb_full_cost` = -460,642.54; `max_age` 1.5; priced: when the row fires, its `nmb` joins the decisions and the research-value sum, subject to `one_per_decision` and the additivity guard; decision key `ped_ped093`.
- Grade (`data/pediatric_registry/research_grade.json`): `DEVELOPMENTAL`; top drivers `p_dx`, `price_drug`, `w_uk`; unsourced drivers `w_uk`; sign-crossing inputs none.
- Largest one-way swings (`one_way`, full-cost NMB; break-evens in the stored, unrestated units): `p_dx` 0.25 to 0.9: full-cost NMB -933,016 to -213,036; `price_drug` 2,500,000 to 4,500,000: full-cost NMB -188,935 to -741,633; `w_uk` 0 to 1: full-cost NMB -589,641 to -888,328.
- PSA, 20,000 triangular draws (`psa_full_cost`): mean full-cost NMB -611,365, 95% interval -930,476 to -346,074, P(NMB > 0) 0.0; person perspective (`psa`): mean 399,838, P(> 0) 1.0.
- Value per newborn screened (NMB × yield 1.81e-07): person 0.0945, full cost -0.1067; full cost at the yield's low and high ends -0.0313 and -0.4257.
- Surfaces: see B.0.8 (the engine row's surfaces and ledger).
- The supportive-care utility is negative (−0.232, worse than death on the US time trade-off set), which is why the treated arm's QALY gain is over five.

<a id="b028"></a>
### Pyridoxine-dependent epilepsy (ALDH7A1)

**Decision:** urine or plasma biomarker confirmation, parental phasing, pyridoxine plus lysine-reduction therapy from the first weeks, against a pyridoxine trial for neonatal seizures with diagnosis delayed in a minority. Held: `modelled_not_wired` ("the benefit does not read the result turnaround"); in `HELD_VALUES`.

**Where:** `econ/research/pediatric_models.py` (`pde`, `_pde_pv`, `_pde_ncdf`, `_pde_dw_mean`, `_pde_p_id`, `PDE_BASE`, `RANGES["pde"]`, `PSA_RANGES["pde"]`). Reachability: tools only; held row only.

**Equations.** Mid-year present values $M(n) = \sum_{t=0}^{\lfloor n\rfloor-1} v^{t+0.5} + (n - \lfloor n\rfloor)\,v^{\lfloor n\rfloor + (n - \lfloor n\rfloor)/2}$. IQ is normal with mean $\mu$ (`iq0`) and SD $\sigma$ (`sd_iq`); the expected disability weight is

$$
DW(\mu) = s_{dw}\sum_{b} P\big(\text{IQ} \in b \mid \mathcal N(\mu, \sigma)\big)\,dw_b
$$

over the bands below 20, 20-35, 35-50, 50-70 and 70-85 (`dw_prof`, `dw_sev`, `dw_mod`, `dw_mild`, `dw_bord`; $s_{dw}$ `dw_scale`). With $f_s = \max(0, 1 - f_f - f_m)$ (`f_fast`, `f_mid`), the IQ gains $\delta_s = w_c\,d_e\,h_s$ and $\delta_m = w_c\,d_m$ (`w_causal`, `d_early`, `p_adh_s`, `d_mid`), penetrance $p$ `pen` and $L = M(H)$:

$$
Q_{IQ} = p\big[f_s(DW(\mu) - DW(\mu + \delta_s)) + f_m(DW(\mu) - DW(\mu + \delta_m))\big]L
$$

$$
Q_{sz} = p\,d_{sz}\big[f_s\,t_s\,v^{t_s/2} + f_m\,t_m\,v^{t_m/2}\big], \qquad Q_{death} = p(f_s + f_m)\,p_{dd}\,u_L\,L
$$

$$
X = p f_s (h_s - p_{L}) + (1 - p)\,p_{np}\,h_s, \qquad \Delta Q = Q_{IQ} + Q_{sz} + Q_{death} - X\,d_{diet}\,M(n_L) - q_{anx}
$$

$$
\Delta C = C_k - p(1 - f_f)(p_{pan} c_{pan} + c_{bio}) + (1-p)\,p_{np}\,c_{py} L + p\,c_{py} L\big[f_s(v^{a_r} - v^{a_{sd}}) + f_m(v^{a_r} - v^{a_{md}})\big] + X\,c_{LRT}\,M(n_L) - p f_s\,n_h c_h - \Delta P_{ID}\,c_{ID}\,s_{ne}
$$

where $\Delta P_{ID} = p[f_s(\Phi(\tfrac{70-\mu}{\sigma}) - \Phi(\tfrac{70-\mu-\delta_s}{\sigma})) + f_m(\cdot)]$, $C_k$ = `c_confirm_child` + `c_confirm_parents` + `c_biomarker`, $c_{LRT}$ = `c_formula_year` + `c_arg_year` + `c_dietitian_year`. Symbols: $d_{sz}$ `seiz_disutil`; $t_s$, $t_m$ `delay_slow`, `delay_mid`; $p_{dd}$ `p_death_pre_dx`; $u_L$ `u_life`; $p_L$ `p_lrt_u`; $p_{np}$ `p_treat_nonpen`; $d_{diet}$ `diet_disutil`; $n_L$ `years_lrt`; $q_{anx}$ `anx_qaly`; $p_{pan}$, $c_{pan}$ `p_panel_usual`, `c_panel_usual`; $c_{bio}$ `c_biomarker`; $c_{py}$ `c_pyr_year`; $a_r$ `a_screen`; $a_{sd}$, $a_{md}$ `a_slow_dx`, `a_mid_dx`; $n_h$, $c_h$ `hosp_ep_slow`, `c_hosp_ep`; $c_{ID}$ `c_id_direct_pv`; $s_{ne}$ `share_nonedu`.

| Symbol (code key) | Value | Tier | Price year (value in 2024 USD) | One-way range | PSA range | Source as the code cites it |
|---|---|---|---|---|---|---|
| `disc` | 0.03 | assumption | none | 0 to 0.05 | none | [PMID 14749614](../SOURCES.md#pmid-14749614) |
| `horizon` | 80 | assumption | none | 60 to 90 | none | [PMID 36731270](../SOURCES.md#pmid-36731270) |
| `pen` | 0.8 | assumption | none | 0.16 to 1 | 0.45 to 1 | [PMID 30043187](../SOURCES.md#pmid-30043187), [PMID 16159904](../SOURCES.md#pmid-16159904), [PMID 10519720](../SOURCES.md#pmid-10519720) |
| `f_fast` | 0.6 | proxy_published | none | 0.3 to 0.95 | 0.5 to 0.9 | [PMID 39729892](../SOURCES.md#pmid-39729892), [PMID 36731270](../SOURCES.md#pmid-36731270) |
| `f_mid` | 0.2 | proxy_published | none | 0 to 0.4 | 0.05 to 0.3 | [PMID 39729892](../SOURCES.md#pmid-39729892), [PMID 22804844](../SOURCES.md#pmid-22804844) |
| `p_lrt_u` | 0.69 | proxy_published | none | 0.4 to 0.9 | 0.5 to 0.85 | [PMID 38736635](../SOURCES.md#pmid-38736635), [PMID 36008148](../SOURCES.md#pmid-36008148) |
| `p_adh_s` | 0.85 | assumption | none | 0.5 to 1 | 0.6 to 0.98 | [PMID 40680317](../SOURCES.md#pmid-40680317) |
| `d_early` | 21.9 | published | none | 1.7 to 42 | 1.7 to 42 | [PMID 36008148](../SOURCES.md#pmid-36008148) |
| `w_causal` | 0.5 | assumption | none | 0.1 to 1 | 0.2 to 0.9 | [PMID 36008148](../SOURCES.md#pmid-36008148), [PMID 35279367](../SOURCES.md#pmid-35279367) |
| `d_mid` | 0 | assumption | none | 0 to 8 | 0 to 5 | [PMID 36008148](../SOURCES.md#pmid-36008148) |
| `iq0` | 73.8 | published | none | 68 to 78 | 70 to 77 | [PMID 36008148](../SOURCES.md#pmid-36008148), [PMID 22804844](../SOURCES.md#pmid-22804844) |
| `sd_iq` | 18.5 | published | none | 14 to 22 | 16 to 21 | [PMID 36008148](../SOURCES.md#pmid-36008148), [PMID 34153871](../SOURCES.md#pmid-34153871) |
| `dw_prof` | 0.2 | proxy_published | none | none | none | [PMID 29866119](../SOURCES.md#pmid-29866119) |
| `dw_sev` | 0.16 | proxy_published | none | none | none | [PMID 29866119](../SOURCES.md#pmid-29866119) |
| `dw_mod` | 0.1 | proxy_published | none | none | none | [PMID 29866119](../SOURCES.md#pmid-29866119) |
| `dw_mild` | 0.043 | proxy_published | none | none | none | [PMID 29866119](../SOURCES.md#pmid-29866119) |
| `dw_bord` | 0.011 | proxy_published | none | none | none | [PMID 29866119](../SOURCES.md#pmid-29866119) |
| `dw_scale` | 1 | proxy_published | none | 1 to 5 | 1 to 3.5 | [PMID 29866119](../SOURCES.md#pmid-29866119) |
| `seiz_disutil` | 0.3 | assumption | none | 0.1 to 0.9 | 0.1 to 0.6 | [PMID 34524653](../SOURCES.md#pmid-34524653) |
| `delay_slow` | 0.64 | proxy_published | none | 0.2 to 1.5 | 0.2 to 1.2 | [PMID 39729892](../SOURCES.md#pmid-39729892) |
| `delay_mid` | 0.08 | proxy_published | none | 0.02 to 0.3 | 0.02 to 0.2 | [PMID 39729892](../SOURCES.md#pmid-39729892) |
| `p_death_pre_dx` | 0 | assumption | none | 0 to 0.05 | 0 to 0.03 | [PMID 39729892](../SOURCES.md#pmid-39729892), [PMID 40832147](../SOURCES.md#pmid-40832147) |
| `u_life` (read; no effect at the base case) | 0.8 | assumption | none | none | none | [PMID 39373091](../SOURCES.md#pmid-39373091) |
| `p_treat_nonpen` | 0.5 | assumption | none | 0 to 1 | 0.1 to 0.9 | [PMID 33200442](../SOURCES.md#pmid-33200442) |
| `diet_disutil` | 0.02 | assumption | none | 0 to 0.06 | 0 to 0.04 | [PMID 38736635](../SOURCES.md#pmid-38736635), [PMID 40680317](../SOURCES.md#pmid-40680317) |
| `years_lrt` | 8 | assumption | none | 3 to 18 | 4 to 14 | [PMID 38736635](../SOURCES.md#pmid-38736635) |
| `anx_qaly` | 0.005 | assumption | none | 0 to 0.03 | 0 to 0.02 | [PMID 39446378](../SOURCES.md#pmid-39446378) |
| `c_confirm_child` | 282.88 | published | 2026 | none | none | [PMID 40832147](../SOURCES.md#pmid-40832147) |
| `c_confirm_parents` | 370.4 | published | 2026 | none | none | [PMID 30043187](../SOURCES.md#pmid-30043187) |
| `c_biomarker` | 48.2 | published | 2026 | none | none | [PMID 33200442](../SOURCES.md#pmid-33200442) |
| `p_panel_usual` | 0.8 | assumption | none | 0.4 to 1 | 0.5 to 1 | [PMID 40832147](../SOURCES.md#pmid-40832147) |
| `c_panel_usual` | 2,448.56 | published | 2026 | none | none | [PMID 30043187](../SOURCES.md#pmid-30043187) |
| `c_pyr_year` | 49.93 | derived | 2026 | 16.64 to 107.49 | 16.64 to 107.49 | [PMID 40832147](../SOURCES.md#pmid-40832147), `web:wellbefore-b6-2026` |
| `a_screen` | 0.0930869 | proxy_published | none | 0.00821355 to 0.123203 | 0.0355921 to 0.123203 | [PMID 39446378](../SOURCES.md#pmid-39446378), [PMID 41068466](../SOURCES.md#pmid-41068466) |
| `a_slow_dx` | 0.915 | proxy_published | none | 0.5 to 2 | none | [PMID 39729892](../SOURCES.md#pmid-39729892) |
| `a_mid_dx` | 0.085 | proxy_published | none | 0.05 to 0.4 | none | [PMID 39729892](../SOURCES.md#pmid-39729892) |
| `c_formula_year` | 6,615.24 | derived | 2024 | 4,447.22 to 10,006.24 | 4,447.22 to 10,006.24 | [PMID 38736635](../SOURCES.md#pmid-38736635), `web:cms-physician-by-service-2024` |
| `c_arg_year` | 55.13 | derived | 2026 | 39.38 to 98.45 | 39.38 to 98.45 | [PMID 38736635](../SOURCES.md#pmid-38736635), `web:vitacost-arginine-2026` |
| `c_dietitian_year` | 329.44 | derived | 2024 | 164.72 to 494.16 | 164.72 to 494.16 | [PMID 38736635](../SOURCES.md#pmid-38736635), `web:cms-physician-by-service-2024` |
| `hosp_ep_slow` | 1 | assumption | none | 0 to 3 | 0 to 2 | [PMID 39729892](../SOURCES.md#pmid-39729892) |
| `c_hosp_ep` | 10,000 | proxy_published | none | 5,000 to 100,000 | 8,000 to 40,000 | [PMID 30270121](../SOURCES.md#pmid-30270121) |
| `c_id_direct_pv` | 243,600 | proxy_published | 2003 (462,307.87) | 120,000 to 300,000 | 120,000 to 260,000 | [PMID 14749614](../SOURCES.md#pmid-14749614) |
| `share_nonedu` | 0.4 | assumption | none | 0.1 to 0.8 | 0.15 to 0.7 | [PMID 14749614](../SOURCES.md#pmid-14749614) |

**Worked example.** $f_s = 0.20$, $\delta_s = 0.5 \times 21.9 \times 0.85 = 9.3075$, $L = M(80) = 30.6504$; $DW(73.8) = 0.02820$, $DW(83.1) = 0.01599$; $Q_{IQ} = 0.05987$, $Q_{sz} = 0.03427$, diet burden 0.01576 ($X = 0.1106$); $\Delta Q = 0.073376$. Costs: confirmation 701.48, usual-care work-up saved 642.26, pyridoxine for treated non-penetrant carriers 153.04, earlier pyridoxine 5.80, lysine reduction 5,515.41, hospital episodes saved 1,600.00, intellectual-disability cost saved 5,305.50 ($\Delta P_{ID} = 0.02869$); $\Delta C = 701.48 - 642.26 + 153.04 + 5.80 + 5{,}515.41 - 1{,}600.00 - 5{,}305.50 = -1{,}172.03$. Code: 0.073376 and −1,172.03. Match.

**Outputs.**
- Registry row `ped092` (rank 92); slot status `modelled_not_wired`; reason: the benefit does not read the result turnaround: the intermediate group is credited although its one modern case was diagnosed (day 31) before the day-34 result, and the payer-cost sign turns inside seven assumption or proxy ranges; kept as research, not priced.
- Code output per child with a reported result (2024 USD): incremental QALY 0.073376; total cost -1,172.03; household cost 0.00; payer cost -1,172.03.
- Registry figures (2024 USD, λ = 100,000): person NMB `net_monetary_benefit` = 7,338; full-cost NMB `net_monetary_benefit_full_cost` = 8,510.
- Engine row `carrier_ped_ped092` (2019 USD, payer cost × f_p(2024) = 0.88396): person `nmb` = 7,340.00; `nmb_full_cost` = 8,376.03; `max_age` 18.0; held (shown by `held_rows` only, never summed); decision key `ped_ped092`.
- Grade (`data/pediatric_registry/research_grade.json`): `DEVELOPMENTAL`; top drivers `pen`, `p_death_pre_dx`, `f_fast`, `f_mid`, `d_early`, `w_causal`; unsourced drivers `pen`, `p_death_pre_dx`, `w_causal`; sign-crossing inputs `pen`, `f_fast`, `f_mid`, `d_early`, `w_causal`.
- Largest one-way swings (`one_way`, full-cost NMB; break-evens in the stored, unrestated units): `pen` 0.16 to 1: full-cost NMB -21,671 to 17,941, break-even 0.619548; `p_death_pre_dx` 0 to 0.05: full-cost NMB 8,510 to 47,742; `f_fast` 0.3 to 0.95: full-cost NMB 30,424 to -6,341, break-even 0.716496.
- PSA, 20,000 triangular draws (`psa_full_cost`): mean full-cost NMB 14,407, 95% interval -10,384 to 49,293, P(NMB > 0) 0.835; person perspective (`psa`): mean 15,438, P(> 0) 0.975.
- Value per newborn screened (NMB × yield 1.901e-06): person 0.0139, full cost 0.0162; full cost at the yield's low and high ends 0.0016 and 0.1322.
- Surfaces: see B.0.8 (the engine row's surfaces and ledger).
- The payer-cost sign rests on the avoided intellectual-disability cost (`icer_label`): without it the payer cost is positive.


<a id="b029"></a>
### Congenital hyperinsulinism, biallelic inactivating ABCC8 or KCNJ11

**Decision:** parental confirmation of two alleles in trans, glucose surveillance and referral to an expert hyperinsulinism center after a genomic result, against clinically recognized hypoglycemia, expert referral and rapid K-ATP sequencing. Held: `modelled_not_wired` (the full-cost sign turns inside five assumption-tier ranges); in `HELD_VALUES`.

**Where:** `econ/research/pediatric_models.py` (`chi`, `_chi_pv`, `_chi_exp`, `CHI_BASE`, `RANGES["chi"]`, `PSA_RANGES["chi"]`); `w_causal` 0.22 set by the author (`pediatric_research_2026_10_30._DECIDED`, decision D-011). Reachability: tools only; held row only.

**Equations.** The delay from first hypoglycemia to expert care is exponential with median $m$ (`median_days_expert_care`), rate $\lambda = \ln 2 / m$. The result arrives on day $R$ (`result_return_day`, the registry-wide 34); impairment risk rises linearly with delay up to $D_s$ (`delay_saturation_days`). The share of the full risk gradient removed is

$$
g_d = \begin{cases} 0 & R \ge D_s \\ \dfrac{e^{-\lambda R} - e^{-\lambda D_s}}{\lambda D_s} & R < D_s \end{cases}, \qquad g_l = \frac{1 - e^{-\lambda D_s}}{\lambda D_s}, \qquad g = (1 - p_o)\,g_d + p_o\,g_l
$$

with $p_o$ `p_onset_after_return` (infants whose first hypoglycemia comes after the result, for whom the genotype pre-empts the whole delay). With affected $= p \cdot p_c$ (`penetrance`, `p_confirm`), $p_a$ `p_act`, $\Delta$ `rd_ndi`, $w$ `w_causal`, and $S_0(n) = \sum_{t=0}^{n-1}(1+r)^{-t}$:

$$
N = p\,p_c\,p_a\,g\,\Delta\,w, \qquad d = s\,d_S + (1 - s)\,d_M
$$

$$
\Delta Q = N\,d\,S_0(H) + p\,p_c\,p_{sub}\,p_{dm}\,d_{dm}\,\big[S_0(H) - S_0(a_{dm})\big] - q_{anx}
$$

$$
\Delta C = C_k + C_g + p\,p_c\,p_a\,e^{-\lambda R}\,C_e - N\,C_{NDI} - p\,p_c\,p_{sub}\big[C_{surg} + p_{dm}\,c_{dm}\,(S_0(H) - S_0(a_{dm}))\big]
$$

Symbols: $s$ `sev_share`; $d_S$, $d_M$ `dec_severe`, `dec_mild`; $H$ `horizon`; $p_{sub}$ `p_subtotal_avoided` (0 at base, so the diabetes branch is inert); $p_{dm}$ `p_diabetes`; $d_{dm}$ `dec_diabetes`; $a_{dm}$ `dm_onset_age`; $q_{anx}$ `anxiety_qaly_loss`; $C_k$ `c_confirm`; $C_g$ `c_counsel`; $C_e$ `c_early_action`; $C_{NDI}$ `c_ndi_pv`; $C_{surg}$ `c_surgery`; $c_{dm}$ `c_dm_year`.

| Symbol (code key) | Value | Tier | Price year (value in 2024 USD) | One-way range | PSA range | Source as the code cites it |
|---|---|---|---|---|---|---|
| `disc` | 0.03 | assumption | none | none | none | [PMID 33546675](../SOURCES.md#pmid-33546675) |
| `horizon` | 79 | published | none | 70 to 80 | none | `web:nchs-db548` |
| `median_days_expert_care` | 5 | assumption | none | 0.5 to 11 | 1.5 to 9 | [PMID 28740482](../SOURCES.md#pmid-28740482), [PMID 42399951](../SOURCES.md#pmid-42399951) |
| `result_return_day` | 34 | proxy_published | none | 3 to 45 | 13 to 45 | [PMID 39446378](../SOURCES.md#pmid-39446378), [PMID 41068466](../SOURCES.md#pmid-41068466) |
| `delay_saturation_days` | 11 | assumption | none | 8 to 14 | 8 to 14 | [PMID 33528087](../SOURCES.md#pmid-33528087) |
| `p_onset_after_return` | 0.0794 | derived | none | 0.005 to 0.175 | 0.005 to 0.1 | [PMID 23345197](../SOURCES.md#pmid-23345197) |
| `penetrance` | 0.9 | assumption | none | 0.7 to 1 | 0.75 to 0.99 | [PMID 21378087](../SOURCES.md#pmid-21378087), [PMID 23275527](../SOURCES.md#pmid-23275527) |
| `p_confirm` | 0.9 | assumption | none | 0.7 to 0.98 | 0.78 to 0.97 | [PMID 40913169](../SOURCES.md#pmid-40913169) |
| `p_act` | 0.8 | assumption | none | 0.5 to 0.95 | 0.6 to 0.92 | [PMID 39446378](../SOURCES.md#pmid-39446378) |
| `rd_ndi` | 0.333 | assumption | none | 0.052 to 0.551 | 0.052 to 0.551 | [PMID 28740482](../SOURCES.md#pmid-28740482), [PMID 33424766](../SOURCES.md#pmid-33424766) |
| `w_causal` | 0.22 | assumption | none | 0.1 to 0.7 | 0.15 to 0.65 | [PMID 28740482](../SOURCES.md#pmid-28740482), [PMID 33424766](../SOURCES.md#pmid-33424766) |
| `sev_share` | 0.5 | assumption | none | 0.32 to 0.69 | 0.35 to 0.65 | [PMID 33424766](../SOURCES.md#pmid-33424766), [PMID 23730298](../SOURCES.md#pmid-23730298), [PMID 29151084](../SOURCES.md#pmid-29151084) |
| `dec_severe` | 0.5 | assumption | none | 0.3 to 0.62 | 0.35 to 0.6 | [PMID 28990449](../SOURCES.md#pmid-28990449), [PMID 33546675](../SOURCES.md#pmid-33546675) |
| `dec_mild` | 0.06 | proxy_published | none | 0.01 to 0.11 | 0.01 to 0.11 | [PMID 33836186](../SOURCES.md#pmid-33836186), [PMID 19728585](../SOURCES.md#pmid-19728585) |
| `anxiety_qaly_loss` | 0.002 | assumption | none | 0 to 0.0192 | 0 to 0.006 | [PMID 18762606](../SOURCES.md#pmid-18762606) |
| `p_subtotal_avoided` | 0 | assumption | none | 0 to 0.1 | none | [PMID 21378087](../SOURCES.md#pmid-21378087), [PMID 30343978](../SOURCES.md#pmid-30343978), [PMID 37454648](../SOURCES.md#pmid-37454648) |
| `p_diabetes` (read; no effect at the base case) | 0.84 | published | none | none | none | [PMID 33475139](../SOURCES.md#pmid-33475139), [PMID 22190679](../SOURCES.md#pmid-22190679) |
| `dec_diabetes` (read; no effect at the base case) | 0.06 | proxy_published | none | 0.02 to 0.15 | 0.03 to 0.1 | [PMID 37915225](../SOURCES.md#pmid-37915225) |
| `dm_onset_age` (read; no effect at the base case) | 8 | derived | none | none | none | [PMID 26327482](../SOURCES.md#pmid-26327482) |
| `c_confirm` | 1,401.87 | derived | 2026 | none | none | `web:cms-clfs-2026` |
| `c_counsel` | 160.28 | derived | 2024 | 160.28 to 800 | 160.28 to 650 | `web:cms-physician-by-service-2024` |
| `c_early_action` | 5,000 | assumption | none | 0 to 25,000 | 1,000 to 15,000 | [PMID 30029695](../SOURCES.md#pmid-30029695), `web:cms-physician-by-service-2024` |
| `c_ndi_pv` | 200,000 | proxy_published | 2018 (232,652.3) | 50,000 to 400,000 | 80,000 to 300,000 | [PMID 33546675](../SOURCES.md#pmid-33546675) |
| `c_surgery` (read; no effect at the base case) | 23,254.89 | derived | 2024 | 16,394.7 to 64,859.83 | 16,394.7 to 38,442.16 | [PMID 30029695](../SOURCES.md#pmid-30029695), `web:cms-msdrg-v41`, `web:cms-inpatient-by-drg-2024`, `web:cms-physician-by-service-2024` |
| `c_dm_year` (read; no effect at the base case) | 12,022 | proxy_published | 2022 (12,402.24) | 11,002 to 22,472 | 11,002 to 22,472 | [PMID 37909353](../SOURCES.md#pmid-37909353), [PMID 32105172](../SOURCES.md#pmid-32105172), [PMID 32061049](../SOURCES.md#pmid-32061049), [PMID 30029695](../SOURCES.md#pmid-30029695) |

**Worked example.** $\lambda = 0.13863$ a day. $R = 34 \ge D_s = 11$, so $g_d = 0$; $g_l = (1 - e^{-1.5249})/1.5249 = 0.51305$; $g = 0.0794 \times 0.51305 = 0.040736$. $N = 0.81 \times 0.8 \times 0.040736 \times 0.333 \times 0.22 = 0.0019338$; $d = 0.28$; $S_0(79) = 31.0100$; $\Delta Q = 0.0019338 \times 0.28 \times 31.01 - 0.002 = 0.014791$. $\Delta C = 1{,}401.87 + 160.28 + 0.648 \times e^{-4.713} \times 5{,}000 - 0.0019338 \times 232{,}652 = 1{,}562.15 + 29.08 - 449.90 = 1{,}141.31$. Code: 0.014791 and 1,141.31. Match.

**Outputs.**
- Registry row `ped086` (rank 86); slot status `modelled_not_wired`; reason: the full-cost sign turns inside the ranges of five assumption-tier inputs: the causal share of the observed association (w_causal 0.22, the project's weight, break-even 0.19), the risk difference in neurodevelopmental impairment between prompt and delayed expert care (rd_ndi 0.333, break-even 0.28), the usual-care delay to expert care (median_days_expert_care 5 days, break-even 3.7), the severe share of impairment (sev_share 0.5, break-even 0.37) and its utility decrement (dec_severe 0.5, break-even 0.39); the derived share presenting after the result day (p_onset_after_return 0.079) also turns it inside its range (break-even 0.067); kept as research, not priced.
- Code output per child with a reported result (2024 USD): incremental QALY 0.014791; total cost 1,141.31; household cost 0.00; payer cost 1,141.31.
- Registry figures (2024 USD, λ = 100,000): person NMB `net_monetary_benefit` = 1,479; full-cost NMB `net_monetary_benefit_full_cost` = 338.
- Engine row `carrier_ped_ped086` (2019 USD, payer cost × f_p(2024) = 0.88396): person `nmb` = 1,480.00; `nmb_full_cost` = 471.13; `max_age` 18.0; held (shown by `held_rows` only, never summed); decision key `ped_ped086`.
- Grade (`data/pediatric_registry/research_grade.json`): `DEVELOPMENTAL`; top drivers `p_subtotal_avoided`, `result_return_day`, `w_causal`, `p_onset_after_return`, `rd_ndi`, `median_days_expert_care`, `anxiety_qaly_loss`, `p_act`, `sev_share`, `dec_severe`, `c_ndi_pv`, `penetrance`, `p_confirm`, `c_counsel`; unsourced drivers `p_subtotal_avoided`, `w_causal`, `rd_ndi`, `median_days_expert_care`, `anxiety_qaly_loss`, `p_act`, `sev_share`, `dec_severe`, `penetrance`, `p_confirm`, `c_counsel`; sign-crossing inputs `w_causal`, `p_onset_after_return`, `rd_ndi`, `median_days_expert_care`, `anxiety_qaly_loss`, `p_act`, `sev_share`, `dec_severe`, `c_ndi_pv`, `penetrance`, `p_confirm`, `c_counsel`.
- Largest one-way swings (`one_way`, full-cost NMB; break-evens in the stored, unrestated units): `p_subtotal_avoided` 0 to 0.1: full-cost NMB 338 to 31,996; `result_return_day` 3 to 45: full-cost NMB 12,179 to 361; `w_causal` 0.1 to 0.7: full-cost NMB -823 to 4,983, break-even 0.185093.
- PSA, 20,000 triangular draws (`psa_full_cost`): mean full-cost NMB 13, 95% interval -1,817 to 3,624, P(NMB > 0) 0.411; person perspective (`psa`): mean 1,417, P(> 0) 0.97.
- Value per newborn screened (NMB × yield 8.42e-06): person 0.0125, full cost 0.0028; full cost at the yield's low and high ends 0.0007 and 0.0047.
- Surfaces: see B.0.8 (the engine row's surfaces and ledger).
- At the registry's 34-day turnaround only the late-presenting share benefits ($g_d = 0$ because the saturation delay is 11 days). Scenarios: "rapid result (13 days)" ($R$ = 13, `p_onset_after_return` 0.0952) $\Delta Q$ 0.0181, full-cost NMB +256; "pancreatectomy avoided in 1% of reported children" $\Delta Q$ 0.0245, NMB +3,504.

<a id="b030"></a>
### Hereditary hemorrhagic telangiectasia (ENG, ACVRL1, SMAD4, modeled per gene)

**Decision:** annual HHT-expert review, contrast echocardiography re-screened about every 5 years (chest CT if positive), brain MRI in early childhood and later, embolization of treatable pulmonary AVMs and case-by-case treatment of brain AVMs, after a genomic result; against diagnosis by family history, epistaxis or an event (mean 37 years). The engine prices one row per gene; SMAD4 carries a `gene_context` (HHT vascular pathway only), so its row goes to the conditional ledger.

**Where:** `econ/research/pediatric_models.py` (`hht`, `hht_eng`, `hht_acvrl1`, `hht_smad4`, `_hht_gene`, `_hht_u_share`, `_hht_sev_factor`, `_hht_qaly_loss_pavm_event`, `_hht_qaly_loss_ich`, `_hht_ann`, `HHT_BASE`, `_revise_hht`). Reachability: tools only; frozen per-gene slots in production.

**Equations.** For gene $g$, with $\pi$ `penetrance_clinical`, $f$ `share_diagnosed_usual_care`, $a_D$ `age_dx_usual_care`, $\varsigma$ `severity_undiagnosed`:

$$
U(p_e) = (1 - f)\,\varsigma + f\,p_e, \qquad \kappa = f + (1 - f)\,\varsigma
$$

$U$ is the share of untreated events usual care cannot prevent (undiagnosed carriers, severity-scaled, plus diagnosed carriers whose event comes before diagnosis); $\kappa$ scales costs and harms to the same prevalence. Pulmonary AVM (PAVM) and brain AVM (BAVM) events avoided:

$$
P_g = \pi\,p^{g}_{pavm}\,s_{tr}, \qquad E_P = P_g\,p_{ev}\,U(p_{bd})\,\eta_e
$$

$$
B_g = \pi\,p^{g}_{bavm}, \qquad E_I = B_g\,p_{ich}\,U(p_{ibd})\,p_{tb}\,\eta_b
$$

QALYs lost per event, $A(n, s)$ as in B.0.4:

$$
L_P = A(n_P, a_P)\,\big[p_{dP}\,u_0 + (1 - p_{dP})\,\ell_P\big], \qquad L_I = A(n_I, a_I)\,\big[p_{dI}\,u_0 + p_{sI}\,\ell_{s} + (1 - p_{dI} - p_{sI})\,\ell_{o}\big]
$$

Earlier epistaxis management, zero at base because $s_r$ = `share_recoverable_early_mgmt` = 0:

$$
Q_e = \pi\,d_{hht}\,s_r\big[f\,A(a_D - a_1, a_1) + (1 - f)\,\varsigma\,A(H - a_1, a_1)\big]
$$

Harms, with $n_{ct} = n_{fp} + n_{pp}\,\pi\,p^{g}_{pavm}\,\kappa$:

$$
\mathcal H = n_{ct}\,h_{ct} + n_{m}\,p_{sm}\,h_{sm} + h_{anx} + P_g\,\kappa\,h_{em} + B_g\,\kappa\,p_{tb}\,p_{w}\,L_{w}
$$

$$
\Delta Q_g = E_P\,L_P + E_I\,L_I + Q_e - \mathcal H
$$

Costs, each screen paid at its age in the screened arm and once at $a_D$ for the share $f$ ever diagnosed in usual care:

$$
\begin{aligned}
C_{tt} &= c_{tt}\big(n_{tt}\,v^{a_{tt}} - f\,n^{uc}_{tt}\,v^{a_D}\big), \qquad C_{ct} = c_{ct}\,n_{ct}\,\big(v^{a_{ct}} - f\,v^{a_D}\big) \\
C_{mr} &= n_m\,(c_{mr} + p_{sm}\,c_{sed})\,v^{a_{mr}} - f\,n^{uc}_m\,c_{mr}\,v^{a_D} \\
C_{em} &= P_g\,\kappa\,n_{ses}\,c_{em}\,\big(v^{a_{em}} - f\,v^{a_D}\big), \qquad C_{bv} = B_g\,\kappa\,p_{tb}\,c_{bv}\,\big(v^{a_{bv}} - f\,v^{a_D}\big) \\
C_{vis} &= c_v\,A(K, 0) + c_v\,\phi\,A(a_D - K, K) + (1 - f)\,c_v\,\phi\,A(H - a_D, a_D)
\end{aligned}
$$

$$
\Delta C_g = (1 - k)\,(C_{tt} + C_{ct} + C_{mr} + C_{vis}) + C_{em} + C_{bv} + C_{cc} + \pi\,c_{sh} - E_P\,c_P\,v^{a_P} - E_I\,c_I\,v^{a_I}
$$

Only the screening and visit costs are scaled by the unknown share $(1-k)$, `share_known_family`. The row is the yield-weighted mean over the three genes (`yield_eng`, `yield_acvrl1`, `yield_smad4`).

Symbols: $s_{tr}$ `share_pavm_treatable`; $p_{ev}$ `p_event_untreated_pavm`; $p_{bd}$ `p_event_before_dx_pavm`; $\eta_e$ `eff_embolization`; $p_{ich}$ `p_ich_untreated`; $p_{ibd}$ `p_ich_before_dx`; $p_{tb}$ `p_treat_bavm`; $\eta_b$ `eff_bavm_treatment`; $a_P$, $n_P$ `age_event_pavm`, `years_after_event_pavm`; $p_{dP}$ `p_death_pavm_event`; $\ell_P$ `loss_per_year_pavm_survivor`; $u_0$ `u_baseline_adult`; $a_I$, $n_I$ `age_ich`, `years_after_ich`; $p_{dI}$, $p_{sI}$ `p_death_ich`, `p_severe_ich`; $\ell_s$, $\ell_o$ `loss_per_year_severe_ich`, `loss_per_year_other_ich`; $d_{hht}$ `util_decrement_hht`; $a_1$ `age_first_symptom`; $n_{fp}$ `ct_false_positive_per_carrier`; $n_{pp}$ `ct_per_pavm`; $h_{ct}$, $h_{sm}$, $h_{anx}$, $h_{em}$ the four `harm_qaly_*` parameters; $n_m$, $n^{uc}_m$ `n_brain_mri`, `n_brain_mri_usual_care`; $p_{sm}$ `p_sedation_mri`; $p_w$ `p_worsening_bavm_treatment`; $L_w$ `qaly_loss_bavm_worsening`; $c_{tt}$, $n_{tt}$, $n^{uc}_{tt}$, $a_{tt}$ `cost_ttce`, `n_ttce`, `n_ttce_usual_care`, `mean_age_screens`; $c_{ct}$, $a_{ct}$ `cost_chest_ct`, `mean_age_ct`; $c_{mr}$, $c_{sed}$, $a_{mr}$ `cost_brain_mri`, `cost_sedation`, `mean_age_mri`; $n_{ses}$, $c_{em}$, $a_{em}$ `embol_sessions`, `cost_pavm_embolization`, `mean_age_embolization`; $c_{bv}$, $a_{bv}$ `cost_bavm_treatment`, `mean_age_bavm_treatment`; $c_v$ `cost_annual_visit`; $K$ `child_follow_years`; $\phi$ `adult_visit_per_year`; $C_{cc}$ `cost_confirmation_counselling`; $c_{sh}$ `cost_early_mgmt_shift`; $c_P$, $c_I$ `cost_event_pavm`, `cost_event_ich` (stored in 1990 dollars, restated by 563.841/162.8).

| Symbol (code key) | Value | Tier | Price year (value in 2024 USD) | One-way range | PSA range | Source as the code cites it |
|---|---|---|---|---|---|---|
| `yield_eng` | 0.0001001 | derived | none | 6e-05 to 0.000176 | 7.5e-05 to 0.00014 | [PMID 41610956](../SOURCES.md#pmid-41610956), [PMID 11793473](../SOURCES.md#pmid-11793473) |
| `yield_acvrl1` | 0.0001303 | derived | none | 7e-05 to 0.0002 | 9e-05 to 0.00017 | [PMID 41610956](../SOURCES.md#pmid-41610956) |
| `yield_smad4` | 1.369e-05 | derived | none | 5e-06 to 3e-05 | 8e-06 to 2e-05 | [PMID 25674101](../SOURCES.md#pmid-25674101) |
| `penetrance_clinical` | 0.9 | proxy_published | none | 0.5 to 0.97 | 0.7 to 0.96 | [PMID 2729347](../SOURCES.md#pmid-2729347), [PMID 1518020](../SOURCES.md#pmid-1518020), [PMID 25674101](../SOURCES.md#pmid-25674101), [PMID 41843464](../SOURCES.md#pmid-41843464) |
| `share_diagnosed_usual_care` | 0.64 | proxy_published | none | 0.35 to 0.95 | 0.45 to 0.85 | [PMID 11016284](../SOURCES.md#pmid-11016284), [PMID 41843464](../SOURCES.md#pmid-41843464), [PMID 42410718](../SOURCES.md#pmid-42410718) |
| `age_dx_usual_care` | 37 | published | none | 25 to 45 | 30 to 42 | [PMID 41843464](../SOURCES.md#pmid-41843464), [PMID 22676497](../SOURCES.md#pmid-22676497) |
| `age_first_symptom` (read; no effect at the base case) | 16 | published | none | 10 to 20 | 12 to 18 | [PMID 41843464](../SOURCES.md#pmid-41843464), [PMID 22676497](../SOURCES.md#pmid-22676497) |
| `severity_undiagnosed` | 0.6 | assumption | none | 0.2 to 1 | 0.3 to 0.9 | none named |
| `p_pavm_eng` | 0.634 | proxy_published | none | 0.35 to 0.75 | 0.45 to 0.7 | [PMID 41843464](../SOURCES.md#pmid-41843464), [PMID 17224686](../SOURCES.md#pmid-17224686) |
| `p_pavm_acvrl1` | 0.152 | proxy_published | none | 0.08 to 0.3 | 0.1 to 0.22 | [PMID 41843464](../SOURCES.md#pmid-41843464), [PMID 17224686](../SOURCES.md#pmid-17224686) |
| `p_pavm_smad4` | 0.476 | proxy_published | none | 0.2 to 0.7 | 0.3 to 0.62 | [PMID 41843464](../SOURCES.md#pmid-41843464) |
| `share_pavm_treatable` | 0.73 | derived | none | 0.5 to 0.9 | 0.6 to 0.85 | [PMID 41843464](../SOURCES.md#pmid-41843464) |
| `p_event_untreated_pavm` | 0.2 | proxy_published | none | 0.1 to 0.35 | 0.13 to 0.28 | [PMID 25420112](../SOURCES.md#pmid-25420112), [PMID 17981912](../SOURCES.md#pmid-17981912), [PMID 23962120](../SOURCES.md#pmid-23962120), [PMID 24586400](../SOURCES.md#pmid-24586400) |
| `p_event_before_dx_pavm` | 0.72 | proxy_published | none | 0.3 to 0.84 | 0.3 to 0.72 | [PMID 28430880](../SOURCES.md#pmid-28430880), [PMID 34880092](../SOURCES.md#pmid-34880092) |
| `eff_embolization` | 0.6 | assumption | none | 0.3 to 0.9 | 0.4 to 0.8 | [PMID 17981912](../SOURCES.md#pmid-17981912), [PMID 39789946](../SOURCES.md#pmid-39789946), [PMID 15580209](../SOURCES.md#pmid-15580209) |
| `age_event_pavm` | 50 | derived | none | 35 to 57.5 | 35 to 52 | [PMID 24586400](../SOURCES.md#pmid-24586400), [PMID 28430880](../SOURCES.md#pmid-28430880) |
| `years_after_event_pavm` | 30 | derived | none | 22.5 to 40 | 25 to 40 | [PMID 24586400](../SOURCES.md#pmid-24586400), [PMID 28430880](../SOURCES.md#pmid-28430880) |
| `p_death_pavm_event` | 0.043 | derived | none | 0.018 to 0.12 | 0.03 to 0.12 | [PMID 34082575](../SOURCES.md#pmid-34082575), [PMID 24477107](../SOURCES.md#pmid-24477107) |
| `loss_per_year_pavm_survivor` | 0.18 | derived | none | 0.14 to 0.38 | 0.17 to 0.38 | [PMID 12558469](../SOURCES.md#pmid-12558469), [PMID 34082575](../SOURCES.md#pmid-34082575), [PMID 28430880](../SOURCES.md#pmid-28430880) |
| `u_baseline_adult` | 0.85 | proxy_published | none | 0.75 to 0.9 | 0.8 to 0.88 | [PMID 28114930](../SOURCES.md#pmid-28114930) |
| `p_bavm_eng` | 0.15 | proxy_published | none | 0.09 to 0.26 | 0.11 to 0.22 | [PMID 27767404](../SOURCES.md#pmid-27767404), [PMID 41843464](../SOURCES.md#pmid-41843464), [PMID 35176532](../SOURCES.md#pmid-35176532), [PMID 41915210](../SOURCES.md#pmid-41915210) |
| `p_bavm_acvrl1` | 0.04 | proxy_published | none | 0.01 to 0.07 | 0.02 to 0.06 | [PMID 27767404](../SOURCES.md#pmid-27767404), [PMID 41843464](../SOURCES.md#pmid-41843464), [PMID 35176532](../SOURCES.md#pmid-35176532), [PMID 41915210](../SOURCES.md#pmid-41915210) |
| `p_bavm_smad4` | 0.05 | assumption | none | 0 to 0.12 | 0.01 to 0.1 | [PMID 41843464](../SOURCES.md#pmid-41843464), [PMID 35176532](../SOURCES.md#pmid-35176532) |
| `p_ich_untreated` | 0.27 | derived | none | 0.08 to 0.73 | 0.08 to 0.73 | [PMID 25858236](../SOURCES.md#pmid-25858236) |
| `p_ich_before_dx` | 0.55 | assumption | none | 0.3 to 0.8 | 0.4 to 0.7 | [PMID 41843464](../SOURCES.md#pmid-41843464), [PMID 24080277](../SOURCES.md#pmid-24080277) |
| `p_treat_bavm` | 0.37 | proxy_published | none | 0.25 to 0.8 | 0.25 to 0.8 | [PMID 41843464](../SOURCES.md#pmid-41843464) |
| `eff_bavm_treatment` | 0.6 | assumption | none | 0.1 to 0.9 | 0.3 to 0.8 | [PMID 38816017](../SOURCES.md#pmid-38816017), [PMID 28973426](../SOURCES.md#pmid-28973426) |
| `age_ich` | 18 | assumption | none | 8 to 30 | 12 to 26 | [PMID 22991266](../SOURCES.md#pmid-22991266), [PMID 41843464](../SOURCES.md#pmid-41843464), [PMID 32718529](../SOURCES.md#pmid-32718529) |
| `years_after_ich` | 62 | assumption | none | 40 to 70 | 50 to 68 | none named |
| `p_death_ich` | 0.1 | assumption | none | 0.04 to 0.3 | 0.05 to 0.22 | [PMID 38816017](../SOURCES.md#pmid-38816017), [PMID 32385636](../SOURCES.md#pmid-32385636) |
| `p_severe_ich` | 0.46 | proxy_published | none | 0.25 to 0.6 | 0.3 to 0.55 | [PMID 28241126](../SOURCES.md#pmid-28241126) |
| `loss_per_year_severe_ich` | 0.5 | proxy_published | none | 0.35 to 0.7 | 0.4 to 0.6 | [PMID 11387509](../SOURCES.md#pmid-11387509) |
| `loss_per_year_other_ich` | 0.1 | assumption | none | 0 to 0.2 | 0.03 to 0.17 | [PMID 11387509](../SOURCES.md#pmid-11387509) |
| `cost_event_pavm` | 38,212 | proxy_published | 1990 (132,343.32) | 14,000 to 72,000 | 20,000 to 58,000 | [PMID 8784113](../SOURCES.md#pmid-8784113) |
| `cost_event_ich` | 51,897 | proxy_published | 1990 (179,739.9) | 23,000 to 116,000 | 29,000 to 92,000 | [PMID 8784113](../SOURCES.md#pmid-8784113), [PMID 19590056](../SOURCES.md#pmid-19590056) |
| `cost_ttce` | 625.72 | derived | 2026 | 400 to 1,800 | 500 to 1,200 | `web:cms-opps-2026-addendum-b`, `web:cms-pfs-2026-mirror` |
| `n_ttce` | 6 | assumption | none | 3 to 10 | 4 to 8 | [PMID 39522006](../SOURCES.md#pmid-39522006), [PMID 39254659](../SOURCES.md#pmid-39254659) |
| `n_ttce_usual_care` | 1 | assumption | none | 0 to 3 | 0 to 2 | none named |
| `mean_age_screens` | 13 | assumption | none | 8 to 20 | 10 to 16 | none named |
| `cost_chest_ct` | 156.24 | derived | 2026 | 100 to 900 | 120 to 500 | `web:cms-opps-2026-addendum-b`, `web:cms-pfs-2026-mirror` |
| `ct_false_positive_per_carrier` | 0.3 | assumption | none | 0.1 to 0.8 | 0.15 to 0.6 | [PMID 29274888](../SOURCES.md#pmid-29274888) |
| `ct_per_pavm` | 2.5 | assumption | none | 1.5 to 5 | 1.8 to 4 | [PMID 25420112](../SOURCES.md#pmid-25420112) |
| `mean_age_ct` | 12 | assumption | none | 6 to 20 | 8 to 16 | none named |
| `cost_brain_mri` | 461.64 | derived | 2026 | 300 to 2,500 | 350 to 1,500 | `web:cms-opps-2026-addendum-b`, `web:cms-pfs-2026-mirror` |
| `n_brain_mri` | 2 | assumption | none | 1 to 4 | 1 to 3 | [PMID 38816017](../SOURCES.md#pmid-38816017), [PMID 39522006](../SOURCES.md#pmid-39522006) |
| `n_brain_mri_usual_care` | 1 | assumption | none | 0 to 2 | 0 to 2 | none named |
| `p_sedation_mri` | 0.5 | assumption | none | 0.2 to 0.9 | 0.3 to 0.7 | none named |
| `cost_sedation` | 142.24 | derived | 2024 | 142.24 to 580 | 142.24 to 580 | [PMID 36541593](../SOURCES.md#pmid-36541593), `web:cms-physician-by-service-2024`, `web:ecfr-42cfr419-2` |
| `mean_age_mri` | 6 | assumption | none | 1 to 12 | 2 to 10 | [PMID 39522006](../SOURCES.md#pmid-39522006) |
| `cost_pavm_embolization` | 19,142.19 | derived | 2026 | 12,000 to 45,000 | 15,000 to 32,000 | `web:cms-opps-2026-addendum-b`, `web:cms-pfs-2026-mirror` |
| `embol_sessions` | 1.3 | assumption | none | 1 to 2 | 1.1 to 1.7 | [PMID 15580209](../SOURCES.md#pmid-15580209) |
| `mean_age_embolization` | 15 | assumption | none | 6 to 28 | 9 to 22 | [PMID 19386691](../SOURCES.md#pmid-19386691), [PMID 39789946](../SOURCES.md#pmid-39789946) |
| `cost_bavm_treatment` | 27,795.93 | derived | 2024 | 9,702.17 to 64,811 | 9,702.17 to 55,591.86 | [PMID 38788230](../SOURCES.md#pmid-38788230), `web:cms-msdrg-v41`, `web:cms-inpatient-by-drg-2024`, `web:cms-physician-by-service-2024`, `web:cms-outpatient-by-service-2024` |
| `mean_age_bavm_treatment` | 8 | assumption | none | 3 to 18 | 5 to 14 | [PMID 38816017](../SOURCES.md#pmid-38816017) |
| `p_worsening_bavm_treatment` | 0.09 | published | none | 0.03 to 0.2 | 0.05 to 0.15 | [PMID 28973426](../SOURCES.md#pmid-28973426) |
| `qaly_loss_bavm_worsening` | 3 | assumption | none | 1 to 6 | 1.5 to 5 | none named |
| `cost_annual_visit` | 222.39 | derived | 2026 | 150 to 900 | 180 to 500 | `web:cms-pfs-2026-mirror` |
| `child_follow_years` | 18 | assumption | none | 10 to 18 | 12 to 18 | none named |
| `adult_visit_per_year` | 0.5 | assumption | none | 0.2 to 1 | 0.3 to 0.8 | none named |
| `horizon` | 80 | assumption | none | none | none | none named |
| `cost_confirmation_counselling` | 398.61 | derived | 2024 | 213.67 to 1,059.94 | 398.61 to 1,059.94 | `web:cms-physician-by-service-2024` |
| `util_decrement_hht` (read; no effect at the base case) | 0.11 | derived | none | 0.06 to 0.16 | 0.08 to 0.14 | [PMID 28114930](../SOURCES.md#pmid-28114930) |
| `share_recoverable_early_mgmt` | 0 | assumption | none | 0 to 0.3 | none | [PMID 41843464](../SOURCES.md#pmid-41843464), [PMID 29171658](../SOURCES.md#pmid-29171658) |
| `cost_early_mgmt_shift` | 0 | assumption | none | 0 to 3,214 | none | [PMID 29171658](../SOURCES.md#pmid-29171658), [PMID 41843464](../SOURCES.md#pmid-41843464), [PMID 40600700](../SOURCES.md#pmid-40600700) |
| `harm_qaly_per_child_ct` | 0.003 | assumption | none | 0.0005 to 0.01 | 0.001 to 0.006 | [PMID 23754213](../SOURCES.md#pmid-23754213) |
| `harm_qaly_per_sedated_mri` | 0.0005 | assumption | none | 0 to 0.003 | 0 to 0.002 | none named |
| `harm_qaly_result_anxiety` | 0.01 | assumption | none | 0 to 0.05 | 0 to 0.03 | [PMID 38816017](../SOURCES.md#pmid-38816017), [PMID 18762606](../SOURCES.md#pmid-18762606), [PMID 34424265](../SOURCES.md#pmid-34424265) |
| `harm_qaly_embolization` | 0.01 | assumption | none | 0.002 to 0.04 | 0.004 to 0.025 | [PMID 15580209](../SOURCES.md#pmid-15580209) |
| `uptake` (not read by the function) | 0.77 | derived | none | none | none | [PMID 41068466](../SOURCES.md#pmid-41068466) |
| `sens_short_variant` (not read by the function) | 0.9 | derived | none | none | none | [PMID 25674101](../SOURCES.md#pmid-25674101), [PMID 20414677](../SOURCES.md#pmid-20414677) |
| `share_known_family` | 0.2 | derived | none | 0.1 to 0.75 | 0.2 to 0.75 | [PMID 42410718](../SOURCES.md#pmid-42410718), [PMID 41610956](../SOURCES.md#pmid-41610956) |

**Worked example.** $L_P = 0.9336$ QALYs per PAVM event and $L_I = 5.9046$ per hemorrhage. Per gene: ENG $\Delta Q$ 0.028548, $\Delta C$ 9,486.21 (PAVM events avoided 0.033830, hemorrhages 0.004596, harms 0.03017, screens and visits after the unknown share 6,117.82); ACVRL1 −0.001403 and 7,177.25 (harms 0.01621 exceed the benefit); SMAD4 0.012083 and 8,644.87. Yield weights 0.41013, 0.53379, 0.05609 give $\Delta Q = 0.011638$, $\Delta C = 8{,}206.55$. Code: identical per gene and for the row. Match.

**Outputs.**
- Registry row `ped018` (rank 18); slot status `modeled`.
- Code output per child with a reported result (2024 USD): incremental QALY 0.011638; total cost 8,206.55; household cost 0.00; payer cost 8,206.55.
- Registry figures (2024 USD, λ = 100,000): person NMB `net_monetary_benefit` = 1,164; full-cost NMB `net_monetary_benefit_full_cost` = -7,043.
- Engine row `carrier_ped_ped018_eng` (2019 USD, payer cost × f_p(2024) = 0.88396): person `nmb` = 2,850.00; `nmb_full_cost` = -5,535.43; `max_age` 6.0; priced: when the row fires, its `nmb` joins the decisions and the research-value sum, subject to `one_per_decision` and the additivity guard; decision key `ped_ped018_eng`.
- Engine row `carrier_ped_ped018_acvrl1` (2019 USD, payer cost × f_p(2024) = 0.88396): person `nmb` = -140.00; `nmb_full_cost` = -6,484.40; `max_age` 6.0; priced: when the row fires, its `nmb` joins the decisions and the research-value sum, subject to `one_per_decision` and the additivity guard; decision key `ped_ped018_acvrl1`.
- Engine row `carrier_ped_ped018_smad4` (2019 USD, payer cost × f_p(2024) = 0.88396): person `nmb` = 1,210.00; `nmb_full_cost` = -6,431.72; `max_age` 6.0; conditional ledger (not in any total); decision key `ped_ped018_smad4`.
- Grade (`data/pediatric_registry/research_grade.json`): `DEVELOPMENTAL`; top drivers `share_recoverable_early_mgmt`, `cost_annual_visit`, `harm_qaly_result_anxiety`; unsourced drivers `share_recoverable_early_mgmt`, `harm_qaly_result_anxiety`; sign-crossing inputs `share_recoverable_early_mgmt`.
- Largest one-way swings (`one_way`, full-cost NMB; break-evens in the stored, unrestated units): `share_recoverable_early_mgmt` 0 to 0.3: full-cost NMB -7,043 to 22,533, break-even 0.0714388; `cost_annual_visit` 150 to 900: full-cost NMB -5,919 to -17,563; `harm_qaly_result_anxiety` 0 to 0.05: full-cost NMB -6,043 to -11,043.
- PSA, 20,000 triangular draws (`psa_full_cost`): mean full-cost NMB -6,936, 95% interval -11,884 to -1,573, P(NMB > 0) 0.008; person perspective (`psa`): mean 1,874, P(> 0) 0.884.
- Value per newborn screened (NMB × yield 0.0002441): person 0.2841, full cost -1.7192; full cost at the yield's low and high ends -1.2219 and -3.5989.
- Surfaces: see B.0.8 (the engine row's surfaces and ledger).
- The ACVRL1 row is priced with a negative person value (−140 in the engine).
- Scenario "earlier epistaxis management recovers 5%, at the \$3,214 iron-cost bound": $\Delta Q$ 0.0609, payer 11,099.15, full-cost NMB −5,006.

<a id="b031"></a>
### Ornithine transcarbamylase deficiency (OTC, X-linked)

**Decision:** ammonia monitoring, an emergency plan, protein restriction, chronic scavenger and early transplant for severe disease after a genomic result; neonatal-onset hemizygous males, late-onset males and heterozygous females valued apart. Held: `modelled_not_wired` (X-linked) and not built by the engine.

**Where:** `econ/research/pediatric_models.py` (`otc`, `_otc_groups`, `_otc_p_onset_after`, `_otc_loss`, `_otc_annuity`, `otc_by_group`, `OTC_BASE`, `_revise_otc`). Reachability: tools only; no engine row.

**Equations.** Group yields per birth: $y_{nm} = c\,s_{nm}$, $y_{lm} = \beta\,q_m$, $y_f = (1-\beta)\,q_f$ ($c$ `clinical_incidence`, $s_{nm}$ `share_nm`, $\beta$ `male_birth_fraction`, $q_m$, $q_f$ `gnomad_male_freq`, `gnomad_female_freq`). Penetrances paired with them: $\pi_m = \min(1,\ c\,s_{lm}/y_{lm})$, $\pi_f = \min(1,\ c\,s_{sf}/y_f)$. QALYs lost from age $a$: $\Lambda_D(a) = u_n\,A(H - a, a)$ (death), $\Lambda_N(a) = (u_n - u_{ndi})\,A(H - a, a)$ (impairment).

Neonatal-onset males. $S(d)$ is the share whose first crisis comes after day $d$, piecewise uniform through the onset split (`onset_le2d`, `onset_3_7d`, `onset_gt7d`), and $S(d) = 0$ for $d > 28$. With $f$ `f_known_nm`, $\omega$ `causal_weight`, scale $\theta = (1-f)\,S(R)\,p_a\,\omega$ ($R$ `result_day`, $p_a$ `p_act`), usual mortality and impairment $m_u$, $i_u$ and their early-treated values $m_e = m_u(1 - \epsilon_d)$, $i_e = i_u(1 - \epsilon_n)$:

$$
Q_{nm} = \theta\big[(m_u - m_e)\,\Lambda_D(0) + ((1-m_u)\,i_u - (1-m_e)\,i_e)\,\Lambda_N(0)\big] - (1-f)\,S(R)\,q_{anx}
$$

$$
C_{nm} = (1-f)\,S(R)\big[C_k + c_m\,A(n_m, 0)\big] + C_g - \theta\,\phi_n\,c_{cn} + \theta\,(m_u - m_e)\big[p_{lt}\,c_{lt} + (1 - p_{lt})\,c_{scav}\,A(H, 0)\big]
$$

(the last term is the lifelong care of the extra survivors: a transplant share $p_{lt}$ at $c_{lt}$, the rest on scavenger; $\phi_n$ `crisis_avoided_share`, $c_{cn}$ `cost_crisis_neonatal`, $p_{lt}$ `p_lt`, $c_{lt}$ `cost_lt`). At the base turnaround $R = 34 > 28$, so $S(R) = 0$, $\theta = 0$, and the neonatal group contributes only the counseling cost $C_g$.

Late-onset males and females (penetrance $\pi$, early-start share $e_s$), with $f$ `f_known_other`, first-crisis age $a_c$, $\mathcal L(a) = f_D\,\Lambda_D(a) + (1 - f_D)\,f_N\,\Lambda_N(a)$ and prevention $\psi = p_{fc}\,\omega$:

$$
Q = (1-f)\big[\pi\,\psi\,\mathcal L(a_c) + (1-\pi)\,p_{lc}\,p_{pl}\,\omega\,\mathcal L(a_{50}) - q_{anx} - e_s\,d_{tx}\,T\big], \qquad T = A(H, 0) - \pi\,p_{tu}\,A(H - a_{dx}, a_{dx})
$$

$$
C = (1-f)\big[C_k + c_m A(n_m, 0)\big] + C_g + (1-f)\,c_{scav}\,e_s\,T - (1-f)\,\pi\,\psi\,c_{cl}\,\phi_l\,v^{a_c}
$$

The row is the yield-weighted mean over the three groups. Symbols: $f_D$, $f_N$ `fc_death`, `fc_ndi`; $p_{fc}$ `p_prevent_fc`; $p_{lc}$ `p_late_crisis`; $a_{50}$ `age_late_crisis`; $p_{pl}$ `p_prevent_late`; $d_{tx}$ `tx_disutility`; $p_{tu}$ `p_tx_usual`; $a_{dx}$ `age_dx_usual`; $e_s$ `early_start_male` or `early_start_female` (both 0 at base, decision D-011 for males); $C_k$ `confirm_cost`; $c_m$, $n_m$ `monitor_cost_year`, `monitor_years`; $C_g$ `counselling_cost`; $c_{scav}$ `cost_scav_year`; $c_{cl}$, $\phi_l$ `cost_crisis_late`, `crisis_avoided_share_late`; $u_n$, $u_{ndi}$ `u_norm`, `u_ndi`; $q_{anx}$ `anxiety_qaly`; $H$ `horizon`.

| Symbol (code key) | Value | Tier | Price year (value in 2024 USD) | One-way range | PSA range | Source as the code cites it |
|---|---|---|---|---|---|---|
| `clinical_incidence` | 1.77e-05 | published | none | 1.12e-05 to 2.86e-05 | 1.3e-05 to 2.3e-05 | [PMID 23972786](../SOURCES.md#pmid-23972786) |
| `share_nm` | 0.244444 | derived | none | 0.1 to 0.35 | 0.15 to 0.3 | [PMID 25958381](../SOURCES.md#pmid-25958381) |
| `share_lom` | 0.288889 | derived | none | 0.15 to 0.45 | 0.2 to 0.38 | [PMID 25958381](../SOURCES.md#pmid-25958381) |
| `share_symf` | 0.466667 | derived | none | 0.3 to 0.6 | 0.38 to 0.55 | [PMID 25958381](../SOURCES.md#pmid-25958381) |
| `male_birth_fraction` | 0.512 | assumption | none | none | none | none named |
| `gnomad_male_freq` | 3.92e-05 | derived | none | 1.4e-05 to 0.0001 | 2.5e-05 to 6e-05 | `web:gnomad-v4` |
| `gnomad_female_freq` | 8.18e-05 | derived | none | 4.9e-05 to 0.0002 | 5.5e-05 to 0.00012 | [PMID 37593415](../SOURCES.md#pmid-37593415), `web:gnomad-v4` |
| `uptake` (not read by the function) | 0.72 | published | none | none | none | [PMID 39446378](../SOURCES.md#pmid-39446378) |
| `sensitivity` (not read by the function) | 0.85 | proxy_published | none | none | none | [PMID 25958381](../SOURCES.md#pmid-25958381) |
| `result_day` (read; no effect at the base case) | 34 | proxy_published | none | 3 to 45 | 13 to 45 | [PMID 39446378](../SOURCES.md#pmid-39446378), [PMID 41068466](../SOURCES.md#pmid-41068466) |
| `p_act` (read; no effect at the base case) | 0.9 | assumption | none | 0.5 to 1 | 0.7 to 1 | none named |
| `onset_le2d` (read; no effect at the base case) | 0.552632 | derived | none | 0.35 to 0.7 | 0.45 to 0.62 | [PMID 22901741](../SOURCES.md#pmid-22901741) |
| `onset_3_7d` (read; no effect at the base case) | 0.289474 | derived | none | 0.15 to 0.45 | 0.2 to 0.38 | [PMID 22901741](../SOURCES.md#pmid-22901741) |
| `onset_gt7d` (read; no effect at the base case) | 0.157895 | derived | none | 0.05 to 0.3 | 0.1 to 0.22 | [PMID 22901741](../SOURCES.md#pmid-22901741), [PMID 10064660](../SOURCES.md#pmid-10064660) |
| `f_known_nm` (read; no effect at the base case) | 0.222222 | derived | none | 0.05 to 0.45 | 0.1 to 0.35 | [PMID 25958381](../SOURCES.md#pmid-25958381) |
| `f_known_other` | 0.284 | derived | none | 0.1 to 0.5 | 0.18 to 0.4 | [PMID 30740724](../SOURCES.md#pmid-30740724) |
| `mort_usual_nm` (read; no effect at the base case) | 0.32 | proxy_published | none | 0.14 to 0.9 | 0.14 to 0.6 | [PMID 18647279](../SOURCES.md#pmid-18647279), [PMID 25135652](../SOURCES.md#pmid-25135652), [PMID 22167275](../SOURCES.md#pmid-22167275), [PMID 25958381](../SOURCES.md#pmid-25958381) |
| `ndi_usual_nm` (read; no effect at the base case) | 0.5 | proxy_published | none | 0.3 to 0.8 | 0.4 to 0.6 | [PMID 22901741](../SOURCES.md#pmid-22901741), [PMID 10064660](../SOURCES.md#pmid-10064660) |
| `early_effect_death` (read; no effect at the base case) | 0.9 | derived | none | 0.2 to 1 | 0.4 to 0.95 | [PMID 25958381](../SOURCES.md#pmid-25958381) |
| `early_effect_ndi` (read; no effect at the base case) | 0.7 | assumption | none | 0.2 to 0.95 | 0.4 to 0.85 | [PMID 25958381](../SOURCES.md#pmid-25958381) |
| `causal_weight` | 0.5 | assumption | none | 0.1 to 1 | 0.25 to 0.85 | [PMID 25958381](../SOURCES.md#pmid-25958381), [PMID 33840128](../SOURCES.md#pmid-33840128), [PMID 22901741](../SOURCES.md#pmid-22901741), [PMID 39299137](../SOURCES.md#pmid-39299137), [PMID 38054409](../SOURCES.md#pmid-38054409), [PMID 30740724](../SOURCES.md#pmid-30740724) |
| `fc_death` | 0.11 | proxy_published | none | 0.03 to 0.25 | 0.06 to 0.18 | [PMID 25135652](../SOURCES.md#pmid-25135652), [PMID 25958381](../SOURCES.md#pmid-25958381) |
| `fc_ndi` | 0.13 | derived | none | 0.05 to 0.3 | 0.08 to 0.2 | [PMID 25958381](../SOURCES.md#pmid-25958381) |
| `age_first_crisis` | 6 | derived | none | 1.3 to 28 | 2 to 12 | [PMID 25958381](../SOURCES.md#pmid-25958381) |
| `p_prevent_fc` | 0.6 | assumption | none | 0.2 to 0.67 | 0.35 to 0.67 | [PMID 25958381](../SOURCES.md#pmid-25958381), [PMID 30740724](../SOURCES.md#pmid-30740724) |
| `p_late_crisis` | 0.04 | derived | none | 0.01 to 0.1 | 0.02 to 0.07 | [PMID 38634223](../SOURCES.md#pmid-38634223) |
| `age_late_crisis` | 50 | published | none | 30 to 65 | 40 to 60 | [PMID 38634223](../SOURCES.md#pmid-38634223) |
| `p_prevent_late` | 0.5 | assumption | none | 0.1 to 0.9 | 0.25 to 0.75 | [PMID 40081191](../SOURCES.md#pmid-40081191) |
| `age_dx_usual` (read; no effect at the base case) | 6 | derived | none | 1.3 to 28 | 2 to 12 | [PMID 25958381](../SOURCES.md#pmid-25958381) |
| `p_tx_usual` (read; no effect at the base case) | 0.6 | assumption | none | 0.3 to 0.9 | 0.4 to 0.8 | none named |
| `early_start_male` | 0 | assumption | none | 0 to 0.5 | 0 to 0.15 | [PMID 41108081](../SOURCES.md#pmid-41108081) |
| `early_start_female` | 0 | assumption | none | 0 to 0.14 | 0 to 0.05 | [PMID 25958381](../SOURCES.md#pmid-25958381), [PMID 38634223](../SOURCES.md#pmid-38634223) |
| `tx_disutility` (read; no effect at the base case) | 0.01 | assumption | none | 0 to 0.05 | 0 to 0.03 | [PMID 34694515](../SOURCES.md#pmid-34694515), [PMID 41954389](../SOURCES.md#pmid-41954389) |
| `anxiety_qaly` | 0.01 | assumption | none | 0 to 0.05 | 0 to 0.03 | none named |
| `u_norm` | 0.9 | assumption | none | 0.85 to 0.95 | 0.87 to 0.93 | none named |
| `u_ndi` | 0.55 | derived | none | 0.35 to 0.7 | 0.45 to 0.65 | [PMID 19394030](../SOURCES.md#pmid-19394030) |
| `horizon` | 80 | assumption | none | none | none | none named |
| `confirm_cost` | 338.9 | derived | 2026 | 301.35 to 1,340 | 320 to 840 | `web:cms-clfs-2026` |
| `monitor_cost_year` | 150.5 | derived | 2024 | 150 to 1,500 | 150.5 to 800 | `web:cms-physician-by-service-2024` |
| `monitor_years` | 18 | assumption | none | 5 to 18 | 8 to 18 | none named |
| `counselling_cost` | 160.28 | derived | 2024 | 100 to 800 | 150 to 500 | `web:cms-physician-by-service-2024` |
| `cost_scav_year` (read; no effect at the base case) | 55,600 | derived | 2024 | 15,000 to 400,000 | 30,000 to 150,000 | `web:medicaid-sdud-2024` |
| `cost_crisis_neonatal` (read; no effect at the base case) | 150,000 | assumption | none | 55,000 to 500,000 | 80,000 to 300,000 | [PMID 38535617](../SOURCES.md#pmid-38535617) |
| `crisis_avoided_share` (read; no effect at the base case) | 0.7 | assumption | none | 0.3 to 1 | 0.4 to 0.9 | none named |
| `cost_crisis_late` | 14,516.22 | derived | 2024 | 9,000 to 40,000 | 9,000 to 14,516.22 | `web:cms-inpatient-by-drg-2024` |
| `crisis_avoided_share_late` | 1 | assumption | none | none | none | none named |
| `p_lt` (read; no effect at the base case) | 0.4 | assumption | none | 0.1 to 0.7 | 0.2 to 0.6 | [PMID 34232532](../SOURCES.md#pmid-34232532), [PMID 38053940](../SOURCES.md#pmid-38053940) |
| `cost_lt` (read; no effect at the base case) | 150,836 | published | none | 100,000 to 512,124 | 120,000 to 300,000 | [PMID 38535617](../SOURCES.md#pmid-38535617), [PMID 36747344](../SOURCES.md#pmid-36747344) |

**Worked example.** Late-onset males: yield $2.0070\times10^{-5}$, $\pi_m = 0.2548$, loss per crisis 3.4572, $Q$ 0.185361, $C$ 1,219.69. Females: yield $3.9918\times10^{-5}$, $\pi_f = 0.2069$, $Q$ 0.150043, $C$ 1,344.64. Neonatal males: yield $4.3267\times10^{-6}$, $S(34) = 0$, $Q$ 0, $C$ 160.28. Weighted: $\Delta Q = 0.150970$, $\Delta C = 1{,}225.97$. Code: identical by group and for the row. Match.

**Outputs.**
- Registry row `ped091` (rank 91); slot status `modelled_not_wired`; reason: X-linked: no sex-aware state reading for pediatric rows; the three groups are different diseases and are valued apart.
- Code output per child with a reported result (2024 USD): incremental QALY 0.150970; total cost 1,225.97; household cost 0.00; payer cost 1,225.97.
- Registry figures (2024 USD, λ = 100,000): person NMB `net_monetary_benefit` = 15,097; full-cost NMB `net_monetary_benefit_full_cost` = 13,871.
- No engine row: X-linked, so `pediatric_registry_values.build` skips it (no X-linked state reading).
- Grade (`data/pediatric_registry/research_grade.json`): `DEVELOPMENTAL`; top drivers `early_start_male`, `early_start_female`, `causal_weight`; unsourced drivers `early_start_male`, `early_start_female`, `causal_weight`; sign-crossing inputs `early_start_male`, `early_start_female`.
- Largest one-way swings (`one_way`, full-cost NMB; break-evens in the stored, unrestated units): `early_start_male` 0 to 0.5: full-cost NMB 13,871 to -153,140, break-even 0.0415273; `early_start_female` 0 to 0.14: full-cost NMB 13,871 to -81,643, break-even 0.0203316; `causal_weight` 0.1 to 1: full-cost NMB 825 to 30,179.
- PSA, 20,000 triangular draws (`psa_full_cost`): mean full-cost NMB -28,543, 95% interval -92,940 to 8,965, P(NMB > 0) 0.106; person perspective (`psa`): mean 14,055, P(> 0) 1.0.
- Value per newborn screened (NMB × yield 6.432e-05): person 0.971, full cost 0.8921; full cost at the yield's low and high ends 0.4911 and 2.124.
- Surfaces: see B.0.8 (the engine row's surfaces and ledger).
- The top-line mean averages three groups, one of them zero (`top_line_note`: "not a result; see by_gene"). Scenarios: "rapid result (13 days)" $\Delta Q$ 0.1772 (the neonatal group starts to count), full-cost NMB +15,939; "chronic scavenger for 5% of screen-detected attenuated males" NMB −2,830.

<a id="b032"></a>
### Hereditary fructose intolerance (ALDOB)

**Decision:** targeted confirmation in the child and both parents, then a fructose, sucrose and sorbitol free diet before weaning, an emergency plan and dietitian follow-up after a genomic result, against diet after symptoms (median diagnosis about 1 year). Held: `modelled_not_wired` (the sign turns on `u_diet` and `p_present`); in `HELD_VALUES`.

**Where:** `econ/research/pediatric_models_wave1.py` (`hfi`, `_hfi_payer_model`, `_hfi_household`, `_hfi_shares`, `_hfi_undiagnosed_at_result`, `HFI_BASE`; registered by `register`; `HOUSEHOLD["hfi"]`). Reachability: tools only; held row only.

**Equations.** With $a_s$ `a_screen`, $a_w$ `a_win`, $e_6$ `e_first6w`, $c_e$ `credit_early`:

$$
\alpha = \max\Big(0,\ \frac{a_w - a_s}{a_w}\Big), \qquad \text{cr} = (1 - e_6) + e_6\,\alpha + e_6\,(1 - \alpha)\,c_e
$$

`cr` is the credited share of presenters' crises. With the 2026-10-18 split switched on (`credit_split` = 1), the share still undiagnosed at the result is $u_x = 1 - e_6(1 - \alpha)\,p_{sev}$. All annuities use $r$ = `disc`:

$$
D = a(a_{wean} \to a_{dx}), \qquad Q_{die} = u_L\,a(a_{death} \to L), \qquad \text{SL} = p_{sev}\big[(1 - \text{cfr})\,q_{sev} + \text{cfr}\,Q_{die}\big]
$$

$$
G = \text{cr}\cdot\text{SL} + u_x\,D\,(u_{symp} - u_{diet}) + u_x\,p_{rv}\big[(1 - \text{cfr})\,q_{sev} + \text{cfr}\,Q_{die}\big]
$$

$$
\Delta Q = p_t\big[m\,G - (1 - m)\,w_{np}\,u_{diet}\,a(a_s \to L) + (1 - m)\,b_{np}\big] - q_{anx}
$$

Payer cost and household cost:

$$
C_{payer} = C_k + C_g + p_t\Big[m\,u_x\,c_f\,a(a_s \to a_{dx}) + (1-m)\,c_f\,a(a_s \to a_s + n_{np}) - m\big(\text{cr}\,p_{sev}\,c_{cr}\,v^{a_{wean}} + u_x\,c_o\,v^{a_{dx}} + u_x\,p_{rv}\,c_{cr}\,v^{a_{rv}}\big)\Big]
$$

$$
C_{hh} = p_t\big[m\,u_x\,h\,a(a_s \to a_{dx}) + (1-m)\,w_{np}\,h\,a(a_s \to L)\big]
$$

The registered function returns $C_{payer} + C_{hh}$, so `split` recovers the author's payer cost exactly. Symbols: $m$ `p_present`; $p_{sev}$ `p_sev`; cfr `cfr_sev`; $q_{sev}$ `q_sev`; $u_L$ `u_life`; $a_{death}$ `a_death`; $L$ `life_exp`; $u_{symp}$, $u_{diet}$ `u_symp`, `u_diet`; $p_{rv}$ `p_rv_crisis` (0); $a_{rv}$ `a_rv`; $w_{np}$ `w_np`; $b_{np}$ `b_np`; $p_t$ `p_true`; $q_{anx}$ `anx_qaly`; $C_k$, $C_g$ `c_confirm`, `c_counsel`; $c_f$ `c_follow_year`; $n_{np}$ `follow_years_np`; $c_{cr}$ `c_crisis`; $c_o$ `c_odyssey`; $h$ `hh_diet_year`; $a_{wean}$, $a_{dx}$ `a_wean`, `a_dx`.

| Symbol (code key) | Value | Tier | Price year (value in 2024 USD) | One-way range | PSA range | Source as the code cites it |
|---|---|---|---|---|---|---|
| `disc` | 0.03 | assumption | none | none | none | none named |
| `life_exp` | 78.4 | published | none | 70 to 85 | 75 to 82 | [PMID 41661677](../SOURCES.md#pmid-41661677) |
| `a_screen` | 0.0930869 | proxy_published | none | 0.00821355 to 0.123203 | 0.0355921 to 0.123203 | [PMID 39446378](../SOURCES.md#pmid-39446378), [PMID 41068466](../SOURCES.md#pmid-41068466) |
| `a_win` | 0.115 | derived | none | 0.08 to 0.2 | 0.1 to 0.15 | [PMID 738900](../SOURCES.md#pmid-738900) |
| `e_first6w` | 0.06 | derived | none | 0.051 to 0.55 | 0.051 to 0.2 | [PMID 33198077](../SOURCES.md#pmid-33198077), [PMID 738900](../SOURCES.md#pmid-738900) |
| `credit_split` (read; no effect at the base case) | 1 | assumption | none | none | none | none named |
| `p_rv_crisis` | 0 | assumption | none | 0 to 0.1 | none | `web:dailymed-rotavirus` |
| `a_rv` (read; no effect at the base case) | 0.166667 | published | none | none | none | `web:dailymed-rotavirus` |
| `credit_early` | 0 | assumption | none | 0 to 0.5 | 0 to 0.25 | none named |
| `a_wean` | 0.5 | derived | none | 0.33 to 0.6 | 0.4 to 0.55 | [PMID 41829941](../SOURCES.md#pmid-41829941), [PMID 42206297](../SOURCES.md#pmid-42206297) |
| `a_dx` | 2.5 | published | none | 0.7 to 6 | 1 to 4 | [PMID 31591370](../SOURCES.md#pmid-31591370) |
| `p_present` | 0.598 | derived | none | 0.29 to 0.99 | 0.29 to 0.75 | [PMID 36028839](../SOURCES.md#pmid-36028839), `web:risteys-e4-fruct`, `web:statfin-12dj`, `web:gnomad-v4` |
| `p_sev` | 0.048 | assumption | none | 0.031 to 0.074 | 0.031 to 0.074 | [PMID 42275577](../SOURCES.md#pmid-42275577), [PMID 16737880](../SOURCES.md#pmid-16737880), [PMID 33317098](../SOURCES.md#pmid-33317098) |
| `q_sev` | 0.1 | assumption | none | 0.01 to 1 | 0.03 to 0.5 | [PMID 37207065](../SOURCES.md#pmid-37207065), [PMID 35398868](../SOURCES.md#pmid-35398868) |
| `cfr_sev` | 0.266667 | proxy_published | none | 0 to 0.551 | 0.078 to 0.4 | [PMID 738900](../SOURCES.md#pmid-738900), [PMID 37207065](../SOURCES.md#pmid-37207065), [PMID 35398868](../SOURCES.md#pmid-35398868), [PMID 36028839](../SOURCES.md#pmid-36028839) |
| `a_death` | 0.5 | assumption | none | 0.1 to 3 | 0.3 to 1.5 | [PMID 36052111](../SOURCES.md#pmid-36052111) |
| `u_life` | 0.9 | assumption | none | 0.8 to 0.95 | 0.85 to 0.93 | [PMID 37757598](../SOURCES.md#pmid-37757598) |
| `u_symp` | 0.149 | proxy_published | none | 0 to 0.27 | 0.01 to 0.15 | [PMID 33663388](../SOURCES.md#pmid-33663388), [PMID 20423498](../SOURCES.md#pmid-20423498) |
| `u_diet` | 0.01 | assumption | none | 0 to 0.09 | 0 to 0.03 | [PMID 37757598](../SOURCES.md#pmid-37757598), [PMID 31399332](../SOURCES.md#pmid-31399332), [PMID 34842989](../SOURCES.md#pmid-34842989), [PMID 40505295](../SOURCES.md#pmid-40505295) |
| `w_np` | 0.5 | assumption | none | 0 to 1 | 0.2 to 0.8 | none named |
| `b_np` | 0 | assumption | none | 0 to 0.05 | 0 to 0.02 | [PMID 3116878](../SOURCES.md#pmid-3116878), [PMID 3378502](../SOURCES.md#pmid-3378502), [PMID 8259868](../SOURCES.md#pmid-8259868) |
| `follow_years_np` | 18 | assumption | none | 5 to 60 | 10 to 30 | none named |
| `p_true` | 0.95 | assumption | none | 0.8 to 1 | 0.9 to 1 | none named |
| `anx_qaly` | 0.005 | assumption | none | 0 to 0.03 | 0 to 0.015 | none named |
| `c_confirm` | 554.82 | derived | 2024 | 450 to 1,500 | 450 to 1,000 | `web:cms-physician-by-service-2024` |
| `c_counsel` | 160.28 | derived | 2024 | 0 to 1,000 | 100 to 600 | `web:cms-physician-by-service-2024` |
| `c_follow_year` | 278.79 | derived | 2024 | 150.5 to 800 | 150.5 to 800 | `web:cms-physician-by-service-2024` |
| `c_crisis` | 12,634.42 | derived | 2024 | 7,830.14 to 18,914.53 | 7,830.14 to 18,914.53 | `web:cms-inpatient-by-drg-2024` |
| `c_odyssey` | 758.67 | derived | 2024 | 758.67 to 4,200 | 758.67 to 4,200 | `web:cms-physician-by-service-2024` |
| `hh_diet_year` | 300 | assumption | none | 0 to 1,500 | 100 to 800 | [PMID 35854131](../SOURCES.md#pmid-35854131) |
| `assay_sensitivity` (not read by the function) | 0.865 | derived | none | none | none | [PMID 23430936](../SOURCES.md#pmid-23430936), [PMID 31591370](../SOURCES.md#pmid-31591370), [PMID 18541450](../SOURCES.md#pmid-18541450) |
| `uptake` (not read by the function) | 0.72 | proxy_published | none | none | none | [PMID 39446378](../SOURCES.md#pmid-39446378) |

**Worked example.** $\alpha = 0.19055$, cr $= 0.95143$, $u_x = 0.99767$, $D = 1.8854$, $Q_{die} = 26.604$, SL $= 0.048 \times 7.1678 = 0.34405$; $G = 0.95143 \times 0.34405 + 0.99767 \times 1.8854 \times 0.139 = 0.58880$; non-presenters' diet burden $0.5 \times 0.01 \times a(0.093 \to 78.4) = 0.14979$; $\Delta Q = 0.95 \times (0.598 \times 0.58880 - 0.402 \times 0.14979) - 0.005 = 0.272294$. $C_{payer} = 1{,}813.77$, $C_{hh} = 2{,}104.27$. Code: 0.272294, total 3,918.04, household 2,104.27. Match.

**Outputs.**
- Registry row `ped050` (rank 50); slot status `modelled_not_wired`; reason: the sign of the result turns on the unmeasured yearly utility loss of the fructose-free diet (u_diet 0.01, range 0 to 0.09, break-even 0.044); the share of reported children who present (p_present 0.598, derived from Finnish registry counts) also turns it inside its range (break-even 0.30); the only fatality rate is one 1978 hospital series (4 of 15); kept as research, not priced.
- Code output per child with a reported result (2024 USD): incremental QALY 0.272294; total cost 3,918.04; household cost 2,104.27; payer cost 1,813.77.
- Registry figures (2024 USD, λ = 100,000): person NMB `net_monetary_benefit` = 25,125; full-cost NMB `net_monetary_benefit_full_cost` = 23,311.
- Engine row `carrier_ped_ped050` (2019 USD, payer cost × f_p(2024) = 0.88396): person `nmb` = 25,369.91; `nmb_full_cost` = 23,766.61; `max_age` 18.0; held (shown by `held_rows` only, never summed); decision key `ped_ped050`.
- Grade (`data/pediatric_registry/research_grade.json`): `DEVELOPMENTAL`; top drivers `u_diet`, `p_present`, `p_rv_crisis`; unsourced drivers `u_diet`, `p_rv_crisis`; sign-crossing inputs `u_diet`, `p_present`.
- Largest one-way swings (`one_way`, full-cost NMB; break-evens in the stored, unrestated units): `u_diet` 0 to 0.09: full-cost NMB 30,100 to -31,000, break-even 0.0443371; `p_present` 0.29 to 0.99: full-cost NMB -720 to 53,896, break-even 0.299225; `p_rv_crisis` 0 to 0.1: full-cost NMB 23,311 to 64,649.
- PSA, 20,000 triangular draws (`psa_full_cost`): mean full-cost NMB 10,379, 95% interval -12,510 to 32,857, P(NMB > 0) 0.826; person perspective (`psa`): mean 13,122, P(> 0) 0.889.
- Value per newborn screened (NMB × yield 2.22e-05): person 0.5578, full cost 0.5175; full cost at the yield's low and high ends 0.1678 and 1.049.
- Surfaces: see B.0.8 (the engine row's surfaces and ledger).

<a id="b033"></a>
### Stickler syndrome (COL2A1 type 1 priced; COL11A1 type 2 held)

**Decision:** bilateral prophylactic retinopexy by age 5 for accepting families, eye surveillance, audiology and orthopedic review after a genomic result, against the same care only after recognition (usually after a first detachment). The engine prices COL2A1 loss-of-function carriers (`lof_only`, `max_age` 1.0); COL11A1 is held (`gene_not_wired`).

**Where:** `econ/research/pediatric_models_wave1.py` (`stickler`, `stickler_col2a1`, `stickler_col11a1`, `_stickler_model`, `_stickler_view`, `STICKLER_BASE` built by `_stickler_build_base` and revised in place; `STICKLER_AUTHORED_OVERRIDES` reproduces the author's draft). Reachability: tools only; frozen per-gene slots in production.

**Equations.** For one eye-risk class (type 2 reads the `t2_` keys), with $L$ `life_expectancy`, $a_r$ `age_rd`, $A_r = a(a_r \to L)$, $\pi_p$ `p_poor_eye`:

$$
L_u = \pi_p\,d_u\,A_r, \qquad L_b = \big[\pi_p^2\,d_b + 2\pi_p(1 - \pi_p)\,d_u\big]A_r
$$

$$
e = u_p\,s_a\,\rho, \quad P^{u}_1 = p_{rd}, \quad P^{u}_b = p_{rd}\,p_{bil}\,(1 - f_{fp}\,\rho_f), \quad P^{s}_1 = p_{rd}(1 - e), \quad P^{s}_b = P^{s}_1\,p_{bil}\,(1 - u_p\,\rho^{*})
$$

with $\rho^* = \rho$ when `couple_fellow` = 1 (base) and $\rho_f$ otherwise. Losses $\ell_x = P^{x}_1 L_u + P^{x}_b (L_b - L_u)$:

$$
\Delta Q = s_u\,\pi\,(\ell_u - \ell_s) - q_l - s_u\,u_p\,q_h
$$

$$
\Delta C = C_v + C_k + s_u\Big[u_p\,(2 c_p + c_a)\,v^{a_{pro}} + u_p\,V\,c_e\,a(L) + \chi\big(u_p\,n_a\,c_{au}\,a(L) + c_o\big) - \pi\big((P^{u}_1 + P^{u}_b - P^{s}_1 - P^{s}_b)\,c_{rd}\,n_s\,v^{a_r} + P^{u}_1\,f_{fp}\,c_p\,v^{a_r}\big)\Big]
$$

The row is the yield-weighted mean of the two classes (`yield_col2a1`, `yield_col11a1`). Symbols: $d_u$, $d_b$ `d_uni`, `d_bil`; $u_p$ `uptake_pro`; $s_a$ `share_rd_after_pro_age`; $\rho$, $\rho_f$ `rrr`, `rrr_fellow`; $p_{rd}$, $p_{bil}$ `p_rd`, `p_bil`; $f_{fp}$ `fellow_pro_usual`; $s_u$ `share_unrecognised`; $\pi$ `pen`; $q_l$, $q_h$ `q_label`, `q_pro_harm`; $C_v$, $C_k$ `c_visit_gen`, `c_confirm_tests`; $c_p$, $c_a$ `c_pro_eye`, `c_anesth`; $a_{pro}$ `age_pro`; $V$, $c_e$ `visits_per_year`, `c_eye_visit`; $\chi$ `charge_nonocular`; $n_a$, $c_{au}$ `audio_per_year`, `c_audio_visit`; $c_o$ `c_ortho`; $c_{rd}$, $n_s$ `c_rd_surgery`, `surg_per_eye`.

| Symbol (code key) | Value | Tier | Price year (value in 2024 USD) | One-way range | PSA range | Source as the code cites it |
|---|---|---|---|---|---|---|
| `life_expectancy` | 78.4 | published | none | 70 to 85 | none | [PMID 41661677](../SOURCES.md#pmid-41661677) |
| `age_pro` | 5 | assumption | none | none | none | [PMID 40825394](../SOURCES.md#pmid-40825394), [PMID 34774838](../SOURCES.md#pmid-34774838) |
| `p_poor_eye` | 0.4 | derived | none | 0.2 to 0.7 | 0.3 to 0.6 | [PMID 26730175](../SOURCES.md#pmid-26730175), [PMID 35885933](../SOURCES.md#pmid-35885933), [PMID 36950302](../SOURCES.md#pmid-36950302) |
| `d_uni` | 0.037 | proxy_published | none | 0 to 0.1 | 0.01 to 0.06 | [PMID 27184381](../SOURCES.md#pmid-27184381), [PMID 10959467](../SOURCES.md#pmid-10959467) |
| `d_bil` | 0.238 | derived | none | 0.08 to 0.62 | 0.12 to 0.4 | [PMID 10959467](../SOURCES.md#pmid-10959467), [PMID 11222340](../SOURCES.md#pmid-11222340) |
| `q_label` | 0.005 | assumption | none | 0 to 0.03 | 0 to 0.015 | [PMID 40891872](../SOURCES.md#pmid-40891872), [PMID 18762606](../SOURCES.md#pmid-18762606), [PMID 34424265](../SOURCES.md#pmid-34424265) |
| `q_pro_harm` | 0.002 | assumption | none | 0 to 0.02 | 0 to 0.008 | [PMID 24793526](../SOURCES.md#pmid-24793526), [PMID 42785481](../SOURCES.md#pmid-42785481), [PMID 35885933](../SOURCES.md#pmid-35885933), [PMID 31856005](../SOURCES.md#pmid-31856005) |
| `uptake_pro` | 0.69 | proxy_published | none | 0.3 to 1 | 0.5 to 0.95 | [PMID 39675476](../SOURCES.md#pmid-39675476) |
| `fellow_pro_usual` | 0.2 | assumption | none | 0.025 to 0.381 | 0.05 to 0.381 | [PMID 36950302](../SOURCES.md#pmid-36950302), [PMID 24793526](../SOURCES.md#pmid-24793526), [PMID 40930209](../SOURCES.md#pmid-40930209) |
| `share_unrecognised` | 0.5 | assumption | none | 0.14 to 0.9 | 0.14 to 0.75 | [PMID 20179744](../SOURCES.md#pmid-20179744), [PMID 37180493](../SOURCES.md#pmid-37180493), [PMID 39675476](../SOURCES.md#pmid-39675476), [PMID 36950302](../SOURCES.md#pmid-36950302), [PMID 33951325](../SOURCES.md#pmid-33951325), [PMID 34611315](../SOURCES.md#pmid-34611315) |
| `visits_per_year` | 1 | assumption | none | 0.5 to 2 | 0.5 to 1.5 | [PMID 37180493](../SOURCES.md#pmid-37180493) |
| `audio_per_year` | 0.5 | assumption | none | 0 to 1 | 0 to 0.5 | [PMID 23110709](../SOURCES.md#pmid-23110709) |
| `charge_nonocular` | 1 | assumption | none | 0 to 1 | none | [PMID 40146061](../SOURCES.md#pmid-40146061), [PMID 37180493](../SOURCES.md#pmid-37180493) |
| `c_visit_gen` | 160.28 | derived | 2024 | 100 to 400 | none | `web:cms-physician-by-service-2024` |
| `c_confirm_tests` | 555.6 | proxy_published | 2026 | 300 to 3,000 | none | `web:cms-clfs-2026` |
| `c_eye_visit` | 124.79 | derived | 2024 | 80 to 400 | none | `web:cms-physician-by-service-2024` |
| `c_pro_eye` | 994 | proxy_published | 2013 (1,318.31) | 400 to 3,000 | 600 to 1,800 | [PMID 24411577](../SOURCES.md#pmid-24411577) |
| `c_anesth` | 255 | proxy_published | 2013 (338.198) | 150 to 1,500 | 200 to 800 | [PMID 24411577](../SOURCES.md#pmid-24411577) |
| `c_rd_surgery` | 8,206.24 | proxy_published | 2021 (8,808.73) | 3,000 to 20,000 | 5,000 to 12,000 | [PMID 37399975](../SOURCES.md#pmid-37399975) |
| `surg_per_eye` | 1.68 | proxy_published | none | 1 to 3 | 1.2 to 2.2 | [PMID 36950302](../SOURCES.md#pmid-36950302) |
| `c_audio_visit` | 52.18 | derived | 2024 | 30 to 150 | none | `web:cms-physician-by-service-2024` |
| `c_ortho` | 160.28 | proxy_published | 2024 | 100 to 600 | none | [PMID 40146061](../SOURCES.md#pmid-40146061) |
| `age_rd` | 16 | published | none | 8 to 25 | 11 to 21 | [PMID 40825394](../SOURCES.md#pmid-40825394), [PMID 42082323](../SOURCES.md#pmid-42082323) |
| `p_rd` | 0.47 | published | none | 0.2 to 0.73 | 0.35 to 0.65 | [PMID 40825394](../SOURCES.md#pmid-40825394), [PMID 17675240](../SOURCES.md#pmid-17675240), [PMID 41110602](../SOURCES.md#pmid-41110602) |
| `p_bil` | 0.5 | published | none | 0.3 to 0.7 | 0.35 to 0.65 | [PMID 37180493](../SOURCES.md#pmid-37180493), [PMID 17675240](../SOURCES.md#pmid-17675240), [PMID 36950302](../SOURCES.md#pmid-36950302), [PMID 26730175](../SOURCES.md#pmid-26730175) |
| `rrr` | 0.77 | proxy_published | none | 0 to 0.92 | 0.59 to 0.89 | [PMID 40370211](../SOURCES.md#pmid-40370211), [PMID 24793526](../SOURCES.md#pmid-24793526), [PMID 41110602](../SOURCES.md#pmid-41110602), [PMID 34774838](../SOURCES.md#pmid-34774838), [PMID 21466760](../SOURCES.md#pmid-21466760), [PMID 26730175](../SOURCES.md#pmid-26730175) |
| `rrr_fellow` | 0.88 | proxy_published | none | 0 to 0.96 | 0.69 to 0.95 | [PMID 24793526](../SOURCES.md#pmid-24793526) |
| `share_rd_after_pro_age` | 0.89 | derived | none | 0.5 to 0.95 | 0.8 to 0.95 | [PMID 40825394](../SOURCES.md#pmid-40825394), [PMID 34774838](../SOURCES.md#pmid-34774838), [PMID 42082323](../SOURCES.md#pmid-42082323) |
| `pen` | 1 | derived | none | 0.25 to 1 | 0.5 to 1 | [PMID 40146061](../SOURCES.md#pmid-40146061), [PMID 35885933](../SOURCES.md#pmid-35885933) |
| `t2_age_rd` | 18 | published | none | 8 to 28 | 12 to 24 | [PMID 40825394](../SOURCES.md#pmid-40825394), [PMID 42082323](../SOURCES.md#pmid-42082323) |
| `t2_p_rd` | 0.28 | published | none | 0.1 to 0.46 | 0.15 to 0.4 | [PMID 40825394](../SOURCES.md#pmid-40825394), [PMID 39675476](../SOURCES.md#pmid-39675476), [PMID 32316871](../SOURCES.md#pmid-32316871) |
| `t2_p_bil` | 0.5 | proxy_published | none | 0.2 to 0.7 | 0.3 to 0.65 | [PMID 42785481](../SOURCES.md#pmid-42785481) |
| `t2_rrr` | 0.7 | proxy_published | none | 0 to 0.92 | 0.25 to 0.85 | [PMID 42785481](../SOURCES.md#pmid-42785481), [PMID 35885933](../SOURCES.md#pmid-35885933), [PMID 39675476](../SOURCES.md#pmid-39675476) |
| `t2_rrr_fellow` | 0.9 | proxy_published | none | 0 to 0.96 | 0.4 to 0.95 | [PMID 42785481](../SOURCES.md#pmid-42785481) |
| `t2_share_rd_after_pro_age` | 0.89 | proxy_published | none | 0.5 to 0.95 | 0.75 to 0.95 | [PMID 40825394](../SOURCES.md#pmid-40825394) |
| `t2_uptake_pro` | 0.85 | proxy_published | none | 0.3 to 1 | 0.5 to 0.95 | [PMID 39675476](../SOURCES.md#pmid-39675476) |
| `t2_pen` | 0.56 | derived | none | 0.2 to 1 | 0.3 to 1 | [PMID 40825394](../SOURCES.md#pmid-40825394), [PMID 40146061](../SOURCES.md#pmid-40146061) |
| `yield_col2a1` | 2.654e-05 | derived | none | 1.749e-05 to 6.06e-05 | 1.749e-05 to 3.862e-05 | [PMID 40146061](../SOURCES.md#pmid-40146061), `web:gnomad-v4` |
| `yield_col11a1` | 1.233e-05 | derived | none | 4.6e-06 to 2.67e-05 | 1.02e-05 to 1.233e-05 | [PMID 40146061](../SOURCES.md#pmid-40146061) |
| `couple_fellow` (read; no effect at the base case) | 1 | assumption | none | none | none | none named |

**Worked example (COL2A1).** $e = 0.69 \times 0.89 \times 0.77 = 0.47286$; $\ell_u = 0.26062$, $\ell_s = 0.10580$; $\Delta Q = 0.5 \times 1.0 \times 0.15482 - 0.005 - 0.5 \times 0.69 \times 0.002 = 0.071723$. Prophylaxis 1,770.61, eye surveillance 2,587.38, non-ocular 701.23, detachment care avoided 3,377.06; $\Delta C = 160.28 + 555.60 + 0.5 \times 1{,}682.16 = 1{,}556.96$. COL11A1: 0.020665 and 3,225.95. Row weight 0.6828 gives 0.055528 and 2,086.35. Code: identical. Match.

**Outputs.**
- Registry row `ped022` (rank 22); slot status `modeled`.
- Code output per child with a reported result (2024 USD): incremental QALY 0.055528; total cost 2,086.35; household cost 0.00; payer cost 2,086.35.
- Registry figures (2024 USD, λ = 100,000): person NMB `net_monetary_benefit` = 5,553; full-cost NMB `net_monetary_benefit_full_cost` = 3,466.
- Engine row `carrier_ped_ped022_col2a1` (2019 USD, payer cost × f_p(2024) = 0.88396): person `nmb` = 7,170.00; `nmb_full_cost` = 5,793.71; `max_age` 1.0; priced: when the row fires, its `nmb` joins the decisions and the research-value sum, subject to `one_per_decision` and the additivity guard; decision key `ped_ped022_col2a1`.
- Engine row `carrier_ped_ped022_col11a1` (2019 USD, payer cost × f_p(2024) = 0.88396): person `nmb` = 2,070.00; `nmb_full_cost` = -781.61; `max_age` 1.0; held (shown by `held_rows` only, never summed); decision key `ped_ped022_col11a1`.
- Grade (`data/pediatric_registry/research_grade.json`): `RESEARCH_GRADE_UNVALIDATED`; top drivers `p_poor_eye`, `rrr`, `d_bil`, `p_rd`, `pen`; unsourced drivers none; sign-crossing inputs `p_poor_eye`, `rrr`, `p_rd`, `pen`.
- Largest one-way swings (`one_way`, full-cost NMB; break-evens in the stored, unrestated units): `p_poor_eye` 0.2 to 0.7: full-cost NMB -212 to 11,289, break-even 0.213633; `rrr` 0 to 0.92: full-cost NMB -4,090 to 4,558, break-even 0.375191; `d_bil` 0.08 to 0.62: full-cost NMB 1,098 to 9,193.
- PSA, 20,000 triangular draws (`psa_full_cost`): mean full-cost NMB 2,835, 95% interval -856 to 9,358, P(NMB > 0) 0.894; person perspective (`psa`): mean 4,988, P(> 0) 0.999.
- Value per newborn screened (NMB × yield 3.887e-05): person 0.2158, full cost 0.1347; full cost at the yield's low and high ends 0.0766 and 0.3026.
- Surfaces: see B.0.8 (the engine row's surfaces and ledger).
- `pen` for COL2A1 is derived as $\min(1,\ 0.8 \times 4.58\times10^{-5} / 2.6542\times10^{-5}) = 1.0$, so the cap binds.

<a id="b034"></a>
### Primary ciliary dyskinesia (35 autosomal-recessive genes)

**Decision:** parental phasing, PCD-center confirmation (nasal nitric oxide, ciliary studies), early airway clearance and three-monthly review after a genomic result, against symptom-led diagnosis at a median 5 to 10 years. Held: `modelled_not_wired` (the benefit is an assumed causal weight on one observational contrast); in `HELD_VALUES`.

**Where:** `econ/research/pediatric_models_wave1.py` (`pcd`, `PCD_BASE`). Reachability: tools only; held row only.

**Equations.** With $r$ `disc`, $a_s$ `a_screen`, $\tau_m = \text{ppv}\cdot\text{pen}$ (true and manifest), $\tau_n = \text{ppv}(1 - \text{pen})$, group shares $f_e$ `f_early`, $p_l$ `p_late`, $p_t = \max(0, 1 - f_e - p_l)$, and $L_t = a(a_s \to a_{typ})$, $L_l = a(a_s \to a_{late})$:

$$
\Delta Q = \tau_m\,w\,(p_l\,\Delta_l + p_t\,\Delta_t)\,\beta\,a(a_f \to \min(L, a_f + n_f)) + \tau_m\,w\,p_l\,x\,q_x\,L_l - \tau_m(p_t L_t + p_l L_l)\,d - \tau_n\,p_n\,d\,a(n_n) - q_{anx}
$$

$$
\begin{aligned}
\Delta C = {} & (C_{nv} + C_{ph} + C_{adj}) - \tau_m\,(f_e v^{a_{e}} + p_t v^{a_{typ}} + p_l v^{a_{late}})\,(C_{nv} + C_{adj} + p_{pan} C_{pan}) \\
& + \tau_m (p_t L_t + p_l L_l)\,(V c_v + c_{oth} - c_{ud}) - \tau_m\,w\,p_l\,x\,c_x\,L_l + \tau_n\,p_n\,(V c_v + c_{oth})\,a(n_n)
\end{aligned}
$$

Symbols: $w$ `w_causal`; $\Delta_l$, $\Delta_t$ `d_fev_late`, `d_fev_typ`; $\beta$ `util_per_fev1pt`; $a_f$, $n_f$ `fev_start`, `fev_years`; $L$ `life`; $x$ `exac_diff`; $q_x$ `q_exac`; $d$ `treat_disutil`; $p_n$, $n_n$ `p_treat_nonpen`, `treat_years_nonpen`; $q_{anx}$ `anx_qaly`; $C_{nv}$ `c_new_visit`; $C_{ph}$ `c_phase_parents`; $C_{adj}$ `c_adjunct_tests`; $p_{pan}$, $C_{pan}$ `p_panel_usual`, `c_panel`; $V$, $c_v$ `visits_per_year`, `c_visit`; $c_{oth}$ `c_care_other_year`; $c_{ud}$ `c_undx_year`; $c_x$ `c_exac`; $a_e$, $a_{typ}$, $a_{late}$ `a_early`, `a_typ`, `a_late`.

| Symbol (code key) | Value | Tier | Price year (value in 2024 USD) | One-way range | PSA range | Source as the code cites it |
|---|---|---|---|---|---|---|
| `disc` | 0.03 | assumption | none | none | none | none named |
| `life` (read; no effect at the base case) | 78.4 | published | none | none | none | [PMID 41661677](../SOURCES.md#pmid-41661677) |
| `a_screen` | 0.0930869 | proxy_published | none | 0.00821355 to 0.123203 | 0.0355921 to 0.123203 | [PMID 39446378](../SOURCES.md#pmid-39446378), [PMID 41068466](../SOURCES.md#pmid-41068466) |
| `ppv` | 0.95 | assumption | none | 0.8 to 1 | 0.9 to 1 | [PMID 38871375](../SOURCES.md#pmid-38871375) |
| `pen` | 0.9 | assumption | none | 0.5 to 1 | 0.7 to 1 | [PMID 39269367](../SOURCES.md#pmid-39269367) |
| `f_early` | 0.1 | derived | none | 0.05 to 0.37 | 0.05 to 0.25 | [PMID 38871375](../SOURCES.md#pmid-38871375), [PMID 39269367](../SOURCES.md#pmid-39269367), [PMID 42112810](../SOURCES.md#pmid-42112810) |
| `p_late` | 0.31 | derived | none | 0.15 to 0.6 | 0.2 to 0.5 | [PMID 39269367](../SOURCES.md#pmid-39269367), [PMID 38871375](../SOURCES.md#pmid-38871375), [PMID 20530032](../SOURCES.md#pmid-20530032) |
| `a_early` | 0.5 | derived | none | 0.1 to 1 | 0.2 to 1 | [PMID 39269367](../SOURCES.md#pmid-39269367), [PMID 42112810](../SOURCES.md#pmid-42112810) |
| `a_typ` | 4 | derived | none | 2 to 6 | 3 to 5 | [PMID 39269367](../SOURCES.md#pmid-39269367), [PMID 20530032](../SOURCES.md#pmid-20530032), [PMID 12162599](../SOURCES.md#pmid-12162599) |
| `a_late` | 11 | derived | none | 8 to 16 | 9 to 13 | [PMID 39269367](../SOURCES.md#pmid-39269367), [PMID 38871375](../SOURCES.md#pmid-38871375), [PMID 35301251](../SOURCES.md#pmid-35301251) |
| `d_fev_late` | 13.3 | derived | none | 0 to 25 | 5 to 20 | [PMID 39269367](../SOURCES.md#pmid-39269367), [PMID 35301251](../SOURCES.md#pmid-35301251) |
| `d_fev_typ` | 0.4 | derived | none | 0 to 5 | 0 to 2 | [PMID 39269367](../SOURCES.md#pmid-39269367) |
| `fev_start` | 10 | derived | none | 6 to 12 | none | [PMID 39269367](../SOURCES.md#pmid-39269367) |
| `fev_years` | 40 | assumption | none | 10 to 68 | 20 to 60 | [PMID 39269367](../SOURCES.md#pmid-39269367), [PMID 35301251](../SOURCES.md#pmid-35301251) |
| `w_causal` | 0.5 | assumption | none | 0 to 1 | 0 to 0.75 | [PMID 32380069](../SOURCES.md#pmid-32380069), [PMID 39269762](../SOURCES.md#pmid-39269762), [PMID 35301251](../SOURCES.md#pmid-35301251) |
| `util_per_fev1pt` | 0.00094 | proxy_published | none | 0 to 0.0044 | 0.0005 to 0.003 | [PMID 27097977](../SOURCES.md#pmid-27097977), [PMID 31054048](../SOURCES.md#pmid-31054048) |
| `exac_diff` | 1.2 | derived | none | 0 to 2 | 0.5 to 1.5 | [PMID 39269367](../SOURCES.md#pmid-39269367), [PMID 41561100](../SOURCES.md#pmid-41561100) |
| `q_exac` | 0.00258 | assumption | none | 0 to 0.011 | 0.001 to 0.008 | [PMID 27097977](../SOURCES.md#pmid-27097977), [PMID 31409413](../SOURCES.md#pmid-31409413) |
| `treat_disutil` | 0.029 | proxy_published | none | 0 to 0.058 | 0.01 to 0.04 | [PMID 42548570](../SOURCES.md#pmid-42548570) |
| `p_treat_nonpen` | 0.5 | assumption | none | 0 to 1 | 0.2 to 0.8 | [PMID 41005984](../SOURCES.md#pmid-41005984) |
| `treat_years_nonpen` | 5 | assumption | none | 1 to 10 | 2 to 8 | none named |
| `anx_qaly` | 0.005 | assumption | none | 0 to 0.02 | 0 to 0.01 | none named |
| `visits_per_year` | 4 | published | none | 2 to 6 | 3 to 5 | [PMID 41561099](../SOURCES.md#pmid-41561099) |
| `c_visit` | 135.61 | published | 2026 | 95.19 to 192.39 | none | `web:repo-cms-rates-md` |
| `c_new_visit` | 236.81 | published | 2026 | 117.57 to 236.81 | none | `web:repo-cms-rates-md` |
| `c_phase_parents` | 370.4 | published | 2026 | 185.2 to 741 | none | `web:cms-clfs-2026` |
| `c_adjunct_tests` | 136.13 | derived | 2024 | 34.82 to 398.25 | 34.82 to 398.25 | [PMID 41611251](../SOURCES.md#pmid-41611251), [PMID 31196140](../SOURCES.md#pmid-31196140), `web:fed-g5a-archive`, `web:worldbank-ppp`, `web:cms-physician-by-service-2024` |
| `c_panel` | 2,448.56 | proxy_published | 2026 | 282.88 to 5,031.2 | none | `web:repo-cms-rates-md`, `web:cms-clfs-2026` |
| `p_panel_usual` | 0.7 | assumption | none | 0.3 to 1 | 0.5 to 0.9 | [PMID 41005984](../SOURCES.md#pmid-41005984), [PMID 40758541](../SOURCES.md#pmid-40758541), [PMID 42061474](../SOURCES.md#pmid-42061474) |
| `c_care_other_year` | 1,500 | assumption | none | 242 to 6,000 | 500 to 3,000 | [PMID 31196140](../SOURCES.md#pmid-31196140), [PMID 42112810](../SOURCES.md#pmid-42112810), [PMID 37423293](../SOURCES.md#pmid-37423293), [PMID 41561099](../SOURCES.md#pmid-41561099), `web:cms-physician-by-service-2024` |
| `c_undx_year` | 1,000 | assumption | none | 0 to 5,000 | 200 to 2,500 | [PMID 27492837](../SOURCES.md#pmid-27492837) |
| `c_exac` | 860.72 | derived | 2024 | 649.04 to 3,218.67 | 649.04 to 3,218.67 | [PMID 31409413](../SOURCES.md#pmid-31409413), [PMID 32358912](../SOURCES.md#pmid-32358912), `web:cms-msdrg-v41`, `web:cms-inpatient-by-drg-2024`, `web:cms-physician-by-service-2024`, `web:fed-g5a-archive`, `web:worldbank-ppp` |

**Worked example.** FEV1 term 0.03013, exacerbations 0.00376, treatment burden 0.12345, needless treatment 0.00631, anxiety 0.005: $\Delta Q = -0.100875$. Confirmation 743.34, usual-care diagnosis saved 1,510.77, earlier care 4,437.69, exacerbations saved 1,253.96, needless care 444.30: $\Delta C = 2{,}860.59$. Code: −0.100875 and 2,860.59. Match.

**Outputs.**
- Registry row `ped023` (rank 23); slot status `modelled_not_wired`; reason: the benefit is an assumed causal weight (w_causal 0.5, range from 0) on one observational age-at-diagnosis contrast that a larger cohort contradicts, and the base QALY is negative (-0.10) because of a treatment-burden proxy (a CF airway-clearance disutility) that the model does not net against the benefit; at w_causal 0 the QALY is -0.13; kept as research, not priced.
- Code output per child with a reported result (2024 USD): incremental QALY -0.100875; total cost 2,860.59; household cost 0.00; payer cost 2,860.59.
- Registry figures (2024 USD, λ = 100,000): person NMB `net_monetary_benefit` = -10,088; full-cost NMB `net_monetary_benefit_full_cost` = -12,948.
- Engine row `carrier_ped_ped023` (2019 USD, payer cost × f_p(2024) = 0.88396): person `nmb` = -10,090.00; `nmb_full_cost` = -12,618.65; `max_age` 18.0; held (shown by `held_rows` only, never summed); decision key `ped_ped023`.
- Grade (`data/pediatric_registry/research_grade.json`): `DEVELOPMENTAL`; top drivers `treat_disutil`, `c_care_other_year`, `c_undx_year`; unsourced drivers `c_care_other_year`, `c_undx_year`; sign-crossing inputs `treat_disutil`, `c_undx_year`.
- Largest one-way swings (`one_way`, full-cost NMB; break-evens in the stored, unrestated units): `treat_disutil` 0 to 0.058: full-cost NMB 28 to -25,924, break-even 6.273e-05; `c_care_other_year` 242 to 6,000: full-cost NMB -7,319 to -33,084; `c_undx_year` 0 to 5,000: full-cost NMB -17,205 to 4,080, break-even 4,041.6.
- PSA, 20,000 triangular draws (`psa_full_cost`): mean full-cost NMB -9,831, 95% interval -20,027 to 1,024, P(NMB > 0) 0.036; person perspective (`psa`): mean -7,642, P(> 0) 0.033.
- Value per newborn screened (NMB × yield 1.824e-05): person -0.184, full cost -0.2361; full cost at the yield's low and high ends -0.081 and -1.7143.
- Surfaces: see B.0.8 (the engine row's surfaces and ledger).
- The QALY is negative at base because the daily airway-clearance burden over the years of earlier care exceeds the observational FEV1 gain.


<a id="b035"></a>
### NF2-related schwannomatosis (NF2)

**Decision:** annual examination, audiology and eye review from age 1 and brain MRI from `mri_start_age` after a genomic result, against symptom-led diagnosis (childhood or adult branch). Held: `modelled_not_wired` (the whole benefit is the unmeasured `effect_per_year`); in `HELD_VALUES`.

**Where:** `econ/research/pediatric_models_wave1.py` (`nf2`, `_nf2_detail`, `_nf2_burden`, `_nf2_effect`, `_nf2_surv_pv`, `NF2_BASE`, `NF2_SCENARIOS`); `u_base` and `effect_per_year` from `econ/research/pediatric_research_2026_10_30.py` (`_VALUES`). Reachability: tools only; held row only.

**Equations.** Survival is folded into an effective rate: $S(a) = a_{r'}(LE - a)\,v^{a}$ with $r' = (1+r)/(1-h) - 1$ ($h$ `hazard_nf2`, $LE$ `life_exp`), the PV at birth of the years lived from $a$. The burden after diagnosis at $a$ and the share removed by a lead of $\ell$ years:

$$
B(a) = u_b\,a(a \to LE) - u_n\,S(a), \qquad E(\ell) = \min\big(\epsilon_{cap},\ \epsilon\,\max(0, \ell)\big)
$$

With $c$ `share_child_dx`, unknown share $k = 1 - s_i\,p_k$ (`share_inherited`, `p_known_given_inherited`), $a_c$, $a_a$ `age_dx_child`, `age_dx_adult`, leads $\ell_c$ = `delay_child` and $\ell_a = \max(0, a_a - a_m)$ ($a_m$ `mri_start_age`), $e_c = E(\ell_c)$, $e_a = E(\ell_a)$:

$$
G = k\,p_t\,\pi\,\big[c\,e_c\,B(a_c) + (1 - c)\,e_a\,B(a_a)\big]
$$

Extra MRIs: $n_c = \max(0, \max(a_c, g) - a_m)$, $n_a = \max(0, a_a - a_m)$ ($g$ `mri_guideline_age`); sedated scans $n_{sed} = c\,\text{sed}(n_c) + (1-c)\,\text{sed}(n_a)$ with $\text{sed}(n) = p_{<}\,b + p_{>}\,(n - b)$, $b = \max(0, \min(\text{cut}, \text{end}) - a_m)$; $m_s = c\,\mathbb 1[n_c > 0] + (1-c)\,\mathbb 1[n_a > 0]$.

$$
\Delta Q = G - \big[q_a + k\,p_t\,q_o\,m_s + k\,n_{sed}\,p_{ae}\,L_{ae} + k\,m_s\,p_i\,q_i\big]
$$

$$
\Delta C = C_k + C_g + k\,\big[\text{surv} + n_{sed}\,v^{a_m + 2}(c_{sd} - c_{ns}) + m_s\,p_i\,c_i\,v^{a_m+1} + p_t\pi\,y_b\,c_b\,(c\,v^{a_c} + (1-c)\,v^{a_a}) - O\big]
$$

$$
\text{surv} = \big[c\,a(1 \to a_c) + (1-c)\,a(1 \to a_a)\big](c_v + c_{au} + c_{ey}) + M\,c_{mri} + \frac{M}{\iota}\,c_{sp}
$$

$$
M = c\,a(a_m \to \max(a_c, g))\,\mathbb 1[n_c>0] + (1-c)\,a(a_m \to a_a)\,\mathbb 1[n_a>0], \qquad O = p_t\pi\,s_e\,\theta\,c_{vs}\,\big[c\,e_c\,S(a_c) + (1-c)\,e_a\,S(a_a)\big]
$$

Symbols: $u_b$, $u_n$ `u_base`, `u_nf2`; $\epsilon$, $\epsilon_{cap}$ `effect_per_year`, `effect_cap`; $p_t$ `p_true`; $\pi$ `penetrance`; $q_a$ `anxiety_qaly`; $q_o$ `overtreat_qaly`; $p_{ae}$, $L_{ae}$ `p_anes_ae`, `qaly_loss_ae`; $p_i$, $q_i$, $c_i$ `p_incidental`, `incidental_qaly`, `cost_incidental`; $p_<$, $p_>$, cut `p_sed_below`, `p_sed_above`, `sedation_age_cut`; $C_k$, $C_g$ `cost_confirm`, `cost_counsel`; $c_v$, $c_{au}$, $c_{ey}$ `cost_visit`, `cost_audiology`, `cost_eye_exam`; $c_{mri}$, $c_{sp}$, $\iota$ `cost_brain_mri`, `cost_spine_mri`, `spine_interval`; $c_{sd}$, $c_{ns}$ `cost_sedated_mri`, `cost_nonsedated_mri`; $y_b$, $c_b$ `extra_bev_years`, `cost_bev_year`; $s_e$ `share_effect_avoids_treatment`; $\theta$ `treat_rate_year`; $c_{vs}$ `cost_vs_treatment`. The five yield-chain parameters (`incidence_birth`, `share_constitutional`, `share_short_variant`, `p_reportable_given_short`, `uptake`) and `result_day` are informational and never read.

| Symbol (code key) | Value | Tier | Price year (value in 2024 USD) | One-way range | PSA range | Source as the code cites it |
|---|---|---|---|---|---|---|
| `incidence_birth` (not read by the function) | 3.03e-05 | published | none | none | none | [PMID 20082463](../SOURCES.md#pmid-20082463), [PMID 41160189](../SOURCES.md#pmid-41160189), [PMID 15699726](../SOURCES.md#pmid-15699726), [PMID 32176143](../SOURCES.md#pmid-32176143) |
| `share_constitutional` (not read by the function) | 0.55 | derived | none | none | none | [PMID 38925914](../SOURCES.md#pmid-38925914), [PMID 31273341](../SOURCES.md#pmid-31273341), [PMID 20082463](../SOURCES.md#pmid-20082463), [PMID 17307835](../SOURCES.md#pmid-17307835) |
| `share_short_variant` (not read by the function) | 0.85 | derived | none | none | none | [PMID 17307835](../SOURCES.md#pmid-17307835), [PMID 15645494](../SOURCES.md#pmid-15645494), [PMID 26615784](../SOURCES.md#pmid-26615784) |
| `p_reportable_given_short` (not read by the function) | 0.85 | assumption | none | none | none | none named |
| `uptake` (not read by the function) | 0.72 | proxy_published | none | none | none | [PMID 39446378](../SOURCES.md#pmid-39446378) |
| `result_day` (not read by the function) | 34 | assumption | none | none | none | none named |
| `share_inherited` | 0.45 | derived | none | 0.35 to 0.66 | 0.4 to 0.55 | [PMID 31273341](../SOURCES.md#pmid-31273341), [PMID 20082463](../SOURCES.md#pmid-20082463) |
| `p_known_given_inherited` | 0.8 | assumption | none | 0.5 to 1 | 0.6 to 0.95 | [PMID 19476995](../SOURCES.md#pmid-19476995), [PMID 36762955](../SOURCES.md#pmid-36762955), [PMID 22098617](../SOURCES.md#pmid-22098617) |
| `p_true` | 0.95 | assumption | none | 0.8 to 1 | 0.9 to 1 | none named |
| `penetrance` | 0.97 | assumption | none | 0.8 to 1 | 0.9 to 1 | [PMID 19476995](../SOURCES.md#pmid-19476995), [PMID 1484939](../SOURCES.md#pmid-1484939), [PMID 1479599](../SOURCES.md#pmid-1479599) |
| `share_child_dx` | 0.5 | assumption | none | 0.2 to 0.9 | 0.35 to 0.75 | [PMID 29535107](../SOURCES.md#pmid-29535107), [PMID 31273341](../SOURCES.md#pmid-31273341), [PMID 10569966](../SOURCES.md#pmid-10569966) |
| `age_dx_child` | 6.4 | published | none | 3 to 10 | 4 to 9 | [PMID 31363058](../SOURCES.md#pmid-31363058) |
| `delay_child` | 3.16 | published | none | 1.6 to 6 | 2 to 4.5 | [PMID 29535107](../SOURCES.md#pmid-29535107), [PMID 31363058](../SOURCES.md#pmid-31363058) |
| `age_dx_adult` | 28 | assumption | none | 18 to 40 | 22 to 33 | [PMID 19476995](../SOURCES.md#pmid-19476995), [PMID 1484939](../SOURCES.md#pmid-1484939), [PMID 31273341](../SOURCES.md#pmid-31273341), [PMID 33336705](../SOURCES.md#pmid-33336705) |
| `mri_guideline_age` | 10 | published | none | 8 to 12 | 9 to 11 | [PMID 39937237](../SOURCES.md#pmid-39937237) |
| `mri_start_age` | 10 | published | none | 2 to 12 | 8 to 11 | [PMID 19476995](../SOURCES.md#pmid-19476995), [PMID 39937237](../SOURCES.md#pmid-39937237), [PMID 28620005](../SOURCES.md#pmid-28620005) |
| `effect_per_year` | 0.00014 | assumption | none | 0 to 0.0014 | 0 to 0.0014 | none named |
| `effect_cap` (read; no effect at the base case) | 0.3 | assumption | none | none | none | none named |
| `life_exp` | 78.4 | published | none | 75 to 82 | 77 to 80 | [PMID 41661677](../SOURCES.md#pmid-41661677) |
| `hazard_nf2` | 0.0219 | derived | none | 0.0129 to 0.035 | 0.015 to 0.03 | [PMID 26275417](../SOURCES.md#pmid-26275417), [PMID 33336705](../SOURCES.md#pmid-33336705) |
| `u_nf2` | 0.65 | proxy_published | none | 0.4 to 0.8 | 0.55 to 0.75 | [PMID 32642740](../SOURCES.md#pmid-32642740), [PMID 27050651](../SOURCES.md#pmid-27050651) |
| `u_base` | 0.864 | published | none | 0.839 to 0.881 | 0.839 to 0.881 | [PMID 36828968](../SOURCES.md#pmid-36828968) |
| `anxiety_qaly` | 0.005 | assumption | none | 0 to 0.02 | 0 to 0.01 | [PMID 18492547](../SOURCES.md#pmid-18492547) |
| `overtreat_qaly` | 0.005 | assumption | none | 0 to 0.05 | 0 to 0.02 | none named |
| `p_anes_ae` | 0.0005 | published | none | 0.0002 to 0.002 | 0.0003 to 0.001 | [PMID 29521816](../SOURCES.md#pmid-29521816) |
| `qaly_loss_ae` | 0.5 | assumption | none | 0 to 3 | 0.1 to 1.5 | none named |
| `p_incidental` | 0.026 | proxy_published | none | 0.005 to 0.12 | 0.01 to 0.06 | [PMID 31624116](../SOURCES.md#pmid-31624116) |
| `incidental_qaly` | 0.002 | assumption | none | 0 to 0.01 | 0 to 0.005 | none named |
| `p_sed_below` (read; no effect at the base case) | 0.8 | assumption | none | 0.4 to 1 | 0.6 to 0.95 | [PMID 28325486](../SOURCES.md#pmid-28325486) |
| `p_sed_above` | 0.1 | assumption | none | 0 to 0.3 | 0.03 to 0.2 | [PMID 28325486](../SOURCES.md#pmid-28325486) |
| `sedation_age_cut` (read; no effect at the base case) | 6 | assumption | none | 4 to 8 | 5 to 7 | none named |
| `cost_confirm` | 555.6 | proxy_published | 2026 | 300 to 3,000 | 400 to 1,500 | `web:cms-clfs-2026` |
| `cost_counsel` | 239.41 | derived | 2024 | 120 to 800 | 150 to 500 | `web:cms-physician-by-service-2024` |
| `cost_visit` | 119.71 | derived | 2024 | 90 to 400 | 110 to 250 | `web:cms-physician-by-service-2024` |
| `cost_audiology` | 52.18 | derived | 2024 | 40 to 300 | 45 to 150 | `web:cms-physician-by-service-2024` |
| `cost_eye_exam` | 124.79 | derived | 2024 | 75 to 300 | 100 to 200 | `web:cms-physician-by-service-2024` |
| `cost_brain_mri` | 461.64 | derived | 2026 | 300 to 2,500 | 350 to 1,500 | `web:cms-opps-2026-addendum-b`, `web:cms-pfs-2026-mirror` |
| `cost_spine_mri` | 1,383 | assumption | 2026 | 500 to 3,500 | 800 to 2,200 | none named |
| `spine_interval` | 3 | published | none | 1 to 3 | 2 to 3 | [PMID 39937237](../SOURCES.md#pmid-39937237) |
| `cost_sedated_mri` | 842 | published | none | 775 to 3,000 | 775 to 1,800 | [PMID 36541593](../SOURCES.md#pmid-36541593) |
| `cost_nonsedated_mri` | 262 | published | none | 240 to 1,500 | 240 to 800 | [PMID 36541593](../SOURCES.md#pmid-36541593) |
| `cost_incidental` | 349.69 | derived | 2024 | 100 to 2,000 | 200 to 1,000 | `web:cms-physician-by-service-2024` |
| `extra_bev_years` | 0.5 | assumption | none | 0 to 3 | 0 to 1.5 | [PMID 33336705](../SOURCES.md#pmid-33336705) |
| `cost_bev_year` | 13,482 | derived | 2024 | 6,000 to 60,000 | 10,000 to 40,000 | [PMID 37010875](../SOURCES.md#pmid-37010875) |
| `treat_rate_year` | 0.0312 | derived | none | 0.02 to 0.06 | 0.025 to 0.045 | [PMID 33336705](../SOURCES.md#pmid-33336705) |
| `cost_vs_treatment` | 49,141 | proxy_published | none | 30,000 to 120,000 | 40,000 to 80,000 | [PMID 39965235](../SOURCES.md#pmid-39965235) |
| `share_effect_avoids_treatment` | 0.5 | assumption | none | 0 to 1 | 0 to 0.8 | none named |

**Worked example.** $k = 0.64$; $B(6.4) = 11.1051$, $B(28) = 4.7915$; $e_c = 0.00014 \times 3.16 = 0.000442$, $e_a = 0.00014 \times 18 = 0.00252$; $G = 0.64 \times 0.95 \times 0.97 \times (0.5 \times 0.000442 \times 11.1051 + 0.5 \times 0.00252 \times 4.7915) = 0.005009$; harms 0.006681; $\Delta Q = -0.001671$. The child branch adds no MRI ($n_c = 0$: usual care starts at the guideline age 10, as screening does); $n_{sed} = 0.9$. Surveillance 8,068.79, sedation 366.12, incidental findings 3.28, bevacizumab 3,928.11, offset 9.17: $\Delta C = 555.60 + 239.41 + 0.64 \times 12{,}357.13 = 8{,}703.58$. Code: −0.001671 and 8,703.58. Match.

**Outputs.**
- Registry row `ped068` (rank 68); slot status `modelled_not_wired`; reason: the whole benefit is one unmeasured parameter, effect_per_year (share of the NF2 burden removed per year of earlier detection; no comparative study; range includes 0), capped by an assumed effect_cap; at zero the QALY is -0.007 and the payer cost positive; kept as research, not priced.
- Code output per child with a reported result (2024 USD): incremental QALY -0.001671; total cost 8,703.58; household cost 0.00; payer cost 8,703.58.
- Registry figures (2024 USD, λ = 100,000): person NMB `net_monetary_benefit` = -167; full-cost NMB `net_monetary_benefit_full_cost` = -8,871.
- Engine row `carrier_ped_ped068` (2019 USD, payer cost × f_p(2024) = 0.88396): person `nmb` = -170.00; `nmb_full_cost` = -7,863.62; `max_age` 18.0; held (shown by `held_rows` only, never summed); decision key `ped_ped068`.
- Grade (`data/pediatric_registry/research_grade.json`): `DEVELOPMENTAL`; top drivers `extra_bev_years`, `cost_bev_year`, `cost_brain_mri`; unsourced drivers `extra_bev_years`; sign-crossing inputs none.
- Largest one-way swings (`one_way`, full-cost NMB; break-evens in the stored, unrestated units): `extra_bev_years` 0 to 3: full-cost NMB -6,357 to -21,441; `cost_bev_year` 6,000 to 60,000: full-cost NMB -7,476 to -17,545; `cost_brain_mri` 300 to 2,500: full-cost NMB -8,341 to -15,546.
- PSA, 20,000 triangular draws (`psa_full_cost`): mean full-cost NMB -12,686, 95% interval -21,030 to -6,735, P(NMB > 0) 0.0; person perspective (`psa`): mean 803, P(> 0) 0.714.
- Value per newborn screened (NMB × yield 1.667e-05): person -0.0028, full cost -0.1478; full cost at the yield's low and high ends -0.1047 and -0.2839.
- Surfaces: see B.0.8 (the engine row's surfaces and ledger).
- `NF2_SCENARIOS` still hard-code `effect_per_year` = 0.01 × 18/26 and 0.01 × 18/23, written when the base was 0.01. Since the 2026-10-30 pass set the base to 0.00014, the two scenarios labeled "benefit held at the base-case size" now run about 49 times the base effect ($\Delta Q$ 0.3172 and 0.3269; full-cost NMB +18,233 and +21,641) and no longer match their labels.

<a id="b036"></a>
### Gaucher disease (GBA1)

**Decision:** biomarker and clinical surveillance with enzyme replacement (imiglucerase) from first signs after a genomic result, against diagnosis at symptoms. Held: `modelled_not_wired` (the benefit rests on four labeled assumptions with zero in range); in `HELD_VALUES`.

**Where:** `econ/research/pediatric_models_wave1.py` (`gaucher`, `_gaucher_annuity`, `GAUCHER_BASE`); `p_overtreat` 0 set by the author (`pediatric_research_2026_10_30._DECIDED`, decision D-011). Reachability: tools only; held row only.

**Equations.** ERT cost per year at dose $D$ (U/kg a fortnight) and weight $W$: $E(D, W) = D\,W\,n\,u + n\,c_{inf}$ with $n$ `infusions_year`, $u$ = `c_unit_per10`/10 and $c_{inf}$ `c_admin_inf`. Genotype mix: $f_{no} = \max(0, 1 - f_{nn} - f_{oo})$, $f_{neuro} = f_{oo}\,q_n$, $f_2 = f_{neuro}\,s_2$, $f_3 = f_{neuro} - f_2$, $f_{oo1} = f_{oo} - f_{neuro}$. For each non-neuronopathic group $(f, \pi_c) \in \{(f_{nn}, \pi_{nn}), (f_{no}, \pi_{no}), (f_{oo1}, \pi_{no})\}$, with $p_{ch} = \pi_c$, $p_{ad} = (1 - \pi_c)\,\pi_a$, $p_0 = (1 - \pi_c)(1 - \pi_a)$, $\Delta d = d_{sym} - d_{iv}$, and $\bar a(s \to e) = a(s \to e)$ for $e > s$, else 0:

$$
\begin{aligned}
q_{ch} &= \Delta d\,\bar a(a_{sc} \to a_{uc}) + p_{ic}\,s_v\,\min\big(1, \tfrac{a_{uc} - a_{sc}}{\ell_{rc}}\big)\,L_{irr}\,v^{a_{uc}}, & c_{ch} &= E(D_c, W_c)\,\bar a(a_{sc} \to a_{uc}) \\
q_{ad} &= \Delta d\,\bar a(a_{ua} - \ell_a \to a_{ua}) + p_{ia}\,s_{va}\,\min\big(1, \tfrac{\ell_a}{\ell_{ra}}\big)\,L_{irr}\,v^{a_{ua}}, & c_{ad} &= E(D_a, W_a)\,\bar a(a_{ua} - \ell_a \to a_{ua}) \\
q_0 &= -p_o\,d_{iv}\,\big[\bar a(a_o \to 18) + \bar a(18 \to 18 + n_o)\big], & c_0 &= p_o\big[E(D_c, W_o)\,\bar a(a_o \to 18) + E(D_a, W_a)\,\bar a(18 \to 18 + n_o)\big]
\end{aligned}
$$

Surveillance: a manifesting child is surveilled from birth to $a_{uc}$, an adult-onset case to $a_{ua}$, a never-manifesting carrier for life ($c_{sc}$ `c_surv_child` to 18, $c_{sa}$ `c_surv_adult` after). Summing,

$$
Q = \sum_{groups} f\,(p_{ch} q_{ch} + p_{ad} q_{ad} + p_0 q_0) + f_2\,q_{t2} + f_3\big(\Delta d\,\bar a(a_{s3} \to a_{u3}) + q_{n3}\big)
$$

$$
C = \sum_{groups} f\,(p_{ch} c_{ch} + p_{ad} c_{ad} + p_0 c_0 + \text{surv}) + f_2\big(p_{e2} D_2 W_2\,n\,u\,\ell_2 + c_{sc}\,\ell_2\big) + f_3\big(E(D_3, W_3)\,\bar a(a_{s3} \to a_{u3}) + c_{sc}\,a(a_{u3})\big)
$$

$$
\Delta Q = (1 - p_k)\,(Q - q_{anx}), \qquad \Delta C = (1 - p_k)\,(C + C_k)
$$

At base $\Delta d = 0.10 - 0.16 < 0$: the infusion burden is larger than the symptom-utility gain, so every treated year lowers QALYs. Symbols: $f_{nn}$, $f_{oo}$ `f_nn`, `f_oo`; $q_n$ `q_neuro_oo`; $s_2$ `share_t2_of_neuro`; $\pi_{nn}$, $\pi_{no}$, $\pi_a$ `pen_child_nn`, `pen_child_no`, `pen_adult`; $a_{uc}$, $a_{sc}$ `a_u_child`, `a_s_child`; $a_{ua}$, $\ell_a$ `a_u_ad`, `lead_ad`; $d_{sym}$, $d_{iv}$ `d_sym`, `d_iv`; $p_{ic}$, $p_{ia}$ `p_irrev_child`, `p_irrev_ad`; $s_v$, $s_{va}$ `s_avoid`, `s_avoid_ad`; $L_{irr}$ `loss_irrev_qaly`; $\ell_{rc}$, $\ell_{ra}$ `lead_ref_child`, `lead_ref_ad`; $D_c$, $W_c$ `dose_child`, `wt_child`; $D_a$, $W_a$ `dose_adult`, `wt_adult`; $W_o$ `wt_over_child`; $a_o$ `a_over_start`; $n_o$ `years_over`; $p_o$ `p_overtreat`; $q_{t2}$, $p_{e2}$, $D_2$, $W_2$, $\ell_2$ `qaly_t2`, `p_ert_t2`, `dose_t2`, `wt_t2`, `lead_t2`; $a_{s3}$, $a_{u3}$, $D_3$, $W_3$, $q_{n3}$ `a_s_t3`, `a_u_t3`, `dose_t3`, `wt_t3`, `qaly_neuro_t3`; $p_k$ `p_known_usual`; $q_{anx}$ `anx_qaly`; $C_k$ `c_confirm`.

| Symbol (code key) | Value | Tier | Price year (value in 2024 USD) | One-way range | PSA range | Source as the code cites it |
|---|---|---|---|---|---|---|
| `disc` | 0.03 | assumption | none | none | none | none named |
| `horizon` | 80 | assumption | none | 60 to 80 | none | [PMID 18980271](../SOURCES.md#pmid-18980271) |
| `f_nn` | 0.7807 | assumption | none | 0.3 to 0.83 | 0.5 to 0.83 | `web:pew-jewish-americans-2020` |
| `f_oo` | 0.0655 | assumption | none | 0.04 to 0.26 | 0.05 to 0.15 | none named |
| `q_neuro_oo` | 0.5 | assumption | none | 0.1 to 0.9 | 0.25 to 0.75 | [PMID 35867706](../SOURCES.md#pmid-35867706) |
| `share_t2_of_neuro` | 0.667 | derived | none | 0.4 to 0.9 | 0.5 to 0.8 | [PMID 35867706](../SOURCES.md#pmid-35867706) |
| `p_known_usual` | 0.12 | derived | none | 0.05 to 0.35 | 0.05 to 0.35 | [PMID 40407517](../SOURCES.md#pmid-40407517), `web:cdc-nchs-vsrr35` |
| `pen_child_nn` | 0.28 | proxy_published | none | 0.05 to 0.5 | 0.1 to 0.4 | [PMID 38248631](../SOURCES.md#pmid-38248631), [PMID 18979180](../SOURCES.md#pmid-18979180) |
| `pen_child_no` | 0.57 | proxy_published | none | 0.2 to 0.85 | 0.3 to 0.75 | [PMID 18979180](../SOURCES.md#pmid-18979180), [PMID 38248631](../SOURCES.md#pmid-38248631) |
| `pen_adult` | 0.15 | assumption | none | 0 to 0.4 | 0.05 to 0.3 | [PMID 8434610](../SOURCES.md#pmid-8434610), [PMID 20837833](../SOURCES.md#pmid-20837833) |
| `a_u_child` | 7.8 | proxy_published | none | 4 to 10 | 5 to 9 | [PMID 41821052](../SOURCES.md#pmid-41821052), [PMID 28468677](../SOURCES.md#pmid-28468677) |
| `a_s_child` | 3 | proxy_published | none | 2 to 8 | 2 to 6 | [PMID 38248631](../SOURCES.md#pmid-38248631) |
| `a_u_ad` | 27.2 | published | none | 20 to 40 | 22 to 35 | [PMID 11025794](../SOURCES.md#pmid-11025794) |
| `lead_ad` | 5 | assumption | none | 0 to 15 | 0 to 10 | [PMID 42881933](../SOURCES.md#pmid-42881933) |
| `d_sym` | 0.1 | assumption | none | 0 to 0.36 | 0 to 0.2 | [PMID 30201003](../SOURCES.md#pmid-30201003), [PMID 40301284](../SOURCES.md#pmid-40301284) |
| `d_iv` | 0.16 | proxy_published | none | 0 to 0.16 | 0.02 to 0.16 | [PMID 30201003](../SOURCES.md#pmid-30201003) |
| `p_irrev_child` | 0.17 | proxy_published | none | 0.05 to 0.3 | 0.1 to 0.26 | [PMID 18979180](../SOURCES.md#pmid-18979180) |
| `p_irrev_ad` | 0.17 | proxy_published | none | 0.05 to 0.3 | 0.1 to 0.26 | [PMID 18979180](../SOURCES.md#pmid-18979180) |
| `s_avoid` | 0.5 | assumption | none | 0 to 1 | 0 to 0.8 | [PMID 27420181](../SOURCES.md#pmid-27420181), [PMID 28468677](../SOURCES.md#pmid-28468677), [PMID 19047232](../SOURCES.md#pmid-19047232), [PMID 36101816](../SOURCES.md#pmid-36101816) |
| `s_avoid_ad` | 0.25 | assumption | none | 0 to 0.5 | 0 to 0.4 | none named |
| `loss_irrev_qaly` | 1.5 | assumption | none | 0 to 4 | 0.5 to 3 | [PMID 9691718](../SOURCES.md#pmid-9691718) |
| `lead_ref_child` | 4.8 | derived | none | none | none | [PMID 41821052](../SOURCES.md#pmid-41821052), [PMID 38248631](../SOURCES.md#pmid-38248631) |
| `lead_ref_ad` | 5 | assumption | none | none | none | none named |
| `dose_child` | 47 | derived | none | 35 to 60 | 35 to 55 | [PMID 40407517](../SOURCES.md#pmid-40407517), [PMID 41050550](../SOURCES.md#pmid-41050550), [PMID 33485799](../SOURCES.md#pmid-33485799) |
| `dose_adult` | 47.4 | published | none | 30 to 60 | 35 to 55 | [PMID 30247105](../SOURCES.md#pmid-30247105) |
| `wt_child` | 19.2 | derived | none | 14.1 to 42 | 19.2 to 42 | `web:cdc-growth-wtage` |
| `wt_adult` | 72 | published | none | 60 to 85 | 65 to 80 | [PMID 30247105](../SOURCES.md#pmid-30247105) |
| `infusions_year` | 26 | derived | none | none | none | [PMID 30247105](../SOURCES.md#pmid-30247105) |
| `c_unit_per10` | 44.67 | published | 2026 | 25 to 56.23 | 30 to 50 | [PMID 35611840](../SOURCES.md#pmid-35611840) |
| `c_admin_inf` | 262.56 | proxy_published | 2017 (311.456) | 67.36 to 369 | 180 to 369 | [PMID 30247105](../SOURCES.md#pmid-30247105) |
| `c_surv_child` | 157.04 | derived | 2024 | 157.04 to 1,133.2 | 157.04 to 255.6 | [PMID 22772880](../SOURCES.md#pmid-22772880), `web:cms-physician-by-service-2024` |
| `c_surv_adult` | 209 | derived | 2024 | 194.46 to 238.09 | 194.46 to 238.09 | [PMID 41146229](../SOURCES.md#pmid-41146229), `web:cms-physician-by-service-2024` |
| `c_confirm` | 675.07 | derived | 2024 | 200 to 1,500 | 300 to 1,000 | `web:cms-physician-by-service-2024` |
| `a_over_start` (read; no effect at the base case) | 2.4 | proxy_published | none | 0.75 to 5 | 1 to 4 | [PMID 40407517](../SOURCES.md#pmid-40407517), [PMID 41050550](../SOURCES.md#pmid-41050550) |
| `wt_over_child` (read; no effect at the base case) | 35.6 | derived | none | 33.2 to 39.6 | 34 to 38 | `web:cdc-who-wtage`, `web:cdc-growth-wtage` |
| `wt_t3` | 9.76 | derived | none | 9 to 10.45 | 9.3 to 10.2 | `web:cdc-who-wtage` |
| `dose_t3` | 60 | proxy_published | none | 40 to 120 | 45 to 90 | [PMID 40407517](../SOURCES.md#pmid-40407517), [PMID 41050550](../SOURCES.md#pmid-41050550), [PMID 19655269](../SOURCES.md#pmid-19655269), [PMID 28040394](../SOURCES.md#pmid-28040394) |
| `p_overtreat` | 0 | assumption | none | 0 to 0.5 | 0 to 0.3 | [PMID 41050550](../SOURCES.md#pmid-41050550), [PMID 22772880](../SOURCES.md#pmid-22772880), [PMID 38248631](../SOURCES.md#pmid-38248631), [PMID 31234327](../SOURCES.md#pmid-31234327) |
| `years_over` (read; no effect at the base case) | 54 | derived | none | 5 to 62 | 5 to 54 | [PMID 18980271](../SOURCES.md#pmid-18980271), [PMID 20542712](../SOURCES.md#pmid-20542712), [PMID 33485799](../SOURCES.md#pmid-33485799) |
| `anx_qaly` | 0.005 | assumption | none | 0 to 0.02 | 0 to 0.01 | [PMID 39982348](../SOURCES.md#pmid-39982348) |
| `lead_t2` | 0.3 | assumption | none | 0 to 0.5 | 0.1 to 0.4 | [PMID 25435509](../SOURCES.md#pmid-25435509), [PMID 38248631](../SOURCES.md#pmid-38248631) |
| `p_ert_t2` | 0.67 | derived | none | 0.2 to 1 | 0.2 to 0.8 | [PMID 40407517](../SOURCES.md#pmid-40407517), [PMID 38248631](../SOURCES.md#pmid-38248631), [PMID 37715271](../SOURCES.md#pmid-37715271) |
| `dose_t2` | 60 | assumption | none | 30 to 60 | none | none named |
| `wt_t2` | 5 | assumption | none | 3 to 8 | none | none named |
| `qaly_t2` | 0 | assumption | none | -0.05 to 0.05 | -0.02 to 0.02 | [PMID 25435509](../SOURCES.md#pmid-25435509), [PMID 38248631](../SOURCES.md#pmid-38248631), [PMID 20301446](../SOURCES.md#pmid-20301446) |
| `a_u_t3` | 1.9 | proxy_published | none | 1 to 3 | 1.4 to 2.6 | [PMID 41821052](../SOURCES.md#pmid-41821052) |
| `a_s_t3` | 0.5 | proxy_published | none | 0.1 to 1.5 | 0.5 to 1.5 | [PMID 37715271](../SOURCES.md#pmid-37715271) |
| `qaly_neuro_t3` | 0 | assumption | none | 0 to 0.3 | 0 to 0.1 | [PMID 24984925](../SOURCES.md#pmid-24984925), [PMID 38909587](../SOURCES.md#pmid-38909587) |

**Worked example.** $u = 4.467$; a child-year of ERT costs $47 \times 19.2 \times 26 \times 4.467 + 26 \times 311.46 = 112{,}904$, an adult-year $404{,}467$. $f_{no} = 0.1538$, $f_2 = 0.0218$, $f_3 = 0.0109$. Before the known share, $Q = -0.05763$ and $C = 245{,}593$; $\Delta Q = 0.88 \times (-0.05763 - 0.005) = -0.055111$; $\Delta C = 0.88 \times (245{,}593 + 675.07) = 216{,}716.34$. Code: −0.055111 and 216,716.34. Match.

**Outputs.**
- Registry row `ped081` (rank 81); slot status `modelled_not_wired`; reason: the benefit rests on four labeled assumptions with zero in range (d_sym, s_avoid, s_avoid_ad, loss_irrev_qaly); with them at zero the QALY is -0.22 and the payer cost positive, and the payer cost at base is \$217,000 per child (enzyme replacement from first signs); kept as research, not priced.
- Code output per child with a reported result (2024 USD): incremental QALY -0.055111; total cost 216,716.34; household cost 0.00; payer cost 216,716.34.
- Registry figures (2024 USD, λ = 100,000): person NMB `net_monetary_benefit` = -5,511; full-cost NMB `net_monetary_benefit_full_cost` = -222,227.
- Engine row `carrier_ped_ped081` (2019 USD, payer cost × f_p(2024) = 0.88396): person `nmb` = -5,510.00; `nmb_full_cost` = -197,078.62; `max_age` 18.0; held (shown by `held_rows` only, never summed); decision key `ped_ped081`.
- Grade (`data/pediatric_registry/research_grade.json`): `DEVELOPMENTAL`; top drivers `p_overtreat`, `lead_ad`, `pen_adult`; unsourced drivers `p_overtreat`, `lead_ad`, `pen_adult`; sign-crossing inputs none.
- Largest one-way swings (`one_way`, full-cost NMB; break-evens in the stored, unrestated units): `p_overtreat` 0 to 0.5: full-cost NMB -222,227 to -2,401,015; `lead_ad` 0 to 15: full-cost NMB -139,779 to -429,218; `pen_adult` 0 to 0.4: full-cost NMB -139,988 to -359,294.
- PSA, 20,000 triangular draws (`psa_full_cost`): mean full-cost NMB -501,901, 95% interval -1,072,467 to -154,620, P(NMB > 0) 0.0; person perspective (`psa`): mean -11,574, P(> 0) 0.155.
- Value per newborn screened (NMB × yield 2.28e-05): person -0.1257, full cost -5.0668; full cost at the yield's low and high ends -1.3245 and -9.3336.
- Surfaces: see B.0.8 (the engine row's surfaces and ledger).
- Scenario "ERT started on a biomarker rise in half of the children who never need it" (`p_overtreat` 0.5): $\Delta Q$ −1.0961, payer 2,291,409, full-cost NMB −2,401,015.

<a id="b037"></a>
### Alagille syndrome (JAG1, NOTCH2)

**Decision:** confirmation and counseling, a shortened biliary-atresia work-up and an avoided Kasai operation when the result is back first, and light follow-up for non-cholestatic carriers, against clinical diagnosis. Held: `modelled_not_wired`; in `HELD_VALUES`.

**Where:** `econ/research/pediatric_models_wave1.py` (`alagille`, `_alagille_share_after`, `ALAGILLE_BASE`, `ALAGILLE_SCENARIOS`); `w_kasai` 0.43 set by the author (`_DECIDED`, decision D-011). Reachability: tools only; held row only.

**Equations.** $\phi(d)$ is the share of Kasai operations done after day $d$: one minus a piecewise-linear CDF through (`kasai_day_min`, 0), (`kasai_q1_day`, 0.25), (`kasai_median_day`, 0.5), (`kasai_q3_day`, 0.75), (`kasai_day_max`, 1). With $LE$ `life_expectancy`, $a_e$ `age_event`, $Q_D = u_b\,a(LE - a_e)\,v^{a_e}$, $Q_T = \delta_T\,a(LE - a_e)\,v^{a_e}$, $b = 1 - n_{18}$ and the excess transplant-or-death risk after a Kasai $x = \max(0,\ 1 - (1 - b)^{HR} - b)$:

$$
N = p_{nc}\,k_r\,\phi(R)\,p_{av}, \qquad \Delta Q = N\,w\,x\,\big[d_s\,Q_D + (1 - d_s)\,Q_T\big] + Q_{scen} - q_l
$$

$$
\Delta C = -N\big[c_K + w\,x\,(1 - d_s)\,c_{LT}\,v^{a_e}\big] - p_{nc}\,s_w\,c_w + C_{scen} + C_{ch} + C_{pa} + C_{co} - p_{nc}\,p_g\,C_{ch} + (1 - p_{nc})(1 - k)\big[C_{be} + C_{bl} + (c_{sv} + c_{sl})\,a(n_s)\big]
$$

$Q_{scen}$ and $C_{scen}$ are the vascular-surveillance and pre-pruritus IBAT-inhibitor branches, whose shares (`vasc_surveillance_share`, `ibat_pre_share`) are 0 at base; they run only in `ALAGILLE_SCENARIOS`. Symbols: $u_b$ `u_baseline`; $\delta_T$ `lt_decrement`; $p_{nc}$ `p_nc`; $k_r$ `kasai_rate_usual`; $R$ `result_day`; $p_{av}$ `p_avoid_kasai`; $n_{18}$ `nls18_nonkasai`; $HR$ `hr_kasai`; $d_s$ `death_share_events`; $w$ `w_kasai`; $c_K$ `c_kasai`; $c_{LT}$ `c_lt`; $s_w$, $c_w$ `share_workup_saved`, `c_workup`; $C_{ch}$, $C_{pa}$, $C_{co}$ `c_confirm_child`, `c_parents`, `c_counselling`; $p_g$ `p_genetic_usual`; $k$ `share_known_family`; $C_{be}$, $C_{bl}$ `c_baseline_eval`, `c_baseline_labs`; $c_{sv}$, $c_{sl}$ `c_surv_visit`, `c_surv_labs`; $n_s$ `years_surv`; $q_l$ `label_qaly_harm`.

| Symbol (code key) | Value | Tier | Price year (value in 2024 USD) | One-way range | PSA range | Source as the code cites it |
|---|---|---|---|---|---|---|
| `life_expectancy` | 78.4 | published | none | 70 to 85 | none | [PMID 41661677](../SOURCES.md#pmid-41661677) |
| `age_event` | 2.7 | derived | none | 1.5 to 5 | none | [PMID 36036223](../SOURCES.md#pmid-36036223) |
| `u_baseline` | 0.87 | assumption | none | 0.7 to 0.95 | 0.78 to 0.92 | [PMID 26059338](../SOURCES.md#pmid-26059338) |
| `lt_decrement` | 0.09 | proxy_published | none | 0.054 to 0.126 | 0.054 to 0.126 | [PMID 10827235](../SOURCES.md#pmid-10827235) |
| `p_nc` | 0.275 | derived | none | 0.17 to 0.55 | 0.2 to 0.55 | [PMID 29543694](../SOURCES.md#pmid-29543694), [PMID 14684686](../SOURCES.md#pmid-14684686), [PMID 36036223](../SOURCES.md#pmid-36036223) |
| `share_known_family` | 0.1 | assumption | none | 0 to 0.4 | 0 to 0.3 | [PMID 20301450](../SOURCES.md#pmid-20301450), [PMID 36036223](../SOURCES.md#pmid-36036223), [PMID 14684686](../SOURCES.md#pmid-14684686) |
| `result_day` | 34 | proxy_published | none | 13 to 75 | 13 to 60 | [PMID 39446378](../SOURCES.md#pmid-39446378) |
| `kasai_rate_usual` | 0.09 | published | none | 0.017 to 0.12 | 0.04 to 0.1 | [PMID 36036223](../SOURCES.md#pmid-36036223), [PMID 20601899](../SOURCES.md#pmid-20601899), [PMID 21119543](../SOURCES.md#pmid-21119543) |
| `kasai_q1_day` | 40 | published | none | none | none | [PMID 36036223](../SOURCES.md#pmid-36036223) |
| `kasai_median_day` (read; no effect at the base case) | 61 | published | none | none | none | [PMID 36036223](../SOURCES.md#pmid-36036223) |
| `kasai_q3_day` (read; no effect at the base case) | 75 | published | none | none | none | [PMID 36036223](../SOURCES.md#pmid-36036223) |
| `kasai_day_min` | 14 | assumption | none | 7 to 28 | 10 to 21 | [PMID 36036223](../SOURCES.md#pmid-36036223) |
| `kasai_day_max` (read; no effect at the base case) | 120 | assumption | none | 90 to 180 | 100 to 150 | [PMID 36036223](../SOURCES.md#pmid-36036223) |
| `p_avoid_kasai` | 0.8 | assumption | none | 0.3 to 1 | 0.5 to 0.95 | [PMID 41455948](../SOURCES.md#pmid-41455948) |
| `nls18_nonkasai` | 0.43 | derived | none | 0.24 to 0.6 | 0.35 to 0.5 | [PMID 36036223](../SOURCES.md#pmid-36036223) |
| `hr_kasai` | 3.2 | published | none | 1 to 4.3 | 1.8 to 4.3 | [PMID 36036223](../SOURCES.md#pmid-36036223), [PMID 20601899](../SOURCES.md#pmid-20601899), [PMID 30073479](../SOURCES.md#pmid-30073479) |
| `death_share_events` | 0.156 | derived | none | 0.05 to 0.5 | 0.1 to 0.4 | [PMID 36036223](../SOURCES.md#pmid-36036223), [PMID 20601899](../SOURCES.md#pmid-20601899) |
| `w_kasai` | 0.43 | assumption | none | 0 to 1 | 0 to 1 | [PMID 36036223](../SOURCES.md#pmid-36036223), [PMID 20601899](../SOURCES.md#pmid-20601899), [PMID 30073479](../SOURCES.md#pmid-30073479), [PMID 26473137](../SOURCES.md#pmid-26473137) |
| `c_kasai` | 20,840.84 | derived | 2024 | 15,819.18 to 57,914 | 15,819.18 to 48,926 | [PMID 29773306](../SOURCES.md#pmid-29773306), [PMID 40023994](../SOURCES.md#pmid-40023994), `web:cms-msdrg-v41`, `web:cms-inpatient-by-drg-2024`, `web:cms-physician-by-service-2024` |
| `c_lt` | 211,863 | proxy_published | 2019 (239,674.82) | 100,000 to 540,000 | 150,000 to 400,000 | [PMID 36747344](../SOURCES.md#pmid-36747344) |
| `share_workup_saved` | 0.25 | assumption | none | 0 to 1 | 0 to 0.5 | [PMID 21119543](../SOURCES.md#pmid-21119543) |
| `c_workup` | 4,000 | assumption | none | 1,000 to 10,000 | 2,000 to 8,000 | none named |
| `vasc_surveillance_share` | 0 | assumption | none | 0 to 1 | none | [PMID 27418850](../SOURCES.md#pmid-27418850), [PMID 15990638](../SOURCES.md#pmid-15990638), [PMID 39446153](../SOURCES.md#pmid-39446153) |
| `vasc_death_reduction` (read; no effect at the base case) | 0.2 | assumption | none | 0 to 0.5 | none | none named |
| `p_vasc_death` (read; no effect at the base case) | 0.0113 | derived | none | 0.005 to 0.05 | none | [PMID 36036223](../SOURCES.md#pmid-36036223), [PMID 14993126](../SOURCES.md#pmid-14993126), [PMID 10051485](../SOURCES.md#pmid-10051485) |
| `age_vasc_death` (read; no effect at the base case) | 2.2 | derived | none | 1 to 5 | none | [PMID 36036223](../SOURCES.md#pmid-36036223) |
| `c_mra` (read; no effect at the base case) | 3,500 | assumption | none | 0 to 8,000 | none | none named |
| `ibat_pre_share` | 0 | derived | none | 0 to 0.05 | 0 to 0.05 | `web:dailymed-livmarli`, `web:cigna-ip0341-2026`, `web:fepblue-550032-2026`, `web:ctgov-nct04729751` |
| `ibat_pre_lt_reduction` (read; no effect at the base case) | 0.1 | assumption | none | 0 to 0.3 | none | [PMID 38146932](../SOURCES.md#pmid-38146932) |
| `lt_lifetime` (read; no effect at the base case) | 0.504 | published | none | 0.24 to 0.8 | none | [PMID 36036223](../SOURCES.md#pmid-36036223), [PMID 33313463](../SOURCES.md#pmid-33313463) |
| `c_ibat_year` (read; no effect at the base case) | 455,000 | derived | 2024 | 150,000 to 600,000 | none | `web:dailymed-livmarli` |
| `pruritus_onset_age` (read; no effect at the base case) | 1 | derived | none | 0.5 to 2.2 | none | [PMID 36036223](../SOURCES.md#pmid-36036223) |
| `ibat_label_age` (read; no effect at the base case) | 0.25 | published | none | 0.25 to 1 | none | `web:dailymed-livmarli` |
| `c_confirm_child` | 1,000 | assumption | none | 300 to 2,500 | 400 to 2,000 | `web:cms-physician-by-service-2024` |
| `c_parents` | 369.88 | derived | 2024 | 184.94 to 369.88 | none | `web:cms-physician-by-service-2024` |
| `c_counselling` | 160.28 | derived | 2024 | 0 to 800 | none | `web:cms-physician-by-service-2024` |
| `p_genetic_usual` | 0.61 | derived | none | 0.3 to 0.9 | none | [PMID 36036223](../SOURCES.md#pmid-36036223) |
| `c_baseline_eval` | 646.38 | derived | 2024 | 300 to 1,500 | 400 to 1,200 | `web:cms-physician-by-service-2024` |
| `c_baseline_labs` | 111.73 | derived | 2024 | 50 to 600 | 100 to 400 | `web:cms-physician-by-service-2024` |
| `c_surv_visit` | 119.71 | published | 2024 | 60 to 300 | none | `web:cms-physician-by-service-2024` |
| `c_surv_labs` | 62 | derived | 2024 | 0 to 400 | none | `web:cms-physician-by-service-2024` |
| `years_surv` | 78.4 | proxy_published | none | 18 to 78.4 | 18 to 78.4 | [PMID 37584849](../SOURCES.md#pmid-37584849) |
| `label_qaly_harm` | 0.005 | assumption | none | 0 to 0.03 | 0 to 0.015 | none named |
| `assay_sensitivity` (not read by the function) | 0.89 | derived | none | none | none | [PMID 31343788](../SOURCES.md#pmid-31343788), [PMID 40742203](../SOURCES.md#pmid-40742203) |
| `uptake` (not read by the function) | 0.72 | proxy_published | none | none | none | [PMID 39446378](../SOURCES.md#pmid-39446378) |

**Worked example.** $\phi(34) = 1 - 0.25 \times 20/26 = 0.80769$; $x = 1 - 0.43^{3.2} - 0.57 = 0.36284$; $N = 0.275 \times 0.09 \times 0.80769 \times 0.8 = 0.015992$; $Q_D = 23.918$, $Q_T = 2.4743$; $\Delta Q = 0.015992 \times 0.43 \times 0.36284 \times (0.156 \times 23.918 + 0.844 \times 2.4743) - 0.005 = 0.009521$. Costs: Kasai and transplant avoided −799.29, work-up saved −275.00, confirmation net of usual-care sequencing 1,362.41, non-cholestatic follow-up 4,057.46: $\Delta C = 4{,}345.56$. Code: 0.009521 and 4,345.56. Match.

**Outputs.**
- Registry row `ped095` (rank 95); slot status `modelled_not_wired`; reason: assumption-only: the credited QALY is the product of three assumed inputs (w_kasai, p_avoid_kasai, p_nc) on a confounded observational hazard ratio (GALA HR 3.2) and is negative at w_kasai 0 or hr_kasai 1; the payer sign turns inside seven ranges and is at break-even on the repo's own JAG1/NOTCH2 Alagille reading gate (truncating/splice JAG1, NOTCH2 c.4756del); no max_age, so an older child would receive the newborn Kasai value; kept as research, not priced.
- Code output per child with a reported result (2024 USD): incremental QALY 0.009521; total cost 4,345.56; household cost 0.00; payer cost 4,345.56.
- Registry figures (2024 USD, λ = 100,000): person NMB `net_monetary_benefit` = 952; full-cost NMB `net_monetary_benefit_full_cost` = -3,393.
- Engine row `carrier_ped_ped095` (2019 USD, payer cost × f_p(2024) = 0.88396): person `nmb` = 950.00; `nmb_full_cost` = -2,891.30; `max_age` 18.0; held (shown by `held_rows` only, never summed); decision key `ped_ped095`.
- Grade (`data/pediatric_registry/research_grade.json`): `DEVELOPMENTAL`; top drivers `c_surv_labs`, `p_nc`, `c_surv_visit`; unsourced drivers `c_surv_labs`; sign-crossing inputs `p_nc`.
- Largest one-way swings (`one_way`, full-cost NMB; break-evens in the stored, unrestated units): `c_surv_labs` 0 to 400: full-cost NMB -2,178 to -10,021; `p_nc` 0.17 to 0.55: full-cost NMB -5,010 to 840, break-even 0.495453; `c_surv_visit` 60 to 300: full-cost NMB -2,223 to -6,928.
- PSA, 20,000 triangular draws (`psa_full_cost`): mean full-cost NMB -3,941, 95% interval -7,659 to 729, P(NMB > 0) 0.043; person perspective (`psa`): mean 1,230, P(> 0) 0.887.
- Value per newborn screened (NMB × yield 4.506e-05): person 0.0429, full cost -0.1529; full cost at the yield's low and high ends -0.0485 and -0.2393.
- Surfaces: see B.0.8 (the engine row's surfaces and ledger).
- The follow-up of non-cholestatic carriers, 78.4 years of visits and laboratory tests, is the largest cost and the reason the full-cost NMB is negative.

<a id="b038"></a>
### Neurofibromatosis type 1 (NF1)

**Decision:** annual ophthalmology from the result to the age usual care would suspect NF1, so that optic-pathway glioma vision loss is caught earlier, against clinical diagnosis. Held: `modelled_not_wired`; in `HELD_VALUES`.

**Where:** `econ/research/pediatric_models_wave1.py` (`nf1`, `NF1_BASE`); `p_clinical` and `u_loss_unilateral` from `_research_2026_10_18`. Reachability: tools only; held row only.

**Equations.** Symbols: $d$ `de_novo`; $p_k$ `p_parent_known`; $u = d + (1 - d)(1 - p_k)$ (carriers neither known through a parent nor suspected before $a_s$); $a_r$, $a_s$ `a_result`, `a_susp`; $S$ `opg_onset_span`; $\phi = \min((a_s - a_r)/S,\ 1)$; $m$ `manifest`; $p_c$ `p_clinical`; $p_o$ `p_opg`; $p_v$ `p_vloss_opg`; $\alpha$ `avoidable`; $\pi$ `ppv`; $b$ `p_bilateral`; $\ell_b$, $\ell_u$ `u_loss_bilateral`, `u_loss_unilateral`; $a_o$ `a_onset`; $H$ `horizon`; $q_o$ `other_benefit`; $q_l$ `label_harm`; $V$ `visits_per_year`; $c_x$, $c_v$ `exam_cost`, `visit_cost`; $C_k$ `confirm_cost`; $p_g$, $c_g$ `p_usual_gt`, `gt_cost`.

$$
\Delta Q = u\,m\,p_c\,p_o\,p_v\,\phi\,\alpha\,\pi\,\big[b\,\ell_b + (1 - b)\,\ell_u\big]\,a(a_o \to H) + u\,q_o - q_l
$$

$$
\Delta C = C_k\,v^{a_r} + u\,V(c_x + c_v)\,a(a_r \to \max(a_s, a_r)) - u\,p_g\,c_g\,v^{a_s}
$$

| Symbol (code key) | Value | Tier | Price year (value in 2024 USD) | One-way range | PSA range | Source as the code cites it |
|---|---|---|---|---|---|---|
| `manifest` | 1 | published | none | 0.9 to 1 | 0.97 to 1 | [PMID 31010905](../SOURCES.md#pmid-31010905) |
| `de_novo` | 0.42 | published | none | 0.3 to 0.6 | 0.35 to 0.5 | [PMID 20082463](../SOURCES.md#pmid-20082463), [PMID 31010905](../SOURCES.md#pmid-31010905) |
| `p_parent_known` | 0.6 | assumption | none | 0.3 to 0.95 | 0.45 to 0.8 | [PMID 36717073](../SOURCES.md#pmid-36717073), [PMID 29215653](../SOURCES.md#pmid-29215653), [PMID 9208248](../SOURCES.md#pmid-9208248) |
| `a_result` | 0.15 | assumption | none | 0.04 to 0.5 | 0.05 to 0.3 | none named |
| `a_susp` | 2 | assumption | none | 0.5 to 4.7 | 1 to 3.5 | [PMID 31010905](../SOURCES.md#pmid-31010905), [PMID 36717073](../SOURCES.md#pmid-36717073), [PMID 10699117](../SOURCES.md#pmid-10699117), [PMID 9208248](../SOURCES.md#pmid-9208248) |
| `opg_onset_span` | 6 | assumption | none | 3 to 10.4 | 4 to 7 | [PMID 31010905](../SOURCES.md#pmid-31010905), [PMID 26233602](../SOURCES.md#pmid-26233602), [PMID 26774135](../SOURCES.md#pmid-26774135), [PMID 10699117](../SOURCES.md#pmid-10699117), [PMID 15019338](../SOURCES.md#pmid-15019338), [PMID 20451859](../SOURCES.md#pmid-20451859) |
| `p_opg` | 0.18 | published | none | 0.1 to 0.2 | 0.147 to 0.2 | [PMID 26233602](../SOURCES.md#pmid-26233602), [PMID 26774135](../SOURCES.md#pmid-26774135), [PMID 31010905](../SOURCES.md#pmid-31010905) |
| `p_vloss_opg` | 0.15 | derived | none | 0.05 to 0.45 | 0.1 to 0.25 | [PMID 26233602](../SOURCES.md#pmid-26233602), [PMID 26774135](../SOURCES.md#pmid-26774135), [PMID 31010905](../SOURCES.md#pmid-31010905), [PMID 29246098](../SOURCES.md#pmid-29246098) |
| `avoidable` | 0.2 | assumption | none | 0 to 0.6 | 0 to 0.4 | [PMID 15150770](../SOURCES.md#pmid-15150770), [PMID 26233602](../SOURCES.md#pmid-26233602), [PMID 26774135](../SOURCES.md#pmid-26774135), [PMID 22474213](../SOURCES.md#pmid-22474213), [PMID 31010905](../SOURCES.md#pmid-31010905), [PMID 42150614](../SOURCES.md#pmid-42150614), [PMID 41314279](../SOURCES.md#pmid-41314279) |
| `ppv` | 0.97 | assumption | none | 0.85 to 1 | 0.93 to 1 | [PMID 31010905](../SOURCES.md#pmid-31010905) |
| `p_bilateral` | 0.31 | derived | none | 0.142 to 0.53 | 0.15 to 0.5 | [PMID 32283094](../SOURCES.md#pmid-32283094), [PMID 15019338](../SOURCES.md#pmid-15019338) |
| `p_clinical` | 0.55 | derived | none | 0.54 to 1 | 0.54 to 0.85 | [PMID 40169570](../SOURCES.md#pmid-40169570), [PMID 41277540](../SOURCES.md#pmid-41277540) |
| `u_loss_bilateral` | 0.27 | proxy_published | none | 0.07 to 0.45 | 0.16 to 0.3 | [PMID 12799229](../SOURCES.md#pmid-12799229) |
| `u_loss_unilateral` | 0.037 | proxy_published | none | 0.0004 to 0.07 | 0.0004 to 0.05 | [PMID 12799229](../SOURCES.md#pmid-12799229), [PMID 20697731](../SOURCES.md#pmid-20697731) |
| `a_onset` | 3 | proxy_published | none | 1 to 6 | 2 to 4.5 | [PMID 26233602](../SOURCES.md#pmid-26233602), [PMID 26774135](../SOURCES.md#pmid-26774135) |
| `horizon` | 71.5 | proxy_published | none | 55 to 78.4 | 62 to 75 | [PMID 21694737](../SOURCES.md#pmid-21694737) |
| `other_benefit` | 0 | assumption | none | 0 to 0.02 | 0 to 0.01 | [PMID 26314566](../SOURCES.md#pmid-26314566), [PMID 16217056](../SOURCES.md#pmid-16217056), [PMID 31010905](../SOURCES.md#pmid-31010905), [PMID 40120336](../SOURCES.md#pmid-40120336) |
| `label_harm` | 0.001 | assumption | none | 0 to 0.019 | 0 to 0.004 | [PMID 34424265](../SOURCES.md#pmid-34424265), [PMID 9208248](../SOURCES.md#pmid-9208248), [PMID 18762606](../SOURCES.md#pmid-18762606) |
| `visits_per_year` | 1 | published | none | 1 to 2 | 1 to 1.5 | [PMID 31010905](../SOURCES.md#pmid-31010905), [PMID 25797697](../SOURCES.md#pmid-25797697) |
| `exam_cost` | 124.79 | published | 2024 | 75.05 to 226.69 | 90 to 180 | `web:cms-physician-by-service-2024` |
| `visit_cost` | 119.71 | published | 2024 | 61.15 to 276.45 | 85 to 200 | `web:cms-physician-by-service-2024` |
| `confirm_cost` | 345.22 | derived | 2024 | 300 to 1,200 | 300 to 1,200 | `web:cms-physician-by-service-2024` |
| `p_usual_gt` | 0.176 | derived | none | 0.05 to 0.5 | 0.1 to 0.3 | [PMID 36717073](../SOURCES.md#pmid-36717073) |
| `gt_cost` | 2,073.09 | derived | 2024 | 800 to 2,500 | 800 to 2,500 | `web:cms-physician-by-service-2024` |
| `assay_sensitivity` (not read by the function) | 0.84 | derived | none | none | none | [PMID 34012067](../SOURCES.md#pmid-34012067), [PMID 31010905](../SOURCES.md#pmid-31010905), [PMID 34535841](../SOURCES.md#pmid-34535841), [PMID 42616921](../SOURCES.md#pmid-42616921) |
| `uptake` (not read by the function) | 0.72 | proxy_published | none | none | none | [PMID 39446378](../SOURCES.md#pmid-39446378) |

**Worked example.** $u = 0.652$, $\phi = 1.85/6 = 0.30833$; cases averted $0.652 \times 0.55 \times 0.18 \times 0.15 \times 0.30833 \times 0.2 \times 0.97 = 0.00057915$; QALYs per case $0.10923 \times a(3 \to 71.5) = 2.8921$; $\Delta Q = 0.00057915 \times 2.8921 - 0.001 = 0.000675$. $\Delta C = 343.69 + 0.652 \times 244.50 \times 1.7660 - 0.652 \times 0.176 \times 2{,}073.09 \times v^{2} = 343.69 + 281.52 - 224.24 = 400.98$. Code: 0.000675 and 400.98. Match.

**Outputs.**
- Registry row `ped008` (rank 8); slot status `modelled_not_wired`; reason: assumption-only: the one credited pathway (permanent optic-pathway-glioma vision loss averted by eye examination from the result instead of from usual-care suspicion) is scaled by `avoidable`, which nobody measured (assumed 0.2, range from 0); at zero the QALY is -0.001; kept as research, not priced.
- Code output per child with a reported result (2024 USD): incremental QALY 0.000675; total cost 400.98; household cost 0.00; payer cost 400.98.
- Registry figures (2024 USD, λ = 100,000): person NMB `net_monetary_benefit` = 67; full-cost NMB `net_monetary_benefit_full_cost` = -333.
- Engine row `carrier_ped_ped008` (2019 USD, payer cost × f_p(2024) = 0.88396): person `nmb` = 70.00; `nmb_full_cost` = -284.45; `max_age` 18.0; held (shown by `held_rows` only, never summed); decision key `ped_ped008`.
- Grade (`data/pediatric_registry/research_grade.json`): `DEVELOPMENTAL`; top drivers `label_harm`, `other_benefit`, `confirm_cost`, `p_usual_gt`, `avoidable`, `p_vloss_opg`; unsourced drivers `label_harm`, `other_benefit`, `avoidable`; sign-crossing inputs `other_benefit`, `p_usual_gt`, `avoidable`, `p_vloss_opg`.
- Largest one-way swings (`one_way`, full-cost NMB; break-evens in the stored, unrestated units): `label_harm` 0 to 0.019: full-cost NMB -233 to -2,133; `other_benefit` 0 to 0.02: full-cost NMB -333 to 971, break-even 0.00511478; `confirm_cost` 300 to 1,200: full-cost NMB -288 to -1,184.
- PSA, 20,000 triangular draws (`psa_full_cost`): mean full-cost NMB -522, 95% interval -1,140 to 75, P(NMB > 0) 0.044; person perspective (`psa`): mean 261, P(> 0) 0.897.
- Value per newborn screened (NMB × yield 0.0003705): person 0.025, full cost -0.1236; full cost at the yield's low and high ends -0.1112 and -0.1667.
- Surfaces: see B.0.8 (the engine row's surfaces and ledger).

<a id="b039"></a>
### Hereditary hemochromatosis, boys with C282Y/C282Y (HFE)

**Decision:** confirmation (CPT 81256) and counseling at birth, recall for ferritin and transferrin saturation in adulthood, annual monitoring and venesection when iron indices rise, against usual care (about 4% of homozygous men identified before symptoms). Boys only (`sex` "male"); the allele gate admits C282Y only.

**Where:** `econ/research/pediatric_models_hh.py` (`hh`, `_gain`, `HH_BASE`, `HH_RANGES`, `HH_PSA_RANGES`, `HH_SCENARIOS`; registered as `MODELS["hfe"]`, rank 111), calling `econ/pathways/iron/hfe_degraaff2017.py` (`per_identified_qaly`, `state_years_identified`, `lifetime_share_category2`; B.4). Reachability: tools only for the pediatric model; the de Graaff module is PROD_IMPORTED (the adult row). Frozen slot in production; the engine row shares the decision key `hfe_venesection` with the adult row.

**Equations.** $G_\infty$ is the de Graaff Markov gain per identified man at the recall age $a$ (`a_recall`), discounted at `disc` to birth (`offset` = $a$), with the source's category utilities; $G_s$ the same run with utilities held equal (the survival-only gain); `calib` scales the disease-state part:

$$
G = G_s + \text{calib}\,(G_\infty - G_s), \qquad \Delta Q = \rho\,G, \qquad \rho = p_{lab}\,p_{ret}
$$

From `state_years_identified`: discounted years in each category treated ($T_j$) and untreated ($U_j$), and $\varphi = 1 - p_{sq}$, the share not already diagnosed by today's pathway ($p_{sq}$ = `p_status_quo`). Then

$$
\Delta C = C_k + C_g + \rho\Big[(c_v\,n_v + c_l)\,\varphi\sum_j T_j + p_{ov}\,c_p\big(n_i\,v^{a_{ov}} + n_m\,a(a_{ov} \to H)\big) - \text{calib}\,\varphi\big(c_3\,(U_3 - T_3) + c_4\,(U_4 - T_4)\big)\Big]
$$

Symbols: $p_{lab}$ `p_labs`; $p_{ret}$ `p_child_retain`; $C_k$, $C_g$ `c_confirm`, `c_counsel`; $c_v$, $n_v$ `c_visit`, `visits_yr`; $c_l$ `c_lab_yr`; $p_{ov}$ `p_overload`; $c_p$ `c_phleb`; $n_i$, $n_m$ `n_induct`, `n_maint_yr`; $a_{ov}$ `a_overload`; $H$ `horizon`; $c_3$, $c_4$ `c_c3_year`, `c_c4_year`. `mech` (0 = adherence fresh each year) and `util_flat` are switches.

| Symbol (code key) | Value | Tier | Price year (value in 2024 USD) | One-way range | PSA range | Source as the code cites it |
|---|---|---|---|---|---|---|
| `disc` | 0.03 | assumption | none | none | none | none named |
| `a_recall` | 30 | published | none | 30 to 50 | 30 to 45 | [PMID 28035629](../SOURCES.md#pmid-28035629), [PMID 29442300](../SOURCES.md#pmid-29442300) |
| `mech` (read; no effect at the base case) | 0 | derived | none | 0 to 1 | none | [PMID 28035629](../SOURCES.md#pmid-28035629) |
| `util_flat` (read; no effect at the base case) | 0 | derived | none | 0 to 1 | none | [PMID 29442300](../SOURCES.md#pmid-29442300) |
| `calib` | 1 | assumption | none | 0.335 to 1 | 0.335 to 1 | [PMID 18199861](../SOURCES.md#pmid-18199861), [PMID 30651232](../SOURCES.md#pmid-30651232) |
| `p_labs` | 0.688 | proxy_published | none | 0.607 to 0.757 | 0.607 to 0.757 | [PMID 37870835](../SOURCES.md#pmid-37870835) |
| `p_child_retain` | 0.38 | proxy_published | none | 0.25 to 0.73 | 0.25 to 0.73 | [PMID 32149552](../SOURCES.md#pmid-32149552), [PMID 34877221](../SOURCES.md#pmid-34877221), [PMID 32386871](../SOURCES.md#pmid-32386871) |
| `c_confirm` | 65.36 | published | 2026 | none | none | `web:cms-clfs-2026` |
| `c_counsel` | 177.36 | published | 2026 | none | none | `web:cms-pfs-2026-rvu` |
| `c_visit` | 95.19 | published | 2026 | none | none | `web:cms-pfs-2026-rvu` |
| `visits_yr` | 1 | assumption | none | 0.5 to 2 | 0.5 to 1.5 | [PMID 37440950](../SOURCES.md#pmid-37440950) |
| `c_lab_yr` | 38.18 | published | 2026 | none | none | `web:cms-clfs-2026` |
| `horizon` | 80 | assumption | none | none | none | none named |
| `p_overload` | 0.9644 | derived | none | 0.5 to 1 | 0.7 to 1 | [PMID 29442300](../SOURCES.md#pmid-29442300) |
| `a_overload` | 44 | derived | none | none | none | [PMID 29442300](../SOURCES.md#pmid-29442300) |
| `n_induct` | 16 | proxy_published | none | 9.2 to 34 | 12 to 20 | [PMID 26380265](../SOURCES.md#pmid-26380265) |
| `n_maint_yr` | 3.5 | proxy_published | none | 3 to 6 | 3 to 4 | [PMID 29442300](../SOURCES.md#pmid-29442300), [PMID 10378847](../SOURCES.md#pmid-10378847) |
| `c_phleb` | 98.2 | published | 2026 | none | none | `web:cms-pfs-2026-rvu` |
| `c_c3_year` | 0 | assumption | none | 0 to 2,400 | none | [PMID 29442300](../SOURCES.md#pmid-29442300) |
| `c_c4_year` | 12,022 | published | 2022 (12,402.24) | 12,022 to 47,631 | 12,022 to 30,000 | [PMID 37909353](../SOURCES.md#pmid-37909353), [PMID 39773884](../SOURCES.md#pmid-39773884) |

**Worked example.** $p_{sq} = 0.05 \times (0.5 \times 0.92 + 0.5 \times 0.938 \times 0.90 \times 0.92) = 0.042417$, $\varphi = 0.95758$. My independent re-run of the de Graaff cohort (Table 2 transitions, death first, Category 4 mortality × 2.45, half-cycle accounting, discounting at 3% from age 30 to birth) gives $G = 1.08720$ (2.6389 at age 30 times $1.03^{-30}$). $\rho = 0.688 \times 0.38 = 0.26144$; $\Delta Q = 0.284238$. Monitoring $133.37 \times 10.1352 = 1{,}351.74$; venesection 2,383.76; Category 4 care avoided 4,120.03; $\Delta C = 242.72 + 0.26144 \times (1{,}351.74 + 2{,}383.76 - 4{,}120.03) = 142.19$. Code: 0.284238 and 142.19. Match.

**Outputs.**
- Registry row `ped111` (rank 111); slot status `modeled`.
- Code output per child with a reported result (2024 USD): incremental QALY 0.284238; total cost 142.19; household cost 0.00; payer cost 142.19.
- Registry figures (2024 USD, λ = 100,000): person NMB `net_monetary_benefit` = 28,424; full-cost NMB `net_monetary_benefit_full_cost` = 28,282.
- Engine row `carrier_ped_ped111` (2019 USD, payer cost × f_p(2024) = 0.88396): person `nmb` = 28,420.00; `nmb_full_cost` = 28,294.31; `max_age` 18.0; priced: when the row fires, its `nmb` joins the decisions and the research-value sum, subject to `one_per_decision` and the additivity guard; decision key `hfe_venesection`.
- Grade (`data/pediatric_registry/research_grade.json`): `RESEARCH_GRADE_UNVALIDATED`; top drivers `p_child_retain`, `util_flat`, `a_recall`; unsourced drivers none; sign-crossing inputs none.
- Largest one-way swings (`one_way`, full-cost NMB; break-evens in the stored, unrestated units): `p_child_retain` 0.25 to 0.73: full-cost NMB 18,523 to 54,554; `util_flat` 0 to 1: full-cost NMB 28,282 to 1,776; `a_recall` 30 to 50: full-cost NMB 28,282 to 8,667.
- PSA, 20,000 triangular draws (`psa_full_cost`): mean full-cost NMB 23,478, 95% interval 10,238 to 41,691, P(NMB > 0) 1.0; person perspective (`psa`): mean 23,404, P(> 0) 1.0.
- Value per newborn screened (NMB × yield 0.0013693): person 38.9207, full cost 38.726; full cost at the yield's low and high ends 33.9096 and 56.2804.
- Surfaces: see B.0.8 (the engine row's surfaces and ledger).
- Scenarios (`HH_SCENARIOS`): calibrated to HealthIron's 28.4% ($\Delta Q$ 0.108, full-cost NMB +9,939), to UK Biobank's 38.3% (0.139, +13,166), dropouts never resume (0.1669, +16,126), survival gain only (0.0192, +1,776), monitoring from 40 (0.191, +18,796).


<a id="b040"></a>
## B.2 The analyst-scenario rows (50 conditions)

**Decision:** a genomic result changes the action beyond current state newborn screening and the existing clinical pathway, for a child with a true actionable genotype in the scenario's branch (`analyst_scenario.branch`); comparator: current newborn screening and the existing clinical pathway.

**Where:** `econ/research/pediatric_models.py` (`scenario_slot`, `scenario_params`, `SCEN_META`, `SCEN_SOURCED`, `SCEN_SCALE`, `SCEN_GATES`, `SCEN_SEARCHED`, `ADDED_BESIDE`, `_scen`), with the event inputs of 2026-10-30 in `econ/research/pediatric_research_2026_10_30.py` (`_SCEN_VALUES`, `_SCEN_ANCHORED`, `_SCEN_SEARCHED_NOTES`, `_apply_scenarios`); the per-100,000-births arithmetic in `risk/pediatric_registry.py` (`scenario_results`). Reachability: `econ.research.*` tools only; `risk.pediatric_registry` PROD_IMPORTED (its module docstring calls it a validator, "a research ledger; not used by the engine"). Frozen slots in production.

**How a scenario row differs from a researched model.** A researched model has its own structure, a one-way analysis, a PSA and a grade. A scenario row has one generic structure, no one-way analysis or PSA, and the label "Analyst scenario, not externally validated: N of its M inputs are assumptions". Its ten parameters start as the analyst's stated assumptions (`analyst_scenario.parameters`, every number an assumption by the scenario file's own statement) and are then replaced key by key:

1. a **sourced** value (`SCEN_SOURCED[rank][key]`, set by `_scen` in the 2026-10-12 batches and by `_SCEN_VALUES` on 2026-10-30), restated to 2024 dollars by its `price_year` (`cost_factor`); its tier is `published`, `derived` or `proxy_published`;
2. otherwise a **scaled** analyst value (`SCEN_SCALE[(rank, key)]`: the analyst's value times a factor, still an assumption; used for branch alignment, where a gene's genotype-positive births exceed the branch, and for the 2026-10-30 re-anchoring, where `_SCEN_ANCHORED` stores the new value as the factor value/analyst value);
3. otherwise the analyst's value.

A sourced value always wins over a scaled one (`scenario_params`).

**Equations.** Symbols: $y$ `yield_per_100k` (eligible children per 100,000 births); $s_e$ `sensitivity`; $p_c$ `p_changed` (probability the genomic result changes action over newborn screening); $p_a$ `p_avoid` (events avoided per changed action); $q_e$ `qaly_per_event`; $c_a$ `cost_avoided` (payer cost avoided per event); $C_k$ `confirmation_cost` (per detected child); $c_x$ `action_cost` (per changed action); $H_c$ `harms_cost` (per 100,000 births); $\lambda$ the scenario's own `lam` (100,000 in all 50 rows). Per detected child:

$$
\Delta Q = p_c\,p_a\,q_e, \qquad C_{payer} = C_k + p_c\,c_x + \frac{H_c}{y\,s_e} - p_c\,p_a\,c_a
$$

$$
NMB_{person} = \lambda\,\Delta Q, \qquad NMB_{full} = \lambda\,\Delta Q - C_{payer}
$$

The assay cost (`assay_cost`) is never charged in the slot (sequencing is sunk). The person is charged nothing (`cost_to_individual` 0).

The per-100,000-births figures (`scenario_results`, recomputed on the sourced parameters and stored under `uncertainty.scenario_per_100k_births` beside the analyst's own `analyst_results`) use a different accounting, which charges the assay for every birth:

$$
w = \max\big(0,\ \min(a_U, a_E) - \max(a_0, a_R)\big), \qquad V = \lambda\,q_e + c_a, \qquad F = y\,s_e, \qquad F_c = F\,p_c
$$

$$
\text{base} = F_c\,p_a\,V - 100{,}000\,c_{assay} - F\,C_k - F_c\,c_x - H_c \qquad (\text{None when } w \le 0)
$$

with $a_U$, $a_E$, $a_0$, $a_R$ = `usual_age`, `event_age`, `min_age`, `report_age`. It also reports `zero_effect` (base with $p_a = 0$), `triple` ($p_a$ tripled, capped at 1), `break_even_assay` and `required_p_avoid`. The window $w$ is also the source of the row's `lead_window` age rule (B.0.7).

**Gates.** `SCEN_META[rank]` gives each row its inheritance, the genes the engine reads, required and excluded trait tokens, and a reason when it cannot be wired (a repeat expansion, an imprinting defect, a deletion, mitochondrial DNA, or an X-linked gene). `SCEN_GATES` adds row-specific gates: MLD `null_genotype_only`; SMA `single_heterozygote` with a `copy_number_gate` (one SMN1 copy) and a `conditional_context`, so its value stays in the conditional ledger until SMN1 copy number is read; MEN2 an `allele_include` list of codon 634, 883 and 918 alleles; MSUD and Usher a `scope_note` explaining their zero. The FH, MEN2 and HCM rows (`ADDED_BESIDE`, ease ranks 101-103) are added beside the adult finding for the same gene and do not route it.

**Worked example (MEN2, `ped102`).** Sourced: $y = 2.764$, $s_e = 0.983$, $p_c = 0.28$, $p_a = 0.191$ (MTC deaths before 40 avoided per changed child, the 2026-10-30 event), $q_e = 3.45$, $C_k = 692.24$, $c_x = 13{,}500$, $H_c = 0.29$; assumed: $c_a = 250{,}000$. Then $\Delta Q = 0.28 \times 0.191 \times 3.45 = 0.184506$ (stored 0.1845); $C_{payer} = 692.24 + 0.28 \times 13{,}500 + 0.29/(2.764 \times 0.983) - 0.28 \times 0.191 \times 250{,}000 = 692.24 + 3{,}780 + 0.11 - 13{,}370 = -8{,}897.65$; $NMB_{person} = 18{,}450.6$; $NMB_{full} = 27{,}348.25$. Code: 0.1845, −8,897.65, 18,450.6, 27,348.25. Match. Engine (2019 USD): $0.1845 \times 100{,}000 + 8{,}897.65 \times 0.88396 = 26{,}315.17$. Per 100,000 births: $F = 2.7170$, $F_c = 0.76076$, $V = 595{,}000$; base $= 0.76076 \times 0.191 \times 595{,}000 - 630 - 1{,}880.83 - 10{,}270.30 - 0.29 = 73{,}675.53$, against the analyst's stated 66,782.50 on the original parameters. Code: 73,675.53. Match.

**All 50 rows.** My independent recomputation of $\Delta Q$ and $C_{payer}$ from the two equations above matches `scenario_slot` and the stored registry outputs for every row (50 of 50). In the table, (s) marks a sourced value, (x) a scaled analyst value and (a) the analyst's assumption; costs are 2024 USD. "Engine" is the engine row's state at this commit (none: the row is not built because its gene cannot be read or is X-linked).

| Row | Condition | Slot status | Engine | $y \cdot s_e$ per 100k | $p_c$ | $p_a$ | $q_e$ | $c_a$ | $C_k$ | $c_x$ | $H_c$ | $\Delta Q$ | $C_{payer}$ | $NMB_{person}$ | $NMB_{full}$ | Sources as the code cites them |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| `ped001` | Autosomal dominant polycystic kidney disease | `modeled` | priced | 69.75 | 0.36 (s) | 0.02 (a) | 0.5 (a) | 15,000 (a) | 1,200 (a) | 5,000 (a) | 4,000 (a) | 0.0036 | 2,949 | 360 | -2,589 | [PMID 30135240](../SOURCES.md#pmid-30135240), [PMID 36573973](../SOURCES.md#pmid-36573973), `web:analyst-scenarios-2026-10-05`, [PMID 42153368](../SOURCES.md#pmid-42153368), [PMID 40684348](../SOURCES.md#pmid-40684348), `web:fed-g5a-2026` |
| `ped006` | Cystic fibrosis | `modeled` | priced | 18.91 | 0.06 (s) | 0.12 (a) | 2 (a) | 35,000 (a) | 245 (s) | 15,000 (a) | 1,391 (s) | 0.0144 | 966.53 | 1,440 | 473.47 | [PMID 36371312](../SOURCES.md#pmid-36371312), [PMID 15741992](../SOURCES.md#pmid-15741992), [PMID 38940324](../SOURCES.md#pmid-38940324), [PMID 36237137](../SOURCES.md#pmid-36237137), `web:analyst-scenarios-2026-10-05`, [PMID 42153368](../SOURCES.md#pmid-42153368), [PMID 40684348](../SOURCES.md#pmid-40684348), `web:fed-g5a-2026`, [PMID 28129811](../SOURCES.md#pmid-28129811), `web:cms-clfs-2026`, `web:cms-pfs-2026-rvu`, `web:gnomad-v4` |
| `ped010` | Sickle cell disease | `modeled` | priced | 46.35 | 0.021 (s) | 0.1 (a) | 3 (a) | 55,000 (a) | 263 (s) | 20,000 (a) | 3,216 (s) | 0.0063 | 636.89 | 630 | -6.89 | [PMID 25979783](../SOURCES.md#pmid-25979783), [PMID 25255366](../SOURCES.md#pmid-25255366), `web:analyst-scenarios-2026-10-05`, [PMID 2321611](../SOURCES.md#pmid-2321611), [PMID 10657834](../SOURCES.md#pmid-10657834), [PMID 42153368](../SOURCES.md#pmid-42153368), [PMID 40684348](../SOURCES.md#pmid-40684348), `web:fed-g5a-2026`, `web:cms-clfs-2026`, `web:cms-pfs-2026-rvu`, `web:gnomad-v4` |
| `ped015` | Fragile X syndrome | `modelled_not_wired` | none | 0.9 | 0.4 (a) | 0.06 (a) | 1 (a) | 20,000 (a) | 1,400 (a) | 15,000 (a) | 5,000 (a) | 0.024 | 12,476 | 2,400 | -10,076 | `web:analyst-scenarios-2026-10-05`, [PMID 42153368](../SOURCES.md#pmid-42153368), [PMID 40684348](../SOURCES.md#pmid-40684348), `web:fed-g5a-2026` |
| `ped016` | Duchenne and Becker muscular dystrophy | `modelled_not_wired` | none | 0.85 | 0.2 (a) | 0.1 (a) | 2 (a) | 80,000 (a) | 1,200 (a) | 70,000 (a) | 5,000 (a) | 0.04 | 19,482 | 4,000 | -15,482 | `web:analyst-scenarios-2026-10-05`, [PMID 42153368](../SOURCES.md#pmid-42153368), [PMID 40684348](../SOURCES.md#pmid-40684348), `web:fed-g5a-2026` |
| `ped021` | Prader-Willi syndrome | `modelled_not_wired` | none | 0.9 | 0.2 (a) | 0.06 (a) | 0.8 (a) | 25,000 (a) | 1,700 (a) | 7,000 (a) | 4,000 (a) | 0.0096 | 7,244 | 960 | -6,284 | `web:analyst-scenarios-2026-10-05`, [PMID 42153368](../SOURCES.md#pmid-42153368), [PMID 40684348](../SOURCES.md#pmid-40684348), `web:fed-g5a-2026` |
| `ped024` | Myotonic dystrophy type 1 (incl. congenital) | `modelled_not_wired` | none | 0.9 | 0.2 (a) | 0.05 (a) | 2 (a) | 100,000 (a) | 1,800 (a) | 12,000 (a) | 4,000 (a) | 0.02 | 7,644 | 2,000 | -5,644 | `web:analyst-scenarios-2026-10-05`, [PMID 42153368](../SOURCES.md#pmid-42153368), [PMID 40684348](../SOURCES.md#pmid-40684348), `web:fed-g5a-2026` |
| `ped025` | Primary carnitine deficiency | `modeled` | priced | 1.15 | 0.24 (s) | 0.12 (a) | 3 (a) | 90,000 (a) | 615.24 (s) | 17,308 (x) | 0 (s) | 0.0864 | 2,177 | 8,640 | 6,463 | [PMID 32915168](../SOURCES.md#pmid-32915168), [PMID 33757571](../SOURCES.md#pmid-33757571), [PMID 28841266](../SOURCES.md#pmid-28841266), `web:analyst-scenarios-2026-10-05`, [PMID 42153368](../SOURCES.md#pmid-42153368), [PMID 40684348](../SOURCES.md#pmid-40684348), `web:fed-g5a-2026`, [PMID 28711408](../SOURCES.md#pmid-28711408), [PMID 22420015](../SOURCES.md#pmid-22420015), `web:cms-clfs-2026`, `web:cms-pfs-2026-rvu`, `web:gnomad-v4` |
| `ped028` | Spinal muscular atrophy (5q, SMN1) | `modeled` | conditional | 0.2 | 0.9 (s) | 0.6 (s) | 7.9 (s) | 350,000 (a) | 773.56 (s) | 0 (s) | 5,000 (a) | 4.266 | -163,226 | 426,600 | 589,826 | [PMID 39008286](../SOURCES.md#pmid-39008286), [PMID 10679938](../SOURCES.md#pmid-10679938), [PMID 33062891](../SOURCES.md#pmid-33062891), `web:analyst-scenarios-2026-10-05`, [PMID 39051405](../SOURCES.md#pmid-39051405), `web:curesma-nbs`, [PMID 35715566](../SOURCES.md#pmid-35715566), [PMID 33743238](../SOURCES.md#pmid-33743238), `web:icer-sma-2019`, [PMID 42153368](../SOURCES.md#pmid-42153368), [PMID 40684348](../SOURCES.md#pmid-40684348), `web:fed-g5a-2026`, `web:cms-clfs-2026`, `web:cms-pfs-2026-rvu`, `web:novartis-zolgensma-2019` |
| `ped030` | Alpha-thalassemia (HbH disease / Hb Bart) | `modelled_not_wired` | none | 0.9 | 0.15 (a) | 0.06 (a) | 0.5 (a) | 25,000 (a) | 800 (a) | 6,000 (a) | 3,000 (a) | 0.0045 | 4,808 | 450 | -4,358 | `web:analyst-scenarios-2026-10-05`, [PMID 42153368](../SOURCES.md#pmid-42153368), [PMID 40684348](../SOURCES.md#pmid-40684348), `web:fed-g5a-2026` |
| `ped036` | Beckwith-Wiedemann spectrum | `modelled_not_wired` | none | 0.65 | 0.25 (a) | 0.06 (a) | 3 (a) | 180,000 (a) | 2,000 (a) | 12,000 (a) | 5,000 (a) | 0.045 | 9,992 | 4,500 | -5,492 | `web:analyst-scenarios-2026-10-05`, [PMID 42153368](../SOURCES.md#pmid-42153368), [PMID 40684348](../SOURCES.md#pmid-40684348), `web:fed-g5a-2026` |
| `ped040` | MCAD deficiency | `modeled` | priced | 5.27 | 0.01 (s) | 0.16 (s) | 3.3 (s) | 140,000 (a) | 564.63 (s) | 12,000 (a) | 376.75 (s) | 0.0053 | 532.07 | 528 | -4.07 | [PMID 32915168](../SOURCES.md#pmid-32915168), [PMID 17208640](../SOURCES.md#pmid-17208640), `web:analyst-scenarios-2026-10-05`, [PMID 32778825](../SOURCES.md#pmid-32778825), [PMID 22681855](../SOURCES.md#pmid-22681855), [PMID 42153368](../SOURCES.md#pmid-42153368), [PMID 40684348](../SOURCES.md#pmid-40684348), `web:fed-g5a-2026`, [PMID 20301597](../SOURCES.md#pmid-20301597), `web:cms-clfs-2026`, `web:cms-pfs-2026-rvu`, `web:gnomad-v4` |
| `ped043` | Classic congenital adrenal hyperplasia (21-OH) | `modeled` | priced | 3.23 | 0.036 (s) | 0.54 (s) | 0.91 (s) | 10,303 (s) | 350 (s) | 7.39 (s) | 0 (s) | 0.0177 | 149.97 | 1,769 | 1,619 | [PMID 38701341](../SOURCES.md#pmid-38701341), [PMID 15941926](../SOURCES.md#pmid-15941926), [PMID 27041116](../SOURCES.md#pmid-27041116), [PMID 32959514](../SOURCES.md#pmid-32959514), [PMID 26296712](../SOURCES.md#pmid-26296712), [PMID 8135566](../SOURCES.md#pmid-8135566), [PMID 22241917](../SOURCES.md#pmid-22241917), [PMID 19012627](../SOURCES.md#pmid-19012627), [PMID 17199092](../SOURCES.md#pmid-17199092), [PMID 33233828](../SOURCES.md#pmid-33233828), `web:cms-inpatient-by-drg-2024`, [PMID 42153368](../SOURCES.md#pmid-42153368), [PMID 40684348](../SOURCES.md#pmid-40684348), `web:fed-g5a-2026`, `web:cms-clfs-2026`, `web:cms-pfs-2026-rvu`, `web:gnomad-v4` |
| `ped045` | X-linked adrenoleukodystrophy | `modelled_not_wired` | none | 0.9 | 0.08 (a) | 0.2 (a) | 5 (a) | 300,000 (a) | 1,800 (a) | 300,000 (a) | 4,000 (a) | 0.08 | 25,444 | 8,000 | -17,444 | `web:analyst-scenarios-2026-10-05`, [PMID 42153368](../SOURCES.md#pmid-42153368), [PMID 40684348](../SOURCES.md#pmid-40684348), `web:fed-g5a-2026` |
| `ped047` | KCNQ2-related disorders | `modeled` | priced | 4.59 | 0.08878 (x) | 0.15 (a) | 2 (a) | 40,000 (a) | 1,215 (s) | 21.47 (s) | 0 (s) | 0.0266 | 684.47 | 2,664 | 1,979 | [PMID 32168371](../SOURCES.md#pmid-32168371), [PMID 31302675](../SOURCES.md#pmid-31302675), `web:gnomad-v4`, [PMID 42081271](../SOURCES.md#pmid-42081271), `web:analyst-scenarios-2026-10-05`, [PMID 42153368](../SOURCES.md#pmid-42153368), [PMID 40684348](../SOURCES.md#pmid-40684348), `web:fed-g5a-2026`, `web:cms-clfs-2026`, `web:cms-pfs-2026-rvu`, [PMID 42610455](../SOURCES.md#pmid-42610455) |
| `ped049` | Smith-Lemli-Opitz syndrome | `modeled` | priced | 3.47 | 0.25 (a) | 0.03 (a) | 0.7 (a) | 15,000 (a) | 571.85 (s) | 5,000 (a) | 172.63 (s) | 0.0052 | 1,759 | 525 | -1,234 | [PMID 11471166](../SOURCES.md#pmid-11471166), [PMID 15480380](../SOURCES.md#pmid-15480380), [PMID 28166604](../SOURCES.md#pmid-28166604), `web:gnomad-v4`, [PMID 10677299](../SOURCES.md#pmid-10677299), `web:analyst-scenarios-2026-10-05`, [PMID 42153368](../SOURCES.md#pmid-42153368), [PMID 40684348](../SOURCES.md#pmid-40684348), `web:fed-g5a-2026`, [PMID 20301322](../SOURCES.md#pmid-20301322), `web:cms-clfs-2026`, `web:cms-pfs-2026-rvu` |
| `ped051` | Classical Ehlers-Danlos syndrome | `modeled` | priced | 4.2 | 0.35 (a) | 0.05 (a) | 0.25 (a) | 5,000 (a) | 362.56 (s) | 1,500 (a) | 0 (s) | 0.0044 | 800.06 | 437.5 | -362.56 | [PMID 30342098](../SOURCES.md#pmid-30342098), `web:gnomad-v4`, [PMID 22696272](../SOURCES.md#pmid-22696272), [PMID 34265140](../SOURCES.md#pmid-34265140), `web:analyst-scenarios-2026-10-05`, [PMID 42153368](../SOURCES.md#pmid-42153368), [PMID 40684348](../SOURCES.md#pmid-40684348), `web:fed-g5a-2026`, [PMID 20301422](../SOURCES.md#pmid-20301422), `web:cms-clfs-2026`, `web:cms-pfs-2026-rvu` |
| `ped053` | Autosomal recessive polycystic kidney disease | `modeled` | priced | 1.03 | 0.45 (s) | 0.017 (s) | 0.355 (s) | 9,864 (s) | 1,116 (s) | 931.58 (x) | 0 (s) | 0.0027 | 1,460 | 271.57 | -1,189 | `web:gnomad-v4`, [PMID 16523049](../SOURCES.md#pmid-16523049), [PMID 12579400](../SOURCES.md#pmid-12579400), [PMID 23041322](../SOURCES.md#pmid-23041322), [PMID 9203177](../SOURCES.md#pmid-9203177), [PMID 40675343](../SOURCES.md#pmid-40675343), [PMID 27663417](../SOURCES.md#pmid-27663417), [PMID 35706101](../SOURCES.md#pmid-35706101), [PMID 33522602](../SOURCES.md#pmid-33522602), [PMID 42842335](../SOURCES.md#pmid-42842335), [PMID 30018070](../SOURCES.md#pmid-30018070), `web:cms-inpatient-by-drg-2024`, [PMID 42153368](../SOURCES.md#pmid-42153368), [PMID 40684348](../SOURCES.md#pmid-40684348), `web:fed-g5a-2026`, [PMID 25015577](../SOURCES.md#pmid-25015577), `web:cms-clfs-2026`, `web:cms-pfs-2026-rvu`, `web:analyst-scenarios-2026-10-05` |
| `ped055` | Childhood-onset mitochondrial respiratory chain disorders | `modeled` | priced | 1.61 | 0.225 (s) | 0.444 (s) | 0.62 (x) | 36,719 (s) | 926.33 (s) | -50.72 (x) | 0 (s) | 0.0619 | -2,753 | 6,194 | 8,947 | `web:gnomad-v4`, `web:analyst-scenarios-2026-10-05`, [PMID 38975049](../SOURCES.md#pmid-38975049), [PMID 38860231](../SOURCES.md#pmid-38860231), [PMID 38535617](../SOURCES.md#pmid-38535617), [PMID 42153368](../SOURCES.md#pmid-42153368), [PMID 40684348](../SOURCES.md#pmid-40684348), `web:fed-g5a-2026`, [PMID 28749475](../SOURCES.md#pmid-28749475), `web:cms-clfs-2026`, `web:cms-pfs-2026-rvu`, [PMID 38845467](../SOURCES.md#pmid-38845467) |
| `ped057` | Usher syndrome | `modeled` | priced | 2.93 | 0.4 (a) | 0 (s) | 1.2 (a) | 30,000 (a) | 928.53 (s) | 1,247 (x) | 1,910 (s) | 0.0 | 2,079 | 0 | -2,079 | [PMID 40248902](../SOURCES.md#pmid-40248902), [PMID 27460420](../SOURCES.md#pmid-27460420), `web:analyst-scenarios-2026-10-05`, [PMID 38987893](../SOURCES.md#pmid-38987893), [PMID 26035143](../SOURCES.md#pmid-26035143), [PMID 42153368](../SOURCES.md#pmid-42153368), [PMID 40684348](../SOURCES.md#pmid-40684348), `web:fed-g5a-2026`, [PMID 20301442](../SOURCES.md#pmid-20301442), `web:cms-clfs-2026`, `web:cms-pfs-2026-rvu`, `web:gnomad-v4` |
| `ped059` | Phenylketonuria (PAH deficiency) | `modeled` | priced | 3.53 | 0.01 (s) | 0.1 (a) | 3 (a) | 60,000 (a) | 564.63 (s) | 12,000 (a) | 746.37 (s) | 0.003 | 836.31 | 300 | -536.31 | [PMID 32915168](../SOURCES.md#pmid-32915168), [PMID 32668217](../SOURCES.md#pmid-32668217), [PMID 19946181](../SOURCES.md#pmid-19946181), [PMID 32778825](../SOURCES.md#pmid-32778825), [PMID 34065950](../SOURCES.md#pmid-34065950), `web:analyst-scenarios-2026-10-05`, [PMID 42153368](../SOURCES.md#pmid-42153368), [PMID 40684348](../SOURCES.md#pmid-40684348), `web:fed-g5a-2026`, [PMID 20301677](../SOURCES.md#pmid-20301677), `web:cms-clfs-2026`, `web:cms-pfs-2026-rvu`, `web:gnomad-v4` |
| `ped060` | Smith-Magenis syndrome | `modeled` | priced | 0.4 | 0.4 (a) | 0.08 (a) | 0.4 (a) | 10,000 (a) | 362.56 (s) | 6,000 (a) | 0 (s) | 0.0128 | 2,443 | 1,280 | -1,163 | [PMID 29138588](../SOURCES.md#pmid-29138588), [PMID 15788730](../SOURCES.md#pmid-15788730), [PMID 20301487](../SOURCES.md#pmid-20301487), `web:analyst-scenarios-2026-10-05`, [PMID 42153368](../SOURCES.md#pmid-42153368), [PMID 40684348](../SOURCES.md#pmid-40684348), `web:fed-g5a-2026`, `web:cms-clfs-2026`, `web:cms-pfs-2026-rvu`, `web:gnomad-v4` |
| `ped061` | Biotinidase deficiency | `modeled` | priced | 0.567 | 0.02 (a) | 0.1 (a) | 3 (a) | 70,000 (a) | 564.63 (s) | 3,000 (a) | 0 (s) | 0.006 | 484.63 | 600 | 115.37 | [PMID 32915168](../SOURCES.md#pmid-32915168), [PMID 25144890](../SOURCES.md#pmid-25144890), [PMID 1779651](../SOURCES.md#pmid-1779651), `web:analyst-scenarios-2026-10-05`, [PMID 42153368](../SOURCES.md#pmid-42153368), [PMID 40684348](../SOURCES.md#pmid-40684348), `web:fed-g5a-2026`, [PMID 20301497](../SOURCES.md#pmid-20301497), `web:cms-clfs-2026`, `web:cms-pfs-2026-rvu`, `web:gnomad-v4` |
| `ped062` | Pompe disease | `modeled` | priced | 0.7408 | 0.005221 (s) | 0.45 (s) | 11.8 (s) | 1,156,441 (s) | 973.73 (s) | 1,398,430 (s) | 0 (s) | 0.0277 | 5,558 | 2,772 | -2,786 | [PMID 33073003](../SOURCES.md#pmid-33073003), [PMID 33202836](../SOURCES.md#pmid-33202836), [PMID 42691781](../SOURCES.md#pmid-42691781), [PMID 33281187](../SOURCES.md#pmid-33281187), `web:gnomad-v4`, `web:analyst-scenarios-2026-10-05`, [PMID 42153368](../SOURCES.md#pmid-42153368), [PMID 40684348](../SOURCES.md#pmid-40684348), `web:fed-g5a-2026`, `web:cms-clfs-2026`, `web:cms-pfs-2026-rvu` |
| `ped063` | Classic galactosemia | `modeled` | priced | 1.8 | 0.025 (a) | 0.12 (a) | 5 (a) | 180,000 (a) | 580.03 (s) | 15,000 (a) | 0 (s) | 0.015 | 415.03 | 1,500 | 1,085 | [PMID 32915168](../SOURCES.md#pmid-32915168), `web:analyst-scenarios-2026-10-05`, [PMID 42153368](../SOURCES.md#pmid-42153368), [PMID 40684348](../SOURCES.md#pmid-40684348), `web:fed-g5a-2026`, [PMID 20301691](../SOURCES.md#pmid-20301691), `web:cms-clfs-2026`, `web:cms-pfs-2026-rvu`, `web:gnomad-v4` |
| `ped065` | Achromatopsia | `modeled` | priced | 2.66 | 0.4 (a) | 0.06 (a) | 0.3 (a) | 7,000 (a) | 676.02 (s) | 2,000 (a) | 0 (s) | 0.0072 | 1,308 | 720 | -588.02 | [PMID 26304472](../SOURCES.md#pmid-26304472), [PMID 30578497](../SOURCES.md#pmid-30578497), `web:gnomad-v4`, [PMID 28795510](../SOURCES.md#pmid-28795510), [PMID 35332618](../SOURCES.md#pmid-35332618), `web:analyst-scenarios-2026-10-05`, [PMID 42153368](../SOURCES.md#pmid-42153368), [PMID 40684348](../SOURCES.md#pmid-40684348), `web:fed-g5a-2026`, [PMID 20301591](../SOURCES.md#pmid-20301591), `web:cms-clfs-2026`, `web:cms-pfs-2026-rvu` |
| `ped067` | Kabuki syndrome | `modeled` | priced | 9.63 | 0.08307 (x) | 0.08 (a) | 1 (a) | 25,000 (a) | 377.92 (s) | 8,000 (a) | 0 (s) | 0.0066 | 876.33 | 664.54 | -211.78 | [PMID 22437206](../SOURCES.md#pmid-22437206), `web:gnomad-v4`, [PMID 22126750](../SOURCES.md#pmid-22126750), [PMID 32533869](../SOURCES.md#pmid-32533869), [PMID 22840376](../SOURCES.md#pmid-22840376), `web:analyst-scenarios-2026-10-05`, [PMID 42153368](../SOURCES.md#pmid-42153368), [PMID 40684348](../SOURCES.md#pmid-40684348), `web:fed-g5a-2026`, [PMID 21882399](../SOURCES.md#pmid-21882399), [PMID 39936499](../SOURCES.md#pmid-39936499), `web:cms-clfs-2026`, `web:cms-pfs-2026-rvu` |
| `ped071` | VLCAD deficiency | `modeled` | priced | 1.03 | 0.01 (s) | 0.12 (a) | 4 (a) | 150,000 (a) | 564.63 (s) | 20,000 (a) | 0 (s) | 0.0048 | 584.63 | 480 | -104.63 | [PMID 24503138](../SOURCES.md#pmid-24503138), [PMID 32915168](../SOURCES.md#pmid-32915168), `web:analyst-scenarios-2026-10-05`, [PMID 32778825](../SOURCES.md#pmid-32778825), [PMID 16860141](../SOURCES.md#pmid-16860141), [PMID 42153368](../SOURCES.md#pmid-42153368), [PMID 40684348](../SOURCES.md#pmid-40684348), `web:fed-g5a-2026`, [PMID 20301763](../SOURCES.md#pmid-20301763), [PMID 30194637](../SOURCES.md#pmid-30194637), `web:cms-clfs-2026`, `web:cms-pfs-2026-rvu`, `web:gnomad-v4` |
| `ped074` | Metachromatic leukodystrophy | `modeled` | priced | 0.086 | 0.64 (s) | 0.83 (s) | 13.4 (s) | 587,373 (s) | 895.37 (s) | 4,250,000 (s) | 15.07 (s) | 7.1181 | 2,409,058 | 711,808 | -1,697,250 | [PMID 42834411](../SOURCES.md#pmid-42834411), `web:gnomad-v4`, [PMID 30057904](../SOURCES.md#pmid-30057904), `web:fedreg-2025-23574`, `web:nysdoh-mld-2025`, `web:cdc-nchs-births-2024`, `web:icer-mld-2023`, [PMID 35065785](../SOURCES.md#pmid-35065785), [PMID 42153368](../SOURCES.md#pmid-42153368), [PMID 40684348](../SOURCES.md#pmid-40684348), `web:fed-g5a-2026`, `web:cms-clfs-2026`, `web:cms-pfs-2026-rvu`, `web:biospace-lenmeldy-2024` |
| `ped075` | Friedreich ataxia | `modelled_not_wired` | none | 0.9 | 0.4 (a) | 0.1 (a) | 1.5 (a) | 35,000 (a) | 1,500 (a) | 150,000 (a) | 4,000 (a) | 0.06 | 64,544 | 6,000 | -58,544 | `web:analyst-scenarios-2026-10-05`, [PMID 42153368](../SOURCES.md#pmid-42153368), [PMID 40684348](../SOURCES.md#pmid-40684348), `web:fed-g5a-2026` |
| `ped076` | Ataxia-telangiectasia | `modeled` | priced | 0.3854 | 0.5 (s) | 0.04 (a) | 3 (a) | 120,000 (a) | 900.07 (s) | 12,000 (a) | 25.58 (s) | 0.06 | 4,566 | 6,000 | 1,434 | [PMID 3788973](../SOURCES.md#pmid-3788973), `web:gnomad-v4`, [PMID 30772474](../SOURCES.md#pmid-30772474), [PMID 17910737](../SOURCES.md#pmid-17910737), [PMID 20301790](../SOURCES.md#pmid-20301790), [PMID 42170582](../SOURCES.md#pmid-42170582), [PMID 23264026](../SOURCES.md#pmid-23264026), `web:analyst-scenarios-2026-10-05`, [PMID 42153368](../SOURCES.md#pmid-42153368), [PMID 40684348](../SOURCES.md#pmid-40684348), `web:fed-g5a-2026`, `web:cms-clfs-2026`, `web:cms-pfs-2026-rvu` |
| `ped078` | Waardenburg syndrome | `modeled` | priced | 6.04 | 0.0211 (x) | 0.1 (a) | 0.8 (a) | 18,000 (a) | 470.44 (s) | 8,000 (a) | 0 (s) | 0.0017 | 601.25 | 168.79 | -432.46 | `web:gnomad-v4`, `web:analyst-scenarios-2026-10-05`, [PMID 42153368](../SOURCES.md#pmid-42153368), [PMID 40684348](../SOURCES.md#pmid-40684348), `web:fed-g5a-2026`, [PMID 20301703](../SOURCES.md#pmid-20301703), `web:cms-clfs-2026`, `web:cms-pfs-2026-rvu` |
| `ped079` | Leigh syndrome (mtDNA and nuclear) | `modelled_not_wired` | none | 0.7 | 0.3 (a) | 0.12 (a) | 4 (a) | 180,000 (a) | 2,500 (a) | 15,000 (a) | 5,000 (a) | 0.144 | 7,663 | 14,400 | 6,737 | `web:analyst-scenarios-2026-10-05`, [PMID 42153368](../SOURCES.md#pmid-42153368), [PMID 40684348](../SOURCES.md#pmid-40684348), `web:fed-g5a-2026` |
| `ped080` | CDKL5 deficiency disorder | `modelled_not_wired` | none | 0.9 | 0.3 (a) | 0.12 (a) | 0.6 (a) | 40,000 (a) | 1,200 (a) | 60,000 (a) | 3,000 (a) | 0.0216 | 21,093 | 2,160 | -18,933 | `web:analyst-scenarios-2026-10-05`, [PMID 42153368](../SOURCES.md#pmid-42153368), [PMID 40684348](../SOURCES.md#pmid-40684348), `web:fed-g5a-2026` |
| `ped082` | Severe combined immunodeficiency (SCID) | `modeled` | priced | 1.3 | 0.038 (s) | 1 (s) | 1.61 (s) | 403,506 (s) | 524 (s) | 0 (s) | 0 (s) | 0.0612 | -14,809 | 6,118 | 20,927 | [PMID 30683812](../SOURCES.md#pmid-30683812), [PMID 25138334](../SOURCES.md#pmid-25138334), [PMID 37352885](../SOURCES.md#pmid-37352885), `web:icer-sma-2019`, [PMID 21810544](../SOURCES.md#pmid-21810544), [PMID 25439359](../SOURCES.md#pmid-25439359), [PMID 42153368](../SOURCES.md#pmid-42153368), [PMID 40684348](../SOURCES.md#pmid-40684348), `web:fed-g5a-2026`, `web:cms-clfs-2026`, `web:cms-pfs-2026-rvu`, `web:gnomad-v4` |
| `ped087` | Hereditary multiple osteochondromas | `modeled` | priced | 34.33 | 0.01599 (x) | 0.08 (a) | 0.5 (a) | 30,000 (a) | 362.56 (s) | 6,000 (a) | 0 (s) | 0.0006 | 420.14 | 63.98 | -356.16 | [PMID 8027127](../SOURCES.md#pmid-8027127), [PMID 18271966](../SOURCES.md#pmid-18271966), `web:gnomad-v4`, [PMID 18165274](../SOURCES.md#pmid-18165274), [PMID 15586175](../SOURCES.md#pmid-15586175), `web:analyst-scenarios-2026-10-05`, [PMID 42153368](../SOURCES.md#pmid-42153368), [PMID 40684348](../SOURCES.md#pmid-40684348), `web:fed-g5a-2026`, [PMID 20301413](../SOURCES.md#pmid-20301413), `web:cms-clfs-2026`, `web:cms-pfs-2026-rvu` |
| `ped088` | Nephronophthisis | `modeled` | priced | 0.1597 | 0.65 (s) | 0.27 (x) | 0.405 (x) | 175,407 (s) | 1,251 (s) | 1,981 (x) | 0 (s) | 0.0711 | -28,245 | 7,108 | 35,353 | [PMID 4470904](../SOURCES.md#pmid-4470904), [PMID 10196704](../SOURCES.md#pmid-10196704), [PMID 29146700](../SOURCES.md#pmid-29146700), `web:gnomad-v4`, `web:analyst-scenarios-2026-10-05`, [PMID 33323469](../SOURCES.md#pmid-33323469), [PMID 26912550](../SOURCES.md#pmid-26912550), [PMID 42153368](../SOURCES.md#pmid-42153368), [PMID 40684348](../SOURCES.md#pmid-40684348), `web:fed-g5a-2026`, `web:cms-clfs-2026`, `web:cms-pfs-2026-rvu` |
| `ped090` | Beta-thalassemia | `modeled` | priced | 0.85 | 0.07 (a) | 0.12 (a) | 2 (a) | 45,000 (a) | 1,400 (a) | 30,000 (a) | 4,000 (a) | 0.0168 | 7,828 | 1,680 | -6,148 | `web:analyst-scenarios-2026-10-05`, [PMID 42153368](../SOURCES.md#pmid-42153368), [PMID 40684348](../SOURCES.md#pmid-40684348), `web:fed-g5a-2026` |
| `ped096` | Joubert syndrome | `modeled` | priced | 1.43 | 0.09968 (x) | 0.06 (a) | 1.5 (a) | 70,000 (a) | 1,034 (s) | 12,000 (a) | 0 (s) | 0.009 | 1,811 | 897.08 | -914.14 | [PMID 31969461](../SOURCES.md#pmid-31969461), [PMID 20615230](../SOURCES.md#pmid-20615230), `web:gnomad-v4`, `web:analyst-scenarios-2026-10-05`, [PMID 42153368](../SOURCES.md#pmid-42153368), [PMID 40684348](../SOURCES.md#pmid-40684348), `web:fed-g5a-2026`, [PMID 31710777](../SOURCES.md#pmid-31710777), `web:cms-clfs-2026`, `web:cms-pfs-2026-rvu` |
| `ped100` | Epidermolysis bullosa (inherited; all types) | `modeled` | priced | 0.625 | 0.09564 (x) | 0.1 (a) | 0.3 (a) | 20,000 (a) | 547.76 (s) | 45,000 (a) | 0 (s) | 0.0029 | 4,660 | 286.93 | -4,373 | [PMID 31920360](../SOURCES.md#pmid-31920360), [PMID 27463098](../SOURCES.md#pmid-27463098), `web:gnomad-v4`, [PMID 27899325](../SOURCES.md#pmid-27899325), `web:analyst-scenarios-2026-10-05`, [PMID 42153368](../SOURCES.md#pmid-42153368), [PMID 40684348](../SOURCES.md#pmid-40684348), `web:fed-g5a-2026`, [PMID 20301481](../SOURCES.md#pmid-20301481), `web:cms-clfs-2026`, `web:cms-pfs-2026-rvu` |
| `ped101` | Familial hypercholesterolemia | `modeled` | priced | 301.5 | 0.93 (s) | 0.033 (s) | 0.53 (s) | 7,021 (s) | 375.95 (s) | 1,960 (s) | 12,672 (s) | 0.0163 | 2,025 | 1,627 | -398.74 | [PMID 37409534](../SOURCES.md#pmid-37409534), [PMID 28008010](../SOURCES.md#pmid-28008010), `web:gnomad-v4`, [PMID 28874442](../SOURCES.md#pmid-28874442), [PMID 22244043](../SOURCES.md#pmid-22244043), [PMID 29204335](../SOURCES.md#pmid-29204335), [PMID 41206967](../SOURCES.md#pmid-41206967), [PMID 31618540](../SOURCES.md#pmid-31618540), `web:icer-sma-2019`, [PMID 26769473](../SOURCES.md#pmid-26769473), `web:cms-inpatient-by-drg-2024`, `web:cms-physician-by-service-2024`, [PMID 42153368](../SOURCES.md#pmid-42153368), [PMID 40684348](../SOURCES.md#pmid-40684348), `web:fed-g5a-2026`, `web:cms-clfs-2026`, `web:cms-pfs-2026-rvu`, `web:medicaid-nadac-2026` |
| `ped102` | Multiple endocrine neoplasia type 2 | `modeled` | priced | 2.72 | 0.28 (s) | 0.191 (s) | 3.45 (s) | 250,000 (a) | 692.24 (s) | 13,500 (s) | 0.29 (s) | 0.1845 | -8,898 | 18,451 | 27,348 | [PMID 23211574](../SOURCES.md#pmid-23211574), `web:gnomad-v4`, [PMID 31510104](../SOURCES.md#pmid-31510104), [PMID 25946031](../SOURCES.md#pmid-25946031), [PMID 29077903](../SOURCES.md#pmid-29077903), [PMID 30660595](../SOURCES.md#pmid-30660595), [PMID 31145454](../SOURCES.md#pmid-31145454), [PMID 39285761](../SOURCES.md#pmid-39285761), [PMID 20301434](../SOURCES.md#pmid-20301434), [PMID 14508694](../SOURCES.md#pmid-14508694), [PMID 9578814](../SOURCES.md#pmid-9578814), `web:analyst-scenarios-2026-10-05`, [PMID 42153368](../SOURCES.md#pmid-42153368), [PMID 40684348](../SOURCES.md#pmid-40684348), `web:fed-g5a-2026`, `web:cms-clfs-2026`, `web:cms-pfs-2026-rvu`, [PMID 36274324](../SOURCES.md#pmid-36274324) |
| `ped103` | Nonsyndromic hypertrophic cardiomyopathy | `modeled` | priced | 236.61 | 0.963 (s) | 0.002 (s) | 6.75 (s) | 595 (x) | 574.65 (s) | 3,657 (x) | 1,492 (s) | 0.013 | 4,102 | 1,300 | -2,801 | [PMID 34503678](../SOURCES.md#pmid-34503678), `web:gnomad-v4`, [PMID 33673806](../SOURCES.md#pmid-33673806), [PMID 28771489](../SOURCES.md#pmid-28771489), [PMID 42741831](../SOURCES.md#pmid-42741831), [PMID 39387793](../SOURCES.md#pmid-39387793), [PMID 36103477](../SOURCES.md#pmid-36103477), [PMID 28873959](../SOURCES.md#pmid-28873959), [PMID 40249767](../SOURCES.md#pmid-40249767), [PMID 26518766](../SOURCES.md#pmid-26518766), [PMID 31411652](../SOURCES.md#pmid-31411652), `web:analyst-scenarios-2026-10-05`, [PMID 42153368](../SOURCES.md#pmid-42153368), [PMID 40684348](../SOURCES.md#pmid-40684348), `web:fed-g5a-2026`, `web:cms-clfs-2026`, `web:cms-pfs-2026-rvu` |
| `ped104` | Infantile Krabbe disease | `modeled` | priced | 0.2077 | 0.28 (s) | 0.56 (s) | 15.8 (s) | 300,000 (a) | 779.22 (s) | 591,403 (s) | 0 (s) | 2.4774 | 119,332 | 247,744 | 128,412 | [PMID 40074005](../SOURCES.md#pmid-40074005), [PMID 26795590](../SOURCES.md#pmid-26795590), [PMID 35042231](../SOURCES.md#pmid-35042231), `web:krabbeconnect-nbs`, `web:huntershope-nbs`, `web:kff-births-2024`, [PMID 28855403](../SOURCES.md#pmid-28855403), [PMID 29933067](../SOURCES.md#pmid-29933067), [PMID 31240167](../SOURCES.md#pmid-31240167), `web:icer-mld-2023`, `web:analyst-scenarios-2026-10-05`, [PMID 42153368](../SOURCES.md#pmid-42153368), [PMID 40684348](../SOURCES.md#pmid-40684348), `web:fed-g5a-2026`, `web:cms-clfs-2026`, `web:cms-pfs-2026-rvu`, [PMID 29263771](../SOURCES.md#pmid-29263771), `web:gnomad-v4` |
| `ped105` | Mucopolysaccharidosis type II | `modelled_not_wired` | none | 0.8 | 0.06 (a) | 0.12 (a) | 4 (a) | 160,000 (a) | 1,700 (a) | 200,000 (a) | 5,000 (a) | 0.0288 | 18,798 | 2,880 | -15,918 | `web:analyst-scenarios-2026-10-05`, [PMID 42153368](../SOURCES.md#pmid-42153368), [PMID 40684348](../SOURCES.md#pmid-40684348), `web:fed-g5a-2026` |
| `ped106` | Guanidinoacetate methyltransferase deficiency | `modeled` | priced | 0.2125 | 0.352 (s) | 1 (s) | 8.28 (s) | 265,201 (s) | 285 (s) | 5,391 (s) | 0 (s) | 2.9146 | -91,168 | 291,456 | 382,624 | [PMID 34389248](../SOURCES.md#pmid-34389248), [PMID 37465909](../SOURCES.md#pmid-37465909), `web:gnomad-v4`, `web:analyst-scenarios-2026-10-05`, [PMID 24268530](../SOURCES.md#pmid-24268530), `web:ne-dhhs-nbs-2025-07`, [PMID 40469081](../SOURCES.md#pmid-40469081), [PMID 29506905](../SOURCES.md#pmid-29506905), [PMID 33233828](../SOURCES.md#pmid-33233828), `web:wa-sboh-gamt-2023`, [PMID 14749614](../SOURCES.md#pmid-14749614), [PMID 42153368](../SOURCES.md#pmid-42153368), [PMID 40684348](../SOURCES.md#pmid-40684348), `web:fed-g5a-2026`, `web:cms-clfs-2026`, `web:cms-pfs-2026-rvu` |
| `ped107` | Maple syrup urine disease | `modeled` | priced | 0.306 | 0 (s) | 0.15 (a) | 5 (a) | 180,000 (a) | 0 (s) | 25,000 (a) | 0 (s) | 0.0 | 0 | 0 | 0 | [PMID 32915168](../SOURCES.md#pmid-32915168), [PMID 38957900](../SOURCES.md#pmid-38957900), `web:analyst-scenarios-2026-10-05`, [PMID 20301495](../SOURCES.md#pmid-20301495), [PMID 42153368](../SOURCES.md#pmid-42153368), [PMID 40684348](../SOURCES.md#pmid-40684348), `web:fed-g5a-2026`, `web:cms-clfs-2026`, `web:cms-pfs-2026-rvu`, `web:gnomad-v4` |
| `ped108` | Homocystinuria due to CBS deficiency | `modeled` | priced | 0.3386 | 0.58 (s) | 0.36 (s) | 0.39 (s) | 5,226 (s) | 582.55 (s) | 18,151 (s) | 0 (s) | 0.0814 | 10,019 | 8,143 | -1,876 | [PMID 32915168](../SOURCES.md#pmid-32915168), [PMID 25762406](../SOURCES.md#pmid-25762406), [PMID 3872065](../SOURCES.md#pmid-3872065), [PMID 27778219](../SOURCES.md#pmid-27778219), [PMID 33295057](../SOURCES.md#pmid-33295057), [PMID 11742888](../SOURCES.md#pmid-11742888), [PMID 14976332](../SOURCES.md#pmid-14976332), [PMID 26138130](../SOURCES.md#pmid-26138130), `web:cms-inpatient-by-drg-2024`, [PMID 42153368](../SOURCES.md#pmid-42153368), [PMID 40684348](../SOURCES.md#pmid-40684348), `web:fed-g5a-2026`, [PMID 20301697](../SOURCES.md#pmid-20301697), `web:cms-clfs-2026`, `web:cms-pfs-2026-rvu`, `web:gnomad-v4` |
| `ped109` | Tyrosinemia type I | `modeled` | priced | 0.1615 | 0.04 (a) | 0.126 (s) | 2.05 (s) | -8,445,929 (s) | 617.1 (s) | 93,103 (s) | 0 (s) | 0.0103 | 46,909 | 1,033 | -45,876 | [PMID 32915168](../SOURCES.md#pmid-32915168), [PMID 25066104](../SOURCES.md#pmid-25066104), `web:analyst-scenarios-2026-10-05`, [PMID 25081276](../SOURCES.md#pmid-25081276), [PMID 22885033](../SOURCES.md#pmid-22885033), [PMID 38431359](../SOURCES.md#pmid-38431359), [PMID 23836431](../SOURCES.md#pmid-23836431), `web:cms-inpatient-by-drg-2024`, `web:medicaid-sdud-2024`, `web:medicaid-nadac-2026`, `web:cms-physician-by-service-2024`, [PMID 42153368](../SOURCES.md#pmid-42153368), [PMID 40684348](../SOURCES.md#pmid-40684348), `web:fed-g5a-2026`, [PMID 20301688](../SOURCES.md#pmid-20301688), [PMID 28755196](../SOURCES.md#pmid-28755196), `web:cms-clfs-2026`, `web:cms-pfs-2026-rvu`, `web:gnomad-v4` |
| `ped110` | Propionic acidemia | `modeled` | priced | 0.236 | 0.01351 (x) | 0.12 (a) | 5 (a) | 180,000 (a) | 597.95 (s) | 25,000 (a) | 0 (s) | 0.0081 | 643.87 | 810.3 | 166.43 | [PMID 32915168](../SOURCES.md#pmid-32915168), [PMID 23305374](../SOURCES.md#pmid-23305374), `web:gnomad-v4`, `web:analyst-scenarios-2026-10-05`, [PMID 42153368](../SOURCES.md#pmid-42153368), [PMID 40684348](../SOURCES.md#pmid-40684348), `web:fed-g5a-2026`, [PMID 22593918](../SOURCES.md#pmid-22593918), `web:cms-clfs-2026`, `web:cms-pfs-2026-rvu` |

Rows to note:

- **MSUD (`ped107`) is a priced zero.** $p_c = 0$ (sourced: newborn screening missed none of 22 classic MSUD and onset precedes the genome report) and the confirmation and harms costs are 0, so $\Delta Q = 0$ and $C_{payer} = 0$ (decision D-015).
- **Usher (`ped057`) is zero for the person and not for the insurer.** $p_a = 0$ (sourced: implants come before any Usher diagnosis), so $\Delta Q = 0$, while confirmation, the re-anchored eye surveillance (1,246.88) and false-positive work-ups make $C_{payer} = 2{,}078.72$ (decision D-028).
- **MLD (`ped074`) is never headlined**: the largest person value in the registry ($711{,}808$) beside a full-cost NMB of about $-1.7$ million.
- **SMA (`ped028`)** is in the conditional ledger (copy-number gate), so its $426{,}600$ person value is in no total.
- Eleven `modelled_not_wired` rows (fragile X, Duchenne, Prader-Willi, myotonic dystrophy, alpha-thalassemia, Beckwith-Wiedemann, X-ALD, Friedreich ataxia, Leigh, CDKL5, MPS II) are not built by the engine: the short-variant screen cannot see their causal change, or the gene is X-linked.


<a id="b041"></a>
## B.3 Kidney: X-linked Alport syndrome (COL4A5, hemizygous male)

<a id="b042"></a>
### Alport early RAAS blockade, the production pathway

**Decision:** start ramipril at identification (hematuria or microalbuminuria stage) in a boy with a COL4A5 pathogenic variant who is not yet diagnosed or treated, against usual care, which starts blockade at the proteinuria stage (Gross 2012: dialysis at a median age of 40 in that group). Not against "never treated", and not the sibling comparison.

**Where:** `econ/pathways/kidney/alport_pathway.py` (`PARAMS`, `progression_delay`, `_cohort`, `value_per_identified`, `carrier_rows`, `scenario_rows`, `sensitivity`, `expected_nmb`, `prob_benefit`, `threshold_hr`, `threshold_delay`, `cumulative_cost_difference`); engine row `econ/totals/modeled_total.py` (`carrier_xl_alport_early_raas`). Reachability: `econ.pathways.kidney.alport_pathway` PROD_IMPORTED (production, imported, not individually traced); the alias `econ.alport_pathway` TEST_ONLY.

**Equations.** Kidney failure under usual care is Weibull with median $m$ and shape $k$: scale $\theta = m/(\ln 2)^{1/k}$, cumulative hazard $H(x) = (x/\theta)^k$. The base ("progression") reading turns the trial's hazard ratio for albuminuria-stage progression into a delay of reaching proteinuria, carried to kidney failure because both arms are treated from the usual-care start $T$:

$$
\delta(a) = (T - a)\,\big(HR^{-1/k_p} - 1\big) \quad (a < T), \qquad H_{early}(x) = H(x - \delta)
$$

The lower-bound ("window") reading multiplies the hazard by $HR$ only from identification to $T$: $H_{early}(x) = HR\,H(x)$ for $x \le T$, $HR\,H(T) + H(x) - H(T)$ after. Annual cycles from the identification age $a_0$ to 100, transitions at mid-cycle, discounting $d_t = (1+r)^{-(t - a_0 + 0.5)}$ to the age at identification:

$$
p_F(t) = 1 - e^{-[H_c(t+1) - H_c(t)]}, \quad m_{pre}(t) = 1 - e^{-\mu_t}, \quad m_{post}(t) = 1 - e^{-\max(m_f, \mu_t)}
$$

$$
\text{pre}_{t+1} = \text{pre}_t\,(1 - m_{pre})(1 - p_F), \qquad \text{fail}_{t+1} = \text{fail}_t\,(1 - m_{post}) + \text{pre}_t\,(1 - m_{pre})\,p_F
$$

$$
Q = \sum_t d_t\big[\bar o^{pre}_t\,u_{pre} + \bar o^{F}_t\,u_F\big], \qquad C = \sum_t d_t\big[\bar o^{pre}_t\,(c_{pre} + c_{rx}\,\mathbb 1_{drug} + c_{mon}\,\mathbb 1[\text{early arm},\ t < T]) + \bar o^{F}_t\,c_F\big]
$$

($c_{mon}$ = `cost_monitoring_year`, 0 at base.)

with $\bar o$ the half-cycle average occupancy, $\mu_t$ the US male mortality hazard at age $t$ (2015 table, read from a data file inside `mx_male`), $u_F$, $c_F$, $m_f$ the transplant/dialysis mixes weighted by `share_transplanted`, and the drug charged in the early arm from identification and in usual care from $T$. Then $\Delta Q = Q_{early} - Q_{usual}$, $\Delta C = C_{early} - C_{usual}$ and $NMB = \lambda\,\Delta Q - \Delta C$ (`nmb`). The engine row values it per identified boy as $\lambda\,\Delta Q - \Delta C\,f_p(2022) - 345\,f_p(2013)$, the last term the post-test counseling charge (`charges_disclosure`). A fractional age interpolates between the whole-year cohorts.

**Parameters** (`PARAMS`; evidence levels A to E as the module defines them):

| Symbol (code key) | Value | Level | Source as the code cites it |
|---|---|---|---|
| $m$ `median_age_kidney_failure_usual_care` | 40.0 (33-47) | B | Gross 2012, [PMID 22166847](../SOURCES.md#pmid-22166847) |
| $k$ `weibull_shape` | 3.0 (2-5) | D | assumed |
| $k_p$ `weibull_shape_progression` | 3.0 (1-5) | D | assumed |
| $T$ `age_usual_care_start` | 15.0 (10-25) | D | assumed |
| `time_shift_years` (documentation only) | 13.0 | E | Gross 2012, [PMID 22166847](../SOURCES.md#pmid-22166847) |
| $HR$ `hazard_ratio_base` | 0.51 (0.12-2.20) | D | Gross 2020, [PMID 32299679](../SOURCES.md#pmid-32299679) |
| `hazard_ratio_high_benefit` (scenario) | 0.32 (0.22-0.48) | B | Zeng 2023, [PMID 37218713](../SOURCES.md#pmid-37218713) |
| `share_transplanted` | 0.5 (0-1) | D | assumed |
| `cost_dialysis_year` | 99,369 (2022 USD) | B | USRDS 2024 |
| `cost_transplant_year` | 45,128 (2022 USD) | B | USRDS 2024 |
| $c_{pre}$ `cost_pre_failure_year` | 31,176 (2023 USD, × 546.554/549.084) | C | USRDS 2025 CKD |
| $c_{rx}$ `cost_ramipril_year` | 18.77 (2026 USD) | B | CMS NADAC |
| `cost_monitoring_year` | 0 (omitted; 0-1,000 illustrative) | E | omitted |
| $u_{pre}$ `utility_pre_failure` | 0.79 | B | Wyld 2012, [PMID 22984353](../SOURCES.md#pmid-22984353) |
| `utility_dialysis`, `utility_transplant` | 0.70, 0.82 | B | Wyld 2012, [PMID 22984353](../SOURCES.md#pmid-22984353) |
| `mortality_dialysis_year`, `mortality_transplant_year` | 0.0737, 0.0497 | B | USRDS 2025 |
| $r$ `discount_rate` | 0.03 | C | engine default |

**Worked example (identified at 0).** $\theta = 40/(\ln 2)^{1/3} = 45.198$. The delay is closed form: $\delta(0) = 15 \times (0.51^{-1/3} - 1) = 3.7745$ years (by hand and in code; 2.5163 at 5, 1.2582 at 10, 0.2516 at 14). The cohort sums use the life table, which I did not open, so they are not hand-reproduced: the code gives $\Delta Q = 0.56800$ and $\Delta C = 4{,}540.28$, $NMB = 52{,}259$ (window reading 10,600; meta-analysis $HR$ 0.32: 91,354). The engine row's arithmetic on those two numbers reproduces: $56{,}799.65 - 4{,}540.28 \times 0.91192 - 345 \times 1.17237 = 52{,}254.82$. Code: 52,254.82. Partially reproduced (closed-form delay and the engine step; the cohort integral taken from the code). Over the trial's own uncertainty (log-normal $HR$), `expected_nmb(0)` = 54,909 and $P(HR < 1) = 0.818$.

**Outputs.** Engine row `carrier_xl_alport_early_raas`: ages 0 to 15 (`AGES`), `max_age` 14.999, decision key `alport_early_raas`, research tier, `claims_pending`, refused when a RAAS drug is current; the HR 0.32 run is its scenario row (scenario envelope only). When it fires it is a priced research-tier row (no conditional context). The 13-year sibling delay is documentation only and never a scenario.

<a id="b043"></a>
### Alport life-course model (research, tools only)

**Decision:** the same choice valued over a historical-care baseline: World A treats from identification plus a referral lag; World B from the usual-care diagnosis age $T$, a distribution conditional on $T > a$.

**Where:** `econ/research/alport_lifecourse.py` (`Inputs`, `cohort`, `world_a`, `world_b`, `incremental_value`, `to_stream`, `speed_from_progression_hr`, `speed_from_registry_medians`), using `econ/lifecourse/diagnosis_timing.py` and `econ/lifecourse/streams.py`. Reachability: TOOL_ONLY (alias `econ.alport_lifecourse` TEST_ONLY).

**Equations.** Historical-care age at kidney failure is Weibull (median $m$, shape $k$), optionally with a hazard delay $d_0$ or a truncation $t_0$: $H_0(x) = \max\big(((x - d_0)/\theta)^k - H(t_0),\ 0\big)$, $\theta = (m - d_0)/(\ln 2)^{1/k}$. Treatment from age $s$ changes progression after $s$, for $D$ years (`effect_years`, default lifelong):

$$
\text{AFT:}\quad H_c(t) = H_0(\tau(t)), \quad \tau(t) = s + f\,\min(t - s, D) + \max(t - s - D, 0) \quad (t > s)
$$

$$
\text{PH:}\quad H_c(t) = H_0(s) + HR\,\big[H_0(\min(t, s + D)) - H_0(s)\big] + \big[H_0(t) - H_0(\min(t, s+D))\big] \quad (t > s)
$$

with $f$ = `speed_when_treated` ($f = HR_{prog}^{1/k_p}$ when a progression hazard ratio is carried over, `speed_from_progression_hr`). States: alive before kidney failure (early, or late CKD within `late_ckd_years` of failure, probability $p_L(t)$), after failure, dead. Per cycle, utility $u_e(1 - p_L) + u_l\,p_L$ and cost $c_{mon}\mathbb 1_{known} + c_{drug}\mathbb 1_{treated} + c_{late}\,p_L + c_{bg}(1 - p_L)$ before failure; $u_F$, $c_F$ after; mid-cycle discounting $(1+r)^{-(i + 0.5)}$. World B averages the cohort over the conditional diagnosis-age distribution (and a never-diagnosed mass). $\Delta Q = Q_A - Q_B$, $\Delta C = C_A - C_B$, $NMB = \lambda\,\Delta Q - \Delta C$.

**Parameters:** none in the module. Every input is supplied by the caller (`Inputs`), and its callers are in `tools/`, which I did not open.

**Worked example:** not reproduced. The module defines no base case.

**Outputs:** `incremental_value` returns `dqaly`, `dcost`, `nmb` and both worlds' `CohortResult`; nothing in the production closure reads it.

<a id="b044"></a>
## B.4 Iron: HFE C282Y homozygotes

<a id="b045"></a>
### de Graaff 2017 replication (adult row and the pediatric HFE row)

**Decision:** identify a male C282Y homozygote (at the source's age 30, or later), then iron studies and venesection, against today's care (an Australian pathway that diagnoses 4.2% of homozygous men at 30).

**Where:** `econ/pathways/iron/hfe_degraaff2017.py` (`run`, `_step`, `_accrue`, `mortality`, `adherence`, `p_status_quo`, `distribution_at`, `per_identified_qaly`, `state_years_identified`, `lifetime_share_category2`, `validation`); adult engine row `econ/totals/modeled_total.py` (`carrier_hh_male`); pediatric row B.1 ("Hereditary hemochromatosis"). Reachability: `econ.pathways.iron.hfe_degraaff2017` PROD_IMPORTED; alias `econ.hfe_degraaff2017` TEST_ONLY.

**Equations.** Four categories $j = 1..4$ (1 normal iron, 2 elevated iron studies, 3 symptoms, 4 organ disease). Each annual cycle applies death first, $q_t$ (log-linear interpolation of the source's Table 3 mortality, Category 4 multiplied by 2.45), then moves the survivors with the treated matrix in a share $A(y)$ (the adherence in year $y$ after diagnosis) and the untreated matrix otherwise:

$$
M_{untr} = \begin{pmatrix} 1-p_{12} & p_{12} & 0 & 0 \\ 0 & 1-p_{23} & p_{23} & 0 \\ 0 & 0 & 1-p_{34} & p_{34} \\ 0&0&0&1 \end{pmatrix}, \qquad M_{tr} = \begin{pmatrix} 1&0&0&0 \\ 1&0&0&0 \\ 0& p_{32} & 1-p_{32} & 0 \\ 0&0&0&1 \end{pmatrix}
$$

$$
o_{t+1,k} = \sum_j o_{t,j}\,(1 - q_{t,j})\,\big[A\,M_{tr} + (1 - A)\,M_{untr}\big]_{jk}
$$

QALYs accrue by the half-cycle rule, discounted at rate $\rho$ from an origin `offset` years before the first cycle:

$$
Q = \sum_t \sum_j u_j\,\tfrac12\big(o_{t,j}\,(1+\rho)^{-(t + \text{off})} + o_{t+1,j}\,(1+\rho)^{-(t + 1 + \text{off})}\big)
$$

"yearly" mechanics use $A(y)$ as a fresh probability each year; "dropout" tracks an adherent and a lapsed cohort and never lets dropouts resume. The gain per identified man at the source's age is

$$
G(a) = (1 - p_{sq})\,\big[Q_{treated}(a) - Q_{untreated}(a)\big], \qquad p_{sq} = u\big[s\,\sigma_g + (1 - s)\,t_1 t_2\,\sigma_g\big]
$$

(at later ages the start mix is the untreated distribution at that age and the factor is 1). Parameters (module constants, Table 2 of [PMID 29442300](../SOURCES.md#pmid-29442300)): $p_{12}$ 0.071, $p_{23}$ 0.0625, $p_{34}$ 0.0083, $p_{32}$ 0.0083 (men); start mix (0.8, 0.2, 0, 0) at 30; utilities (0.88, 0.85, 0.59, 0.59); adherence 0.905 falling by 0.068 a year to 0.293 from year 10; discount 0.05 (the source); $u$ 0.05, $s$ 0.5, $\sigma_g$ 0.92, $t_1 t_2$ 0.938 × 0.90; prevalence 0.0068. All tier: published (the replication's inputs); the screening analysis is [PMID 28035629](../SOURCES.md#pmid-28035629).

**Worked example.** $p_{sq} = 0.042417$. `validation("male")`: untreated life expectancy 49.88 (published 49.91) and time in states 10.40 / 13.58 / 23.16 / 2.74 (published 10.42 / 13.53 / 23.19 / 2.79). $G(30)$ = 1.5721 at 5% (yearly), 0.9778 (dropout), 2.6389 at 3%. Per man screened: $0.0068 \times 0.37 \times 1.6417 = 0.00413$ against the screening analysis' $63/15{,}233 = 0.00414$. My independent re-implementation of the cohort reproduces $G$ exactly (B.1, HFE). Code: as stated. Match.

**Outputs.** Adult row `carrier_hh_male`: rows at 30, 40, 45, 50, 55, 60, 65 with $Q$ = 1.572, 1.554, 1.327, 1.079, 0.844, 0.637, 0.464 at the source's 5% and cost 0 (the saving is real but not claimed), so its person value at 30 is $157{,}200$; decision key `hfe_venesection`, shared with the pediatric row; the grade line "Reproduces de Graaff 2017's printed outputs (validation record); not externally validated against observed outcomes" (`grade_labels.RECORDED_CHECKS`). With measured iron overload (transferrin saturation over 45% and raised ferritin) the engine moves the row to the conditional ledger: the value belongs to the labs.

<a id="b046"></a>
### HFE management model and its breakeven (production, not priced)

**Decision:** genotype-directed iron surveillance and phlebotomy, against no genotype-directed surveillance.

**Where:** `econ/pathways/iron/hfe_iron_pathways.py` (`HfeIronModel`, `HFE_LADDER`, `Penetrance`, `clinical_absolute_for_sex`, `induction_course`, `surveillance_spec`, `treatment_spec`, `decomposition`) and `econ/pathways/iron/hfe_joint_decision.py` (`breakeven`, `clinical_probability`, `treatment_effect_applies`, `decision_grid`). Reachability: both PROD_IMPORTED; consumed by `econ/decisions/decision_registry.py` and `econ/audit/report_payload.py` (other sections).

**Equations.** With disease probability $p$, relative risk reduction $\rho$, complication cost $c$, QALY loss $L$, surveillance cost $S$ and a mid-horizon discount factor $df = (1+r)^{-H/2}$:

$$
NMB(p, \rho, c, L) = p\,c\,\rho\,df + \lambda\,p\,L\,\rho\,df - S
$$

`point_estimate` returns None (both penetrance rungs unsourced). `scenario_range` evaluates the low end at $p = 0.25 \times 0.25$, $\rho = 0.40$, $c = 10{,}000$, $L = 0.2$ and the high end at $p = 0.60$, $\rho = 0.90$, $c = 120{,}000$, $L = 3.0$; `observed_expression_range` the same at $p = 0.25$ and $p = 1.0$. The joint-decision module solves $NMB = 0$ for the cost of a phlebotomy course:

$$
B = p_{sex}\,(c + \lambda L)\,\rho\,df - S, \qquad b_{session} = B / n_{induction}
$$

with $p_{sex}$ = 0.284 (men) or 0.012 (women) from Allen 2008 ([PMID 18199861](../SOURCES.md#pmid-18199861)) and $n_{induction}$ from Mousavi 2015 ([PMID 26380265](../SOURCES.md#pmid-26380265)) by sex and baseline ferritin (16.0 for men under 1,000 µg/L). The other expression states are blocked, each for its own reason.

**Parameters:** $\rho$ 0.70 (0.40-0.90, Niederau 1996, [PMID 8613000](../SOURCES.md#pmid-8613000)); $c$ 40,000 (10,000-120,000, [PMID 15858186](../SOURCES.md#pmid-15858186)); $L$ 1.0 (0.2-3.0, [PMID 16855125](../SOURCES.md#pmid-16855125)); $S$ 28.84 (ferritin 13.63 + iron 6.47 + TIBC 8.74, derived from the West Virginia Medicaid rate / 0.90, a labeled lower bound); $H$ 30 years; $r$ 0.03; phlebotomy cost None (unsourced).

**Worked example.** $df = 1.03^{-15} = 0.641862$. Scenario range: low $0.0625 \times (10{,}000 + 20{,}000) \times 0.40 \times 0.641862 - 28.84 = 452.56$; high $0.60 \times (120{,}000 + 300{,}000) \times 0.90 \times 0.641862 - 28.84 = 145{,}545.45$. Breakeven, man: $0.284 \times 140{,}000 \times 0.70 \times 0.641862 - 28.84 = 17{,}835.46$, or $1{,}114.72$ a session over 16; woman: 725.99, or 59.02 over 12.3. Code: 452.56, 145,545.45, 17,835.46 / 1,114.72, 725.99 / 59.02. Match.

**Outputs:** `decomposition()` (report payload) and the decision registry; no priced row. The breakeven is what `HfeIronModel` used to publish as the pathway's value, relabeled as the most a phlebotomy course could cost.

<a id="b047"></a>
### HFE induction-course distribution (research, tools only)

**Where:** `econ/research/hfe_induction_course.py` (`STRATA`, `Stratum.lognormal_parameters`, `guideline_adjusted_units`, `conflation_factor`, `audit`). Reachability: TOOL_ONLY (alias TEST_ONLY).

**Equations.** Method-of-moments log-normal for a stratum's phlebotomy count with mean $\mu$ and SD $\sigma$ (Mousavi 2015, [PMID 26380265](../SOURCES.md#pmid-26380265)): $\sigma^2_{ln} = \ln(1 + \sigma^2/\mu^2)$, $\mu_{ln} = \ln\mu - \sigma^2_{ln}/2$, median $e^{\mu_{ln}}$. Guideline-adjusted count $\mu \times 50/75$ (the cohort's endpoint of 50 µg/L over the midpoint of the 50-100 target). Conflation factor = biochemical / clinical penetrance (0.75/0.284 men, 0.50/0.012 women).

**Worked example.** Men, ferritin over 1,000 and hemoglobin under 150: $\mu = 39.1$, $\sigma = 22.2$, so $\sigma^2_{ln} = \ln(1 + 0.32237) = 0.27943$, median $= 39.1\,e^{-0.13971} = 34.0$; guideline-adjusted $39.1 \times 2/3 = 26.1$. Conflation factors 2.6 (men) and 41.7 (women), as `audit()` rounds them. Not priced.

<a id="b048"></a>
## B.5 Cancer pathways

<a id="b049"></a>
### Lynch syndrome colonoscopy surveillance (MLH1, MSH2, MSH6, PMS2)

**Decision:** colonoscopy every $i$ years (Kastrinos 2021's optimal interval for the gene, from identification or the protocol start age, to 75) against no surveillance, per carrier identified at age $a_0$ and free of colorectal cancer. The comparator is labeled an assumption: an identified carrier would otherwise get average-risk screening, which is not built.

**Where:** `econ/pathways/cancer/lynch_surveillance.py` (`lifetime_value`, `lifetime_rows`, `lifetime_ly_rows`, `_cum_hazard`, `_alive`, `_ex`, `crc_death_risk`, `hazard_ratio`, `hazard_ratio_range`, `lynch_adherence`, `KANG_NONE`, `OPTIMAL`, `LX_US2024`, `STAGE_MIX_NONE`, `STAGE_MIX_SURVEILLED`, `OS5_LYNCH`, `KASTRINOS_NONE`, `KASTRINOS_TABLE2`); engine rows `modeled_total._lynch_cv` (`carrier_lynch_<gene>_<sex>`), `_lynch_kwargs`, `_lynch_trace`, `lynch_published_strategy_comparison`. Reachability: PROD_IMPORTED (alias `econ.lynch_surveillance` TEST_ONLY).

**Equations.** The no-surveillance cumulative hazard of a first colorectal cancer is linear in $-\ln(1 - F)$ between the printed ages (Kang 2022 Table S3), zero at 20. The surveillance hazard ratio at interval $i$ is $HR_i = HR_3 - 0.05\,(3 - i)$ (Kang's rule). For each year $[t, t+1)$ from $a_0$ to 80:

$$
h_t = H(t+1) - H(t), \quad h^{s}_t = h_t\,HR_i\,\mathbb 1[\text{under surveillance}], \quad \bar\ell_t = \tfrac12\big(\ell(a_0, t) + \ell(a_0, t+1)\big)
$$

$$
c^{0}_t = S^0_t\,(1 - e^{-h_t})\,\bar\ell_t, \qquad c^{1}_t = S^1_t\,(1 - e^{-h^s_t})\,\bar\ell_t, \qquad d_t = (1+r)^{-(t - a_0 + 0.5)}
$$

with $S$ the cancer-free survival in each arm and $\ell(a_0, t)$ survival from other causes (US 2024 $l(x)$). A cancer is valued by its risk of death times the discounted quality-adjusted life expectancy at diagnosis, $QALE(t)$ (`modeled_total.qale_at`, NCHS 2024 × EQ-5D-5L norms):

$$
\delta_0 = \text{CF}, \qquad \delta_1 = \text{CF}\cdot\frac{m(t + \tfrac12, x_t)}{m(t + \tfrac12, \text{none})}, \qquad m(\tau, x) = \max\Big(0,\ 1 - \frac{\sum_k \text{mix}^x_k\,OS5_k}{\ell(\tau, \tau+5)}\Big)
$$

where $x_t$ is "surveilled" in a year whose hazard is reduced ($h^s_t < h_t$) and "none" otherwise; both risks are evaluated at the mid-year age $t + \tfrac12$.

with CF the no-intervention case fatality (Kastrinos mortality/incidence). Then, with adherence $A$ = 0.906 × the interval's protocol adherence (Kang Table S8):

$$
\Delta Q = A\sum_t \big(c^0_t\,\delta_0 - c^1_t\,\delta_1\big)\,QALE(t + \tfrac12)\,d_t
$$

$$
\Delta C = A\sum_{s \in \text{scopes}} 1{,}203\;\ell(a_0, s)\,S^1_s\,(1+r)^{-(s - a_0)} \;-\; A\sum_t (c^0_t - c^1_t)\,d_t\;\cdot c_{case}\,f_{mc}
$$

($c_{case}$ = `coi_colorectal`, $f_{mc}$ = `marginal_cost_fraction`, engine parameters). The engine values a row as $\lambda\,\Delta Q - \Delta C\,f_p(2019) - 345\,f_p(2013)$.

**Parameters (MLH1, men):** first-CRC risk 0.07, 0.11, 0.26, 0.42, 0.48, 0.53 at 30 to 80 (Kang 2022, [PMID 35809086](../SOURCES.md#pmid-35809086)); $HR_3$ 0.587, interval 1 year, so $HR_1$ = 0.487; $A = 0.906 \times 0.703 = 0.6369$; CF $= 0.1554/0.5746 = 0.2704$ (Kastrinos 2021, [PMID 33839100](../SOURCES.md#pmid-33839100)); stage mixes (0.156, 0.369, 0.362, 0.113) without and (0.686, 0.105, 0.128, 0.081) under surveillance, Lynch 5-year survival (0.925, 0.846, 0.424, 0.095); colonoscopy with polypectomy 1,203 (2019 Medicare, Kastrinos Table 1); $c_{case}$ 120,000, $f_{mc}$ 0.6; $r$ 0.03.

**Worked example (MLH1, man, identified at 30).** My independent re-implementation of the loop above gives $\Delta Q = 0.48729$, scope cost (adherent) 16,800.90, treatment averted 4,967.44, $\Delta C = 11{,}833.46$. Code: 0.48729 and 11,833.46. Match. Engine: $48{,}729 - 11{,}833.46 - 404.47 = 36{,}491.07$. Code: 36,491.07. Match.

**Outputs.** Eight engine rows (four genes × two sexes), ages 20 to 75, decision key `colorectal_surveillance`, `recomputed_at_age` with a year-by-year trace (`_lynch_trace`); grade line "Cross-checked against a model developed by others (validation record); not externally validated" (`RECORDED_CHECKS`). The Kastrinos totals are used only for the published-strategy comparison, because their discounting is unresolved (`KASTRINOS_DISCOUNT_NOTE`).

<a id="b050"></a>
### PALB2 breast MRI surveillance (women)

**Decision:** annual breast MRI from 30 (or the first printed start age at or after identification) with mammography from 40, to 74, against annual mammography 40-74 (Lowry 2022's comparator, more intensive than average-risk screening).

**Where:** `econ/pathways/cancer/palb2_surveillance.py` (`per_carrier`, `carrier_rows`, `start_age_for`, `age_for_remaining_le`, `_avg_discount`, `surgery_if_chosen`, `surgery_us_reconstructed`, `LOWRY_PALB2`); engine row `carrier_palb2_surveillance`. Reachability: PROD_IMPORTED (alias TEST_ONLY).

**Equations.** For start age $s$, the Lowry 2022 Table 2 and 3 differences against mammography per 1,000 women ($\Delta LY$, $\Delta D$ deaths averted, $\Delta X$ exams, $\Delta FP$ false positives, $\Delta B$ benign biopsies):

$$
a_d = e^{-1}_F\big(\Delta LY/\Delta D\big), \qquad \Delta Q = \frac{\Delta D}{1000}\,QALE(a_d)\,(1+r)^{-(a_d - a_0)}
$$

where $e^{-1}_F$ is the age at which SSA 2023 female remaining life expectancy equals the life-years per averted death (`age_for_remaining_le`, read from a life-table file), and

$$
\Delta C = \bar d\,\Big[\frac{\Delta X}{1000}\,c_{MRI} + \frac{\Delta FP - \Delta B}{1000}\,c_{dMRI}\,\kappa + \frac{\Delta B}{1000}\,c_{bx}\,\kappa\Big], \qquad \bar d = \frac{1}{n}\sum_{t = \mathrm{round}(\max(s, a_0))}^{74}(1+r)^{-(t - a_0)}
$$

($n$ the number of whole years in the sum: exams are spread evenly over the screening years)

with $c_{MRI}$ 1,403 (2019 USD, Guzauskas 2020, [PMID 33119106](../SOURCES.md#pmid-33119106)), $c_{dMRI}$ 619 and $c_{bx}$ 1,517 (2010 USD, Cott Chubiz 2013, [PMID 23184400](../SOURCES.md#pmid-23184400)), $\kappa = 498.413/388.436$. The engine applies uptake 0.474 (Kurian 2025, [PMID 39804645](../SOURCES.md#pmid-39804645)): $nmb = 0.474\,(\lambda\,\Delta Q - \Delta C) - 345\,f_p(2013)$.

**Worked example (identified at 30).** $\Delta D = 0.015$, $\Delta LY/\Delta D = 26.933$, $a_d = 57.403$ (from the life table, via the code), $QALE(57.4) = 14.0347$: $\Delta Q = 0.015 \times 14.0347 \times 1.03^{-27.403} = 0.09365$. $\bar d = 0.561206$; $\Delta C = 0.561206 \times (34.282 \times 1{,}403 + 1.823 \times 619 \times 1.28314 + 1.16 \times 1{,}517 \times 1.28314) = 29{,}072.45$. Code: 0.09365 and 29,072.45 (about \$310,000 per QALY). Engine: $0.474 \times (9{,}370 - 29{,}072.45) - 404.47 = -9{,}743.43$. Code: −9,743.43. Match (partially reproduced: $a_d$ comes from the life table through the code).

**Outputs.** Engine row `carrier_palb2_surveillance`, ages 25, 30, 35, 40, decision key `breast_screening`; negative at \$100,000 per QALY. `surgery_if_chosen` (Wei 2024, [PMID 38334999](../SOURCES.md#pmid-38334999): $\Delta Q = 1.67$, cost $(14{,}337 - 10{,}376) \times 1.38 \times 498.413/525.276$) gives 161,813 if chosen, and `surgery_us_reconstructed` 182,533 with US unit costs; both are context-conditional and never summed.

<a id="b051"></a>
### BRCA2 in a man: PSA prostate screening

**Decision:** fifteen PSA-screening strategies against no screening, per man with a known BRCA2 variant (UK NSC / SENSS 2026, Scenario 1: UK Biobank risk, 36% uptake), as alternatives of one decision.

**Where:** `econ/pathways/cancer/brca2_male_prostate.py` (`SCENARIO1`, `SCENARIO4_BIENNIAL_45_61`, `USD_PER_GBP_2022`, `check_printed`); engine rows `modeled_total._bp_cv`. Reachability: PROD_IMPORTED (alias TEST_ONLY).

**Equations.** Each strategy is a printed pair ($\Delta C_{GBP}$, $\Delta Q$) at the age of its first screen. The engine converts at the 2022 exchange rate and restates to 2019 dollars:

$$
nmb = \lambda\,\Delta Q - \Delta C_{GBP} \times 1.2371 \times f_p(2022) - 345\,f_p(2013)
$$

and `one_per_decision` keeps the highest. `check_printed` verifies that $20{,}000\,\Delta Q - \Delta C_{GBP}$ reproduces the printed iNMB within GBP 1.5 (it does for all 15).

**Worked example.** At $\lambda = 100{,}000$ the highest is biennial screening 45-61: $600 - 142.26 \times 1.2371 \times 0.91192 - 404.47 = 35.04$. One-off screening at 50: $120 - 13.63 \times 1.2371 \times 0.91192 = 104.62$ before counseling; at GBP 20,000 its iNMB recomputes as 10.37 against the printed 9.74 (rounded QALYs). Code: 35.04 (highest) and `check_printed()` = []. Match.

**Outputs.** Sixteen engine rows, decision key `prostate_screening`; the Scenario 4 row (family-history men, full uptake) carries a `conditional_context` and is never counted for an incidental carrier.

<a id="b052"></a>
### BRCA1/2 in a man: pancreatic surveillance and relatives' cascade

**Where:** `econ/pathways/cancer/brca_men.py` (`pancreas_strategies`, `cascade_row`, `PANCREAS_MEN`, `CASCADE_ROWS`, `HBOC_PREVALENCE`); engine `modeled_total.brca_men_rows`. Reachability: PROD_IMPORTED (alias TEST_ONLY).

**Equations.** Pancreatic surveillance (Peters 2024, [PMID 38086003](../SOURCES.md#pmid-38086003), Table 2, BRCA2 men, cohort at 40), restated to the person's age $a \in [40, 50)$ with $f = 1.03^{a - 40}$: $\Delta Q = (\text{QALY-days}/365.25)\,f$, $\Delta C = \text{cost}\,f$, $nmb = \lambda\,\Delta Q - \Delta C$, alongside a "no screening" strategy at 0; the best is selected, so the decision's value is 0 when every screening strategy is negative. Relatives' cascade (Guzauskas 2020, [PMID 33119106](../SOURCES.md#pmid-33119106)): the no-cascade scenario's change per 100,000 screened (cost 900,000 and 25 QALYs at index age 30; 1,000,000 and 27 at 45) divided by the HBOC prevalence 0.00495 gives the per-index-carrier value, reported as another beneficiary and not added to the index person.

**Worked example (age 40).** Once at 60: $3.0/365.25 = 0.00821$ QALY, cost 1,400, $nmb = -579$; the other five strategies run from −2,863 to −12,219; "no screening" (0) is selected. Cascade at 45: $27/100{,}000/0.00495 = 0.05455$ QALY and $1{,}000{,}000/100{,}000/0.00495 = 2{,}020.20$ per index carrier. Code: as stated. Match.

<a id="b053"></a>
### Monogenic usual-care comparator registry

**Where:** `econ/pathways/cancer/monogenic_comparator.py` (`ManagementArm`, `MANAGEMENT_ARMS`, `PALB2_LIFETIME_BREAST_RISK`, `arm_for`, `arms_for_gene`, `comparability_for`, `penetrance_disagreement_span`). Reachability: PROD_IMPORTED (alias TEST_ONLY).

**What it holds.** Published comparisons of two management strategies in a known carrier (for example Wei 2024 PALB2, UK NHS, 2021 GBP, 3.5% on both sides), each marked by its decision problem; `comparability_for` returns PARTIALLY_COMPARABLE where a management arm exists and NOT_COMPARABLE where only testing-policy evidence does; `penetrance_disagreement_span` returns the lowest and highest PALB2 lifetime breast risk on file (39.5% to 53%). No equation and nothing is rebased; no worked example applies.


<a id="b054"></a>
## B.6 The life-course toolkit (`econ/lifecourse/`)

A small generic package (`econ/lifecourse/__init__.py`: "what changes because this result is known, for whom, and when?"). Its only consumer inside the readable tree is the Alport life-course model (B.3); everything else that calls it is in `tools/` or `tests/`. It ships no base case ("All fixtures are synthetic"), so each worked example below uses small illustrative inputs I chose, computed by hand and by the code. Reachability, from `module_seed_class` (each module's docstring status line agrees): the package and `streams`, `diagnosis_timing`, `option_value`, `family_ledger`, `exposure_tree`, `confirmatory`, `status` TOOL_ONLY; `counterfactual`, `population`, `uncertainty`, `claims`, `case_input` TEST_ONLY. None is in production.

<a id="b055"></a>
### Annual streams (`streams.py`)

**Where:** `econ/lifecourse/streams.py` (`Stream`, `discount_factors`, `present_value`, `nmb`, `incremental`, `shift_start`, `horizon_capture`, `value_timing`, `check_temporal_causality`, `check_no_benefit_before`). TOOL_ONLY.

**Equations.** A stream holds undiscounted annual costs $c_t$ and QALYs $q_t$ from `start_age`; cycle $t$ covers $[a_0 + t, a_0 + t + 1)$ and is discounted at its midpoint. With a horizon $h$ the weight of cycle $t$ is $w_t = \min(1, \max(0, h - t))$:

$$
PV_c = \sum_t c_t\,(1+r)^{-(t + 0.5)}\,w_t, \qquad PV_q = \sum_t q_t\,(1+r)^{-(t+0.5)}\,w_t, \qquad NMB = \lambda\,PV_q - PV_c
$$

`incremental` subtracts two streams cycle by cycle (same start age and price year required). `horizon_capture` reports $PV_c$, $PV_q$, the net financial $-PV_c$ and $NMB$ within 1, 3, 5, 10 years and lifetime. `value_timing` finds the half-value year (when half of the positive discounted value $\sum[\max(0, \lambda q_t d_t) + \max(0, -c_t d_t)]$ has accrued, interpolated inside the year) and the payback year (the first year after which cumulative discounted NMB stays non-negative). The two causality checks flag any nonzero flow in a cycle that ends before the intervention, or any QALY gain before the earliest age at which health can change.

**Worked example (illustrative).** Three cycles of cost 100 and 0.01 QALY: $PV_c = 100(1.03^{-0.5} + 1.03^{-1.5} + 1.03^{-2.5}) = 287.07$, $NMB = 2{,}870.73 - 287.07 = 2{,}583.65$; with $h = 1.5$, $PV_c = 100(0.98533 + 0.5 \times 0.95663) = 146.36$. Code: 287.07, 2,583.65, 146.36. Match.

<a id="b056"></a>
### Counterfactual worlds (`counterfactual.py`)

**Where:** `econ/lifecourse/counterfactual.py` (`Action`, `World`, `Counterfactual.divergence_age`, `incremental`, `validate`). TEST_ONLY.

**What it computes.** World A (result known) minus World B (not known) as an incremental stream. `divergence_age` is the earliest age at which the two worlds' decisions differ; `validate` requires a zero increment when no decision differs, and otherwise runs `check_temporal_causality` from the divergence age (a benefit cannot precede its cause). No numeric model of its own.

<a id="b057"></a>
### Diagnosis timing (`diagnosis_timing.py`)

**Where:** `econ/lifecourse/diagnosis_timing.py` (`DiagnosisTiming`: `point`, `never`, `from_quantiles`, `conditional_after`, `expect`, `mean_age_if_diagnosed`, `quantile`). TOOL_ONLY.

**Equations.** A discrete distribution of usual-care diagnosis ages $\{(t_i, p_i)\}$ plus a never-diagnosed mass $p_\infty$, summing to 1. `from_quantiles` builds it from a piecewise-linear CDF through sourced (cumulative probability, age) points, in bins of width `grid`, mass at bin midpoints, scaled by $1 - p_\infty$. Conditioning on being undiagnosed at age $a$ keeps the mass at or after $a$ and renormalizes:

$$
p_i' = \frac{p_i\,\mathbb 1[t_i \ge a]}{\sum_j p_j\,\mathbb 1[t_j \ge a] + p_\infty}, \qquad p'_\infty = \frac{p_\infty}{\sum_j p_j\,\mathbb 1[t_j \ge a] + p_\infty}
$$

and raises an error when that denominator is zero (the input contradicts the condition). $E[g(T)] = \sum_i p_i\,g(t_i) + p_\infty\,g(\text{None})$.

**Worked example (illustrative).** Ages (5, 10, 20) with (0.2, 0.3, 0.3) and $p_\infty = 0.2$, conditioned at 8: (10, 20) with (0.375, 0.375) and $p'_\infty = 0.25$; mean age if diagnosed 15. Code: identical. Match.

<a id="b058"></a>
### Deferred option value (`option_value.py`)

**Where:** `econ/lifecourse/option_value.py` (`deferred_option_value`). TOOL_ONLY.

**Equation.** The value now of an action available only from the activation age $a_A$:

$$
V_{now} = V(a_A)\cdot p_{ret}\,p_{act}\,(1 - p_{oth})\cdot(1+r)^{-(a_A - a)}
$$

($p_{ret}$ information retained, $p_{act}$ acted on, $p_{oth}$ learned otherwise by $a_A$), status `OPTION_VALUE_ONLY`, with nothing realized before $a_A$.

**Worked example (illustrative).** $V = 10{,}000$ at 25, now 0, $p$ = 0.8, 0.7, 0.2: $10{,}000 \times 0.448 \times 1.03^{-25} = 2{,}139.67$. Code: 2,139.67. Match.

<a id="b059"></a>
### Relatives' value (`family_ledger.py`)

**Where:** `econ/lifecourse/family_ledger.py` (`RelativeGroup`, `family_ledger`). TOOL_ONLY.

**Equation.** Per relative group, expected identified $= n\,p_{carrier}\,p_{tested}$ and value $= n\,p_{carrier}\,p_{tested}\,V\,(1+r)^{-y}$ ($y$ years to testing). Groups without $n$, $p_{tested}$ or $V$ are listed as descriptive only. Carrier probabilities within an exclusive group must sum to at most 1. The total is kept apart from the index person (`added_to_index_nmb` False).

**Worked example (illustrative).** Two siblings, $p_{carrier}$ 0.5, $p_{tested}$ 0.6, $V$ 1,000, tested in 2 years: $0.6 \times 1{,}000 \times 1.03^{-2} = 565.56$. Code: 565.56. Match.

<a id="b060"></a>
### Pharmacogenomic exposure tree (`exposure_tree.py`)

**Where:** `econ/lifecourse/exposure_tree.py` (`DrugOption`, `summarize`). TOOL_ONLY.

**Equations.** For the actionable drugs (avoid, dose change, monitor) with exposure probabilities $p_d$: bounds on any exposure $[\max_d p_d,\ \min(1, \sum_d p_d)]$, and $1 - \prod_d(1 - p_d)$ if exposures were independent (labeled an assumption). A money value $\sum_d p_d\,V_d$ (an upper bound when exposures overlap) is produced only when every actionable drug has a sourced exposure probability, a measured outcome effect and a value per exposure; otherwise the status is `CLINICALLY_RELEVANT_NOT_MONETIZED`.

**Worked example (illustrative).** $p$ = 0.1 and 0.2 with values 1,000 and 500: bounds (0.2, 0.3), independent 0.28, option value 200. Code: identical. Match.

<a id="b061"></a>
### Confirmatory test threshold (`confirmatory.py`)

**Where:** `econ/lifecourse/confirmatory.py` (`confirmatory_threshold`, `rank_information`). TOOL_ONLY.

**Equation.** A confirmatory test of cost $c_T$ that reveals whether a committed course of present value $C$ is indicated pays for itself on cost grounds when $P(\text{not indicated}) > c_T/C$; with that probability supplied, the expected saving is $P\,C - c_T$. Not a cost-effectiveness result. `rank_information` orders items by whether they can switch the decision, then by cost (a qualitative ranking, not EVSI).

**Worked example (illustrative).** $c_T$ = 500, $C$ = 100,000, $P$ = 0.1: threshold 0.005, expected saving 9,500. Code: identical. Match.

<a id="b062"></a>
### From one case to a program (`population.py`)

**Where:** `econ/lifecourse/population.py` (`ProgramInputs`, `program_value`, `max_justifiable_test_price`, `min_actionable_yield`, `budget_impact`). TEST_ONLY.

**Equations.** It fails closed: no per-case value is scaled without the eligible population $N$, uptake $u$, actionable yield $y$ and value per actionable finding $V$.

$$
T = N\,u, \qquad F = T\,y\,s, \qquad \text{net} = F\,V - T(c_t + c_i) - c_{fix} - F\,c_f - T\,v_r\,c_v - T\,f_r\,c_{fp}
$$

The break-even test price is the net at $c_t = 0$ divided by $T$; the break-even yield is $y^* = \frac{c_t + c_i + v_r c_v + f_r c_{fp} + c_{fix}/T}{(V - c_f)\,s}$ (None above 1); the number needed to screen is $1/(y\,s)$. `budget_impact` reports undiscounted spending by year for a cohort tested in year 1, never merged with cost-effectiveness.

**Worked example (illustrative).** $N$ 100,000, $u$ 0.7, $y$ 0.002, $s$ 0.95, $V$ 50,000, $c_t$ 200, $c_i$ 10, $c_{fix}$ 100,000, $c_f$ 1,000, VUS 5% at 300, false positives 1% at 500: $T$ = 70,000, $F$ = 133, benefit 6,650,000, cost 16,333,000, net −9,683,000; break-even price 61.67; break-even yield 0.0049716. Code: identical. Match.

<a id="b063"></a>
### Distributions for probabilistic analysis (`uncertainty.py`)

**Where:** `econ/lifecourse/uncertainty.py` (`beta_from_mean_se`, `gamma_from_mean_se`, `lognormal_from_ci`, `Dist`, `draw_all`, `summarize`, `convergence`, `ceac`). TEST_ONLY.

**Equations.** Beta by moments: $k = \mu(1-\mu)/se^2 - 1$, $\alpha = \mu k$, $\beta = (1-\mu)k$ (refused when $se^2 \ge \mu(1-\mu)$). Gamma: shape $(\mu/se)^2$, scale $\mu$/shape. Log-normal from a point and 95% interval: $\mu_{ln} = \ln(\text{point})$, $\sigma_{ln} = (\ln hi - \ln lo)/(2 \times 1.959964)$. Draws are checked by kind (a probability outside [0, 1], a utility above 1 or a negative cost fails). The CEAC is $P(NMB > 0)$ at each willingness to pay.

**Worked example (illustrative).** Beta(0.3, se 0.05) = (24.9, 58.1); gamma(1,000, se 200) = (25, 40); log-normal(0.5; 0.25-1.0) = (−0.6931, 0.35365). Code: identical. Match.

<a id="b064"></a>
### Statuses, claims and case records (`status.py`, `claims.py`, `case_input.py`)

**Where:** `econ/lifecourse/status.py` (`ValueStatus`, `ZeroKind`, `display_step`, `fmt_money`, `render_value`; TOOL_ONLY), `econ/lifecourse/claims.py` (`Claim`, `extract_figures`, `validate_report`, `lint_language`; TEST_ONLY), `econ/lifecourse/case_input.py` (`FIELDS`, `validate_case`, `require`; TEST_ONLY).

**What they do.** No economic equation. `display_step` sets display precision from the plausible range: thousands when the range spans zero, is at least half the value, or is missing; hundreds for 10-50%; tens below 10%. `validate_report` requires every money, QALY and percentage figure in a report to trace to a claim, a model output and a sourced parameter; `lint_language` flags overclaiming words. `case_input` validates one finding's record and keeps missing fields missing.
