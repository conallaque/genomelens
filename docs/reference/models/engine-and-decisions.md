# A. The engine and the decision models

> **Disclaimer.** For Research Use Only — Not for Clinical Decision-Making. Research-grade software, not clinically validated. Nothing here is medical advice: take any result to a practicing physician or a certified genetic counselor or clinical geneticist before acting on it. Provided as is and used at your own risk; the author accepts no liability for decisions made from these results (see LICENSE Sections 18–19). See [DISCLAIMER.md](../../../DISCLAIMER.md) and [LICENSE](../../../LICENSE) Sections 18–20.

[Back to the front page](../ECONOMIC_MODELS.md) · [Sources](../SOURCES.md) · [Coverage and findings](coverage.md)

The code as of the model review. Every equation below was read from the code at that commit. Every worked example shown was recomputed by hand from the equation and the module's own constants, then compared with what the module returns when it is imported and called. Examples that could not be reproduced (Monte Carlo, or content owned by another drafter) are labeled as such. Notation follows NOTATION.md: $\lambda$ = \$100,000 per QALY (2019 USD basis), $r$ = 0.03, $PV(c,t) = c/(1+r)^t$, $f_p(y)$ = price restatement to 2019, and $NMB = \Delta Q\cdot\lambda - \Delta C$.

> **2026 dollars (D-038).** The worked examples in this part were computed before D-038, in 2019 dollars at \$100,000 per QALY. The equations still hold; the front page says how each kind of term scales to the program's 2026 dollars.

How to read the reachability lines. `validation/production_reachability.json` classifies whole modules (`module_seed_class`: PROD_IMPORTED, TOOL_ONLY, TEST_ONLY and so on). For some capabilities it also records a traced status (ACTIVE, ACTIVE_UNDECLARED, CONDITIONAL, DEAD). The JSON itself warns that an import is not reachability. Each **Where:** line therefore states three things: the module class, the capability status where the JSON lists one, and the `econ/` call site found by reading the code.

<a id="a001"></a>
## How a dollar figure is formed

**1. From a finding to one pricing route.** The producers in `econ/totals/health_economics.py` (`analyze_health_economics`) turn module results into curated records (`_econ_record`). `econ/voi/value_of_information.py` collects the disease rows (kind `coi`) and hands them, with the curated rows, to `econ/totals/modeled_total.py` (`build` → `_build`). The modeled total sends each finding down exactly one route, and every finding left over is recorded in `excluded` with its reason:

- **A clinical decision.** These are the `DECISIONS` entries, reached through `GENE_DECISIONS` and `DRUG_DECISION` by `routed_genes` and `decision_rows`.
- **A per-carrier value.** These are the `CARRIER_VALUES` entries, through `carrier_rows`.
- **A sourced zero.** This is either a guideline no-change (`NO_CHANGE_IN_CARE`, `PHENOTYPE_ZERO`, `DRUG_PHENOTYPE_ZERO`) or a trial's measured null (a `Decision` with basis `measured null`, or `WELLNESS_NULLS`).
- **A disease pool on the engine.** This is `engine.evaluate_pools`, run under `ONE_ACTION_PER_DISEASE`.
- **A curated gene-drug row.** These come from `drug_response_rows`.
- **A polygenic decision.** These are `PRS_DECISIONS`, `CAD_IN_BAND` and `POLYGENIC_EXPECTED`.

**2. The decision and its comparator.** A priced row is the incremental value of acting on the finding against the comparator its source used. Where the source's comparator does not match the decision a genome-first carrier faces, the row carries an assumption-tier input naming the gap, for example `comparator: no HLA-B*15:02 screening` or `comparator: no surveillance`. Five rules apply throughout:

- The pooled engine compares "act on genomic findings" with usual care, which keeps the baseline risk with no risk reduction.
- Every selection record includes "not acting (\$0)" (`highest_defensible_scenario`).
- One realized course of action is valued once (`one_per_decision`).
- A value averaged over everyone tested is moved to the testing-strategy ledger, never to the person (`PERSON_APPLICABILITY`).
- A value that holds only in a stated clinical context goes to the conditional ledger.

**3. QALYs and costs.** Each row is $NMB = \Delta Q\cdot\lambda - \Delta C$, with $\Delta C>0$ meaning more spending. Three conventions govern the terms:

- An averted event priced at an average cost is multiplied by the marginal-cost fraction $m = 0.6$ (`marginal_cost_fraction`, tier derived, Drummond ISBN 9780199665877).
- A saving that a published model computed from service costs is not multiplied by $m$ (`Decision.marginal_fraction=False`).
- A decision's value is computed per exposed person first, then weighted by the chance the decision arises.

**4. Discounting.** The rate is $r = 0.03$ (`discount_rate`, published, [PMID 27623463](../SOURCES.md#pmid-27623463)). Three conventions are in use:

- **Mid-horizon.** $d = (1+r)^{-H/2}$ with $H = 10$ (`horizon_years_personal`, an assumption), so $d = 0.862609$. This is used by the pooled engine, the 10-year decision rows, the curated PGx rows and the personal sheet.
- **Year by year.** Each event is discounted at $(1+r)^{-(t+1/2)}$ in the lifetime routes (`lifetime_exposure`), and per cycle in the Markov models.
- **As printed.** A source's own present value is used without re-discounting: per-carrier lifetime values, Mujwara's 10-year value, and every `discount_to_exposure=False` decision.

A source discounted at another rate (1.5%, 3.5%, 5%) is not restated. It carries an assumption input, `source discount rate`, and `econ/qualification/additivity.py` reads that input as a declared basis.

**5. Price restatement.** Costs are restated to 2019, the price year of the $\lambda$ figure:

$$
f_p(y) = \frac{CPI_{med}[2019]}{CPI_{med}[y]}
$$

The source is `econ/totals/modeled_total.py` (`price_factor`, `CPI_MEDICAL_CARE`, `PRICE_YEAR` = 2019), using BLS CPI-U medical care CUUR0000SAM annual averages for 2006–2024. Three rules apply:

- The QALY term is never inflated.
- A year outside 2006–2024, or `None`, returns 1.0 with no warning.
- A cost with no printed price year stays nominal: its row carries `cost_price_year: "unknown"` and enters no constant-dollar sum.

A second convention runs alongside this one. `econ/parameters/currency.py` (`TARGET_YEAR` = 2024, `inflate_usd`) states the PGx pathway chains, the `PGX_ECONOMICS` event costs and the keratoconus saving in **2024** dollars, and these are never restated to 2019 (see the checklist).

**6. Perspectives, as the code computes them.** `modeled_total.py` has no function called `perspective`. The notion appears in five places:

- **Payer, person and full** apply to pediatric registry rows, whose `CarrierValue` carries `perspective`, `payer_cost` and `citations`. `carrier_rows` publishes four things for each such row:
  - the **person's** value, `nmb`, is the row's `_carrier_value` (A7). For a per-identified row that is $u\,(q\lambda - c\,f_p) - 345\,f_p(2013)$, where $u$ is the uptake share and the last term applies where counseling is charged; $c$ is the cost to the household with insurance coverage assumed;
  - the **payer's** cost, `payer_cost` $= \text{payer\_cost}\times f_p(y)$, stated and not charged;
  - the **full-cost** value, `nmb_full_cost` $= \text{nmb} - \text{payer\_cost}\times f_p(y)$;
  - an entry in `payer_view`, a list of these rows that is never netted into a total.

  `PAYER_KEYS` = (`perspective`, `payer_cost`, `payer_cost_note`, `nmb_full_cost`, `citations`, `headline_refused`) are the fields every list a row can move to must keep. `NOT_HEADLINED` names three gene-therapy rows that are never a headline.
- **Health-care sector versus societal**, in `engine.dual_perspective`. The societal cost averted is the health-care figure plus productivity plus caregiving, so it **contains** the health-care figure.
- **Downstream versus full-program cash**, in `health_economics.cash_perspectives`.
- **A summing axis.** `additivity.assess` refuses a sum whose rows declare different perspectives. Engine rows with no declaration are assigned the health-care sector.
- The lifetime package refuses to build an NMB from QALYs and costs of different perspectives (`econ/lifetime/outputs.py` (`net_monetary_benefit`)).

**7. Tiers and labels.** Parameters carry `published`, `derived` or `assumption` (`econ/parameters/params.py` (`TIERS`); mirrored in `econ/methods/survival_evidence.py` (`TIERS`), which adds `synthetic` and `legacy_default` for mortality inputs only). In the modeled total, every number a row rests on is an `Input` with a tier and, for an assumption, a `gap` kind (`default`, `modeled`, `decision_impact`). The labels are then derived in three steps:

- `basis_of(inputs, declared)` resolves in this order:
  1. any assumption-tier input gives `default assumption`;
  2. a declared basis of `sourced` with any derived input gives `derived from published estimates`, since a restated price is a derivation step;
  3. any other declared basis is returned as declared, so a measured null with a derived input stays `measured null`;
  4. with no declared basis, any derived input gives `derived from published estimates`, else `sourced`.
- `status_of(basis, inputs, value)` maps that to one of nine statuses:
  - a default gap, or a default basis with no gap, gives **DEFAULT / ASSUMPTION**;
  - a decision-impact gap gives **EXPECTED ONCE VALIDATED**;
  - any other gap gives **EXPECTED / MODELED**;
  - with no gaps, the status is **MEASURED NULL**, **NO CHANGE IN CARE (GUIDELINE)**, **NEGATIVE** (value < 0), **VERIFIED** (sourced) or **DERIVED — VERIFIED INPUTS**;
  - a row whose expected value cannot be computed is **NOT CALCULATED**.
- `EVIDENCE_SUPPORTED` holds the first five statuses (VERIFIED, DERIVED, NULL, NO CHANGE, NEGATIVE); `RESEARCH` holds the three gap statuses.

Four further rules modify a label:

- A genotype called with low confidence adds an assumption input and is re-statused.
- An age stated for the run (`--age-source`) adds the input `age stated, not observed`, which makes every age-dependent row research.
- `model_basis` marks a carrier value HYPOTHETICAL when it is engine-built or its source is an analyst scenario.
- `econ/qualification/grade_labels.py` adds "Research-tier model, not externally validated." under research rows.

The exact string "Hypothetical, based on assumptions" appears in this slice only as `HEREDITARY_PANEL_LABEL` (the ex-ante panel row). The modeled total's own wording for a DEFAULT row is "hypothetical, resting on stated assumptions" (`_PLAIN_STATUS`). The rule NOTATION states ("a row with any assumption is labeled…") holds for the basis, not as that literal label.

**8. What enters a total.** `_build` returns two figures that are never added in a headline:

- **`evidence_supported_value`** is the sum of `nmb` over rows whose status is in `EVIDENCE_SUPPORTED`. It is taken across `conditions` (pooled diseases), `drug_response`, `decisions` and `no_change_in_care`, and excludes nominal-price rows. The sum is published only when `additivity.assess` finds the set additive. The test cost is subtracted only when `sequencing_sunk=False`.
- **`research_value`** is the same sum over the `RESEARCH` rows.

Other fields sit beside these two figures:

- `nmb` is their sum, kept for internal reconciliation and never rendered.
- `value_net_of_test` is the findings' supported value less the test price. It is a retrospective, observed-findings figure.
- `at_alt_wtp` rebuilds everything at \$150,000.
- `uncertainty` carries 90% intervals.

Eleven kinds of output enter neither total:

- conditional values (`conditional`);
- relatives' cascade values (`other_beneficiaries`);
- testing-strategy averages (`testing_strategy`);
- the PREPARE scenario;
- the highest-defensible-scenario uplift;
- alternatives and scenarios in `selection`;
- held models (`held_values`);
- reproductive information;
- nominal rows (summed separately as `nominal_value_unknown_price_year`);
- sex branches;
- the projected personal total in `econ/totals/projected_value.py`.

A refused sum is `None`, with its reason in `not_summed`, and is never \$0.

**End-to-end example.** The input was a synthetic CYP2C19 poor metabolizer naming clopidogrel: a man aged 55, test \$599, sequencing sunk. `modeled_total.build` returned the following:

- The CYP2C19 drug-response row is routed to the clopidogrel decision.
- Four decision rows remain:
  - clopidogrel, first 10 years: \$18.34, DERIVED;
  - clopidogrel after 10 years: \$25.25, EXPECTED / MODELED;
  - stroke route, first 10 years: \$17.71, EXPECTED / MODELED;
  - stroke route after 10 years: \$32.09, EXPECTED / MODELED.
- The two antidepressant decisions move to the testing-strategy ledger (`PERSON_APPLICABILITY`).
- Totals:
  - `evidence_supported_value` = **\$18.34**;
  - `research_value` = 25.25 + 17.71 + 32.09 = **\$75.05**;
  - `value_net_of_test` = 18.34 − 599 = **−\$580.66**.
- At \$150,000/QALY the supported value is \$32.66.
- The 90% interval on the supported value is −\$3.98 to \$40.94.

Every figure was reproduced by hand below.

---

<a id="a002"></a>
## A1. The pooled engine (`econ/methods/engine.py`)

<a id="a003"></a>
### Finding effectiveness: efficacy, evidence weight and adherence

**Decision and comparator.** One genomic finding bearing on one condition. The finding's effect is a relative risk reduction (RRR) versus usual care.

**Where:** `econ/methods/engine.py` (`Finding.efficacy_rrr`, `Finding.effective_rrr`, `adherence_for`, `ADHERENCE_BY_COI_KEY`, `EFFECT_ALREADY_NET_OF_ADHERENCE`). Module PROD_IMPORTED (production). Findings are built in `econ/voi/value_of_information.py` and in `econ/totals/modeled_total.py` (`_finding`).

$$
\text{efficacy}_i = \min\big(0.999,\ \max(0,\ \text{rrr}_i\cdot h_i)\big),\qquad \text{effective}_i = \min\big(0.999,\ \text{efficacy}_i\cdot a_k\big)
$$

The symbols:

- $\text{rrr}_i$ is the finding's RRR.
- $h_i$ is the evidence weight ("haircut") of its source category.
- $a_k$ is the adherence of the condition's archetype. It equals 1.0 when the condition is in `EFFECT_ALREADY_NET_OF_ADHERENCE` (T2D: the DPP effect is intention-to-treat), and `adherence_default` when the condition is unmapped.

| Symbol | Value | Tier | Source |
|---|---|---|---|
| $a$ pharmacological (CAD, Depression) | 0.50 (0.35–0.70) | published | WHO 2003, Adherence to Long-Term Therapies |
| $a$ lifestyle (Alzheimer, SubstanceUse, Urologic) | 0.35 (0.20–0.55) | derived | DPP, [PMID 11832527](../SOURCES.md#pmid-11832527) |
| $a$ screening (Autoimmune, IronOverload, Parkinsons, Colorectal, BreastOvarian, Pathogenic, Celiac) | 0.65 (0.45–0.85) | derived | Sabatino 2023, [PMID 37884318](../SOURCES.md#pmid-37884318) |
| $a$ default | 0.50 (0.30–0.75) | derived | Osterberg 2005, [PMID 16079372](../SOURCES.md#pmid-16079372) |
| $a$ T2D | 1.0 (exempt) | — | `EFFECT_ALREADY_NET_OF_ADHERENCE` |

**Worked example:** A CAD finding with rrr 0.30, h = 1, a = 0.5 gives efficacy 0.30 and effectiveness 0.15. A second finding with rrr 0.20, h = 0.5 gives 0.10 and 0.05. The code returns the same values (they feed the pool below). **Match.**

**Outputs:** `pooled_efficacy_rrr`, `combined_rrr`, `adherence`, `adherence_drag_rrr` on each pooled condition row. These are not totals in themselves.

<a id="a004"></a>
### Condition pool: one disease, one cost of illness

**Decision and comparator.** All findings routed to one condition are combined into one course of action against usual care.

**Where:** `econ/methods/engine.py` (`ConditionPool`, `pool_findings`, `COI_KEY_TO_PARAM`). Production (PROD_IMPORTED). It is called by `econ/voi/value_of_information.py`, and by `econ/totals/modeled_total.py` (`_build`) under `ONE_ACTION_PER_DISEASE`.

$$
\text{RRR}_{pool} = \min\Big(c,\ 1-\prod_{j=0}^{n-1}\big(1-e_{(j)}\,\pi^{\,j}\big)\Big)
$$

The terms of the pool:

- $e_{(j)}$ is the $j$-th largest effective RRR.
- $\pi$ is the correlated-signal penalty and $c$ the cap.
- $p_0 = \max_i p_{event,i}$, clipped to [0, 1], is the one baseline risk.
- The intervention cost is $\max_i \text{cost}_i \times a$: one course of action, scaled by adherence.
- The QALY loss is $\max_i$ of any finding-specific `qaly_override`, else the condition's registered loss.
- The cost of illness is the condition's registered COI. There is no override path.
- The naive additive RRR, $\sum_i \text{efficacy}_i$, is kept to show the size of the correction.

| Symbol | Value | Tier | Source |
|---|---|---|---|
| $\pi$ `correlated_signal_penalty` | 0.5 (0.25–0.8) | assumption | — |
| $c$ `max_combined_rrr` | 0.6 (0.4–0.8) | assumption | — |
| modeled-total override (`ONE_ACTION_PER_DISEASE`) | $\pi = 0$, $c = 1$ | — | `econ/totals/modeled_total.py` |
| COI / QALY-loss pairs | CAD 85,000 / 1.5; T2D 85,000 / 2.0; Alzheimer 200,000 / 4.0; Depression 55,000 / 1.2; SubstanceUse 60,000 / 1.5; Autoimmune 95,000 / 1.8; Urologic 25,000 / 0.4; IronOverload 40,000 / 1.0; Parkinsons 150,000 / 3.0; Colorectal 120,000 / 2.5; BreastOvarian 150,000 / 2.5; Pathogenic 100,000 / 2.2; Celiac 14,000 / 0.6 | derived except Celiac (assumption) | `econ/parameters/params.py`; e.g. `coi_mace` [PMID 36695182](../SOURCES.md#pmid-36695182), `coi_alzheimer` [PMID 36918389](../SOURCES.md#pmid-36918389); QALY losses cite Sullivan 2006 by DOI only |

**Worked example:** The two CAD findings above have effective RRRs 0.15 and 0.05.

- **Reference rule.** ${1-(1-0.15)(1-0.05\times0.5) = 0.17125}$, under the cap of 0.6. Code: 0.1713 (rounded for display). **Match.**
- **Modeled-total rule** ($\pi$ = 0, $c$ = 1). The strongest finding keeps its full effect (${0^0 = 1}$) and every further finding is multiplied by ${0^j = 0}$, so ${1-(1-0.15)(1-0) = 0.15}$: the pool takes the strongest single effect. Code: 0.15. **Match.**
- **Pool intervention cost.** $\max(500, 300)\times0.5 = 250$. Code: 250. **Match.**

**Outputs:** the per-condition rows of `evaluate_pools` (next entry). In the modeled total each pool becomes one `conditions` row.

<a id="a005"></a>
### Pooled cost-effectiveness: `evaluate_pools`

**Decision and comparator.** Act on every pooled condition versus usual care, over a 10-year horizon with a mid-horizon discount.

**Where:** `econ/methods/engine.py` (`evaluate_pools`, `CEAResult`). Production. It is called by `econ/voi/value_of_information.py` (the reference case) and `econ/totals/modeled_total.py` (`_build`). It is also the inner function of every PSA, CEAC, tornado, EVPI and EVPPI.

For each condition $k$:

$$
\text{cases}_k = p_{0,k}\,\text{RRR}_{pool,k}
$$

$$
\text{CA}_k = \text{cases}_k\cdot\text{COI}_k\cdot m\cdot d
$$

$$
Q_k = \text{cases}_k\cdot L_k\cdot d
$$

$$
I_k = \max_i \text{cost}_i\cdot a_k
$$

$$
d = (1+r)^{-H/2}
$$

$$
\Delta C = \sum_k I_k + T - \sum_k \text{CA}_k,\qquad \Delta Q = \sum_k Q_k,\qquad \text{INMB} = \Delta Q\,\lambda - \Delta C
$$

Three conventions apply:

- **ICER.** $\Delta C/\Delta Q$ is reported only outside the dominance quadrants (`CEAResult.icer`). The verdict reads "dominant", "dominated", or cost-effective / not at $\lambda$.
- **Row INMB.** Each condition's row INMB is $Q_k\lambda + \text{CA}_k - I_k$, which excludes the test cost $T$.
- **Comparison figures.** The block reports efficacy, effectiveness, naive and pooled figures side by side (`adherence`, `risk_scale_composition`).

| Symbol | Value | Tier | Source |
|---|---|---|---|
| $H$ `horizon_years_personal` | 10 (5–30) | assumption | — |
| $m$ `marginal_cost_fraction` | 0.6 (0.4–0.8) | derived | Drummond 2015, ISBN 9780199665877 |
| $d$ | 0.862609 | — | computed |
| $\lambda$ `wtp_per_qaly` | 100,000 (51,000–209,000) | derived | Vanness 2021, [PMID 33136426](../SOURCES.md#pmid-33136426) |
| $T$ test cost | `cost_chip` 100 or `cost_wgs` 599 (VOI reference case); 0 in the modeled total's pool, whose test is charged once at the total | derived | retail list prices |

**Worked example:** Use the two CAD findings, $T = 100$, under the reference rule.

- $\text{cases} = 0.20\times0.17125 = 0.03425$.
- $\text{CA} = 0.03425\times85{,}000\times0.6\times0.862609 = 1{,}506.76$.
- $Q = 0.03425\times1.5\times0.862609 = 0.0443165$.
- $I = 250$.
- $\Delta C = 250+100-1{,}506.76 = -1{,}156.76$.
- $\text{INMB} = 0.0443165\times10^5+1{,}156.76 = 5{,}588.41$; dominant.

The code returns `incremental_cost_exact` −1,156.76, `incremental_qaly_exact` 0.0443165, `inmb_exact` 5,588.41, ICER None, "dominant". **Match.** Two cross-checks:

- The naive additive figure is \$3,519 and pooling removes \$2,013 (57.2%).
- Adherence removes \$1,441 from the efficacy figure of \$2,948.

Under `ONE_ACTION_PER_DISEASE` with $T = 0$, the row INMB is ${0.2\times0.15\times85{,}000\times0.6\,d + 0.2\times0.15\times1.5\,d\,\lambda - 250 = 4{,}951.53}$; the code returns 4,952. **Match.**

**Outputs:** `conditions[]`, `cea` (`incremental_cost`, `incremental_qaly`, `icer`, `inmb`, `verdict`, plus `*_exact` twins), `adherence`, `risk_scale_composition`. In the modeled total, each condition's `inmb` becomes a `conditions` row `nmb`, which enters the evidence-supported or research total by its status.

<a id="a006"></a>
### Correlated-target deduplication

**Decision and comparator.** One genotype that surfaces through two panels is one course of action. Its lines are ranked and the weaker copies discounted.

**Where:** `econ/methods/engine.py` (`deduplicate_by_target`, `_extract_target`, `DEFAULT_GENE_VOCABULARY`, `DEFAULT_TOPIC_TARGETS`). Production. It is called by `econ/totals/health_economics.py` (`_corrected_cohort_items`, `analyze_personal_economics`).

$$
\text{retained}_{rank} = \pi^{\,rank}\quad\text{(rank 0 = highest value in the target group)},\qquad x' = x\cdot\pi^{\,rank}\ \ \text{for } x\in\{\text{avoided},\ \text{qaly\_value},\ \text{net},\ \text{qaly},\ \text{intervention}\}
$$

The target is assigned in this order:

1. an explicit `pool_hint`;
2. a topic token ("autoimmune", "statin-induced", "myopathy"), checked before genes;
3. a gene from the vocabulary;
4. otherwise a unique key, in which case the line is never pooled.

| Symbol | Value | Tier | Source |
|---|---|---|---|
| $\pi$ | `correlated_signal_penalty` 0.5 | assumption | — |

**Worked example:** Two COMT lines, net \$1,000 and \$400 (QALY 0.01 and 0.004), and one unrelated line of \$50.

- Hand: 1,000 and 0.01 kept; 400 × 0.5 = 200 and 0.004 × 0.5 = 0.002; the unrelated line is untouched.
- Code: targets COMT/COMT/unique:2, retained 1.0/0.5/1.0, net 1,000/200/50, QALY 0.01/0.002.

**Match.**

**Outputs:** `pool_target`, `pool_rank`, `retained`, `pool_note` on cohort and personal items. These feed the cohort projection and the personal sheet, not the modeled total.

<a id="a007"></a>
### Three-state life-table Markov model: `run_markov` and `incremental_analysis`

**Decision and comparator.** Act on a condition (RRR on incidence plus an annual intervention cost) versus usual care. The model is Well → Diseased → Dead against US background mortality, to age 100.

**Where:** `econ/methods/engine.py` (`run_markov`, `incremental_analysis`, `life_table`, `simpson_weights`, `discount_weights`, `MarkovResult`). Production.

- It is called by `econ/methods/engine.py` (`validate_model`), `econ/methods/decision.py` (`subgroup_analysis`) and `econ/voi/value_of_information.py`.
- The JSON's `markov_cohort_model` capability names `econ.markov`, the *other* Markov (A3), and does not cover this one.

The cycle equations, for cycle $t$ at age $x=a_0+t$:

- $m_x$ comes from `data/LifeTable_USA_Mx_2015.csv`, with a flat 0.02 fallback for a missing age.
- $q_x = 1-e^{-m_x}$ and $q^{D}_x = 1-e^{-m_x\,\rho}$.
- $i = \min(1,\ \text{inc}\,(1-\text{rrr}))$.
- The state updates are:

$$
N_t = W_t(1-q_x)\,i,\qquad W_{t+1} = W_t(1-q_x)(1-i),\qquad S_{t+1} = S_t(1-q^D_x)+N_t
$$

The payoffs:

- **Cost.** $c_t = N_t\cdot\text{COI}\cdot m + I\cdot W_{t+1}$, plus $c_0 = I$. The cost of illness is charged once at incidence.
- **Utility.** $u_t = u_W W + u_S S$, with $u_S = u_W - (u_W-u_{post})$.
- **Life-years.** $\ell_t = W+S$.

$$
\text{Cost}=\sum_{t=0}^{n} c_t\,w_t\,v_t,\qquad Q=\sum u_t w_t v_t,\qquad LY=\sum \ell_t w_t v_t
$$

The weights:

- $v_t = (1+r)^{-t}$.
- $w$ = `simpson_weights(n)`: $w_0=w_n=1/3$, and for interior $i$, $w_i = 2/3$ if $i+1$ is even, else ${4/3}$. This transcribes `darthtools::gen_wcc`. The weights sum to $n-2/3$ for even $n$, so `integration_convention` = `LEGACY_NONVALIDATED_INTEGRATION` and `evidence_qualified` is permanently False.

$a_0 = \max(18, \min(\text{start}, 99))$. In `incremental_analysis` the COI is `coi_<key>` × $m$, and the disutility is `utility_healthy − utility_post_event` for every condition.

| Symbol | Value | Tier | Source |
|---|---|---|---|
| $u_W$ `utility_healthy` | 0.85 | derived | Sullivan 2006 (DOI only) |
| $u_{post}$ `utility_post_event` | 0.70 | derived | Sullivan 2006 (DOI only) |
| $\rho$ excess-mortality multiplier | 1.5 | legacy default (unregistered) | `LEGACY_DEFAULT_MORTALITY` |
| `statin_rrr_primary` (cross-validation) | 0.275 (SE 0.03) | derived | Chou 2022, [PMID 35997724](../SOURCES.md#pmid-35997724) |
| `cost_statin_10yr` | 500 (200–2,000) | derived | GoodRx retail |

**Worked example:** The cross-validation case in `validate_model`: CAD, age 50, incidence 0.01, RRR 0.275, statin \$50 a year. I wrote an independent loop from the equations above.

| Quantity | Hand | Code |
|---|---|---|
| Usual care: cost | 8,512.55 | 8,513 |
| Usual care: QALYs | 15.9143 | 15.9143 |
| Usual care: LY | 19.1223 | 19.122 |
| ΔCost | −1,241.76 | `incremental_cost_exact` −1,241.76 |
| ΔQ | 0.14561 | 0.14561 |
| ΔLY | 0.06934 | 0.0693 |
| Verdict | — | "dominant"; `life_years_evidence_qualified` False |

**Match.**

**Outputs:** `incremental_cost`, `incremental_qaly`, `icer`, `inmb`, `life_years_gained` with `life_years_caveat`, and `usual_care` / `act` (`MarkovResult.to_dict`). The figures reach the decision layer's subgroups and the VOI Markov block. They are in no modeled total.

<a id="a008"></a>
### Dual perspective (health-care sector and societal) and the impact inventory

**Decision and comparator.** The same pooled result is restated from a societal perspective, with the additions itemized.

**Where:** `econ/methods/engine.py` (`dual_perspective`, `impact_inventory`). Production. It is called by `econ/voi/value_of_information.py`.

$$
\text{prod} = \Delta Q\cdot W_{prod}\cdot 0.35,\qquad \text{care} = \text{cases}_{Alz}\cdot h_{care}\cdot w_{care}\cdot 3,\qquad \text{societal CA} = \text{CA}_{HC}+\text{prod}+\text{care}
$$

The QALY term is identical in both perspectives. The 0.35 working-life share and the 3 years of caregiving are bare literals in the function, not registry entries.

| Symbol | Value | Tier | Source |
|---|---|---|---|
| $W_{prod}$ `productivity_annual` | 55,000 | derived | BLS OEWS |
| $h_{care}$ `caregiving_hours_annual_dementia` | 1,500 | derived | Alzheimer's Association 2023, [PMID 36918389](../SOURCES.md#pmid-36918389) |
| $w_{care}$ `caregiver_replacement_wage` | 17 USD per hour | derived | BLS OEWS |
| working-life share | 0.35 | literal | — |
| caregiving years | 3 | literal | — |

**Worked example:** Health-care cost averted \$1,000, ΔQ 0.05, 0.01 Alzheimer cases averted.

- prod = 0.05 × 55,000 × 0.35 = 962.50.
- care = 0.01 × 1,500 × 17 × 3 = 765.
- societal cost averted = 2,727.50.

The code returns 2,728 and `delta` 1,728. **Match.**

**Outputs:** `healthcare_sector`, `societal`, `societal_additions`, `delta`, under the pooled block's `dual_perspective`. Not in any total.

<a id="a009"></a>
### Net monetary benefit across thresholds and the break-even WTP

**Decision and comparator.** The pooled result at four willingness-to-pay figures, and the WTP at which the sign turns.

**Where:** `econ/methods/engine.py` (`nmb_at_thresholds`, `nmb_at_thresholds_from_payload`, `NMB_THRESHOLDS`). Production module. `nmb_at_thresholds` is called by `nmb_at_thresholds_from_payload`; no other `econ/` call site of `nmb_at_thresholds_from_payload` was found.

$$
NMB(w) = w\,\Delta Q - \Delta C\quad\text{for } w\in\{51{,}000;\ 100{,}000;\ 150{,}000;\ 209{,}000\},\qquad w^* = \Delta C/\Delta Q\ \ (\Delta Q>0)
$$

`sign_changes` is true when the sign differs across the four thresholds. The payload form raises `StaleArtifactError` unless ${10^5\Delta Q-\Delta C}$ reproduces the payload's own `nmb_exact` to ${10^{-6}}$.

**Worked example:** ΔC = 300, ΔQ = 0.004 gives −57.46, 175.57, 300 and 693.93 at the four thresholds in 2026 dollars (60,634.59, 118,891.36, 150,000 and 248,482.94; decision D-038), so the sign changes and $w^*$ = 75,000. The code returns the same four values and `sign_changes` True (pinned in `tests/unit/test_model_arithmetic_a8.py`). **Match.** (Before D-038, at 51,000, 100,000, 150,000 and 209,000, the four values were −96, 100, 300 and 536.)

**Outputs:** `thresholds[]`, `sign_changes`, `break_even_wtp`, `threshold_sensitivity`. Not in a total.

<a id="a010"></a>
### Probabilistic sensitivity analysis, acceptability curve and tornado

**Decision and comparator.** The pooled decision, with the registry's documented uncertainty propagated.

**Where:** `econ/methods/engine.py` (`run_psa`, `run_psa_coupled`, `ceac`, `tornado`, `_resolve_test_cost`). The sampling lives in `econ/parameters/params.py` (`sampleable`, `draw`, `sample_all`, `draw_quantile`). Production. Capability `uncertainty_psa` = **ACTIVE_UNDECLARED** (`econ.engine.run_psa`, `ceac`). Called by `econ/voi/value_of_information.py`.

Each of $n$ iterations runs `evaluate_pools` with every sampleable parameter replaced by a draw. The pools are rebuilt inside the draw when `rebuild` is given, and the test cost is resolved inside the draw.

**Sampling.** A parameter is sampled only if `dist` is beta, gamma or lognormal and it has an SE or a range. When only the range $[L, U]$ is given, $SE = (U-L)/3.92$. The three families:

$$
\text{beta: } \alpha = \mu\,k,\ \beta=(1-\mu)k,\ k=\frac{\mu(1-\mu)}{\min(SE^2,\ 0.999\,\mu(1-\mu))}-1
$$

$$
\text{gamma: } \text{shape}=(\mu/SE)^2,\ \text{scale}=\mu/\text{shape}
$$

$$
\text{lognormal: } \exp\big(\mathcal{N}(\ln\mu,\ SE/\mu)\big)
$$

Draws are not clamped to $[L, U]$.

The outputs of the draws:

- Mean ΔC, ΔQ and INMB, with 2.5–97.5% percentile intervals (index $\text{round}(q(n-1))$).
- $P(\text{INMB}>0)$ and $P(\Delta C<0)$.
- **CEAC:** $P(w\Delta Q-\Delta C>0)$ at $w\in\{0, 25k, 50k, 75k, 100k, 150k, 200k\}$, from one set of draws.
- **Tornado:** the INMB at each parameter's `low` and `high` with the rest at base; parameters are kept when the swing is at least 1 and sorted by swing (top 10).
- **Coupled PSA:** `run_psa_coupled` pushes one seeded uniform matrix through each parameter's inverse CDF. Parameters in a group share the group's first column.

| Symbol | Value | Source |
|---|---|---|
| seed | `DEFAULT_SEED` 20260822 | `econ/parameters/params.py` |
| $n$ | 2,000 default; 1,500 in the VOI call | — |

**Worked example:** not reproduced by hand: Monte Carlo. The deterministic core is the `evaluate_pools` example above.

**Outputs:** `psa` (`mean_inmb`, `inmb_ci_low/high`, `p_cost_effective`, `p_cost_saving`), `ceac[]`, `tornado[]`, and the optional `_draws` that feed `econ/methods/hema.py`. Not totals.

<a id="a011"></a>
### Internal validation and the reporting checklist

**Decision and comparator.** No decision. These are self-checks and a CHEERS 2022 table.

**Where:** `econ/methods/engine.py` (`validate_model`, `impact_inventory`). Production. Called by `econ/voi/value_of_information.py`. The engine's CHEERS list, `cheers_checklist`, was removed on 2026-11-22 (A4): one CHEERS 2022 checklist is answered from the payload by `report/economic_cheers.py`.

The checks:

- The largest pooled RRR is at most the cap.
- Each baseline is in [0, 1].
- Each condition's cost averted is at most its COI + 1.
- The pooled cost averted is at most the naive figure + 1.
- The statin cross-validation ICER is None or lies in [0, 150,000].
- At least 75% of parameters are sourced.

**Worked example:** the statin cross-validation is the Markov example above. It is dominant, so ICER = None and the check passes.

**Outputs:** `validation[]`. The CHEERS answers, item 15 (currency, price date and conversion) among them, are read from the payload by `report/economic_cheers.py`.

---

<a id="a012"></a>
## A2. The decision layer (`econ/methods/decision.py`)

<a id="a013"></a>
### Expected value of perfect information (EVPI) and its population scaling

**Decision and comparator.** Act on the findings versus do not act. The comparator's net benefit is 0 in every draw.

**Where:** `econ/methods/decision.py` (`evpi`, `_inmb_draws`, `population_evpi`). Production module. Called by `analyze_decision_layer` (below) and by `econ/methods/hema.py` (`population_scale`).

$$
\text{EVPI} = \frac1K\sum_k\max(0,\ \text{INMB}_k) - \max\Big(0,\ \frac1K\sum_k \text{INMB}_k\Big),\qquad \text{INMB}_k = \lambda\,\Delta Q_k-\Delta C_k
$$

The draws are the PSA's own `_draws` when they are passed (`basis` "psa_draws"), else an independent sample.

$$
\text{population EVPI} = \text{EVPI}\cdot\frac{N}{Y}\cdot\sum_{t=0}^{Y-1}(1+r)^{-t}
$$

| Symbol | Value | Source |
|---|---|---|
| $N$ population | 1,000,000 (stated input) | literal default |
| $Y$ years | 10 | literal default |

**Worked example:** Draws (ΔC, ΔQ) = (100, 0.002), (−50, 0.001), (300, 0.001), (0, 0) give INMB = 100, 150, −200, 0.

- EVPI = (100+150+0+0)/4 − max(0, 50/4) = 62.5 − 12.5 = 50. The code returns 50.0.
- Population EVPI of \$10 per person = 10 × 100,000 × 8.786109 = 8,786,109. The code returns 8,786,109.

**Match.**

**Outputs:** `decision.evpi`, `decision.population_evpi`. Not in a total.

<a id="a014"></a>
### Expected value of partial perfect information (EVPPI)

**Decision and comparator.** As for EVPI, for one parameter at a time.

**Where:** `econ/methods/decision.py` (`evppi`). Production module. Called by `analyze_decision_layer`.

$$
\text{EVPPI}_\theta = \frac1J\sum_j\max\big(0,\ \bar m_j\big)-\max\Big(0,\ \frac1J\sum_j\bar m_j\Big),\qquad \bar m_j = \frac1{n_{in}}\sum_{i}\text{INMB}(\theta=\phi_j,\ \text{rest drawn})
$$

The grand mean is taken from the same conditional means, so EVPPI ≤ EVPI by construction. The defaults are $J=150$ and $n_{in}=50$; `analyze_decision_layer` uses 90×30 (or 25×12 when `fast`).

**Worked example:** not reproduced (two-level Monte Carlo).

**Outputs:** `decision.evppi[]` with `share_of_evpi`. Not in a total.

<a id="a015"></a>
### Break-even value of one parameter

**Decision and comparator.** The pooled decision. The question is where along a parameter's range the INMB crosses zero.

**Where:** `econ/methods/decision.py` (`breakeven`). Production module. Called by `analyze_decision_layer`.

The grid is $x_i = L + (U-L)\,i/n$ for $i = 0..n$. With $L$ and $U$ the registered low and high (else ${0.1\mu}$ and ${3\mu}$), the crossing is the linear interpolation between the first pair of grid points whose INMB straddles zero:

$$
x^* = x_0 + (x_1-x_0)\frac{-y_0}{y_1-y_0}
$$

**Worked example:** the two-finding CAD pool ($T$ = 100), with `coi_mace` over its registered range 40,000–150,000.

- Hand: at 40,000, CA = 0.03425 × 40,000 × 0.6 × 0.862609 = 709.06, so INMB = 4,431.65 + 709.06 − 350 = **4,790.71** > 0. The INMB rises with the COI, so it never crosses zero.
- Code: range [40,000, 150,000], base INMB 5,588, `breakeven_value` None, `crosses_within_range` False.
- The same holds for `qaly_loss_mace` (0.5–4.0) and `marginal_cost_fraction` (0.4–0.8).

**Match.**

**Outputs:** `decision.breakeven[]` (`breakeven_value`, `crosses_within_range`, `margin`).

<a id="a016"></a>
### Efficiency frontier with extended dominance (decision layer)

**Decision and comparator.** Several mutually exclusive strategies, each with an absolute cost and QALY.

**Where:** `econ/methods/decision.py` (`efficiency_frontier`). Production. Called by `econ/voi/value_of_information.py` (its strategy arms). The cohort simulator uses the separate `frontier.py` version.

The procedure has four steps:

1. Sort by cost, breaking ties by higher QALY.
2. A strategy is *dominated* if another costs no more and gains no fewer QALYs, with one strict.
3. Repeatedly mark *extendedly dominated* the first surviving strategy whose ICER against its predecessor exceeds the next one's.
4. Compute ICERs along the survivors. The recommended strategy is $\arg\max(\lambda Q - C)$.

**Worked example:** Four strategies: no test (0, 20.00), chip (200, 20.06), panel (900, 20.09), WGS (600, 20.12).

- The panel is dominated by WGS (more cost, fewer QALYs).
- ICER chip versus none = 200/0.06 = 3,333; WGS versus chip = 400/0.06 = 6,667.
- WGS is recommended.

The code returns the same statuses, ICERs 3,333 and 6,667, and the same recommendation. **Match.**

**Outputs:** `strategies[]` with `status`, `icer` and `inmb`; `recommended`.

<a id="a017"></a>
### Subgroups by age and sex

**Decision and comparator.** The Markov "act on findings" decision for one condition, repeated for six ages × two sexes.

**Where:** `econ/methods/decision.py` (`subgroup_analysis`). Production module. Called by `analyze_decision_layer`.

Each cell is `engine.incremental_analysis(start_age, annual_incidence, coi_key, rrr, sex)`, using the sex-specific life-table column.

| Symbol | Value | Tier | Source |
|---|---|---|---|
| `actionable_rrr` | 0.30 (0.05–0.55) | assumption | — |
| `subgroup_annual_incidence` | 0.01 | assumption | — |
| ages | 30, 40, 50, 60, 70, 80 | literal | — |

**Worked example:** each cell is the Markov example's arithmetic; the age-50 "Total" cell was reproduced above.

**Outputs:** `decision.subgroups` (`rows[]`, `best`, `worst`, `spread`), labeled `illustrative`.

<a id="a018"></a>
### Distributional cost-effectiveness (Atkinson equally distributed equivalent)

**Decision and comparator.** Whether the health gains narrow or widen inequality across groups.

**Where:** `econ/methods/decision.py` (`distributional_cea`). Production module. Called by `analyze_decision_layer`.

$$
\text{EDE}(x) = \Big(\frac1n\sum_g x_g^{\,1-\varepsilon}\Big)^{1/(1-\varepsilon)}\ \ (\varepsilon\ne1),\qquad \text{EDE}=\exp\Big(\frac1n\sum\ln x_g\Big)\ \ (\varepsilon=1)
$$

$$
\text{Gini} = \frac{2\sum_i i\,x_{(i)}}{n\sum x} - \frac{n+1}{n}
$$

`analyze_decision_layer` sets each age group's baseline QALY to $\max(0.5,\ 0.2\,(100-\text{age}))$, a literal, and each group's gain to its female subgroup ΔQ.

| Symbol | Value | Tier | Source |
|---|---|---|---|
| $\varepsilon$ `inequality_aversion` | 11 (0–30) | assumption | — |

**Worked example:** Baselines 12, 8, 4 with $\varepsilon$ = 11 give EDE = ((12⁻¹⁰ + 8⁻¹⁰ + 4⁻¹⁰)/3)^(−1/10) = 4.46405. The code returns 4.464.

After gains of 0.02, 0.03 and 0.01, the code returns EDE 4.4752, a Gini that falls from 0.2222 to 0.2219, and `reduces_inequality` True. **Match.**

**Outputs:** `decision.distributional`. This is a second, different distributional method from `econ/methods/frontier.py` (`distributional_cea`).

<a id="a019"></a>
### The decision-layer orchestrator

**Where:** `econ/methods/decision.py` (`analyze_decision_layer`). Production. Called by `econ/voi/value_of_information.py`. It runs, in order:

1. EVPI, using the PSA draws when given;
2. population EVPI;
3. EVPPI on the tornado's top four or six parameters, defaulting to `actionable_rrr` and `baseline_event_probability`;
4. break-even on four parameters;
5. subgroups for the person's highest-INMB condition;
6. budget impact, with the per-person cost = test + pooled intervention cost;
7. the distributional analysis.

No equation of its own.

<a id="a020"></a>
### Prospective value of sequencing over an array

**Decision and comparator.** Buy 30x WGS versus keep a genotyping array, before testing.

**Where:** `econ/methods/decision.py` (`wgs_marginal_value`). Production module. Called by `econ/voi/value_of_information.py`.

$$
v_f = p\,\rho\,\text{COI}_g\,m\,d_{30} + p\,\rho\,L_g\,\lambda\,d_{30} - I_{mono},\qquad p=\text{pen}_{BRCA2}\times s,\ \ d_{30}=(1+r)^{-15}
$$

$$
y = Y_{acmg}(1-\kappa),\qquad G = y\max(0,v_f) + V_{pgx}(1-c_{pgx}),\qquad \text{net} = G-(C_{wgs}-C_{chip}),\qquad NNS = 1/y
$$

Two parts of the formula are literals in the function: $\rho$ = 0.45 and the 30-year horizon. The rest are registry parameters:

| Symbol | Value | Tier | Source |
|---|---|---|---|
| `brca2_penetrance_population` | 0.69 | published | Kuchenbaecker 2017, [PMID 28632866](../SOURCES.md#pmid-28632866): the printed breast-cancer risk to age 80 (95% CI 61 to 77); clinic-ascertained and not corrected, so $s$ is applied to it (A23, 2026-11-24: it was 0.55) |
| $s$ `ascertainment_shrinkage` | 0.6 | derived | Wright 2019, [PMID 30665703](../SOURCES.md#pmid-30665703) |
| $\rho$ | 0.45 | literal | — |
| `coi_pathogenic_generic` | 100,000 | derived | Miller 2023, [PMID 37347242](../SOURCES.md#pmid-37347242) |
| $L_g$ `qaly_loss_pathogenic_generic` | 2.2 | derived | Sullivan 2006 (DOI) |
| `intervention_cost_monogenic` | 1,500 | assumption | — |
| $Y_{acmg}$ `wgs_yield_acmg_secondary` | 0.02 | derived | Grzymski 2020, [PMID 33020650](../SOURCES.md#pmid-33020650) |
| $\kappa$ `chip_detection_share_monogenic` | 0.10 | derived | FDA 2018 press release |
| $V_{pgx}$ `pgx_value_per_person` | 250 | assumption (not sampled) | — |
| $c_{pgx}$ `chip_pgx_coverage` | 0.85 | assumption | — |
| $C_{wgs}$, $C_{chip}$ | 599, 100 | derived | retail list prices |

**Worked example:** The registry defaults give:

- $p$ = 0.33;
- $v_f$ = 0.33 × 0.45 × 60,000 × 0.641862 + 0.33 × 0.45 × 2.2 × 10⁵ × 0.641862 − 1,500 = 25,188.62;
- $y$ = 0.018;
- $G$ = 0.018 × 25,188.62 + 250 × 0.15 = 490.90;
- net = 490.90 − 499 = −8.10;
- NNS = 55.6.

The code returns 25,189, 0.018, 491, −8 and 56. **Match.**

*Since this example was written the registered penetrance has become 0.69 (A23, 2026-11-24: the figure its source prints; it was 0.55), so $p$ = 0.69 × 0.6 = 0.414, and D-038 has moved every dollar to 2026. The arithmetic above is the example at the documented commit, not today's figures.*

**Outputs:** `wgs_decision` (`net_expected_value`, `worth_it`, `number_needed_to_sequence`, the realized/prospective basis). Not in a total.

---

<a id="a021"></a>
## A3. The legacy Markov model and budget impact (`econ/methods/markov.py`)

<a id="a022"></a>
### Gompertz three-state Markov: `run_markov` and `markov_cost_effectiveness`

**Decision and comparator.** Genomic-guided prevention (RRR on Well → Disease, annual intervention cost while well) versus standard care.

**Where:** `econ/methods/markov.py` (`run_markov`, `markov_cost_effectiveness`, `build_transition_matrix`, `rate_to_prob`, `_gompertz_mortality`, `validate_markov`). Production. Capability `markov_cohort_model` = **ACTIVE_UNDECLARED**. Called by `econ/voi/value_of_information.py` and by `econ/methods/frontier.py` (`_lynch_icer`).

All three probabilities use the rate-to-probability conversion $p = 1-e^{-r}$:

- $p_{WD} = 1-e^{-\text{inc}(1-\text{rrr})}$, with $\text{rrr}$ = 0 for standard care;
- $p_{bg} = 1-\exp(-a\,e^{b\max(0,\ x-20)})$, the Gompertz background mortality;
- $p_{ex}=1-e^{-0.035}$, the excess mortality.

$$
P = \begin{pmatrix}1-p_{WD}-p_{bg} & p_{WD} & p_{bg}\\ 0 & 1-\min(1,p_{bg}+p_{ex}) & \min(1,p_{bg}+p_{ex})\\0&0&1\end{pmatrix}
$$

$p_{WD}$ and $p_{bg}$ are scaled down proportionally if their sum exceeds 1.

The payoffs are valued on start-of-cycle occupancy:

$$
c_t = W_t(c_W + I\cdot\mathbb 1_{guided}) + D_t\,c_D,\qquad q_t = W_t u_W + D_t u_D
$$

Each is weighted by $w_t$ = 0.5 at $t=0$ and $t=$ cycles−1 (else 1) and discounted by $(1.03)^{-t}$. Then:

$$
\Delta C = C_{gg}-C_{sc},\qquad \Delta Q = Q_{gg}-Q_{sc},\qquad NMB = \lambda\Delta Q-\Delta C
$$

The ICER is suppressed in the dominance quadrants.

| Symbol | Default | Status |
|---|---|---|
| start age, cycles | 40, 45 | function default |
| inc, rrr | 0.010, 0.30 | function default |
| $I$, $c_D$ | 250, 12,000 per year | function default |
| $u_W$, $u_D$ | 0.90, 0.68 | function default |
| excess mortality rate | 0.035 per year | function default (unregistered) |
| Gompertz $a$, $b$ | 1e−4, 0.085, anchored at age 20 | function default (unregistered) |
| `DISCOUNT_RATE` | 0.03 | module constant |
| $\lambda$ | 100,000 | function default |

**Worked example:** An independent loop at the defaults gives ΔC = −2,573.11, ΔQ = 0.42505 and, at the registry's $118,891.36 per QALY (2026 dollars), NMB = 53,107.93, dominant. The code returns −2,573.11, 0.4251, 53,107.93, ICER None, "dominant (cheaper and more effective)" (pinned in `tests/unit/test_model_arithmetic_a8.py`). **Match.** (At the former $100,000 the NMB was 45,078.15.)

**Outputs:** `markov` block (`incremental_cost`, `incremental_qaly`, `nmb_at_wtp`, `verdict`, and `life_years_evidence_qualified` False with `LEGACY_LY_CAVEAT`). Not in a total.

<a id="a023"></a>
### Budget impact (ISPOR convention)

**Decision and comparator.** A plan adopts genomic testing versus not, year by year, undiscounted.

**Where:** `econ/methods/markov.py` (`budget_impact`). It is also reached through `econ/methods/decision.py` (`budget_impact`), which forwards `per_person_offset`. Production; included in capability `markov_cohort_model` ACTIVE_UNDECLARED. Called by `econ/voi/value_of_information.py`.

For year $y$ with uptake $U_y$:

$$
\text{tested}_y = E(U_y-U_{y-1}),\qquad A_y = E\,U_y\,\phi
$$

$$
\text{net}_y = \text{tested}_y\,T + A_y\,I - A_y\,O\min\big(1,\ (y-1)/2\big),\qquad \text{PMPM}_y = \text{net}_y/(12M)
$$

where $E = M\epsilon$.

| Symbol | Value | Tier | Source |
|---|---|---|---|
| $M$ members | 1,000,000 | default | — |
| $\epsilon$ eligible fraction | 0.08 | default | — |
| $U$ uptake | 0.05, 0.12, 0.20, 0.28, 0.35 | default | — |
| $\phi$ actionable fraction | 0.20 | default | — |
| $T$ test | 599, the registry's `cost_wgs` (the decision layer passes test + pooled intervention cost) | registry | — |
| $I$ annual intervention | 250 | default | — |
| $O$ `bia_annual_offset_per_actionable` | 900 | assumption (not sampled) | — |

**Worked example:** Year 1: tested = 80,000 × 0.05 = 4,000; $A$ = 800; net = 4,000 × 599 + 800 × 250 − 0 = 2,596,000; PMPM = 2,596,000 / 12,000,000 = 0.2163.

The code returns year 1 as above and the five-year series 2,596,000; 2,970,400; 1,753,600; 921,600; −285,600 (pinned in `tests/unit/test_model_arithmetic_a8.py`). **Match** for year 1, by hand. (With the former $300 default the hand series was 1,400,000; 1,296,000; −160,000; −992,000; −1,960,000.)

**Outputs:** `budget_impact` (`rows[]`, `maximum_budget_burden_*`, `year5_*`, `cumulative_net`, `becomes_cost_saving`).

---

<a id="a024"></a>
## A4. Risk, horizon and input preparation

<a id="a025"></a>
### Pooled Cohort Equations (10-year hard ASCVD risk)

**Decision and comparator.** No decision. This is a risk equation used to gate the CAD polygenic decision.

**Where:** `econ/methods/pce.py` (`risk`, `risk_interval`, `in_domain`, `_P`). Production module. Called by `econ/totals/modeled_total.py` (`cad_statin_gate`).

$$
\text{risk} = 1 - S_{10}^{\exp(s-\bar s)},
$$

$$
s = \beta_1\ln A+\beta_2(\ln A)^2+\beta_3\ln TC+\beta_4\ln A\ln TC+\beta_5\ln HDL+\beta_6\ln A\ln HDL+\beta_7\ln SBP+\beta_8\ln A\ln SBP+\beta_9 S+\beta_{10}\ln A\,S+\beta_{11}D
$$

The SBP terms use the treated or untreated coefficients. `risk_interval` evaluates every combination of the unknown binary inputs (race set, treated BP, smoking, diabetes) and returns [min, max]. It refuses outside the domain: age 40–79, TC 130–320, HDL 20–100, SBP 90–200.

| Symbol | Value | Source |
|---|---|---|
| coefficients, $S_{10}$, $\bar s$ by sex × race | `_P` (e.g. white female $S_{10}$ 0.9665, $\bar s$ −29.18) | Goff 2013, [PMID 24222018](../SOURCES.md#pmid-24222018), Table A |

**Worked example:** The guideline case: 55 years, TC 213, HDL 50, SBP 120 untreated, non-smoker, no diabetes.

- For a white woman, $s$ = −29.6767 and risk = 1 − 0.9665^exp(−0.4967) = 2.052%. The code returns 2.05%.
- The other three cells in the code are 3.03% (Black female), 5.38% (white male) and 6.07% (Black male).

The module's docstring prints the guideline's 2.1, 3.0, 5.3 and 6.1. Hand and code agree exactly. The white-male figure is 0.08 points from the printed 5.3.

**Outputs:** `cad_statin_gate` (`state`, `low`, `high`), which reaches the CAD decision row's inputs.

<a id="a026"></a>
### Converting a quoted lifetime penetrance to the model horizon

**Decision and comparator.** No decision. The question is how many events a quoted cumulative risk places inside a priced window.

**Where:** `econ/methods/penetrance_horizon.py` (`to_horizon`, `quoted_penetrance`, `PENETRANCE_WINDOWS`, `CURVES`, `QUOTED`, `QUOTE_IS_UNASCERTAINED`, `ONSET_AGE` = 20). Production. Called by `econ/methods/pool_inputs.py` (`prepare`) and `econ/totals/health_economics.py` (`_clinical_variant_findings`).

The quoted risk $p_q$ to age $A$ is spread over a cumulative-hazard curve. $H(x)$ is piecewise linear between the printed points (PALB2: 14% by 50, 35% by 70), or linear from 20 to $A$ when only the quote age is printed. It is scaled by $k=-\ln(1-p_q)/H(A)$:

$$
p_T = 1-\exp\big(-[H(\min(a+T, A)) - H(a)]\big)
$$

$H$ is clamped to $[20, A]$. With only the quote age, this reduces to $p_T = 1-(1-p_q)^{(\min(a+T,A)-\max(a,20))/(A-20)}$.

The function returns `None` with a reason in three cases: no verified window (LDLR, APOB and PCSK9 have `to_age=None`), no observed age, or an age at or past $A$.

| Gene | Quote | To age | Source |
|---|---|---|---|
| MLH1 | M 0.52, F 0.41 | 70 | PLSD (Dominguez-Valentin) |
| MSH2 | M 0.50, F 0.39 | 70 | PLSD |
| MSH6 | M 0.13, F 0.17 | 70 | PLSD |
| PMS2 | M 0.11, F 0.08 | 70 | PLSD |
| PALB2 | F 0.33 (already unascertained) | 70 | Antoniou 2014, [PMID 25099575](../SOURCES.md#pmid-25099575) |
| BRCA1 / BRCA2 | F 0.72 / 0.69 (breast only) | 80 | Kuchenbaecker 2017, [PMID 28632866](../SOURCES.md#pmid-28632866) |

**Worked example:**

- **MLH1, man of 40, 10 years.** ${1-0.48^{10/50} = 0.136528}$. The code returns 0.136528.
- **PALB2, woman of 40, 10 years.** $k = \ln(0.67)/\ln(0.65) = 0.92965$; $H(40) = k\cdot0.15082\cdot(20/30)$; $H(50) = k\cdot0.15082$; $p = 0.045662$. The code returns 0.045662.

**Match.**

**Outputs:** `p_event` and `penetrance_note` on prepared disease rows.

<a id="a027"></a>
### Pool-input preparation and the in-window protocol cost

**Decision and comparator.** Which disease rows may be priced for this person, at what window risk and what cost of acting.

**Where:** `econ/methods/pool_inputs.py` (`prepare`, `refusal_reason`, `protocol_span`, `window_cost`, `NATURAL_HISTORY_OWNED`). Production. Called by `econ/totals/modeled_total.py` (`_build`) and `econ/totals/health_economics.py` (`_clinical_variant_findings`).

**Refusals.** A row is refused in any of these cases:

- a man in a BreastOvarian pool;
- sex unobserved for a female pool;
- a gene owned by a natural-history pathway (PALB2);
- no verified window;
- no observed age;
- an age at or past the quote age.

**The window risk.** The penetrance $p_0$ for the person's sex is read from the per-gene table (`econ/parameters/penetrance_table.py`; A18, 2026-11-24). An estimate on a basis that already allows for how carriers were found is used as published; a gene with no tabled estimate gets the registered `ascertainment_shrinkage` multiplier on the anchor's literature figure. (Until A18 the quoted figure was corrected by a constant of the VOI posterior, for every gene, from no source.) The window is $[a_0', a_1'] = [\max(a, s_0),\ \min(a+H, s_1)]$, where $(s_0, s_1)$ is the protocol span (Lynch: start age to 200; BRCA1/2 and PALB2: 30 to 50). Then:

$$
p_{event} = \frac{p_T(p_0;\ a_0'\to a_1')}{(1+r)^{a_0'-a}}
$$

**The cost of acting** is the discounted scheduled protocol inside $[a, a+H)$, scaled by the draw of `intervention_cost_standard` over its base:

$$
C_{win} = \frac{v(k)}{v_0(k)}\sum_{a\le t<a+H}\frac{u_t}{(1+r)^{t-a}}
$$

The units $u_t$ are:

- **Lynch genes:** colonoscopy with polypectomy every `interval_years` from `start_age`, at the 2019 Medicare rate from `econ/pathways/cancer/lynch_surveillance.py`.
- **BRCA1/2 and PALB2:** annual MRI 30–49 plus mammography 40–69 at CMS 2024 office rates.

**Worked example:** a BRCA2 row for a woman of 35, horizon 10.

- The tabled BRCA2 estimate is 0.76 (breast or ovarian cancer to age 80 in carriers found irrespective of family history, Gabai-Kapara 2014), used as published: $p_0$ = 0.76. (Before A18 the quoted 0.69 was corrected to 0.471 and this example read 0.100690.)
- The window is [max(35, 30), min(45, 50)] = [35, 45].
- $p_T = 1-(1-0.76)^{10/60}$ = **0.211681**, with no discount because the window starts at the person's age.
- The cost of acting is MRI 203.46 × 10 years (35–44) plus mammography 92.58 × 5 years (40–44), discounted from 35: **2,164.33**.
- Code: `p_event` 0.211681 and `intervention` 2,164.33.

**Match.**

A Lynch row (MLH1, man of 40) is *refused* by `refusal_reason`, because the gene is owned by the per-carrier lifetime model. The Lynch branch of `window_cost` is therefore never reached through `prepare` (see the checklist).

**Outputs:** prepared `coi` rows with `p_event`, `intervention`, `intervention_basis` and `penetrance_note`, plus `excluded` reasons. The rows enter the `conditions` pools.

<a id="a028"></a>
### Survival evidence registry and the mortality-input contract

**Decision and comparator.** No decision. This is the gate a life-year claim must pass.

**Where:** `econ/methods/survival_evidence.py` (`SurvivalParam`, `evaluate_dly_readiness`, `require_ready`, `registered_mortality`, `synthetic_mortality`, `LEGACY_DEFAULT_MORTALITY`, `TIERS`, `MortalityInput`). Production. Called by `econ/methods/engine.py` (`run_markov`).

A pathway is READY_FOR_DLY only when all five required concepts are registered: baseline all-cause mortality, event incidence, penetrance, post-event mortality, and intervention effect on mortality. It may compute a ΔLY only if none of them is assumption-tier. `registered_mortality` returns the first of excess, post-event or disease-specific mortality, which must be published or derived. `MortalityInput.evidence_qualified` is true only for tiers in {published, derived}. The `synthetic` and `legacy_default` tiers (the 1.5) can never qualify.

**Worked example:** none (gate logic). At this commit no pathway is registered as ready, so every engine life-year carries `life_years_evidence_qualified` False.

**Outputs:** `mortality_input`, `life_years_basis` and `life_years_caveat` on Markov results.

<a id="a029"></a>
### Intervention-effect gate

**Decision and comparator.** Whether a registered RRR may publish a number: the gate requires a guided-versus-usual-care effect on the modeled event.

**Where:** `econ/methods/intervention_effect.py` (`EFFECTS`, `EffectEvidence.gate`, `effective_rrr`, `gate_for`, `may_publish`, `audit`). Production. Called by `econ/research/conditional_pgx_model.py` (`_effect_status`, `build`).

The gate is checked in this order:

1. NOT_MEASURED gives EFFECT_NOT_ESTABLISHED.
2. A genotype relative risk, a surrogate endpoint or a prescribing outcome gives EFFECT_WRONG_OUTCOME.
3. Drug versus placebo gives EFFECT_WRONG_COMPARATOR.
4. A result that is not significant gives EFFECT_NOT_SIGNIFICANT.
5. An established outcome different from the monetized one gives EFFECT_WRONG_OUTCOME.
6. Otherwise, SUPPORTED.

`effective_rrr` returns the *published* RRR, never the registry's round number.

| Pathway | Registered | Published | Gate |
|---|---|---|---|
| abacavir | 0.95 | 1.0 (per patient screened) | SUPPORTED ([PMID 18256392](../SOURCES.md#pmid-18256392)) |
| thiopurines (TPMT) | 0.70 | 0.89 (per identified carrier) | SUPPORTED ([PMID 26072396](../SOURCES.md#pmid-26072396)) |
| clopidogrel | 0.50 | — | EFFECT_NOT_SIGNIFICANT ([PMID 32840598](../SOURCES.md#pmid-32840598)) |
| warfarin dosing | 0.60 | — | EFFECT_WRONG_OUTCOME ([PMID 28973620](../SOURCES.md#pmid-28973620)) |
| simvastatin myopathy | 0.50 | — | EFFECT_NOT_ESTABLISHED ([PMID 33270123](../SOURCES.md#pmid-33270123)) |
| tacrolimus | 0.55 | — | EFFECT_NOT_ESTABLISHED ([PMID 26714287](../SOURCES.md#pmid-26714287)) |
| NUDT15 | 0.70 | — | EFFECT_WRONG_OUTCOME ([PMID 40548539](../SOURCES.md#pmid-40548539)) |

**Worked example:** `audit()` returns 7 pathways reviewed, 2 supported and 5 unsupported. The table above is the code's own output. **Match.**

**Outputs:** effect gates on the conditional PGx model. The `registered_rrr` column is stale against `PGX_ECONOMICS` (see the checklist).

<a id="a030"></a>
### Incremental genomic value given what the labs would find

**Decision and comparator.** Genome-led management versus the realistic non-genomic route that might find the same thing.

**Where:** `econ/methods/incremental_information.py` (`IncrementalAttribution.genomic_incremental_nmb`, `attribution_totals`, `IncrementalInformationRole`, `AttributionFactor`). Module PROD_IMPORTED. Imported by `econ/qualification/gateway.py`, whose `canonical_econ_pathway_compute` capability is **DEAD**, and by `econ/research/lipid_pathways.py` and `econ/pathways/iron/hfe_iron_pathways.py` for the role enum. No production computation of the NMB was found.

$$
\text{NMB}_G = \text{NMB}_{total}\,(1-p_{cf})\prod_f s_f
$$

This is defined only when the role carries genomic value, the total is modeled, and $p_{cf}$ is quantified *and* sourced. Otherwise it is `None`, never the total. `attribution_totals` reports the total and the incremental figure separately, with no combined key.

**Worked example:** Total 1,000, $p_{cf}$ = 0.3 (sourced), one factor 0.5: 1,000 × 0.7 × 0.5 = 350. The code returns 350.0. **Match.**

**Outputs:** `genomic_incremental_nmb`, `unresolved_reason`.

<a id="a031"></a>
### Row-level uncertainty for the modeled total

**Decision and comparator.** Each priced modeled-total row, with the ranges its source prints.

**Where:** `econ/methods/modeled_uncertainty.py` (`summarize`, `RANGES`, `_value`, `_tri_ppf`, `_draw`, `_lynch_spec`, `_lynch_nmb`, `_tornado`). Production. Called by `econ/totals/modeled_total.py` (`_build`).

For each ranged row with published value $v$:

$$
x = v\cdot\frac{V(q,c)}{V(q_0,c_0)},\qquad V(q,c) = q\lambda - c\,f
$$

The terms:

- $f$ is the row's own medical-care index input.
- $q$ and $c$ are drawn from triangular(low, point, high), independently. Clopidogrel shares one quantile for both.
- For `ryr1_anesthesia` and `carbamazepine_b1502`, $q$ is a multiplier on the point ΔQ.
- The Lynch lifetime rows are instead re-run through their own model, with three triangular parameters: the hazard ratio, the cost of illness and $m$.

Unranged rows are held at their point and listed. The intervals:

- **Tier sums:** 5%, 50% and 95%, with the test cost subtracted from the evidence draws when charged.
- **Per row:** the 5–95% interval, a CEAC on a \$0–200,000 grid in \$10,000 steps, and a two-bar tornado.

There are 2,000 draws with seed 20260926. A tier whose sum the additivity guard refused gets `None`.

**Worked example:** not reproduced (Monte Carlo). For the end-to-end example the code returns an evidence interval of p05 −3.98 to p95 40.94 around 18.34, with $P(>0)$ = 0.90.

**Outputs:** `uncertainty` (`evidence`, `research`, `p_evidence_positive`, `rows`, `unranged_rows`).

<a id="a032"></a>
### Exposure semantics and the ten-year prescription probabilities

**Decision and comparator.** None. This is a registry of what each $p_{rx}$ means and of the proposed ten-year values.

**Where:** `econ/methods/exposure_semantics.py` (`PROPOSED_TEN_YEAR_P_RX`, `PRX_SEMANTICS`, `UTILIZATION`, `ANCHORS`, `registered_over_annual`). Production. Called by `econ/totals/projected_value.py` (`_population_projection`, `entry_for`).

| Pathway | Proposed ten-year $p_{rx}$ |
|---|---|
| warfarin_dosing | 0.015 |
| clopidogrel | 0.02 |
| codeine_antidepressant_metabolism | 0.20 |
| tacrolimus_dosing | 0.003 |
| thiopurines_azathioprine_6_mercaptopurine | 0.006 |
| simvastatin_myopathy_avoidance | 0.04 |
| irinotecan_dosing | 0.0015 |
| abacavir | 0.0004 |
| fluoropyrimidine_toxicity | 0.005 |

`registered_over_annual(drug)` = registered $p_{rx}$ / annual US use prevalence. For example, clopidogrel is 0.10 / 0.0137.

**Worked example:** none (lookups).

**Outputs:** projected values (A9) only.

<a id="a033"></a>
### Expression state, uncertainty register (support code, no equation)

- `econ/methods/expression_state.py` (`resolve_expression`, `HFE_SPEC`) places a genotype on a ladder: not applicable, genotype only (unresolved), biochemical expression, organ involvement. A missing marker is never read as normal. No arithmetic. It is iron-pathway support, documented by the iron drafter.
- `econ/methods/uncertainty_register.py` (`load`, `validate`, `scenarios`, `correlation_groups`, `complete`, `outside_psa`) validates `data/econ/uncertainty_register.json` and lists which uncertainties are outside the PSA. No arithmetic.

---

<a id="a034"></a>
## A5. HTA frontier, HEMA outputs and the cohort simulator

<a id="a035"></a>
### Value-based price

**Decision and comparator.** The test price at which acting is exactly cost-effective.

**Where:** `econ/methods/frontier.py` (`value_based_price`). Production module. No `econ/` call site was found.

$$
\text{VBP} = \Delta Q\,\lambda + \text{cost offset},
$$

It is also reported at 50k, 100k and 150k.

**Worked example:** ΔQ 0.12, offset 800 gives 0.12 × 118,891.36 + 800 = 15,066.96 at the registry's 2026 threshold. The code returns 15,067 (pinned in `tests/unit/test_model_arithmetic_a8.py`). **Match.** (At the former $100,000 it was 12,800.)

<a id="a036"></a>
### Cost-effectiveness frontier (HTA version) and its probabilistic frontier

**Where:** `econ/methods/frontier.py` (`cost_effectiveness_frontier`, `frontier_psa`). Production module. Called by `econ/methods/cohort_simulator.py` (`personalize_for_report`).

The frontier uses the same dominance and extended-dominance rules as the decision-layer version. The difference is in the recommendation: the most effective strategy whose ICER against the previous one is at most $\lambda$.

`frontier_psa` draws, per strategy:

- a shared baseline $\mathcal N(Q_0, 0.04)$;
- the strategy's increment, $\mathcal N(\Delta Q_s, \text{qaly\_sd})$;
- a cost from a gamma with mean $C_s$ and SD ${0.3C_s+25}$.

It then reports $P(\arg\max_s(\lambda Q_s - C_s))$ across a WTP grid, using 4,000 draws (3,000 from `personalize_for_report`).

**Worked example:** The default illustrative four strategies give the frontier None → chip (ICER 3,333) → WGS (6,667), with the panel ruled out and WGS recommended. The code returns the same, with `illustrative` True. **Match.**

<a id="a037"></a>
### Distributional analysis (power-law weights) and portability gap

**Where:** `econ/methods/frontier.py` (`distributional_cea`). Production module. No `econ/` call site was found. This is a different method from the Atkinson EDE in `decision.py`.

$$
w_g = (\bar h/h_g)^{\varepsilon}\ \ (\varepsilon = 2\text{ default}),\qquad \text{weighted} = \sum_g s_g\,\Delta Q_g\,w_g
$$

$$
\text{gap cost} = \sum_g (\max\Delta Q-\Delta Q_g)\,s_g\,\lambda
$$

**Worked example:** the illustrative defaults: five ancestry groups with shares 0.62 / 0.15 / 0.12 / 0.06 / 0.05 and gains 0.12 / 0.066 / 0.03 / 0.06 / 0.078.

- Hand, unweighted: 0.0744 + 0.0099 + 0.0036 + 0.0036 + 0.0039 = **0.0954**.
- Hand, weighted, with the code's own weights (0.965, 1.024, 1.089, 0.937, 0.994): **0.0931**.
- Hand, gap ratio: 0.12/0.03 = **4.0**.
- Code: 0.0954, 0.0931 (ratio 0.976), 4.0.

**Match.**

<a id="a038"></a>
### Face-validity checks against published ICERs

**Where:** `econ/methods/frontier.py` (`validate_against_published`, `_pgx_icer`, `_lynch_icer`). Production module. No `econ/` call site was found.

$$
\text{averted} = p\,\rho\,\phi,\qquad \Delta C = T + C_{add} - \text{averted}\cdot C_{ev},\qquad \Delta Q = \text{averted}\cdot q_{ev}
$$

A case is scorable only if the paper prints a ratio in cost per QALY. It passes if the direction agrees and the ratio of ICERs is between 0.2 and 5, and it is within tolerance if $|\text{ICER}-\text{published}|/\text{published}$ ≤ the case's tolerance.

**Worked example:** the CYP2C19 case: $T$ 100, $p$ 0.13, $\rho$ 0.25, $\phi$ 0.30, event 30,000, $q$ 3.0, added cost 900. ICER = (1,000 − 292.5)/0.02925 = 24,188. The code returns 24,188. **Match.** The published anchor is 30,200, a ratio of 0.80.

<a id="a039"></a>
### HEMA uncertainty outputs from one set of PSA draws

**Decision and comparator.** Testing (and acting) versus no testing.

**Where:** `econ/methods/hema.py` (`at_threshold`, `stability`, `deterministic_comparison`, `value_based_test_price`, `population_scale`, `summarize`, `scenario_summary`, `price_range`, `cost_components`, `model_average`, `model_comparisons`). Production module. Called by `econ/voi/value_of_information.py`.

At threshold $w$:

$$
\text{INMB}_k = w\Delta Q_k-\Delta C_k,\qquad B = \overline{\max(0,\text{INMB})}
$$

$$
L_{test} = B-\overline{\text{INMB}},\qquad L_{none}=B,\qquad \text{EVPI}=\min(L_{test},L_{none}),\qquad \text{INHB}=\overline{\text{INMB}}/w
$$

The other outputs:

- **Stability:** MCSE = sd/√n; stable if MCSE/|mean| < 0.05 and all 10 batches agree.
- **Value-based test price:** $\overline{w\Delta Q-(\Delta C-T)}$.
- **Cost components:** the variance share of each component is cov(component, total)/var(total).
- **Model average:** only with weights that carry a stated basis.

**Worked example:** The four draws used for EVPI give mean INMB 12.5, $L_{test}$ = 50, $L_{none}$ = 62.5, EVPI = 50 and $P$(testing best) = 0.5. The code returns these values. **Match.** The identity EVPI = min(L) equals `decision.evpi` on the same draws.

**Outputs:** the `hema` block. Not in a total.

<a id="a040"></a>
### Cohort simulator, demand curve, adoption and data-asset value

**Decision and comparator.** No individual decision. These are synthetic-market analyses built on the VOI per-finding NMB (`econ/voi/value_of_information.py` (`_finding_nmb`), documented by the VOI drafter).

**Where:** `econ/methods/cohort_simulator.py` (`simulate_cohort`, `_persona_findings`, `_score`, `segment_analysis`, `demand_curve`, `adoption_curve`, `data_asset_ltv`, `personalize_for_report`, `PREVALENCE`). Production module. No `econ/` call site was found for `personalize_for_report` or for the market functions; the module only imports VOI's `_finding_nmb`.

**Personas.** Each persona carries:

- an age from $\mathcal N(45, 13)$ clipped to [18, 80];
- an ancestry from `ANCESTRY_MIX`;
- Bernoulli findings from `PREVALENCE`: PGx 0.95, ACMG 0.030, recessive carrier 0.60, APOE ε4 0.25, PRS top decile 0.10, family history 0.30.

Each finding has fixed $p$, RRR and an annual QALY × (85 − age). The PRS finding is weighted by `PORTABILITY[ancestry]`.

**Demand curve.** The share in the money is $P(\text{value} > \text{price})$, and revenue per 1,000 is share × 1,000 × price.

**Bass adoption.**

$$
\text{new}_t = (p + q\,N_{t-1}/M)(M-N_{t-1}),
$$

with $p$ = 0.03, $q$ = 0.38, $M$ = 1,000,000 and behavioral drag 0.30.

**Data-asset value.**

$$
PV = \sum_{t=0}^{Y}\big[V_0(1+g)^t(1+r)^{-t} - \text{reanalysis}\big],
$$

with $g$ = 0.07 and $V_0$ = 4,463 by default.

**`personalize_for_report`.** This builds three strategies:

- no test at cost 0 and QALY 20;
- chip at cost 100 and QALY 20 + chip value/λ;
- WGS at cost 600 and QALY 20 + WGS value/λ.

It runs the HTA frontier and its PSA on them, the data-asset value with $V_0$ = the person's value, and a percentile against an 8,000-persona reference cohort.

**Worked example:** Bass period 1: (0.03 + 0)(1,000,000) = 30,000 new adopters. This is direct from the formula. The cohort itself is not reproduced (random draws).

**Outputs:** `personalized` panels (frontier, CEAC, LTV, percentile). The literal costs 100 and 600 duplicate the registry's `cost_chip` 100 and `cost_wgs` **599** (see the checklist).

---

<a id="a041"></a>
## A6. The modeled total: decisions (`econ/totals/modeled_total.py`)

Module PROD_IMPORTED (production). Every function in A6 and A7 is reached from `econ/voi/value_of_information.py`, which calls `modeled_total.build`.

<a id="a042"></a>
### The decision structure: value if exposed, and expected value today

**Decision and comparator.** One clinical decision a genotype changes, for an adult with no current prescription. Each decision's comparator is its source's usual-care arm.

**Where:** `econ/totals/modeled_total.py` (`Decision`, `DECISIONS`, `_per_exposed`, `_per_exposed_health`, `_exposure`, `_over_horizon`, `decision_rows`, `GENE_DECISIONS`, `DRUG_DECISION`, `routed_genes`).

The value per exposed person is computed in three steps:

$$
f = f_p(y_{cost})\ \text{if}\ \Delta C_{src}\ne0\ \text{else}\ 1,\qquad S = -\Delta C_{src}\,f\,(m\ \text{if marginal\_fraction}),
$$

$$
v = \big(\Delta Q\,\lambda + S - C_{act}\,\mathbb 1_{acting\_cost}\big)\big/\sigma\quad(\sigma = \text{carrier\_share, if set})
$$

The health terms per exposed person are $\Delta Q/\sigma$ and $(\Delta C_{src} f m' + C_{act})/\sigma$. They are published only if they reproduce $v$ to \$0.01. The cost of acting is `intervention_cost_pgx` (derived, \$100). No current decision sets `acting_cost`.

**The chance the decision arises.** There are three ways to get it:

- **Banded.** With `exposure_at`, take the band nearest the observed age (55 when no age is observed, labeled). The probability for the horizon is the printed value when its years equal $H$, else it is converted.
- **Window.** With only `exposure_window` $(p_w, w)$, the probability is converted from the window.
- **Conversion.** Both cases use the same formula:

$$
P_H = 1-(1-p_w)^{H/w}
$$

**Expected value today (10-year rows).**

$$
\text{NMB} = P_H\cdot v\cdot d\quad(d=(1+r)^{-H/2};\ d = 1\ \text{when}\ \texttt{discount\_to\_exposure}=\text{False})
$$

**Overrides, applied in the order `decision_rows` tests them:**

1. **Sex.** A one-sex decision for the other sex is dropped. For an unresolved sex it shows $v$ with no expected value.
2. **Stated start.** A decision that yields to a stated start (`dpyd_breast`) is dropped when the drug is stated at intake.
3. **Trigger drug.** A per-carrier decision with `trigger_drugs` needs a finding that names one of them.
4. **Current use.** A drug already taken is NOT CALCULATED.
5. **Planned start.** A drug planned at intake is valued with exposure 1, undiscounted: $v$, or for a QALE-scaled decision $q\lambda\,\text{QALE}(a)/\text{QALE}(a_{base}) + (v-q\lambda)$.
6. **Anesthesia.** `ryr1_anesthesia` uses a lifetime count (below).
7. **Antidepressant exposure.** These decisions need CYP2C19 among the genes, else they are NOT CALCULATED.
8. **Lifetime routes.** A decision in `_LIFETIME` is split into "next 10 years" and "after" (next entry).
9. **No sourced exposure.** A decision with no exposure source shows $v$ only. Its `nmb` is `None` when $v \ne 0$.

`_build` then removes five groups of decisions from the personal ledger:

- **Testing-strategy averages.** The `PERSON_APPLICABILITY` decisions go to `testing_strategy`, and the person's outcome becomes "no change" or "unquantified": `antidepressant_selection`, `antidepressant_long_horizon`, `warfarin`, `irinotecan`, `thiopurine`, `abacavir`.
- **Not a carrier null.** `statin_slco1b1` (`NOT_A_CARRIER_NULL`).
- **Gene outside the evidence.** Decisions whose evidence does not reach the gene: thiopurine for NUDT15 alone (`NOT_ESTABLISHED_FOR_GENE`).
- **RYR1 without a listed variant.** `ryr1_anesthesia` when no CPIC "MH associated" variant is named (`ryr1_emhg_outcome`).
- **Stated-age rows.** These are re-statused as research when the run's age is stated.

| Decision (key) | $\Delta Q$ per exposed (source unit) | $\Delta C_{src}$ | price year | $\sigma$ | $m$? | Exposure | Sources (as the code cites them) |
|---|---|---|---|---|---|---|---|
| `opioid_analgesia` | 0 (measured null) | 0 | — | — | — | 0.095 / 4 y, ages 40–64 | [PMID 41719044](../SOURCES.md#pmid-41719044), [PMID 39921243](../SOURCES.md#pmid-39921243), [PMID 27764192](../SOURCES.md#pmid-27764192) |
| `antidepressant_selection` | 0.935 − 0.925 = 0.010 | 0 | — | — | no | 0.033 / 4 y | [PMID 38364700](../SOURCES.md#pmid-38364700), [PMID 36111494](../SOURCES.md#pmid-36111494), [PMID 27764192](../SOURCES.md#pmid-27764192) |
| `antidepressant_long_horizon` | 0.381 | 0 | — | — | no | 0.033 / 4 y | [PMID 37963621](../SOURCES.md#pmid-37963621), [PMID 27764192](../SOURCES.md#pmid-27764192) |
| `tacrolimus` | 0 (measured null) | 0 | — | — | — | not sourced | [PMID 26714287](../SOURCES.md#pmid-26714287), [PMID 33751414](../SOURCES.md#pmid-33751414) |
| `naltrexone` | 0 (measured null) | 0 | — | — | — | not sourced | [PMID 25760804](../SOURCES.md#pmid-25760804) |
| `isoniazid` | 23/1,000 | 11,064/1,000 | 2018 | — | no | 0.000125 / 1 y | [PMID 31905381](../SOURCES.md#pmid-31905381), [PMID 29084120](../SOURCES.md#pmid-29084120), [PMID 23150149](../SOURCES.md#pmid-23150149) |
| `clopidogrel` | (6,493 − 6,047)/42,365 = 0.010528 | (6,493 − 94) − 6,047 = 352 | 2016 | 640,976/2,000,000 = 0.320488 | no | lifetime route | [PMID 32042096](../SOURCES.md#pmid-32042096), [PMID 27751900](../SOURCES.md#pmid-27751900), [PMID 41848042](../SOURCES.md#pmid-41848042) |
| `clopidogrel_stroke` | 0.046 × (1 − 0.77) × 3.4 − 0.028 × 0.01 = 0.035692 | 41.13 × CPI₂₀₂₃/CPI₂₀₂₄ − 0.046 × 0.23 × 99,950 × 0.6 = −594.43 | 2023 | — | no (already applied) | lifetime route; QALE-scaled at 65 | [PMID 34708996](../SOURCES.md#pmid-34708996), [PMID 38181311](../SOURCES.md#pmid-38181311), [PMID 38533952](../SOURCES.md#pmid-38533952) |
| `warfarin` | 0.003 | 162 − 400 = −238 | 2007 | — | no | lifetime route | [PMID 20014877](../SOURCES.md#pmid-20014877), [PMID 28973620](../SOURCES.md#pmid-28973620) |
| `allopurinol` | 13.2258 − 13.2248 = 0.0010 | 189 − 129 = 60 | 2016 | 0.007 | no | lifetime route | [PMID 27916277](../SOURCES.md#pmid-27916277), [PMID 29247151](../SOURCES.md#pmid-29247151), [PMID 35814340](../SOURCES.md#pmid-35814340) |
| `abacavir` | 0.04/12 = 0.003333 | 110 − 68 = 42 | 2006 | — | no | lifetime route | [PMID 18784465](../SOURCES.md#pmid-18784465), [PMID 18256392](../SOURCES.md#pmid-18256392) |
| `irinotecan` | 0.0002 | −580 × 1.10 = −638 | none printed (nominal) | — | no | 0.00085 / 10 y at 55 | [PMID 26098842](../SOURCES.md#pmid-26098842) |
| `statin_slco1b1` | 0 (measured null; removed as not a carrier null) | 0 | — | — | — | not sourced | [PMID 33270123](../SOURCES.md#pmid-33270123) |
| `thiopurine` | 0.001 | (161 − 150) × 1.1069 = 12.18 | 2016 | 40/381 = 0.104987 | no | not sourced | [PMID 26072396](../SOURCES.md#pmid-26072396), [PMID 30698675](../SOURCES.md#pmid-30698675) |
| `dpyd` | 0.0038 | 78 − 174.42 = −96.42 | 2020 | 0.063 | no | lifetime route | [PMID 35668003](../SOURCES.md#pmid-35668003), [PMID 30348537](../SOURCES.md#pmid-30348537), [PMID 26573078](../SOURCES.md#pmid-26573078) |
| `dpyd_breast` | 0.012 | 155 − 174.81 = −19.81 | 2024 | 0.063 | no | lifetime route; women only; yields to a stated start | [PMID 41902937](../SOURCES.md#pmid-41902937), [PMID 30348537](../SOURCES.md#pmid-30348537) |
| `carbamazepine_b1502` | 0.0299 × 0.0814 × QALE(55) = 0.035948 | −0.0299 × 30,990 = −926.60 | not printed (no restatement) | — | no | lifetime route; QALE-scaled at 55 | [PMID 21428768](../SOURCES.md#pmid-21428768), [PMID 27039263](../SOURCES.md#pmid-27039263) |
| `ryr1_anesthesia` | 1.70e−3 × 0.055 × QALE(55) = 0.0013810 | 0 (strategy costs charged separately) | 2013 for those costs | — | no | lifetime count of anesthetics | [PMID 29672336](../SOURCES.md#pmid-29672336), [PMID 24195946](../SOURCES.md#pmid-24195946), [PMID 30550426](../SOURCES.md#pmid-30550426), Bennette [PMID 25394171](../SOURCES.md#pmid-25394171) |

QALE(55) = 14.77, from `_QALE_DISC3` (NCHS life table × EQ-5D-5L norms, 3% discount).

Two decisions carry a non-zero cost with no printed price year: `irinotecan` and `carbamazepine_b1502`. `decision_rows` stamps their rows `cost_price_year: "unknown"`, so they are *nominal*. They enter neither constant-dollar total and are summed only in `nominal_value_unknown_price_year`. A check of the code confirms this: at 55, carbamazepine 24.23 + 18.34 and irinotecan 0.48 all carry `unknown`.

**Worked example (value if exposed).** I computed every decision's $v$ by hand from the table above, with $f_p$ and $m$ = 0.6. The code's `_per_exposed` returned the same value for all 18 decisions. **All 18 match.**

| Decision | Hand computation | $v$ |
|---|---|---|
| clopidogrel | (0.010528 × 10⁵ − 352 × 1.074920)/0.320488 | **2,104.24** |
| clopidogrel_stroke | 0.035692 × 10⁵ + 594.43 × 0.907717 ($f_p$(2023)) | **4,108.77** |
| warfarin | 300 + 238 × 1.419757 | **637.90** |
| isoniazid | 2,300 − 11.064 × 1.028282 | **2,288.62** |
| allopurinol | (100 − 60 × 1.074920)/0.007 | **5,072.12** |
| abacavir | 333.33 − 42 × 1.482487 | **271.07** |
| irinotecan | 20 + 638 | **658.00** |
| thiopurine | (100 − 12.1759 × 1.074920)/0.104987 | **827.84** |
| dpyd | (380 + 96.42 × 0.960562)/0.063 | **7,501.86** |
| dpyd_breast | (1,200 + 19.81 × 0.883962)/0.063 | **19,325.58** |
| carbamazepine_b1502 | 3,594.81 + 926.60 | **4,521.41** |
| ryr1_anesthesia | 0.0013810 × 10⁵ | **138.10** |
| antidepressant_selection | 0.010 × 10⁵ | **1,000** |
| antidepressant_long_horizon | 0.381 × 10⁵ | **38,100** |

**Worked example (10-year expected value, man of 55).** $d = 0.862609$.

- **Isoniazid.** $P_H = 1-(1-0.000125)^{10} = 0.0012493$, so NMB = 0.0012493 × 2,288.62 × $d$ = **2.466**. The code returns 2.47.
- **Irinotecan.** The banded value is 0.00085 at (55, 10), so NMB = 0.00085 × 658 × $d$ = **0.482**. The code returns 0.48.
- **Opioid analgesia.** $P_H = 1-0.905^{2.5} = 0.22085$; the code's exposure is 0.220849, with NMB 0 (measured null).

**Match.**

**Outputs:** `decisions[]`, with `value_if_exposed`, `if_exposed_basis` / `if_exposed_status`, `exposure`, `nmb`, `basis`, `status`, `health` / `health_if_exposed`, `inputs` and `age_basis`. The row's `nmb` enters `evidence_supported_value` or `research_value` according to its status.

<a id="a043"></a>
### Lifetime routes: the first 10 years and the years after

**Decision and comparator.** The same decision priced over the remaining lifetime. The first-start hazard comes from incidence bands × treatment shares, weighted by US survival.

**Where:** `econ/totals/modeled_total.py` (`_LIFETIME`, `_lifetime_bands`, `lifetime_exposure`, `_lifetime_split`, `qale_at`, `_QALE_DISC3`, `_held`, `_window_inputs`). Lifetime routes exist for clopidogrel, warfarin, allopurinol, clopidogrel_stroke, dpyd, dpyd_breast, carbamazepine_b1502 and abacavir.

The band hazard, for each union band and each route $j$ (incidence per 100,000 × share):

$$
h_b = \sum_j \frac{\text{inc}_{j,b}}{10^5}\,\text{share}_{j,b}
$$

Year by year from age $a$, with life-table $m_x$, $q = 1-e^{-m_x s}$, $p = 1-e^{-h_b s}$ and span $s \le 1$:

$$
\text{start}_t = A_t\,N_t\,p\,(1-q/2),\qquad P_{life} = \sum_t \text{start}_t
$$

$$
D = \sum_t w(x_t+s/2)\,\frac{\text{start}_t}{(1+r)^{t+s/2}},\qquad N_{t+1} = N_t(1-p),\qquad A_{t+1} = A_t(1-q)
$$

`lifetime_exposure` stops counting at the top of the last printed band unless it is told the band is open (`top_open`), in which case it runs to the end of the life table. It never runs past the table. `_lifetime_split` computes the open flag but does not pass it, so the lifetime rows stop at the bands' printed upper bound of 110 rather than 111. The difference is about 2 × 10⁻⁸ in $D$. The 10-year row uses `years=10`.

The expected values:

$$
\text{NMB}_{10} = v\cdot D_{10},\qquad \text{NMB}_{after} = v\cdot(D_{life}-D_{10})
$$

For a QALE-scaled decision the QALY part is weighted by $\text{QALE}(x)/\text{QALE}(a_{base})$ and the cost part is not.

The two windows are disjoint parts of one value. Both carry `lifetime_nmb` = their sum, and the additivity guard treats them as a declared disjoint pair. The "after" row includes one input per decision, `<share> held at its latest printed value for life` (assumption), so it is always research. When the next ten years end before the source's youngest band, the first row is NOT CALCULATED.

| Route | Incidence bands (per 100,000 / year) | Shares | Sources |
|---|---|---|---|
| clopidogrel | first MI: 25–54 56.9; 55–74 299.3; 75+ 827.7 (open) | P(stent \| MI) 0.837 / 0.689 / 0.638 / 0.460 × clopidogrel share 0.514 | [PMID 27751900](../SOURCES.md#pmid-27751900), PMC9496437, [PMID 41848042](../SOURCES.md#pmid-41848042) |
| warfarin | AF 45–89 (closed at 90); VTE 18–80+ (open) | AF warfarin 0.020; VTE anticoagulant 0.523 / 0.511 / 0.454 × 0.108 | [PMID 30002066](../SOURCES.md#pmid-30002066), [PMID 36399339](../SOURCES.md#pmid-36399339), [PMID 33423245](../SOURCES.md#pmid-33423245), PMC12005561 |
| allopurinol | gout 18–80+ (open) | 0.366 (UK) | [PMID 29247151](../SOURCES.md#pmid-29247151), [PMID 35814340](../SOURCES.md#pmid-35814340) |
| clopidogrel_stroke | minor stroke on DAPT 45–90+ (open) | 1.0 | [PMID 22445684](../SOURCES.md#pmid-22445684), [PMID 35900761](../SOURCES.md#pmid-35900761), [PMID 41565167](../SOURCES.md#pmid-41565167) |
| dpyd | colorectal cancer 40–90+ (open) | fluoropyrimidine 0.58 / 0.49 / 0.44 / 0.26 | SEER*Explorer; PMC2893553 and others |
| dpyd_breast | metastatic breast cancer 20–85+ (open), a floor | capecitabine 0.226 | SEER / Census; [PMID 42554864](../SOURCES.md#pmid-42554864) |
| carbamazepine_b1502 | new users 70.5 at every adult age | 1.0 | PMC6563578 |
| abacavir | HIV diagnoses 13–85+ (open) | 0.04 | CDC AtlasPlus 2024; [PMID 35134850](../SOURCES.md#pmid-35134850) |

**Worked example (clopidogrel, man of 55).** The union bands are 0.0002448 (25–55), 0.0010600 (55–65), 0.0009815 (65–75) and 0.0019570 (75–110, open). An independent loop with the male life table gives:

| Quantity | Hand | Code |
|---|---|---|
| $P_{10}$ | 0.0100404 | exposure 0.01004 |
| $D_{10}$ | 0.0087180 | — |
| $P_{life}$ | 0.0333349 | — |
| $D_{life}$ | 0.0207186 | — |
| NMB₁₀ = 2,104.24 × 0.008718 | 18.345 | 18.34 |
| NMB_after = 2,104.24 × (0.0207186 − 0.008718) | 25.252 | 25.25 |

`lifetime_exposure` called with `top_open=True` returned the identical four numbers. The production call, without the flag, gives $D_{life}$ = 0.02071856, so the published 25.25 is unchanged. **Match.**

**Worked example (`dpyd_breast`, woman of 62, capecitabine named).** $v$ = 19,325.58.

- The code gives $P_{10}$ = 0.000245, so NMB₁₀ = **4.07**. Hand: 19,325.58 × $D_{10}$ = 4.070.
- After the first ten years, $P$ = 0.000785 and NMB = **8.03**. Hand: 8.034.

**Match.** Three variants behave as the overrides predict:

- With capecitabine stated as **planned**, the `dpyd_breast` rows disappear. The colon `dpyd` row is valued at exposure 1: **7,501.86**.
- With sex unresolved, `dpyd_breast` shows $v$ with `nmb` None.
- The colon `dpyd` row for the same woman is 30.44 for the first ten years and 31.10 after.

**Outputs:** paired rows `<key>` and `<key>_after_10y`, with `horizon`, `lifetime_nmb`, `lifetime_health`, `age_basis` RECOMPUTED and `if_exposed_age_basis`.

<a id="a044"></a>
### Malignant-hyperthermia anesthesia: a lifetime count of anesthetics

**Decision and comparator.** An RYR1/CACNA1S carrier with a CPIC "MH associated" variant receives non-triggering anesthesia versus standard anesthesia, at every general anesthetic for life.

**Where:** `econ/totals/modeled_total.py` (`decision_rows`, the `ryr1_anesthesia` branch; `_ryr1_bands`, `_ASC_PROC`, `_GA_PER_PROC`, `_RYR1_*`, `ryr1_emhg_outcome`, `EMHG_POSITIONS`).

The expected general anesthetics per year by age are ambulatory procedures per 1,000 × (34.7/53.3) × 0.307. The mean of the male and female rates is used when sex is unresolved. Then, with `count=True` (no depletion by a first event):

$$
n = \sum_t A_t\,h\,s\,(1-q/2)
$$

$$
D_w = \sum_t w(x)\frac{A_t h s (1-q/2)}{(1+r)^{t+s/2}},\qquad w(x)=\text{QALE}(x)/\text{QALE}(55)
$$

$D_{cnt}$ is the same sum with $w = 1$. The value:

$$
c_{ga} = (75 - 2{,}340\times0.0017)\,f_p(2013),\qquad c_{disc} = 345\,f_p(2013)
$$

$$
\text{NMB} = D_w\cdot v - D_{cnt}\cdot c_{ga} - c_{disc}
$$

where $v$ = 138.10. The per-exposed row value is $v - c_{ga}$ = 54.84.

| Symbol | Value | Tier | Source |
|---|---|---|---|
| MH per anesthetic | 5.85e−6 | published | [PMID 29672336](../SOURCES.md#pmid-29672336) |
| carrier prevalence | 3/870 | assumption (the value's sign rests on it) | [PMID 24195946](../SOURCES.md#pmid-24195946) |
| episode per carrier per anesthetic | 1.70e−3 | derived | ratio of the two |
| MH mortality | 0.055 (midpoint of 1–10%) | published | [PMID 30550426](../SOURCES.md#pmid-30550426) |
| preparation, dantrolene, counseling (2013 USD) | 75; 2,340; 250 + 95 | published | Bennette, [PMID 25394171](../SOURCES.md#pmid-25394171) |

**Worked example (man of 55):**

- Hand: $n$ = 2.00752, $D_w$ = 0.828856, $D_{cnt}$ = 1.238604, $c_{ga}$ = 83.264, $c_{disc}$ = 404.467.
- NMB = 0.828856 × 138.0995 − 1.238604 × 83.264 − 404.467 = **−393.13**.
- The code returns exposure 2.0075, NMB −393.13, `cost_terms` (83.26, 1.2386, 404.47) and `dly` 0.002767.

**Match.**

**Outputs:** one `ryr1_anesthesia` row (lifetime). It competes with the Bennette MH carrier row through `one_per_decision`.

<a id="a045"></a>
### CAD polygenic score and the statin decision (gated on pooled-cohort risk)

**Decision and comparator.** A top-fifth CAD polygenic score in an adult of 40–75 in primary prevention, with a 10-year PCE risk of 5% to under 20% and no statin. Disclosing the score versus a conventional score only.

**Where:** `econ/totals/modeled_total.py` (`PRS_DECISIONS`, `CAD_IN_BAND`, `cad_statin_gate`, `_STATINS`, `_DM_DRUGS`, `_BP_DRUGS`, `_drug_in`; the PRS loop in `_build`).

**`cad_statin_gate`.** Four checks come before the risk equation:

- A current statin, age outside 40–75, LDL of 190 or more, or diabetes (a drug, HbA1c ≥ 6.5 or fasting glucose ≥ 126) gives "decided".
- No age gives "unknown".
- TC defaults to LDL + HDL + TG/5 when absent.
- Unknown binaries are spanned by `pce.risk_interval`.

The risk interval then decides the state: "in_band" if it lies within [0.05, 0.20); "decided" if it lies wholly outside; otherwise "unknown".

The two values:

$$
v_{in\text{-}band} = \frac{\Delta Q_M}{652/5{,}890}\cdot(0.39-0.22)\cdot\lambda + \frac{\Delta C_M}{652/5{,}890}\cdot(0.39-0.22)
$$

$$
v_{unmeasured} = \frac{\Delta Q_M}{652/5{,}890}\cdot\frac{652/16{,}002}{0.20}(0.39-0.22)\lambda + (\text{same scaling of }\Delta C_M)
$$

Both are taken as printed, with no discounting to exposure (`discount_to_exposure=False`). The source is 2019 USD.

| Symbol | Value | Tier | Source |
|---|---|---|---|
| $\Delta Q_M$, $\Delta C_M$ | +0.011, −181 per in-band adult (10 y) | published | Mujwara 2022, [PMID 35699184](../SOURCES.md#pmid-35699184) |
| 652 / 5,890 / 16,002 | in-band top-fifth without statin / in-band / all | derived (three US biobanks pooled: Partners, Penn, Mount Sinai BioMe; transferred) | Aragam 2020, [PMID 32498804](../SOURCES.md#pmid-32498804) |
| uptake 0.39 vs 0.22 | statins started, genetic vs conventional score | published | MI-GENES, [PMID 26915630](../SOURCES.md#pmid-26915630) |
| 0.20 | top-fifth share | published | [PMID 32498804](../SOURCES.md#pmid-32498804) |

**Worked example:**

- **In band.** ΔQ = 0.011 × 9.0337 × 0.17 = 0.0168931; ΔC = −277.97; $v$ = **1,967.28**. The code returns 1,967.28.
- **Unmeasured.** ΔQ = 0.00344154; ΔC = −56.63; $v$ = **400.78**. The code returns 400.78.
- **Gate.** A white man of 55 with TC 213, HDL 50 and SBP 140 untreated is "in_band" (7.0%–13.1%).

**Match.**

**Outputs:** a decision row `prs_cad_statin` under `decision_key` `statin_initiation` (`method` PRICED_GENOME_X_LAB when gated). When the gate is "unknown" the value goes to the `conditional` ledger. A monogenic FH carrier owns the statin decision, so the polygenic row is not applied (`one_per_decision`).

<a id="a046"></a>
### Other polygenic decisions (expected value today)

**Decision and comparator.** A top-decile polygenic score that lifts an adult into a guideline decision, each against that decision without the score.

**Where:** `econ/totals/modeled_total.py` (`POLYGENIC_EXPECTED`, `polygenic_rows`, `TOP_DECILE_PERCENTILE` = 90, `PRS_REFERENCE_AGES` = (40, 55), `PRS_AGE_TOLERANCE` = 10).

The value is the stored expected value at age 40 if age < 47.5, else at 55; with no age, the lower of the two. A row is priced only if all four hold:

- the percentile is at least 90;
- the person is within 10 years of 40 or 55;
- the sex matches a sex-specific panel;
- no other row of the same shared slot is already priced (a priced CAD statin row blocks the "statin" slot).

Every row carries the assumption input "the score changes this decision" (gap `decision_impact`), so its status is EXPECTED ONCE VALIDATED.

| Panel | Value at 40 / 55 (USD) | Source |
|---|---|---|
| t2d_prs | 2,101 / 2,101 | [PMID 36186460](../SOURCES.md#pmid-36186460) |
| breast_prs (women) | 855 / 902 | [PMID 41771133](../SOURCES.md#pmid-41771133) |
| prostate_prs (men) | 190 / 463 | [PMID 34023874](../SOURCES.md#pmid-34023874), [PMID 27010943](../SOURCES.md#pmid-27010943) |
| af_prs | 0 / 1,507 | [PMID 36003419](../SOURCES.md#pmid-36003419) |
| alzheimers_prs | 0 / 3,709 | [PMID 35841619](../SOURCES.md#pmid-35841619) |
| ischemic_stroke_prs (statin slot) | 519 / 519 | [PMID 26172894](../SOURCES.md#pmid-26172894) |
| hypertension_sbp_prs | −43 / −43 | [PMID 40827400](../SOURCES.md#pmid-40827400) |
| ckd_prs, biomarker_kidney (ckd slot) | 0 / 4,238 | [PMID 37216661](../SOURCES.md#pmid-37216661) |
| mdd_prs | 242 / 242 | [PMID 21853053](../SOURCES.md#pmid-21853053) |
| bmi_obesity_prs | 189 / 189 | [PMID 31773873](../SOURCES.md#pmid-31773873) |
| biomarker_lipids (statin slot) | 346 / 346 | [PMID 26172894](../SOURCES.md#pmid-26172894) |
| biomarker_crp; liver; hematology | −1; −15; −15 | [PMID 40827400](../SOURCES.md#pmid-40827400) |
| ibd, asthma, ra, glucose, body composition | 0 | various |

**Worked example:** a lookup, not a computation. A top-decile T2D score at age 50 returns 2,101 (the age-55 value).

**Outputs:** decision rows `prs_<key>` with priority 3. They are not rescaled in `at_alt_wtp` (`held_at_base_wtp`).

<a id="a047"></a>
### Curated gene-drug rows on the engine's basis

**Decision and comparator.** Genotype-guided prescribing versus standard prescribing for a curated PGx pair that no decision routes. Each pair is counted once per drug-keyed identity.

**Where:** `econ/totals/modeled_total.py` (`drug_response_rows`, `pgx_inputs`, `_pgx_basis`). It reads `econ/totals/health_economics.py` (`PGX_ECONOMICS`), passed as `pgx_table`.

$$
\epsilon = p_{rx}\,p_{adr}\,\text{rrr}\ (\text{rrr}=0\ \text{if a measured null}),\qquad \text{CA}=\epsilon\cdot C_{adr}\cdot m\cdot d,\qquad Q=\epsilon\cdot q\cdot d
$$

$$
\text{NMB} = Q\lambda+\text{CA}-C_{act}\,p_{rx}
$$

where $C_{act}$ = `intervention_cost_pgx` = 100. The table's exposure, event probability, cost and QALY enter as assumption-tier inputs. Only the effect can be cited, when `pgx_value_qualification` records a randomized or prospective source.

**Worked example (if unrouted):**

| Gene | Hand | Code |
|---|---|---|
| CYP2C19 | 0.1 × 0.059 × 0.34 = 0.002006; Q = 0.002006 × 1.9957 × $d$ × 10⁵ = 345.34; CA = 0.002006 × 23,847.18 × 0.6 × $d$ = 24.75; minus 10, giving **360.09** | 360.09 |
| CYP2C9 | **10.92** | 10.92 |
| DPYD | **183.14** | 183.14 |
| UGT1A1 | **112.77** | 112.77 |

**Match.** In the end-to-end build the CYP2C19 row was routed to the clopidogrel decision, so `drug_response` was empty. These rows are reached only by a pair no decision routes.

**Outputs:** `drug_response[]` (`cost_averted`, `qaly_gained`, `intervention_cost`, `nmb`, `basis`, `status`). It enters a total by status, which is research in practice, because the table's inputs are assumptions.

<a id="a048"></a>
### Disease pools inside the modeled total

**Decision and comparator.** Act on each disease's included findings versus usual care, one course of action per disease.

**Where:** `econ/totals/modeled_total.py` (`classify_disease_rows`, `_finding`, `_haircut`, `_qaly_override`, `disease_inputs`, `ONE_ACTION_PER_DISEASE`, `REVIEWED_ANCHORS` (empty), `_no_model_route`). It uses `econ/methods/pool_inputs.py` (`prepare`) and `engine.evaluate_pools`.

The arithmetic is `evaluate_pools` with $T$ = 0 and `ONE_ACTION_PER_DISEASE`, which sets $\pi$ = 0 and $c$ = 1. The pool therefore takes the strongest single effective RRR. Each condition's row INMB becomes a `conditions` row `nmb`, with its basis taken from `disease_inputs`. Those inputs are baseline risk, RRR, evidence weight, cost of acting, QALY loss, COI and adherence, each tiered.

Rows of a generic anchor (Pathogenic, or none) are excluded with a reason, and so are rows of a disease that a carrier value owns. A man is never valued from a BreastOvarian pool.

**Worked example:** the two-finding CAD pool above under this rule gives **4,952**. **Match.**

**Outputs:** `conditions[]` (`condition`, `nmb`, `findings[]`, `basis`, `inputs`, `status`).

<a id="a049"></a>
### Testing-strategy ledger and the ex-ante hereditary panel

**Decision and comparator.** The source's own per-patient-tested value of a testing strategy. It is a population average and never the person's value.

**Where:** `econ/totals/modeled_total.py` (`PERSON_APPLICABILITY`, `testing_strategy_value`, `hereditary_panel_ex_ante`, `HEREDITARY_PANEL_LABEL`, `HEREDITARY_PANEL_ICER`).

$$
\text{NMB}_{tested} = \Delta Q\,\lambda - \Delta C\,f_p(y)
$$

This is computed only where `per_tested` gives a price year:

- warfarin: (0.003, 162, 2007);
- thiopurine: (0.001, 161 × 1.1069, 2016);
- abacavir: (0.04/12, 42, 2006).

The panel row is defined only for ages 20–60:

$$
\Delta Q = 495/10^5,\qquad \Delta C = 33.9\text{M}/10^5 = 339,\qquad \text{NMB} = 495 - 339\,f_p(2020)
$$

The source is Guzauskas 2023, [PMID 37155986](../SOURCES.md#pmid-37155986), age 30. The source's ICER at the nearest printed age is quoted beside the result.

**Worked example:**

- The panel is 495 − 339 × 0.960562 = **169.37**. The code (end-to-end build) returns 169.37.
- Warfarin is 300 − 162 × 1.419757 = **70.00**. `testing_strategy_value` returns 70.0.
- The same function returns thiopurine −91.56 and abacavir 271.07.

**Match.**

**Outputs:** `testing_strategy[]`. Never in a total.

<a id="a050"></a>
### PREPARE pre-emptive panel scenario

**Where:** `econ/totals/modeled_total.py` (`prepare_scenario`, `_PREPARE_P_ANY`, `PREPARE_TRIAL`, `PREPARE_CUA`).

$$
v = 0.00178\,\lambda + 103.6\times1.1410,\qquad \text{today} = P(\text{any index drug})\cdot v\cdot d
$$

$P$ is 0.55 at 10 years and 0.80 at 20 for age 55; 0.42 and 0.66 for age 40. The euro amount is nominal, because its price year is not printed.

| Symbol | Value | Source |
|---|---|---|
| ΔQ per starter | 0.00178 | [PMID 41502919](../SOURCES.md#pmid-41502919) |
| saving | EUR 103.6 at 1.1410 USD/EUR | [PMID 41502919](../SOURCES.md#pmid-41502919); Federal Reserve G.5A |

**Worked example:** at 55, $v$ = 178 + 118.21 = 296.21, so today = 0.55 × 296.21 × $d$ = **140.53**. The code returns 296.21, 0.55 and 140.53. **Match.**

**Outputs:** `prepare_scenario` beside `per_drug_rows_sum`. Never in a total.

<a id="a051"></a>
### CYP2C19 de-escalation, the other comparator (conditional)

**Decision and comparator.** A non-carrier of a loss-of-function allele receives clopidogrel instead of ticagrelor or prasugrel after primary PCI, against a universal-potent-P2Y12 default.

**Where:** `econ/totals/modeled_total.py` (`_build`, the `cyp2c19_p2y12_deescalation` block).

$$
v = \frac{8.98}{1000}\lambda + 4\times41.13\times f_p(2024)
$$

| Symbol | Value | Source |
|---|---|---|
| ΔQ per patient tested | 8.98 / 1,000 | Claassens, [PMID 34490590](../SOURCES.md#pmid-34490590) |
| ticagrelor − clopidogrel, 3 months | 41.13 (2026 NADAC, restated with the 2024 index) | CMS NADAC |
| months | 12 | POPular Genetics, [PMID 31479209](../SOURCES.md#pmid-31479209) |

**Worked example:** 898 + 164.52 × 0.883962 = **1,043.43**. A build with a CYP2C19 normal metabolizer returns `value_if_context` 1,043.43. **Match.**

**Outputs:** `conditional[]`. Never in a total.

<a id="a052"></a>
### Selection: one realized decision, the defensible uplift

**Where:** `econ/totals/modeled_total.py` (`one_per_decision`, `_model_rank`, `_lost_on`, `highest_defensible_scenario`, `_PENETRANCE_RANK`, `_VALIDITY_CAVEATS`, `_APPLICABILITY_CAVEATS`).

**`one_per_decision`.** Rows are grouped by `decision_key`. Within one strategy the primary is the row with the minimum `_model_rank`, which compares, in order:

1. status rank;
2. invalid-QALY caveats;
3. penetrance-source rank;
4. applicability caveats;
5. age gap;
6. number of assumptions;
7. name.

Across strategies, the row with the highest expected NMB among the evidence-supported primaries is chosen; research primaries are used only if none is supported. A polygenic row loses to a monogenic carrier row of the same decision.

**`highest_defensible_scenario`.** For each decision:

$$
\text{uplift} = \max\big(0,\ \max_{alt} v_{alt}\big) - v_{selected}
$$

The alternatives exclude validity-demoted models, scenarios flagged not defensible, and per-event conditional values. The uplift is summed only if the set is additive, and it is never added to a total.

**Worked example:** none in the end-to-end run (uplift 0).

**Outputs:** `selection[]`, `alternatives[]`, `scenario_high`.

---

<a id="a053"></a>
## A7. The modeled total: carrier values (`econ/totals/modeled_total.py`)

The pediatric registry rows (`carrier_ped_*`, built by `econ/parameters/pediatric_registry_values.py`) are documented by another drafter, and so are the cancer (BRCA, Lynch, PALB2, BRCA2 prostate), iron (HFE) and kidney (Alport) carrier models. This section documents the structure they all pass through, plus the non-cancer rows in this file.

<a id="a054"></a>
### The carrier value: per person screened or per carrier identified

**Decision and comparator.** A carrier of a high-penetrance finding is identified and acts on the source's strategy, against the source's comparator (usually no identification, no surveillance or no screening).

**Where:** `econ/totals/modeled_total.py` (`CarrierValue`, `CarrierValue.at`, `CarrierValue.interp`, `_carrier_value`, `carrier_rows`, `held_rows`, `_age_refusal`, `_within_max_age`, `_cv_within`, `model_basis`, `_scenario_row_at`).

There are two estimands.

**Per person screened** (`per_identified=False`). A US population-screening CEA row (age $a$, $q$, $c$) is restated per carrier: the test is removed (sunk) and the result divided by prevalence $\pi$:

$$
v = \frac{q}{\pi}\lambda - \frac{c-T}{\pi}f_p(y)
$$

**Per carrier identified** (`per_identified=True`). The row is used directly, scaled by the uptake share $u$ when the source assumes full uptake:

$$
v = u\,\big(q\lambda - c\,f_p(y)\big) - 345\,f_p(2013)\cdot\mathbb 1_{charges\_disclosure}
$$

The second term is post-test counseling and variant review, from Bennette Table 1.

**Age handling.** The row comes from `interp(age)`, which interpolates linearly in $q$ and $c$ between the two printed rows that bracket the age. It uses the first row below the youngest age, and `None` above the oldest.

- An unobserved age takes the oldest printed row, labeled.
- An age above `max_age` is refused, with `no_value_at_age_reason`.
- A child under 18, or under a row's own `min_age`, is deferred.
- Every non-printed or transferred age adds an assumption input.

**Relatives' cascade value.** Where the source prints it, $(q_c/\pi)\lambda - (c_c/\pi)f_p(y)$ goes to `other_beneficiaries` and is never added.

**Pediatric rows** carry `payer_cost` and `nmb_full_cost` (overview §6).

**Gates and states.** A carrier value fires only when every gate passes:

- the finding's gene and state match;
- identity is OK;
- the allele tokens and mechanism match (`activating_only`, `lof_only`, `null_genotype_only`, `allele_include` / `allele_exclude`);
- a copy-number gate, where set, passes;
- no current drug or measured lab says the decision is already taken.

When it fires, every present row of the same genes, and of the diseases it owns, is routed out of the pools. A source value tied to a context (`conditional_context`) goes to the `conditional` ledger.

**Worked example:** see the two entries that follow. Both branches are reproduced to the cent.

The per-identified branch with uptake: `carrier_msh6_gyn` (age 25, ΔQ 0.77, ΔC −4,005.79 in 2020 USD, uptake 32/65 = 0.492) gives 0.492 × (77,000 + 4,005.79 × 0.960562) = **39,777.12**. The code returns 39,777.12.

The disclosure branch: `carrier_brca2_prostate_biennial_psa_screening_45_61` (ΔQ 0.006, ΔC 175.99 in 2022 USD) gives (600 − 175.99 × 0.911919) − 345 × 1.172369 = **35.04**. The code returns 35.04.

**Match.**

**Outputs:** decision rows `carrier_*` (priority 0) with `value_if_exposed`, `if_exposed_label` ("if identified at a"), `age_basis` (AGE_SPECIFIC, INTERPOLATED, TRANSFERRED or RECOMPUTED), `health`, `model_basis`, `penetrance_basis`, `scenario_value`, `by_age` and `trace`. The `conditional[]` and `other_beneficiaries[]` ledgers, and the `held_values[]` display, take the rest.

<a id="a055"></a>
### Familial hypercholesterolemia carrier: statin treatment (Spencer 2022)

**Decision and comparator.** An LDLR/APOB/PCSK9 variant carrier identified by population screening is treated with a statin, versus no screening.

**Where:** `econ/totals/modeled_total.py` (`CARRIER_VALUES`, key `carrier_fh`).

The per-screened branch, with the rows backed out of the printed ICERs:

- age 20: $q$ = 111/10⁵, $c$ = 181,000 × 111/10⁵;
- age 35: $q$ = 84/10⁵, $c$ = 234,000 × 84/10⁵.

$T$ = 200, $\pi$ = 0.004, price year 2021, `max_age` 35.

The row is refused (`EXCL_ALREADY_TREATED`) for a current statin user, and refused (`EXCL_DECIDED_BY_LAB`) when LDL is at least 190.

| Symbol | Value | Source |
|---|---|---|
| QALYs per 100,000 screened | 111 (age 20), 84 (age 35) | Spencer 2022, [PMID 35961838](../SOURCES.md#pmid-35961838), Table 2 |
| ICER | 181,000; 234,000 | same |
| prevalence, test | 0.004; 200 | same |

**Worked example:**

- **Age 20.** (0.00111/0.004) × 10⁵ − (200.91 − 200)/0.004 × 0.948861 = 27,750 − 215.87 = **27,534.13**. The code returns 27,534.13.
- **Age 35.** **21,816.02**. The code returns 21,816.02.
- **Age 27.** `interp` gives (27, 0.000984, 198.88).

**Match.**

**Outputs:** decision row `carrier_fh` under `decision_key` `statin_initiation`. When valued, it owns the statin decision against the CAD polygenic row.

<a id="a056"></a>
### Bennette 2015 per-carrier values (cardiomyopathies, long QT, malignant hyperthermia)

**Decision and comparator.** Returning an incidental finding to a generally healthy 45-year-old, per carrier identified, versus not returning it. The source's perspective is lifetime, payer, 3%, 2013 USD, with sequencing excluded.

**Where:** `econ/totals/modeled_total.py` (`_bennette`, `_BENNETTE`, `_BENNETTE_COUNSEL` = 345, `_BENNETTE_PENETRANCE`). The rows are `carrier_hcm_b45`, `carrier_arvc_b45`, `carrier_lqt_b45` and `carrier_mh_b45`. `carrier_lynch_b45` and `carrier_hboc_b45` are the same construction, documented with the cancer models.

$$
v = q\lambda - (c_{T2} + 345)\,f_p(2013)\qquad(\text{row at age 45},\ \texttt{per\_identified})
$$

All four non-cancer rows carry a `conditional_context` (a family history or a phenotype like the source's relatives), so each goes to the **conditional** ledger and enters no total. `carrier_mh_b45` is refused with the RYR1 decision unless the variant is a CPIC "MH associated" one.

| Row | Genes | $c_{T2}$ (2013 USD) | $q$ | Context |
|---|---|---|---|---|
| `carrier_hcm_b45` | MYBPC3, MYH7, TNNT2, TNNI3, TPM1, MYL3, ACTC1, MYL2 (needs "HYPERTROPHIC"/"HCM") | 65,500 | 1.85 | family history or phenotype |
| `carrier_arvc_b45` | PKP2, DSP, DSG2, DSC2, TMEM43 | 169,500 | 0.55 | family history or phenotype |
| `carrier_lqt_b45` | KCNQ1, KCNH2, SCN5A (needs "LONG QT"/"LQT"/"ROMANO") | 91,900 | 0.35 | relatives of an affected patient |
| `carrier_mh_b45` | RYR1, CACNA1S | −900 | 0.09 | MH-susceptible carrier; `max_age` 50 |

All sources: Bennette 2015, [PMID 25394171](../SOURCES.md#pmid-25394171). The penetrance notes cite [PMID 37929589](../SOURCES.md#pmid-37929589), [PMID 20299350](../SOURCES.md#pmid-20299350), [PMID 31638835](../SOURCES.md#pmid-31638835), [PMID 21139095](../SOURCES.md#pmid-21139095) and [PMID 26746457](../SOURCES.md#pmid-26746457).

**Worked example:** with $f_p(2013)$ = 1.172369:

| Row | Hand | Code |
|---|---|---|
| HCM | 185,000 − 65,845 × 1.172369 | **107,805.51** |
| ARVC | 55,000 − 169,845 × 1.172369 | **−144,120.64** |
| LQT | 35,000 − 92,245 × 1.172369 | **−73,144.98** |
| MH | 9,000 + 555 × 1.172369 | **9,650.66** |
| Lynch (cancer drafter) | — | **90,492.25** |
| HBOC (cancer drafter) | — | **24,809.08** |

The code returns the same six values. **Match.**

**Outputs:** `conditional[]` (`value_if_context`). Each appears in its decision's `selection` record as a conditional alternative.

<a id="a057"></a>
### HBOC age-by-age scenario (Guzauskas 2020 eTable)

**Where:** `econ/totals/modeled_total.py` (`brca_age_scenario`, `_GUZ2020_ETABLE`). This is a scenario beside `carrier_hboc`, never in a total.

$$
v(a) = \frac{q_a\lambda - (c_a - 200)}{0.00495}
$$

This is per woman screened, with cascade included, so it is an upper bound on the woman's own value. **Worked example:** at 40, (0.0016 × 10⁵ − 57)/0.00495 = **20,808.08**. The code returns 20,808.08. **Match.**

<a id="a058"></a>
### Published-strategy frontier classification (helper used by the Lynch comparison)

**Where:** `econ/totals/modeled_total.py` (`_classify`, `lynch_published_strategy_comparison`). These are carried beside a Lynch decision and never in a total; the Lynch content belongs to the cancer drafter.

`_classify` keeps a strictly rising QALY sequence by cost (strong dominance). It then builds the lower convex hull by the cross-product test:

$$
(c_b-c_a)(q_i-q_b) \ge (c_i-c_b)(q_b-q_a)
$$

A point failing the test is popped (extended dominance). The NMB of each comparison is $\lambda\Delta Q-\Delta C$ from the printed totals. A printed ICER counts as reproduced if it lies within the bounds implied by ±0.001 QALY rounding, ±1.

**Worked example:** not reproduced here (cancer data).

---

<a id="a059"></a>
## A8. Curated tables and the per-finding dollars (`econ/totals/health_economics.py`)

Module PROD_IMPORTED. `analyze_health_economics` runs in production, and so do these capabilities:

- `pgx_economics` **ACTIVE** (`_pgx_findings`);
- `cohort_refusal_invariant` **ACTIVE** (`_corrected_cohort_items`);
- `source_genre_refusal` **ACTIVE** (`_src_declares_genre_mismatch`);
- `signal_only_refusal` **CONDITIONAL** (`is_signal_only`).

<a id="a060"></a>
### The per-finding record: ROI, NPV and payback

**Where:** `econ/totals/health_economics.py` (`_econ_record`, `calculate_roi`, `calculate_npv`, `calculate_payback_months`, `NPV_HORIZON_YEARS` = 3). Each record's three metrics are defined as follows:

$$
\text{ROI} = \text{round}(V/C,\ 1)\quad(\text{None if } C\le 0 \text{ or } V \text{ absent})
$$

$$
\text{NPV} = \frac{V}{(1+r)^{3/2}} - \begin{cases}C & \text{one-time}\\ \sum_{t=1}^{3} C/(1+r)^t & \text{recurring}\end{cases}
$$

$$
\text{payback} = 12\times3/2 = 18\text{ months if NPV}\ge0,\ \text{else None}
$$

$V$ = `outcome_value`, the value of one averted event, booked once at the 3-year midpoint. $C$ = the intervention cost. $r$ is read live from the registry.

**Worked example:** recurring \$500 against \$250,000 gives 250,000/1.03^1.5 − (485.44 + 471.30 + 457.57) = **237,743.29**, with payback 18. The code returns 237,743.29 and 18.0. **Match.**

**Outputs:** `findings_with_economics[]` (`intervention_cost`, `cost_basis`, `outcome_value`, `roi`, `npv_3year`, `payback_months`, `qaly_gain`, `prevalence`, identity fields, `provenance_tier`).

<a id="a061"></a>
### PGx probability tree (`PGX_ECONOMICS`)

**Decision and comparator.** Genotype-guided prescribing versus standard, for one actionable phenotype. The figure is conditional on the person being a carrier.

**Where:** `econ/totals/health_economics.py` (`_pgx_findings`, `PGX_ECONOMICS`, `_is_actionable_pgx`, `PGX_NO_DECISION_DELTA`, `PGX_JOINT_DECISION`, `_pathway_effect_missing`). Capability `pgx_economics` **ACTIVE**.

$$
V = \text{round}(p_{rx}\,p_{adr}\,\text{rrr}\,C_{adr}),\qquad \text{qaly\_gain} = \text{round}(p_{rx}\,p_{adr}\,\text{rrr}\,q,\ 4),\qquad C = \text{cost}\ (\text{the test price})
$$

When the registry rewrites the row, and when shared costs are allocated, the following adjustments apply:

- **No event cost.** A row with no established event cost books no dollar offset.
- **Effect not measured.** A gene whose pathway effect is MISSING (NUDT15) books neither $V$ nor the QALY gain.
- **No decision change.** A phenotype that does not change the decision is a zero decision delta.
- **Refuted pathways.** A pathway whose `cea_review_status` must be refused (CYP2D6, CYP3A5) has $V$ and $C$ set to 0 and the curated figures kept.
- **Shared test cost.** Each surviving row's $C$ is replaced by an allocated share of one genome reading (`econ/parameters/shared_test_cost.py` (`pgx_booking`)). A confirmatory HLA type is charged at price × $p_{rx}$.

| Gene | $p_{rx}$ | $p_{adr}$ | rrr | $C_{adr}$ (USD) | $q$ | cost | Effect source as cited |
|---|---|---|---|---|---|---|---|
| CYP2C9 | 0.08 | 0.0101 | 0.76 | 9,530.78 | 0.30 | 300 | GIFT, [PMID 28973620](../SOURCES.md#pmid-28973620) |
| VKORC1 | 0.08 | 0.20 | 0.50 | 8,000 | 0.15 | 150 | CPIC guideline (dosing) |
| CYP2C19 | 0.10 | 0.059 | 0.34 | 23,847.18 | 1.9957 | 250 | TAILOR-PCI, [PMID 32840598](../SOURCES.md#pmid-32840598); Limdi, [PMID 32042096](../SOURCES.md#pmid-32042096) |
| CYP2D6 | 0.15 | 0.15 | 0.60 | 12,000 | 0.20 | 250 | CPIC guidelines |
| CYP3A5 | 0.05 | 0.30 | 0.55 | 10,420.45 | 0.20 | 250 | CPIC tacrolimus |
| TPMT | 0.03 | 0.229 | 0.89 | 117.53 (labeled default) | 0.033 | 200 | TOPIC, [PMID 26072396](../SOURCES.md#pmid-26072396); [PMID 40548539](../SOURCES.md#pmid-40548539) |
| NUDT15 | 0.03 | 0.113 | 0.89 (borrowed; not used) | 3,121 | 0.033 | 200 | [PMID 40548539](../SOURCES.md#pmid-40548539) |
| SLCO1B1 | 0.20 | 0.10 | 0.50 | 401.47 | 0.01 (labeled default) | 150 | [PMID 24918167](../SOURCES.md#pmid-24918167); [PMID 31952675](../SOURCES.md#pmid-31952675); [PMID 15572716](../SOURCES.md#pmid-15572716); [PMID 16453090](../SOURCES.md#pmid-16453090) |
| UGT1A1 | 0.02 | 0.24 | 0.73 | 13,282.31 | 0.30 | 200 | Hulshof, [PMID 34998046](../SOURCES.md#pmid-34998046) |
| DPYD | 0.03 | 0.73 | 0.466 | 5,408.31 | 0.179 | 189.54 | Brooks, [PMID 35668003](../SOURCES.md#pmid-35668003); [PMID 26573078](../SOURCES.md#pmid-26573078); [PMID 30348537](../SOURCES.md#pmid-30348537) |
| HLA-B*57:01 | 0.02 | 0.479 | 1.0 | 2,918.89 | 0.116 | 169.90 | Schackman, [PMID 18784465](../SOURCES.md#pmid-18784465); PREDICT-1, [PMID 18256392](../SOURCES.md#pmid-18256392) |

Event costs are 2024 USD (CY2024 Medicare payments, or `inflate_usd` to 2024).

**Worked example:**

| Gene | Hand | Code |
|---|---|---|
| CYP2C19 PM | 0.1 × 0.059 × 0.34 × 23,847.18 = 47.84, so **48**; QALY 0.0040; ROI 0.2; NPV 48/1.03^1.5 − 250 = −204.08 | 48, 0.004, 0.2, −204.08 |
| CYP2C9 IM | **6**; QALY 0.0002 | 6, 0.0002 |
| DPYD IM | **55**; QALY 0.0018 | 55, 0.0018 |

**Match.**

A full `analyze_health_economics` run with eight actionable genes behaved as follows:

- CYP2D6 and CYP3A5 were `cea-refuted`, with value and cost 0.
- NUDT15 collapsed into TPMT's thiopurine benefit.
- The four surviving shared-read rows (VKORC1, UGT1A1, SLCO1B1, TPMT) were each charged an allocated **50.00**.
- HLA-B\*57:01's confirmatory typing was charged 169.90 × 0.02 = **3.40**.

**Outputs:** PGx rows in `findings_with_economics` (`outcome_value`, `qaly_gain`, `cea_*` qualification fields), `pgx_shared_cost_allocation`, and `pgx_value_withheld`. The modeled total reads this same table through `drug_response_rows`.

<a id="a062"></a>
### Registry rewrite of an anchored curated row

**Decision and comparator.** A curated finding whose text routes to a condition anchor is re-valued the way the pooled engine values it.

**Where:** `econ/totals/health_economics.py` (`analyze_health_economics`, the registry loop; `coi_key_for_finding`, `_COI_ROUTES`, `_COI_SIGNAL_ONLY`, `is_signal_only`, `_withheld_value`).

The rewrite happens only after the refusal branches, which are checked in this order:

1. actionable-unvalued;
2. a hypothetical source (Addiction Genetics, Top-Drugs PGx Screen);
3. a source-genre mismatch declared in `src`;
4. a guideline no-change (`modeled_total.guideline_no_change`);
5. a CEA-refuted PGx row;
6. signal-only;
7. a canonical eligibility gate (`econ_status`);
8. `not_valued_reason`;
9. a declared null anchor.

$$
\text{outcome\_value} = \text{round}(p\cdot\text{RRR}_{act}\cdot a_k\cdot \text{COI}_k),\qquad \text{expected\_qaly\_gain} = p\cdot\text{RRR}_{act}\cdot a_k\cdot q
$$

The QALY loss $q$ is the curated per-case figure when it is non-zero, else the anchor's. ROI, NPV and payback are then recomputed.

| Symbol | Value | Tier |
|---|---|---|
| $p$ `baseline_event_probability` | 0.20 (Celiac: `penetrance_celiac_given_dq` 0.03) | assumption |
| $\text{RRR}_{act}$ `actionable_rrr` | 0.30 | assumption |

**Worked example:**

| Anchor | Hand | Expected QALY |
|---|---|---|
| CAD | 0.2 × 0.3 × 0.5 × 85,000 = **2,550** | 0.045 |
| T2D | 0.2 × 0.3 × 1.0 × 85,000 = **5,100** | — |
| Pathogenic | **3,900** | — |
| IronOverload | **1,560** | — |
| Celiac | 0.03 × 0.3 × 0.65 × 14,000 = **82** | — |

The code (computed through the same registry calls) returns the same values. **Match.** These are the "\$2,550" and "\$1,560" figures the code's comments refer to.

**Outputs:** `registry_basis` ("registry", "curated" and the refusal states), `curated_outcome_value`, `coi_key`, `expected_qaly_gain`.

<a id="a063"></a>
### Curated tables: what each holds and the route its rows take

**Where:** `econ/totals/health_economics.py` (the tables, and their producers `_prs_findings`, `_expanded_pgs_findings`, `_hla_findings`, `_carrier_findings` / `_carrier_context_record`, `_interaction_findings`, `_addiction_findings`, `_metal_oxidative_findings`, `_mr_findings`, `_neurochemistry_findings`, `_urologic_findings`, `_clinical_variant_findings`, `_phewas_findings`, `_immunogenetics_findings`, `_wellness_findings`, `_detox_findings`, `_family_planning_findings`, `_top_drugs_findings`, `_gut_findings`, `_apoe_findings`, `_exercise_longevity_findings`).

Every row becomes `_econ_record(V, C, prevalence, qaly_gain)`. Its booked value is then decided by the refusal order above. Columns follow the table's own field contract; for `CARRIER_ECONOMICS`, `prev_*` is a population frequency and never a penetrance.

| Table | Entries (cost / outcome / QALY) | Route at this commit | How established |
|---|---|---|---|
| `PGX_ECONOMICS` | 11 genes (table above) | the probability tree (ACTIVE). Booked per carrier in the run: CYP2C19 48, VKORC1 64, UGT1A1 47, HLA-B\*57:01 28 (cost 3.40 = 169.90 × 0.02, confirmatory), SLCO1B1 4, TPMT 1, each charged an allocated share of 50.00. CYP2D6 and CYP3A5 are `cea-refuted` (value and cost 0). NUDT15 is collapsed into TPMT's thiopurine benefit. | run |
| `PRS_ECONOMICS` | CAD 500/250,000/1.5; T2D 3,600/50,000/0.8; BMI 1,200/30,000/0.4; breast 1,200/120,000/1.8; prostate 800/80,000/1.2; Alzheimer 2,400/200,000/2.0; AF 600/150,000/1.5 | `not-valued-by-policy` (the VOI "Polygenic Risk" text); value None, figures kept | run (CAD, T2D) |
| `EXPANDED_PGS_ECONOMICS` | 7 panels (hypertension, stroke, CKD, MDD, IBD, asthma, RA) | `not-valued-by-policy`. A label-keyed input was refused too; in production the producer keys by slug, so nothing reaches it. | run (stroke) |
| `HLA_ECONOMICS` | B\*58:01, A\*31:01, B\*15:02: all None | `actionable-unvalued`, with the missing inputs named | run (B\*58:01) |
| `CARRIER_ECONOMICS` | HH, VTE, CHEK2 I157T, CF, celiac, PTPN22: affected and carrier columns | The eligibility gate (`EconEligibility.resolve`) comes first. An eligible record keeps the curated figure (`eligible-declared`), because the gate precedes the registry rewrite; a refused one shows None. PTPN22 and CHEK2 p.(Ile157Thr) meet a guideline no-change first. The celiac entry is never emitted as a carrier state. | **inferred from code, not run** (needs declared clinical contexts) |
| `INTERACTION_ECONOMICS` | MTHFR 677TT, 1298CC; HFE C282Y/C282Y 200/60,000/1.5 | MTHFR is `source-genre-mismatch`. HFE is `registry` (IronOverload anchor): 0.2 × 0.3 × 0.65 × 40,000 = **1,560**, with the curated per-case QALY 1.5. | run |
| `APOE_E4_ECONOMICS` | 500/250,000/1.5, recurring | `guideline-no-change`, \$0 (APOE is in `NO_CHANGE_IN_CARE`) | run |
| `VO2MAX_ECONOMICS` | 2,000/40,000/0.5, recurring | **`curated`: booked at the flat figure**, V 40,000, C 2,000 annual, when the caller supplies `vo2max_tier` | run |
| `ADDICTION_ECONOMICS` | alcohol, opioid, nicotine, cannabis, stress | `hypothetical`; value None | run (alcohol, nicotine) |
| `METAL_OXIDATIVE_ECONOMICS` | G6PD 150/20,000/0.4; LRRK2 500/100,000/2.0 | G6PD `not-valued-by-policy`; LRRK2 `guideline-no-change` (\$0) | run |
| `MR_OUTCOME_COSTS` | per-outcome COI (CAD 85,000 … AF 50,000) | `not-valued-by-policy` (`_MR_NOT_VALUED`) | run (CAD) |
| `NEUROCHEMISTRY_ECONOMICS` | COMT, BDNF, DRD2, OPRM1 | COMT and OPRM1 `source-genre-mismatch`; BDNF and DRD2/ANKK1 `guideline-no-change` | run |
| `UROLOGIC_ECONOMICS` | BPH/prostate 600/60,000/1.0; stones 200/15,000/0.2; OAB 300/8,000/0.15; testicular 100/25,000/0.8 | `registry` (Urologic anchor): 0.2 × 0.3 × 0.35 × 25,000 = **525**. The record sets no `gene` field, so the guideline table is not consulted even for CASR, which `NO_CHANGE_IN_CARE` lists. | run (stones, prostate) |
| `PHEWAS_CATEGORY_ECONOMICS` | 8 categories | `not-valued-by-policy` (`_PHEWAS_NOT_VALUED`) | run (lipids) |
| `IMMUNOGENETICS_ECONOMICS` | CCR5, IL28B, HbS | CCR5 `signal-only` (with its no-change reason); IL28B and HbS `source-genre-mismatch` | run |
| `WELLNESS_ECONOMICS` | nutrition, fitness, sleep | `source-genre-mismatch` | run |
| `DETOX_ECONOMICS` | NAT2, PON1, GSTT1 | `source-genre-mismatch` | run |
| `GUT_ECONOMICS` | celiac HLA-DQ2.5/DQ8: 150/0/0.0 | `guideline-no-change`, \$0. The record's genes HLA-DQA1/DQB1 are in `NO_CHANGE_IN_CARE`; the table's comment says "valued through the Celiac anchor". | run |
| `_AFFECTED_CHILD_COST_RETIRED` | — | retired and unused | code |

`_clinical_variant_findings` has its own computation. For a ClinVar P/LP variant in a gene with an anchor (`econ/parameters/gene_anchors.py`):

- the penetrance is the quoted figure for the person's sex, ascertainment-corrected and converted to 10 years from the observed age;
- `prevalence` = $p\cdot$RRR;
- `outcome_value` = anchor outcome × (0.50 homozygous, 0.25 otherwise);
- the QALY gain is the anchor condition's registry loss;
- the cost is the in-window protocol where sourced.

The cancer and iron anchors themselves are documented by the other drafters.

**Worked example:** routing only. The anchored values are in the previous entry.

<a id="a064"></a>
### Cohort projection: clinic and payer views

**Decision and comparator.** A population of $N$ members, each carrying each credited finding at its prevalence, acting versus not.

**Where:** `econ/totals/health_economics.py` (`_corrected_cohort_items`, `_cohort_totals`, `scale_to_clinic`, `scale_to_payer`, `_cohort_credited_ids`, `COHORT_NOT_VALUED`, `CLINIC_REVENUE_MONTHLY` = 500, `CLINIC_GROSS_MARGIN` = 0.85, `DEFAULT_CLINIC_PATIENTS` = 100, `DEFAULT_PAYER_MEMBERS` = 100,000). Capability `cohort_refusal_invariant` **ACTIVE**.

Per item, after the refusal predicate (`econ.pathways.pathway.economic_refusal`):

$$
\text{avoided} = V_{raw}\cdot m\cdot d\cdot a,\qquad Q = Q_{raw}\cdot d\cdot a,\qquad \text{spend} = C\cdot a
$$

The raw values come from the anchor ($p\,\text{RRR}\,\text{COI}$ and $p\,\text{RRR}\,q$) when the text routes to one, else from the curated $V$ and $Q$. $a$ is the category's adherence (`_CATEGORY_ADHERENCE`). The items are then passed through correlated-target deduplication.

The totals:

$$
\text{cost} = \sum_i N\pi_i\,\text{spend}_i,\qquad \text{benefit} = \sum_i N\pi_i\,\text{avoided}_i,\qquad \text{QALYs} = \sum_i N\pi_i Q_i
$$

$$
\Delta C = \text{cost}-\text{benefit},\qquad \text{CPQ} = \Delta C/\text{QALYs}\ (\text{suppressed if dominant})
$$

Only items whose canonical benefit id the ledger credits are admitted (`qualified_only=True`). With none admitted, every total is None. For the clinic, payback = per-patient cost/(500 × 0.85) months; this business assumption is reported apart.

**Worked example (correction arithmetic):** a curated Wellness item: $V$ 1,000, $Q$ 0.01, $C$ 100, π 0.2, lifestyle $a$ = 0.35.

- avoided = 1,000 × 0.6 × 0.862609 × 0.35 = 181.15;
- $Q$ = 0.003019;
- spend = 35;
- net = **448.06**.

The code returns 181, 0.003, 35 and 448. **Match.** With `qualified_only=False`, $N$ = 100,000 gives cost 700,000, benefit 3,620,000 and 60.0 QALYs, dominant.

**Outputs:** `clinic_dashboard`, `payer_impact` (`total_*`, `cost_per_qaly`, `net_cash`, `per_finding`, `not_projected`, `correction`).

<a id="a065"></a>
### The personal ten-year sheet

**Decision and comparator.** Acting on the person's monetizable results versus not, over 10 years, with the cash and health sides kept apart.

**Where:** `econ/totals/health_economics.py` (`analyze_personal_economics`, `personal_terms`, `curated_projection`, `cash_perspectives`, `_adherence_for_category`, `_CATEGORY_ADHERENCE`, `VALUE_PER_QALY`, `personal_horizon_years`, `_midpoint_discount`, `_ANALYSIS_COST`, `_T2D_COST`, `_T2D_QALY`, `_DPP_RRR`, `_DPP_COST_10YR`, `_PREDIAB_PROGRESSION_10YR`, `PREVENT_EVIDENCE_STATE`). Production.

Each item is computed by `personal_terms`:

$$
\text{avoided} = A\,m\,d\,a,\qquad \text{qaly\_value} = Q\,\lambda\,d\,a,\qquad \text{intervention} = I\,a
$$

$$
\text{net} = \text{avoided}+\text{qaly\_value}-\text{intervention}
$$

$a$ = 1 for an intention-to-treat effect, and $d$ = $(1.03)^{-5}$, frozen at import.

Totals are taken after exact-key and correlated-target deduplication:

$$
\text{downstream cash} = \sum\text{avoided} - \sum\text{intervention},\qquad \text{full program} = \text{downstream} - 700
$$

The verdict is chosen in this order:

1. "not evaluated" if there are no items;
2. "cost-saving" if the full program > 0;
3. "cost-saving from the downstream perspective only" if downstream > 0;
4. "cost-effective" if net > 0;
5. otherwise "not cost-effective".

The value per analysis dollar is net/700, and the band is ±50%, illustrative only.

**What reaches it.** Every `_econ_record` row goes to `not_monetized`, because the parametric path is the canonical value. Only items the function synthesizes itself are priced:

- **Prediabetes** (glucose 100–125 or an HbA1c/glucose flag): avoided = 0.35 × 85,000 × 0.34; Q = 0.35 × 2.0 × 0.34; cost 3,000; ITT (a = 1).
- **A measured PhenoAge acceleration > 0:**
  - the baseline mortality is ${1-\exp(-e^{L}/0.00553)}$, with $L = (\text{chrono}-141.50225)\times0.090165$;
  - excess = measured − baseline;
  - $Q$ = |excess| × 15; avoided = |excess| × 40,000; intervention 1,500.

The PREVENT ASCVD row is withheld by policy.

| Symbol | Value | Status |
|---|---|---|
| progression 10 y, T2D cost, QALY, program cost | 0.35, 85,000, 2.0, 3,000 | literals (no source on the row) |
| DPP 10-year RRR | 0.34 | DPPOS, [PMID 19878986](../SOURCES.md#pmid-19878986) |
| PhenoAge remaining QALYs, cost multiplier, program cost | 15; 40,000; 1,500 | literals |
| analysis cost | 700 | literal (load-bearing for the verdict) |

**Worked example:**

- `personal_terms`("Pharmacogenomic / genomic", A 1,000, Q 0.01, I 100) gives avoided 1,000 × 0.6 × 0.862609 × 0.5 = 259, qaly_value 431, intervention 50, net **640**. The code returns the same.
- Prediabetes gives avoided 5,235, qaly_value 20,530 and net **22,765**. The code returns the same.
- `cash_perspectives`(500, 200, 700, 4,000) gives downstream 300 and full program −400, so "cost-saving from the downstream-management perspective only". The code returns the same.

**Match.**

**Outputs:** `personal_economics` (`items`, `not_monetized`, `total_*`, `downstream_cash_impact`, `full_program_cash_impact`, `verdict`, `scope_disclosure`, `efficacy_net`, `adherence_drag`). Separate from the modeled total.

<a id="a066"></a>
### Cost-consequence table (no aggregation)

**Where:** `econ/totals/health_economics.py` (`build_cost_consequence_analysis`). It lays each cost and consequence side by side in natural units. No equation beyond reading the personal sheet's items.

---

<a id="a067"></a>
## A9. The projected personal total (`econ/totals/projected_value.py`)

<a id="a068"></a>
### Projected personal total, beside the uncounted findings

**Decision and comparator.** Beside each finding the report does not count: its sound value, or why none exists, and what GenomeLens projects on its own assumptions.

**Where:** `econ/totals/projected_value.py` (`projected_values`, `entry_for`, `held_entry`, `_population_projection`, `STATES`, `POINTER_STATES`, `INPUT_QUALITY`, `assumption_effect`). Production module. No `econ/` call site was found (it is consumed outside `econ/`). It calls `health_economics.curated_projection`, which is `personal_terms` applied to curated outcome × prevalence.

$$
\text{projected total} = \text{evidence\_supported\_value} + \text{research\_value} + \sum_{e\,\in\,\{\text{ASSUMPTION\_BASED},\ \text{CONDITIONAL}\}} v_e
$$

The terms in the sum:

- A CONDITIONAL entry's $v$ = `value_if_context` × `PROPOSED_TEN_YEAR_P_RX` for the matching drug.
- A POPULATION_AVERAGE entry = the per-tested NMB × $p_{rx}$. It is shown but not summed.
- Pointer states (VALUED_BY_DECISION, COUNTED_ELSEWHERE, REPRODUCTIVE) add nothing.
- Measured nulls and guideline no-change entries are \$0.
- CALL_NOT_ESTABLISHED and HELD entries are shown, not summed.

**Worked example:** the end-to-end build, plus one uncounted curated row: COMT, curated outcome \$15,000, QALY 0.3, prevalence 0.25, cost \$200, pharmacological adherence 0.5, refused.

- Hand, `personal_terms`: avoided round(3,750 × 0.6 × 0.862609 × 0.5) = 970; QALY value round(0.075 × 10⁵ × 0.862609 × 0.5) = 3,235; intervention 100; net round(4,105.21) = **4,105**.
- Hand, total: 18.34 + 75.05 + 4,105 = **4,198.39**.
- Code: an ASSUMPTION_BASED entry of 4,105.0, a total of 4,198.39, and `share_on_assumptions` 0.9956.

**Match.** COMT is in `NO_CHANGE_IN_CARE`, but this synthetic modeled total carried no COMT no-change row, so the entry was not set to COMPUTED_ZERO. The projection keys on the modeled total's rows, not on the gene table.

**Outputs:** `projected_values` (`entries[]`, `total` with `share_on_assumptions`, `not_the_headline` True). It is never the evidence headline.

---

<a id="a069"></a>
## A10. Decision-level economics (`econ/decisions/`)

<a id="a070"></a>
### Information-set valuation and the symmetric (Shapley) attribution

**Decision and comparator.** One health decision valued under four states of knowledge: neither input, genome only, bloodwork only, both.

**Where:** `econ/decisions/decision_economics.py` (`Valuation`, `Action.nmb`, `Decision.current_best_action`, `Decision.action_value`, `CandidateInformation.net_information_value`, `CostCeiling`). Production module. Used by `econ/decisions/decision_registry.py`.

$V(S)$ is the expected NMB of the best action given $S$. From it:

$$
IV_{G|B} = V(G{+}B)-V(B),\qquad IV_{B|G} = V(G{+}B)-V(G),\qquad J = V(G{+}B)-V(I_0)
$$

$$
\text{interaction} = IV_{G|B}+IV_{B|G}-J
$$

$$
\phi_G = \tfrac12[V(G)-V(I_0)]+\tfrac12[V(G{+}B)-V(B)],\qquad \phi_B = \tfrac12[V(B)-V(I_0)]+\tfrac12[V(G{+}B)-V(G)],\qquad \phi_G+\phi_B = J
$$

The action and information terms:

- Action value = NMB(chosen) − NMB(comparator action).
- A candidate test's net value = EVSI − test cost − downstream cost. It is `None` if any term is absent.
- A `CostCeiling` is a bound on an unpriced action's price. It is never a value.

**Worked example:** V(I₀) 0, V(G) 100, V(B) 60, V(G+B) 120 give φ_G = 50 + 30 = 80, φ_B = 30 + 10 = 40, and interaction −40. The code returns 80.0, 40.0 and −40.0. **Match.**

**Outputs:** `decisions` block (VOI), with `symmetric_attribution`, `iv_*`, `action_value` and `cost_ceiling`.

<a id="a071"></a>
### The PGx decision registry, for a person already sequenced

**Decision and comparator.** For each drug-gene pathway: the drug choice knowing the genotype versus the choice without it.

**Where:** `econ/decisions/decision_registry.py` (`pgx_decisions`, `all_decisions`, `WTP` = 100,000). Production. Called by `econ/voi/value_of_information.py`. `hfe_decision` is iron (a phlebotomy cost ceiling) and `cascade_decision` is reproductive; both belong to the other drafters.

The two actions follow the `DrugGenePathway` chain (A11):

- **Usual:** cost $p\,C$, QALY $-p\,L$.
- **Alternative:** cost $C_{act}+C_{harm}+p(1-\text{rrr}_{eff})C$, QALY $-p(1-\text{rrr}_{eff})L - Q_{harm}$, where $\text{rrr}_{eff}$ = rrr if the phenotype is actionable, else 0.

Both are scaled by the pathway's `population_p_rx` unless the drug is currently taken. Then:

$$
V(I_0) = V(B) = NMB(\text{usual}),\qquad V(G) = V(G{+}B) = \max\big(NMB(\text{usual}),\ NMB(\text{alt})\big)\ \text{if actionable}
$$

A pathway whose effect is not established (NUDT15) is BLOCKED_LINKS, with no value. With no call, there is no value.

**Worked example:** CYP2C19 PM, not taking clopidogrel, so scaled by 0.10. The per-carrier chain NMB is 139.36, so $IV_G$ = 0.10 × 139.36 = **13.94**. The code returns $IV_{G|B}$ 13.936, action value 13.94, φ_G 13.936.

The other pathways: abacavir 0.02 × 6,217.22 = 124.34 (code 124.34); DPYD 0.03 × 7,829.02 = 234.87 (code 234.87). **Match.**

**Outputs:** `decision_economics` entries per pathway. Not in the modeled total.

---

<a id="a072"></a>
## A11. Pharmacogenomic pathways (`econ/pathways/pgx/`, `econ/research/`)

<a id="a073"></a>
### Drug-gene pathway chain, per carrier facing the prescribing decision

**Decision and comparator.** For one carrier about to be prescribed: the alternative (a different drug or dose) versus the standard drug. No prescription probability is applied.

**Where:** `econ/pathways/pgx/pgx_pathways.py` (`DrugGenePathway`, `DRUG_GENE_PATHWAYS`, `CLOPIDOGREL_COMPONENTS`, `CLOPIDOGREL_*`, `ABACAVIR_*`, `DPYD_*`, `_usd2024`). Production. Used by `econ/decisions/decision_registry.py`, `econ/methods/hema.py` (`model_comparisons`) and `econ/totals/health_economics.py` (`_pathway_effect_missing`).

$$
\Delta C = C_{act}+C_{harm}-\text{rrr}\,p\,C_{ev},\qquad \Delta Q = \text{rrr}\,p\,L-Q_{harm},\qquad NMB = \Delta Q\lambda-\Delta C
$$

All dollar figures are **2024 USD**, from `econ/parameters/currency.py` (`inflate_usd`, CPI-U medical care).

**Derived constants:**

- **Clopidogrel act cost.** ${12\times(360-10)=4{,}200}$ (2016) → 5,107.31 (2024), × the ITT uptake 764/903 = **4,321.13**.
- **Clopidogrel event.** QALY and cost per event are the component-weighted means: (8 × 10.46 + 18 × 1.694 + 8 × 1.694 + 5 × 2.321 + 31 × 0.012)/70 = **1.9957** QALY and **\$23,847.18**. The stroke component QALY = 0.12 × (0.85 − 0.650)/(0.85 − 0.704) × 14.12 = 2.321.
- **Abacavir.** Event cost = 0.585 × 105 + 0.408 × 3,566 + 0.007 × 31,999 = 1,740.35 (2006) → 2,918.89. Act cost = 169.90 + 4 × 12 × $a(7.9)$, restated = **728.75**.
- **DPYD.** Event cost = 4,977 (2020) → 5,408.31; act cost 100 (declared).

| Pathway | $C_{act}$ | $p$ | rrr | $C_{ev}$ | $L$ | harm (cost, QALY) | Source as cited |
|---|---|---|---|---|---|---|---|
| CYP2C19 / clopidogrel → prasugrel or ticagrelor | 4,321.13 | 0.059 | 0.34 | 23,847.18 | 1.9957 | 19.88, 1.38e−5 | TAILOR-PCI [PMID 32840598](../SOURCES.md#pmid-32840598); Limdi [PMID 32042096](../SOURCES.md#pmid-32042096); Ingraham [PMID 37045502](../SOURCES.md#pmid-37045502); Vilain [PMID 42500430](../SOURCES.md#pmid-42500430) |
| HLA-B*57:01 / abacavir | 728.75 | 0.479 | 1.0 | 2,918.89 | 0.116 | 6.83, 1.75e−5 | Schackman [PMID 18784465](../SOURCES.md#pmid-18784465) |
| DPYD / fluoropyrimidines | 100 | 0.73 | 0.466 | 5,408.31 | 0.179 | 0, 0 | Brooks [PMID 35668003](../SOURCES.md#pmid-35668003) |
| TPMT / thiopurines | 100 | 0.229 | 0.89 | 117.53 | 0.033 | 0, 0 | TOPIC [PMID 26072396](../SOURCES.md#pmid-26072396) |
| NUDT15 / thiopurines | 100 | 0.113 | 0 (fit MISSING) | 3,121 | 0.033 | 0, 0 | [PMID 40548539](../SOURCES.md#pmid-40548539) |

**Worked example:**

| Pathway | Hand | Code |
|---|---|---|
| CYP2C19 | ΔC = 4,321.13 + 19.88 − 0.34 × 0.059 × 23,847.18 = 3,862.64; ΔQ = 0.34 × 0.059 × 1.9957 − 0.0000138 = 0.040020; NMB = **139.36** | 3,862.64, 0.040020 |
| Abacavir | ΔC −662.57, ΔQ 0.055547, NMB **6,217.22** | same |
| DPYD | ΔC −1,739.80, ΔQ 0.060892, NMB **7,829.02** | same |

**Match.**

**Scenarios in the same module.**

- **`dpyd_variant_payoffs`**: per variant, $p_v\,\text{rrr}_v(L\lambda + C_{ev}) - C_{act} - C_{harm} - Q_{harm}\lambda$. The code returns *2A 11,049.01; *13 11,554.16; D949V 6,678.48; HapB3 66.79.
- **`clopidogrel_lifetime_scenarios`**:
  - base 139.36;
  - with survivor costs −198.44;
  - HR 0.43 → 3,171.13; HR 1.02 → −4,606.02;
  - cumulative HR 0.61 → 1,756.90;
  - break-even QALY per CV death 9.85.
- **`abacavir_switch_scenarios`**:
  - published 2006 gap 6,217.11;
  - generic 2024 swap 9,422.56;
  - Biktarvy-for-Triumeq −10,268.27;
  - break-even extra drug cost 81.34 per month.

**Outputs:** the per-carrier chain feeds `decision_registry`, `hema.model_comparisons` and the qualification records. No chain figure enters the modeled total.

<a id="a074"></a>
### PGx value qualification and CEA resolution (gates)

**Where:** `econ/pathways/pgx/pgx_value_qualification.py` (`QUALIFICATION`, `resolve_cea_status`, `economic_value_must_be_refused`, `EvidenceTier`, `ValueQualification`) and `econ/pathways/pgx/pgx_cea_resolution.py` (`KEYS`, `resolve`, `priceable`, `may_monetise_health`, `may_monetise_cost`, `p_rx_divergences`). Production. Called by `econ/totals/health_economics.py` (`_pgx_findings`, the refusal loop) and `econ/totals/modeled_total.py` (`_pgx_effect_citation`).

**The rules.**

- A PGx row's value is zeroed only when its status is ACTUALLY_UNSUPPORTED (`economic_value_must_be_refused`).
- `priceable(key)` requires three things, checked in order: a supported effect (`intervention_effect.may_publish`); a sourced cost or utility; and a sourced exposure.
- `p_rx_divergences` reports the per-carrier value at the production $p_{rx}$ beside the proposed ten-year $p_{rx}$. For example, CYP2C19 prints 48 at 0.10 against 10 at 0.02.

| Gene | Evidence tier | Status | Refused? |
|---|---|---|---|
| CYP2C9 | `RANDOMISED_CONCURRENT` | `RESEARCH_GAP` | no |
| VKORC1 | `NO_ESTIMATE` | `RESEARCH_GAP` | no |
| CYP2C19 | `RANDOMISED_CONCURRENT` | `DEFENSIBLE_PROVENANCE_NOT_CANONICALLY_WIRED` | no |
| CYP2D6 | `ESTIMAND_INVALID` | `ACTUALLY_UNSUPPORTED` | **yes** |
| CYP3A5 | `MEASURED_NULL` | `ACTUALLY_UNSUPPORTED` | **yes** |
| TPMT | `RANDOMISED_CONCURRENT` | `DEFENSIBLE_PROVENANCE_NOT_CANONICALLY_WIRED` | no |
| NUDT15 | `NO_ESTIMATE` | `RESEARCH_GAP` | no (books 0 through the MISSING fit) |
| SLCO1B1 | `NO_ESTIMATE` | `RESEARCH_GAP` | no |
| DPYD | `PROSPECTIVE_MATCHED_DENOMINATOR` | `DEFENSIBLE_PROVENANCE_NOT_CANONICALLY_WIRED` | no |
| UGT1A1 | `PROSPECTIVE_MATCHED_DENOMINATOR` | `DEFENSIBLE_PROVENANCE_NOT_CANONICALLY_WIRED` | no |
| HLA-B\*57:01 | `RANDOMISED_CONCURRENT` | `DEFENSIBLE_PROVENANCE_NOT_CANONICALLY_WIRED` | no |

**Worked example:** the table is the code's output (`resolve_cea_status`).

<a id="a075"></a>
### Usual-care comparator arms for CYP2C19 (TAILOR-PCI and POPular Genetics)

**Where:** `econ/pathways/pgx/usual_care_comparator.py` (`COMPARATOR_ARMS`, `US_P2Y12_MIX`, `compare_to_popular_genetics`, `Comparability`). Production module. Cited in `engine.cheers_checklist`.

The registry holds two arms:

- **TAILOR-PCI** (conventional clopidogrel): no CEA quantities.
- **POPular Genetics** (universal potent P2Y12): +0.00898 QALY and EUR −725.55 per patient. Its price year is unstated and it discounts 4% / 1.5%, so it is *not transferable without rebasing*.

The US mix is clopidogrel 0.552, potent P2Y12 0.448. `compare_to_popular_genetics` reports the direction and the magnitude ratios. Magnitude is supported only if the comparison is DIRECTLY_COMPARABLE. Sources: [PMID 32840598](../SOURCES.md#pmid-32840598), [PMID 34490590](../SOURCES.md#pmid-34490590).

**Worked example:** none (a registry).

<a id="a076"></a>
### Conditional two-arm PGx model (tools only)

**Decision and comparator.** Genotype-guided selection or dose versus usual care, conditional on the drug being prescribed.

**Where:** `econ/research/conditional_pgx_model.py` (`build`, `Arm`, `ConditionalPgxResult`, `_effect_status`, `_PATHWAY_FOR_GENE`). Module **TOOL_ONLY**. Imported by `econ/research/pathway_model_selection.py`.

$$
\Delta C = T - C_{adr}\,p_{adr}\,\text{rrr},\qquad \Delta Q = q\,p_{adr}\,\text{rrr},\qquad NMB = \lambda\Delta Q-\Delta C,\qquad E = p_{rx}\cdot NMB
$$

rrr is the *published* effect from `intervention_effect.effective_rrr`, and `reportable_nmb` is None unless the gate is SUPPORTED. A missing component returns INSUFFICIENT_COMPONENTS with a zero arm.

**Worked example:** TPMT with the `PGX_ECONOMICS` spec: rrr 0.89 (published), $p$ 0.229, $C$ 117.53, $q$ 0.033, $T$ 200.

- Hand: ΔC = 200 − 117.53 × 0.229 × 0.89 = 176.05; ΔQ = 0.033 × 0.229 × 0.89 = 0.0067257; NMB = **496.53**.
- Code (imported, not run as a tool): 176.046, 0.0067257, 496.527, effect supported, CONDITIONAL_ON_EXPOSURE.
- At $p_{rx}$ 0.03, $E$ = 14.90.

**Match.** For CYP2C19 the code returns INSUFFICIENT_COMPONENTS, because there is no published RRR (the effect is not significant).

<a id="a077"></a>
### Linked-evidence value of an avoid-the-drug or dose-change decision (tests only)

**Where:** `econ/research/linked_evidence.py` (`LinkedDecision`, `Component`, `evaluate`, `_at`). Module **TEST_ONLY**.

$$
\text{averted} = R\cdot E,\qquad \Delta Q = \text{averted}\cdot q - Q_{sw},\qquad \Delta C = C_{sw} - \text{averted}\cdot C_{ev}\cdot \text{cf},\qquad V = \Delta Q\lambda - \Delta C
$$

$E$ is 1 for complete avoidance (AVOID_DRUG only), and the measured or assumed value otherwise. The two research outputs:

$$
\text{headroom} = V(E{=}1),\qquad E^* = \frac{C_{sw}+Q_{sw}\lambda}{R\,(q\lambda + C_{ev}\,\text{cf})}
$$

**Worked example:** none run (no production instance).

---

<a id="a078"></a>
## A12. Cardio, testing and eye pathways

<a id="a079"></a>
### Expected value of measuring lipids (perfect information on TC and HDL)

**Decision and comparator.** A statin versus no statin for a person whose lipids are not yet measured. The question is the value of measuring them.

**Where:** `econ/pathways/cardio/lipid_evsi.py` (`evaluate`, `stratum_key`, `LipidEvsi`, `design_uncertainty` (raises NotImplementedError), `PANEL_CPT`, `TC_RANGE`, `HDL_RANGE`). Production. Called by `econ/voi/value_of_information.py`.

The predictive distribution is the NHANES 2021–2023 lipid prior (`data/nhanes/lipid_prior_2021_2023.json`): states $i$ with survey weights $p_i$ in the age-decade × sex stratum, truncated to PREVENT's domain. For each state, $R_i$ = the PREVENT 10-year ASCVD risk (`wellness.bloodwork.prevent_ascvd_10yr_detailed`), and:

$$
NB_{none,i} = -R_i\,\ell,\qquad NB_{statin,i} = -C_s - R_i(1-\text{rrr})\,\ell,\qquad \ell = \text{COI}_{MACE} + L_{MACE}\lambda
$$

$$
V_{cur} = \max_a\sum_i p_i NB_{a,i},\qquad V_{info} = \sum_i p_i\max_a NB_{a,i},\qquad \text{EVPPI} = \max(0,\ V_{info}-V_{cur})
$$

$$
\text{net} = \text{EVPPI} - 13.09
$$

13.09 is CPT 80061 at the CMS 2024 rate, excluding venipuncture. The decision threshold is $R^* = C_s/(\text{rrr}\,\ell)$.

| Symbol | Value | Tier | Source |
|---|---|---|---|
| $C_s$ `cost_statin_10yr` | 500 | derived | GoodRx |
| rrr `statin_rrr_primary` | 0.275 | derived | [PMID 35997724](../SOURCES.md#pmid-35997724) |
| $\ell$ | 85,000 + 1.5 × 100,000 = 235,000 | derived | `coi_mace` [PMID 36695182](../SOURCES.md#pmid-36695182); `qaly_loss_mace` |

**Worked example:** $R^*$ = 500/(0.275 × 235,000) = **0.7737%**, and the code's threshold is 0.007737. **Match.** The module docstring prints 500/(0.27 × 235,000) = 0.79%, which used 0.27.

The EVSI itself was not reproduced: it needs the PREVENT evaluation of every NHANES state.

**Outputs:** `lipid_evsi` (`evppi_on_measured_lipids`, with `evsi` as a deprecated alias; `net_information_value`, `probability_decision_changes`, `risk_chain_evidence_state`). Not in a total.

<a id="a080"></a>
### PREVENT input-domain check (support code)

**Where:** `wellness/prevent_domain.py` (`check_domain`, `CONTINUOUS_BOUNDS`, `IMPOSSIBLE`, `BINARY_INPUTS`; moved from `econ/pathways/cardio/` on 2026-11-15, the old paths are aliases). Production module. Called from `wellness/bloodwork.py`. Not a model: it refuses inputs outside PREVENT's fitted bounds.

<a id="a081"></a>
### Replacement value of the billable assays a genome displaces

**Decision and comparator.** Buying each clinical assay one at a time versus reading it from a 30x genome. This is valid only if the assays were clinically indicated (`conditional_on_indication` True).

**Where:** `econ/pathways/testing/test_substitution.py` (`substitution_value`, `SUBSTITUTED_TESTS`, `SubstitutedTest`). Production. Capability `replacement_testing_economics` **ACTIVE_UNDECLARED**. No `econ/` call site was found; the JSON records the production caller.

$$
\text{total} = \sum_{t\,\in\,\text{usable}} \text{rate}_t
$$

A test is usable when the input is WGS, the engine performs the assay (or the run performed it), and, if the test requires reads, reads are present. A chip input gives 0.

| CPT | Assay | Rate (CLFS 2025-04-01 to 2026-03-31, unverified transcription) | Needs reads | Claimed by default |
|---|---|---|---|---|
| 81226 | CYP2D6 full gene | 450.91 | yes | no |
| 81379 | HLA class I high resolution | 335.38 | yes | no |
| 81225 | CYP2C19 | 291.36 | no | yes |
| 81227, 81231, 81247, 81335 | CYP2C9, CYP3A5, G6PD, TPMT | 174.81 each | no | yes |

**Worked example:**

- WGS without reads: 291.36 + 4 × 174.81 = **990.60**.
- With reads and both read-level assays performed: **1,776.89**.
- Chip: **0**.

The code returns all three. **Match.**

**Added 2026-11-07 (decision D-040).** Twenty more rows, read from the CMS Clinical Laboratory Fee Schedule file itself (`PUF_CLFS_CY2026_Q3V1.csv`, CY2026 Q3; `data/econ/read_assay_rates.json`, built by `tools/builders/build_read_assay_rates.py`): the "abnormal alleles" assay of each repeat-expansion locus that has a dedicated code (19 loci; $137.00 each, FMR1 $57.04) and the whole mitochondrial genome sequence with heteroplasmy detection (CPT 81460, $1,287.00). None is claimed by default (`engine_performs` False). A run claims a repeat code only when its repeat scan produced a confident or lower-bound call at that locus, and 81460 only when its mitochondrial scan reached 100x mean depth (`performed_from_scans`). The characterization codes, the mitochondrial large-deletion code (81465), loci with no code of their own (C9orf72, NOP56, JPH3, RFC1 and others) and clonal hematopoiesis claim nothing. The figures above are unchanged for any run with no repeat or mitochondrial scan. The same file prices the confirming test shown beside a finding (a cost of the next step, not a benefit, added to no total): the locus's characterization code, CPT 81460 for a mitochondrial variant, CPT 81450 (a 5-50 gene hematolymphoid panel, $759.53) for a clonal-hematopoiesis driver.

**Outputs:** `replacement_testing` (`total_usd`, `read_level_usd`, `callset_usd`, `tests[]`). Reported beside the cost-utility result and never added to it.

<a id="a082"></a>
### Keratoconus from WGS: absolute risk and the early-detection ceiling

**Decision and comparator.** Corneal surveillance (topography, with or without an exam) to find keratoconus early, versus usual presentation. This is a ceiling, not a base case; nothing enters the person's total.

**Where:** `econ/pathways/eye/keratoconus_wgs.py` (`calibrate`, `tier_risks`, `risk_at_percentile`, `ceiling_value`, `programme_cost`, `schedule`, `impact`, `person_assessment`, `INPUTS`, `CPT`, `PROGRAMS`, `WTP`, `DISCOUNT`). Production. No `econ/` call site was found; it is consumed outside `econ/`.

The risk model is $r(z) = \text{expit}(a + bz)$ with $z\sim\mathcal N(0,1)$ and $b = \ln \text{OR}_{SD}$. The intercept $a$ is solved by bisection so that $\int r(z)\phi(z)dz$ = prevalence (4,001-point grid on ±8). The top-$f$ tier risk is the conditional mean above $z_{1-f}$, and the implied AUC is computed on the same grid.

The ceiling for a person of age $a_0$:

$$
v = R\cdot s_{late}\,(q\lambda + S)\,(1+r)^{-(\max(31,a_0)-a_0)}
$$

$S$ is Lindstrom's saving restated 2019 → 2024 using `modeled_total.CPI_MEDICAL_CARE`. The program cost:

$$
PV = \sum_{\text{rounds}} (\text{topography} + \text{exam})(1+r)^{-(a-a_0)}
$$

The first exam is a new-patient visit, and every round runs to the window end of 40. The break-even share is cost/ceiling.

| Symbol | Value | Tier | Source |
|---|---|---|---|
| prevalence | 0.00138 (0.000545–0.00265) | published | [PMID 31498247](../SOURCES.md#pmid-31498247), [PMID 3513592](../SOURCES.md#pmid-3513592), [PMID 28039037](../SOURCES.md#pmid-28039037) |
| OR per SD | 2.28 (2.14–2.86) | published | [PMID 39535071](../SOURCES.md#pmid-39535071), [PMID 35446358](../SOURCES.md#pmid-35446358), [PMID 33649486](../SOURCES.md#pmid-33649486) |
| CXL QALY gain | 1.88 (Lindstrom) – 2.97 (Rapuano) | published | [PMID 33210975](../SOURCES.md#pmid-33210975), [PMID 40981503](../SOURCES.md#pmid-40981503) |
| CXL saving | 8,677 (2019) → 2024; 38,897 (2025) | published | same |
| share severe at presentation | 0.818 | published | [PMID 42540651](../SOURCES.md#pmid-42540651) |
| treatment age | 31 | published | [PMID 33210975](../SOURCES.md#pmid-33210975) |
| window end | 40 | assumption | [PMID 28039037](../SOURCES.md#pmid-28039037) |
| CPT 92025 / 92004 / 92014 | 37.07 / 149.64 / 127.26 | CY2026 PFS | CMS |

**Worked example:** 95th percentile, age 25.

- Risk 0.0038076 (1 in 263), so ceiling = 0.0038076 × 0.818 × (188,000 + 8,677 × 563.841/498.413) × 1.03⁻⁶ = **515.99**. The code returns 515.99.
- Biennial exam plus topography 25–39: PV = **1,101.14**. The code returns 1,101.14.
- The model's top-decile risk is 0.004456 (OR versus the rest 4.31, implied AUC 0.720), against the published top-decile OR of 3.85.

**Match.**

**Outputs:** `keratoconus` assessment (tiers, programs, `net_at_ceiling`, `break_even_share`, rare-variant flags). Never priced into a total.

---

<a id="a083"></a>
## A13. The lifetime package (`econ/lifetime/`)

Module classes: `mortality`, `integration`, `dataset_registry`, `archetype_scorecard` and `brca1.states` are **TOOL_ONLY**; `survival`, `outputs`, `composed_mortality` and `brca1.decision_problem` / `penetrance` / `mortality_hr_audit` are **TEST_ONLY**. Capability `lifetime_brca1_model` is TOOL_ONLY. None of these feeds a production figure.

<a id="a084"></a>
### Background mortality loader (SSA 2023 period life table)

**Where:** `econ/lifetime/mortality.py` (`dataset`, `qx_table`, `qx_for_age`, `published_ex`). It verifies the SHA-256 of the CSV against its provenance on load, refuses a missing file, and refuses any age not in the table. It has no fallback hazard. $q_x$ is the annual probability of death.

<a id="a085"></a>
### Survival and life-years (trapezoidal life-table convention)

**Where:** `econ/lifetime/survival.py` (`survival_curve`, `life_years`, `delta_life_years`) and `econ/lifetime/integration.py` (`weights`, `integrate`, `CycleCorrection`, `validate_weights`).

$$
S_0 = 1,\qquad S_{t+1} = S_t\,(1-q_{a+t})
$$

$$
LY = \sum_t w_t\,S_t\,(1+r)^{-t} + S_{last}\,e_{last}\,(1+r)^{-n}
$$

The trapezoid weights are $w_0=w_n=\tfrac12$ and $w_i = 1$ otherwise. The tail term is optional. Three alternative weight rules are available for cross-checks:

- **Textbook Simpson:** $\tfrac13, \tfrac43, \tfrac23, \ldots$, even $n$ only.
- **Legacy DARTH:** `engine.simpson_weights`.
- **None:** no correction.

`validate_weights` requires $\sum w = n$. `delta_life_years` refuses curves of different sex, start age or terminal age.

**Worked example:** reconstructed $e_{50}$, undiscounted with the published tail:

- male **29.9013** against the published 29.90;
- female **33.4535** against the published 33.45.

At 3% the values are 18.95 and 20.47. **Match** (reproduces the publisher's column).

<a id="a086"></a>
### Lifetime result types and their NMB

**Where:** `econ/lifetime/outputs.py` (`net_monetary_benefit`, `LifeYearsResult`, `QalyResult`, `IncrementalCostResult`, `headline_only`, `aggregate`).

$$
NMB = \lambda\,\Delta Q - \Delta C
$$

The function refuses mixed perspectives or discount rates. The status is the weaker of the two components.

<a id="a087"></a>
### Composed mortality effect (DPYD treatment-related death)

**Where:** `econ/lifetime/composed_mortality.py` (`ComposedMortalityEffect`, `DPYD_TREATMENT_RELATED_DEATH`). The point estimate is the product of the components. Any assumption component caps the result at scenario tier, and a component with no interval blocks the PSA.

**Worked example:** case fatality 0.023 (13/566, Sharma 2021, [PMID 34506675](../SOURCES.md#pmid-34506675)) × dose-reduction effect 0.90 (assumption) = **0.0207** deaths averted per carrier. The code's `point_estimate` returns 0.0207. **Match.**

The object's own `equation` string reads "per_carrier_case_fatality x (1 - dose_reduction_effect)", which would give 0.0023 (see the checklist).

<a id="a088"></a>
### BRCA1 lifetime model components (tests and tools only)

**Where:** `econ/lifetime/brca1/penetrance.py` (`PenetranceCurve.cumulative_to`, `conditional_remaining_risk`, `annual_hazard`, `BREAST`, `OVARIAN`); `econ/lifetime/brca1/states.py` (`advance`, `hazard_to_probability`, `CycleHazards`, `check_occupancy`); `econ/lifetime/brca1/decision_problem.py`; `econ/lifetime/brca1/mortality_hr_audit.py`.

**Penetrance.** $F(x)$ interpolates linearly between the published anchors (breast at 30/40/50/60/70/80: 0.029, 0.192, 0.395, 0.525, 0.646, 0.692; ovarian at 40–80: 0.025 … 0.544; [PMID 32676552](../SOURCES.md#pmid-32676552)). Then:

$$
P(\text{event in }(a,b]\mid\text{free at }a) = \frac{F(b)-F(a)}{1-F(a)},\qquad h = -\ln(1-q_{1y})
$$

**States.** Each cycle converts hazards to probabilities once (${1-e^{-ht}}$). Death competes first. Risk-reducing surgery multiplies the incidence hazard in the post-surgery state.

This is cancer content; the model is documented in full by the cancer drafter. **Worked example:** not run.

<a id="a089"></a>
### Dataset registry and archetype scorecard (no arithmetic)

**Where:** `econ/lifetime/dataset_registry.py` (`DATASETS`, `production_dataset`, `MortalityDataPolicy`) and `econ/lifetime/archetype_scorecard.py` (`CANDIDATES`, `SELECTED`). These are registries of mortality datasets and of candidate lifetime archetypes (DPYD, BRCA1, FH). They carry no equation.

---

<a id="a090"></a>
## A14. What may be added: additivity and double counting (`econ/qualification/`)

<a id="a091"></a>
### The additivity guard on every modeled-total sum

**Where:** `econ/qualification/additivity.py` (`assess`, `_assess`, `claim_of`, `_overlaps`, `total`, `refusal_text`, `BASIS_REFUSES`, `UNVERIFIABLE_BY_TIER`, `perspective_parse`). Production. Called by `econ/totals/modeled_total.py` (`_build`, `highest_defensible_scenario`).

The total is published only when the set is additive:

$$
\text{total} = \begin{cases}\sum_r \text{nmb}_r & \text{if additive}\\ \text{None} & \text{otherwise}\end{cases}
$$

A set is refused (not additive) when any of the following holds. Zero rows are skipped.

- **Duplicate credit.** Two rows claim one (intervention, outcome), through `double_counting.assert_unique_credit`.
- **Overlapping windows.** Two windows of one outcome are not the declared disjoint pair (first 10 years and after).
- **Owned disease.** A pool row's disease is owned by a carrier value in the same sum.
- **Role.** A row's role cannot enter a subtotal.
- **Construct.** A row is not a QALY-based NMB.
- **Population.** A value accrues to relatives.
- **Price year.** The price year is unknown (except in the nominal set).
- **Unverifiable identity.** A non-zero row has no authored identity. This refuses in the evidence tier and is only disclosed in the research tier.
- **Declared basis.** Rows declare different discount rates, perspectives or stages.

Unstated axes are disclosed, never refused. A refused set returns the legitimate subtotals (`groups`) and names the barred rows.

**Worked example:** the end-to-end build: four decision rows, two windows per route, a declared disjoint pair. The code returns additive True for both tiers, so the totals are 18.34 and 75.05.

<a id="a092"></a>
### The (intervention, outcome) credit ledger

**Decision and comparator.** One clinical outcome receives one economic credit, however many findings reach it.

**Where:** `econ/qualification/double_counting.py` (`LEDGER`, `clusters`, `credited`, `cluster_value`, `deduplicated_total`, `naive_total`, `audit`, `assert_unique_credit`, `EconomicConstruct`, `AggregationRole`, `aggregate_credits`, `aggregate_results`). Production. Used by `econ/qualification/additivity.py`.

$$
\text{credited value of a cluster} = \begin{cases} v_{w} & v_w>0\\ \text{None (unresolved)} & \text{otherwise}\end{cases},\qquad w = \arg\max_{c\in\text{cluster}}(\text{rank}_c,\ v_c)
$$

$$
\text{deduplicated total} = \sum_{\text{resolved clusters}} v_w
$$

The rank ordering is monogenic 3, then polygenic 2, then Mendelian randomization. Two further rules:

- Constructs may be added only within one `EconomicConstruct`.
- Only PRIMARY and COMPONENT roles enter a subtotal.

**Worked example:** the ledger's nine claims form three clusters:

- lipid lowering → ASCVD: the winner is LDLR at 200,000;
- BP control → hypertensive damage: 60,000;
- screening → breast cancer: the PALB2 winner has 0, so the cluster is unresolved.

The naive total is 1,190,000 and the deduplicated total 260,000. The code's `audit()` returns 1,190,000 and 260,000, with one cluster unresolved. **Match.** The ledger's dollar figures are the legacy curated table values and do not reach the modeled total.

**Outputs:** `double_counting_audit`; the credit-key checks inside `additivity`.

---

<a id="a093"></a>
## A15. Attribution contracts (`econ/attribution/`)

<a id="a094"></a>
### Attribution contracts (typed rules, no equation)

**Where:** `econ/attribution/economic_attribution.py` (`Perspective`, `ValuationStatus`, `MonetaryKind`, `AttributedQuantity`, `assert_renderable`, `assert_aggregatable`, `attribution_audit`), `econ/attribution/producer_attribution.py` (`PRODUCERS`, `attribute`, `attribute_all`, `CURATED_FACTS`, `probe_curated_gaps`, `curated_migration_audit`) and `econ/attribution/attribution_status.py` (`REFUTED_PATHWAYS`, `verdict_for`). Production modules.

These are typed contracts, not models. A number may be rendered or aggregated only with seven axes: identity, perspective, valuation status, provenance, population, uncertainty and aggregation compatibility. `Perspective` is the canonical enum that `additivity` reads, where SOCIETAL contains HEALTHCARE_SECTOR and PATIENT_OUT_OF_POCKET is a transfer. No equation.
