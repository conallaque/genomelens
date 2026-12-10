# C. The reproductive arm, value of information and wellness economics

> **Disclaimer.** For Research Use Only — Not for Clinical Decision-Making. Research-grade software, not clinically validated. Nothing here is medical advice: take any result to a practicing physician or a certified genetic counselor or clinical geneticist before acting on it. Provided as is and used at your own risk; the author accepts no liability for decisions made from these results (see LICENSE Sections 18–19). See [DISCLAIMER.md](../../../DISCLAIMER.md) and [LICENSE](../../../LICENSE) Sections 18–20.

[Back to the front page](../ECONOMIC_MODELS.md) · [Sources](../SOURCES.md) · [Coverage and findings](coverage.md)

Repository commit 7e5bc53b. Every equation below was read from the code and every worked example was run against it. The examples were run on 2026-11-06 with `PYTHONDONTWRITEBYTECODE=1 /opt/anaconda3/bin/python3 -c`, importing modules only, with synthetic inputs. Section numbers (C.2.1 and so on) match the rows of `coverage.md`.

> **2026 dollars (D-038).** The worked examples in this part were computed before D-038, in 2019 dollars at \$100,000 per QALY. The equations still hold; the front page says how each kind of term scales to the program's 2026 dollars.

**Two annuity factors appear in this section, and they are different functions.**

- The reproductive modules use NOTATION's $a(n)=\frac{1-(1+r)^{-n}}{r}$.
- The value-of-information module uses a trapezoidal factor, written here as $A(n)=\tfrac12+\sum_{t=1}^{n}(1+r)^{-t}-\tfrac12(1+r)^{-n}$. It is always applied as an average per-year factor, $D(n)=A(n)/n$.

At $r=0.03$ and $n=25$: $a=17.4131$, $A=17.6743$, $D=0.706974$.

<a id="c001"></a>
## C.1 What each arm is for

**Reproductive arm.** The arm values consequences for a *prospective child*, so it is reported on its own and never added to the sequenced person's net monetary benefit.

- **How the code enforces that.** Every result carries `beneficiary: "prospective_child"` and `additive_to_individual_nmb: False` (or `additive_to_any_total: False`, or `in_totals: False`). The engine's refusal to price a reproductive action on the person's own sheet (`econ/totals/health_economics.py`, `_is_reproductive_action`) is unchanged.
- **What it computes:**
  - the expected value of averting an affected birth (benefit only);
  - the price at which acting on a result (IVF with PGT, prenatal diagnosis) would turn the decision over;
  - a per-pregnancy risk-and-cost ladder that puts a labeled cost on every identified reproductive risk;
  - partner-testing decision information;
  - since decisions D-036 and D-037, a labeled hypothetical value for the runs-of-homozygosity finding.
- **No published net figure for averting.** The cost of acting is not sourced (`AVERT_COST_USD = None`). The arm publishes a gross benefit and a breakeven acting cost instead. The one exception is a *monitored* condition (hemochromatosis), where nothing is averted and the partner's test is the only charge.

**Value of information.** This arm answers what knowing the genome is worth.

- **Ex-post VOI.** The headline is the sum of per-finding net monetary benefits minus the test cost. A finding is valued only if a decision changes: probability × risk reduction × (QALYs·λ + marginal cost of illness), minus the cost of acting.
- **What surrounds it:**
  - a legacy Monte Carlo interval and acceptability curve;
  - an EVPI computed only over parameters with cited intervals, plus a distribution-free sign-stability test;
  - a candidate-information EVSI (strictly, perfect information) for a first lipid panel;
  - the pooled reference case (engine);
  - framings that restate the same value: health capital, real option, risk-adjusted value, expected utility, behavioral, welfare and insurance;
  - a legacy Markov cohort model with budget impact;
  - a cascade proxy, an employer view and a personalized panel.
- **The derived framings carry no independent evidence.** Each takes `voi_expost_mean` as its input, and each is stamped with `voi_state` (established or not).

**Supplement economics differs in kind.**

- **No QALY anywhere.** `wellness/supplement_economics.py` prices supplement choices without a QALY or an NMB.
- **Test first versus blind.** This is a *cost comparison*: twelve months of a product bought blind against a confirming lab test plus the product only if the test shows a need. It reports a break-even prevalence.
- **Avoid decisions.** Safety and interaction decisions are priced as incremental *cost*, with avoided costs placed in the comparator arm, and only where a measured event rate and event cost exist. Otherwise the row is NOT CALCULATED, with a reason.
- **Kept out of totals.** Nothing here is restated to 2019 dollars or added to any total.
- **The curated table is refused.** `WELLNESS_ECONOMICS` in `econ/totals/health_economics.py` holds the old per-category wellness figures. Every row declares a source-genre mismatch, so its dollars are withheld.

**Cost machinery.**

- **Currency.** `econ/parameters/currency.py` converts a non-US price at the source year's Federal Reserve G.5A rate, then moves it to 2024 dollars by CPI-U medical care. PPP is carried as the sensitivity, and a market-rate figure below its PPP figure is labeled a LOWER BOUND.
- **Shared test cost.** `shared_test_cost.py` charges a genome's acquisition once rather than per pathway.
- **Registries.** `cost_utility_registry.py` and `external_cea.py` hold sourced US costs, utilities and published CEAs, each with its hazards.

<a id="c002"></a>
## C.2 The reproductive arm

<a id="c003"></a>
### C.2.1 Value of one averted affected birth (`AVERTED_OUTCOMES`)

**Decision and comparator.** Not a decision. This is the per-case magnitude of an affected birth, the payoff that later models weight by probability. Its comparator is a birth that does not occur.

**Where:** `econ/pathways/reproductive/reproductive_value.py` (`AVERTED_OUTCOMES`, `averted_value`, `_annuity_pv`). Module PROD_IMPORTED. Read by `value_carrier_findings` (C.2.2) and by the risk ladder (C.2.5).

$$
C_g = \big(c^{ann}_g\,a(T_g) + c^{once}_g\big)\cdot f_{net},\qquad
Q_g = u_g\,a(L_g),\qquad
V_g = C_g + Q_g\,\lambda
$$

- $c^{ann}_g$: annual therapy cost (`annual_therapy_usd`); $T_g$: therapy years.
- $c^{once}_g$: one-time therapy cost.
- $u_g$: QALYs lost per year; $L_g$: years of health loss.
- $f_{net}$: `net_price_factor`, default 1.0. That default is a list-price upper bound.
- $a(\cdot)$ is at $r=0.03$, a literal default here, not the registry rate. $\lambda=100{,}000$ is also a literal default.
- `_annuity_pv` returns 0 when the annual amount is 0 or years ≤ 0.

| Gene | $c^{ann}$ ($/yr) | $T$ | $c^{once}$ | $u$ | $L$ | Tier (code) | Source as cited |
|---|---|---|---|---|---|---|---|
| CFTR | 300,000 | 50 | 0 | 0.65 | 30 | published_list_price | ELX-TEZ-IVA US list; [PMID 41290032](../SOURCES.md#pmid-41290032) |
| SMN1 | 0 | 0 | 2,100,000 | 1.00 | 70 | published_list_price | onasemnogene list; [PMID 42233939](../SOURCES.md#pmid-42233939) |
| HBB | 0 | 0 | 2,200,000 | 0.30 | 20 | published_list_price | exagamglogene autotemcel list |
| PAH | 37,949 | 65 | 0 | 0.02 | 20 | published_cost_of_illness | [PMID 31660292](../SOURCES.md#pmid-31660292), $(12·19{,}057+6·54{,}147+47·40{,}705)/65$ |
| HEXA | 0 | 0 | 0 | 1.00 | 70 | no_therapy_exists | none |
| GBA | 257,400 | 60 | 0 | 0.15 | 40 | derived_from_published | [PMID 19265747](../SOURCES.md#pmid-19265747): 30 U/kg q2w × 60 kg × 26 × $5.50 |
| SERPINA1 | 22,975 | 40 | 0 | 0.20 | 30 | published_cost_of_illness | [PMID 30775420](../SOURCES.md#pmid-30775420), cohort average |
| SMPD1 | 0 | 0 | 0 | 1.00 | 70 | no_therapy_exists | none |
| ASPA | 0 | 0 | 0 | 1.00 | 70 | no_therapy_exists | none |

The years ($T$, $L$) are tiered `assumption` (`_ANNUITY_YEARS_BASIS`). Every QALY term is an unsourced assumption.

**Worked example (CFTR).**

- **Therapy:** $a(50)=25.72976$, so $C=300{,}000\times25.72976=\$7{,}718{,}929.20$.
- **Health:** $a(30)=19.60044$, so $Q=0.65\times19.60044=12.7403$.
- **Total:** $V=7{,}718{,}929.20+1{,}274{,}028.69=\$8{,}992{,}957.89$.
- **Code:** `averted_value("CFTR")` returns `therapy_cost_pv` 7,718,929.2, `qaly_loss_pv` 12.7403 and `total_averted_value` 8,992,957.89. **Match.** The therapy figure also matches the $7,718,929 quoted in `reproductive_canonical`'s docstring.
- **Other genes:** all nine rows matched the same hand formula. PAH weighted cost: 37,949.25 (the code holds 37,949), with PV $1,079,758.78.

**Outputs.** `therapy_cost_pv`, `qaly_loss_pv` and `total_averted_value`. No report surface reads `averted_value` directly; it feeds C.2.2 and C.2.5. It is in no total.

<a id="c004"></a>
### C.2.2 Averting an affected birth, per couple, and the arm total (`value_carrier_findings`)

**Decision and comparator.** The partner is screened and the couple acts on an at-risk result (IVF with PGT, prenatal diagnosis, donor gametes, forgoing conception), against no partner screening.

**Where:** `reproductive_value.py` (`ReproductiveFinding`, `value_carrier_findings`). Module PROD_IMPORTED.

- **Caller not confirmed in read scope.** The only readable caller is `econ/audit/report_payload.py` (TEST_ONLY).
- **An older audit reports a production call.** `docs/evidence/LIVE-ECON-CALL-GRAPH.md`, dated 2026-09-11, reports a `pipeline.py` call and a rendered reproductive range. That audit predates this commit.

For gene $g$ with partner carrier frequency $p$ (ancestry-specific, from `risk/family_planning._RECESSIVE_CARRIER_FREQ`) and penetrance $\pi$ (midpoint of the registered range):

$$
P_{aff}=p\cdot\tfrac14\cdot\pi,\qquad
E[Q]=P_{aff}\,u_{avt}\,Q_g,\qquad
E[C]=P_{aff}\,u_{avt}\,C_g,\qquad
G=E[Q]\,\lambda+E[C]
$$

$$
N_{avert}=p\,u_{avt},\qquad
NMB=G-c_{scr}-N_{avert}\,c_{act}\ (\text{None while }c_{act}\text{ unsourced}),\qquad
B^{*}=\frac{G-c_{scr}}{N_{avert}}
$$

- $u_{avt}=0.667$: `P_AVERT_GIVEN_SCREENED`, the averted share given screening.
- $c_{scr}=595\times0.65=\$386.75$: partner screening.
- $c_{act}$: `AVERT_COST_USD`, which is None.
- $B^{*}$: the breakeven, the most one use of the averting pathway may cost.

$C_g$ and $Q_g$ come from C.2.1. Without that entry they come from the `CARRIER_ECONOMICS` placeholder; only CF and HFE are mapped there. The code rounds $E[Q]$ to 6 dp and $E[C]$ to 2 dp before forming $G$.

**Arm total:** $\sum NMB$, or None if any finding's NMB is None.

**Expected value:** $EV=0.50\times\sum NMB$, where 0.50 is `P_PLANNING_PREGNANCY`. It is None whenever the total is None, which is always the case while any avert-birth finding is present.

**Refusals:**

- A gene with no registered frequency for the stated ancestry is listed as unpriced.
- A CFTR allele whose modifier context blocks pricing is refused (`_modifier_block`).
- An HFE carrier whose allele list lacks rs1800562 (C282Y) is refused.

| Symbol | Value | Tier | Source as cited |
|---|---|---|---|
| $u_{avt}$ | 0.667 | derived_from_published | Schofield 2023, [PMID 36789890](../SOURCES.md#pmid-36789890): 0.333/0.50 |
| Mendelian $\tfrac14$ | 0.25 | (no tier) | Mendelian |
| $c_{scr}$ | $386.75 | published_cost_converted_at_assumed_fx | AUD 595 per couple ([PMID 36789890](../SOURCES.md#pmid-36789890)) at an assumed 0.65 |
| $P(\text{planning})$ | 0.50 | sourced | NCHS Data Brief 260 (2016); errs high, per the code |
| $p$ (CFTR, European) | 0.04 | registered | `risk/family_planning` |
| $\pi$ (CFTR) | 0.975 | midpoint of (0.95, 1.0) | `risk/family_planning` |

**Worked example (CFTR, European).**

- **Probability:** $P_{aff}=0.04\times0.25\times0.975=0.00975$.
- **Health:** $E[Q]=0.00975\times0.667\times12.740288=0.082853$.
- **Cost:** $E[C]=0.00975\times0.667\times7{,}718{,}929.2=\$50{,}198.13$.
- **Gross:** $G=8{,}285.30+50{,}198.13=\$58{,}483.43$.
- **Breakeven:** $N_{avert}=0.02668$, so $B^*=(58{,}483.43-386.75)/0.02668=\$2{,}177{,}536.73$.
- **Code:** `value_carrier_findings(["CFTR","HFE","GBA","ATP7B"])` gives CFTR `gross_benefit` 58,483.43, `breakeven_avert_cost` 2,177,536.73 and `nmb` None. **Match.**
- **Other rows:** GBA matched ($\pi=0.6$, $P_{aff}=0.0015$, $B^*=\$1{,}062{,}578.71$). ATP7B was returned unpriced. With an avert-birth finding present, `total_nmb` and `expected_value` are None, while `gross_benefit` is $66,346.42.

**Outputs.**

- Fields: `findings[].gross_benefit`, `breakeven_avert_cost`, `nmb` (None), `total_nmb`, `expected_value`, `why_no_total`, `attribution_blocked_reason` and `genome_attributable: False`.
- Surface: per LIVE-ECON-CALL-GRAPH (2026-09-11, unconfirmed at this commit), a reproductive section rendered the canonical range (C.2.4). Rendering was not confirmed (report/ is outside read scope).
- In no total (`additive_to_individual_nmb: False`).

<a id="c005"></a>
### C.2.3 Monitored condition: hemochromatosis (`MONITOR_PATHWAYS`)

**Decision and comparator.** The partner is HFE-tested so that a C282Y/C282Y boy is identified at birth and monitored from adulthood, against usual care, which finds disease late. Nothing is averted.

**Where:** production conditional on a modeled ped111 registry row and a C282Y (or unknown-allele) HFE carrier; same caller caveat as C.2.2. `reproductive_value.py` (`MONITOR_PATHWAYS`, `_monitor_row`, the `pathway == "monitor"` branches of `ReproductiveFinding`). The per-boy QALY and payer cost come from pediatric registry row ped111 (`data/pediatric_registry/registry.json`), which the pediatric drafter documents.

$$
P_{boy}=p\cdot\tfrac14\cdot s,\qquad NMB=P_{boy}\,(Q_{boy}\,\lambda - C_{boy}) - c_{HFE}
$$

- $s=0.5$: boys only.
- $Q_{boy}$, $C_{boy}$: ped111 `incremental_qaly` and `payer_cost`.
- $c_{HFE}=\$65.36$: CPT 81256, CY2026 CLFS.
- No penetrance factor (penetrance=1.0), because the per-boy value already contains it.
- The code computes $E[Q]=P_{boy}Q_{boy}$ (6 dp) and $E[C]=-P_{boy}C_{boy}$ (2 dp) and subtracts the test.
- The arm's expected value is $0.5\times NMB$.

| Symbol | Value | Tier | Source as cited |
|---|---|---|---|
| $p$ (HFE, European) | 0.11 | registered | `risk/family_planning` |
| $s$ | 0.5 | stated basis | Allen 2008, [PMID 18199861](../SOURCES.md#pmid-18199861); 0.512 sex ratio not applied |
| $Q_{boy}$ | 0.2842 QALY | registry row ped111 | de Graaff 2017, [PMID 29442300](../SOURCES.md#pmid-29442300); [PMID 37870835](../SOURCES.md#pmid-37870835) |
| $C_{boy}$ | $142.19 | registry row ped111 | same |
| $c_{HFE}$ | $65.36 | published (CMS CY2026 CLFS) | CPT 81256 |

**Worked example.**

- **Probability:** $P_{boy}=0.11\times0.25\times0.5=0.01375$.
- **Health:** $E[Q]=0.01375\times0.2842=0.003908$, so $390.80.
- **Cost:** $E[C]=-0.01375\times142.19=-\$1.96$.
- **Gross and net:** $G=\$388.84$; $NMB=388.84-65.36=\$323.48$; $EV=\$161.74$.
- **Code:** HFE alone gives `total_nmb` 323.48 and `expected_value` 161.74. **Match.** The unrounded chain gives $323.46. With `carrier_rsids=["rs1799945"]` (H63D) the code refuses the row.

**Outputs.** As C.2.2. This is the only reproductive finding with a published net figure. In no total.

<a id="c006"></a>
### C.2.4 Componentized reproductive records (`reproductive_canonical.py`)

**Decision and comparator.** The same as C.2.2 (screen the partner and avert, against no screening), but with each cost and health stream audited separately.

**Where:** `econ/pathways/reproductive/reproductive_canonical.py` (`CostComponent.present_value`, `HealthComponent.present_value`, `ProbabilityBasis.weight_for`, `ReproductiveRecord.evaluate`, `scenarios`, `waterfall`). Module PROD_IMPORTED. `evaluate` is called by the risk ladder (C.2.5). The CFTR range rendered in production, $2,464 to $60,948 per LIVE-ECON-CALL-GRAPH (2026-09-11), equals `scenarios(CFTR_RECORD)`.

**Cost component:** a deferred annuity plus a one-time amount. $s$ is `start_year` and $f_{net}$ applies only to a LIST price:

$$
PV_k=\Big[c^{ann}_k\,a(n_k)+c^{once}_k\Big](1+r)^{-s_k}\cdot f_{net}^{[\text{LIST}]}
$$

**Health component:** either an annuity $u\,a(n)$ or an already discounted total, entered as published.

**Record evaluation:**

$$
w=p_{anc}\cdot\tfrac14\cdot\pi\cdot u_{avt},\qquad
NMB=w\sum_{k\in I}PV_k + w\sum_{h\ni\text{"qaly"}}Q_h\,\lambda - \sum_{d\notin X}PV_d
$$

- $I$: the included components. Default all; the conservative set is the non-LIST observed-cost components.
- $d$: decision costs (partner screening and counseling).
- $X$: the cross-check labels, excluded from totals.
- $p_{anc}$ is the record default if no ancestry is asked for, the ancestry's own value if recognized, and the lowest registered value if the ancestry is not recognized.
- Missing components contribute nothing and are listed in `missing_components`.

**Scenarios:**

- conservative published costs only: $wC_I-D$;
- conservative plus QALY;
- 50% net price, on all known components with $f_{net}=0.5$;
- upper list price;
- `_range` is the min and max, and `reference_case` is None.

| Record | $p$ default | $\pi$ | $u_{avt}$ | Cost components (annual, years, start) | Health | Decision costs |
|---|---|---|---|---|---|---|
| CFTR | 0.04 | 0.975 | 0.667 | modulator 300,000×50 (LIST); nondrug (17,551−12,869)×1.107=5,182.97×50; nonmodulator drugs 12,869×1.107=14,245.98×50 (Frey 2019, [PMID 30949989](../SOURCES.md#pmid-30949989)); 2 missing | 0.65×30 QALY (assumption) | 386.75 + 400 counseling (assumption); 556.60 cross-check excluded; IVF missing |
| SMN1 | 0.021 | 0.975 | 0.667 (transfer) | 324,410×20 (2018 USD, [PMID 33576939](../SOURCES.md#pmid-33576939)); gene therapy 2,125,000 once (LIST) | missing | 386.75 |
| HBB | 0.083 (AA) | 0.975 | 0.667 (transfer) | 25,384.62×65 ($1.65M/65, [PMID 35575558](../SOURCES.md#pmid-35575558)) | 1.96 QALY discounted total ([PMID 37719105](../SOURCES.md#pmid-37719105), published_cua) | 386.75 |
| PAH | 0.02 | 0.975 | 0.667 (transfer) | 19,057×12 from 0; 54,147×6 from 12; 40,705×47 from 18 ([PMID 31660292](../SOURCES.md#pmid-31660292)) | 0 (assumption, deliberate) | 386.75 |

**Worked example (CFTR, all components).**

- **Weight:** $w=0.04\times0.25\times0.975\times0.667=0.00650325$.
- **Component PVs:** modulator $7{,}718{,}929.20$; nondrug $5{,}182.97\times25.72976=133{,}356.59$; nonmodulator drugs $366{,}545.70$. Sum $8{,}218{,}831.49$.
- **NMB:** $w\times8{,}218{,}831.49=53{,}449.12$, plus $w\times12.7403\times10^5=8{,}285.30$, minus 786.75, gives $\$60{,}947.70$.
- **Code:** `CFTR_RECORD.evaluate()` returns `nmb` 60,947.7. **Match.**
- **Scenarios (code):** conservative $2,464.24; plus QALY $10,749.58; 50% net $35,848.64; list $60,947.70; ratio 24.7.
- **PAH bands by hand:** $19{,}057\,a(12)=189{,}693.45$; $54{,}147\,a(6)\,1.03^{-12}=205{,}732.02$; $40{,}705\,a(47)\,1.03^{-18}=598{,}338.20$. Sum $993,763.67$, which matches the code. The flattened C.2.1 figure is $1,079,758.78$.
- **Ancestry:** HBB with ancestry "African American" equals the default ($12,004.55). An unrecognized ancestry falls to the floor 0.008. **Match.**

**`waterfall(CFTR_RECORD)`** reproduces the move from the retired path ($2,225) to $60,947.70 in five steps; each step was checked against the code.

**Outputs.** `evaluate` returns `cost_pv_per_case`, `qaly_pv_per_case`, `weight`, `nmb` and `missing_components`. `scenarios` returns four structures and `_range`. In no total.

<a id="c007"></a>
### C.2.5 Per-pregnancy risk and cost ladder (`reproductive_risk_costs.py`)

**Decision and comparator.** None. This prices the *risk* every identified carrier or affected finding implies for a pregnancy, plus the test that resolves it. It does not price acting (project, 2026-10-21: every identified risk shows a cost, labeled).

**Where:** `econ/pathways/reproductive/reproductive_risk_costs.py` (`risk_row`, `reproductive_risk_costs`, `_child_cost`, `_test_cost`, `_partner_frequency`, `_penetrance`). Module PROD_IMPORTED, caller unconfirmed (no readable caller).

**Chance of a child with the condition, per pregnancy:**

$$
p_{child}=\begin{cases}
p\cdot m\cdot \pi & \text{recessive},\ m=\tfrac14\ (\tfrac12\text{ if the person has two copies})\\
\tfrac12\ (\text{female, two copies}),\ \tfrac14\ (\text{female}),\ p\cdot\tfrac14\ (\text{male or unknown}) & \text{X-linked}\\
\tfrac12\ (1\text{ if two copies}) & \text{dominant, penetrance not applied}\\
\tfrac12 & \text{undeclared}
\end{cases}
\qquad\times s\ \text{if the rung is the monitor pathway}
$$

- $p$: the registered frequency for the ancestry. Failing that, the European value (labeled assumed), then the panel's frequency text, then 0.01.
- $\pi$: the midpoint of the registered range, else 1.0 (labeled assumed).

**Cost of the child's condition** comes from the first rung that answers:

1. a canonical record: low cost = conservative components, high cost = all known components, QALY from the high case;
2. `AVERTED_OUTCOMES`: $C_g$, $Q_g$;
3. the monitor pathway: payer cost and QALY *gained*;
4. a modeled pediatric-registry row: payer cost and QALY gained;
5. the `CARRIER_ECONOMICS` placeholder;
6. otherwise nothing.

**Per pregnancy:**

$$
E[C]=p_{child}\,C,\qquad
E[V]=p_{child}\times\begin{cases}C+Q\lambda & \text{loss rungs}\\ Q\lambda-C & \text{gain rungs}\end{cases}
$$

- $\lambda$ and $r$ are module literals (100,000 and 0.03).
- For dominant or undeclared findings $E[C]$ and $E[V]$ are withheld, because no penetrance is registered.
- An allele the carrier catalog does not class as pathogenic, likely pathogenic or modifier-dependent gets no $p_{child}$ and no cost.

**Test cost:**

- recessive or X-linked: the partner's carrier test. CFTR is $556.60 (CPT 81220, CLFS 2025), HFE $65.36, otherwise $386.75 converted (labeled assumed);
- dominant or undeclared: $185.20 (CPT 81403, a stated proxy).

**Label:** a row with any assumption is "Hypothetical, based on assumptions".

**Worked example** (synthetic carrier list, European ancestry, model default, sex F):

| Gene | Hand $p_{child}$ | Rung | $C$ (low/high) | $E[V]$ hand | Code $E[V]$ | Match |
|---|---|---|---|---|---|---|
| CFTR | 0.04×0.25×0.975 = 0.00975 | canonical | 499,902.29 / 8,218,831.49 | 0.00975×(499,902.29+12.7403×10⁵) = 17,295.84 | 17,295.84 | yes |
| HBB | 0.008×0.25×0.975 = 0.00195 | canonical | 722,265.84 | 0.00195×(722,265.84+196,000) = 1,790.62 | 1,790.62 | yes |
| SMN1 | 0.021×0.25×0.975 = 0.005119 | canonical | 4,826,401.62 / 6,951,401.62 | 0.005119×4,826,401.62 = 24,705.14 | 24,705.14 | yes |
| HFE (C282Y) | 0.11×0.25×0.425×0.5 = 0.005844 | monitor | 142.19 (gain) | 0.005844×(28,420−142.19) = 165.25 | 165.25 | yes |
| XYZ1 (unregistered) | 0.01×0.25×1.0 = 0.0025 | none | none | none | none; test $386.75 | yes |
| OTC (X-linked, F) | 0.25 | none | none | none | none; test $386.75 | yes |
| F5 (dominant) | 0.5 | none | none | none | none; test $185.20 | yes |

The HFE row applies the HFE penetrance midpoint 0.425 on top of the per-boy registry value. C.2.3 does not, and that row's own comment says the value already contains the disease probability (see checklist R15).

**Outputs.** `rows[].p_child`, `child_cost`, `child_cost_high`, `expected_cost_per_pregnancy`, `expected_value_per_pregnancy`, `test_cost` and `label`. The rows are the report's Reproductive-section list, per the module docstring; rendering was not confirmed. `additive_to_any_total: False`.

<a id="c008"></a>
### C.2.6 Partner testing as decision information, and the ABCA3 cost floor (`reproductive_information.py`)

**Decision and comparator.** Whether to test the partner of a recessive carrier. The outputs are probabilities, test counts and prices; no pregnancy outcome is valued.

**Where:** `econ/pathways/reproductive/reproductive_information.py` (`partner_testing`, `_implied_one_in`, `CONDITION_EVIDENCE`). Production (inferred): `analyze_value_of_information` → `econ/totals/modeled_total.build` → `reproductive_information` → `partner_testing`.

$$
P(\text{at-risk})=p,\quad P(\text{aff})=\tfrac{p}{4},\quad N_{tests}=\tfrac1p,\quad C_{couple}=\tfrac{c_{test}}{p},\quad
R_d=\tfrac14\,\frac{p(1-d)}{1-pd},\ d\in\{0.90,0.99\}
$$

- $p$: the gnomAD v4 heterozygote frequency for ClinVar P/LP variants (`data/econ/carrier_frequency_gnomad4.json`, Gruzin 2025, [PMID 40677268](../SOURCES.md#pmid-40677268)). It is pan-ancestry unless a gnomAD group is given.
- $c_{test}$: priced only for CFTR, $556.60 (CMS CLFS 2025, CPT 81220).
- Not measurable: SMN1, HBA1/2, CYP21A2, FMR1 and DMD return None. HFE is not tabulated and also returns None.
- Implied incidence: $1/q^2$ with $q=\tfrac{1-\sqrt{1-2p}}{2}$.

**ABCA3 first-year cost floor:**

$$C_{ABCA3}=\sum_j s_j\,f_{CPI}(y_j\to2024)\,c_j$$

| Part | $s_j$ | $c_j$ | Year | Source as cited |
|---|---|---|---|---|
| Newborn stay with RDS | 0.81 (149/185) | $55,000 | 2011 | HCUP SB #163; shares Wambach 2014, [PMID 24871971](../SOURCES.md#pmid-24871971) |
| Lung transplant by age one | 0.09 (17/185) | $186,440.33 | 2024 | CMS MS-DRG 007, CY2024 |

**Worked example (CFTR, pan-ancestry).**

- **Partner frequency:** $p=0.03761$.
- **Probabilities and counts:** $p/4=0.0094025$; $1/p=26.5887$ tests; $556.60/p=\$14{,}799.26$ per at-risk couple.
- **Residual risk after a negative test:** $R_{0.90}=0.25\times\frac{0.03761\times0.1}{1-0.033849}=0.000973$; $R_{0.99}=0.0000977$.
- **Code:** all four outputs are equal to full precision. **Match.**

**Worked example (ABCA3).**

- **Inflator:** CPI 2011 400.257 to 2024 563.841, so $55{,}000\times1.40870=\$77{,}478.36$.
- **Floor:** $0.81\times77{,}478.36+0.09\times186{,}440.33=\$79{,}537.10$.
- **Code:** `cost_of_condition.usd` 79,537.1. **Match.** The implied incidence is 1 in 7,929,299.

**Outputs.** `reproductive_information` records in the modeled total; `cost_per_at_risk_couple_identified`; `condition_evidence.cost_of_condition` (a labeled default, "Hypothetical, based on assumptions"). In no total.

<a id="c009"></a>
### C.2.7 Runs of homozygosity: value of the expanded-panel decision (`roh_panel_value.py`, D-036 and D-037)

**Decision and comparator.** An expanded carrier panel (CPT 81443), against a guideline panel (CF plus SMA: CPT 81220 + 81329), per couple, before a pregnancy. The ROH tier multiplies the expanded panel's extra yield.

**Where:** `econ/pathways/reproductive/roh_panel_value.py` (`_per_couple`, `_expected`, `_breakeven`, `roh_panel_value`, `partner_relationship_risk`). Production (inferred): `analyze_value_of_information` → `assess_carrier_panel_prior` → `roh_panel_value`. It runs on every VOI call; the tier-specific value is conditional on an assessed ROH scan, otherwise the not-assessed expectation is used. D-036 names `report/pages/economics/voi.py` (`roh_value_card`) and `report/pages/roh.py` (`_roh_value_html`) as the surfaces.

$$
y=\frac{159.2-55.2}{10^5},\quad
\sigma=\frac{2{,}067}{7{,}623\times0.50},\quad
V_b=\frac{1.87\times10^9}{7{,}623}\times0.65+\frac{78{,}974-69{,}536}{2{,}067-84}\,\lambda
$$

$$
A=m\,y\,n\,\sigma,\qquad B=A\,V_b,\qquad V_{ROH}=B-\frac{B}{m},\qquad N=B-2\,(c_{exp}-c_{gl}),\qquad
B^{act}=V_b-\frac{2(c_{exp}-c_{gl})}{A}\ (\text{shown only if}>0)
$$

- $y$: extra at-risk pregnancies found per pregnancy.
- $\sigma$: births averted once a couple has screened.
- $V_b$: the value of an averted birth.
- $m$: the ROH-tier yield multiplier; $n$: planned pregnancies.
- $\lambda$ is read from the registry (`wtp_per_qaly`).
- **ROH not assessed.** The value is the tier-share expectation $\sum_t \omega_t\,X(m_t)$, with $\omega_{recent}=1/3{,}652$, $\omega_{founder}=0.05$ and $\omega_{none}=1-\omega_{recent}-\omega_{founder}$.
- **Ranges.** The low end uses each tier's low $m$, low shares and $n=1$; the high end uses the high $m$, high shares and $n=3$. This is a joint extreme, not an interval.
- **Not charged:** the acting cost.

| Symbol | Value | Tier | Source as cited |
|---|---|---|---|
| expanded / guideline yield | 159.2 / 55.2 per 100,000 | published | Haque 2016, [PMID 27533158](../SOURCES.md#pmid-27533158) |
| affected / averted births | 7,623 / 2,067 at 50% uptake | published | Schofield 2025, [PMID 40240435](../SOURCES.md#pmid-40240435) |
| treatment cost saved per extra averted birth | ((1.71 − 0.1502) − (1.70 − 0.2719)) billion over 1,983 births, A$66,414.52 (2021-22 AUD, 5% discount) | derived from published totals (the marginal cost, decision D2) | Schofield 2025, Table 1 |
| lifetime cost, the average (reference only, not used) | A$1.87 billion over 7,623 births (2021-22 AUD, 5% discount) | published | Schofield 2025 |
| QALYs | 78,974 − 69,536 over 2,067 − 84 births, undefined in the source (its life-years fall while its QALYs rise) | derived | Schofield 2025, Table 1, PMID 40240435 |
| USD per AUD | the Federal Reserve's 2022 annual-average market rate, then CPI-U medical care to the price year | published (`econ/parameters/currency.py`) | `data/econ/currency_conversion.json` |
| $c_{exp}$, $c_{gl}$ | $2,448.56; $556.60 + $137.00 | published (CLFS CY2026 / CY2025) | CPT 81443, 81220, 81329 |
| $n$ | 2 (range 1 to 3) | assumption | none |
| $m$ | none 1; founder 2 (1.5 to 4); recent 5 (1 to 20) | assumption | none |
| $\omega$ | recent 1/3,652 (to 0.01); founder 0.05 (0 to 0.20) | Yengo 2019, [PMID 31481654](../SOURCES.md#pmid-31481654), floor / assumption | as stated |
| first-cousin RR | 2.19 (1.67 to 2.85) on a 165.90 per 10,000 baseline | published, applied (derived) | Sheridan 2013, [PMID 23830354](../SOURCES.md#pmid-23830354) |

<!-- BEGIN worked-example c.2.7 (generated by tools/dev/reproductive_doc_examples.py; do not edit by hand) -->
**Worked example.** Generated from `roh_panel_value()` by `tools/dev/reproductive_doc_examples.py`, and held to the code by `tests/unit/test_reproductive_doc_examples_f7.py`; run `python -m tools.dev.reproductive_doc_examples` to rewrite it.

- **Treatment cost saved per extra averted birth (the marginal one, decision D2):** $((1.71-0.1502)-(1.70-0.2719))\times10^9/1{,}983=A\$66{,}414.52$ (2021-22 AUD), so $\$50{,}051.57$ in 2026 dollars (the Federal Reserve's 2022 rate, then CPI-U medical care). The all-conditions average, $1.87\text{e}9/7{,}623=A\$245{,}310.25$ ($\$184{,}871.67$), is shown on the row and not used.
- **QALYs per averted birth:** $9{,}438/1{,}983=4.75946$, undefined in the source (Schofield D et al., Eur J Hum Genet 2025;33:1180-1187, Table 1 (p. 1183) and Supplementary Tables 2 and 4, PMID 40240435).
- **Value per averted birth:** $V_b=\$615{,}909.69$ $(=50{,}051.57+4.75946\times118{,}891.36)$.
- **Averted share and extra panel cost:** $\sigma=0.542306$; extra panel cost $2\times(\$2{,}448.56-\$705.56)=\$3{,}486.00$ (panel prices restated to the price year).
- **Tier "none" ($m=1$):** $A=0.001128$, $B=\$694.74$, $V_{ROH}=\$0.00$, $N=-\$2{,}791.26$. The breakeven is negative, so None.
- **Founder ($m=2$):** $B=\$1{,}389.49$, $V_{ROH}=\$694.74$, $N=-\$2{,}096.51$.
- **Recent ($m=5$):** $B=\$3{,}473.72$, $V_{ROH}=\$2{,}778.98$, $N=-\$12.28$; there is no breakeven: the panel does not pay for itself at this multiplier even if acting on a result cost nothing.
- **Not assessed:** $V_{ROH}=\$35.50$, range $\$0.00$ to $\$823.27$ (planned pregnancies $n=2$).
- **`partner_relationship_risk()`:** $0.01659\times2.19=0.0363$, range 0.0277 to 0.0473, `in_value: False`.
<!-- END worked-example c.2.7 -->

**Outputs.**

- Fields: `roh_value`, `roh_value_range`, `panel_benefit`, `panel_net`, `panel_net_range`, `extra_panel_cost`, `acting_breakeven`, `inputs` and `uptake`, plus the label "Hypothetical, based on assumptions" and caveat.
- `in_totals: False`.

<a id="c010"></a>
### C.2.8 Family cascade: the relative arm and the VOI proxy

**Decision and comparator.** Testing first-degree relatives of a proband with an actionable dominant finding, against no cascade testing.

**Where:**

- `econ/pathways/reproductive/cascade_value.py` (`CascadePathway.expected_value`, `scenario_range`, `discount_factor`). PROD_IMPORTED; the only readable consumer is TEST_ONLY.
- `econ/voi/value_of_information.py`: the `cascade_value` block inside `analyze_value_of_information`. Production (inferred).

**Relative arm:**

$$
EV=R\cdot k\cdot u\cdot P_{act}\cdot V_{rel}\cdot(1+r)^{-t},\qquad R=1.33,\ k=0.5,\ t=2
$$

- $u=1$ when $R$ is uptake-inclusive (Kerr 2017, [PMID 28387827](../SOURCES.md#pmid-28387827), relatives *tested*). Setting both $R$-inclusive and a $u$ raises an error.
- $EV$ is None while any link is unsourced. For `APOB_FH_CASCADE`, $P_{act}$ and $V_{rel}$ are unsourced, so $EV$ and `scenario_range` are both None.
- Scenario: $[1\cdot u_{lo},\,4\cdot u_{hi}]\times k P_{act}V_{rel}(1+r)^{-t}$, with $u$ in (0.15, 0.70) unless uptake-inclusive.

**VOI proxy (not a valuation of relatives):**

$$\text{total\_cascade\_value}=1.33\times\sum_{f\in\{\text{BreastOvarian, Colorectal, Pathogenic}\},\ \text{not refused}}NMB_f$$

where $NMB_f$ is the rounded `nmb_rows` value. The record carries `basis: proband_nmb_scaled`, `is_relative_arm_valuation: False` and `additive_to_any_total: False`.

**Worked example.**

- **Discount factor:** $1/1.03^2=0.942596$, which equals the code's `discount_factor`. `APOB_FH_CASCADE.expected_value` is None. **Match.**
- **Synthetic completion** ($P_{act}=0.6$, $V_{rel}=\$10{,}000$, illustrative, not repository values): $1.33\times0.5\times0.6\times10{,}000\times0.942596=\$3{,}760.96$, with scenario $(2{,}827.79,\ 11{,}311.15)$. Equal to the code. **Match.**
- **Diagnostic odyssey:** `evaluate_odyssey_for_carrier_panel` returns `applies=False` and `expected_value` None for all three listed findings. **Match.**

**Outputs.** VOI `cascade_value` (proxy) is in no total; the relative arm produces no figure.

<a id="c011"></a>
## C.3 Value of information (`econ/voi/value_of_information.py`)

**Reachability for this module.**

- **The module and its caller.** The module is PROD_IMPORTED. `econ/contracts.py` names `analyze_value_of_information` as pipeline stage 18.
- **Traced capability.** `sign_stability` (`analyze_evpi`) is ACTIVE, CALLED on both traced runs.
- **Inferred blocks.** `analyze_evpi` runs inside `analyze_value_of_information`, after `_psa`, health capital, the real option and risk adjustment, and before the other framings. All of them run in sequence on the same path, so each block below is "production (inferred)" unless stated otherwise.
- **Early exit.** The function returns only `candidate_information` and `decision_analysis` when no finding, unvalued row or carrier candidate arrives.

<a id="c012"></a>
### C.3.1 Shared constants and the test cost

| Symbol | Value | Tier | Source as cited / note |
|---|---|---|---|
| $\lambda$ (`WTP["base"]`) | 100,000; sensitivity 50,000 / 150,000 | module literal | "Neumann NEJM 2014". The registry `wtp_per_qaly` holds the same 100,000 from Vanness 2021, [PMID 33136426](../SOURCES.md#pmid-33136426), with range 51,000 to 209,000. |
| $r$ (`DISCOUNT_RATE`) | 0.03 (sensitivity 0, 0.03, 0.05) | module literal | Second Panel; the registry `discount_rate` is not read here |
| $c_{test}$ | `cost_chip` $100; `cost_wgs` $599 | derived (retail observation) | read at call time by `test_cost_for` |
| `MARGINAL_COST_FRACTION` $m_c$ | 0.60 | module literal (assumption) | Drummond 2015. Duplicates the registry `marginal_cost_fraction` (beta 0.4 to 0.8), which only the pooled engine samples. |
| COI per condition | from `econ/methods/engine.py` (`COI_KEY_TO_PARAM`): e.g. CAD $85,000, T2D $85,000, Alzheimer $200,000, BreastOvarian $150,000, Pathogenic $100,000 as stored; used restated from each source's price year (D-039): T2D $92,156.57, Alzheimer $216,838.99, BreastOvarian $178,337.04; CAD and Pathogenic have none and are used as typed | registry tiers | e.g. `coi_t2d` Parker 2024, [PMID 37909353](../SOURCES.md#pmid-37909353) |
| age for horizons | observed age, else 35 (`DEFAULT_HORIZON_AGE`, a model default) | none | `_resolve_age` |

<a id="c013"></a>
### C.3.2 Per-finding net monetary benefit (`_finding_nmb`)

**Decision and comparator.** Acting on one finding (surveillance, prevention, a genotype-guided prescription) against usual care without the finding.

**Where:** `value_of_information.py` (`_finding_nmb`, `_annuity_pv`, `_collect`, `missing_pathway_fields`). Production. `_collect` is named by the ACTIVE `economic_refusal_predicate` capability.

**Discount:** $D(H)=A(H)/H$, the trapezoidal factor averaged over the horizon $H$ ($D=1$ when $H$ is absent).

**Cost-of-illness (COI) row:**

$$
\Delta C=p\cdot RRR\cdot COI\cdot m_c\cdot D(H)\cdot h,\qquad
\Delta Q=p\cdot RRR\cdot q\cdot D(H)\cdot h,\qquad
NMB=\Delta Q\,\lambda+\Delta C-c_{int}
$$

**Pharmacogenomic row:**

$$
e=P_{rx}\,P_{ADR}\,RRR,\quad
\Delta C=e\cdot c_{ADR}\cdot m_c\cdot D(H)\cdot h,\quad
\Delta Q=e\cdot q_{ADR}\cdot D(H)\cdot h,\quad
NMB=\Delta Q\,\lambda+\Delta C-c_{int}\,P_{rx}
$$

- A refused (`econ_inert`) row returns $(0,0,0,0)$: no benefit and no intervention charge.
- A row missing `p_event`, `rrr`, `qaly`, `coi_key` or `intervention` (COI), or `pgx_key` or `intervention` (PGx), raises an error and is routed to `unvalued_findings`.

**Where each input comes from** (set in `_collect`):

- $p$: the gene anchor's penetrance (`econ/parameters/gene_anchors.py`), else the condition baseline (Parkinsons, Alzheimer, Celiac parameters), else `baseline_event_probability` 0.20 (assumption).
- $RRR$: the gene anchor, else the condition effect (T2D 0.58, Alzheimer 0.11), else `actionable_rrr` 0.30 (assumption).
- $q$: the source's own QALY figure, else 0.5. A refused row gets 0.
- $c_{int}$: the gene anchor's cost scaled by `intervention_cost_standard` value/base, else the registry default:

  | Row type | $c_{int}$ | Tier |
  |---|---|---|
  | standard | $500 | assumption |
  | ClinVar monogenic | $1,500 | assumption |
  | predicted variant | $800 | assumption |
  | PGx | $100 | derived |

- $h$: the evidence haircut (`EVIDENCE_HAIRCUT`, 0.10 to 0.50 by source; 1.0 otherwise). For predicted variants it is `predictor_ppv_no_clinvar` 0.20.
- ClinVar and predicted penetrances are first ascertainment-corrected (C.3.15).

**Horizons.**

- `_collect` sets PGx 20, curated COI 25, ClinVar 30 and predicted 25 years.
- **Gene-specific rows are re-prepared before pricing.** Every consumer reads rows that have passed through `econ/methods/pool_inputs.prepare`. That function converts a gene-specific row's lifetime penetrance to the risk over the 10-year window from the observed age (`horizon_years_personal`, assumption). It sets $H=10$ and may replace $c_{int}$ with the protocol's in-window cost. The cancer drafter documents the conversion.
- **What is excluded.** A row with no verified window or no observed age is withheld from the priced table. So is a breast/ovarian row for a man or for an unobserved sex.

**PGx parameters (`PGX_CEA`).** These belong to the PGx drafter's section. The DPYD row used below is $P_{rx}=0.005$, $P_{ADR}=0.73$, $RRR=0.466$, $c_{ADR}=\$5{,}408.31$, $q=0.179$ (Brooks 2022, [PMID 35668003](../SOURCES.md#pmid-35668003)).

| Symbol | Value | Tier | Source as cited |
|---|---|---|---|
| `baseline_event_probability` | 0.20 (0.05 to 0.45) | assumption | none |
| `actionable_rrr` | 0.30 (0.05 to 0.55) | assumption | none |
| `actionable_rrr_t2d` | 0.58 | published | [PMID 11832527](../SOURCES.md#pmid-11832527) |
| `intervention_cost_standard` / `_monogenic` / `_predicted_variant` / `_pgx` | $500 / $1,500 / $800 / $100 | assumption, assumption, assumption, derived | none (pgx: GoodRx retail) |
| `predictor_ppv_no_clinvar` | 0.20 | assumption | none |
| `horizon_years_personal` | 10 | assumption | none |
| $m_c$ | 0.60 | module literal | Drummond 2015 |
| `EVIDENCE_HAIRCUT` | 0.10 to 0.50 by source | judgment (stated in code) | none |

**Worked example 1 (synthetic T2D row).**

- **Inputs:** $p=0.2$, $RRR=0.58$, $q=2.0$, $c_{int}=500$, $H=25$, $h=1$.
- **Discount:** $A(25)=0.5+17.41315-0.5\times0.477606=17.674345$, so $D=0.706974$.
- **Cost averted:** $0.2\times0.58\times85{,}000\times0.6\times0.706974=\$4{,}182.46$.
- **QALYs:** $0.2\times0.58\times2.0\times0.706974=0.164018$.
- **NMB:** $16{,}401.79+4{,}182.46-500=\$20{,}084.25$.
- **Code:** `_finding_nmb` returns (20,084.249, 4,182.457, 0.164018, 500.0). **Match.**

**Worked example 2 (DPYD PGx row, $H=20$).**

- **Discount:** $D(20)=0.755032$.
- **Events:** $e=0.005\times0.73\times0.466=0.0017009$.
- **NMB:** $e\times0.179\times0.755032\times10^5 = \$22.99$, plus $e\times5{,}408.31\times0.6\times0.755032=\$4.17$, minus $100\times0.005=\$0.50$, gives $\$26.66$.
- **Code:** 26.655. **Match.**

**Outputs.** `nmb_rows[]` carries `nmb` (rounded to whole dollars), `dcost_averted`, `dqaly` (5 dp), `p_event`, `rrr`, the basis fields and `intervention_charged`. The rows are rendered as the per-finding table (LIVE-ECON-CALL-GRAPH, 2026-09-11; unconfirmed here). They enter the ex-post VOI (C.3.3), not the modeled total.

<a id="c014"></a>
### C.3.3 Ex-post value of information, the chip/WGS split, and hypothetical values

**Decision and comparator.** Having this genome's results (and acting on them), against no test.

**Where:** `analyze_value_of_information` (`voi_expost_point`, `voi_expost_undiscounted`, `marginal_chip_to_wgs`, `chip_value_point`); `hypothetical_terms`. Production (inferred).

$$
VOI_{post}=\sum_i \mathrm{round}(NMB_i)-c_{test},\qquad
VOI_{undisc}=\sum_i NMB_i\big|_{r=0}-c_{test},
$$
$$
VOI_{\Delta WGS}=\sum_{i\in\text{WGS-only}}\mathrm{round}(NMB_i),\qquad
V_{chip}=\sum_{i\notin\text{WGS-only}}\mathrm{round}(NMB_i)-c_{chip}
$$

At $r=0$, $A(H)=H$, so $D=1$.

**Hypothetical value of a refused row.** This is the same `_finding_nmb` with the refusal lifted. It returns None when the refusal reason mentions "twice", "double" or "already valued", or when the inputs carry no effect. It is listed with its inputs and the defaults used, and it is never summed.

| Symbol | Value | Tier | Source as cited |
|---|---|---|---|
| $c_{test}$ (WGS / chip) | $599 / $100 | derived | retail observation (registry `cost_wgs`, `cost_chip`) |
| $r$ for the undiscounted figure | 0 | by construction | none |

**Worked example.** This was assembled by hand from the two rows above; `analyze_value_of_information` itself was not run, because its pooled block calls the engine life table.

- **Totals:** with a WGS input ($c_{test}=599$), $VOI_{post}=20{,}084+27-599=\$19{,}512$. $V_{chip}=20{,}111-100=\$20{,}011$, and $VOI_{\Delta WGS}=0$ (neither row is WGS-only).
- **Undiscounted:** the T2D row becomes 28,616.
- **Hypothetical:** the same T2D row marked refused returns $(0,0,0,0)$ from `_finding_nmb`. `hypothetical_terms` gives `nmb` 20,084.25 with label "Hypothetical, based on assumptions". **Match.**

**Outputs.** `voi_expost_point`, `voi_expost_undiscounted`, `marginal_chip_to_wgs`, `chip_value_point`, and `nmb_rows[].hypothetical`. The rendered statement is gated by `econ/qualification/qualified_surface.voi_state` (a dollar figure only when evidence-qualified). The value is not in the modeled total, which is a separate engine figure.

<a id="c015"></a>
### C.3.4 Legacy probabilistic sensitivity analysis, acceptability curve and one-way tornado (`_psa`, `_tornado`)

**Decision and comparator.** As C.3.3, under parameter uncertainty.

**Where:** `value_of_information.py` (`_psa`, `_beta`, `_gamma`, `_tornado`). Production (inferred), when numpy is present. This is not the `uncertainty_psa` capability, which names `econ.engine.run_psa` (C.3.8).

For draw $j$ of $n$ (default `n_mc` 5,000; seed `DEFAULT_SEED` 20260822, numpy `default_rng`):

- $p$ and $RRR$ (COI) are drawn Beta with mean $\mu$ and concentration $\kappa$. $\kappa$ is 200, 50 or 10 for confidence high, moderate or low (`_CONFIDENCE_CONC`, unsourced); for PGx, $P_{ADR}$ and $RRR$ use $\kappa=200$.
- COI and $c_{ADR}$ are drawn Gamma with CV 0.4.
- $q$, $c_{int}$, $c_{test}$ and $\lambda$ are not drawn.
- One shared cost environment per draw, $\epsilon_j\sim\text{Lognormal}(0,0.15)$, multiplies $\Delta C$ and $c_{int}$.

$$
T_j=\sum_i\big(\Delta Q_{ij}\lambda+\epsilon_j\Delta C_{ij}-\epsilon_j c_{int,i}\big)-c_{test},\qquad
CEAC(\lambda')=\frac1n\sum_j\mathbb 1\big[T_j+\Delta Q_j(\lambda'-\lambda)>0\big]
$$

The CEAC runs over a grid of $\lambda'=0$ to 200,000 in steps of 10,000. The other outputs:

| Output | Definition |
|---|---|
| `voi_expost_mean` | $\bar T$ |
| CI | 2.5th and 97.5th percentiles |
| `prob_cost_effective` | $P(T>0)$ |
| VaR₉₅ | 5th percentile |
| CVaR₉₅ | mean of $T\le$ VaR |

**Tornado:** the deterministic total at $\lambda\in\{50{,}000,150{,}000\}$ and at $r\in\{0.05,0\}$.

**Worked example (the T2D row, $c_{test}=599$).**

- **Tornado by hand:**
  - $\lambda=50{,}000$: $0.2\times0.58\times0.706974\times(2\times5\text{e}4+51{,}000)-1{,}099=\$11{,}284$.
  - $\lambda=150{,}000$: $\$27{,}686$.
  - $r=0.05$ ($D=0.577852$): $\$15{,}726$.
  - $r=0$: $0.116\times251{,}000-1{,}099=\$28{,}017$.
  - Base: $\$19{,}485$.
- **Tornado code:** identical rows. **Match.**
- **PSA (Monte Carlo, not reproducible by hand; code output):** mean $19,578, CI $8,788 to $34,742, `prob_cost_effective` 1.0, VaR₉₅ $10,062, CVaR₉₅ $8,520. Consistency check: the CEAC at λ' = 100,000 equals `prob_cost_effective` (1.0). The mean is $93 above the deterministic $19,485. The cost-environment mean $E[\epsilon]=e^{0.01125}$ accounts for about +$42 (1.13% of $4,182 averted less 1.13% of $500). The rest is within Monte Carlo error (about $\sigma/\sqrt n\approx\$94$). Not attributed further.

**Outputs.** `voi_expost_mean`, `voi_ci_low`, `voi_ci_high`, `prob_cost_effective`, `var_95`, `cvar_95`, `ceac`, `ce_plane` and `tornado`. The framings C.3.10 to C.3.14 and C.3.18 read `voi_expost_mean`. Not in any total.

<a id="c016"></a>
### C.3.5 Expected value of perfect information over cited intervals, and sign stability (`analyze_evpi`, `voi_priors`)

**Decision and comparator.** Act or do not act on each finding, deciding now against deciding after all represented uncertainty resolves.

**Where:** `value_of_information.py` (`analyze_evpi`), `econ/parameters/voi_priors.py` (`resolve`, `licensed`, `draw_overrides`, `corner_overrides`, `coverage`). **Production (traced:** `sign_stability` ACTIVE**).**

**Licensing.** A quantity is drawn only if its registry parameter has tier ≠ assumption and both bounds.

- For a COI row the four quantities map to registry keys by condition: $p$ through `_BASELINE_PARAM_FOR_COI`, $RRR$ through `_RRR_PARAM_FOR_COI`, $q$ and COI through `COI_KEY_TO_PARAM`.
- A licensed draw *replaces* the row's own value (gene anchor or curated figure) with the condition parameter's draw.
- Every PGx quantity is refused, so PGx rows are SCENARIO_ONLY.

**Sign stability (exact, no distribution).** NMB is multilinear and increasing in each quantity, so its range over the cited box is attained at the corners:

$$
\text{stable}_i\iff \mathrm{sign}\,NMB_i(\theta^{low})=\mathrm{sign}\,NMB_i(\theta^{high})
$$

Refused rows are excluded from both the numerator and the denominator.

**EVPI**, for each shape in {registry, uniform}, over $n=4{,}000$ draws (Python `random.Random(seed)`). The registry shape uses `params.draw`: beta or gamma with SE $=(high-low)/3.92$, unclamped.

$$
EVPI=\frac1n\sum_j\sum_i\max(NMB_{ij},0)-\frac1n\sum_j\sum_{i:\bar{NMB}_i>0}NMB_{ij},\quad
MCSE=\frac{\mathrm{sd}_j(\text{paired difference})}{\sqrt n}
$$

**Reporting rule.** The figure is published only if both shapes round to the same dollar (`evpi_is_shape_invariant`). `decision_robust` is always withheld (None). `prob_decision_reversal` is the share of draws in which any row's sign differs from its expected-value action.

| Registry quantity (T2D example) | Low / high | Tier | Source as cited |
|---|---|---|---|
| `actionable_rrr_t2d` | 0.48 / 0.66 | published | DPP 2002, [PMID 11832527](../SOURCES.md#pmid-11832527) |
| `qaly_loss_t2d` | 0.8 / 5.0 | derived | Sullivan 2006 |
| `coi_t2d` | 40,000 / 180,000 | derived | [PMID 37909353](../SOURCES.md#pmid-37909353) |
| $p$ (T2D) | refused | no mapped parameter | none |

**Worked example (T2D row, $c_{int}=500$).**

- **Low corner:** $0.2\times0.48\times0.706974\times(0.8\text{e}5+40{,}000\times0.6)-500=\$6{,}558.43$.
- **High corner:** $0.2\times0.66\times0.706974\times(5\text{e}5+108{,}000)-500=\$56{,}238.89$.
- **Result:** the signs agree, so the row is stable. The code's corners are equal to the cent. **Match.**
- **Monte Carlo (code output):** EVPI $0 in both shapes, `prob_decision_reversal` 0, coverage 3 of 4 quantities licensed.
- **Variant with $c_{int}=\$6{,}000$ (code output):**
  - The corners are $1,058.43 and $50,738.89, both positive, so the row is still "stable".
  - The Monte Carlo finds `prob_decision_reversal` 0.008 and a registry-shape EVPI of $5.61 (MCSE 1.34), against $0.00 for the uniform shape.
  - The shapes disagree, so `evpi` is withheld (None).
  - The corner test bounds the cited box, while the unclamped draws go beyond it (checklist V17).
- **Estimand note:** the same row with its own $RRR=0.30$ still has its corners at 0.48 and 0.66 (point NMB $10,147, low corner $6,558).

**Outputs.**

- Fields: `evpi`, `evpi_by_shape`, `sign_stable_pathways`, `sign_unstable_pathways`, `registry_coverage`, `prob_decision_reversal`, `nb_current_information` and `nb_perfect_information`.
- Surface: the econ code places them in the main report's value-of-information section, on the "Expected Value of Perfect Information" card; `evpi_reconciliation` says this is shown in benchmark and synthetic runs, while personal runs suppress the section.
- In no total.

<a id="c017"></a>
### C.3.6 Expected value of partial perfect information (`analyze_evppi`)

**Where:** `value_of_information.py` (`analyze_evppi`). Production (inferred).

$$
EVPPI(\varphi)=E_\varphi\big[\max_a E_{\theta|\varphi}NB\big]-\max_a E_\theta NB
$$

The code estimates this by 10 strata on $\varphi$. In practice the only $\varphi$ this loop can stratify is λ (triangular 50,000/100,000/150,000), so the function **always returns `available: False`** with `reason_code` NOT_A_RESEARCHABLE_PARAMETER. The stratified estimate after that return is unreachable. The real EVPPI is `econ/methods/decision.evppi` (decision-structures drafter).

**Decision and comparator.** Which single parameter is worth resolving before acting on each finding. A research-prioritization quantity, not a value of the genome.

| Symbol | Value | Tier | Source |
|---|---|---|---|
| λ distribution | triangular(50,000, 100,000, 150,000) | module literal | "Neumann 2014" |
| draws, strata | 3,000, 10 | literals | none |

**Worked example:** `analyze_evppi([T2D row], n=200)` returns NOT_A_RESEARCHABLE_PARAMETER. **Match.** **Outputs:** `evppi` (unavailable).

<a id="c018"></a>
### C.3.7 Candidate information: a first lipid panel (`_lipid_panel_candidate`, `lipid_evsi.evaluate`)

**Decision and comparator.** Measure total cholesterol and HDL before deciding on a statin, against deciding on the stratum's prior.

**Where:** `value_of_information.py` (`_lipid_panel_candidate`), `econ/pathways/cardio/lipid_evsi.py` (`evaluate`). Production, conditional (the module is PROD_IMPORTED): `evaluate` runs only with observed age 30 to 79, sex, SBP and eGFR and no lipid panel on record. Otherwise a refusal record is returned. It is refused when:

- a panel is already observed;
- age, sex, blood pressure or eGFR is missing;
- sex is unresolved;
- age is outside 30 to 79.

Each NHANES 2021-2023 respondent $i$ in the person's age and sex stratum is a state with weight $p_i$. The weights are renormalized over states inside PREVENT's domain (TC 130 to 320, HDL 20 to 100). The dropped share is reported as `truncated_weight`.

$$
L=COI_{MACE}+q_{MACE}\lambda,\quad
NB_{none,i}=-R_iL,\quad NB_{statin,i}=-c_{st}-R_i(1-RRR)L
$$
$$
EVSI^{*}=\sum_ip_i\max(NB_{none,i},NB_{statin,i})-\max\Big(\sum_ip_iNB_{none,i},\sum_ip_iNB_{statin,i}\Big),\qquad
NIV=EVSI^{*}-c_{panel}
$$

- $R_i$: the PREVENT 10-year ASCVD risk (`wellness.bloodwork.prevent_ascvd_10yr_detailed`) at the person's own blood pressure, eGFR, smoking and diabetes values with respondent $i$'s lipids.
- The treatment threshold is $R^{*}=c_{st}/(RRR\,L)$.
- **Naming.** The code calls this EVSI, but it is the value of *perfect* information on (TC, HDL), an upper bound. `as_dict` publishes it as `evppi_on_measured_lipids`.

| Symbol | Value | Tier | Source as cited |
|---|---|---|---|
| $c_{st}$ (`cost_statin_10yr`) | $500 | derived | GoodRx retail; excludes monitoring |
| $RRR$ (`statin_rrr_primary`) | 0.275 | derived | Chou 2022, [PMID 35997724](../SOURCES.md#pmid-35997724) |
| $COI_{MACE}$, $q_{MACE}$ | $85,000 (its source states no price year, so it is used as typed: D-039); 1.5 QALY | derived | [PMID 36695182](../SOURCES.md#pmid-36695182); Sullivan 2006 |
| $c_{panel}$ | $13.09 | published (CMS 2024, CPT 80061) | literal in module |

**Worked example.**

- **Threshold by hand:** $L=85{,}000+1.5\times10^5=\$235{,}000$, so $R^{*}=500/(0.275\times235{,}000)=0.774\%$. The code prints "0.774%". **Match.** The docstring's 0.79% uses 0.27.
- **EVSI\* (code output, not reproduced by hand):** this needs the NHANES state table, which this draft did not open.

  | Synthetic person | EVSI* | NIV | P(decision changes) | Prior action |
  |---|---|---|---|---|
  | 45F, SBP 122, eGFR 95 | $49.41 | +$36.32 | 0.506 | statin |
  | 42M, SBP 120, eGFR 95 | $7.19 | −$5.90 | n/a | n/a |
  | 62F, SBP 130, eGFR 85 | $0.00 | −$13.09 | n/a | n/a |

**Outputs.** `candidate_information[0]` (`evppi_on_measured_lipids`, `evsi` as an alias, `net_information_value`, `probability_decision_changes`, `prior_action`, `risk_chain_evidence_state`). In no total.

<a id="c019"></a>
### C.3.8 Pooled reference case, as the VOI module assembles it (engine internals: engine drafter)

**Decision and comparator.** Act on all genomic findings, against usual care, with findings on one condition combined once.

**Where:** the pooled block of `analyze_value_of_information` (`_mk`, `_poolable`, `_rebuild`, `_arm`); `econ/methods/engine.py` (`pool_findings`, `ConditionPool`, `evaluate_pools`, `run_psa`, `ceac`, `tornado`). **Production (traced:** `uncertainty_psa` ACTIVE_UNDECLARED names `run_psa` and `ceac`**).**

**What VOI does before the engine sees the rows.**

- **Pool admission.** Only non-refused COI rows with a condition key enter the pool.
- **QALY override.** It is the row's own QALY only if the source stated one.
- **Adherence.** It comes from `adherence_for(condition)`.
- **Draws.** The PSA rebuilds the pools inside every draw, so baseline risk, effect and intervention cost vary. The test cost is passed as a callable, resolved per draw.
- **Simulation sizes.** `run_psa` and `ceac` use $n=1{,}500$ with the seed; `ceac` thresholds are 0, 25k, 50k, 75k, 100k, 150k and 200k.

Per pool $c$, with effective risk reductions $e_i=\min(0.999, RRR_i h_i\,adh_c)$ sorted from largest to smallest:

$$
R_c=\min\Big(\text{cap},\,1-\prod_{k}(1-e_{(k)}\,\rho^{k})\Big),\quad
\Delta C_c=\max_i p_i\,R_c\,COI_c\,m_c\,(1+r)^{-H/2},\quad
\Delta Q_c=\max_i p_i\,R_c\,q_c\,(1+r)^{-H/2}
$$
$$
\Delta\text{Cost}=\sum_c \max_i c_{int,i}\,adh_c+c_{test}-\sum_c\Delta C_c,\qquad
INMB=\lambda\sum_c\Delta Q_c-\Delta\text{Cost}
$$

- $\rho$ = `correlated_signal_penalty` (0.5, assumption).
- cap = `max_combined_rrr` (0.6, assumption).
- $m_c$ = registry `marginal_cost_fraction` (0.6).
- $H$ = `horizon_years_personal` (10).
- $q_c$ = the largest override, else the anchor.

**Frontier arms.** "No testing" (0, 0); "Genotyping chip" (the non-WGS findings, $c_{test}=c_{chip}$); "Whole-genome sequencing" (all findings, $c_{wgs}$). The WGS arm is omitted when no WGS-only finding exists.

**Structural re-estimate.** For the top three conditions by INMB, VOI calls `engine.incremental_analysis` with annual incidence $\max(10^{-4}, p_c/25)$ and an annual intervention of $c_{int,c}/10$. The 25 and 10 are literals with no stated basis.

**Worked example** (two synthetic CAD findings; adherence 0.5).

- **Inputs:** $p=0.2, RRR=0.3, h=1, c=500$ and $p=0.15, RRR=0.3, h=0.5, c=300$.
- **Risk reduction:** $e=(0.15, 0.075)$, so $R=1-(0.85)(1-0.0375)=0.181875$.
- **Discount:** $(1.03)^{-5}=0.862609$.
- **Cost averted:** $0.2\times0.181875\times85{,}000\times0.6\times0.862609=\$1{,}600.25$.
- **QALYs:** $0.2\times0.181875\times1.5\times0.862609=0.047066$.
- **Intervention:** $500\times0.5=250$.
- **Pool INMB:** $\$6{,}056.86$. Portfolio at $c_{test}=599$: $\Delta\text{Cost}=-\$751.25$, $INMB=\$5{,}457.86$.
- **Code:** `cost_averted` 1,600, `qaly_gained` 0.0471, `inmb` 6,057; CEA `incremental_cost` −751, `inmb` 5,458, verdict dominant. **Match.**

**Outputs.** `pooled_economics.cea`, `conditions`, `psa`, `ceac`, `tornado`, `decision.frontier`, `structural` and `hema`. Rendered as the reference case (LIVE-ECON-CALL-GRAPH; unconfirmed). This is the reference case, separate from the modeled total.

<a id="c020"></a>
### C.3.9 Legacy Markov cohort model and budget impact (`econ/methods/markov.py`)

**Decision and comparator.** Genomic-guided prevention against standard care, in a three-state cohort (Well, Disease, Dead). Budget impact for a 1,000,000-member plan.

**Where:** `econ/methods/markov.py` (`run_markov`, `markov_cost_effectiveness`, `validate_markov`, `budget_impact`). VOI calls `markov_cost_effectiveness(start_age=age, wtp=λ)` and `budget_impact()`, both with defaults otherwise. **Production (traced:** `markov_cohort_model` ACTIVE_UNDECLARED**).** The result is labeled LEGACY_STRUCTURAL with `life_years_evidence_qualified: False`.

**Per cycle $t$ (annual, age $a=a_0+t$, 45 cycles):**

$$
p_{WD}=1-e^{-i(1-RRR\cdot g)},\quad p_{bg}=1-e^{-10^{-4}e^{0.085\max(0,a-20)}},\quad p_{ex}=1-e^{-0.035}
$$

$g=1$ in the guided arm. If $p_{WD}+p_{bg}>1$, both are scaled down proportionally.

**Transition matrix:** rows Well $[1-p_{WD}-p_{bg},\ p_{WD},\ p_{bg}]$; Disease $[0,\ 1-\min(1,p_{bg}+p_{ex}),\ \min(1,p_{bg}+p_{ex})]$; Dead absorbing.

$$
C=\sum_t w_t(1+r)^{-t}\big[W_t(c_W+g\,c_{int})+S_tc_D\big],\quad
Q=\sum_t w_t(1+r)^{-t}(W_tu_W+S_tu_D),\quad w_0=w_{44}=\tfrac12
$$

The payoffs are valued on start-of-cycle occupancy.

**Incremental results.** $\Delta C$ and $\Delta Q$ are differenced from unrounded totals. $ICER=\Delta C/\Delta Q$, suppressed (None) when dominant or dominated. $NMB=\lambda\Delta Q-\Delta C$.

**Budget impact** (undiscounted, $E=10^6\times0.08$ eligible, uptake $u_y=(0.05,0.12,0.20,0.28,0.35)$):

$$
\text{tested}^{new}_y=E(u_y-u_{y-1}),\quad A_y=0.2Eu_y,\quad
NET_y=300\,\text{tested}^{new}_y+250A_y-900A_y\min\!\big(1,\tfrac{y-1}{2}\big),\quad PMPM_y=\frac{NET_y}{12\times10^6}
$$

| Symbol | Value | Tier | Source |
|---|---|---|---|
| $i$, $RRR$ | 0.010, 0.30 | function defaults (unregistered) | none |
| $c_{int}$, $c_D$, $c_W$ | 250, 12,000, 0 per year | function defaults | none |
| $u_W$, $u_D$ | 0.90, 0.68 | function defaults | none |
| Gompertz $a$, $b$; excess | 1e-4, 0.085; 0.035 | unregistered | none |
| BIA test cost | $300 | function default | none |
| offset per actionable | $900 per year | assumption (`bia_annual_offset_per_actionable`, not sampled) | none |

**Worked example** (age 35; an independent re-implementation of the equations above).

- **Standard care:** $C=29{,}386.63$, $Q=20.0041$.
- **Guided:** $C=26{,}725.96$, $Q=20.4405$.
- **Increments:** $\Delta C=-2{,}660.67$, $\Delta Q=0.4363$, $\Delta LY=0.3218$, ICER None, $NMB=\$46{,}293.48$, verdict dominant.
- **Code:** identical. **Match.**
- **Budget impact:**

  | Year | Net | PMPM |
  |---|---|---|
  | 1 | $1,400,000 | 0.1167 |
  | 2 | $1,296,000 | 0.108 |
  | 3 | −$160,000 | −0.0133 |
  | 4 | −$992,000 | n/a |
  | 5 | −$1,960,000 | n/a |

  The cumulative total is −$416,000, the same in hand and code. **Match.**

**Outputs.** `markov` (with `validation`) and `budget_impact`. The Markov life-years and NMB are rendered, per LIVE-ECON-CALL-GRAPH (2026-09-11; unconfirmed). In no total.

<a id="c021"></a>
### C.3.10 Health capital (Grossman) (`analyze_health_capital`)

**Decision and comparator.** Informed against uninformed health investment over 50 years from the person's age.

**Where:** `value_of_information.py` (`analyze_health_capital`, `GROSSMAN`). Production (inferred).

$$
\delta(a)=0.015\,e^{0.035\max(0,a-20)},\quad
H^U_{t+1}=\max(0,H^U_t(1-\delta)+0.012),\quad
H^I_{t+1}=\max(0,H^I_t(1-\delta)+0.012\times1.06)
$$
$$
PV_{gap}=\sum_{t=0}^{50}\frac{H^I_t-H^U_t}{1.03^t},\qquad \text{monetized}=PV_{gap}\times\lambda\times0.10
$$

- The floor age is the first age at which $H\le0.30$.
- Parameters: $\delta_0=0.015$, $g=0.035$, floor 0.30, efficiency 0.06 (`GROSSMAN`, uncited constants; "Grossman 1972").
- The investment of 0.012 and the factor 0.10 are inline literals with no stated basis.

**Decision and comparator.** Not a decision: an illustrative restatement of why information is worth more earlier in life. Informed investment is compared with uninformed investment.

| Symbol | Value | Tier | Source as cited |
|---|---|---|---|
| $\delta_0$, $g$ | 0.015, 0.035 | uncited constant | Grossman 1972 (no PMID) |
| floor, efficiency gain | 0.30, 0.06 | uncited constant | same |
| investment, monetization factor | 0.012, 0.10 | inline literal | none |
| horizon | 50 years | function default | none |

**Worked example** (an independent re-implementation of the equations above).

- **Age 35:** $PV_{gap}=0.18981$, monetized $\$1{,}898$; floor ages 73 (uninformed) and 74 (informed).
- **Age 60:** 0.11418, $\$1{,}142$.
- **Code:** identical. **Match.**

**Outputs.** `health_capital` (illustrative). In no total.

<a id="c022"></a>
### C.3.11 Real option: test now or defer (`analyze_real_option`)

**Decision and comparator.** Test now against deferring $T=0$ to 5 years.

**Where:** `value_of_information.py` (`analyze_real_option`). Production (inferred). VOI passes $V=\texttt{voi\_expost\_mean}+c_{test}$.

$$
\text{value}(T)=\frac{V\,(1-\min(1,T/H))-c_{test}(1-0.10)^T}{1.03^T},\qquad H=\max(1,85-\text{age})
$$

- The option value is $\max_T \text{value}(T)-\text{value}(0)$.
- `knowledge_growth` (0.08) enters only as $(1+k)^0$, and `vol` (0.45) is unused.

| Symbol | Value | Tier | Source as cited |
|---|---|---|---|
| price decline $c$ | 0.10 per year | uncited constant | Dixit & Pindyck 1994 (no PMID) |
| knowledge growth $k$, volatility | 0.08, 0.45 | uncited constants (unused) | same |
| life horizon | 85 years | literal | none |
| deferral window | 0 to 5 years | function default | none |

**Worked example** ($V=19{,}578+599$, $c_{test}=599$, age 35, $H=50$).

- **Schedule by hand:**

  | $T$ (years deferred) | value($T$) |
  |---|---|
  | 0 | $19,578 |
  | 1 | $18,674 |
  | 2 | $17,801 |
  | 3 | $16,957 |
  | 4 | $16,144 |
  | 5 | $15,359 |

- **Result:** test now, option value 0.
- **Code:** identical. **Match.**

**Outputs.** `real_option` (with `voi_state`). In no total.

<a id="c023"></a>
### C.3.12 Risk adjustment and expected utility (`_risk_adjusted`, `analyze_utility`)

**Where:** `value_of_information.py` (`_risk_adjusted`, `analyze_utility`). Production (inferred).

The standard deviation is recovered from the legacy PSA's interval: $\sigma=(CI_{hi}-CI_{lo})/3.92$. With $\mu=\texttt{voi\_expost\_mean}$:

$$
ROI=\mu/c_{test},\quad \text{RtV}=\mu/\sigma,\quad
CE_{risk}=\mu-\tfrac{\gamma}{2}\frac{\sigma^2}{\max(|\mu|,1)}\ (\gamma=2),\quad
CE_{\gamma}=\mu-\tfrac{\gamma}{2}\frac{\sigma^2}{W+\mu}\ (\gamma\in\{1,2,4\},\ W=60{,}000)
$$

The risk premium is $\mu-CE_\gamma$. The two certainty-equivalent formulas differ (checklist V26).

**Decision and comparator.** Not a decision: restatements of ex-post VOI as a return, a dispersion ratio and certainty equivalents.

| Symbol | Value | Tier | Source as cited |
|---|---|---|---|
| $\gamma$ (risk-adjusted) | 2 | literal | none |
| $\gamma$ (utility) | 1, 2, 4 | literal | Arrow 1963; Pratt 1964 (no PMID) |
| $W$ | $60,000 | model reference agent | none |
| CI-to-SD divisor | 3.92 | convention | none |

**Worked example** ($\mu=19{,}578$, CI 8,788 to 34,742).

- **Dispersion and return:** $\sigma=6{,}620.92$; ROI 32.7; RtV 2.96.
- **Risk-adjusted certainty equivalent:** $CE_{risk}=19{,}578-6{,}620.92^2/19{,}578=\$17{,}339$.
- **Expected-utility certainty equivalents:** $CE_{1,2,4}=\$19{,}303$, $\$19{,}027$, $\$18{,}476$.
- **Code:** identical. **Match.**

**Outputs.** `risk_adjusted`, `utility`. In no total.

<a id="c024"></a>
### C.3.13 Behavioral framing: prospect theory and present bias (`analyze_behavioral`)

**Where:** `value_of_information.py` (`analyze_behavioral`). Production (inferred).

$$
\pi=\min(0.95,\max(0.05,\tfrac{\mu}{\mu+\sigma})),\quad
w(\pi)=\frac{\pi^{0.61}}{(\pi^{0.61}+(1-\pi)^{0.61})^{1/0.61}},\quad
PT=w(\pi)\mu^{0.88}-2.25\,c_{test}^{0.88}
$$

- $PT$ is reported in dollars as $\mathrm{sign}(PT)\,|PT|^{1/0.88}$.
- $PV_{exp}=\sum_{t=1}^{30}\tfrac{\mu}{30}1.03^{-t}$, $PV_{hyp}=0.7\,PV_{exp}$, and the adoption gap is $PV_{exp}-PV_{hyp}$.
- Parameters: Tversky and Kahneman 1992 (0.88, 2.25, 0.61); the present bias 0.7 is a literal.

**Decision and comparator.** Not a decision: a predicted-uptake restatement of ex-post VOI (buy the test or not, under behavioral preferences).

| Symbol | Value | Tier | Source as cited |
|---|---|---|---|
| $\alpha$, $\beta$, loss aversion, weighting $\gamma$ | 0.88, 0.88, 2.25, 0.61 | literature constants | Kahneman & Tversky 1979; Tversky & Kahneman 1992 (no PMID) |
| present bias | 0.7 | literal | Laibson 1997 (no PMID) |
| horizon | 30 years | function default | none |

**Worked example** ($\mu=19{,}578$, $\sigma=6{,}620.92$, $c_{test}=599$).

- **Prospect theory:** $w(\pi)=0.566$; $PT=\$8{,}135$.
- **Discounting:** $PV_{exp}=\$12{,}791$, $PV_{hyp}=\$8{,}954$, gap $\$3{,}837$.
- **Code:** identical. **Match.**

**Outputs.** `behavioral`. In no total.

<a id="c025"></a>
### C.3.14 Welfare comparison and information economics (`analyze_welfare_comparison`, `analyze_insurance_economics`)

**Decision and comparator.** Local analysis against centralized analysis.

**Where:** `value_of_information.py`. Production (inferred). VOI passes $B_L=\texttt{voi\_expost\_mean}+c_{test}$.

$$
B_C=1.15B_L,\quad P_{exp}=1-0.98^{40},\quad E[L]=P_{exp}\cdot25{,}000\cdot1.03^{-20},\quad
S_L=B_L-c_{test},\quad S_C=B_C-c_{test}-E[L]
$$
$$
p^{*}=1-\Big(1-\min\big(1,\tfrac{B_C-B_L}{25{,}000\cdot1.03^{-20}}\big)\Big)^{1/40},\quad
SS_L=0.85S_L,\ SS_C=0.60S_C,\ \text{access}=0.25\max(0,S_L)
$$

All parameters are function defaults. The participation figures 0.85 and 0.60 cite Miller and Tucker 2018 (no PMID). `analyze_insurance_economics` produces text only, embedding $\mu$ and the EVPI.

| Symbol | Value | Tier | Source as cited |
|---|---|---|---|
| capability premium | 0.15 | function default (assumption) | none |
| annual breach probability, horizon | 0.02, 40 years | function default | none |
| loss given breach | $25,000 | function default | none |
| participation local / central | 0.85 / 0.60 | function default | Miller & Tucker 2018 (no PMID) |

**Worked example** ($B_L=20{,}177$).

- **Benefits and privacy loss:** $B_C=23{,}203.55$; $P_{exp}=0.5543$; $E[L]=\$7{,}672.56$.
- **Surplus:** $S_L=19{,}578$; $S_C=14{,}931.99$; local is preferred.
- **Breakeven breach rate:** $p^*=0.00615$.
- **Social surplus:** $SS_L=16{,}641$, $SS_C=8{,}959$, access gain $4,894.
- **Code:** identical. **Match.**

**Outputs.** `welfare`, `information_economics`. In no total.

<a id="c026"></a>
### C.3.15 Ascertainment correction and winner's-curse shrinkage (`analyze_penetrance_posterior`, `shrink_effect_size`)

**Where:** `value_of_information.py`.

- `analyze_penetrance_posterior` is production (inferred). It is applied in `_collect` to ClinVar and predicted rows, and in `pool_inputs._corrected`.
- `shrink_effect_size` is PROD_IMPORTED with no readable caller.

$$
o=\frac{p}{1-p},\quad o_{pop}=\frac{o}{\kappa},\quad o_{post}=o_{pop}\cdot BF,\quad p_{post}=\frac{o_{post}}{1+o_{post}}
$$

- $\kappa=2.0$.
- $BF=0.8$ without a family history and $2.5$ with one.
- $p$ is clipped to [1e-6, 0.999].

$$
\hat\beta^{*}=\begin{cases}0.5\,\hat\beta & |z|\le5.45\\ \hat\beta\,\max\big(0.35,\ (|z|-0.55\cdot5.45)/|z|\big) & |z|>5.45\end{cases}
$$

**Decision and comparator.** Not a decision: input corrections applied before pricing.

| Symbol | Value | Tier | Source as cited |
|---|---|---|---|
| ascertainment inflation $\kappa$ | 2.0 | literal | Begg 2002; Gabai-Kapara 2014 (no PMID in code) |
| Bayes factor without / with family history | 0.8 / 2.5 | literal | same |
| discovery threshold $|z|$ | 5.45 | convention ($p<5\times10^{-8}$) | Zhong & Prentice 2008 (no PMID) |
| shrinkage constants | 0.5, 0.55, 0.35 | literal | none |

**Worked example.**

- **Penetrance, no family history:** $p=0.6$ gives $o=1.5$, then 0.75, then 0.60, so $p_{post}=0.375$.
- **With a family history:** 0.6522.
- **Shrinkage:** $\hat\beta=0.05$, SE 0.005 ($z=10$) gives a factor 0.70025, so 0.03501. At $z=4$: $0.01$.
- **Code:** identical. **Match.**

**Outputs.** `penetrance_corrected` on rows; `penetrance_correction`. These are inputs, not values.

<a id="c027"></a>
### C.3.16 Carrier-panel prior from runs of homozygosity (`assess_carrier_panel_prior`)

**Where:** `value_of_information.py` (`assess_carrier_panel_prior`, `ROH_FOUNDER_F_THRESHOLD`, `ROH_PANEL_TIERS`). Production (inferred).

**Tier rule:**

- "recent" if any long run is present ($n_{long}>0$ or $F_{long}>0$);
- else "founder" if $F_{ROH}\ge0.020$;
- else "none";
- if ROH was not assessed (`risk.roh.was_assessed` False), no tier.

The 0.020 threshold is calibrated on 11 public genomes (the code reports a mean of 0.0139 and SD 0.0017). The block attaches `valuation = roh_panel_value(tier)` (C.2.7, D-036), or `roh_panel_value(None)` when there is no tier.

**Decision and comparator.** Whether to buy an expanded or ancestry-matched carrier panel rather than a minimal one. The tier selects the multiplier in C.2.7.

| Symbol | Value | Tier | Source as cited |
|---|---|---|---|
| founder threshold $F_{ROH}$ | 0.020 | calibrated on 11 public genomes | code comment |
| recent signal | any long run | rule | Kirin 2010 (no PMID in code) |

**Worked example:** with tier "recent" the valuation is C.2.7's $2,866.90. With no ROH input it is $36.62 (C.2.7). **Outputs:** `carrier_panel_prior` (tier, recommendation, `valuation`). In no total.

<a id="c028"></a>
### C.3.17 Employer view and price panel

**Where:** `analyze_value_of_information` (the `employer_value` block), `_price_panel`. Production (inferred).

$$
\text{gross benefit}=\sum_{NMB_i>0}NMB_i,\quad \text{gross cost}=\sum_{NMB_i<0}NMB_i,\quad
\text{cost component}=\sum_i\Delta C_i-c_{test},\quad \text{total}=VOI_{post}
$$

The price panel sums the à-la-carte list prices to $\$1{,}600$ against `CONSOLIDATED_PRICE` $300. This is a price, not a value.

**Decision and comparator.** Not a decision: an employer-facing restatement of ex-post VOI, and a price list (price, not value).

| Symbol | Value | Tier | Source |
|---|---|---|---|
| à-la-carte items | $250, $350, $250, $350, $200, $200 | literal | none |
| `CONSOLIDATED_PRICE` | $300 | literal | none |

**Worked example:** with the two rows of C.3.3, the gross benefit is $20,111, the cost component is $4,182 + $4 − $599 = $3,587, and the total is $19,512 (by hand). The code's `_price_panel()` returns 1,600 and 300. **Match.** `_pgx_count` is always 0 by static reading (checklist V35).

**Outputs:** `employer_value`, `price`. In no total.

<a id="c029"></a>
### C.3.18 Personalized panel (`econ/methods/cohort_simulator.personalize_for_report`)

**Decision and comparator.** No test against a genotyping chip against whole-genome sequencing, for this person.

**Where:** `econ/methods/cohort_simulator.py` (`personalize_for_report`, `data_asset_ltv`, `simulate_cohort`, `_persona_findings`), `econ/methods/frontier.py` (`cost_effectiveness_frontier`, `frontier_psa`). PROD_IMPORTED, conditional: `econ/contracts.py` says stage 18 attaches it as `voi_result["personalized"]` (the caller is outside read scope). It returns `available: False` unless `voi_state` is established (an evidence-qualified VOI value).

**Strategies.** $T=\texttt{voi\_expost\_mean}$, $\sigma=(CI_{hi}-CI_{lo})/3.92$, and $\Delta_W$ = `marginal_chip_to_wgs`.

| Strategy | Cost | QALYs |
|---|---|---|
| No testing | $0 | 20 |
| Genotyping chip | $100 | $20+V_{chip}/\lambda$ |
| Whole-genome sequencing | $600 | $20+V_{wgs}/\lambda$ |

- For a chip input, $V_{chip}=T$ and $V_{wgs}=T+\Delta_W$. For a WGS input, $V_{chip}=\max(0,T-\Delta_W)$ and $V_{wgs}=T$.
- QALY SD is $\sigma/\lambda$.
- $T$ is already net of the run's test cost, and the strategy cost is charged again (checklist V40).

**Frontier.** The frontier removes dominated and extendedly dominated strategies and reports ICERs; the recommended strategy is the last with ICER ≤ λ.

**Frontier PSA** (3,000 draws, seed 20260822):

- a shared baseline $N(20, \text{sd}_0)$, plus independent $N(\Delta Q, \sigma/\lambda)$ increments;
- costs drawn Gamma with SD $0.30c+25$;
- $P(\text{optimal})$ is the share of draws in which each strategy has the largest NMB.

**Data asset:**

$$
PV=\sum_{t=0}^{Y}\frac{T(1.07)^t}{1.03^t},\quad PV_0=\sum_{t=0}^{Y}\frac{T}{1.03^t},\quad
\text{durability}=1-\frac{T}{PV_0},\quad \text{appreciation}=\frac{PV}{PV_0}-1,\quad Y=\max(5,\min(20,\mathrm{round}(85-\text{age})))
$$

The percentile is the share of the reference population (`simulate_cohort(n=8000, seed=20260803)`) with a value below $T$.

| Symbol | Value | Tier | Source as cited |
|---|---|---|---|
| strategy costs | $0 / $100 / $600 | literal | none |
| base QALYs | 20 | literal | none |
| knowledge growth, years | 0.07, 5 to 20 | literal | none |
| reference population | 8,000 personas, seed 20260803 | literal; prevalences cited in `PREVALENCE` | e.g. Lazarin 2013 (no PMID in code) |
| frontier PSA cost SD | $0.30c+25$ | literal | none |

**Worked example** ($T=19{,}578$, chip input, $\Delta_W=0$, age 40).

- **Frontier ICER, chip against none:** $100/(19{,}578/10^5)=\$511$ per QALY. WGS (same QALYs, $600) is dominated, so the chip is recommended. **Match.**
- **Frontier PSA at $100,000 (code output):** chip 0.53, WGS 0.47.
- **Data asset ($Y=20$):** $PV=\$617{,}945$, $PV_0=\$310{,}849$, durability 0.937, appreciation 0.988. Hand and code agree. **Match.**
- **Reference population (code output):** mean $2,811, median $1,249. $T$ sits at the 97th percentile.
- **How the reference population is priced:** two persona lines were checked by hand.
  - **Recessive carrier line:** $p=0.04$, $RRR=0.5$, $q=0.2$, Pathogenic COI $100,000, $c=400$, $H=5$. $D(5)=A(5)/5=4.648403/5=0.929681$, so $NMB=0.04\times0.5\times0.929681\times(0.2\times10^5+10^5\times0.6)-400=\$1{,}087.49$. The code is equal. This line uses the carrier literals the production `_collect` refuses (checklist V41).
  - **Generic PGx line:** no horizon, so undiscounted: $\$162.00$.

**Outputs.** `personalized` (`frontier`, `ceac`, `ltv`, `population_percentile`, `plain_english`). The renderer named in LIVE-ECON-CALL-GRAPH is `_build_personalized_voi_html` (2026-09-11; unconfirmed). In no total.

<a id="c030"></a>
## C.4 Wellness and supplement economics

**Reachability.** `wellness/supplement_economics.py` is PROD_IMPORTED. Its entry point `price_stack` is called by `wellness/supplements.py` (`build_supplement_stack`, PROD_IMPORTED), so it is production (inferred). It is conditional on a positive-tier supplement stack: a test-first row needs a genotype-selected card with a lab-checkable premise, and a decision row needs a stated drug or a triggered safety block. It is rendered by `wellness/supplement_dashboard.py` (`render_dashboard_html` for the supplements page, `render_report_section` for the main-report section).

**Input data.** The prices, prevalences and need lines are read from `data/supplements/economics.json` and `data/supplements/product_evidence.json`. Those files are outside the folders this draft may read, so **every worked example in C.4 uses labeled illustrative inputs** run through the module's own functions. No repository price is quoted.

<a id="c031"></a>
### C.4.1 Test first or take it blind (`compare_strategies`, `test_first_rows`)

**Decision and comparator.** For a genotype-selected product whose premise a lab test can check (vitamin D, B12, ferritin, omega-3 index): confirming test plus the product only if the result shows a need ("test first"), against twelve months of the product bought blind.

**Where:** `wellness/supplement_economics.py` (`compare_strategies`, `test_first_rows`, `_prevalence`, `_sensitivity`, `_status`). Production (inferred).

$$
C_{blind}=12\,m_b,\qquad C_{TF}=c_t+c_x+P_{need}\cdot12\,m_n,\qquad
p^{*}=\frac{12m_b-c_t-c_x}{12\,m_n},\qquad c_t^{*}=12m_b-c_x-P_{need}\,12m_n
$$

- $m_b$: the monthly price bought blind; $m_n$: the monthly price after a positive test (`if_need_product`, or the same product).
- $c_t$: the confirming test(s).
- $c_x=\sum_k P_k(c_k+12m_n[\text{then\_product}])$: the expected follow-up tests.

**Reading $p^*$:**

- test first is cheaper while $P_{need}<p^*$;
- $p^*\ge1$: cheaper at any prevalence;
- $p^*\le0$: blind is cheaper at any prevalence;
- $m_n=0$: test first costs only the tests.

**Status of the row:**

- any default input → DEFAULT / ASSUMPTION, tier research;
- any derived input → DERIVED, tier evidence;
- otherwise VERIFIED, tier evidence.

**Refusals and extras:**

- A sex-split prevalence with sex undetermined fails closed. The break-even is still computed, but the expected cost of testing first is NOT CALCULATED.
- A card whose lab result is already in the bloodwork is NOT CALCULATED.
- Sensitivity tests (for example an unsourced draw fee) are shown beside the figure, never in it.
- No QALY is computed.

| Symbol | Value | Tier | Source |
|---|---|---|---|
| months | 12 | literal | none |
| $m_b$, $m_n$, $c_t$, $c_x$, $P_{need}$ | per product | per input: sourced, derived or default | `data/supplements/economics.json`, `product_evidence.json` (outside read scope) |

**Worked example** (illustrative: $m_b=m_n=\$12$, $c_t=\$36$, $P_{need}=0.25$).

- **Blind:** $C_{blind}=\$144$.
- **Test first:** $C_{TF}=36+0.25\times144=\$72$.
- **Thresholds:** $p^*=(144-36)/144=0.75$; $c_t^*=144-36=\$108$.
- **Code:** `compare_strategies` returns `blind_cost` 144, `test_first_cost` 72, `break_even_prevalence` 0.75 and `break_even_test_price` 108, cheaper "test_first". `test_first_rows` on a synthetic card and tables returns status VERIFIED, tier evidence. **Match.**
- **Second case** ($m=10$, $c_t=150$): $p^*=-0.25$, so blind is cheaper at any prevalence. **Match.**
- **Third case** ($m_b=20$, $m_n=8$, $c_t=40$, $c_x=0.3\times25$): $p^*=2.0052$. **Match.**

**Outputs.** `economics.test_first[]` (`result`, `inputs`, `status`, `tier`, `label` "Cost comparison only: not a health benefit ..."). Not summed and not in any total.

<a id="c032"></a>
### C.4.2 Priced avoid decisions: K2 with a vitamin K antagonist, withheld products, iron units

**Decision and comparator.**

- **K2:** vitamin D3 alone against D3 plus K2, for someone on (or starting) a vitamin K antagonist.
- **Withheld products:** withholding a genotype-selected product (HFE iron gate, whole-gene safety blocks) against taking it.

**Where:** `supplement_economics.py` (`_k2_rows`, `_withheld_rows`, `_avoid_row`, `_iron_units`, `_interaction_rows`). Production (inferred). The incremental cost uses `econ/pathways/pathway.incremental_cost` = intervention − comparator, so avoided costs sit in the comparator arm.

**K2** (one year; $E=1$ under the project's linked-evidence rule for an AVOID decision):

$$
C_{comp}=12\,m_{D3K2}+p_{INR}\,n_{INR}\,c_{INR},\qquad C_{int}=12\,m_{D3}(\text{dose})+(1-E)\,p_{INR}\,n_{INR}\,c_{INR},\qquad \Delta C=C_{int}-C_{comp}
$$

`_price_at_dose` prices D3 alone at the card's IU dose, bought as whole units of each listing: $\text{median}_\ell\big(\tfrac{\text{price}_\ell}{\text{count}_\ell}\lceil \text{IU}/\text{IU}_\ell\rceil\times30\big)$.

**Withheld product with no priced alternative needed** ($E=1$, alternative not taken): $C_{int}=0$, $C_{comp}=12\sum m$, $\Delta C=-12\sum m$. The health term is NOT CALCULATED.

The row is NOT CALCULATED when:

- the alternative is a clinician-directed treatment with no price;
- any price is missing.

**Iron units** (a quantity, not a price): extra phlebotomy units per year $=\text{mg/day}\times365\times f_{abs}/\text{mg per unit}$.

**Interaction rows** without a measured event rate and event cost are NOT CALCULATED, with the reason.

| Symbol | Value | Tier | Source |
|---|---|---|---|
| $E$ (avoid decision) | 1.0 | rule | project linked-evidence rule, 2026-10-01 |
| $p_{INR}$, $n_{INR}$, $c_{INR}$, product prices | per table | sourced or default per input | `data/supplements/economics.json` (outside read scope) |
| D3 unit pricing | whole units × 30 days | rule | `_price_at_dose` |

**Worked example** (illustrative: $m_{D3K2}=\$15$; two D3 listings, 120 and 240 units of 2,000 IU at $12 and $18; dose 4,000 IU; $p_{INR}=0.2$, $n_{INR}=2$, $c_{INR}=\$5.50$).

- **Dose price:** the D3 monthly at dose is the median of $\{0.10\times2\times30,\ 0.075\times2\times30\}=\{6.00,4.50\}$, so $\$5.25$.
- **Comparator:** $C_{comp}=180+0.2\times2\times5.5=\$182.20$.
- **Intervention:** $C_{int}=12\times5.25=\$63.00$.
- **Incremental:** $\Delta C=-\$119.20$.
- **Code:** `_k2_rows` returns `cost_intervention` 63.0, `cost_comparator` 182.2, `incremental_cost` −119.2, status VERIFIED. **Match.**
- **Withheld iron at $8 a month:** $\Delta C=-\$96.00$. **Match.**

**Outputs.** `economics.decisions[]` (`cost_intervention`, `cost_comparator`, `incremental_cost`, `incremental_qaly` None, `nmb` None, `not_calculated_parts`). Not summed.

<a id="c033"></a>
### C.4.3 Stack price arithmetic (`wellness/supplements.py`, `supplement_intelligence.py`, `supplement_dashboard.py`)

**Where:**

- `wellness/supplements.py` (`attach_product_evidence`, `_price_at_dose`, `_price_d3_only`, the stack summary);
- `wellness/supplement_intelligence.py` (`_cost_per_day`);
- `wellness/supplement_dashboard.py` (per-day fallback).

All production (inferred).

$$
M=\sum_{\text{positive-tier cards}} m_c,\qquad \text{per day}=\frac{\sum m_c}{30.4}
$$

- $m_c$ is the researched US retail median where sourced, else the catalog estimate, labeled "GenomeLens catalog retail estimate (default assumption, not sourced)".
- A computed vitamin D dose replaces $m_c$ with the whole-unit price at that dose (C.4.2).
- `DAYS_PER_MONTH` = 30.4; the dashboard retypes 30.4 when the intelligence block gives no figure.
- `wellness/vitamin_d_dosing.py` computes the lab-driven dose and prices nothing itself.

**Decision and comparator.** Not a decision: the price of the recommended stack.

| Symbol | Value | Tier | Source |
|---|---|---|---|
| days per month | 30.4 | literal | none |
| catalog monthly prices | $7 to $28 | default assumption, not sourced | `wellness/supplements.py` |

**Worked example:** two cards at $12 and $22 give $M=\$34$ and a per-day cost of $1.12 (34/30.4 = 1.118). This was not run as a stack, because the card prices come from out-of-scope data. The formula was read from the code.

**Outputs:** `stack_summary.monthly_total_usd`, `total_estimated_cost_usd_monthly`, `intelligence.cost_per_day_usd`. Not in any total.

<a id="c034"></a>
### C.4.4 Curated wellness economics, refused (`econ/totals/health_economics.py`, `WELLNESS_ECONOMICS`)

**Decision and comparator.** Acting on a wellness prediction (targeted supplementation, a genotype-matched training program, a chronotype schedule), against no action.

**Where:** `econ/totals/health_economics.py` (`WELLNESS_ECONOMICS`, `_wellness_findings`, `_src_declares_genre_mismatch`, `_withheld_value`). **Production (traced:** `source_genre_refusal` ACTIVE; its record lists the Nutrition entry as not reproduced and unverified**).**

**How a row is built.** A prediction whose result text contains "reduced", "impaired", "low", "poor", "slow", "deficien" or "elevated risk" yields one record per category, with the curated `cost`, `outcome_value`, `prevalence` and `qaly_gain`. The curated per-finding engine (another drafter) would then compute ROI $=\text{outcome\_value}/\text{cost}$.

**Why every row is refused.** Every row's `src` begins "SOURCE-GENRE MISMATCH", so the refusal replaces the money:

$$
\text{outcome\_value},\ \text{qaly\_gain}\ \to\ (\text{None},\ \text{None}),\qquad \text{ROI},\ NPV_{3y},\ \text{payback}\to\text{None}
$$

The curated figures are kept as `curated_outcome_value` and `curated_qaly_gain`.

| Category | cost | outcome_value | prevalence | qaly_gain | Source as cited (declared mismatch) |
|---|---|---|---|---|---|
| Nutrition | $300 | $8,000 | 0.25 | 0.15 | Holick 2007, [PMID 17634462](../SOURCES.md#pmid-17634462) (narrative review) |
| Fitness | $600 | $12,000 | 0.20 | 0.20 | Bouchard 2011, [PMID 21183627](../SOURCES.md#pmid-21183627) (association study) |
| Sleep | $200 | $6,000 | 0.30 | 0.10 | Jones 2019, [PMID 30696823](../SOURCES.md#pmid-30696823) (GWAS) |

**Worked example.** `_src_declares_genre_mismatch` returns True for all three `src` strings, which contain "SOURCE-GENRE MISMATCH". `_withheld_value` returns (None, None) for a row without a ZERO_DECISION_DELTA or MEASURED_NULL state. This was read from the code; the refusal branch itself is recorded as ACTIVE in the reachability file. Not reproduced by running the producer.

**Outputs.** The finding stays visible with no dollar value. Not in any total.

<a id="c035"></a>
## C.5 Cost machinery (`econ/parameters/`)

<a id="c036"></a>
### C.5.1 Currency and price-year conversion: what happens to a cost with no US price (`currency.py`)

**Rule (project, 2026-10-15): everything has a cost.**

1. A US price is preferred (a Medicare payment or a US cost study).
2. If there is none, the best-matched foreign figure is converted and labeled a transfer.
3. If no figure exists at all, the gap stays; nothing is invented.

**Where:** `econ/parameters/currency.py` (`to_usd`, `inflate_usd`, `usd_per_unit`, `ppp`, `us_medical_index`, `Converted`). PROD_IMPORTED. `inflate_usd` is reached in production through the ABCA3 floor (C.2.6). The `to_usd` callers are the pediatric models (TOOL_ONLY).

$$
V_{mkt}=x\cdot FX_{G.5A}(y)\cdot\frac{CPI_{med}(2024)}{CPI_{med}(y)},\qquad
V_{PPP}=\frac{x}{PPP_{country}(y)}\cdot\frac{CPI_{med}(2024)}{CPI_{med}(y)}
$$

- The method defaults to market; PPP is carried as the sensitivity.
- **Lower bound.** A transfer whose $V_{mkt}<V_{PPP}$ is labeled a LOWER BOUND.
- **Price years past the index.** A price year after 2024 (the last full CPI year) is not restated (inflator 1). A target year after 2024 raises an error.
- **Sources.** The rates and indexes are pinned in `data/econ/currency_conversion.json`: Federal Reserve G.5A, BLS CUUR0000SAM and World Bank PA.NUS.PPP.
- **What conversion does not fix.** Perspective, discount rate, comparator, endpoint and case mix keep their source's values.

**Decision and comparator.** Not a decision: a conversion carrier for any foreign or past-year price.

| Input | Value |
|---|---|
| CPI-U medical care 2011 / 2016 / 2022 / 2023 / 2024 | 400.257 / 463.675 / 546.553 / 549.084 / 563.841 |
| AUD (USD per AUD) 2016 / 2022 / 2023 | 0.7445 / 0.6951 / 0.6644 |
| EUR 2016 | 1.1072 |
| PPP AUS 2016 / 2023 | 1.450156 / 1.337468 |

**Worked example.**

- **AUD 30,182 (2016, Australia):** $30{,}182\times0.7445\times563.841/463.675=\$27{,}324.72$. PPP gives $25,309.07, so this is not a lower bound. **Match.**
- **AUD 595 (2023; the year the canonical record states for the partner screen):** $595\times0.6644\times1.026876=\$405.94$, and PPP gives $456.83 (lower bound). The reproductive modules instead use $595\times0.65=\$386.75$.
- **Schofield 2025 lifetime cost, A$245,310.25 (taken as 2022):** $\$175{,}908.71$, against $159,451.66 in C.2.7.
- **EUR 4,682 (2016, Germany; the CF nondrug stream):** $\$6{,}303.77$, against $5,182.97 in C.2.4.

**One target price year.**

- **Every dollar the engine reports is in one price year.** `econ/parameters/params.py` holds it (`PRICE_YEAR`, 2026 today); `econ/totals/modeled_total.py` reads it from there (it was a literal 2019 before decision D-038) and `currency.py`'s `TARGET_YEAR` is the same value.
- **Where each output goes.** Every dated dollar is restated once, from its own price year, by the one CPI-U medical-care index (decisions D-038 and D-039). The statements that stood here, that the modeled total restates to 2019 and that this module moves figures to 2024, described the engine before D-038 and were removed (review R2, F7).
- **Two copies of the CPI series.** The repository carries the index twice: `CPI_MEDICAL_CARE` in `modeled_total.py` and `data/econ/currency_conversion.json`. They differ in rounding for a few years (2006: 336.2 against 336.183; 2011: 400.258 against 400.257; 2013, 2020 and 2022 also differ in the third decimal).

**The reproductive modules use the convention since 2026-11-19** (HEOR-RWE review, decision D-038): they converted at assumed rates (AUD 0.65, EUR 1.107) with no inflation until then. The ROH panel value (C.2.7) takes it from `currency.to_usd`.

**Outputs:** a `Converted` record with `value`, `value_market`, `value_ppp`, `label`, `lower_bound` and `sources`. A carrier only, not a model total.

<a id="c037"></a>
### C.5.2 Shared test cost: charge acquisition once (`shared_test_cost.py`)

**Where:** `econ/parameters/shared_test_cost.py` (`allocate`, `pgx_booking`, `audit_pgx_table`). Production (inferred): `pgx_booking` is called from `econ/totals/health_economics.py`.

$$
\text{portfolio}=\begin{cases}\$200 & \text{GENOME\_ALREADY\_AVAILABLE (interpretation and consult)}\\ \$300 & \text{GENETIC\_TEST\_REQUIRED\_NOW}\\ 0\ (\text{per-pathway costs kept}) & \text{CONFIRMATORY\_TEST\_REQUIRED}\end{cases},\qquad
\text{double counted}=\max\Big(0,\sum_k c_k-\text{defensible}\Big)
$$

`pgx_booking` books the $200 in equal whole-cent shares over the non-confirmatory pathways. The remainder goes one cent at a time to the first pathways in sorted order. A confirmatory pathway (HLA-B*57:01) keeps its own cost.

**Decision and comparator.** Not a decision: an accounting rule (charge the genome once rather than per pathway).

| Symbol | Value | Tier | Source |
|---|---|---|---|
| interpretation and consult | $200 | literal, unsourced | none |
| consolidated genome price | $300 | literal | "mirrors" `CONSOLIDATED_PRICE` |

**Worked example.**

- **Seven pathways at $250 each:** $20{,}000$ cents ÷ 7 gives 2,857 with remainder 1. So CYP2C19 is booked $28.58 and the other six $28.57 each; the sum is $200.00; naive $1,750; double counted $1,550.
- **Adding HLA-B*57:01:** total $450.00.
- **Live table:** `audit_pgx_table()` finds 11 pathways at a naive $2,309.44, so $2,109.44 is avoided.
- **Code:** all equal. **Match.**

**Outputs:** the per-row PGx `cost` booking. Inside the per-finding economics (another drafter's total).

<a id="c038"></a>
### C.5.3 Cost and utility registry (`cost_utility_registry.py`)

**Where:** `econ/parameters/cost_utility_registry.py`. Production (inferred): `COSTS` is read by `pool_inputs.window_cost` and `gene_anchors`.

**A table, not a model.** It holds 21 sourced US cost items, each with a `MonetaryKind`, a `CostWindow`, a price year, a population and a source. It also holds 13 utility items (WEIGHT against REGRESSION_DECREMENT, with the estimator), the gaps in each, tariff-matched US norms by age band, and the US life-table source.

**The one computation is a predicate:**

$$
\text{decrement below resolution}\iff \text{kind}=\text{REGRESSION\_DECREMENT}\ \wedge\ |u|<0.140
$$

`transferred()` would route a foreign cost through C.5.1, but no entry uses it.

**Decision and comparator.** Not a decision: a registry.

| Symbol | Value | Tier | Source as cited |
|---|---|---|---|
| EQ-5D minimum US index step | 0.140 | published | Sullivan 2006, [PMID 16855129](../SOURCES.md#pmid-16855129) |
| e.g. MI index admission with MCC | $14,781.56 (DRG 280) | published (CMS 2024 payment) | CMS Inpatient 2024 |
| e.g. genetic counseling visit | $213.67 (CPT 99205, a proxy) | published (allowed amount) | CMS Physician 2024 |

**Worked example.** `audit()` returns:

| Field | Value |
|---|---|
| `cost_items` | 21 |
| `charges_stored_as_costs` | 0 |
| `decrements_below_instrument_resolution` | 2 (MI −0.0409, stroke −0.0524) |
| `price_years` | 2013, 2014, 2016, 2024 |
| `price_years_conflict` | True |
| `transferred_costs` | none |

`norm_for_age(33)` returns 0.901, and `norm_for_age(72)` returns None. **Match** (code output). **Outputs:** the cost and utility values used elsewhere; no figure of its own.

<a id="c039"></a>
### C.5.4 Published-evaluation registry (`external_cea.py`)

**Where:** `econ/parameters/external_cea.py`. Production (inferred): read by `econ/methods/hema.py`. It holds 9 published CEAs, each with its comparator, perspective, horizon, outcome metric, denominator, $\Delta Q$, $\Delta C$, ICER text, currency, price year, discount rates and PMID. For example, Schackman 2008, [PMID 18784465](../SOURCES.md#pmid-18784465): $36,700 per QALY, conditional on a $4 a month drug-price gap.

**Decision and comparator.** Not a decision: a registry of published evaluations.

**The one computation is a predicate:**

$$
\text{transferable without rebasing}\iff \text{USD}\wedge\text{price year known}\wedge r_C=r_Q=0.03
$$

**Worked example.** `audit()` returns 9 evaluations, 8 that report a true ICER, 1 with no utility, 6 US-based, and **0** transferable without rebasing. **Match** (code output). **Outputs:** comparison evidence only; no figure enters a total.
