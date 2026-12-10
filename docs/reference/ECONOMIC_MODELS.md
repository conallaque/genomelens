# How the program calculates its economic models

> **Disclaimer.** For Research Use Only — Not for Clinical Decision-Making. Research-grade software, not clinically validated. Nothing here is medical advice: take any result to a practicing physician or a certified genetic counselor or clinical geneticist before acting on it. Provided as is and used at your own risk; the author accepts no liability for decisions made from these results (see LICENSE Sections 18–19). See [DISCLAIMER.md](../../DISCLAIMER.md) and [LICENSE](../../LICENSE) Sections 18–20.

The equations behind every dollar figure the program prints, with the code that computes it, the sources each input comes
from, and a worked example for each model that was recomputed by hand from the equation and matched to the code's output.
Written from the code at commit 7e5bc53b (2026-11-06) and checked offline by
`tests/structure/test_economic_models_reference.py`: every file and every function or constant it names must still exist,
and every link must resolve. That test does not check the mathematics. The worked examples do.

> **2026 dollars (decision D-038, 2026-11-06).** The program now states every dollar in 2026 US dollars: $\lambda$ is
> \$118,891.36 per QALY (\$100,000 in 2019 dollars x 1.1889136, the BLS CPI-U medical care ratio 592.570 / 498.413; the 2026
> index is the mean of the nine months published so far and is preliminary until the annual average comes out in January
> 2027), and every cost with a stated year is restated once to 2026. The equations below are unchanged. **The worked
> examples were computed before D-038, in 2019 dollars at \$100,000 per QALY:** a QALY term scales by 1.1889, a 2019-dollar
> cost by 1.1889, a 2024-dollar cost by 1.0510, a 2025-dollar cost by 1.0215, and a cost with no stated year does not move.
> The decision log's D-038 row gives the before and after of the headline figures.

> **Registry cost anchors (decision D-039, 2026-11-06).** The registry's dollar parameters now carry the price year their
> sources state (`Param.price_year`, separate from `year`, the publication year) and are restated once where they are used
> (`restated` in `econ/parameters/params.py`): `coi_colorectal` and `coi_breast_ovarian` from 2019 (x1.1889), `coi_t2d` and
> `coi_alzheimer` from 2022 (x1.0842), `coi_depression` from 2020 (x1.1420), `coi_substance_use` from 2010 (x1.5255),
> `coi_autoimmune` from 2005 (x1.8333), `coi_urologic` from 2009 (x1.5776), `coi_parkinsons` from 2017 (x1.2467) and
> `caregiver_replacement_wage` from 2024 (x1.0510). The stored values do not change, so an example that prints one shows
> the stored figure. The nine with no stated price year, `coi_mace` among them, are used as typed; the D-039 row lists
> them.

Sources are cited as [PMID n](SOURCES.md): every PMID links to the program's reference sheet of sources
([SOURCES.md](SOURCES.md)), which gives its title, authors and journal from PubMed and lists where the program cites it.

## The parts

| Part | Covers | Sections |
|---|---|---:|
| [The engine and the decision models](models/engine-and-decisions.md) | how a finding becomes a priced row: the pooled engine, the decision layer, the modeled total, curated tables, PGx, cardio, testing, eye, the lifetime package, additivity | 94 |
| [The pediatric registry and the condition models](models/pediatric-and-conditions.md) | the 29 researched pediatric models, the 50 analyst-scenario rows, Alport, hemochromatosis, the cancer pathways and the life-course toolkit | 64 |
| [The reproductive arm, value of information and wellness](models/reproductive-voi-wellness.md) | averted births, the per-pregnancy ladder, partner testing, runs of homozygosity, EVPI and the other framings, supplements, currency and test-cost machinery | 39 |
| [Coverage and findings](models/coverage.md) | every model-bearing function with its reachability and whether it is documented, and the places where the code disagrees with itself | |

## Notation used throughout

| Symbol | Meaning | Where it is set |
|---|---|---|
| $\lambda$ | willingness to pay, \$118,891.36 per QALY (2026 USD; \$100,000 in 2019 dollars, restated) | `econ/parameters/params.py` (`wtp_per_qaly`); pediatric models: `econ/research/pediatric_models_base.py` (`LAMBDA`), re-exported by `econ/research/pediatric_models.py` |
| $r$ | annual discount rate, 0.03 (Second Panel reference case) | `econ/parameters/params.py` (`discount_rate`); pediatric models: `R` |
| $PV(c,t)$ | present value of a cost $c$ at year $t$: $c/(1+r)^t$ | |
| $a(n)$ | annuity factor, $\frac{1-(1+r)^{-n}}{r}$; from year $s$ to $n$: $a(n)-a(s)$ | `econ/research/pediatric_models_base.py` (`annuity`) |
| $NMB$ | net monetary benefit, $\Delta Q\cdot\lambda-\Delta C$ | `econ/research/pediatric_models_base.py` (`nmb`) and the engine |
| $f_p(y)$ | price restatement to the engine's price year, $CPI_{med}[2026]/CPI_{med}[y]$ | `econ/totals/modeled_total.py` (`price_factor`, `PRICE_YEAR`, `CPI_MEDICAL_CARE`) |
| $\Delta Q$, $\Delta C$ | incremental QALYs and cost of the decision against its comparator | |
| perspectives | payer (the insurer's cost), person (QALYs at $\lambda$), full (both) | `econ/totals/modeled_total.py` (`PAYER_KEYS`, `perspective`) |
| tiers | `published`, `derived`, `assumption`; a row with any assumption is labeled "Hypothetical, based on assumptions" | `econ/methods/survival_evidence.py` (`TIERS`) |

Currency amounts are written with a backslash before the dollar sign so that GitHub does not read them as math.

## How to read an entry

Each model has the decision and its comparator, a **Where** line (the code location and whether the module is in production,
used by tools only, or used by tests only, from `validation/production_reachability.json`), its equations with every symbol
defined, a parameters table with each value's tier and source, a worked example (computed by hand beside the code's
output), and what it outputs and whether the figure enters any total.

## Index of every section

### [The engine and the decision models](models/engine-and-decisions.md)

- [How a dollar figure is formed](models/engine-and-decisions.md#a001)
- [A1. The pooled engine (`econ/methods/engine.py`)](models/engine-and-decisions.md#a002)
  - [Finding effectiveness: efficacy, evidence weight and adherence](models/engine-and-decisions.md#a003)
  - [Condition pool: one disease, one cost of illness](models/engine-and-decisions.md#a004)
  - [Pooled cost-effectiveness: `evaluate_pools`](models/engine-and-decisions.md#a005)
  - [Correlated-target deduplication](models/engine-and-decisions.md#a006)
  - [Three-state life-table Markov model: `run_markov` and `incremental_analysis`](models/engine-and-decisions.md#a007)
  - [Dual perspective (health-care sector and societal) and the impact inventory](models/engine-and-decisions.md#a008)
  - [Net monetary benefit across thresholds and the break-even WTP](models/engine-and-decisions.md#a009)
  - [Probabilistic sensitivity analysis, acceptability curve and tornado](models/engine-and-decisions.md#a010)
  - [Internal validation and the reporting checklist](models/engine-and-decisions.md#a011)
- [A2. The decision layer (`econ/methods/decision.py`)](models/engine-and-decisions.md#a012)
  - [Expected value of perfect information (EVPI) and its population scaling](models/engine-and-decisions.md#a013)
  - [Expected value of partial perfect information (EVPPI)](models/engine-and-decisions.md#a014)
  - [Break-even value of one parameter](models/engine-and-decisions.md#a015)
  - [Efficiency frontier with extended dominance (decision layer)](models/engine-and-decisions.md#a016)
  - [Subgroups by age and sex](models/engine-and-decisions.md#a017)
  - [Distributional cost-effectiveness (Atkinson equally distributed equivalent)](models/engine-and-decisions.md#a018)
  - [The decision-layer orchestrator](models/engine-and-decisions.md#a019)
  - [Prospective value of sequencing over an array](models/engine-and-decisions.md#a020)
- [A3. The legacy Markov model and budget impact (`econ/methods/markov.py`)](models/engine-and-decisions.md#a021)
  - [Gompertz three-state Markov: `run_markov` and `markov_cost_effectiveness`](models/engine-and-decisions.md#a022)
  - [Budget impact (ISPOR convention)](models/engine-and-decisions.md#a023)
- [A4. Risk, horizon and input preparation](models/engine-and-decisions.md#a024)
  - [Pooled Cohort Equations (10-year hard ASCVD risk)](models/engine-and-decisions.md#a025)
  - [Converting a quoted lifetime penetrance to the model horizon](models/engine-and-decisions.md#a026)
  - [Pool-input preparation and the in-window protocol cost](models/engine-and-decisions.md#a027)
  - [Survival evidence registry and the mortality-input contract](models/engine-and-decisions.md#a028)
  - [Intervention-effect gate](models/engine-and-decisions.md#a029)
  - [Incremental genomic value given what the labs would find](models/engine-and-decisions.md#a030)
  - [Row-level uncertainty for the modeled total](models/engine-and-decisions.md#a031)
  - [Exposure semantics and the ten-year prescription probabilities](models/engine-and-decisions.md#a032)
  - [Expression state, uncertainty register (support code, no equation)](models/engine-and-decisions.md#a033)
- [A5. HTA frontier, HEMA outputs and the cohort simulator](models/engine-and-decisions.md#a034)
  - [Value-based price](models/engine-and-decisions.md#a035)
  - [Cost-effectiveness frontier (HTA version) and its probabilistic frontier](models/engine-and-decisions.md#a036)
  - [Distributional analysis (power-law weights) and portability gap](models/engine-and-decisions.md#a037)
  - [Face-validity checks against published ICERs](models/engine-and-decisions.md#a038)
  - [HEMA uncertainty outputs from one set of PSA draws](models/engine-and-decisions.md#a039)
  - [Cohort simulator, demand curve, adoption and data-asset value](models/engine-and-decisions.md#a040)
- [A6. The modeled total: decisions (`econ/totals/modeled_total.py`)](models/engine-and-decisions.md#a041)
  - [The decision structure: value if exposed, and expected value today](models/engine-and-decisions.md#a042)
  - [Lifetime routes: the first 10 years and the years after](models/engine-and-decisions.md#a043)
  - [Malignant-hyperthermia anesthesia: a lifetime count of anesthetics](models/engine-and-decisions.md#a044)
  - [CAD polygenic score and the statin decision (gated on pooled-cohort risk)](models/engine-and-decisions.md#a045)
  - [Other polygenic decisions (expected value today)](models/engine-and-decisions.md#a046)
  - [Curated gene-drug rows on the engine's basis](models/engine-and-decisions.md#a047)
  - [Disease pools inside the modeled total](models/engine-and-decisions.md#a048)
  - [Testing-strategy ledger and the ex-ante hereditary panel](models/engine-and-decisions.md#a049)
  - [PREPARE pre-emptive panel scenario](models/engine-and-decisions.md#a050)
  - [CYP2C19 de-escalation, the other comparator (conditional)](models/engine-and-decisions.md#a051)
  - [Selection: one realized decision, the defensible uplift](models/engine-and-decisions.md#a052)
- [A7. The modeled total: carrier values (`econ/totals/modeled_total.py`)](models/engine-and-decisions.md#a053)
  - [The carrier value: per person screened or per carrier identified](models/engine-and-decisions.md#a054)
  - [Familial hypercholesterolemia carrier: statin treatment (Spencer 2022)](models/engine-and-decisions.md#a055)
  - [Bennette 2015 per-carrier values (cardiomyopathies, long QT, malignant hyperthermia)](models/engine-and-decisions.md#a056)
  - [HBOC age-by-age scenario (Guzauskas 2020 eTable)](models/engine-and-decisions.md#a057)
  - [Published-strategy frontier classification (helper used by the Lynch comparison)](models/engine-and-decisions.md#a058)
- [A8. Curated tables and the per-finding dollars (`econ/totals/health_economics.py`)](models/engine-and-decisions.md#a059)
  - [The per-finding record: ROI, NPV and payback](models/engine-and-decisions.md#a060)
  - [PGx probability tree (`PGX_ECONOMICS`)](models/engine-and-decisions.md#a061)
  - [Registry rewrite of an anchored curated row](models/engine-and-decisions.md#a062)
  - [Curated tables: what each holds and the route its rows take](models/engine-and-decisions.md#a063)
  - [Cohort projection: clinic and payer views](models/engine-and-decisions.md#a064)
  - [The personal ten-year sheet](models/engine-and-decisions.md#a065)
  - [Cost-consequence table (no aggregation)](models/engine-and-decisions.md#a066)
- [A9. The projected personal total (`econ/totals/projected_value.py`)](models/engine-and-decisions.md#a067)
  - [Projected personal total, beside the uncounted findings](models/engine-and-decisions.md#a068)
- [A10. Decision-level economics (`econ/decisions/`)](models/engine-and-decisions.md#a069)
  - [Information-set valuation and the symmetric (Shapley) attribution](models/engine-and-decisions.md#a070)
  - [The PGx decision registry, for a person already sequenced](models/engine-and-decisions.md#a071)
- [A11. Pharmacogenomic pathways (`econ/pathways/pgx/`, `econ/research/`)](models/engine-and-decisions.md#a072)
  - [Drug-gene pathway chain, per carrier facing the prescribing decision](models/engine-and-decisions.md#a073)
  - [PGx value qualification and CEA resolution (gates)](models/engine-and-decisions.md#a074)
  - [Usual-care comparator arms for CYP2C19 (TAILOR-PCI and POPular Genetics)](models/engine-and-decisions.md#a075)
  - [Conditional two-arm PGx model (tools only)](models/engine-and-decisions.md#a076)
  - [Linked-evidence value of an avoid-the-drug or dose-change decision (tests only)](models/engine-and-decisions.md#a077)
- [A12. Cardio, testing and eye pathways](models/engine-and-decisions.md#a078)
  - [Expected value of measuring lipids (perfect information on TC and HDL)](models/engine-and-decisions.md#a079)
  - [PREVENT input-domain check (support code)](models/engine-and-decisions.md#a080)
  - [Replacement value of the billable assays a genome displaces](models/engine-and-decisions.md#a081)
  - [Keratoconus from WGS: absolute risk and the early-detection ceiling](models/engine-and-decisions.md#a082)
- [A13. The lifetime package (`econ/lifetime/`)](models/engine-and-decisions.md#a083)
  - [Background mortality loader (SSA 2023 period life table)](models/engine-and-decisions.md#a084)
  - [Survival and life-years (trapezoidal life-table convention)](models/engine-and-decisions.md#a085)
  - [Lifetime result types and their NMB](models/engine-and-decisions.md#a086)
  - [Composed mortality effect (DPYD treatment-related death)](models/engine-and-decisions.md#a087)
  - [BRCA1 lifetime model components (tests and tools only)](models/engine-and-decisions.md#a088)
  - [Dataset registry and archetype scorecard (no arithmetic)](models/engine-and-decisions.md#a089)
- [A14. What may be added: additivity and double counting (`econ/qualification/`)](models/engine-and-decisions.md#a090)
  - [The additivity guard on every modeled-total sum](models/engine-and-decisions.md#a091)
  - [The (intervention, outcome) credit ledger](models/engine-and-decisions.md#a092)
- [A15. Attribution contracts (`econ/attribution/`)](models/engine-and-decisions.md#a093)
  - [Attribution contracts (typed rules, no equation)](models/engine-and-decisions.md#a094)

### [The pediatric registry and the condition models](models/pediatric-and-conditions.md)

- [B.0 How a pediatric registry row is valued](models/pediatric-and-conditions.md#b001)
  - [B.0.1 What is valued, and where the numbers come from](models/pediatric-and-conditions.md#b002)
  - [B.0.2 The three perspectives (confirmed in code)](models/pediatric-and-conditions.md#b003)
  - [B.0.3 Prices](models/pediatric-and-conditions.md#b004)
  - [B.0.4 Discounting conventions](models/pediatric-and-conditions.md#b005)
  - [B.0.5 The order in which the base values are set](models/pediatric-and-conditions.md#b006)
  - [B.0.6 Uncertainty machinery shared by every researched model](models/pediatric-and-conditions.md#b007)
  - [B.0.7 Age rules](models/pediatric-and-conditions.md#b008)
  - [B.0.8 Grades, labels and what reaches a total](models/pediatric-and-conditions.md#b009)
- [B.1 The researched pediatric models](models/pediatric-and-conditions.md#b010)
  - [Retinoblastoma (RB1)](models/pediatric-and-conditions.md#b011)
  - [Congenital long QT syndrome (KCNQ1, KCNH2, SCN5A)](models/pediatric-and-conditions.md#b012)
  - [Neonatal diabetes (KCNJ11, ABCC8, activating)](models/pediatric-and-conditions.md#b013)
  - [Cerebrotendinous xanthomatosis (CYP27A1)](models/pediatric-and-conditions.md#b014)
  - [Familial adenomatous polyposis (APC)](models/pediatric-and-conditions.md#b015)
  - [Catecholaminergic polymorphic ventricular tachycardia (RYR2)](models/pediatric-and-conditions.md#b016)
  - [GLUT1 deficiency (SLC2A1)](models/pediatric-and-conditions.md#b017)
  - [X-linked hypophosphatemia (PHEX)](models/pediatric-and-conditions.md#b018)
  - [Wilson disease (ATP7B, biallelic)](models/pediatric-and-conditions.md#b019)
  - [Von Hippel-Lindau disease (VHL)](models/pediatric-and-conditions.md#b020)
  - [SCN1A Dravet syndrome](models/pediatric-and-conditions.md#b021)
  - [Tuberous sclerosis complex (TSC1, TSC2)](models/pediatric-and-conditions.md#b022)
  - [Leber congenital amaurosis, biallelic RPE65 (voretigene neparvovec)](models/pediatric-and-conditions.md#b023)
  - [Li-Fraumeni syndrome (TP53), childhood block only](models/pediatric-and-conditions.md#b024)
  - [Gorlin syndrome (PTCH1 and SUFU, modeled apart)](models/pediatric-and-conditions.md#b025)
  - [Marfan syndrome (FBN1)](models/pediatric-and-conditions.md#b026)
  - [Aromatic L-amino acid decarboxylase deficiency (DDC; eladocagene exuparvovec)](models/pediatric-and-conditions.md#b027)
  - [Pyridoxine-dependent epilepsy (ALDH7A1)](models/pediatric-and-conditions.md#b028)
  - [Congenital hyperinsulinism, biallelic inactivating ABCC8 or KCNJ11](models/pediatric-and-conditions.md#b029)
  - [Hereditary hemorrhagic telangiectasia (ENG, ACVRL1, SMAD4, modeled per gene)](models/pediatric-and-conditions.md#b030)
  - [Ornithine transcarbamylase deficiency (OTC, X-linked)](models/pediatric-and-conditions.md#b031)
  - [Hereditary fructose intolerance (ALDOB)](models/pediatric-and-conditions.md#b032)
  - [Stickler syndrome (COL2A1 type 1 priced; COL11A1 type 2 held)](models/pediatric-and-conditions.md#b033)
  - [Primary ciliary dyskinesia (35 autosomal-recessive genes)](models/pediatric-and-conditions.md#b034)
  - [NF2-related schwannomatosis (NF2)](models/pediatric-and-conditions.md#b035)
  - [Gaucher disease (GBA1)](models/pediatric-and-conditions.md#b036)
  - [Alagille syndrome (JAG1, NOTCH2)](models/pediatric-and-conditions.md#b037)
  - [Neurofibromatosis type 1 (NF1)](models/pediatric-and-conditions.md#b038)
  - [Hereditary hemochromatosis, boys with C282Y/C282Y (HFE)](models/pediatric-and-conditions.md#b039)
- [B.2 The analyst-scenario rows (50 conditions)](models/pediatric-and-conditions.md#b040)
- [B.3 Kidney: X-linked Alport syndrome (COL4A5, hemizygous male)](models/pediatric-and-conditions.md#b041)
  - [Alport early RAAS blockade, the production pathway](models/pediatric-and-conditions.md#b042)
  - [Alport life-course model (research, tools only)](models/pediatric-and-conditions.md#b043)
- [B.4 Iron: HFE C282Y homozygotes](models/pediatric-and-conditions.md#b044)
  - [de Graaff 2017 replication (adult row and the pediatric HFE row)](models/pediatric-and-conditions.md#b045)
  - [HFE management model and its breakeven (production, not priced)](models/pediatric-and-conditions.md#b046)
  - [HFE induction-course distribution (research, tools only)](models/pediatric-and-conditions.md#b047)
- [B.5 Cancer pathways](models/pediatric-and-conditions.md#b048)
  - [Lynch syndrome colonoscopy surveillance (MLH1, MSH2, MSH6, PMS2)](models/pediatric-and-conditions.md#b049)
  - [PALB2 breast MRI surveillance (women)](models/pediatric-and-conditions.md#b050)
  - [BRCA2 in a man: PSA prostate screening](models/pediatric-and-conditions.md#b051)
  - [BRCA1/2 in a man: pancreatic surveillance and relatives' cascade](models/pediatric-and-conditions.md#b052)
  - [Monogenic usual-care comparator registry](models/pediatric-and-conditions.md#b053)
- [B.6 The life-course toolkit (`econ/lifecourse/`)](models/pediatric-and-conditions.md#b054)
  - [Annual streams (`streams.py`)](models/pediatric-and-conditions.md#b055)
  - [Counterfactual worlds (`counterfactual.py`)](models/pediatric-and-conditions.md#b056)
  - [Diagnosis timing (`diagnosis_timing.py`)](models/pediatric-and-conditions.md#b057)
  - [Deferred option value (`option_value.py`)](models/pediatric-and-conditions.md#b058)
  - [Relatives' value (`family_ledger.py`)](models/pediatric-and-conditions.md#b059)
  - [Pharmacogenomic exposure tree (`exposure_tree.py`)](models/pediatric-and-conditions.md#b060)
  - [Confirmatory test threshold (`confirmatory.py`)](models/pediatric-and-conditions.md#b061)
  - [From one case to a program (`population.py`)](models/pediatric-and-conditions.md#b062)
  - [Distributions for probabilistic analysis (`uncertainty.py`)](models/pediatric-and-conditions.md#b063)
  - [Statuses, claims and case records (`status.py`, `claims.py`, `case_input.py`)](models/pediatric-and-conditions.md#b064)

### [The reproductive arm, value of information and wellness economics](models/reproductive-voi-wellness.md)

- [C.1 What each arm is for](models/reproductive-voi-wellness.md#c001)
- [C.2 The reproductive arm](models/reproductive-voi-wellness.md#c002)
  - [C.2.1 Value of one averted affected birth (`AVERTED_OUTCOMES`)](models/reproductive-voi-wellness.md#c003)
  - [C.2.2 Averting an affected birth, per couple, and the arm total (`value_carrier_findings`)](models/reproductive-voi-wellness.md#c004)
  - [C.2.3 Monitored condition: hemochromatosis (`MONITOR_PATHWAYS`)](models/reproductive-voi-wellness.md#c005)
  - [C.2.4 Componentized reproductive records (`reproductive_canonical.py`)](models/reproductive-voi-wellness.md#c006)
  - [C.2.5 Per-pregnancy risk and cost ladder (`reproductive_risk_costs.py`)](models/reproductive-voi-wellness.md#c007)
  - [C.2.6 Partner testing as decision information, and the ABCA3 cost floor (`reproductive_information.py`)](models/reproductive-voi-wellness.md#c008)
  - [C.2.7 Runs of homozygosity: value of the expanded-panel decision (`roh_panel_value.py`, D-036 and D-037)](models/reproductive-voi-wellness.md#c009)
  - [C.2.8 Family cascade: the relative arm and the VOI proxy](models/reproductive-voi-wellness.md#c010)
- [C.3 Value of information (`econ/voi/value_of_information.py`)](models/reproductive-voi-wellness.md#c011)
  - [C.3.1 Shared constants and the test cost](models/reproductive-voi-wellness.md#c012)
  - [C.3.2 Per-finding net monetary benefit (`_finding_nmb`)](models/reproductive-voi-wellness.md#c013)
  - [C.3.3 Ex-post value of information, the chip/WGS split, and hypothetical values](models/reproductive-voi-wellness.md#c014)
  - [C.3.4 Legacy probabilistic sensitivity analysis, acceptability curve and one-way tornado (`_psa`, `_tornado`)](models/reproductive-voi-wellness.md#c015)
  - [C.3.5 Expected value of perfect information over cited intervals, and sign stability (`analyze_evpi`, `voi_priors`)](models/reproductive-voi-wellness.md#c016)
  - [C.3.6 Expected value of partial perfect information (`analyze_evppi`)](models/reproductive-voi-wellness.md#c017)
  - [C.3.7 Candidate information: a first lipid panel (`_lipid_panel_candidate`, `lipid_evsi.evaluate`)](models/reproductive-voi-wellness.md#c018)
  - [C.3.8 Pooled reference case, as the VOI module assembles it (engine internals: engine drafter)](models/reproductive-voi-wellness.md#c019)
  - [C.3.9 Legacy Markov cohort model and budget impact (`econ/methods/markov.py`)](models/reproductive-voi-wellness.md#c020)
  - [C.3.10 Health capital (Grossman) (`analyze_health_capital`)](models/reproductive-voi-wellness.md#c021)
  - [C.3.11 Real option: test now or defer (`analyze_real_option`)](models/reproductive-voi-wellness.md#c022)
  - [C.3.12 Risk adjustment and expected utility (`_risk_adjusted`, `analyze_utility`)](models/reproductive-voi-wellness.md#c023)
  - [C.3.13 Behavioral framing: prospect theory and present bias (`analyze_behavioral`)](models/reproductive-voi-wellness.md#c024)
  - [C.3.14 Welfare comparison and information economics (`analyze_welfare_comparison`, `analyze_insurance_economics`)](models/reproductive-voi-wellness.md#c025)
  - [C.3.15 Ascertainment correction and winner's-curse shrinkage (`analyze_penetrance_posterior`, `shrink_effect_size`)](models/reproductive-voi-wellness.md#c026)
  - [C.3.16 Carrier-panel prior from runs of homozygosity (`assess_carrier_panel_prior`)](models/reproductive-voi-wellness.md#c027)
  - [C.3.17 Employer view and price panel](models/reproductive-voi-wellness.md#c028)
  - [C.3.18 Personalized panel (`econ/methods/cohort_simulator.personalize_for_report`)](models/reproductive-voi-wellness.md#c029)
- [C.4 Wellness and supplement economics](models/reproductive-voi-wellness.md#c030)
  - [C.4.1 Test first or take it blind (`compare_strategies`, `test_first_rows`)](models/reproductive-voi-wellness.md#c031)
  - [C.4.2 Priced avoid decisions: K2 with a vitamin K antagonist, withheld products, iron units](models/reproductive-voi-wellness.md#c032)
  - [C.4.3 Stack price arithmetic (`wellness/supplements.py`, `supplement_intelligence.py`, `supplement_dashboard.py`)](models/reproductive-voi-wellness.md#c033)
  - [C.4.4 Curated wellness economics, refused (`econ/totals/health_economics.py`, `WELLNESS_ECONOMICS`)](models/reproductive-voi-wellness.md#c034)
- [C.5 Cost machinery (`econ/parameters/`)](models/reproductive-voi-wellness.md#c035)
  - [C.5.1 Currency and price-year conversion: what happens to a cost with no US price (`currency.py`)](models/reproductive-voi-wellness.md#c036)
  - [C.5.2 Shared test cost: charge acquisition once (`shared_test_cost.py`)](models/reproductive-voi-wellness.md#c037)
  - [C.5.3 Cost and utility registry (`cost_utility_registry.py`)](models/reproductive-voi-wellness.md#c038)
  - [C.5.4 Published-evaluation registry (`external_cea.py`)](models/reproductive-voi-wellness.md#c039)
