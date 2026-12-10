# AHA PREVENT 2023 in this repository: what it computes, and what it is priced at

> **Disclaimer.** For Research Use Only — Not for Clinical Decision-Making. Research-grade software, not clinically validated. Nothing here is medical advice: take any result to a practicing physician or a certified genetic counselor or clinical geneticist before acting on it. Provided as is and used at your own risk; the author accepts no liability for decisions made from these results (see LICENSE Sections 18–19). See [DISCLAIMER.md](../../DISCLAIMER.md) and [LICENSE](../../LICENSE) Sections 18–20.

<!-- historical-record -->
> **Evidence record**, written 2026-09-11. The code cites it as the source of a value or a rule, so its findings stand; its paths, line numbers, counts and test results describe the program as it was then. For the current program read [`ARCHITECTURE.md`](../../ARCHITECTURE.md) and [`docs/reference/PROGRAM_INDEX.md`](../../docs/reference/PROGRAM_INDEX.md).

Status as of 2026-09-11. Written after reading the implementation line by
line and running every behavioral check that does **not** require the
source paper. No coefficient in this document was recalled, inferred or
reconstructed; every number here was either read out of the repo or produced
by executing the repo's own code.

## The finding in one paragraph

`wellness/bloodwork.py:1160` holds 40 numeric coefficients that no provenance
mechanism in this repository can see. They produce a percentage,
`econ/health_economics.py:3353` multiplies that percentage by three hard-coded
literals to book avoided dollars and QALYs, and `report/payload.py:926` carries
the result into the report payload as an **unkeyed** legacy row. Two things
make this worse than an unregistered parameter. First, the coefficients were
transcribed from a third-party package encoding rather than from the paper
they cite, so they cannot be checked against their own citation — and the one
test that claims to validate them was written against *that same non-primary
source*, so it is circular. Second, the three economic literals
(`_MACE_COST`, `_MACE_QALY`, `_STATIN_RRR`) have registered twins in
`econ/params.py` that the code does not read: setting
`statin_rrr_primary` to **0.0** in the registry leaves the booked avoided cost
**unchanged at $546**. The probabilistic sensitivity analysis and the tornado
are structurally blind to this entire pathway.

Two measured behaviors, both reaching the user and the dollars:

| behavior | measured | file:line |
|---|---|---|
| Age is **protective** on 5.2% of a 15,360-profile clinically plausible covariate grid | identical labs, F, TC 280 / HDL 40 / SBP 160 / eGFR 45 / DM / smoker: **age 30 → 33.6%, age 79 → 23.2%**; booked net **$7,615 vs $5,180** | `wellness/bloodwork.py:1195-1205` |
| Being **on a statin raises** the estimate whenever non-HDL-C > ~163 mg/dL, and the econ layer then books a **larger** statin benefit | F 65, TC 240 / HDL 40 / SBP 150 / eGFR 70 / DM / smoker: statin=0 → 16.975% / $1,010 avoided; statin=1 → 18.161% / **$1,081** avoided | `wellness/bloodwork.py:1200`, `econ/health_economics.py:3353` |

Neither is necessarily a transcription error. PREVENT genuinely carries
negative age×risk-factor interactions, and a `statin` term estimated
observationally genuinely marks a treated high-baseline person rather than a
treatment effect. **The defect is that this repository cannot tell the two
apart** — it ships coefficients it cannot check against their citation, it
carries no applicability note saying either behavior is expected, and it
converts both into dollars with no guard. "Faithfully shipped and unlabelled"
and "mis-transcribed" are indistinguishable from inside this codebase, and
the money is booked either way.

---

## Part 1 — the calculation

### 1.1 The coefficient table

`wellness/bloodwork.py:1160` — `_PREVENT_ASCVD_10YR`. **20 coefficients per
sex, 40 total** (19 slopes + 1 intercept each). Read verbatim from the file:

| term | F | M | sign agrees? |
|---|---|---|---|
| `age` | +0.7198830 | +0.7099847 | yes |
| `nonHdlC` | +0.1176967 | +0.1658663 | yes |
| `hdlC` | −0.1511850 | −0.1144285 | yes |
| `sbpLt110` | −0.0835358 | −0.2837212 | yes |
| `sbpGte110` | +0.3592852 | +0.3239977 | yes |
| `dm` | +0.8348585 | +0.7189597 | yes |
| `smoking` | +0.4831078 | +0.3956973 | yes |
| `egfrLt60` | +0.4864619 | +0.3690075 | yes |
| `egfrGte60` | +0.0397779 | +0.0203619 | yes |
| `bpTx` | +0.2265309 | +0.2036522 | yes |
| `statin` | −0.0592374 | −0.0865581 | yes |
| `bpTxSbpGte110` | −0.0395762 | −0.0322916 | yes |
| `statinNonHdlC` | +0.0844423 | +0.1145630 | yes |
| `ageNonHdlC` | −0.0567839 | −0.0300005 | yes |
| `ageHdlC` | +0.0325692 | +0.0232747 | yes |
| `ageSbpGte110` | −0.1035985 | −0.0927024 | yes |
| `ageDm` | −0.2417542 | −0.2018525 | yes |
| `ageSmoking` | −0.0791142 | −0.0970527 | yes |
| `ageEgfrLt60` | −0.1671492 | −0.1217081 | yes |
| `constant` | −3.8199750 | −3.5006550 | yes |

The attribution comment at `wellness/bloodwork.py:1156-1159` names Khan et al.
Circulation 2024;149:430-449 **and in the same breath** names the actual
transcription sources: `preventr` v0.11.0 `sysdata.rda` and a GitHub
implementation. A citation that is not the source of the numbers under it is
an attribution, not a provenance record. This is the single fact that makes
Part 2 necessary and makes any claim of correctness unavailable.

The table has **no keys** for HbA1c, urine albumin-creatinine ratio, social
deprivation index or BMI. The extended PREVENT variants are not implemented;
only what the comment calls the base model is here.

### 1.2 Every transformation, quoted

`wellness/bloodwork.py:1186-1194`:

```python
def to_mmol(mg: float) -> float:
    return mg / 38.67
a  = (age - 55) / 10.0
nh = to_mmol(total_chol - hdl) - 3.5
hd = (to_mmol(hdl) - 1.3) / 0.3
sl = (min(sbp, 110) - 110) / 20.0
sh = (max(sbp, 110) - 130) / 20.0
el = (min(egfr, 60) - 60) / -15.0
eh = (max(egfr, 60) - 90) / -15.0
```

| input | unit conversion | centring | scaling | spline |
|---|---|---|---|---|
| age | none | −55 yr | ÷10 | none |
| non-HDL-C | mg/dL ÷ 38.67 → mmol/L | −3.5 mmol/L | none | none |
| HDL-C | mg/dL ÷ 38.67 → mmol/L | −1.3 mmol/L | ÷0.3 | none |
| SBP | none | −110 / −130 mmHg | ÷20 | **linear spline, knot at 110** |
| eGFR | none | −60 / −90 mL/min | ÷(−15) | **linear spline, knot at 60** |

Notes on the transformations themselves:

- The **divisor 38.67** is applied to non-HDL-C and HDL-C alike. It is the
  mg/dL→mmol/L factor for cholesterol. Nothing registers it, nothing tests it.
- The **SBP and eGFR splines are continuous but kinked**, verified numerically:
  SBP 109.99 / 110.00 / 110.01 → 1.581146 / 1.581081 / 1.581361; eGFR 59.99 /
  60.00 / 60.01 → 2.040016 / 2.039368 / 2.039315. No jump discontinuity. The
  non-monotonicity in SBP (§2.1) comes from the sign of `sbpLt110`, not from
  a spline defect.
- **Six interaction terms with centerd age**, one with `bpTx`, one with
  `statin`. There is **no clamping and no winsorising anywhere** — not on age,
  not on SBP, not on eGFR, not on cholesterol, not on the linear predictor.
  This is the proximate cause of every §2 finding.

### 1.3 Every required input, and what happens when it is missing

The function signature is `wellness/bloodwork.py:1179`:
`prevent_ascvd_10yr(sex, age, total_chol, hdl, sbp, egfr, diabetes=0,
smoking=0, bp_treated=0, statin=0)` — **10 inputs, 6 with no default.**

`wellness/bloodwork.py` **never imports `ClinicalStateContext`.** Confirmed by
grep: zero hits. Every input arrives through the untyped closure `g()` at
`wellness/bloodwork.py:1270`, which is a `dict.get` over alias keys returning
`None` on miss. So none of the typed provenance machinery — `InputSource`,
`MedicationStatus`, `DiagnosisStatus`, `STALE_AFTER_DAYS`, the `max_age_days=365`
staleness bound declared on every spec in `econ/absolute_risk_bridge.py:1452` —
touches the one equation that actually ships.

| input | resolved at | would come from | if missing **today** |
|---|---|---|---|
| `sex` | `:1279` `meta["sex"][:1].upper()` | DEMOGRAPHIC | index skipped by the `sex in ("M","F")` guard at `:1375`. Direct call with an unrecognized sex returns `None` (`:1183`). `"female"`/`"MALE"` resolve correctly via `[:1]`; `"W"` → `None`. |
| `age` | `:1280` `meta["age"]` or labs | DEMOGRAPHIC | index skipped (`:1375`) |
| `total_chol` | `:1294` `total_cholesterol`/`cholesterol` | LAB | index skipped (`:1375`) |
| `hdl` | `:1293` `hdl`/`hdl_c` | LAB | index skipped (`:1375`) |
| `sbp` | `:1374` `systolic_bp`/`sbp` | VITAL | index skipped (`:1375`) |
| `egfr` | `:1373` `g("egfr")` — **derived**, see below | LAB (derived) | index skipped (`:1375`) |
| `diabetes` | `:1376` **proxy** from labs | DIAGNOSIS | **silently 0** |
| `smoking` | `:1377` `smoker`/`smoking`/`current_smoker` | BEHAVIOR | **silently 0** |
| `bp_treated` | `:1378` `bp_meds`/`antihypertensive`/`bp_treated` | MEDICATION | **silently 0** |
| `statin` | `:1379` `statin`/`on_statin` | MEDICATION | **silently 0** |

The gate is a **truthiness** guard, `wellness/bloodwork.py:1375`:

```python
if age and sex in ("M", "F") and tc and hdl and sbp and egfr and 30 <= age <= 79:
```

A missing input therefore does not raise and does not return `None` — the
whole index silently disappears, and then
`econ/health_economics.py:3350`'s `next(..., None)` finds nothing and the
Cardiovascular economic row silently disappears too. **Downstream already
tolerates the row's absence today.** That is measured, not assumed, and it
is load-bearing for Part 6.

Called directly with `None`, the function raises rather than returning `None`:

```
egfr None -> TypeError: '<' not supported between instances of 'int' and 'NoneType'
sbp  None -> TypeError: '<' not supported between instances of 'int' and 'NoneType'
hdl  None -> TypeError: unsupported operand type(s) for -: 'int' and 'NoneType'
age  None -> TypeError: unsupported operand type(s) for -: 'NoneType' and 'int'
```

### 1.4 eGFR: an unregistered equation feeding an unregistered equation

`egfr` is not a lab value in the general case. `wellness/bloodwork.py:913-920`
derives it:

```python
# eGFR (CKD-EPI 2021, race-free) — needs creatinine + age + sex
if creat and age and sex in ("M", "F"):
    k = 0.7 if sex == "F" else 0.9
    a = -0.241 if sex == "F" else -0.302
    sex_f = 1.012 if sex == "F" else 1.0
    egfr = (142 * (min(creat / k, 1) ** a) * (max(creat / k, 1) ** -1.200)
            * (0.9938 ** age) * sex_f)
```

Seven more uncited constants (142, 0.7, 0.9, −0.241, −0.302, −1.200, 0.9938,
1.012), in no registry, with no citation at all — the comment names the
variant but no paper. The race-free 2021 choice is the defensible one and is
at least *stated*; the numbers implementing it are not attributable from
inside this repo. **Total unregistered coefficients on this path: 40 + 8 = 48.**

`econ/params.py::assumption_burden()` reports `n_total_known: 374`
(72 registered + 302 curated). None of these 48 is in either count:
`count_unregistered_parameters()` (`econ/params.py:1351`) and
`audit_curated_tables()` (`:1296`) scan only dict tables **inside
`econ/health_economics.py`** for the fields
`cost/outcome_value/prevalence/qaly_gain/adr_cost/rrr/penetrance`.
`_PREVENT_ASCVD_10YR` lives in `wellness/` and its keys are `age`, `nonHdlC`,
`constant` — so it is invisible twice over. The headline
`model_pct_unsourced: 3.7%` is computed over a denominator that excludes the
only risk equation in the product.

### 1.5 Diabetes, smoking, and the caveat that dies at the economic boundary

`wellness/bloodwork.py:1376`:

```python
dm = 1 if (a1c and a1c >= 6.5) or (glu and glu >= 126) else 0
```

Diabetes is inferred from a **current lab value**, not from a diagnosis. A
diagnosed type-2 diabetic on metformin with HbA1c 6.2% and fasting glucose 110
resolves to `dm = 0`. `ClinicalStateContext` has a `DiagnosisStatus` modality
and `econ/absolute_risk_bridge.py:1465` declares diabetes as
`InputSource.DIAGNOSIS` — the shipping path consults neither. The effect is
not small: `dm` is worth +0.83 (F) on the logit; at the base profile it moves
the estimate from 1.886% to 4.243%.

Smoking, BP treatment and statin use have no source at all in a lab panel and
default to 0. The code **does** disclose this, at `wellness/bloodwork.py:1383-1395`,
building an `assume_txt` string ("Assumed: non-smoker, no BP meds, no statin")
appended to the index's `interp` field.

**That disclosure is destroyed at the economic boundary.**
`econ/health_economics.py:3349-3351` reads `i["value"]` and nothing else:

```python
prevent = next((i["value"] for i in adv.get("indices", [])
                if i.get("id") == "prevent_ascvd"), None)
```

The caveat exists in the rendered bloodwork index and is stripped before a
single dollar is booked. A risk computed under three assumed-negative
covariates is priced exactly as a risk computed under three measured ones.

### 1.6 Link function

`wellness/bloodwork.py:1206`: `_math.exp(x) / (1 + _math.exp(x)) * 100.0` —
standard logistic, ×100 for percent. No clamp, no calibration slope, no
recalibration to any local population.

### 1.7 Inputs this repo cannot supply

**Four** — and three of them fail silently:

| input | supplied? | what the code does |
|---|---|---|
| smoking status | **no** — no behavioral modality in a lab panel | defaults 0 (non-smoker); disclosed in `interp`, stripped before econ |
| BP-treatment status | **no** | defaults 0; same |
| statin/lipid-treatment status | **no** | defaults 0; same. Compounds with §3.4. |
| diabetes as a *diagnosis* | **no** — only as a current lab | lab proxy at `:1376`; a controlled diabetic reads as non-diabetic |

`econ/absolute_risk_bridge.py:1465-1478` declares all four with typed sources
(`BEHAVIOR` with an explicit "a proxy that does not announce itself" warning
at `:118-121`, `MEDICATION` with `TreatmentClass` ingredient lists, `DIAGNOSIS`).
The shipping path uses none of it.

---

## Part 2 — internal consistency checks

The paper is unavailable, so nothing below is a correctness verdict on the
coefficients. These are checks on the **implementation's own behavior**.

### 2.1 Monotonicity — **FAIL** (two independent ways)

**Age, simple profile — PASS.** F, TC 200 / HDL 50 / SBP 120 / eGFR 90:
0.294 → 0.621 → 1.305 → 1.886 → 2.720 → 5.586 → 10.406 across ages
30/40/50/55/60/70/79. M likewise.

**Age, realistic profiles — FAIL.** The six age interactions can outweigh the
+0.72 main effect. The slope on centerd age is

```
d(logit)/d(a) = age + ageNonHdlC·nh + ageHdlC·hd + ageSbpGte110·sh
                    + ageDm·dm + ageSmoking·sm + ageEgfrLt60·el
```

Evaluated over a 15,360-point grid of clinically plausible values
(TC 160-300, HDL 30-70, SBP 110-180, eGFR 30-105, DM 0/1, smoker 0/1, both
sexes — every value routinely seen in a lipid clinic):

> **805 / 15,360 profiles (5.2%) have a negative age slope.** F: 649. M: 156.

These are not corner cases. A sweep holding F / TC 320 / HDL 40 / eGFR 45 /
DM / smoker and varying only SBP crosses zero at **SBP ≈ 128 mmHg**:

| SBP | 110 | 120 | **130** | 140 | 160 | 180 | 200 |
|---|---|---|---|---|---|---|---|
| d(logit)/d(a) | +0.094 | +0.042 | **−0.009** | −0.061 | −0.165 | −0.268 | −0.372 |

Worked, identical labs, age swept — F, TC 280 / HDL 40 / SBP 160 / eGFR 45,
diabetic smoker:

| age | 30 | 40 | 50 | 60 | 70 | 79 |
|---|---|---|---|---|---|---|
| risk | **33.64%** | 31.31% | 29.08% | 26.94% | 24.90% | **23.16%** |

**SBP — FAIL as stated, by construction.** Risk is non-monotone in SBP with a
minimum at exactly 110 mmHg, because `sbpLt110` is negative and `sl` is
negative below 110. F at SBP 90/100/110/120: 1.716 / 1.647 / **1.581** / 1.886.
M is more pronounced (`sbpLt110` = −0.2837): 3.002 / 2.615 / **2.277** / 2.667 —
the model rates SBP 90 as **riskier than SBP 120** for a 55-year-old man.

**Non-HDL-C — PASS.** Strictly increasing, F 1.485 → 2.696 across TC 120-320.

**HDL-C — PASS.** Strictly decreasing, both with TC held (F 3.020 at HDL 20 →
0.853 at HDL 100) and with non-HDL held constant at 150 mg/dL (2.764 → 0.992).
Tested both ways because the first confounds HDL with non-HDL.

**eGFR — PASS.** Strictly decreasing in risk across 15-120 (F 8.222 → 1.745),
correct direction on both sides of the knot.

**Verdict.** No coefficient sign is backwards in isolation. Two *composite*
behaviors are clinically backwards. Both are consistent with a faithful
transcription of a model with strong negative interactions and a low-SBP
J-curve, and both are equally consistent with a transcription error, and this
repository has no means of distinguishing them. Recording the behavior is
the most this audit can honestly do; the fact that it is the most is the
defect.

### 2.2 Range sanity — **PASS** (output), **FAIL** (meaning)

Output never leaves [0, 100] — guaranteed by the logistic link, not by a
guard. But the extrapolation behavior is incoherent:

| input | output |
|---|---|
| age 0, base labs | 0.031% |
| age 120, base labs | 71.497% |
| **age 200, TC 400 / HDL 10 / SBP 300 / eGFR 5** | **0.007%** |
| age −50, base labs | 0.0007% |
| SBP 0 | 2.480% |
| eGFR 0 | 12.719% |
| HDL 120 > TC 50 (negative non-HDL) | 0.394% |
| M 55, TC 1000 / HDL 1 / SBP 250 / eGFR 5, DM + smoker | 99.425% |

The age-200 row is the tell: the maximally sick 200-year-old scores **lower
than a healthy newborn**, because unbounded age interactions invert. Nonsense
inputs produce plausible-looking percentages rather than errors.

### 2.3 Sex asymmetry — **PASS**

All 20 pairs differ; **zero identical values**, zero sign disagreements.
Largest divergence `constant` (F −3.8199750, M −3.5006550, Δ −0.3193200);
smallest `bpTxSbpGte110` (Δ −0.0072846). Not a copy-paste. This is the one
check that comes back clean with no caveat.

### 2.4 Boundary behavior — **split**

- **Function**: no age guard whatsoever. Age 29 → F 0.273%; age 95 → F 27.811%.
  It extrapolates silently and without a flag.
- **Call site** `wellness/bloodwork.py:1375`: `30 <= age <= 79`. Refuses by
  omission — the index simply does not appear, with no message explaining why.

The guard is therefore in the wrong place. Any caller other than
`analyze_clinical_bloodwork` — a future module, a notebook, a test — gets
unbounded extrapolation. And a 29-year-old user sees the index vanish with no
stated reason, which is exactly the "missing inputs vs missing equation"
confusion `econ/absolute_risk_bridge.py:51-58` was written to prevent.

### 2.5 Known anchor points — **INDETERMINATE**, and the reason matters

`tests/unit/test_bloodwork.py:345`:

```python
def test_prevent_ascvd_matches_reference() -> None:
    # Validated against the cross-checked open-source PREVENT implementation.
    assert abs(bw.prevent_ascvd_10yr("F", 50, 200, 50, 120, 90, 0, 0, 0, 0) - 1.3) < 0.3
    assert abs(bw.prevent_ascvd_10yr("M", 55, 210, 42, 132, 90, 0, 0, 0, 0) - 3.7) < 0.3
```

Both pass: **1.3045** against 1.3, **3.7449** against 3.7. That is the only
anchor in the repository, and it cannot do the job it names, for two
compounding reasons:

1. **Circular.** "The cross-checked open-source PREVENT implementation" is the
   same non-primary source `wellness/bloodwork.py:1157-1159` says the
   coefficients were transcribed *from*. A test comparing a transcription to
   its own source detects typing errors in the transcription and nothing else.
   If the source encoding diverges from Khan et al., this test passes.
2. **Tolerance too loose to matter.** ±0.3 on an expected 1.3 is **±23%**. Even
   with a genuinely independent reference, a moderate coefficient error would
   clear it.

The remaining assertions are shape checks: `hi > 10` (actual 16.975) and
`prevent_ascvd_10yr("X", ...) is None`. `tests/unit/test_bloodwork.py:355`
asserts only that the index id appears. There is **no** test of monotonicity,
range, the 30-79 boundary, the statin direction, or the economic product.

| check | verdict | evidence |
|---|---|---|
| Monotonicity — age (simple) | PASS | 0.294 → 10.406 over 30-79 |
| Monotonicity — age (plausible grid) | **FAIL** | negative slope on 805/15,360 (5.2%) profiles |
| Monotonicity — SBP | **FAIL** | minimum at 110 mmHg; M 90 mmHg (3.002) > M 120 mmHg (2.667) |
| Monotonicity — non-HDL-C | PASS | strictly increasing |
| Monotonicity — HDL-C | PASS | strictly decreasing, both parameterizations |
| Monotonicity — eGFR | PASS | strictly decreasing |
| Range in [0,1] | PASS | logistic link; never exits |
| Extrapolation coherence | **FAIL** | sickest-possible 200-year-old scores 0.007% |
| Sex asymmetry | PASS | 20/20 distinct, 0 sign disagreements |
| Boundary 30-79 | **FAIL (function)** / PASS (call site) | no guard at `:1179`; silent omission at `:1375` |
| Anchor points | **INDETERMINATE** | circular source + ±23% tolerance |

---

## Part 3 — the economic chain, link by link

A valid risk equation does not validate the chain hanging off it. Each link
below was checked for its own evidence.

### 3.1 The links

| # | link | code | driver | tier | independently defensible? |
|---|---|---|---|---|---|
| 1 | risk equation | `wellness/bloodwork.py:1179` | `_PREVENT_ASCVD_10YR`, 40 coefficients | **none — unregistered** | **NO**. Cannot be checked against its citation. |
| 2 | risk reclassification | **absent** | — | — | **NO — this link does not exist.** No prior risk, no reclassification, no NRI. The number is a level, never a change. |
| 3 | intervention eligibility | `wellness/bloodwork.py:1378-1379` band text + `econ/health_economics.py:3355` | none — every non-`None` risk is priced | — | **NO**. §3.3. |
| 4 | treatment effect | `econ/health_economics.py:3034` `_STATIN_RRR = 0.27` | literal; registry twin `statin_rrr_primary` (published, CTT PMID:22607822) exists but **is not read** | published (unused) | **PARTIALLY** — see §3.4, §3.5 |
| 5 | absolute risk reduction | `econ/health_economics.py:3353` `p * _STATIN_RRR` | constant RRR × absolute risk | — | **NO**. §3.5. |
| 6 | QALY effect | `:3354` `p * _MACE_QALY * _STATIN_RRR` | `_MACE_QALY = 1.5`; twin `qaly_loss_mace` (derived, Sullivan PMID:16855125) **not read** | derived (unused) | weakly |
| 7 | economic effect | `:3353` `p * _MACE_COST * _STATIN_RRR`, then `add()` at `:3150` | `_MACE_COST = 85_000`; twin `coi_mace` (derived, Tsao PMID:36695182) **not read** | derived (unused) | weakly |

### 3.2 The four constants: registered twins that nothing reads

| literal | `econ/health_economics.py` | value | registry key | registry value | tier | **read from registry?** |
|---|---|---|---|---|---|---|
| `_MACE_COST` | :3032 | 85 000 | `coi_mace` (`params.py:297`) | 85 000.0 | derived | **NO** |
| `_MACE_QALY` | :3033 | 1.5 | `qaly_loss_mace` (`params.py:408`) | 1.5 | derived | **NO** |
| `_STATIN_RRR` | :3034 | 0.27 | `statin_rrr_primary` (`params.py:269`) | 0.27 | published | **NO** |
| `_STATIN_COST_10YR` | :3035 | 500 | `cost_statin_10yr` (`params.py:249`) | 500.0 | derived | **NO** |

All four have correct, cited registry entries. All four are shadowed by
module-level literals. Measured, by mutating the frozen registry objects at
runtime and confirming `params.value()` returned the new number:

```
baseline (prevent 9.2%):     avoided=$546  qaly=0.02  intervention=$250
coi_mace × 10:               avoided=$546  qaly=0.02  intervention=$250   MOVED? False
statin_rrr_primary × 0:      avoided=$546  qaly=0.02  intervention=$250   MOVED? False
qaly_loss_mace × 10:         avoided=$546  qaly=0.02  intervention=$250   MOVED? False
cost_statin_10yr × 20:       avoided=$546  qaly=0.02  intervention=$250   MOVED? False
```

Zeroing the statin relative risk reduction in the registry does not change
the booked benefit of the statin by one cent. **Any probabilistic sensitivity
analysis or tornado driven off `econ/params.py` is structurally blind to this
pathway** — it will report that the cardiovascular result is insensitive to
`coi_mace` and `statin_rrr_primary`, which is true of the code and false of
the model. That is worse than an unregistered parameter: it is a registered
parameter that produces a *reassuring* sensitivity result.

### 3.3 No eligibility gate at all

`econ/health_economics.py:3352` fires on `if prevent is not None`. Every
computed risk is priced. There is no threshold, no contraindication check,
and — critically — **no check whether the person is already on a statin**.
The `statin` flag exists at `wellness/bloodwork.py:1379`, is passed into the
risk equation, and is then discarded: the econ consumer reads only
`i["value"]`.

### 3.4 The weakest link: statin status, priced backwards

Three defects stack here. This is the worst thing in the chain.

**(a) The `statin` term raises the estimate above a non-HDL-C crossover.**
The flag contributes `statin·c["statin"] + statin·c["statinNonHdlC"]·nh`, so
it is net-positive once `nh > −c["statin"]/c["statinNonHdlC"]`:

| sex | crossover (centerd) | crossover (non-HDL-C) |
|---|---|---|
| F | 0.7015 | **162.5 mg/dL** |
| M | 0.7556 | **164.6 mg/dL** |

Demonstrated, F 65 / SBP 150 / eGFR 70 / DM / smoker:

| profile | statin=0 | statin=1 |
|---|---|---|
| TC 240 / HDL 40 (non-HDL 200) | 16.975% | **18.161%** |
| TC 180 / HDL 60 (non-HDL 120) | 12.809% | 11.809% |

This is the statistically correct reading of an observational adjustment — a
statin user whose non-HDL-C is still 200 is a high-baseline or poorly
controlled person. It is not wrong. It is just not what anyone reading
"10-Year ASCVD Risk" off `tools/chat.py:174` will take it to mean.

**(b) The econ layer books a larger benefit for the already-treated person.**
End-to-end through `analyze_personal_economics`, same person:

| | risk | avoided | net |
|---|---|---|---|
| statin = 0 | 16.975% | $1,010 | $3,729 |
| statin = 1 | 18.161% | **$1,081** | **$4,010** |

Someone already taking the drug is credited with **$281 more** net value from
starting it. The direction is exactly inverted.

**(c) Even at the correct sign, the RRR is double-counted.** PREVENT's `statin`
coefficient is an observational adjustment for treatment status inside the
derivation cohort. `_STATIN_RRR = 0.27` is a randomized treatment effect
(CTT). Multiplying a risk that has already conditioned on statin use by a
trial RRR for statin use applies the same intervention twice through two
incompatible mechanisms.

### 3.5 Assumptions embedded in `p × RRR × cost`

Named, each one a separate unverified claim:

1. **Constant relative risk across the risk spectrum.** `_STATIN_RRR` is a
   single scalar applied to a 1.3% risk and a 33.6% risk alike.
   `params.py:269` scopes its source to "people at **low** baseline risk".
2. **Endpoint mismatch.** `statin_rrr_primary`'s endpoint is major vascular
   events; `coi_mace`'s unit is "acute plus first-year care for a major
   adverse cardiovascular event". Adjacent, not identical, and never
   reconciled. `docs/evidence/first-dly-pathway-manifest.md` already flags
   this same parameter as **UNSUITABLE** for a mortality endpoint — the repo
   has caught this exact substitution once and did not catch it here.
3. **Horizon mismatch on the QALY side.** `qaly_loss_mace` is described at
   `params.py:409-411` as the decrement "over the remaining horizon", which is
   a lifetime quantity; it is multiplied by a **10-year** event probability and
   then discounted as if realized inside 10 years.
4. **Average cost used as incremental.** `_MACE_COST` is an average
   cost-of-illness figure. `econ/health_economics.py:3173-3178` recognizes this
   and applies `_MARGINAL_COST_FRACTION = 0.60`, which is the right correction
   in the right place. Noted as a link that *is* handled.
5. **"Statin/lifestyle" charged at statin prices.** The basis string at
   `:3357` says "statin/lifestyle" but `_STATIN_COST_10YR = 500` is ten years
   of generic atorvastatin (`params.py:250-254`). Lifestyle intervention is
   claimed in the benefit narrative and costed at zero.
6. **The risk is not the treatable risk.** The person's `bp_treated` and
   `statin` flags are *inputs* to the risk; the booked benefit assumes the
   risk is untreated baseline.
7. **Adherence applied to a risk that already conditions on treatment.**
   `:3184-3191` applies `adherence_pharmacological` (0.50 via `:3069`). Correct
   in isolation, but stacked on (6) it is a second, differently-shaped
   correction for the same fact.

### 3.6 The structural finding: two parallel paths, opposite policies

`econ/absolute_risk_bridge.py:1444` defines `CVD_EVENT_10YR_REQUIREMENT` — a
fully typed input contract for exactly this equation: 14 `RiskInputSpec`s with
`InputSource`, `TreatmentClass` ingredient lists for antihypertensives and
lipid-lowering agents, and `max_age_days=365` staleness bounds. Its docstring
at `:1490-1494` says every input is resolvable from `ClinicalStateContext`
today. Measured:

```
registered equations:                    0
equations for CVD_EVENT_10YR:            0
unregistered implementations:            1   (PREVENT_ASCVD_2023_UNREGISTERED)
```

So the repository contains one module that **refuses on principle** to produce
a cardiovascular absolute risk because no equation is registered against the
requirement, and another module that **produces one anyway** through an
untyped `dict.get`, with no staleness check, no medication resolution, no
diagnosis resolution — and hands it to the economics. The bridge already
knows: `econ/absolute_risk_bridge.py:794-822` records
`PREVENT_ASCVD_2023_UNREGISTERED` precisely so the refusal says the true
thing. The gap between the contract and the shipping path is the whole audit.

One concrete disagreement between them: the requirement declares
`RiskInputKind.EGFR` as `required=False` (`:1486`), while the shipping guard
at `wellness/bloodwork.py:1375` makes eGFR **hard-required** — no creatinine,
no cardiovascular economics at all.

---

## Part 4 — every downstream consumer

The identifier changes at `econ/health_economics.py:3355`. After `add()` the
row travels as `category="Cardiovascular"` with `economic_pathway_id=""` and
no trace of `prevent_ascvd`. Everything past that point is tracked by category
string and by membership in `econ["items"]`.

| # | consumer | file:line | what it carries | user-visible |
|---|---|---|---|---|
| 1 | `prevent_ascvd` clinical index | `wellness/bloodwork.py:1396` | value, band, citation, **the assumed-covariate caveat** | **YES** — bloodwork report |
| 2 | Longitudinal / comparison path | `wellness/bloodwork.py:305` | same index by id | **YES** |
| 3 | Chat tool | `tools/chat.py:173-176` | `"PREVENT 10-yr ASCVD risk: {value}% ({status_label})"` — value and band only, **caveat dropped** | **YES** |
| 4 | Economic consumer | `econ/health_economics.py:3349-3358` | value → `avoided`, `qaly`, `_STATIN_COST_10YR`, confidence label | no (produces 5-9) |
| 5 | `econ["items"]` row | `econ/health_economics.py:3195-3210` | Cardiovascular row: avoided / qaly / qaly_value / intervention / net / confidence / basis | via 6-9 |
| 6 | Economic-impact HTML | `econ/health_economics.py:3950` (`render_economic_analysis_html`, `:3941`) → `economic_analysis.html`, `economics.html` | table row + net-value SVG bar (`:3971`) | **YES** |
| 7 | Totals, ROI, verdict | `econ/health_economics.py:3688-3705` | `total_net`, `net_cash`, `total_qaly`, `roi`, `verdict` all **include** the row | **YES** |
| 8 | "High-confidence findings" count | `econ/health_economics.py:3790-3792` | counts the row iff risk ≥ 7.5% — see Part 5 | **YES** |
| 9 | Report payload | `report/payload.py:770-784` (totals), `:812` (pathway map), `:926-975` (item→`FindingEconomics`) | enters as **`unkeyed:10-yr ASCVD risk N% — risk-factor management`**, `pathway_id_is_legacy=True` | **YES** — `economics-payload.json`, findings-first report, PDF |
| 10 | Chat econ headline | `tools/chat.py:255-258` | `total_net` and `roi`, both containing the row | **YES** |
| 11 | Pipeline console line | `pipeline.py:2277-2280` | `total_net` / `total_qaly_value` / `net_cash` / `verdict` | **YES** |
| 12 | Anchor test | `tests/unit/test_bloodwork.py:345-352` | the ±0.3 assertions | no |
| 13 | Index-presence test | `tests/unit/test_bloodwork.py:355-360` | asserts id present | no |
| 14 | Econ item test | `tests/unit/test_health_economics.py:344,347` | injects `value: 9.2`; asserts `"Cardiovascular" in cats` | no |

**User-visible consumers: 9** (rows 1, 2, 3, 6, 7, 8, 9, 10, 11).

Three properties of that list are worth stating plainly:

- The **caveat survives exactly one hop.** It is in the index at
  `wellness/bloodwork.py:1389-1394` and gone everywhere else, including the
  chat line that renders the same number.
- The dollars are **not separable in the totals.** `total_net`, `roi`,
  `net_cash` and `verdict` fold the PREVENT-derived row into a single figure
  that the chat tool and the pipeline log both print. A reader cannot tell how
  much of the headline is this pathway.
- The row reaches the payload **unkeyed** (`report/payload.py:965`,
  `key = pid or f"unkeyed:{finding}"`), because `add()` at `:3355` passes no
  `economic_pathway_id`. So it is outside the canonical pathway reconciliation
  that `report/payload.py:920-928` exists to perform — it cannot be matched
  against a parametric twin, because it has no identity to match on.

`analyze.py:261` also contains the string `"Cardiovascular"`, but that is
`CATEGORY_ORDER` for genomic findings — a different namespace, not this row.
`econ/gateway.py`, `econ/plain.py`, `econ/decision.py`, `econ/engine.py`,
`econ/frontier.py` and `econ/markov.py` contain **no** reference to PREVENT.

---

## Part 5 — the 7.5% threshold

`econ/health_economics.py:3356`:

```python
add("Cardiovascular", f"10-yr ASCVD risk {prevent:.1f}% — risk-factor management",
    avoided, qaly, _STATIN_COST_10YR, "high" if prevent >= 7.5 else "moderate",
```

**This is a clinical treatment threshold being used as an epistemic confidence
label, and the two are different things.**

7.5% is the conventional statin-consideration threshold — the repo says so
itself, in the index text at `wellness/bloodwork.py:1391`: "≥7.5% is the usual
statin-consideration threshold". A treatment threshold answers *should we
act*. A confidence label answers *how much should you trust this number*.
Measured:

| prevent | confidence | avoided | net |
|---|---|---|---|
| 7.4% | `moderate` | $439 | $1,482 |
| **7.5%** | **`high`** | $445 | $1,506 |
| 7.6% | `high` | $451 | $1,529 |

A 0.1-percentage-point change in the patient's estimated risk changes the
declared trustworthiness of the estimate. Nothing about the estimate's
evidentiary basis changed: same 40 unverifiable coefficients, same eGFR
derived from one creatinine, same three covariates assumed negative. The
label tracks the patient's blood pressure, not the model's provenance.

The direction is the harmful one. A high-risk patient's number is declared
**more trustworthy** than a low-risk patient's — when if anything the reverse
holds, since the high-risk region is where §2.1's negative age slope and
§3.4's inverted statin term concentrate. Every profile in the age-inversion
worked example (23-34% risk) is labeled `high` confidence.

And it has teeth. It is not only a colored badge at
`econ/health_economics.py:3957`; it is **counted** at `:3790-3792` into a
reported consequence measure, "High-confidence findings — Subset resting on
stronger evidence", and normalized into the report payload at
`report/payload.py:971-972` as `evidence_confidence`. A risk threshold is
being tallied as an evidence grade in a table that says "evidence".

No other `add()` call site in `analyze_personal_economics` derives confidence
from the magnitude of its own output. This one is unique, and it is the only
`confidence` value in the module that a patient's blood pressure can change.

---

## Part 6 — gating options, with measured blast radius

### Method

Baseline first. Full suite, `PYTHONDONTWRITEBYTECODE=1 python3 -m pytest tests/ -q`:
**2450 collected, 13 failures**, all pre-existing and unrelated
(`test_hereditary_condition_determinism.py`, `test_curated_source_coverage.py`
— the latter fails in isolation at baseline too). Each option was then
simulated by monkeypatch in a pytest plugin — **no repo file was modified** —
and the *set* of failing test ids diffed against baseline.

### Option A — block economic monetization entirely (suppress the index at source)

Simulated by forcing `prevent_ascvd_10yr` to return `None`.

**Adds exactly 2 failures:**

```
tests/unit/test_bloodwork.py::test_prevent_ascvd_matches_reference
tests/unit/test_bloodwork.py::test_prevent_index_via_clinical
```

Both are tests *of the feature being removed*. Nothing else in 2450 tests
breaks. Rendered impact: the `prevent_ascvd` index disappears from the
bloodwork report, the chat line at `tools/chat.py:173` is skipped by its
`if`, and the Cardiovascular econ row and its contribution to `total_net`
vanish. **Cost: the user loses a risk number that is, separately from its
pricing, the most clinically useful thing on the bloodwork page.**

### Option B — allow risk display, block QALY/dollar booking

Simulated by stripping the `prevent_ascvd` index from `bloodwork_result`
before `analyze_personal_economics` sees it — behaviorally identical to the
production path that already runs whenever eGFR is missing.

**Adds exactly 1 failure:**

```
tests/unit/test_health_economics.py::test_personal_economics_models_items
```

and only because of one line, `tests/unit/test_health_economics.py:347`:

```python
assert "Cardiovascular" in cats and "Metabolic" in cats
```

Nothing else. Verified structurally, not predicted:

- `render_economic_analysis_html` (`econ/health_economics.py:3950, 3971`)
  **iterates** `econ["items"]`; no positional index, no assumption the
  Cardiovascular row exists.
- `report/payload.py:812, 926` likewise iterate.
- Totals at `:3688-3705` are `sum()` over items.
- The chart at `:3971` filters to `i["net"]` truthy and handles the empty case.
- **The row is already silently absent in production** whenever eGFR is
  underivable — `wellness/bloodwork.py:1375` drops the index, and
  `econ/health_economics.py:3350`'s `next(..., None)` yields `None`. Every
  downstream consumer already survives this today.
- `not_monetized` is a **first-class, already-rendered output**:
  `econ/health_economics.py:3148` (built), `:3710-3711` (emitted, with
  `n_not_monetized`), `:3868` (`_render_not_monetized_html`), `:4040`
  (rendered into the page), `report/payload.py:1011` (carried into the
  payload). Four existing call sites use it (`:3252, :3291, :3312, :3560`).
  Routing the cardiovascular row there requires no new machinery and makes
  "not monetized" visible as a *choice* rather than an omission — which is
  exactly what the comment at `:3146-3147` says the list is for.

### Option C — synthetic/research mode only

The flag exists: `pipeline.py:1963-1964` computes
`"is_synthetic": any(k in str(args.dna_file).lower() for k in ("synthetic", "test_genome"))`
and puts it in the payload metadata. But it is computed **inside the payload
builder call**, downstream of `analyze_personal_economics` at `:1927`, and
`analyze_personal_economics` receives no such flag. Gating on it requires
threading a new argument from `pipeline.py` through
`analyze_personal_economics` into `wellness/bloodwork.py` — a signature change
across three modules.

Blast radius is therefore **A's plus new plumbing**, and the epistemics are
worse: the coefficients are exactly as unverifiable against a synthetic
genome as against a real one. Synthetic mode is the right gate for something
whose *inputs* are untrustworthy. Here the inputs are fine and the *model* is
unverified. Wrong tool.

### Measured comparison

| option | new test failures | which | rendered loss | downstream assumes the row? |
|---|---|---|---|---|
| **A** | **2** | both tests of the removed feature | index, chat line, econ row, its share of `total_net` | no |
| **B** | **1** | one assertion, `test_health_economics.py:347` | econ row only; index and chat line retained | no — already absent when eGFR missing |
| **C** | ≥2 + signature changes in 3 modules | A's, plus new plumbing | same as A in the default path | no |

### Recommendation: **B**, with four conditions

Measured blast radius: **one assertion in one test.** `not_monetized` already
exists, already renders, and is already carried into the payload. This is the
cheapest change in the list by an order of magnitude and the only one that
does not destroy clinically useful information to fix an economics problem.

The argument for B over A is that the two defects are *separable*. The risk
display is a percentage with a named model, a cited (if unverifiable) source,
and — uniquely on this path — an honest caveat string listing the assumed
covariates. The economic booking is a chain of seven links of which at least
three (§3.1 rows 2, 3, 5) have no evidence at all, driven by four literals
that shadow their own registry entries. Removing the display to fix the
booking discards the one part that carries its own caveat.

The argument against A is measured, not aesthetic: A's 2 failures are both
tests of the feature, so A looks cheap, but its real cost is off the test
suite — a user who loses the ASCVD number loses the reason to recheck a lipid
panel. The argument against C is that it misdiagnoses which half is untrusted.

Conditions, without which B is a half-fix:

1. **Route to `not_monetized`, do not drop.** Append at
   `econ/health_economics.py:3352` with a reason naming the unregistered
   coefficient table, and reference `PREVENT_ASCVD_2023_UNREGISTERED`
   (`econ/absolute_risk_bridge.py:794`) so the refusal and the record agree.
2. **Carry the caveat into the display.** `tools/chat.py:174` should print the
   assumed-covariate string that `wellness/bloodwork.py:1389-1394` already
   builds. The caveat currently survives one hop out of nine.
3. **Move the 30-79 guard into `prevent_ascvd_10yr`** at
   `wellness/bloodwork.py:1179`, and have it return `None` rather than
   extrapolating for any caller that is not `analyze_clinical_bloodwork`. The
   guard at `:1375` protects one call site, not the function.
4. **Kill the 7.5% confidence label outright**, not just for this row. If a
   label survives, it must describe the coefficients' provenance — which is
   `unregistered`, identically for every patient.

None of these changes has been made. This document describes them; the code
is untouched.

### One change that is not gating, and should happen regardless

Replace the four literals at `econ/health_economics.py:3032-3035` with
`params.value("coi_mace")`, `params.value("qaly_loss_mace")`,
`params.value("statin_rrr_primary")`, `params.value("cost_statin_10yr")`.
This is independent of A/B/C: whatever is decided about PREVENT, a
sensitivity analysis that reports this pathway as insensitive to
`statin_rrr_primary` when the true sensitivity is proportional is producing a
false reassurance. The registry entries already exist with correct values,
tiers, citations and distributions — the code simply does not read them.

---

## Summary of counts

| quantity | count |
|---|---|
| PREVENT coefficients | 40 (20 per sex) |
| CKD-EPI 2021 constants feeding eGFR | 8 |
| **Total unregistered coefficients on this path** | **48** |
| Inputs to `prevent_ascvd_10yr` | 10 (6 required, 4 defaulted) |
| Inputs this repo cannot supply | 4 (smoking, BP treatment, statin, diabetes-as-diagnosis) |
| Of those, failing **silently** to 0 | 3 |
| Registered `econ/params.py` twins shadowed by literals | 4 |
| Of those, moved by a registry perturbation | **0** |
| Economic-chain links with no evidence at all | 3 of 7 |
| Downstream consumers | 14 |
| **User-visible** consumers | **9** |
| Consumers carrying the assumed-covariate caveat | **1** |
| Registered equations for `CVD_EVENT_10YR_REQUIREMENT` | **0** |
| Part 2 checks: PASS / FAIL / INDETERMINATE | 5 / 5 / 1 |
| New test failures — option A / B / C | 2 / **1** / ≥2 + plumbing |

## Reproduction

All numbers above were produced by read-only execution against
the repository root with `PYTHONDONTWRITEBYTECODE=1`. No repo file
was modified; the gating simulations used pytest plugins that monkeypatch at
import time. The registry-perturbation result was confirmed genuine by
checking that `params.value("statin_rrr_primary")` returned `0.0` after the
`object.__setattr__` on the frozen dataclass and `0.27` after restoration.
