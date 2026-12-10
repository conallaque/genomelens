# PSA Sampling Audit — distributional conventions across GenomeLens sampling engines

> **Disclaimer.** For Research Use Only — Not for Clinical Decision-Making. Research-grade software, not clinically validated. Nothing here is medical advice: take any result to a practicing physician or a certified genetic counselor or clinical geneticist before acting on it. Provided as is and used at your own risk; the author accepts no liability for decisions made from these results (see LICENSE Sections 18–19). See [DISCLAIMER.md](../../DISCLAIMER.md) and [LICENSE](../../LICENSE) Sections 18–20.

<!-- historical-record -->
> **Evidence record**, written 2026-09-16. The code cites it as the source of a value or a rule, so its findings stand; its paths, line numbers, counts and test results describe the program as it was then. For the current program read [`ARCHITECTURE.md`](../../ARCHITECTURE.md) and [`docs/reference/PROGRAM_INDEX.md`](../../docs/reference/PROGRAM_INDEX.md).

> **Status 2026-10-14: D1 and F1 resolved.** The post-draw clamp in `econ/params.py` `draw()` was removed at the project's decision. `[low, high]` now has one role, an approximate 95% interval from which a standard error is derived, and about 5% of draws fall outside it. Natural support is kept by the distribution families (beta on (0, 1), gamma and lognormal positive). Measured on the synthetic BRCA1 reference scenario before the change: mean INMB $3,150 vs $3,149; 95% interval $126 to $5,617 vs -$56 to $5,700; P(cost-effective) 0.980 vs 0.974; EVPI per person $9.18 vs $22.07. The clamp left the mean alone and hid more than half the decision uncertainty. `tests/unit/test_econ_engine.py::test_draws_are_not_clipped_to_their_range` holds it removed.


**Date:** 2026-09-16
**Scope:** every site in `econ/` where a pseudo-random draw is taken for an economic parameter.
**Method:** read-only. No `.py` file edited. No moment, SE, CV or distribution parameter invented —
where the data to parameterize a correct distribution is absent from the repo, that absence is
recorded as the finding and the *minimum datum needed* is named.

---

## Authorities, and how they are cited here

| Tag | Reference |
|---|---|
| **TF-6** | Briggs AH, Weinstein MC, Fenwick EAL, Karnon J, Sculpher MJ, Paltiel AD. *Model Parameter Estimation and Uncertainty: A Report of the ISPOR-SMDM Modeling Good Research Practices Task Force–6.* Value Health 2012;15(6):835–842 (= Med Decis Making 2012;32(5):722–732). PMID 22999133 / 22990087. **Retrieved and read in full** from ISPOR: `model_parameter_estimation_and_uncertainty-6.pdf`. |
| **2nd Panel** | Sanders GD, Neumann PJ, Basu A, et al. *Recommendations for Conduct, Methodological Practices, and Reporting of Cost-Effectiveness Analyses: Second Panel on Cost-Effectiveness in Health and Medicine.* JAMA 2016;316(10):1093–1103. PMID 27623463. **Retrieved and read in full** (White Rose open version of the JAMA paper). |
| **CHEERS 2022** | Husereau D, Drummond M, Augustovski F, et al. *CHEERS 2022 Statement / Explanation and Elaboration.* Value Health 2022;25(1):3–9 and 10–31. PMID 35031096. Checklist item numbering verified; full E&E text not retrieved, so it is cited **only** for reporting obligations. |
| **BCS** | Briggs AH, Sculpher MJ, Claxton K. *Decision Modeling for Health Economic Evaluation.* Oxford: OUP, 2006. **Not retrieved.** Cited **at chapter level only, and through TF-6**, which lists it as its reference [14] and rests its distribution guidance on it. No section numbers are asserted. |
| **Drummond** | Drummond MF, Sculpher MJ, Claxton K, Stoddart GL, Torrance GW. *Methods for the Economic Evaluation of Health Care Programs,* 4th ed. OUP 2015. Cited only where the repo already cites it. |

**Locator convention.** TF-6 is cited by its own **section heading** and **numbered best practice**
(VI-7 … VI-10), which are unambiguous and checkable, with the journal page. The 2nd Panel is cited
by **recommendation number** or section heading. Nothing below is cited from recall: every TF-6 and
2nd Panel claim was read in the retrieved text.

**On verbatim quotation.** These are copyrighted journal articles. This document therefore
paraphrases closely against precise locators rather than reproducing blocks of text, and uses **one**
short quoted phrase — the one that reframes the audit:

> "Never exclude parameters from uncertainty analysis on the grounds that there insufficient
> information" — TF-6, best practice **VI-8**, p. 838.

(Quoted as printed, including the source's dropped "is". VI-8's preceding sentence directs that where
there is very little information on a parameter, the absence of evidence should instead be reflected
in a very broad range of possible estimates.)

Note the **qualifying clause**: TF-6 forbids exclusion *on the ground of insufficient information*,
not exclusion as such. That is precisely the ground the repo uses — `sampleable()`'s docstring,
`run_psa`'s output note and `hfe_psa`'s refusal list all cite insufficient sourcing as the reason for
pinning — so every VI-8 finding below is on point. A parameter excluded for a *different* reason
(a convention, a decision input) is not covered; see C4.

Every other claim is a close paraphrase tied to a locator a reader can verify with the paper open.

---

## 0. Correction to the premise: there are **six** draw-taking engines, not three

The methods audit flagged three. Enumerating every call into a pseudo-random generator in `econ/`
gives six sampling implementations with **five** distinct distributional conventions:

| # | Engine | File | RNG | Convention |
|---|---|---|---|---|
| 1 | Registry sampler | `econ/params.py` `draw()` / `sample_all()` | `random.Random` | beta / gamma / lognormal, method of moments, **then clamped to `[low, high]`** |
| 2 | Interval sampler | `econ/psa.py` `SampledParameter.draw()` | `random.Random` | **uniform (default)** / triangular over `[low, high]` |
| 3 | VOI finding sampler | `econ/value_of_information.py` `_beta()` / `_gamma()` | `numpy.random.Generator` | beta by **stipulated concentration**; gamma by **stipulated CV = 0.4** |
| 4 | VOI environment sampler | `econ/value_of_information.py` `_psa()`, `analyze_evppi()` | `numpy.random.Generator` | lognormal(0, 0.15) cost multiplier; **triangular on λ (WTP)** |
| 5 | Frontier sampler | `econ/frontier.py` `frontier_psa()` | `numpy.random.Generator` | **normal on QALYs**, gamma on costs, SDs from stipulated formulas |
| 6 | Consumers of #1 | `econ/engine.py` `run_psa()`, `ceac()`; `econ/decision.py` `_inmb_draws()`, `evppi()` | `random.Random` | inherits #1 — **no convention of its own** (the good news) |

`econ/markov.py` takes **no random draws at all** — confirmed by exhaustive grep. It is fully
deterministic (`rate_to_prob`, `_gompertz_mortality`, `build_transition_matrix`). Its transition
matrix is therefore never sampled, which is the Dirichlet gap at D15.

---

## 1. Every draw site — file, function, line

| Site | File / function | Line | Draw |
|---|---|---|---|
| S1 | `econ/params.py` `draw()` | **1239** | `rng.betavariate(a, b)` |
| S2 | `econ/params.py` `draw()` | **1244** | `rng.gammavariate(shape, v/shape)` |
| S3 | `econ/params.py` `draw()` | **1249** | `math.exp(rng.gauss(math.log(v), sigma))` — lognormal |
| S4 | `econ/params.py` `draw()` | **1254, 1256** | not a draw: post-hoc **clamp** `max(low, ·)` / `min(high, ·)` |
| S5 | `econ/psa.py` `SampledParameter.draw()` | **39** | `rng.triangular(low, high, point)` |
| S6 | `econ/psa.py` `SampledParameter.draw()` | **40** | `rng.uniform(low, high)` — the **default** branch |
| S7 | `econ/value_of_information.py` `_beta()` | **1300** | `rng.beta(a, b)`, `a = mean·conc`, `b = (1−mean)·conc` |
| S8 | `econ/value_of_information.py` `_gamma()` | **1306** | `rng.gamma(1/cv², mean·cv²)`, `cv = 0.4` |
| S9 | `econ/value_of_information.py` `_finding_nmb()` PGx branch | **1257, 1258, 1259** | `_beta(p_adr, confidence="high")`, `_beta(rrr, confidence="high")`, `_gamma(adr_cost)` |
| S10 | `econ/value_of_information.py` `_finding_nmb()` COI branch | **1278, 1279, 1280** | `_beta(p, conf)`, `_beta(rrr, conf)`, `_gamma(coi)` |
| S11 | `econ/value_of_information.py` `_psa()` | **2272** | `rng.lognormal(0.0, 0.15, n)` — shared cost-environment multiplier |
| S12 | `econ/value_of_information.py` `analyze_evppi()` | **2617** | `rng.triangular(WTP.low, WTP.base, WTP.high)` — **the WTP threshold λ** |
| S13 | `econ/frontier.py` `frontier_psa()` | **228** | `rng.normal(base_q, base_sd, n_mc)` — baseline QALYs |
| S14 | `econ/frontier.py` `frontier_psa()` | **236** | `rng.gamma(shape, scale, n_mc)` — strategy cost |
| S15 | `econ/frontier.py` `frontier_psa()` | **241** | `rng.normal(incr, incr_sd, n_mc)` — incremental QALYs |
| S16 | `econ/engine.py` `run_psa()` | **1318** | `ep.sample_all(rng)` → delegates to S1–S4 |
| S17 | `econ/engine.py` `ceac()` | **1372** | `ep.sample_all(rng)` → delegates to S1–S4 |
| S18 | `econ/decision.py` `_inmb_draws()` | **76** | `ep.sample_all(rng)` → delegates to S1–S4 |
| S19 | `econ/decision.py` `evppi()` | **144** | `ep.draw(rng, param)` → delegates to S1–S4 |

### Where the moments come from

| Site | Moment source | Sourced? |
|---|---|---|
| S1–S3 | `Param.se` if recorded; otherwise **`se = (high − low) / 3.92`** — the recorded range is *read as* a 95% CI (`params.py:1227`) | **2 of 68** sampleable parameters record a real `se` (`statin_rrr_primary`, `dpp_rrr`). The other **66** have the SE inferred from a range whose kind is nowhere recorded. |
| S5–S6 | `low`/`high`/`point` passed from `HFE_MODEL`, each with a `*_source` string | Yes — `psa.py`'s rule is that a distribution may only be sampled where the source gives a range. Strongest provenance discipline in the repo (but see §5 on what it then does with the parameters it refuses). |
| S7 | `_CONFIDENCE_CONC = {"high": 200, "moderate": 50, "low": 10}` (`value_of_information.py:1291`) | **No.** Unsourced. The module says so itself at lines 2528–2554. |
| S8 | `cv = 0.4` default argument | **No.** Unsourced; no caller overrides it. |
| S11 | `sigma = 0.15` literal | **No.** Unsourced. |
| S12 | `WTP["low"/"base"/"high"]` | Threshold convention (Neumann 2014) — but λ is a decision benchmark, not a parameter. See D8. |
| S13–S15 | `qaly_sd` default **0.04**; `cost_sd` default **0.30·cost + 25.0** | **No.** Both are literals in the function body. |

---

## 2. Registry `Param.dist` — honored vs. ignored

Census of `econ/params.py::_REGISTRY` (**74** parameters): `gamma` 40, `beta` 28, `fixed` 4
(`wtp_per_qaly`, `discount_rate`, `cycle_correction`, `horizon_years_personal`), **empty 2**.
`sampleable()` returns **68**; the 6 excluded are the 4 `fixed` and the 2 with no `dist`.

**Within its own terms the registry is clean, and this should be said plainly because the audit
assumed otherwise:**

- **No orphaned `dist` declarations.** Every parameter declaring `beta`/`gamma`/`lognormal` carries
  either an `se` or a `low`+`high`, so `sampleable()` drops none of them. No declared distribution
  is silently discarded for want of moments.
- **No unrecognized `dist` strings.** Nothing declares `uniform`, `dirichlet`, `normal` or a typo
  that would fall through `draw()`'s `else: return v` and be silently pinned.
- **No `dist="beta"` parameter with a value outside (0, 1)**, and no `dist="gamma"` parameter with a
  value ≤ 0 — so the silent-passthrough guards at `params.py:1232` and `:1261` fire on nothing.
- **No parameter records `low`/`high`/`se` without a `dist`.** Uncertainty is never recorded and
  then abandoned.

**But two parameters declare no distribution and carry no uncertainty at all**, and both are
maximum-leverage by their own notes — the live form of the VI-8 problem below:

| Parameter | Value | Tier | `dist` | `se` / `low` / `high` | Its own note says |
|---|---|---|---|---|---|
| `bia_annual_offset_per_actionable` | 900.0 USD/person/yr | assumption | — | none | it "is the term that decides whether the BIA reports a net cost or a net saving" |
| `pgx_value_per_person` | 250.0 USD/person | assumption | — | none | UNSOURCED per-person PGx value |

Both are therefore **excluded from every PSA in the repo** while governing the outputs they feed.
`bia_annual_offset_per_actionable` was registered into `params.py` *during this audit* (see the
concurrency note in the Appendix) — it was previously a bare default inside
`econ/markov.py::budget_impact`, so registering it is a clear provenance improvement. It does not
resolve the uncertainty question: a registered assumption with no `dist` is still a pinned
parameter, which is what VI-8 forbids.

**Ignored by a different engine.** `Param.dist` is read **only** by `econ/params.py::draw`. Engines
#2, #3, #4 and #5 never consult it. Roughly 60% of the repo's live sampling runs on conventions the
registry does not know about, over parameters it does not hold.

**The latent defect is not an orphaned `dist` — it is the doctrine in `sampleable()` itself.** Its
docstring holds that a parameter with no distribution and no range is held fixed rather than "given
invented uncertainty," and `engine.py::run_psa`'s output note repeats it. TF-6 **VI-8** (p. 838)
rules this out directly: where information on a parameter is very thin, the correct response is a
deliberately broad, justified range — never exclusion from the uncertainty analysis. A pinned
parameter contributes exactly zero variance, so the repo's refusal moves in the direction of
**understating** uncertainty. See §5 and 8B; this is the single most consequential methodological
disagreement between the repo and TF-6.

---

## 3. Adjudication table

Severity: **S1** = definitely wrong, materially affects a reported number. **S2** = definitely
wrong, effect bounded or latent. **S3** = defensible but undocumented. **S4** = matter of taste.

| ID | Site | Parameter | Current distribution | Correct distribution | Authority (retrieved) | Sev |
|---|---|---|---|---|---|---|
| **D1** | S1–S4 `params.py:1227` + `:1254,1256` | all 66 parameters with an inferred SE | range read as 95% CI → SE, **then the same range applied as a hard clamp** | one role only: either the range is a 95% CI (⇒ ~5% of mass must fall outside it) **or** it is a support bound (⇒ fit a bounded distribution to it). Not both. | TF-6 **VI-7** (use commonly adopted statistical standards; justify departures), p. 838; TF-6 *Reporting PSA*, p. 840 — the distribution **and its parameters** must be disclosed with justification. The clamp is disclosed nowhere. | **S1** |
| **D2** | S9 `value_of_information.py:1257–1258` | `p_adr`, `rrr`, every PGx pathway | beta with **hardcoded `confidence="high"`** → conc = 200 | beta fitted to the binomial evidence (α, β from events / non-events) | TF-6 *Parameter estimation*, p. 838 — beta is the natural match for binomial data; **VI-7** | **S1** |
| **D3** | S9 + S10 | **`qaly` / utility decrement — never sampled at all** | **held at its point estimate in every PSA draw** | beta for a utility bounded 0–1; gamma or lognormal for an unbounded QALY loss per case | TF-6 **VI-8**, p. 838 (the quoted prohibition); CHEERS 2022 **item 20** for the reporting failure | **S1** |
| **D4** | S9 | `p_rx` (probability of receiving the drug) | **never sampled**, while `p_adr` beside it is | beta | TF-6 **VI-8** | **S2** |
| **D5** | S7 `_CONFIDENCE_CONC` | every probability in the VOI PSA | conc ∈ {200, 50, 10}, unsourced | evidence-derived α, β | TF-6 **VI-7**; TF-6 *Reporting PSA*, p. 840 (justification for the distributions chosen must be provided) | **S1** |
| **D6** | S8 `_gamma(cv=0.4)` | every cost in the VOI PSA | gamma, **CV stipulated at 0.4** | gamma is the right *family*; the CV must come from the costing evidence | TF-6 p. 838 — gamma or lognormal for right-skewed parameters (citing BCS 2006, its ref [14]); **VI-7** for the moment | **S3** family / **S1** moment |
| **D7** | S9, S10, + 7 registry analogues | `rrr` (relative risk reduction) | **beta on `[0,1]`** | **lognormal on the relative risk / hazard ratio**, transformed to RRR; support must admit RRR < 0. TF-6 also offers a second route: where applying relative risks yields out-of-range parameters, switch to **odds ratios** (logistic). | TF-6 p. 838 — lognormal for relative risks or hazard ratios, logistic for odds ratios; TF-6 *Multivariate estimation and correlation*, p. 838 for the OR route | **S1** |
| **D8** | S12 `analyze_evppi():2617` | **λ, the WTP threshold** | `rng.triangular(low, base, high)` — **integrated over as if it were a parameter** | λ is a decision benchmark: EVPI/EVPPI must be reported **at specified thresholds**, or as a function of them. Integrating over λ collapses the range into one number. | TF-6 *Reporting PSA / value of information*, p. 841 — EVPI should be reported for specified ICER threshold(s) or graphically as a function of thresholds; 2nd Panel **Recommendation 2** (a range of thresholds should be considered) and *Interpreting Results for Decision Makers* (comparison with one specific threshold should be avoided; show how recommendations change across a range) | **S1** |
| **D9** | S13, S15 `frontier.py:228, 241` | baseline and incremental QALYs | **normal**, SD = 0.04 stipulated | continuous distribution realistic over the parameter's theoretical range; beta (rescaled) for bounded utility-derived QALYs. Normal on the *increment* is common practice; on the absolute level it is not. | TF-6 **VI-9**, p. 838 | **S2** |
| **D10** | S15 `frontier.py:241` | comparator increment (`incr == 0`) | `np.zeros(n_mc)` — **zero variance** | the comparator arm is as uncertain as the others | TF-6 **VI-8** | **S2** |
| **D11** | S14 `frontier.py:233` | strategy cost SD | `0.30·cost + 25.0` | gamma fitted to a costing SE | TF-6 **VI-7**; *Reporting PSA*, p. 840 | **S3** family / **S2** moment |
| **D12** | S11 `value_of_information.py:2272` | cost environment | lognormal(0, 0.15); μ = 0 ⇒ **mean 1.011, not 1.0** | a multiplier intended to be mean-neutral needs μ = −σ²/2 | method of moments for the lognormal (BCS 2006, ch. 4, via TF-6 ref [14]) | **S3** |
| **D13** | S3 `params.py:1249` | any `dist="lognormal"` parameter | μ = log(v), σ = se/v ⇒ **v is the median, mean = v·e^{σ²/2}** | μ = log(v) − σ²/2 with σ² = log(1 + se²/v²), if v is intended as the mean | as D12 | **S2 — latent**: 0 registry parameters currently declare `lognormal` |
| **D14** | S6 `psa.py:40` and S5 `psa.py:39` | — | **uniform is the class default**; triangular is the only override used | **Neither.** TF-6 **VI-9** names uniform and triangular together as convenient-to-fit but implausible, and says to favor continuous distributions that portray uncertainty realistically over the parameter's theoretical range. | TF-6 **VI-9**, p. 838 | **S2** (uniform latent — see §5) / **S3** (triangular, live) |
| **D15** | `markov.py::build_transition_matrix()` | the 3×3 transition matrix | **never sampled**; rows renormalized deterministically | Dirichlet per row **only if** the row were a jointly estimated multinomial. It is not — see the note below. | TF-6 **VI-10**, p. 838–839 (reparameterise so independence is plausible) | **S3** — quarantined `LEGACY_STRUCTURAL`; and the canonical engine is not exposed to the Dirichlet gap at all |
| **D16** | S1–S19 | every parameter pair | **sampled independently everywhere** | correlation must be considered; independence must not be assumed merely because parameters were estimated separately | TF-6 **VI-10**, p. 839 | **S1** — see §6 |
| **D17** | S1/S2 vs S5/S6 vs S7/S8 | `rrr`, event probabilities, costs | **same construct, three conventions** | one convention per construct | TF-6 **VI-7**; CHEERS 2022 **item 20** | **S1** — see §7 |

### D1 quantified — the headline defect in engine #1

`params.py:1227` infers `se = (high − low) / 3.92`, which *is* the correct 95%-CI→SE conversion.
`params.py:1254,1256` then clamps the draw back inside `[low, high]`. A 95% interval by definition
leaves 5% of the mass outside itself, so the clamp converts that mass into **two point masses on the
boundaries**. For a right-skewed gamma fitted to a wide range the left tail extends far below `low`,
so the atom is much larger than 2.5%. Measured over 20,000 draws per parameter:

| Parameter | Share of draws pinned to a boundary | at `low` | at `high` |
|---|---|---|---|
| `cost_wgs` | **38.2%** | 37.3% | 0.9% |
| `cost_partner_carrier_panel` | **31.6%** | 31.3% | 0.3% |
| `cost_statin_10yr` | **30.5%** | 29.1% | 1.4% |
| `subgroup_annual_incidence` | **20.8%** | 19.0% | 1.8% |
| `qaly_loss_urologic` | **18.6%** | 17.0% | 1.6% |
| `intervention_cost_predicted_variant` | **18.6%** | 17.0% | 1.6% |
| `intervention_cost_standard` | **18.2%** | 16.6% | 1.6% |
| … | | | |
| **mean over all 68 sampleable parameters** | **8.75%** | | |

Across the registry PSA, **roughly one draw in eleven is not a draw** — it is the interval endpoint.
`cost_wgs`, the parameter that most directly drives the chip-versus-WGS decision, is a
37%-probability atom at its lower bound. Every CEAC, EVPI and `p_cost_effective` computed through
`engine.py::run_psa`, `engine.py::ceac`, `decision.py::evpi` or `decision.py::evppi` inherits this.
`run_psa`'s output note — that the interval understates rather than overstates uncertainty — is
*directionally right for the wrong reason*: the understatement comes from the clamp as much as from
the held-fixed parameters, and the clamp is disclosed nowhere, which is itself the failure TF-6
*Reporting PSA* (p. 840) is about.

---

## 4. `_CONFIDENCE_CONC` — defensible or arbitrary?

```
_CONFIDENCE_CONC = {"high": 200.0, "moderate": 50.0, "low": 10.0}   # value_of_information.py:1291
```

**Verdict: arbitrary in level, sound in structure, and the module already knows it.**

*Structure is sound.* `_beta(mean, conc)` sets α = mean·conc, β = (1−mean)·conc, so α+β = conc and
the draw's mean is exactly `mean`. For a beta, α+β acts as an effective sample size: conc = 200 is
"as if" ~199 pseudo-observations. Measured SD at mean = 0.20: **0.0282** (high), **0.0557**
(moderate), **0.1206** (low) — a coherent monotone ladder with the mean preserved. As a
*mechanism* this is the standard beta reparameterisation.

*Level is arbitrary.* Nothing maps a qualitative `confidence` string onto 200 / 50 / 10 — no
elicitation protocol, no calibration against any pathway's evidence base, no citation. TF-6 **VI-7**
requires commonly adopted statistical standards with departures justified, and *Reporting PSA*
(p. 840) requires that the chosen distribution's parameters be disclosed **with justification**. A
concentration chosen for its feel meets neither. The file makes the argument against itself at
lines 2528–2554: EVPI measures **$0 at conc 200, $12 at 50, $208 at 10, $411 at 5**, and the
robustness verdict flips between 50 and 10. Its own comment is the correct adjudication — a
conclusion that changes with an unsourced dial is a property of the dial — and `decision_robust`
has already been withdrawn to `None` for exactly this reason. **That withdrawal is the template for
the rest of this audit's S1 items.**

One nuance in the repo's favor: TF-6 attaches a rule of reason to its disclosure requirement
(p. 840) — parameters exerting little leverage on overall uncertainty may be left subjective. That
softener does **not** rescue `_CONFIDENCE_CONC`, because the module's own measurement shows EVPI
scaling directly with it. High leverage is exactly the condition under which the softener does not
apply.

**Hardcoded `confidence="high"`: yes, twice, and it is the worst case.**
`value_of_information.py:1257` and `:1258` pass `confidence="high"` literally, for `p_adr` and
`rrr` on **every PGx pathway**:

1. `conf = f.get("confidence", "moderate")` is computed at line 1250 and then **used only on the
   COI branch** (lines 1278–1279). A PGx finding declaring `confidence="low"` is still sampled at
   conc = 200; its own declared confidence is silently discarded.
2. `"high"` is the **narrowest** of the three, so the hardcode systematically minimizes apparent
   uncertainty on the PGx pathways — the direction that makes a row look better validated than it is.
3. It is applied to `rrr`, where the beta family is already wrong (D7).

No other caller passes a `confidence` literal; the COI branch correctly threads the finding's field.

---

## 5. Is `psa.py`'s uniform default actually reached?

**No — and this changes the flagged finding's severity, though not in the direction that helps.**

`SampledParameter` is constructed in exactly one place, `hfe_psa()` at `econ/psa.py:121–130`, and
**all three** parameters pass `dist="triangular"` explicitly. Every other consumer
(`econ/report_payload.py:106,411`, `tools/coverage_frontier_v4.py:287`,
`tools/coverage_frontier_v5.py:379`, `tests/unit/test_expected_value_and_ledger.py:381,393`) calls
`hfe_psa()`, not the class. `run_psa` is public and accepts arbitrary `SampledParameter`s, so the
default is reachable *by a future caller* — but **no current code path draws a uniform.** The
flagged defect is latent, not live: severity **S2**, not S1.

**But the fix is not to swap uniform for triangular.** TF-6 **VI-9** (p. 838) names uniform and
triangular *together* as the convenient-to-fit but implausible families whose role in PSA should be
questioned, and directs the analyst to favor continuous distributions that portray uncertainty
realistically across the parameter's theoretical range. So:

- `dist: str = "uniform"` is wrong to ship because it makes a VI-9-questioned family the default —
  the least defensible choice is the easiest one. Uniform over a 95% CI also has
  SD = (high−low)/√12 ≈ 0.289·width against the CI's implied 0.255·width: it *widens* the spread
  while *removing* the mode. Not conservative in a useful direction — a different claim.
- The three **live triangular** draws are also in VI-9's questioned set. What is defensible about
  them is the *provenance discipline*, not the family: the source gives a point and a range and no
  SE, and triangular respects all three facts while inventing nothing. Under VI-9 the correct
  remedy is a moment-fitted beta (for `rrr`, bounded 0–1) or gamma (for `complication_cost`,
  `qaly_loss`) — **which requires an SE that is not published for these three parameters.** So
  triangular is the honest interim, and it should be labeled as a deliberate VI-9 departure under
  **VI-7**'s justify-your-departures clause, not left to look like a first choice.

### The harder finding in this file: `hfe_psa`'s refusals are VI-8 violations

`hfe_psa()` refuses to sample three parameters (`psa.py:139–142`) — biochemical penetrance, clinical
penetrance given biochemical expression, and therapeutic phlebotomy cost — because they are
unsourced, pinning biochemical penetrance at 0.25 and clinical penetrance at 1.0 (`psa.py:133–136`).
The docstring is admirably explicit that this is happening, and states that the two penetrances
"actually dominate the result."

That candor is worth keeping. The method is not. TF-6 **VI-8** (p. 838) is unambiguous — the quoted
prohibition at the top of this document — and the only softener TF-6 offers (p. 840: low-leverage
parameters may be left subjective) **cuts against the repo here**, because by the function's own
account these parameters carry the most leverage in the model. VI-8's prescribed remedy is a
conservative, appropriately broad, justified range, not exclusion.

The repo's docstring argues against "inventing a plus-or-minus-20% band around an unsourced point
estimate." That argument is correct about *narrow invented bands* and it has framed a **false
dichotomy**: invent false precision, or pin. TF-6 supplies the third option and requires it — a
deliberately broad elicited range, labeled as such. A pinned parameter is the one option VI-8 rules
out, and pinning contributes exactly zero variance, so `hfe_psa`'s reported interval is narrower
than the evidence supports **and** narrower than its own refusal list implies. The same doctrine is
embedded in `params.py::sampleable()` and `engine.py::run_psa`'s note (§2).

**Footgun, not a bug.** The two triangular sites use **opposite argument orders**, both correctly:

- `econ/psa.py:39` — `random.Random.triangular(low, high, mode)` → `(self.low, self.high, self.point)` ✅
- `econ/value_of_information.py:2617` — `np.random.Generator.triangular(left, mode, right)` → `(low, base, high)` ✅

A reader who checks one against the other will conclude one is broken. Neither is.

---

## 6. Correlation — independence is universal, with one real and one illusory exception

TF-6 **VI-10** (p. 839) is the governing text: correlation among parameters must be considered;
jointly estimated parameters carry direct evidence of it; and independently estimated parameters
carry no such evidence — **but that must not automatically become an assumption of independence.**
VI-10 names two acceptable routes: make a correlation coefficient a parameter in its own right where
an unknown correlation could matter, or re-parameterize so independence is genuinely plausible.

| Engine | Handling |
|---|---|
| #1 `params.py::sample_all` | `{p.key: draw(rng, p) for p in pool}` (`:1263`) — 68 independent marginals. **No covariance matrix, no Cholesky factor, no copula anywhere in the repo.** Neither VI-10 route taken. |
| #2 `psa.py::run_psa` | `{p.name: p.draw(rng) for p in parameters}` (`:92`) — independent. |
| #3 `_finding_nmb` | `p`, `rrr`, `coi` independent within a finding — **see the compliance note below.** |
| #4 `_psa` | **Real exception, and it is correct.** `cost_env` (`:2272`) is drawn once per iteration and multiplies every finding's `c` and `interv` (`:2277–2278`), so costs are positively correlated across findings within a draw. The comment at `:2269–2271` states the rationale. This is the only working correlation structure in the repo. |
| #5 `frontier_psa` | **Illusory exception.** `baseline_draws` is shared across strategies (`:228`) and the comment at `:224–226` calls this "Correlated QALY sampling." It has **no effect**: the CEAC is `argmax_s(λ·qaly_s − cost_s)`, the shared baseline enters every strategy's QALY additively, and `λ·baseline` is a common term that **cancels in the argmax**. `p_optimal`, `most_likely_optimal` and `prob_optimal_at_100k` are all invariant to it. The quantities that *would* matter — correlation between strategy increments, and between cost and effect within a strategy — are sampled independently. |

### Dirichlet: checked against the canonical engine, and it does not apply

Task item 4 names Dirichlet for multinomial transitions, so the canonical engine was read directly
rather than inferred from the legacy module. `econ/engine.py::run_markov` (line **872**; transition
loop **961–971**) does **not** assemble a row of transition probabilities at all. It derives each
exit from a separate hazard:

```
p_die      = 1 - exp(-mx)                        # life table, by age and sex
p_die_sick = 1 - exp(-mx * excess_mortality_rr)
new_sick   = well * (1 - p_die) * inc            # survive first, then fall ill
well       = well * (1 - p_die) * (1 - inc)
```

A Dirichlet is the conjugate distribution for a **jointly estimated** multinomial — counts of
transitions out of one state into k destinations. Here the destinations come from three independent
sources: background mortality from the vendored US life table, incidence `inc`, and
`excess_mortality_rr`. No row is ever jointly estimated, so there is no multinomial to place a
Dirichlet on. This is TF-6 **VI-10**'s reparameterisation route again, correctly taken: the model is
written so that the quantities it samples can plausibly be treated as independent.

Two consequences worth recording:

- **The Dirichlet gap is not live anywhere in GenomeLens.** D15 is about the quarantined legacy
  module only, and C5's conditional stands: if `markov.py` were ever promoted, row-wise Dirichlet
  would need transition counts that do not exist in the repo.
- **Background mortality `mx` is deterministic** — read from the life table, never sampled. Formally
  another VI-8 exclusion, but census life tables carry negligible sampling error relative to every
  other parameter here, and `run_markov` already emits loud warnings when the table is unavailable or
  the horizon overruns it. **Defensible; worth one line of disclosure, not a fix.**

### `p × rrr` is TF-6-compliant — worth stating, because it is the model for the rest

`_finding_nmb` assigns distributions to the baseline event probability `p` and the relative risk
reduction `rrr` independently, then derives the on-treatment quantity as their product
(`value_of_information.py:1281–1282`). VI-10's worked example (p. 838–839) prescribes **exactly**
this: assign distributions to the baseline progression probability and the risk reduction, and
derive the on-treatment probability as their product, because that parameterization makes
independence plausible. This is VI-10's second route, correctly taken. It should not be "fixed."

### The pair the coordinator asked about: cost and utility for the same health state

**Not correlated — and in the module that matters most, they cannot be, because utility has zero
variance.**

- `econ/params.py` holds `utility_healthy` (0.85, beta, 0.78–0.92) and `utility_post_event` (0.70,
  beta, 0.55–0.82) alongside the `coi_*` and `cost_*` parameters for the same states. All are drawn
  from independent marginals in `sample_all`. A severe post-event state is in reality both *more
  expensive* and *lower utility*; independent sampling lets a draw pair a cheap course with a
  miserable one, which shrinks the variance of NMB = λ·ΔQALY + ΔCost relative to the truth. **Direction:
  understated uncertainty** — the failure mode that makes a row look better validated than it is.
  Neither VI-10 route has been taken for this pair.
- `econ/value_of_information.py` is worse in a way that is easy to miss: **`qaly` is never resampled
  on either branch** (D3). `_finding_nmb` unpacks `adr_cost, qaly = c["adr_cost"], c["qaly"]` at
  line 1255 and `p, rrr, qaly = …` at line 1276; the `if rng is not None:` blocks then resample
  `p_adr`/`rrr`/`adr_cost` and `p`/`rrr`/`coi` — **`qaly` appears in neither.** The cost–utility
  correlation question is vacuous there: a constant cannot correlate with anything.

- **The canonical engine gets the utility side right, which makes the VOI module the outlier rather
  than the norm.** `engine.py::run_markov` reads `u_well = ep.value("utility_healthy")` (line
  **951**) and derives `u_sick = max(0, u_well − disutility)` (line **952**). Because `run_psa` and
  `ceac` wrap each iteration in `ep.overridden(ep.sample_all(rng))`, `utility_healthy` **is** sampled
  there — and deriving the sick-state utility from the *same* draw makes the two states' utilities
  perfectly correlated by construction, which is the right structure and is VI-10's reparameterisation
  route a third time. So the fix at F3 is not novel engineering: it is making
  `value_of_information.py` behave the way `engine.py` already does.
  What remains missing even in the canonical engine is the **cost–utility** link: `coi_cost` and
  `disutility` arrive as separate arguments, drawn from independent marginals upstream. B4 therefore
  applies to both engines; D3 applies only to the VOI module.

  This connects directly to the validation goal. With λ = $100,000 and
  NMB = `dqaly·λ + dcost − interv`, and the project's figure that the QALY term is **63.7% of NMB**,
  the VOI PSA samples the 36% and pins the 64%. Every interval it reports — `voi_ci_low`/`voi_ci_high`,
  `prob_cost_effective`, `var_95`, `cvar_95`, the CEAC, and the EVPI built on top — is narrower than
  the evidence supports, by construction. The `_methods()` string at `value_of_information.py:3082–3083`
  describes the PSA as beta on probabilities and gamma on costs: accurate as far as it goes, and
  **silent on utilities being fixed**. No reader will infer from it that the dominant term is
  deterministic. That silence is a CHEERS 2022 **item 20** reporting failure and a TF-6
  *Reporting PSA* (p. 840) failure independent of the sampling defect itself.

### One more correlation consequence: `decision.py::evppi()`

`evppi()` reports EVPPI strictly **per single parameter** (`decision.py:137–168`) over 68
independent marginals. TF-6 (p. 841) notes that because of the likely correlation between individual
parameters in EVPPI, it may be preferable to report values for **groups** of parameters — which are
also the natural unit of future research effort. Per-parameter EVPPI over assumed-independent
marginals is the configuration TF-6 warns about, and the grouped presentation is the recommended
alternative. **S3** (defensible but undocumented) given that the independence assumption upstream is
already flagged as D16.

---

## 7. The same construct sampled twice with different conventions

| Construct | Convention A | Convention B | Conflict |
|---|---|---|---|
| **Relative risk reduction** | `params.py`: `dist="beta"` + MoM from range, then clamped — `statin_rrr_primary`, `dpp_rrr`, `actionable_rrr`, `actionable_rrr_t2d`, `actionable_rrr_alzheimer`, `actionable_rrr_iron_overload`, `max_combined_rrr` | `value_of_information.py:1258/1279`: `_beta(rrr, conc=200 or from string)` — no range, no SE, concentration stipulated | Same quantity, two spreads with no relationship to each other. Neither is on the log-RR scale (D7). |
| **HFE `rrr`** | `psa.py:122–123`: **triangular** over the published `rrr_low`/`rrr_high` with a cited source | `params.py`: `actionable_rrr_iron_overload` = 0.70, **beta**, 0.40–0.90, clamped | **The same intervention effect, sampled two different ways in two modules, with different bounds.** The cleanest instance of the defect. |
| **Cost of illness** | `params.py`: gamma, MoM from range, clamped (up to 38% atom) | `value_of_information.py:1280`: `_gamma(coi, cv=0.4)` from `COI[...]["cost"]`, range never consulted | Two spreads for the same dollar figure. |
| **Cost of WGS / chip** | `params.py`: `cost_wgs`, `cost_chip` gamma + clamp | `frontier.py:212–218`: strategy costs re-stated as literals in the function, `cost_sd = 0.30·cost + 25.0`, **registry not consulted**. The same literal cost list appears a *second* time at `frontier.py:105–111` for the deterministic frontier, so the figures are hardcoded twice in one file. | `frontier_psa` invents SDs for costs the registry already holds with sourced ranges. |
| **WTP threshold λ** | `params.py`: `wtp_per_qaly`, **`dist="fixed"`**, low 50k / high 150k — *deliberately not sampled* | `value_of_information.py:2617`: **`rng.triangular`** over exactly those bounds | The registry declares this construct un-sampleable; one module samples it anyway (D8). Also inconsistent *within* `value_of_information.py`: `_psa()` sweeps λ deterministically (`:2261`, `:2288–2289`), `analyze_evppi()` integrates over it. |
| **Discount rate** | `params.py`: `dist="fixed"`, 0–0.05 scenario bounds | `_tornado()` at `:2323–2324` swings 0.0/0.05 deterministically | **Consistent, and correct.** 2nd Panel: 3% real in the reference case for both costs and health effects, with sensitivity analyses over a reasonable range of rates. No defect. |

---

## 8. Remediation — ranked

### 8A. FREE WINS — can honor an existing `Param.se` / `low` / `high` **today, no new data**

| # | Change | Site | Effect on validation |
|---|---|---|---|
| **F1** | **Drop the post-draw clamp**, or replace it with rejection sampling / an explicitly truncated distribution whose *stated* support is `[low, high]`. Pick one interpretation of `low`/`high` and apply it once. | `params.py:1254, 1256` | Removes the 8.75%-average boundary atom (38% on `cost_wgs`) from every registry PSA — all 19 delegating sites. **Largest single fidelity gain available, and it needs no new datum.** |
| **F2** | Add a `range_kind` field to `Param` (`"ci95" \| "minmax" \| "scenario" \| "plausibility"`) and branch the SE inference on it. The information already exists in each parameter's `note`/`source` prose — it just is not machine-readable. | `params.py:116–119, 1224–1228` | Makes the `/3.92` conversion auditable per parameter instead of a blanket assumption over 66 of 68. Prerequisite for defending any interval, and the concrete form of TF-6 **VI-7**'s justify-your-departures clause. |
| **F3** | **Sample `qaly` in `_finding_nmb`.** COI findings carry a `qaly` field, and registry QALY-loss parameters (`qaly_loss_urologic`, `qaly_loss_iron_overload`, `qaly_loss_celiac`, `qaly_loss_depression`) already carry `low`/`high`. Route the finding's QALY through the registry so it inherits a sourced range. **Needs: mean (have it) + range (have it for the registry keys).** | `value_of_information.py:1255, 1276` | Unpins 63.7% of NMB. **No row's uncertainty statement is defensible until this lands.** |
| **F4** | Make `frontier_psa` read `cost_chip` / `cost_wgs` / `cost_partner_carrier_panel` from the registry instead of hardcoding costs and inventing `cost_sd`. The registry's sourced ranges give a real gamma. | `frontier.py:212–218, 233` | Replaces two invented SDs with sourced ranges and removes a same-construct conflict (§7). |
| **F5** | Sample the comparator's increment with the same SD as the others instead of `np.zeros`. | `frontier.py:241` | Removes a false-confidence asymmetry. Reuses `qaly_sd`; no new datum. |
| **F6** | Stop hardcoding `confidence="high"` on the PGx branch; thread `conf` as the COI branch already does. | `value_of_information.py:1257–1258` | One line. Stops discarding each PGx finding's declared confidence and stops systematically minimizing its interval. |
| **F7** | Sample `p_rx` alongside `p_adr` (both are probabilities in the same `PGX_CEA` dict). | `value_of_information.py:1256–1258` | Completes the PGx branch's probability set per VI-8. |
| **F8** | Set μ = −σ²/2 on the cost-environment lognormal so the multiplier is mean-1. | `value_of_information.py:2272` | Removes a 1.1% upward cost bias; makes the multiplier mean what its comment says. |
| **F9** | Sweep λ in `analyze_evppi` instead of drawing it; report EVPPI at specified thresholds or as a function of them, as `_psa()` already does for the CEAC. | `value_of_information.py:2617` | Pure deletion plus a loop. Brings the module into line with TF-6 p. 841, 2nd Panel Rec. 2, and the registry's own `dist="fixed"`. **Behavior change, not a silent fix** — `analyze_evppi`'s output shape changes. |
| **F10** | Report EVPPI for **groups** of parameters alongside the per-parameter ranking. | `decision.py:137–168` | TF-6 p. 841. Uses existing draws. |
| **F11** | Fix `_finding_nmb`'s signature: annotated `-> tuple[float, float, float]`, returns **4** values (`:1230`, `:1288`). | `value_of_information.py:1230` | Not a sampling defect, but it sits in the function every VOI draw passes through and defeats type checking there. |

### 8B. DEFINITELY WRONG — needs a datum the repo does not have

The instruction here is **not** "leave it pinned until the datum arrives." TF-6 **VI-8** rules
pinning out. It is: **do not fit a narrow distribution**; assign a documented, deliberately broad,
justified range — elicited and labeled — and record the minimum datum that would replace it. This
audit does not supply any such range: choosing one is scheduled work requiring the project's judgment
or an elicitation protocol, and inventing a number here would be the exact error being audited.

| # | Defect | Correct distribution and the moments it needs | Minimum datum required |
|---|---|---|---|
| **B1** | `_CONFIDENCE_CONC` (D5) | beta(α, β) with **α = events, β = non-events** from the source study | For each PGx/COI pathway: the **numerator and denominator** (or mean *and* a reported CI/SE) behind `p_adr` and `p_event`. These exist in the already-cited CEAs (Schackman 2008, Kazi 2014, Deenen 2016) but are **not extracted into the repo**. Interim per VI-8 + VI-7: a justified broad range, labeled a departure. The precedent is already set by `decision_robust` → `None`. |
| **B2** | `_gamma(cv=0.4)` (D6) | gamma with shape = (mean/SE)², scale = SE²/mean — **family already correct** | The **SE or a CI on each cost-of-illness figure**. The `COI` dict holds point costs only. The registry's `coi_*` parameters *do* carry ranges — so routing `_finding_nmb`'s cost through the registry converts this into an 8A free win for those keys. |
| **B3** | **beta on relative risk reduction** (D7) — 7 registry parameters + both VOI branches | lognormal on the RR/HR: μ = log(1−RRR), σ = (log RR_upper − log RR_lower)/3.92; then RRR = 1 − exp(draw). **Support must admit RRR < 0** — the current beta makes harm impossible by construction, removing the downside a decision-maker most needs. TF-6's alternative where relative risks yield out-of-range parameters is the **odds-ratio/logistic** route. | The trial's **RR or HR with its CI on the ratio scale** — not the RRR range. `statin_rrr_primary` and `dpp_rrr` record an `se`, but an SE *on the RRR*, which is a different object: **an SE on a difference cannot be converted to an SE on a log ratio without the arm-level risks.** This is where the repo's data is closest and still insufficient. Minimum datum: the two arm-level event risks, or the ratio-scale CI. |
| **B4** | Absent cost–utility correlation (D16) | a joint distribution: correlated normals via Cholesky on a transformed scale, or a Gaussian copula over the existing beta/gamma marginals | Either route VI-10 permits. **Route 1 needs no new data:** make ρ an explicit model parameter and vary it, reporting the result across a stated range — VI-10's first option, designed for exactly the case where an unknown correlation could matter. Route 2 (reparameterise to plausible independence) is what `p × rrr` already does and may be available for some state pairs. What is **not** available: picking a single ρ and presenting it as the base case. Honest widening is progress; narrowing by assumption is not. |
| **B5** | λ sampled as a parameter (D8) | λ is not a random variable — sweep it | Nothing needed; see F9. Listed here only because it changes published output. |
| **B6** | `hfe_psa`'s three refused parameters (§5) | VI-8 requires them in the analysis with a broad justified range, not pinned — especially since the function states they dominate the result | Sourced intervals for biochemical penetrance, clinical penetrance given biochemical expression, and therapeutic phlebotomy cost. Absent those: an elicited broad range, labeled, per VI-8 + VI-7. **Until then `hfe_psa`'s reported interval should carry the same stipulated-spread marker `analyze_evpi` now carries.** |

### 8C. DEFENSIBLE BUT UNDOCUMENTED

| # | Item | Why defensible | What is missing |
|---|---|---|---|
| **C1** | gamma on `qaly_loss_*` (3 parameters) | These are **QALY losses per case**, not utilities. `qaly_loss_iron_overload` has high = 3.0 — genuinely unbounded above and right-skewed, which is precisely TF-6's gamma-or-lognormal case (p. 838). **Gamma is correct here; this audit recommends against "fixing" it to beta.** Beta belongs on `utility_healthy`/`utility_post_event`, where the registry already uses it. | One sentence in `draw()`'s docstring distinguishing a bounded utility weight from an unbounded QALY loss, so the next reader does not "correct" it. **Scope limit:** this row adjudicates the distributional *family* only. A parallel audit in `docs/evidence/UTILITY-DECREMENTS.md` finds the `qaly_loss_*` **values** are assumption-tier figures carrying derived-tier citations, with no recorded duration or discounting step. Both can be true at once: the right family fitted to a range that is not what it claims to be. Fitting a gamma does not launder the tier. |
| **C2** | `psa.py` triangular on the three HFE parameters | The source gives a point and a range and no SE; triangular respects all three and invents nothing. | It is a **VI-9 departure** and must be labeled as one under VI-7 — a deliberate interim because no SE is published, not a first choice. See §5. |
| **C3** | Shared `cost_env` in `_psa` | Correct and rare: real correlation across findings within a draw, and the only working instance in the repo. | σ = 0.15 is unsourced (B1-class). **Keep the structure, mark the magnitude stipulated.** |
| **C4** | `dist="fixed"` on `wtp_per_qaly`, `discount_rate`, `cycle_correction`, `horizon_years_personal` | All four are conventions or decision inputs, not uncertain quantities. 2nd Panel: 3% real on both costs and health effects in the reference case, with sensitivity over a reasonable range — which `_tornado` does. | Nothing. **This is right**, and D8 is the one module that disobeys it. |
| **C5** | No Dirichlet in `markov.py` (D15) | The module is quarantined — `LEGACY_LY_CAVEAT`, `assert_not_evidence_qualified`, `life_years_evidence_qualified=False`. It backs no claim. | If ever promoted out of legacy, row-wise Dirichlet becomes mandatory. Needs **transition counts** (n per state-cycle), which do not exist in the repo. |
| **C6** | `decision.py::evppi()` per-parameter reporting | Mathematically sound, and the code already fixes the harder bug (shared draws for the conditional and unconditional means, `:152–157`). | Grouped reporting per TF-6 p. 841 — see F10. |

### 8D. MATTER OF TASTE

| # | Item |
|---|---|
| **T1** | Two RNG libraries (`random.Random` vs `numpy.random.Generator`). Both seeded from `DEFAULT_SEED`; determinism holds and is asserted by `test_different_seeds_give_different_results`. Unifying is tidiness, not correctness. |
| **T2** | Opposite `triangular` argument orders (§5). Both correct for their library. A comment at each site would stop a future reader "fixing" the right one. |
| **T3** | `frontier_psa`'s normal on the QALY *increment* (D9, S15). On increments, normal is common practice; on the absolute level (S13) it is not — but at SD 0.04 around 20.0 it never approaches a bound, so the practical effect is nil. |
| **T4** | `psa.py`'s `dist` default. **Changing it to `"triangular"` is not the fix** — VI-9 questions uniform and triangular in the same breath, so that swap would cite TF-6 against itself. The defensible options are to make the field required (no default, forcing an explicit justified choice) or to default to a moment-fitted family and fail loudly when no SE is available. Low urgency: latent, no live caller. |

---

## 9. What this means for the 36-row validation goal

1. **No row whose NMB includes a QALY term has a defensible uncertainty statement today** (F3/D3).
   The VOI PSA pins ~64% of NMB. This is a code change over data the repo already holds for several
   keys — the highest-value item on the list.
2. **Every row routed through engine #1 carries an undisclosed boundary atom** (F1/D1), averaging
   8.75% of draws and reaching 38% on `cost_wgs`. Also a code change, no new data.
3. **The repo's governing doctrine is the deepest problem, and it is not a bug.** `sampleable()`,
   `run_psa`'s note and `hfe_psa`'s refusals all hold that an unsourced parameter should be pinned
   rather than given invented uncertainty. TF-6 **VI-8** forbids exactly this. The repo has framed a
   false dichotomy — invent false precision, or pin — where TF-6 requires a third option: a broad,
   justified, labeled range. Pinning is the single option VI-8 rules out, and it always understates
   uncertainty. Resolving this is a **judgment call for the author**, not a mechanical fix, and it
   gates rows B1 and B6. The two `dist=""` assumption parameters in §2 —
   `bia_annual_offset_per_actionable` and `pgx_value_per_person`, each described in its own note as
   governing whether its output is a net cost or a net benefit — are the live instances: excluded
   from every PSA in the repo while determining the sign of the result they feed.
4. **Rows resting on `_CONFIDENCE_CONC` cannot be validated by a code change** (B1). They need
   numerators and denominators extracted from the already-cited CEAs. Until then the correct
   disclosure is the one `analyze_evpi` already models: report the number, mark the spread
   stipulated, withhold the verdict.
5. **Every row understates uncertainty from independence** (B4/D16). VI-10's first route — ρ as an
   explicit parameter varied over a stated range — needs no new data and is available now.
6. **Three constructs are sampled two or three different ways in different modules** (§7). A row's
   number depends on which module computed it, which is not a property any validated row can have.

---

## Appendix — verification notes

### Concurrency caveat — read this before trusting a line number

`econ/params.py` is **under active concurrent modification** and changed **twice** during this audit
— once in commit **`5a6b91d` "Forward the BIA offset and register the constant it was hiding"**
(+34 lines), and again afterwards (+39/−13). `econ/decision.py` and `econ/markov.py` changed too.
Every change shifted the line numbers inside `draw()`.

**Every line citation in this document was re-verified after the last observed edit** and is correct
as of then. They are volatile by nature. Rather than trusting them, re-derive:

```
grep -n 'betavariate\|gammavariate\|3.92\|out = max(float(param.low)\|out = min(float(param.high)' econ/params.py
```

The **findings** are not volatile. All were re-checked after the final edit and all **stand**:

- `econ/markov.py` still takes **no random draws** — its change only replaced a hardcoded
  `annual_offset_per_actionable` default with a registry lookup. D15 unaffected.
- The **clamp is still present** (`out = max(float(param.low), out)`), so D1 and its measurement
  stand.
- Census unchanged at **74 / 68 sampleable / 2 with a recorded `se` / 2 with no `dist`**; no `dist`
  declaration is orphaned and no unrecognized `dist` string exists. The only census change across
  both edits was the addition of `bia_annual_offset_per_actionable` (§2).

**This document was not committed by this audit.** It was swept into `5a6b91d` by the concurrent
work's staging, so the committed snapshot is **stale** — it predates the corrected line numbers, the
74-parameter census, the `run_markov` Dirichlet check and this note. The working tree is current.

### Measurements

- **Registry census** (74 parameters; 68 sampleable; 2 with a recorded `se`; 2 with no `dist`) and
  the **clamp measurement** (20,000 draws per parameter) were produced by read-only introspection of
  `econ/params.py`. **No `.py` file was modified by this audit** — verified with
  `git diff --name-only -- '*.py'`, whose output contains only files changed by the concurrent work
  described above.
- **`frontier_psa` baseline cancellation** (§6) is algebraic: the CEAC statistic is
  `argmax_s(λ·qaly_s − cost_s)`; a term common to every `qaly_s` cannot change the argmax.
- **`_CONFIDENCE_CONC` SD ladder** (0.0282 / 0.0557 / 0.1206 at mean 0.20) and the
  **`cost_env` mean bias** (1.0110 vs median 1.0003) were measured directly from the live functions.
- **D13 is latent**: the lognormal median/mean bias in `params.py:1249` is real arithmetic, but zero
  registry parameters currently declare `dist="lognormal"`, so nothing reported today is affected.
- **TF-6 and the 2nd Panel were retrieved and read in full.** BCS 2006 was **not** retrieved and is
  cited at chapter level only, through TF-6's reference [14]. CHEERS 2022 item numbering was
  verified but its E&E text was not retrieved, so it is cited only for reporting obligations —
  every substantive "this parameter must be sampled" claim rests on TF-6 **VI-8**, which was read
  verbatim.
