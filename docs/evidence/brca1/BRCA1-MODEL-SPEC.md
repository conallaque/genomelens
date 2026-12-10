# BRCA1 lifetime archetype — model specification

> **Disclaimer.** For Research Use Only — Not for Clinical Decision-Making. Research-grade software, not clinically validated. Nothing here is medical advice: take any result to a practicing physician or a certified genetic counselor or clinical geneticist before acting on it. Provided as is and used at your own risk; the author accepts no liability for decisions made from these results (see LICENSE Sections 18–19). See [DISCLAIMER.md](../../../DISCLAIMER.md) and [LICENSE](../../../LICENSE) Sections 18–20.

Status: **SPECIFICATION**. No parameter values are entered here yet;
evidence retrieval is in progress and every numeric cell reads
`PENDING` until a source is pinned. Written before implementation
deliberately — the failure mode this guards against is a model whose
decision problem is inferred backwards from whatever code was easiest
to write.

---

## 1. The decision problem

### The question this model does NOT ask

> What is a BRCA1 carrier's cancer risk?

and it does not compare

> BRCA1 carrier versus non-carrier.

Both are epidemiological questions about a genotype. Neither is a
decision problem, and answering either one and attaching a dollar
figure is how a risk estimate gets mistaken for an economic result.
A carrier-versus-non-carrier contrast would value *having the variant*
— which is not an intervention anyone can choose, and whose "benefit"
would be the entire burden of hereditary cancer rather than anything
GenomeLens changes.

### The question it does ask

> For a person who carries a BRCA1 pathogenic variant, what changes in
> health, survival, quality of life and cost because that status is
> **known now** and acted upon, compared with what would otherwise
> have happened to **the same person**?

**Both arms are the same carrier.** The contrast is not genotype; it
is the **timing of information** and the management that follows from
it. That framing has three consequences the model is built around:

1. The comparator is not "no management". It is the management that
   usual care would deliver to this person, including the real
   possibility that their carrier status is discovered later by a
   conventional route — family history, a relative's cascade test, or
   their own cancer diagnosis.
2. Benefit that usual care would have captured anyway, **before the
   relevant event**, is not attributable to earlier genomic
   information. Earlier knowledge earns only what earlier action
   earns.
3. The value is therefore bounded above by the value of the
   management, and usually well below it.

### Formal statement

| Element | Specification |
|---|---|
| **Target population** | Individuals carrying a pathogenic or likely-pathogenic BRCA1 variant, unaffected by breast or ovarian cancer at the index age. Sex eligibility: see §9. |
| **Index age** | Model-specified; synthetic cohorts at ages 20, 30, 40, 50, 60. Person-specific when eventually applied. |
| **Intervention** | BRCA1 carrier status **known at the index age**, followed by guideline-concordant management at realistic uptake and realistic timing. |
| **Comparator** | The management this same person would receive **without** that information at the index age — including later clinical ascertainment by a conventional route, at its observed probability and observed age distribution. |
| **Perspective** | US healthcare sector (payer reference case). Societal perspective is a declared scenario, not the base case. |
| **Time horizon** | Lifetime, to the end of the pinned mortality table. |
| **Cycle length** | Annual. Justification in §5. |
| **Discount rate** | US reference case; `PENDING` confirmation of rate and whether costs and health are discounted alike. Undiscounted ΔLY always reported alongside. |
| **Primary outcomes** | ΔLife-years, ΔQALYs (decomposed), ΔCost, NMB at $50k / $100k / $150k per QALY, with uncertainty. |
| **Secondary/audit outcomes** | Breast cancers avoided, ovarian cancers avoided, cancer deaths avoided, QALY survival vs morbidity vs surgical-harm components, and each cost component. Decompositions only — never summed as separate portfolio value. |

### Information-timing arms

Three states of the world, per the attribution requirement:

| Arm | Meaning |
|---|---|
| `KNOWN_NOW` | Carrier status available at the index age. The intervention. |
| `DISCOVERED_LATER` | Status ascertained by a conventional route at a later age, drawn from the observed distribution. Part of the comparator. |
| `NEVER_DISCOVERED` | Status never ascertained in the person's lifetime. Part of the comparator. |

The comparator is a **mixture** of the latter two, weighted by the
observed probability of eventual clinical ascertainment. Modeling the
comparator as `NEVER_DISCOVERED` alone would credit GenomeLens with
every benefit of BRCA1 management, which is the single largest
overstatement available in this pathway.

---

## 2. Causal chain

Each arrow must carry a source, a status and an uncertainty. If a
material arrow is unsupported, highest-tier numeric validation fails
and the model reports a lower tier rather than a number.

```
BRCA1 pathogenic variant present
  ↓  [A1] earlier recognition than usual care would achieve
management change: surveillance, risk-reducing mastectomy, RRSO
  ↓  [A2] uptake and timing (NOT guideline concordance)
altered age-specific breast / ovarian cancer incidence
  ↓  [A3] incidence reduction, and stage shift under surveillance
altered cancer outcomes
  ↓  [A4] cancer-specific survival by stage
altered mortality, competing with background mortality
  ↓  [A5] validated survival integration
life-years
  ↓  [A6] health-state utilities, incl. surgical harms
QALYs
  ↓  [A7] resource use × unit cost
cost
  ↓  [A8] NMB = WTP × ΔQALY − ΔCost
net monetary benefit
```

Arrow status table: `PENDING` — populated from the evidence
retrieval, with `[A1]` (the attribution arrow) and `[A4]`
(stage-specific survival) expected to be the weakest.

---

## 3. Model type and structural choice

**Type:** `STATE_TRANSITION_MODEL`, cohort, annual cycle, lifetime.

### The structural decision that must be made once, not twice

Two coherent ways to reach mortality:

| | Structure |
|---|---|
| **A — incidence-mediated** | management → cancer incidence ↓ → cancer-specific survival → mortality |
| **B — direct hazard ratio** | management → an estimated all-cause mortality HR → mortality |

**Applying both double-counts the same benefit.** The model implements
**A** as the base case, because each link is separately sourceable and
therefore separately falsifiable, and because a directly estimated
all-cause HR in this literature is drawn from a contrast that may not
be the one this model needs (see §4). **B** is implemented only as a
declared structural alternative for comparison, never added to A.

---

## 4. The mortality hazard ratio — held out pending verification

A BRCA1-specific mortality hazard ratio for risk-reducing mastectomy
versus surveillance is available in the literature. **It is not
entered into this model yet.** Before use, the following must be
established, and the answer may be that it is unusable for this
purpose:

- all-cause versus breast-cancer-specific, with event counts per arm
- comparator in the authors' own words
- how the surgery was handled statistically, and what that does and
  does not fix about immortal-time bias
- healthy-user and selection confounding
- **what causal contrast it actually represents**

The decisive concern: a hazard ratio estimated among women **already
known to be carriers and already under specialist follow-up**
describes *surgery versus surveillance*, not *informed versus
uninformed management*. If that is what it is, it is admissible as
arrow `[A3]`/`[A4]` evidence inside Structure A, and **not** admissible
as a genomic-information effect in Structure B.

---

## 5. States

Smallest structure capable of answering the question. Every state must
earn its place with a causal or economic role; states added for
apparent sophistication are a cost, not a feature.

| State | Role | Absorbing |
|---|---|---|
| `CANCER_FREE` | Start state; at risk of both cancers | no |
| `POST_RRM` | Breast risk reduced; post-surgical utility and one-off cost | no |
| `POST_RRSO` | Ovarian risk reduced; surgical menopause utility | no |
| `POST_BOTH` | Both procedures | no |
| `BREAST_CANCER` | Incident breast cancer; treatment cost and disutility | no |
| `POST_BREAST_CANCER` | Survivorship; follow-up cost, residual disutility | no |
| `OVARIAN_CANCER` | Incident ovarian cancer | no |
| `POST_OVARIAN_CANCER` | Survivorship | no |
| `DEATH` | All causes, competing | **yes** |

**Stage representation:** deferred pending evidence. Stage is included
**only if** both conditions hold — surveillance materially shifts the
stage distribution, **and** stage materially changes mortality, cost
or utility. If stage-specific survival cannot be sourced, the model
uses an unstaged cancer state rather than fabricating stage precision.
That is a parsimony decision, not a shortcut.

**Multiple primaries:** contralateral and sequential second primaries
are a real feature of this disease. Represented only if evidence
supports the transition and it materially changes the result.

**Annual cycle** is chosen because the penetrance evidence is
published in age bands of a year or more, and a cycle shorter than the
evidence's resolution would imply precision the inputs do not carry.
Cycle-length sensitivity will be tested.

---

## 6. Competing risks

A carrier can develop breast cancer, ovarian cancer, both
sequentially, or die of another cause first. These are **not**
independent lifetime percentages. Requirements:

- cause-specific hazards composed on the hazard scale, never by adding
  annual probabilities
- background all-cause mortality from the validated lifetime path
  only: `MortalityDataPolicy.PRODUCTION`,
  `CycleCorrection.TRAPEZOIDAL_LIFE_TABLE`. `LEGACY_DARTH` is
  forbidden to this model.
- **background mortality is all-cause**, so layering cancer mortality
  on top risks double-counting the cancer deaths already inside it.
  The composition must be stated explicitly and tested.
- state occupancy sums to 1 every cycle; no negative occupancy; death
  absorbing and mutation-tested.

---

## 7. Management strategies

| Strategy | Age dependence | Uptake |
|---|---|---|
| Enhanced surveillance: MRI + mammography | guideline start age `PENDING` | adherence `PENDING` |
| Risk-reducing mastectomy | age distribution `PENDING` | measured uptake `PENDING` |
| Risk-reducing salpingo-oophorectomy | age distribution `PENDING` | measured uptake `PENDING` |

**Uptake is not 100% and a guideline recommendation is not an uptake
rate.** Measured real-world uptake is required; a recommendation
substituted for an uptake rate would inflate every downstream benefit
proportionally.

Residual risk after each procedure is modeled as **non-zero unless
evidence supports elimination**.

---

## 8. Harms

Risk-reducing surgery is not free health. Included where material and
evidence-supported only:

- perioperative mortality and surgical complications
- temporary post-surgical disutility, applied **for its stated
  duration**, never lifetime
- chronic post-surgical quality-of-life effects, represented
  separately from temporary recovery
- surgical-menopause consequences after RRSO

Small unsupported harm parameters added for the appearance of
completeness are excluded; they would be invented precision pointing
in a conservative direction, which is still invented.

---

## 9. Sex eligibility

**Decision: female-only for this archetype**, typed as an eligibility
condition rather than an implicit assumption. Male BRCA1 carriers face
a materially different risk profile and management pathway; silently
applying a female breast/ovarian model to a male carrier would be a
category error. Male carriers are out of scope and must be refused by
type, not merely undocumented.

---

## 10. Identity and aggregation

Every emitted result carries `intervention_id`,
`clinical_outcome_id` and `economic_pathway_id`. The lifetime
aggregator rejects a result missing any of them — no bypass.

Component outcome identities, where components are reported:
`BREAST_CANCER_PREVENTION`, `OVARIAN_CANCER_PREVENTION`,
`BREAST_CANCER_MORTALITY`, `OVARIAN_CANCER_MORTALITY`. These are
**decompositions of one result**, not separate values to sum: mortality
benefit is already downstream of prevention in the NMB.

This pathway's value is reported alone. It is **not** added to any
other pathway's value — the whole-person aggregator is not validated.

---

## 11. Validation plan

| Layer | Check |
|---|---|
| Internal | zero intervention effect → zero benefit; identical arms → ΔLY = ΔQALY = ΔCost = 0; zero cancer mortality → no mortality-derived ΔLY; utility change → ΔLY unchanged; cost change → ΔLY and ΔQALY unchanged; WTP change → only NMB moves |
| Conservation | state probabilities sum to 1 each cycle; death absorbing; no transition out of death |
| Calibration | the usual-care arm must reproduce its own input age-specific cancer incidence. Calibration targets observable epidemiology only, never a desired economic result |
| Extreme values | penetrance 0 and 1; effect 0 and 1; cost 0; utility 0 and 1; index age near horizon |
| External clinical | predicted incidence, cancer deaths and survival against a published cohort |
| External economic | ΔQALY, ΔCost and ICER direction against a published BRCA decision model, differences explained rather than forced to agree |
| Hostile review | independent clinical, HEOR and biostatistical reviewers, each told to assume the model is wrong |

---

## 12. Known limitations, stated in advance

1. **Age-banded BRCA1 penetrance is paywalled** in its primary source.
   If no accessible equivalent is found, this alone caps the archetype
   below `VALIDATED_NUMERIC`. Deriving age bands from a lifetime figure
   would assume a constant hazard, which the source's own description
   of the incidence pattern contradicts.
2. Stage-specific cancer survival may be unobtainable without
   credentialed registry access.
3. The RRSO mortality effect in the literature pools BRCA1 with BRCA2
   and derives from a single cohort lineage, so it may not be
   separable to BRCA1.
4. Available utilities are time-trade-off vignettes rather than
   measurements in patients occupying the state.
5. US cost evidence is materially out of date and will require
   rebasing, with the price year stated.
6. **The attribution arrow `[A1]` is the model's weakest link and its
   most important one.** A family history strong enough to prompt
   testing may already confer enhanced-surveillance eligibility
   without any genetic result.

---

## 13. Anticipated terminal status

`VALIDATED_SCENARIO` is the expected and acceptable outcome if the
penetrance source or another material parameter remains unresolved.
The archetype's purpose is to prove the architecture can execute the
full chain **and refuse the top tier when the evidence does not reach
it** — not to produce a large number.
