# Screening and prevention — economic opportunity scan

> **Disclaimer.** For Research Use Only — Not for Clinical Decision-Making. Research-grade software, not clinically validated. Nothing here is medical advice: take any result to a practicing physician or a certified genetic counselor or clinical geneticist before acting on it. Provided as is and used at your own risk; the author accepts no liability for decisions made from these results (see LICENSE Sections 18–19). See [DISCLAIMER.md](../../../DISCLAIMER.md) and [LICENSE](../../../LICENSE) Sections 18–20.

Read-only forensic scan. Counts below were obtained by executing the
registries, not by quoting a document. Where the scan contradicts the
brief it was given, the contradiction is stated first.

## Three premises corrected

1. **The engine is on ACMG SF v3.3 (84 genes), not v3.2 (81).**
   `econ/research/acmg_secondary_findings.py` sets `VERSION = "3.3"`;
   it gives `GENE_COUNT_V32 = 81`, `GENE_COUNT_V33 = 84`.
   Verified by execution.
2. **Hereditary hemochromatosis phlebotomy and FH cascade already
   exist.** Neither is a gap.
3. **The engine does NOT uniformly decline to value PRS.** It declines
   in one module and prices it in another. See §4.

---

## 1. The anchors: ten genes, three cost-of-illness keys

`len(GENE_ANCHORS) == 10`, verified by execution. All ten are on v3.3.
They resolve to **three** distinct anchors, not ten.

| Genes | `coi_key` | COI param | Penetrance source |
|---|---|---|---|
| BRCA1, BRCA2, PALB2 | BreastOvarian | `coi_breast_ovarian` `econ/parameters/params.py` $150k [60k, 300k] | PALB2 from Antoniou 2014 — **family-ascertained** |
| MLH1, MSH2, MSH6, PMS2 | Colorectal | `coi_colorectal` `econ/parameters/params.py` $120k [50k, 250k] | PLSD 2020 — prospective but **surveilled** cohort |
| LDLR, APOB, PCSK9 | CAD | `coi_mace` `econ/parameters/params.py` $85k [40k, 150k] | **All three UNSOURCED** (`econ/parameters/gene_anchors.py` (`GENE_ANCHORS`)) |

### The interval finding, which is the most consequential

Every registry COI and QALY parameter carries `low`/`high`
(`econ/parameters/params.py`). **`GENE_ANCHORS` has no interval field of
any kind** — `grep "low=\|high="` over `econ/gene_anchors.py` returns
nothing.

So penetrance and RRR — the two multipliers that dominate a carrier's
expected value — enter as bare point estimates, and because only
registry parameters feed the tornado, **they never appear in the
sensitivity analysis at all.** This is the standing mandate "do not let
a point estimate hide its interval", violated at the two most
influential inputs in the model.

Secondary: `analyze_penetrance_posterior`
(`econ/voi/value_of_information.py`) applies
`ascertainment_inflation: float = 2.0` as a hard-coded default. Begg
2002 / Gabai-Kapara 2014 are cited for the *direction* of ascertainment
bias; the scan could not establish that either sources the **value
2.0**, and no interval travels with it. Every corrected penetrance in
the model passes through this constant.

---

## 2. ACMG coverage gap, counted by execution

| | Count | Share of 84 |
|---|---|---|
| Priced (`GENE_ANCHORS`) | **10** | 11.9% |
| Explicitly refused with a stated reason (`NOT_VALUED_GENES`) | **8** | 9.5% |
| Any economic disposition at all | 18 | 21.4% |
| **No economic entry whatsoever** | **66** | **78.6%** |

The 66 split into two materially different failures:

- **29 genes are detected but silently unpriced.** They are in
  `_ACMG_SF_INHERITANCE` (`risk/clinical_variants.py`), so a
  P/LP hit is found and reported — but `_clinical_variant_findings`
  does `if anchor is None: continue`
  (`econ/totals/health_economics.py` (`_clinical_variant_findings`)), producing neither a figure
  nor a refusal record. APC, ATP7B, BMPR1A, COL3A1, DSP, FBN1, GLA,
  LMNA, MUTYH, NF2, OTC, PKP2, PTEN, RYR1, RYR2, SDHB, SDHD, SMAD4,
  STK11, TGFBR1, TGFBR2, TNNI3, TNNT2, TPM1, TSC1, TSC2, TTR, VHL, WT1.

  This is exactly the defect `econ/qualification/finding_routing.py` (module docstring) names:
  *"an absence looks identical whether the finding was weighed and
  deliberately left unpriced or simply forgotten."* The eight in
  `NOT_VALUED_GENES` are weighed; these 29 are forgotten.
- **37 genes are not in the inheritance map either** — not detected,
  not priced, not refused.

**Reverse direction:** **CDH1 and EPCAM** are in
`_ACMG_SF_INHERITANCE` (`risk/clinical_variants.py`) but are
**not on ACMG SF v3.3**. They are reported under an authority that does
not cover them.

**Stale citation:** `coi_pathogenic_generic`
(`econ/parameters/params.py` (parameter `coi_pathogenic_generic`)) — the fallback anchor for any ACMG gene not
individually costed — cites *ACMG SF v3.2, PMID 37347242*, which
`econ/research/acmg_secondary_findings.py` (`SUPERSEDED_CITATION`) itself records as
`SUPERSEDED_CITATION`.

---

## 3. Cascade testing is implemented twice, and the two contradict

`econ/pathways/reproductive/cascade_value.py` (module docstring) states the rule: *"'Assume 3 first-degree
relatives' is an invented family size, and the brief forbids it."* It
keeps `expected_reachable_relatives = None`, `cascade_uptake =
UNSOURCED`, `probability_actionable_if_carrier = UNSOURCED`,
and raises if the beneficiary is the sequenced individual
(`CascadePathway.__post_init__`).

`econ/voi/value_of_information.py` (`analyze_value_of_information`) does precisely what that
module forbids:

- `analyze_value_of_information` — `_n_relatives = 3  # first-degree relatives assumed`
- `analyze_value_of_information` — `_p_relative = 0.5`
- no `cascade_uptake` term and no `P(actionable | carrier)` term — two
  of the five links silently set to 1.0
- it multiplies **individual-arm NMB** (`analyze_value_of_information`), so
  relative-accruing benefit is computed from the proband's own value

**The work here is deletion or reconciliation, not addition.**

---

## 4. The PRS refusal is correct and is not enforced

`econ/qualification/finding_routing.py` (module docstring) and `ROUTES` route `prs:cad` to
scenario-only, gated on
`p_management_changes_because_of_genomic_information` (`P_MANAGEMENT_CHANGES`), on
the reasoning that without it *"the model prices statins in general
rather than the incremental value of knowing the genome."* **That
refusal is right.**

But `_prs_findings` (`econ/totals/health_economics.py`) reads
`PRS_ECONOMICS` (14 entries) and emits `_econ_record(...)`
with **no** `econ_status`, **no** `not_valued_reason`, and **no**
`declared_coi_key`. The registry loop in `analyze_health_economics` checks those three
fields in order, finds none, and falls through to
`coi_key_for_finding`, where `_COI_ROUTES` matches
the display text and anchors it to CAD/T2D. The engine's own
`double_counting.LEDGER:84-87` confirms the outcome:
`prs:coronary_artery_disease` carries $250,000 and 1.50 QALYs.

**The engine states a refusal in the routing module and prices the
thing anyway in the economics module.**

---

## 5. `_COI_ROUTES` routes genes that `NOT_VALUED_GENES` refuses

`econ/totals/health_economics.py` (`_COI_ROUTES`) routes
`scn5a/kcnq1/kcnh2/myh7/mybpc3 → CAD`; `_COI_ROUTES` routes
`tp53/ret/rb1 → Pathogenic`. These contradict
`econ/parameters/gene_anchors.py` (`NOT_VALUED_GENES`) verbatim — *"`coi_mace` is
atherosclerotic and is a different disease"*.

The ClinVar path is safe (`_clinical_variant_findings` `continue`s on `anchor is None`).
**Not established:** whether any other producer emits those gene names
as display text into the registry loop, where `_COI_ROUTES` would
re-anchor them. That is the same failure mode documented in `analyze_health_economics`
for cystic fibrosis. Needs verification.

---

## 6. Ranked candidates — ZERO are READY

The scan declined to promote any candidate to READY to fill the
template. Every genuinely-new candidate requires a new COI anchor with
a sourced US cost, a sourced decrement, and published intervals on
both, and no verified in-repo citation exists for any of them.

Discriminating test, from `EconomicIdentity.credit_key =
(intervention_id, clinical_outcome_id)`
(`econ/qualification/double_counting.py`): a candidate is **additional** only
if it needs a **new `coi_key`**.

| # | Candidate | Genes unlocked | New `coi_key`? | Countervailing harm that must be modeled |
|---|---|---|---|---|
| 1 | Inherited cardiomyopathy anchor | ~22 | Yes | ICD implantation morbidity + inappropriate shocks; lifelong activity restriction; surveillance in never-expressing carriers. TTN truncating penetrance is low in population-ascertained cohorts |
| 2 | Inherited arrhythmia / SCD anchor | ~9 | Yes | As above, plus beta-blocker side effects and driving/occupational restriction |
| 3 | Malignant hyperthermia (RYR1, CACNA1S) | 2 | Yes | Small — TIVA is near cost-neutral. Real harms are anesthetic-record burden and over-reporting RYR1 myopathy variants |
| 4 | Heritable thoracic aortic disease | 6 | Yes | **Elective root-replacement operative mortality and mechanical-valve anticoagulation** — large, must be netted not appended |
| 5 | Vascular EDS (COL3A1) | 1 | shares #4 | Surgery is harmful here, not protective; benefit is partly *avoided* intervention |
| 6 | HHT pulmonary-AVM screening | 2 | Yes | Embolization complications; contrast/radiation; recanalization |
| 7 | HNF1A MODY3 | 1 | probably | Sulfonylurea hypoglycemia. ACMG rejected GCK this cycle for *"lack of phenotype severity, no recommended treatment"* — do not generalize |
| 8 | Hereditary ATTR amyloidosis (TTR) | 1 | Yes | Therapy cost so high the pathway may be **value-negative**. Registering it would likely *lower* headline value — a feature |
| 9 | APC / FAP colectomy | 1 | **No** — reuses `coi_colorectal` | Post-colectomy bowel function, pouchitis, desmoids, stoma risk. Must be incremental against Lynch-style surveillance, not against no screening |
| 10 | Fabry / GLA | 1 | Yes | **NOT_SUPPORTABLE as framed** — incidentally-found late-onset variants have far lower penetrance than classically-ascertained cohorts; ERT plausibly net-harmful on cost |
| 11 | Wilson / ATP7B | 1 | No | Already routed to `Pathogenic`; a dedicated anchor would collide |
| 12 | PRS screening-interval modification | — | No | **Already collides**: `econ/qualification/double_counting.py` (`LEDGER`) shows `prs:cad` vs `monogenic:LDLR/APOB/PCSK9` on `(LIPID_LOWERING, ATHEROSCLEROTIC_EVENT)`, and `prs:breast_cancer` vs `monogenic:PALB2` on `(ENHANCED_SCREENING, BREAST_CANCER)` |

**Flagged as the same colon / the same breast / the same heart:**
MLH1/MSH2/MSH6/PMS2 = one opportunity, not four (already priced).
LDLR/APOB/PCSK9 = one (already priced). BRCA1/BRCA2/PALB2 = one
(already priced). APC and biallelic MUTYH = the same colon as Lynch at
the COI level; only the intervention differs.
SDHx/MAX/TMEM127/MEN1/VHL/RET = one missing endocrine-neoplasia anchor,
not eight opportunities. Candidates 1 and 2 may be one anchor, not two —
that is itself a parameter question.

---

## 7. Checked and found NOT supportable

| Checked | Verdict | Reason |
|---|---|---|
| HFE phlebotomy as a new pathway | Already present | `econ/hfe_iron_pathways.py`; `coi_iron_overload` `econ/parameters/params.py`; routed `econ/totals/health_economics.py` (`_COI_ROUTES`). Correctly scenario-only. The gap is **one named parameter** — P(raised ferritin AND transferrin saturation \| C282Y/C282Y), separable from clinical penetrance — which is the most tractable parameter gap in the repo |
| FH cascade as a new pathway | Already present | `econ/parameters/gene_anchors.py` (`GENE_ANCHORS`). The real defect is that all three penetrances are UNSOURCED on an already-priced anchor |
| Cascade testing in relatives | Present twice, contradictorily | See §3. Fix, don't extend |
| PRS for screening-interval modification | Refusal correct, enforcement missing | See §4. Adding this would compound an existing double-count |
| Reproductive carrier screening beyond what exists | Not new | `econ/reproductive_canonical.py` already consolidated three overlapping tables |
| MEN1, VHL, SDHB/C/D, SDHAF2, MAX, TMEM127 | Foreclosed | `econ/parameters/gene_anchors.py` (`NOT_VALUED_GENES`) already declined RET for want of an endocrine-neoplasia anchor |
| PTEN, STK11, SMAD4, BMPR1A, WT1, TSC1/2, NF2 | Foreclosed | Multi-site syndromes; `econ/parameters/gene_anchors.py` (`NOT_VALUED_GENES`) states why choosing the larger of two single-site anchors is the failure the withholding prevents |
| MUTYH monoallelic | Not an economic finding | `RECESSIVE_REQUIRES_TWO_VARIANTS = True` (`econ/research/acmg_secondary_findings.py`); monoallelic is reproductive and already covered |
| ABCD1, CYP27A1, PLN (new in v3.3) | Not assessable yet | No US economic evidence established. ABCD1 carries an inverted X-linked reporting rule (`CONSTRAINTS`) |
| Population founder-variant screening | Genuinely absent, out of frame | A founder-screening arm values a *program*, not this person's genome — it belongs in a population arm with its own beneficiary |
| CDH1, EPCAM | Not opportunities — defects | See §2 |

**Two claims explicitly not established:** (1) whether any producer
other than `_clinical_variant_findings` emits refused gene names as
display text into the registry loop; (2) a primary-record PMID for any
candidate-gene US cost-effectiveness analysis above. Both need
verification before anything here is registered.
