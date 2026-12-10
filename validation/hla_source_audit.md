# HLA source audit and expected-value correction

> **Disclaimer.** For Research Use Only — Not for Clinical Decision-Making. Research-grade software, not clinically validated. Nothing here is medical advice: take any result to a practicing physician or a certified genetic counselor or clinical geneticist before acting on it. Provided as is and used at your own risk; the author accepts no liability for decisions made from these results (see LICENSE Sections 18–19). See [DISCLAIMER.md](../DISCLAIMER.md) and [LICENSE](../LICENSE) Sections 18–20.

<!-- historical-record -->
> **Evidence record**, written 2026-09-23. The code cites it as the source of a value or a rule, so its findings stand; its paths, line numbers, counts and test results describe the program as it was then. For the current program read [`ARCHITECTURE.md`](../ARCHITECTURE.md) and [`docs/reference/PROGRAM_INDEX.md`](../docs/reference/PROGRAM_INDEX.md).

**Date:** 2026-09-23. **Inputs:** published literature (PubMed abstracts)
and synthetic fixtures only. No personal genome, report or run directory was
read.

## Determination

**HLA_EVENT_VALUE_MISAPPLIED = PARTIALLY_CONFIRMED**

- **Confirmed from the code.** `_hla_findings` booked each `HLA_ECONOMICS`
  row to every carrier with no probability that the drug is ever started and
  no reaction risk given that it is. The value was unconditional per carrier.
- **Confirmed from the sources.** None of the three citations states the
  booked figures. Two of the three cited analyses do not exist as cited.
- **Inferred, not confirmed.** The figures look like the consequences of a
  single SJS/TEN event (0.35–0.50 QALY; $35,000–$60,000). No source for them
  was found, so their original estimand cannot be established.

The structure was wrong, so the fix is structural. A defensible per-carrier
value is

    P(drug started) × P(reaction | carrier, started) × (event cost + WTP × QALY loss)
      × effect of avoiding the drug − incremental cost of the alternative

within a declared ancestry stratum. None of those inputs is sourced for an
unselected person, and `_hla_findings` cannot see ancestry. The three rows are
therefore **ACTIONABLE_BUT_UNVALUED**: the clinical guidance is reported, no
figure is published, and the missing inputs are named on each row. No smaller
substitute number was introduced.

## Source-to-code evidence table (§4)

| Row | Cited in code (before) | What the citation resolves to | Decision-relevant economic evidence | Source estimand | Production estimand (before) | Match |
|---|---|---|---|---|---|---|
| HLA-B*58:01 / allopurinol | "Stamp et al. (2016) Intern Med J — HLA-B*58:01 CEA" | Does not exist. Stamp & Barclay 2018, *Rheumatology* (PMID 29272508), is a narrative review. Lee et al. 2012, *Intern Med J* (PMID 21790926), is a 23-patient case series. Neither has economics. | **Jutkowitz 2017** (PMID 27916277): US, lifetime, universal testing vs none before allopurinol initiation; carriers get febuxostat. ICER $64,190/QALY (Asian), $83,450 (African American), $183,720 (White, Hispanic); WTP $109,000. Modeled SJS/TEN per initiator 1/336, 1/735, 1/3,846. Price year and perspective not in the abstract. **Park 2015** (PMID 25047754): Korea, gout with renal insufficiency, 12 months, cost-consequence, −$138 per patient tested, no QALYs. | ICER per patient initiating allopurinol, stratified by ancestry | $45,000 and 0.40 QALY per carrier, unconditional | NO |
| HLA-A*31:01 / carbamazepine | "Plumpton et al. (2015) Epilepsia — screening CEA" | Resolves: Plumpton 2015, *Epilepsia* (PMID 26046144) | UK NHS, epilepsy patients initiating carbamazepine, routine testing (lamotrigine if positive) vs none, lifetime Markov. ICER £12,808/QALY; P(cost-effective at £20,000) 0.80; cutaneous reactions 780 → 700 per 10,000. The ICER is driven by the alternative drug's seizure efficacy. | ICER per patient tested, GBP, UK | $35,000 and 0.35 QALY per carrier, unconditional | NO |
| HLA-B*15:02 / carbamazepine, phenytoin | "Chen et al. (2011) Pharmacogenomics — screening CEA" | Does not exist. Chen et al. 2011 is in *NEJM* (PMID 21428768): a Taiwanese prospective screening cohort (4,877 carbamazepine-naive patients, 7.7% positive, 0 SJS/TEN against about 10 expected). No costs, no QALYs. | **Choi & Mohit 2019** (PMID 31158306): US adults of Asian ancestry with epilepsy, screening (levetiracetam if positive) vs none, lifetime Markov. ICER $27,058/QALY; below $50,000 in 99.69% of probabilistic runs. | ICER per patient screened, Asian ancestry only | $60,000 and 0.50 QALY per carrier, unconditional | NO |
| HLA-B*57:01 / abacavir (in `PGX_ECONOMICS`) | Schackman 2008, *AIDS* (PMID 18784465) | Resolves | US, lifetime, per patient tested: ΔQALY 0.0033, Δcost $110, $36,700/QALY, conditional on a small abacavir–tenofovir price gap | Incremental per patient tested | Tree: p_rx 0.02 × p_adr 0.55 × rrr 0.95 × $20,000 = $209 and 0.0013 QALY per carrier | STRUCTURE YES, PARAMETERS NOT SOURCED |

Jutkowitz 2017 and Choi 2019 are now registered in `econ/external_cea.py`.

## Case classification (§5)

| Pathway | Case | Reason |
|---|---|---|
| B*58:01 / allopurinol | **D**; the correct evidence is Case C | The cited source does not exist. The real US evidence is a comparator-specific ICER per initiator, stratified by ancestry. |
| A*31:01 / carbamazepine | **C** | An ICER per patient tested in UK currency. It cannot become a per-carrier value without its components and a person-level probability of starting carbamazepine. |
| B*15:02 / carbamazepine | **D**; the correct evidence is Case C | The cited source does not exist. The real US evidence applies to Asian ancestry only. |
| B*57:01 / abacavir | **B** | A per-event value conditioned on a probability tree. The structure is correct; the parameters are unsourced (blocker below). |

## Per-pathway determination (§10)

| Pathway | Source estimand | Production estimand (before) | Match | Fix | Headline impact |
|---|---|---|---|---|---|
| B*58:01 | ICER per initiator, stratified | Unconditional $45,000 and 0.40 QALY per carrier | NO | ACTIONABLE_BUT_UNVALUED; value `None`; inputs named | Personal: $0 → $0. Cohort and payer: removed (below). |
| A*31:01 | ICER per tested, UK | Unconditional $35,000 and 0.35 QALY per carrier | NO | Same | Same |
| B*15:02 | ICER per screened, Asian ancestry | Unconditional $60,000 and 0.50 QALY per carrier | NO | Same | Same |
| B*57:01 | Incremental per tested | Tree, per carrier, conditional on unsourced p_rx | STRUCTURE ONLY | None in this change; stays UNRESOLVED (visible, not bookable) | Personal: $0 (VOI already refuses PARAMETERS_UNSOURCED) |

## Synthetic carrier trace (§8)

Synthetic HLA-B*58:01 carrier, traced through genotype → finding → pathway →
benefit id → qualification → booking → headline → payload → HTML.

| Field | Before | After |
|---|---|---|
| HLA_B58_CURATED_VALUE_EXISTS | YES ($45,000, 0.40 QALY) | NO |
| HLA_B58_BOOKABLE | NO | NO |
| HLA_B58_HEADLINE_ELIGIBLE | NO | NO |
| HLA_B58_CURRENT_HEADLINE_CONTRIBUTION | $0 to the personal headline; part of $53,698,000 in modeled payer savings | $0 on every surface |
| Benefit id | display-string fallback | `benefit:hla:HLA-B*58:01:allopurinol` |

## BEFORE / AFTER by surface

Profiles are synthetic: three HLA carriers, a CYP2C19 poor metabolizer, and
both together. The BEFORE column was computed from commit `a88a8d4`.

| Surface | Before (3 HLA carriers) | After |
|---|---|---|
| `findings_with_economics` | B*15:02 $60,000 / 0.50 / NPV $57,248 / ROI 400:1; B*58:01 $45,000 / 0.40 / $42,898 / 300:1; A*31:01 $35,000 / 0.35 / $33,332 / 233.3:1 | All `None`; `valuation_state=actionable_but_unvalued`; `econ_status=econ_missing_parameter` |
| Personal headline `total_net` | $0 | $0 |
| Personal not-monetized ledger | 3 rows, "no second curated figure", indicative cost $150 | 3 rows, clinical action kept, missing inputs named, no cost |
| VOI / pooled | refused ("averaged placeholder") | refused (unchanged) |
| Econ HTML per-finding table | priced | "—" with the badge ACTIONABLE BUT UNVALUED |
| Top high-confidence interventions | B*58:01, A*31:01 and B*15:02 listed first | not shown (no row carries a value) |
| Clinic cohort (100 patients) | $537 average benefit per patient, 157.5:1, 0.8 QALYs | panel not shown; summary reads "not valued" |
| Payer projection (100,000 members) | $53,698,000 modeled savings, $53,357,000 net, 157.5:1, 798 QALYs; legacy note "$425,000,000" | "not valued" panel listing the three declined findings |
| `qualified_economics` | EXPECTED_COST_OFFSET $45,000 / $35,000 / $60,000 and NPV rows, UNRESOLVED | value `None`, typed missing, reason names the inputs |

With the CYP2C19 poor metabolizer added, payer modeled savings fall from
$55,288,000 to $1,590,000, and net from +$51,947,000 to −$1,410,000. Those are
exactly the CYP2C19-only figures, before and after, so adding the HLA carriers
now changes no cohort total. CYP2C19's own figures are audited separately
(§19–§25).

**HLA_HEADLINE_OVERSTATEMENT_FOUND = YES** on the cohort and payer
projections and the top-interventions list. **NO** on the personal headline
and on VOI/pooled, which already refused these rows.

**HLA_HEADLINE_CHANGE:** personal headline $0 → $0; payer modeled savings
$53,698,000 → not valued (HLA-only profile); HLA share removed from mixed
profiles.

## Gates (§91)

| Gate | Result |
|---|---|
| HLA_SOURCE_AUDIT | DONE: 4 of 4 pathways resolved against PubMed |
| HLA_B58_ESTIMAND | per-initiator ICER at source; production per-carrier constant: MISMATCH, fixed |
| HLA_B58_PRESCRIPTION_PROBABILITY_HANDLED | YES: named as missing; no value is booked without it |
| HLA_B58_REACTION_PROBABILITY_HANDLED | YES: named as missing (ancestry-specific) |
| HLA_B58_QALY_EXPECTATION_HANDLED | YES: no QALY is published without the tree |
| HLA_B57_ESTIMAND | per-event on a tree: correct structure |
| HLA_B57_PRESCRIPTION_PROBABILITY_HANDLED | PARTIAL: in the tree, but p_rx 0.02 is an unsourced model default; VOI refuses it |
| HLA_B57_REACTION_PROBABILITY_HANDLED | PARTIAL: 0.55 against PREDICT-1's 47.9% |
| HLA_B57_QALY_EXPECTATION_HANDLED | YES in `PGX_ECONOMICS` (0.123 per averted reaction, derived); the VOI table still carries 0.30 (blocker) |
| HLA_B1502_ESTIMAND | per-screened ICER, Asian ancestry; production per-carrier constant: MISMATCH, fixed |
| HLA_B1502_PRESCRIPTION_PROBABILITY_HANDLED | YES: named as missing |
| HLA_B1502_REACTION_PROBABILITY_HANDLED | YES: named as missing |
| HLA_B1502_QALY_EXPECTATION_HANDLED | YES: no QALY published |
| HLA_HEADLINE_OVERSTATEMENT_FOUND | YES (cohort, payer, top list); NO (personal headline, VOI) |
| HLA_HEADLINE_CHANGE | as above |

## Tests and mutants

`tests/unit/test_hla_actionable_unvalued.py` (16 behavioral tests) and
`tests/unit/test_external_cea.py` (3 added). 16 of 16 mutants were killed.
Each was applied, checked to have landed, and restored byte-for-byte. They
covered:

- restoring a constant
- dropping the reason
- reverting the top-list filter
- removing the not-valued panel
- restoring either zero summary
- removing the qualified-surface branch
- letting the registry loop zero the value
- deregistering the basis
- the badge's case mismatch
- disabling the unvalued flag
- a drug-only benefit id
- the second evaluation overwriting the first
- booking the higher of two readings
- failing open across two evaluations
- dropping an evidence key

Open items are recorded in `validation/open_blockers.md`.
