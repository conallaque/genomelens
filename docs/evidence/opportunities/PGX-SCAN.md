# Pharmacogenomics — economic opportunity scan

> **Disclaimer.** For Research Use Only — Not for Clinical Decision-Making. Research-grade software, not clinically validated. Nothing here is medical advice: take any result to a practicing physician or a certified genetic counselor or clinical geneticist before acting on it. Provided as is and used at your own risk; the author accepts no liability for decisions made from these results (see LICENSE Sections 18–19). See [DISCLAIMER.md](../../../DISCLAIMER.md) and [LICENSE](../../../LICENSE) Sections 18–20.

## The bar, traced from code: zero candidates can be READY

`may_promote` (`econ/audit/comparator_admissibility.py`) requires
`DIRECTLY_COMPARABLE` or `COMPARABLE_AFTER_REBASING`. Tracing
`classify()` over all **seven** registered arms:

| Arm | Result |
|---|---|
| `clopidogrel_vha` in `CHECKS` | `DIFFERENT_POPULATION` |
| `thiopurine_topic` in `CHECKS` | `NULL_RESULT` |
| `tricyclic_pgx_trial` in `CHECKS` | `NULL_RESULT` |
| `abacavir_schackman` in `CHECKS` | `NOT_COMPARABLE` |
| `allopurinol_park` in `CHECKS` | `NOT_COMPARABLE` |
| `carbamazepine_plumpton` in `CHECKS` | `DIFFERENT_POPULATION` |
| `heterozygous_fh_kazi` in `CHECKS` | `DIFFERENT_COMPARATOR` |

**Zero pass. `may_promote_strongest` is empty.** Any candidate
classified READY would have to clear a bar that nothing currently
shipping clears — so the READY column below is empty, deliberately.

## Four independent valuation routes

A pair can be "in the engine" on one route and invisible on another.

| Route | Entry | Gate |
|---|---|---|
| **R1** curated finding | `econ/totals/health_economics.py` `_pgx_findings`, wired `analyze_health_economics` | `PGX_ECONOMICS.get(gene)` |
| **R2** HLA finding | `econ/totals/health_economics.py` `_hla_findings`, wired `analyze_health_economics` | `HLA_ECONOMICS.get(allele)` |
| **R3** parametric NMB | `econ/voi/value_of_information.py` (`_finding_nmb`) | `PGX_CEA.get(key)` falling back to `PGX_CEA["PGx-generic"]` |
| **R4** gateway pathway | `econ/pathways/pgx/pgx_pathways.py` (`spec_for`) over `DRUG_GENE_PATHWAYS` | `PGX_CAPABILITY` in `spec_for` |

Genotype supply for R1 is `pipeline/stages/wellness.py` (`run`), populated only from
`pgx/core.py` (`GENES`) — **exactly ten genes**.

**13 pairs currently yield a dollar figure:** CYP2C19/clopidogrel,
CYP2C9+VKORC1/warfarin (one decision, two genes), CYP2D6/codeine+TCA
(**LUMPED**), CYP3A5/tacrolimus, TPMT+NUDT15/thiopurines (shared key,
deliberate), SLCO1B1/simvastatin, UGT1A1/irinotecan,
HLA-B\*57:01/abacavir, HLA-B\*58:01/allopurinol,
HLA-A\*31:01/carbamazepine, HLA-B\*15:02/carbamazepine-phenytoin. The
last three have **no `DECISION_IDENTITY` entry**.

## The sharpest finding: HLA-B*58:01 violates the rule the engine enforces against PRS

`econ/totals/health_economics.py` (`HLA_ECONOMICS`) prices this at a flat
`outcome_value: 45_000`, `prevalence: 0.05`, cited to a **New Zealand**
analysis. The US analysis — Jutkowitz, Dubreuil, Lu, Kuntz, Choi,
*Semin Arthritis Rheum* 2017;46(5):594-600, **PMID 27916277** — reports
ICER **$64,190 Asian / $83,450 African American / $183,720 Caucasian &
Hispanic** against a $109,000 threshold, driven by carrier prevalence
(0.7% → 7.4%) and SJS/TEN risk (1/3846 → 1/336).

**The current row charges every genome the same $45,000 with no stratum
gate.** That is the identical defect the engine already refuses
elsewhere: `econ/voi/value_of_information.py` (`NOT_VALUED`) declines to price CAD-PRS
because *"This engine applies a finding to whoever owns the genome with
no stratum gate, so the figure would be charged to everyone."*

> The rule is enforced against polygenic risk and violated in
> `HLA_ECONOMICS`. **The deliverable here is a withdrawal-or-gate
> decision, not a new dollar.**

## DPYD: a four-route asymmetry

*(The user has deferred DPYD work; recorded, not proposed.)*

| Artifact | Status |
|---|---|
| `DrugGenePathway` | present `econ/pathways/pgx/pgx_pathways.py` (`DRUG_GENE_PATHWAYS`) |
| `PGX_CEA` parameters | present `econ/voi/value_of_information.py` |
| `PGX_CONDITION` mapping | present `econ/totals/health_economics.py` |
| `PgxGeneCapability` | present `pgx/state.py` (`PGX_CAPABILITY`) |
| Allele module `pgx/dpyd.py` | present |
| **`PGX_ECONOMICS` entry** | **absent** — R1 `continue`s in `_pgx_findings` |
| **`pgx/core.py GENES` entry** | **absent** |
| **Production importer of `pgx/dpyd.py`** | **none** |

Evidence exists and is strong — Brooks GA et al., *Clin Colorectal
Cancer* 2022;21(3):e189-e195, **PMID 35668003**: +$78, +0.0038 QALY,
**ICER $20,506/QALY**, PSA 96.2% preferred at $50k. Corroborating:
Chiddarwar T et al., *Breast Cancer Res Treat* 2026;217(1):2,
**PMID 41902937**: **ICER $12,916/QALY**, 99% CE at $100k.

**But it is structurally blocked.** Brooks models **four** variants
including `c.1129-5923C>G (HapB3)`. `pgx/state.py` (`PGX_CAPABILITY`) declares
HapB3 (`rs56038477`) unidentifiable, and a test asserts the activity
score is refused outright if an unverified allele would contribute. An
ICER whose intervention detects four variants cannot certify one that
detects three — and HapB3 is the commonest of the four in European
populations, so the direction is known: transporting it unadjusted
would **overstate** reachable benefit.

Also load-bearing: Brooks's one-way sensitivity puts the
threshold-crossing assay cost at **$286**. The engine's declared
`intervention_cost_pgx` is **$100** (`econ/pathways/pgx/pgx_pathways.py` (`DRUG_GENE_PATHWAYS`)) — a
favorable assumption that must be stated, not buried.

## A precondition defect that would manufacture collisions

`SECONDARY_BENEFIT_IDS` (`econ/pathways/pgx/pgx_pathways.py`) is **gene**-keyed,
and `_canonical_pgx_benefit_id` (`econ/totals/health_economics.py`)
matches on gene and returns the first pathway found. A second decision
for an already-mapped gene is silently assigned the first decision's
benefit id:

- CYP2C19 / voriconazole → booked as **clopidogrel**
- CYP2C9 / phenytoin or NSAIDs → booked as **warfarin**
- CYP2D6 / tamoxifen, ondansetron → booked as **codeine/antidepressants**

Not a `DECISION_IDENTITY` collision — an id-assignment defect that would
*create* one. A precondition for several candidates, not an objection
to them.

## Candidates, ranked by defensibility

CPIC levels from the live API, fetched 2026-09-15 (96 Level A pairs).
Local `cpic_data/` is **not** a level source — it is 217 PharmGKB
guideline annotations across ten bodies with no CPIC level field.

| # | Candidate | Class | New `credit_key`? |
|---|---|---|---|
| 1 | **HLA-B\*58:01 ancestry stratification** | NEEDS_PARAMETER_WORK — a **defect repair**, not new credit | No |
| 2 | **DPYD — complete the half-built pathway** | NEEDS_PARAMETER_WORK, structurally blocked | Yes — declared and unreachable |
| 3 | **Split the LUMPED CYP2D6 identity** | NEEDS_PARAMETER_WORK | Splits one key into two |
| 4 | CYP2C19 / voriconazole | NEEDS_PARAMETER_WORK — BIA and cost-consequence only, **no US cost-per-QALY** | Yes |
| 5 | CYP2C9 + HLA-B\*15:02 / phenytoin | NEEDS_PARAMETER_WORK | Partly |
| 6 | UGT1A1 / atazanavir | NEEDS_PARAMETER_WORK | Yes |
| 7 | CYP2D6 / tamoxifen | **NOT_SUPPORTABLE** — non-US CEAs only; CYP2D6 needs copy number this pipeline cannot measure | blocked |
| 8 | RYR1 / CACNA1S malignant hyperthermia | **NOT_SUPPORTABLE** — searched, **no US CEA found** | would be new |
| 9 | G6PD / oxidant drugs | **NOT_SUPPORTABLE on identity** | would be new |
| 10 | Panel-level preemptive PGx (**PMID 33041335**) | **NOT_SUPPORTABLE as new credit** | **No — collides with three existing keys** |

**Panel-level PGx is not a new credit.** Its panel is
CYP2C19–clopidogrel, CYP2C9/VKORC1–warfarin, SLCO1B1–statins —
precisely the keys at `econ/pathways/pgx/pgx_pathways.py` (`DECISION_IDENTITY`). Booking a panel
NMB alongside the three per-pair NMBs triple-counts. It is also
**denominator-mismatched**: per patient *tested* vs per person *facing
the prescribing decision* (`econ/pathways/pgx/pgx_pathways.py` (module docstring)). The two differ by
the reciprocal of actionable-phenotype frequency.

## Countervailing harms that must be co-modeled

| Candidate | Harm |
|---|---|
| HLA-B\*58:01 | **Febuxostat's CV mortality signal** (CARES; FDA boxed warning). Substituting is not a costless swap. Plus false-positive testing cost where the ICER exceeds threshold |
| DPYD | **Underdosing** — reduced efficacy in curative-intent adjuvant treatment. Brooks's 5-year Markov captures survival, which is why +0.0038 QALY is so small: the harm is already inside the point estimate, and lifting the cost saving without the survival decrement would **invert** the result. Plus residual toxicity in undetected HapB3 carriers given false reassurance |
| CYP2D6 codeine arm | Under-analgesia in PMs — and UM, the phenotype that drives morphine toxicity, **cannot be called at all** (`pgx/state.py` (`PGX_CAPABILITY`): duplication-driven, copy number unavailable) |
| CYP2C19 / voriconazole | Hepato/neurotoxicity from escalation in normal metabolizers; breakthrough fungal infection from under-dosing |

## Refusals, with reasons

**G6PD — refuse on identity, not evidence.** The clearest refusal in
the scan, sourced entirely from the codebase:
`core/genome_phenotype.py` declares `G6PD_ENZYME`
`supported=False` because no biomarker substitute exists and *"the
brief forbids inventing a marker to make a pathway reachable"*;
`core/reads.py` (`Mappability.relative_depth`, `ReadSource._infer_sex_ploidy`) document alignment mis-calling six
X-linked genes including G6PD *"in half of all genomes"*;
`core/clinical_state.py` (`GenotypeObservation`) notes a hemizygous male call does not fit
the two-character genotype model. This is
`NoValueReason.IDENTITY_NOT_VALID` — research cannot fix it, only a
different calling capability can.

**MT-RNR1 / aminoglycosides** — zero hits repo-wide. A detection gap,
not a valuation gap. **CYP2B6 / efavirenz** — no longer US first-line,
so transported `p_rx` would be wrong in an unbounded direction.
**NAT2 / hydralazine** — appears only in nutrition context. **CYP2C9 /
NSAIDs** — association-only evidence; the CPIC guideline itself places
cost-effectiveness out of scope. `NoValueReason.EVIDENCE_GAP`,
genuinely closable. **IFNL3 / peginterferon** — obsolete decision
problem, superseded by direct-acting antivirals; same structural
objection the engine already makes against `abacavir_schackman`.

**The pair-level refusal registry is richer than the category one.**
`NOT_VALUED` (`econ/voi/value_of_information.py`) is keyed on
**category** strings, and only one of its six entries is PGx-relevant.
The real refusals live in `econ/research/blocked_pathway_research.py` (eight
`PathwayResearch` records — every PGx decision except DPYD, whose
docstring states *"comparator admissibility and transportability block
ALL eight"*), `econ/audit/comparator_admissibility.py` (`CHECKS`), and the
nine-member taxonomy in `econ/audit/no_value_reasons.py` (`NoValueReason`).

## Not established

- Whether Chiddarwar 2026 models the same four DPYD variants as Brooks.
  The abstract does not say, and this decides whether it inherits the
  HapB3 objection.
- Brooks 2022's discount rates and price year — load-bearing, because
  `ExternalCEA.transferable_without_rebasing` requires both plus 3%/3%.
- CPIC **Level B** pairs (Level A only was pulled).
- Whether `PGX_CEA["PGx-generic"]` (`econ/voi/value_of_information.py`) — an **uncited**
  `p_rx 0.30 / p_adr 0.10 / rrr 0.50 / $8,000` bucket that five of the
  thirteen priced pairs fall through to on R3 — reaches any live
  pathway. It is the PGx analogue of the `_gene_to_econ` generic
  fallback the engine already removed.
- US cost-per-QALY for voriconazole, MH screening, CYP2C9/NSAIDs,
  CYP2C19/PPIs, UGT1A1/atazanavir, CYP2C9/phenytoin. Each is *citation
  not established*, not *no such study exists*.

## Bottom line for a hostile reviewer

Thirteen priced pairs. **Zero admissible comparators.** One pathway
(DPYD) whose economics exist and whose genotype does not. One identity
(CYP2D6) the engine itself declares not PRIMARY-admissible. One valued
row (HLA-B\*58:01) that violates the stratum-gate rule the engine
enforces against polygenic risk.

**The highest-value work is not adding pairs.** It is repairing the
allopurinol row, wiring DPYD, and obtaining a comparator that
`may_promote` would actually accept.
