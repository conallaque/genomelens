# Adjacent modalities (somatic, oncology) — scan

> **Disclaimer.** For Research Use Only — Not for Clinical Decision-Making. Research-grade software, not clinically validated. Nothing here is medical advice: take any result to a practicing physician or a certified genetic counselor or clinical geneticist before acting on it. Provided as is and used at your own risk; the author accepts no liability for decisions made from these results (see LICENSE Sections 18–19). See [DISCLAIMER.md](../../../DISCLAIMER.md) and [LICENSE](../../../LICENSE) Sections 18–20.

## Bottom line

**There is no real economic opportunity for this engine in adjacent
oncology modalities.** Every somatic candidate requires data the engine
will never have, and the one germline candidate with genuine oncology
treatment value — BRCA/PARP — fails on a comparator the engine already
enforces, not on missing structure.

Two findings outside the modality question are worth more than any
candidate. They are at the end.

## The boundary, verified — and two corrections to the standing trace

Confirmed: exactly two detectors (`core/genome_input.py` (`looks_like_vcf`), `core/reads.py` (`looks_like_bam`), whose only
non-test caller is `core/reads.py` (`ReadSource.__init__`)); three assay values
(`core/assay.py` (`ARRAY`, `WGS`, `UNKNOWN`)); BAM produces zero findings.

**Correction 1 — `has_reads` is not economically inert.** Set at
`pipeline/stages/separate_arms.py` (`run`), consumed at `econ/pathways/testing/test_substitution.py` (`substitution_value`),
where it gates `requires_reads` assays: CYP2D6 full-gene at **$450.91**
and HLA class I high-resolution at **$335.38** (`SUBSTITUTED_TESTS`). BAM moves
`read_level_usd` by **$786.29** — the module calls this *"the dollar
answer to what read-level data is worth"* (`substitution_value`). Zero findings,
non-zero dollars.

**Correction 2 — a third consumer can halt the run.**
`read_source.verify_sample_identity` in `pipeline/stages/reads.py` (`run`) reaches
`raise SystemExit(2)` on a `mismatch` verdict. A hard
refusal, not a log line.

Confirmed: callability is logged-only (`assess_carrier_callability` in
`pipeline/stages/separate_arms.py` (`run`); `_cc` appears only inside `log()` f-strings). But
its docstring at `core/reads.py` (`assess_carrier_callability`) asserts an economic
consequence — *"the reproductive arm's value scales with how many panel
genes were actually assessed"* — **that the call site does not
deliver.** A live gap between documented and shipped behavior.

**`normalize()` (`core/assay.py`) folds `vcf`, `gvcf`, `wes`,
`exome`, `genome`, `sequencing` all onto `WGS`.** Exome, targeted panel
and whole genome are indistinguishable downstream.

## Zero somatic representation

Exhaustive grep across `*.py` (excluding worktrees and `build/`): zero
hits for `PARP`, `olaparib`, `niraparib`, `talazoparib`, `TMB`,
`mutational burden`, `HRD`, `MSI`, `microsatellite`, `cfDNA`, `ctDNA`,
`liquid biops`, `immunotherap`, `pembrolizu`, `VAF`, `clonal h`,
`DNMT3A`, `TET2`, `ASXL1`, `JAK2`.

Every near-miss confirms the boundary: `somatic` hits are a GATK
resource path, a warning **against** substituting a somatic
classification into a carrier block, and "somatic" as in body-based
meditation. `CHIP` (1259 hits) is always the SNP array. The single
`microsatellite instability` mention in the repo is mechanistic prose in
an MLH1 variant summary whose recommendation is colonoscopy.

## Verdicts

| Candidate | Verdict | Reason |
|---|---|---|
| **BRCA1/2 → PARP** | **Out of scope** | Benefit appears in both arms and **cancels** — see below |
| **MMR/Lynch → checkpoint inhibitor** | **Out of scope, weaker than BRCA** | Eligibility is established by *tumor* IHC/MSI-PCR, universal in CRC. Germline status is neither necessary nor sufficient — a sporadic MSI-H tumor qualifies with no germline finding. The engine already draws this population boundary at `econ/parameters/gene_anchors.py` (`GENE_ANCHORS`) |
| **TMB / MSI / HRD** | **Different product** | Requires tumor tissue; no input path. Below `CapabilityState.UNSUPPORTED`, which *"carries no information about whether such variants are present"* (`core/capabilities.py` (`CapabilityState`)) |
| **Liquid biopsy / cfDNA** | **Different product + live hazard** | See below |
| **CHIP** | Out of scope; confound real but undetectable | Needs the VAF discarded at `core/genome_input.py` (`vcf_gt_to_genotype`) — same root cause as cfDNA |
| **Oncology PGx** | **Already covered** | TPMT/NUDT15 and UGT1A1 hold canonical identities in `DECISION_IDENTITY` (`econ/pathways/pgx/pgx_pathways.py`); thiopurines modeled with a real effect (0.229 → 0.026, TOPIC, PMID 26072396); **irinotecan withheld on an unquantified harm** — *"a 30% dose reduction may cost tumor control; no source quantifies the trade-off"* (`econ/research/multi_outcome.py` (`PATHWAYS`)). A deliberate evidence refusal, not missing structure |
| **DPYD/5-FU** | Already present; **not proposed** (deferred) | `benefit:pgx:fluoropyrimidines_5_fluorouracil_capecitabine` holds a full identity |

## Why BRCA/PARP cancels — arithmetic, not policy

The germline result genuinely *is* the companion diagnostic for several
PARP indications, so this is the one candidate with a real argument.

The engine's comparator is **not** "no management." It is usual care
*including ascertainment* — and
`econ/lifetime/brca1/decision_problem.py` (module docstring) names the routes:
*"family history, a relative's cascade test, or **the person's own
cancer diagnosis**."*

> In the usual-care arm, a carrier who develops ovarian cancer is
> germline-tested at diagnosis as guideline-standard and is PARP-eligible
> from that moment. In the KNOWN_NOW arm, the same carrier is
> PARP-eligible at the same moment. **The benefit appears identically in
> both arms and differences out to zero.** There is no lead time to
> monetize, because PARP eligibility is determined *at* diagnosis, never
> before it.

The engine's own lead-time machinery makes this explicit:
`DiscoveryCounterfactual` (`econ/research/value_of_knowing_earlier.py`)
requires `expected_lead_time` **and**
`action_enabled_during_lead_time` before `creates_opportunity` returns
True. A PARP pathway supplies neither.

Also: `Subject.__post_init__` refuses `Sex.MALE` outright
(`econ/lifetime/brca1/decision_problem.py`), so BRCA2/metastatic prostate — the
PARP indication where germline testing is *most* decision-relevant — is
outside the model's subject type entirely.

**No PARP or checkpoint-inhibitor economic citation exists anywhere in
this repo, and none was supplied from memory.**

## The conditional-value premise was inverted

The brief expected the engine could not express value conditional on a
downstream event. **It can, in three independent places:**

1. `econ/conditional_pgx_model.py` implements `P(trigger) × value(action
   | trigger)` with two costed `Arm`s, and keeps `value_if_exposed`
   **separate** from `expected_value` — the docstring warns that
   conflating them overstates *"by roughly the reciprocal of the
   exposure probability."*
2. `econ/penetrance_horizon.py` converts lifetime penetrance to the
   priced window, refusing to convert without both the window and the
   person's age.
3. `BRCA1State` (`econ/lifetime/brca1/states.py`) includes
   `BREAST_CANCER`, `POST_BREAST_CANCER`, `OVARIAN_CANCER`,
   `POST_OVARIAN_CANCER`, with `econ/methods/markov.py` (`run_markov`) accruing per
   state-cycle and cohort conservation asserted in `validate_markov`.

**The useful finding that follows:** occupancy of `OVARIAN_CANCER` in
the intervention arm is *already* reduced by surveillance and
risk-reducing surgery — that reduction **is** the credited benefit. So a
treatment payoff hung on residual cancer-state occupancy is
automatically scoped to the residual population.

> **The only non-double-counting locus for an oncology-treatment value
> is inside the existing lifetime state model, as a per-state-cycle
> payoff.** Expressed as a standalone pathway it would necessarily
> double-count, by re-consuming a penetrance the Markov has already
> spent.

## The two findings worth more than any candidate

**1. No germline/somatic input guard — a correctness risk today.**
`core/genome_input.py` (`vcf_gt_to_genotype`) reads **only the GT sub-field**
(`field = gt.split(":")[0]`); AD, DP and AF are discarded at parse.
There is no sample-type guard in `core/genome_input.py`,
`core/input_provenance.py` or `core/identity_verify.py`.

> A cfDNA or tumor VCF passes `looks_like_vcf`, normalizes to `wgs`
> (`core/assay.py` (`normalize`)), and is **read as germline** — low-fraction
> somatic calls rendered as heterozygous germline genotypes.

This is also why CHIP cannot be filtered: same root cause.

**2. Hereditary cancer carries no credit identity at all.**
`DECISION_IDENTITY` (`econ/pathways/pgx/pgx_pathways.py`) is **PGx-only** — no
hereditary-cancer entries. `_LifetimeResult` defaults `intervention_id`
and `clinical_outcome_id` to `""` (`econ/lifetime/outputs.py` (`_LifetimeResult`))
and `aggregation_identity` returns `None` when either is empty
(`_LifetimeResult.aggregation_identity`). The in-file comment concedes it: the ledger *"clusters
exactly on this pair, and the reason it does not currently govern the
live surface is that results never carried the pair"* (`_LifetimeResult`).
`EconomicIdentity.__post_init__` would in fact **raise**
`MissingEconomicIdentity` on an empty field
(`econ/qualification/double_counting.py` (`EconomicIdentity.__post_init__`)).

> The risk is not duplicate credit — it is **non-adjudicability**. The
> double-counting authority cannot rule on the hereditary-cancer
> surface at all, and that surface holds the BRCA1 and Lynch numbers.

## Not established

Whether `AscertainmentMixture` is ever populated in production — the
only construction sites are in `tests/lifetime/`. The comparator
structure exists and is enforced at construction (it refuses to build
unsourced, `econ/lifetime/brca1/decision_problem.py` (`AscertainmentMixture.__post_init__`)), but **no shipped populated
mixture was found**. The PARP argument above rests on the enforced
comparator *structure* and its documented intent, not on a running
instance.
