# Pediatric condition registry

> **Disclaimer.** For Research Use Only — Not for Clinical Decision-Making. Research-grade software, not clinically validated. Nothing here is medical advice: take any result to a practicing physician or a certified genetic counselor or clinical geneticist before acting on it. Provided as is and used at your own risk; the author accepts no liability for decisions made from these results (see LICENSE Sections 18–19). See [DISCLAIMER.md](../../DISCLAIMER.md) and [LICENSE](../../LICENSE) Sections 18–20.

`registry.json` holds one entry per condition (111) from the pediatric evidence map. The engine reads it:
`econ/parameters/pediatric_registry_values.py` turns a calculation slot marked `validated` into a carrier
value for a child (and lists the conditions it skips). Each entry has the evidence map fields, the repository
status checked on 2026-10-05, and a `calculation` slot.

To record a calculation, fill `calculation` (perspective, horizon, discount rate, cost year,
comparator, inputs with source and evidence tier, outputs) and set `status` to `received`.
`python3 -m risk.pediatric_registry` validates the file. A `received` entry must have every input
either filled with a source or marked not applicable in its note, and all outputs numeric.

## Pathways

The 25 highest-priority conditions also carry a `pathway` block (eligible result, comparator,
incremental branch, outcome states, cost ledger, evidence anchor, main missing parameter,
crossovers, source urls) from the 2026-10-05 pathway notes. `shared_modules` lists which costs may
be shared across conditions and which risks and effects must stay separate. These are
specifications, not results: every `calculation` slot is still `awaiting_calculation`.

## Wiring, perspective and audit trail (2026-10-05)

41 conditions are wired for a child: 11 researched models and 30 analyst scenarios. Each row is the
consumer's net benefit with full insurance coverage assumed (QALYs, less any cost the household pays,
such as extra food). The payer's cost is carried beside it (`payer_cost`, `payer_view`) and is never netted.
Conditions the short-variant screen cannot read (repeat expansions, deletions, imprinting, mtDNA, X-linked
genes) are `modelled_not_wired` with the reason in `not_wired_reason`.

Every parameter lists its sources. `citations.json` resolves each PMID against PubMed (title, first author,
year, journal, DOI, link) and records the web sources read. The 30 scenario rows cite only the analyst
scenario file for their numbers; GeneReviews and the federal RUSP are context. Regenerate with
`python3 -m tools.build_pediatric_citations` and `python3 -m tools.build_pediatric_models`;
`python3 -m risk.pediatric_registry` audits the whole file.

## Researched models, added 2026-10-07 (and how to read them)

Nine more conditions have a researched model: Li-Fraumeni (ped011), Marfan (ped017), HHT (ped018), Gorlin (ped066), Leber congenital
amaurosis / RPE65 (ped069), congenital hyperinsulinism (ped086), OTC deficiency (ped091), pyridoxine-dependent epilepsy (ped092) and AADC
deficiency (ped093). Each has a dossier in `docs/research/pediatric/inputs/pedNNN.json` (the 12 sourced inputs, the model proposal and a
PubMed verification log); `python3 -m tools.merge_pediatric_dossier` writes its inputs into this registry, and `econ/pediatric_models.py`
holds the model. `docs/research/pediatric/PAYWALLED_REQUESTS.md` lists the sources the research could not open, ranked by impact.

What the numbers mean:

* **Two perspectives, never netted.** `net_monetary_benefit` is QALY x 100,000 USD less the cost the INDIVIDUAL bears, which is zero under
  full insurance coverage. It measures the person's health gain and is **not a cost-effectiveness result**. `net_monetary_benefit_full_cost`
  charges the payer cost, and `icer` is the payer cost per QALY gained at the base case. For a very expensive therapy (AADC gene therapy,
  voretigene) the first is large and positive while the second is strongly negative; read both.
* **`prob_positive` is not P(cost-effective).** For the individual perspective it is the share of probabilistic draws in which the modeled
  QALY is positive under ranges that mostly assume a benefit exists. Parameters are sampled independently.
* **Genes that are different diseases get one engine row each** (Gorlin: PTCH1 and SUFU; HHT: ENG, ACVRL1, SMAD4), from the same sources, so a
  child with one gene is never priced at the mean of the genes. OTC's three X-linked groups are reported apart (`by_gene`) and the condition is
  `modelled_not_wired` (the screen has no male/female reading for the gene).
* **Price years.** Every cost in a researched model carries its `price_year`; the model restates it to 2024 dollars with the BLS CPI-U
  medical-care index (`econ/pediatric_models.py: restate`), and the stored value stays the number printed in the source. A cost written in
  current dollars with no year is listed in `PRICE_YEAR_UNSTATED`. Models built before 2026-10-07 are not restated.
* **Tiers.** `published` = printed for this condition; `derived` = arithmetic on printed numbers; `proxy_published` = measured in an analogous
  condition or population; `assumption` = nobody printed it. A model graded "research grade (practical)" has every core input sourced,
  derived or labeled as a proxy, which does NOT mean it has no assumptions: each model lists its assumption-tier parameters and their ranges.
* **The Kunst 2022 TP53 row** (life-years counted as QALYs, the test charged to every birth) is the fallback only when the registry has no
  researched TP53 model; with one, the researched row speaks and the fallback is retired so the same child is not priced twice.

## Independent verification before v1.11 (round 3, 2026-10-09)

The nine models above were checked against their cited sources (every PMID resolved; numbers read in abstracts or open full text;
sources that could not be opened are owner-attested) and their base cases recomputed by hand. The rule applied to all nine: **a
labeled assumption that drives the result is labeled and kept; an error in the model's logic that credits benefit it has not
earned, or a base case resting on assumptions alone, takes the row out of the engine.** Labels move down only; no input was
invented. The changes are in `econ/pediatric_models.py` (`_revise_round3`, the round-3 `SLOT_META` block) and are pinned by
`tests/unit/test_pediatric_round3_2026_10_09.py`.

* **Priced:** TP53 (childhood block only, for a result at birth; the adult block paired genome-first penetrance with family-cohort
  ages), Marfan, HHT per gene (SMAD4 only in a stated clinical context: juvenile-polyposis care is not priced), Gorlin SUFU,
  RPE65 and AADC (durability labeled against the follow-up that exists; both negative for the payer across their ranges).
* **Held (`modelled_not_wired`, reason in the registry, output kept as research):** congenital hyperinsulinism (assumption-only),
  pyridoxine-dependent epilepsy (the benefit does not read the result turnaround; the payer-cost sign is not determined), OTC
  (X-linked) and the Gorlin PTCH1 gene row (`gene_not_wired`: two stacked assumptions).
* **Known limits not repaired in this round:** the verification file (`verification.json`) matches numbers as substrings and does
  not certify a value; the engine ledger prints a proxy input's tier as "derived"; every child aged 0-18 receives the newborn value
  except where a row sets `max_age` (TP53); the report's shared economics section shows the person's value with "ΔCost $0" and
  without the insurer cost, for these rows and the earlier ones alike (CTX included).

## Rare-disease wave 1 (2026-10-12)

**Selection rule.** The author asked for more rare diseases to be calculated. The registry was filtered mechanically (rule and result:
`docs/research/pediatric/wave1/`): status `awaiting_calculation`, autosomal (X-linked rows excluded), `short_variant` yes, a condition that is
not evident at birth, band 2 "Focused research", and a childhood action that starts. Candidates were taken in the registry's `ease_rank` order:
HFI (22), Stickler (23), PCD (24), NF2 (27), Gaucher (28), Alagille (29) and NF1 (34). Seven conditions were researched, each by one agent to the
form of the nine earlier models (`docs/research/pediatric/inputs/pedNNN.json`, notes and independent reviews in
`docs/research/pediatric/wave1/pedNNN/`), then integrated here. The models live in `econ/pediatric_models_wave1.py`, which
`econ/pediatric_models.py` imports last, after every revision pass, so that the passes that edit models by name (and reset ranges) never touch
them. Pinned by `tests/unit/test_pediatric_wave1_2026_10_12.py`. The registry still has exactly 110 conditions; the earlier 21 models' base
cases are unchanged (the twelve to the cent in `test_pediatric_round3_2026_10_09.py`, the nine in the new test).

| Condition (gene) | Verdict | QALY / payer cost / payer NMB per reported carrier | Reason |
|---|---|---|---|
| HFI (ALDOB, AR) | **held** | 0.0382 / $1,473 / +$2,345 (household $2,315) | the sign turns on three unmeasured inputs: the share of children who ever present (`p_present`, assumed 0.5), the share of presenters with a severe crisis (`p_sev`, assumed 0.05; QALY negative below 0.03) and the diet burden; one 1978 fatality series |
| Stickler, COL2A1 type 1 (AD) | **priced** (research value; insurer cost beside it) | 0.0717 / $1,557 / +$5,615 | see below: the sign rests on a measured (observational) effect, its size on one labeled assumption |
| Stickler, COL11A1 type 2 | held (`gene_not_wired`) | 0.0207 / $3,226 / -$1,159 | no engine gate admits the dominant-negative class; pen 0.56 from a 4-case incidence; the one efficacy study's matched interval reaches HR 1.0 |
| PCD (35 AR genes) | **held** | -0.1003 / $1,301 / -$11,328 | the benefit is an assumed causal weight (`w_causal` 0.5, range from 0) on one observational contrast a larger cohort contradicts; the negative QALY is an un-netted treatment-burden proxy |
| NF2 (NF2, AD) | **held** | 0.3396 / $8,291 / +$25,665 | the whole benefit is one unmeasured parameter, `effect_per_year` (range includes 0; QALY -0.0067 at zero) |
| Gaucher (GBA1, AR) | **held** | -0.1179 / $473,929 / -$485,714 | the benefit rests on four zero-in-range assumptions (QALY -0.28 with them at zero); payer cost $474,000 per child |
| Alagille (JAG1, NOTCH2, AD) | **held** | 0.0129 / $2,197 / -$910 | assumption-only Kasai benefit (`w_kasai`, `p_avoid_kasai`, `p_nc` on a confounded hazard ratio); the engine gate does not match the model's population; no `max_age` |
| NF1 (NF1, AD) | **held** | 0.0012 / $717 / -$592 | assumption-only: the one credited pathway is scaled by `avoidable` (assumed 0.2, range from 0; QALY -0.001 at zero) |

Held rows keep their full output in the registry as research (`modelled_not_wired`, written reason, `parameters`, one-way, PSA); no engine row is
built from them. Costs are restated to 2024 dollars like every researched model, which moves two of the authors' printed figures: HFI payer cost
$1,764 to $1,473 (`c_crisis` is in 2011 dollars) and Alagille $2,261 to $2,197 (`c_lt`, 2019 dollars); the authors' unrestated runs are reproduced
exactly by the same functions and pinned.

**Hereditary fructose intolerance: the statistical finding.** The only open way to bound how many biallelic children die before diagnosis is the
adult gnomAD genotype count: for all ClinVar P/LP ALDOB variants gnomAD v4 holds **19 observed homozygotes against 18.28 expected** (Hardy-Weinberg),
an exact Poisson 95% interval of 11.44 to 29.67 on the true mean, so a genotype-level loss before adulthood above 37% is excluded and nothing tighter
can be said; the 1 to 10% scale the model needs is not measurable from open statistics. The case fatality of a severe crisis is **4 of 15, from one
1978 Swiss hospital series** (exact 95% 0.08 to 0.55); modern case reports all survived but are reporting-biased. Death before diagnosis is therefore
no longer a free parameter: `p_die` is now `p_sev x cfr_sev` (0.05 x 4/15 = 0.0133 among presenters).

**Stickler COL2A1: the engine gate (`lof_only`) and why the row is priced.** `CarrierValue.lof_only`:
only an allele with positive evidence of truncation (`_lof_evidence`: a non-empty ClinVar MC must name a truncating consequence; the VCF length rule
applies only when the MC is empty) fires the row, whatever the merged ClinVar trait list names. It is deliberately not the plain complement of
`activating_only`, whose `_loss_of_function` length rule would, under `lof_only`, admit two intronic +4 indels (c.609+4del, c.654+4dup). A glycine-missense record naming "Stickler syndrome type 1; SEDC" does not fire; a stop-gained one does. Needed because
`require_tokens` is a no-op for genes outside `_SHARED_GENES` and the draft's `conditional_context` was a wiring instruction that would have sent the
row to the conditional ledger. The row is `lof_only`, `max_age` 1.0 (the value assumes prophylaxis by age 5; the by-gene engine path now threads
`max_age` and `age_refusal_reason` like the single-row path), registry genes COL2A1 and COL11A1 only. The yield and penetrance were re-derived on exactly
the population the gate admits (engine ClinVar table 2026-09-28 joined to gnomAD v4.1; script, queries and the 54-variant table in
`docs/research/pediatric/wave1/ped022/`): yield **2.654e-5** US-birth-weighted (27 alleles; pooled 3.387e-5; 95% 1.75e-5 to 3.86e-5), penetrance
min(1, 0.8 x 4.58e-5 / 2.654e-5 = 1.38) = **1.0** (the cap binds; 0.93 to 1.0 at the four counts that can be reproduced, 0.60 to 0.71 at the draft's
and the review's unreproduced counts). The draft's rrr/rrr_fellow double credit was coupled (base QALY 0.0751 to 0.0717; payer cost $1,514 to $1,557)
and the PSA widened to the stated floors. Base: QALY 0.0717, payer cost $1,557, individual NMB $7,172, payer NMB $5,615 ($21,708 per QALY; the engine row prints $21,715 from the QALY rounded to four places). **It passes
the round-3 rule** (a labeled assumption that drives the result is kept): at zero efficacy the QALY is -0.0057, so the benefit is not assumed into
existence, and the QALY stays positive across the whole range of the one assumption that sets its size, `share_unrecognised` (0.14 to 0.90). **The
payer-NMB sign flips inside the stated ranges**: with `share_unrecognised` 0.14 and `pen` 0.5 together it is -$623 (the person's value stays +$564);
the PSA gives P(payer NMB > 0) = 0.951, not a probability of cost-effectiveness. The same row was priced in the earlier models while payer-negative
(AADC, RPE65). Details and every number: `docs/research/pediatric/wave1/ped022/notes.md`.

**Engine and registry contradictions the researchers found** (not repaired here unless stated).
* Registry frequency fields are not genotype yields: "1 in 70k" (Alagille) is the 1977 neonatal-liver phenotype incidence, "1 in 3k" (NF1), "1 in 33k"
  (NF2, counts mosaics; about 1 in 60,000 constitutional) and "1 in 40k-50k" (Gaucher, the US enzyme-screening figure) are clinical incidences, and
  "1 in 7.5k" (Stickler) is the low end of a GeneReviews quotation (the only count is 1 in 21,844). The models carry the genotype yield and list the
  clinical figures apart.
* `short_variant: yes` overstates readability: about 0.87 for HFI, 0.89 for Alagille (9-13% exon or whole-gene deletions), about 0.84 for NF1, about
  0.72 for NF2 (15% deletions, about 45% of patients mosaic), partial for COL11A1, and wrong for the neuronopathic Gaucher alleles (L444P and
  recombinants). Gaucher's registry contract route is `special_assay_hold`.
* `require_tokens` is a no-op for every gene outside `_SHARED_GENES` (JAG1, NOTCH2, COL2A1, COL11A1 and others): a row keyed on gene alone fires on every
  P/LP record whatever its trait (Alagille: 142 of 456 JAG1 rows name no Alagille trait; NOTCH2 Hajdu-Cheney alleles are the opposite disease and are
  removed only by `exclude_tokens`). `lof_only` is the first consequence gate for a loss-of-function mechanism; the dominant-negative class has none.
* Gaucher: the commonest neuronopathic allele L444P has ClinVar significance "Conflicting classifications; risk factor", which `is_pathogenic_sig`
  rejects, and the legacy symbol GBA is still used in `risk/carrier.py` and `econ/reproductive_value.py` (the registry symbol is GBA1);
  `econ/reproductive_value.py` prices Gaucher type 1 as if everyone were treated with enzyme replacement (about $257,400 a year, 2009 prices), which
  the guideline and the registry data do not support.
* Round 2 resets the result-turnaround ranges of any model in `RESULT_DAY_PARAM` to 3-45 days. HFI, PCD and Alagille are registered AFTER round 2
  ran, so they keep the authors' ranges (Alagille 13-75 days); NF1 (`a_result`, 0.15 years) and NF2 (`result_day`, read by no term) are not
  turnaround parameters in the registry's sense.

**Label repairs and range changes (no number changed).** Medicare fee, DailyMed and repo-evidence sources the authors cited in words carry
`[web:...]` tokens registered in `tools/build_pediatric_citations.py` (now incremental: it fetches only PMIDs not yet in `citations.json`);
Stickler's `c_confirm_tests` is labeled owner-attested; HFI's `assay_sensitivity` and `uptake` (which scale the program yield, not the per-result
value) are unranged, as round 2 did for hht, gorlin and otc; Alagille's scenario-only parameters (brain vascular surveillance, an IBAT inhibitor
before pruritus, a late result) are live under three recorded scenarios instead of flat tornado rows.

The authors' standalone drafts and their sensitivity script are kept beside their notes as `model_draft.py.txt` and `sensitivity_run.py.txt`
(stored as text so the production-reachability gate does not scan them as dead modules; copy to `.py` and run with `python3 -I` to reproduce a
printed run). The COL2A1 yield script is `tools/pediatric_col2a1_yield.py`. `econ/pediatric_models_wave1.py` is declared TOOL_ONLY in
`validation/production_reachability.json`, like `econ/pediatric_models.py`: production reads the registry's JSON, not the models.

## Rare-disease wave 2 (2026-10-12): identification of the held rows

Round 2 tried to identify the missing causal link for each of the six rows wave 1 held, using only open sources and the four full texts the
owner could obtain (Forde 2021, Evans 2020, Gatt 2025, Li 2018). **None passes** the pass rule (every benefit link at least `proxy_published`
or `derived`; no single assumption-tier parameter sets the sign; yield on the exact engine gate; `max_age`, result-day window and comparator
stated), so none is wired. Each ends with a threshold and value-of-information display instead of a priced benefit. Drafts, run outputs and
notes are in `docs/research/pediatric/wave2/pedNNN/` (the dossier JSON and `notes2.md` are tracked; the repo's blanket `*.txt` ignore keeps the model drafts and run outputs out of git, so they live outside the repository).

| Row | Base payer NMB per carrier (round 1 -> 2) | Why it does not pass | P(payer NMB>0) | EVPI per carrier (payer) |
| --- | --- | --- | --- | --- |
| ped050 HFI | +$2,053 -> +$25,089 | 83% of the benefit is p_sev x cfr_sev x q_die (assumption x 1978 proxy) | 0.948 | $221 |
| ped068 NF2 | +$25,665 -> -$821 | two assumption-tier links; QALY < 0 if bevacizumab response is 0 | 0.042 | $54 |
| ped023 PCD | -$11,328 -> -$9,476 | benefit is about +0.003 QALY per child against an un-netted burden | 0.057 | $117 |
| ped095 Alagille | -$974 -> -$1,741 | needs a severity-adjusted Kasai hazard ratio that no source gives | 0.525 | $656 |
| ped008 NF1 | -$592 -> -$985 | identified chain worth +0.00036 QALY; sign set by label harm and an unsourced allowance | 0.0008 | $0.03 |
| ped081 Gaucher | -$485,714 -> -$483,947 | sign set by two utility decrements; payer NMB negative in every corner | 0.000 | $0 |

Probabilities are set by the modeler's own ranges and are not probabilities of cost-effectiveness.

Findings that matter beyond these rows: `require_tokens` is a no-op for genes outside `_SHARED_GENES` (NF2, PCD, GBA1, JAG1 and others); the
engine fires on any ClinVar P/LP NF1 row, including the pigmentary-only p.Met992del; L444P is absent from the distilled ClinVar table so
Gaucher type 2/3 are mostly not reported, and a Gaucher row fires only on a homozygous call; `econ/reproductive_value.py` prices an averted
Gaucher type 1 birth as universal lifelong ERT; Gaucher's cost-of-acting display would be the engine's ACTIONABLE_FINDING_NO_ECONOMIC_ANCHOR
exclusion with the text "payer cost $472k per child; benefit not established" (do not wire as a validated row with QALY 0).

## Rare-disease wave 3 (2026-10-12): deep research on HFI, NF2 and Alagille

A third pass went deep (citation snowballing, triangulation, bias direction) on the three held rows with a realistic open-source route. **None
passes.** Notes and the updated dossiers are in `docs/research/pediatric/wave3/` (evidence tables and drafts stay outside the repository).

| Row | Payer NMB per carrier (round 2 -> 3) | What deeper research changed | P(payer NMB>0) | EVPI per carrier (payer) |
| --- | --- | --- | --- | --- |
| ped050 HFI | +$25,089 -> +$3,902 | crisis share from the California PALF registry (0.027 per HFI child), case fatality pooled 4/25, formula-sucrose share 23.7%; base now sits near zero | 0.735 | $2,330 |
| ped068 NF2 | -$821 -> -$7,433 | hearing loss starts 5-7 y after symptom-led diagnosis (Gugel 2020), so the benefit is only the lead-window loss; benefit horizon made finite; EQ-5D vs HUI3 hearing utility is the largest switch | 0.003 | $5 |
| ped095 Alagille | -$1,741 -> -$2,827 | no severity-adjusted Kasai effect exists; payer sign hangs on the historical Kasai rate (break-even 0.167 vs Alagille-side anchors 0.016-0.09); no genotype-first penetrance cohort | 0.223 | $436 |

HFI remains the row closest to a price, but it does not meet the pass rule: the diet burden (u_diet, w_np) and neutral rr_early are assumptions,
u_diet and w_np each flip the payer sign inside their ranges, and no modern HFI death statistic or population-ascertained severity cohort exists.


## Parameter research (2026-10-12)

**This pass upgrades tiers, at the project's direction** ("price everything, label the unsourced, prefer measured or published values"); the
round-3 rule above ("labels move down only; no assumption is upgraded") governed that verification round and still holds for it. A tier moves
up only where a printed source supports the value: every PMID is resolved through NCBI E-utilities and the number read in the abstract or open
full text. The assumption-tier parameters of the 57 priced models were ranked by their swing in the person's value over each model's own
one-way range (`tools/rank_pediatric_assumptions.py`; for an analyst scenario, which has no ranges, the scenario's own 0-3x convention) and
researched top-down in batches of about ten conditions. Records, evidence files and before/after snapshots: `docs/research/pediatric/param_research/`.
The code is the last section of `econ/pediatric_models.py` (`_relabel_printed`, `_research_batchN`), applied after the wave-1 models register.

* **Tier check.** A `derived` parameter whose source prints the value itself is `published`; a sourced assumption whose value its source
  prints is `published`. Five such relabels plus the AADC discount rate (`tier_check_2026-10-12.md`); no value moved.
* **Analyst scenarios.** `analyst_scenario` keeps the analyst's stated parameters and results untouched. A sourced replacement
  (`SCEN_SOURCED`) prices the calculation slot; its per-100,000 results are recomputed (`uncertainty.analyst_results` keeps the analyst's).
  The standardized yield and the never-charged assay cost are not researched.
* **Every assumption of a researched condition** says what was searched, or why it was not researched (a policy weight, horizon or decision
  age); `tests/unit/test_pediatric_param_research_2026_10_12.py` enforces it.
* **MLD (ped074): priced for null/null ARSA genotypes only (project decision 2026-10-12, option a).** Gene therapy is indicated for the
  early-onset forms, and the one genotype a screen can read as early-onset is two null alleles, which predicts late-infantile MLD (null/non-null
  is associated with juvenile and non-null/non-null with adult onset, Gieselmann 2010, PMID 20571983). The engine gate `null_genotype_only`
  (`econ/modeled_total.py: _null_genotype`) fires the row only when every allele the finding carries shows positive evidence of truncation and
  a non-homozygous finding names two alleles; every other ARSA genotype is not priced, with the reason in `calculation.genotypes_not_priced`.
  The value is the late-infantile one (person's value $711,808 per child, payer $2.42 million). The gate under-prices: early-onset children
  whose null allele is a missense change, and early-juvenile null/non-null children, are left unpriced.
* **Batch 2 (`param_research/batch2.md`).** Confirmation costs are now priced from the CY2026 CMS fee schedules (downloaded with the
  project permission; the zips are kept outside the repo and only the cited rows are vendored, `param_research/cms_cy2026_cited_rows.csv`).
  Project decisions raised: SMA (ped028) is priced at $426,600 to the person on SMN1 point-mutation calls that short reads do not establish;
  nephronophthisis (ped088) needs its branch redefined (the NPHP1 whole-gene deletion is invisible to the screen) before it is sourced;
  FH (ped101) APOB scope; two TSC structural limits.
* **Batch 3 (`param_research/batch3.md`).** Owner-directed (published data only): the 29 remaining analyst scenarios, the scenario
  conventions and the researched-model leftovers. `assay_cost` is now the marginal analysis cost per condition per birth ($0.0063, the
  Generation Study's bioinformatics-and-curation line over its 209 conditions); `yield_per_100k` is the branch's birth prevalence (34 of 39
  priced scenarios). Because the analyst `harms_cost` is per 100,000 births, real yields spread it over few children in rare branches. The
  validator now requires a modeled slot's `assumptions` to be exactly its assumption-tier parameters (scenario slots had listed every
  parameter). Assumption share of the priced models 70.3% -> 46.3%; the project's 75%-sourced target is not reachable on published data alone.
* **Compound heterozygotes and harms (2026-10-13, `param_research/harms.md`).** Project decision: a recessive registry row now prices an unphased
  compound heterozygote as affected (`econ/value_of_information.py: _registry_candidates`); before, it priced homozygotes only. `harms_cost` is
  sourced for 17 scenarios as (reported children who are not the branch, gnomAD on the row's own gate) x (the scenario's confirmation work-up),
  with the implied PPV in each basis (`tools/pediatric_scenario_harms.py`); 22 are computed and held, most because the gate admits mostly
  non-branch genotypes (CF, CAH, PKU, Usher, Waardenburg/MITF E318K and others: project decisions). Assumption share 44.1%.

### Allele gates (2026-10-13)

A scenario row whose gene gate admits alleles that are not its branch carries a published allele list in its calculation slot:
`allele_exclude` (a recessive genotype carrying one is refused; a dominant finding fires unless every allele is excluded) or
`allele_include` (an allowlist). Rows gated so far: CF, MEN2, Waardenburg, CAH, Pompe, Usher, Krabbe; the slot's
`genotypes_not_priced` says what each leaves out. Record: `docs/research/pediatric/param_research/gates.md`, `gate_alleles.json`.
Later the same day: PKU (APV above 2.7) and KCNQ2 (Whiffin maximum credible allele frequency) lists, and **branch alignment** for
rows no published list narrows (`branch_aligned` = the PPV: yield = every admitted genotype, p_changed x PPV, harms 0).
A slot may also narrow its genes (`genes`, mitochondrial: POLG only) or fire on a lone heterozygote (`single_heterozygote`, SMA:
conditional on SMN1 copy number). A `copy_number_gate` (SMA: SMN1, one copy) reads the provider's DRAGEN SMN caller output
(`core/smn_calls.py`; `<prefix>.smn.tsv` or `<prefix>.targeted.json`, or `--smn-calls`): one copy prices the row in totals, zero or two or
more copies value it at zero, and no file or a no-call keeps it in the conditional ledger.


### Hereditary hemochromatosis, the 111th condition (2026-10-13)

`ped111` (HFE C282Y/C282Y) was added at the project's request: the registry now has **111 conditions and 58 priced models** (110 and 57 before). It is a researched
model, not an analyst scenario (`econ/pediatric_models_hh.py` on the Markov replication in `econ/hfe_degraaff2017.py`), appended by `tools/add_pediatric_condition.py`
from `docs/research/pediatric/inputs/ped111_condition.json`. It prices a BOY with two C282Y alleles identified at birth and monitored from adulthood; a girl is refused
with the stated reason (the source scores treatment as a loss for women). The slot carries four fields no earlier row used: `sex`, `other_sex_reason`, `claims_pending`
(the engine holds a homozygote's row pending a state-specific pathway) and `decision_key` (`hfe_venesection`, shared with the adult value `carrier_hh_male`, so a child is
priced by this row and an adult by that one, never both). The allele gate is C282Y only (`allele_include`), refusing H63D and S65C. Record, tables and open decisions:
`docs/research/pediatric/hh/hfe.md`; regenerate it with `python3 -m tools.pediatric_hfe_report`.

The same row prices the carrier couple: `econ/reproductive_value.py` no longer treats HFE as an averted birth (the old 60,000-dollar placeholder and the 0.667
averting uptake) but as a child who is tested and monitored (`pathway = "monitor"`), so its net benefit exists (the only charge is the partner's test, CPT 81256).
