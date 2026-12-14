# `econ/`

> **Disclaimer.** For Research Use Only — Not for Clinical Decision-Making. Research-grade software, not clinically validated. Nothing here is medical advice: take any result to a practicing physician or a certified genetic counselor or clinical geneticist before acting on it. Provided as is and used at your own risk; the author accepts no liability for decisions made from these results (see LICENSE Sections 18–19). See [DISCLAIMER.md](../DISCLAIMER.md) and [LICENSE](../LICENSE) Sections 18–20.

The health-economics engine: turns findings into costs, QALYs and net monetary benefit, decides which results qualify for a headline, and builds the economic payload.

| | |
|---|---|
| Layer | L2 economics (see `ARCHITECTURE.md`) |
| May import | `core`, `risk`, `pgx`, `wellness` (L0-L1). It must not import `report` or `tools` (the one exception, the personal economic analysis page, moved to `report/pages/economics/personal_sheet.py` on 2026-11-16; `ARCHITECTURE.md` section 5). |
| Start with | Entry points: `totals/health_economics.py` (per-person economics; the page that renders it is `report/pages/economics/personal_sheet.py`), `voi/value_of_information.py` (pooled payer analysis), `totals/modeled_total.py` (modeled total and its cited/assumed inputs), `qualification/qualified_surface.py` (what may reach a headline), `parameters/params.py` (the parameter registry; not every number is in it, see below) |

## Read before changing anything here

- **By clinical topic.** [`AREAS.md`](AREAS.md) (generated) lists each clinical topic's home modules, every definition elsewhere in `econ/` that handles it and the code shared across topics; `python -m tools.dev.areas --topic NAME` prints one with sizes.
- **Layout.** One subpackage per job (table below). Code that never runs in a report is in `research/` (model builders, research methods) and `audit/` (coverage, ledgers, validation checks); `lifetime/` and `lifecourse/` are research models too.
- **Old module paths are aliases.** Each `econ/<name>.py` left at the top level is a few lines that make `econ.<name>` the same module object as its new home (for example `econ.health_economics` is `econ.totals.health_economics`), so every import and `mock.patch` keeps working. Open the file it names. The move map is `tools/dev/econ_moves.py`.
- **Numbers live in seven places** today: `params.py` (registry), `_cited`/`_assumed` inputs in `modeled_total.py`, the `pediatric_models*.py` dictionaries, about 20 `*_ECONOMICS` tables in `health_economics.py`, bare module constants, JSON under `data/econ/` and `data/pediatric_registry/`, and two cost registries. The discount rate is still typed as a literal in several modules; the willingness-to-pay threshold has one home, `wtp_per_qaly` in the registry. Changing any of these changes report figures: make it its own commit with an explicit decision.
- Conventions used across the engine: 3% discounting; willingness to pay $118,891.36 per QALY (`wtp_per_qaly`); one price year, 2026 (`params.PRICE_YEAR`), to which every dated cost is restated (decision D-038).

## Subpackages

| Subpackage | What it holds |
|---|---|
| `pathways/kidney/` | Kidney pathways (Alport syndrome). |
| `pathways/eye/` | Eye pathways (keratoconus). |
| `pathways/cancer/` | Hereditary cancer pathways (BRCA, Lynch, PALB2) and their costed usual-care comparators. |
| `pathways/cardio/` | Cardiovascular pathways (PREVENT risk, lipids). |
| `pathways/iron/` | Iron pathways (HFE hemochromatosis). |
| `pathways/pgx/` | Pharmacogenomic pathways, their CEA resolution and value qualification, and the CYP2C19 comparator. |
| `pathways/reproductive/` | Reproductive and family pathways: carrier risk costs, reproductive value, family cascade. |
| `pathways/testing/` | Replacement-test value: the billable tests a sequenced genome displaces. |
| `pathways/` | Economic pathways: one module per clinical area under it; the shared pathway representation here. |
| `parameters/` | The economic inputs: the parameter registry, costs and utilities, currency, published CEAs, priors. |
| `methods/` | Modeling methods: the engine, Markov model, decision analysis, uncertainty, survival, penetrance. |
| `attribution/` | Who or what gets credit for a value: attribution status, economic and producer attribution. |
| `decisions/` | Pathways expressed as decisions, and decision-level economics. |
| `qualification/` | How far a result may travel: qualification, additivity, double counting, identity, the qualified surface. |
| `voi/` | The pooled payer analysis: value of information. |
| `totals/` | The totals: the individual economic sheet, the modeled total and the projected value. |
| `output/` | Plain-language output and the literature dossier reader. |
| `partner/` | Partner deliverables (tools only): the partner export contract and summary. |
| `adapters/` | The Phase 9 adapters that bring the research models and the model audits into the reports (stage 21): the run's facts, the row types and their rules, the isolated registry, one file per family (`adapters/README.md`). |
| `research/` | Model builders and research methods that tools and tests run; NOT on the production path. |
| `audit/` | Coverage, ledgers and validation checks that tools and tests run; NOT on the production path. |
| `lifetime/`, `lifecourse/` | Lifetime and life-course research models (tests and tools only). |

## Modules

<!-- BEGIN GENERATED: module table -->

230 modules. Status comes from `validation/production_reachability.json`; regenerate after any move. 138 more files are aliases left at old paths by the restructure (each names the module's new home in its first line) and are not listed.

| Module | Lines | Runs in | What it does (first docstring line) |
|---|---:|---|---|
| `adapters/audit_coverage.py` | 471 | production | Coverage audits for the main report's appendix, scored on this run with each module's own definitions. |
| `adapters/audit_models.py` | 432 | production | Model audits for the main report's appendix: attribution, comparators, eligibility, grades, printed arithmetic, precision, PSA, checks, sour |
| `adapters/audit_pgx.py` | 196 | production | Pharmacogenomic audits for the main report's appendix: attribution, monetization, decision evidence, the value gateway. |
| `adapters/audit_validation_ledger.py` | 102 | production | The validation ledger and the validation matrix, for the main report's model-audit appendix. |
| `adapters/facts.py` | 90 | production | `RunFacts`: what a research-model or audit adapter may know about the run, as plain values copied once. |
| `adapters/partner.py` | 241 | production | The partner records of one run: the `genomelens_partner_v1` export and the partner summary, written beside the reports. |
| `adapters/registry.py` | 318 | production | The registry of research-model and model-audit adapters, and the runner that isolates each one. |
| `adapters/research_alport.py` | 470 | production | X-linked Alport syndrome (COL4A5): the engine's case result and the life-course research model, for a genome whose modeled |
| `adapters/research_dpyd.py` | 122 | production | The DPYD composed treatment-related mortality, for a genome with a DPYD decreased-function result. |
| `adapters/research_iron_cvd.py` | 560 | production | Iron, lipid and cardiovascular-risk research models: eight adapters (Phase 9 family B2). |
| `adapters/research_lifetime_timing.py` | 548 | production | BRCA1 lifetime, timing and reproductive research models: eleven adapters, none a headline, none a total. |
| `adapters/research_pediatric.py` | 221 | production | The pediatric economist models (29 pathways), for a genome that fires one of their registry rows. |
| `adapters/research_pgx.py` | 1,383 | production | The pharmacogenomic research models, for a genome with an actionable PGx result (Phase 9, batch B1). |
| `adapters/rows.py` | 430 | production | The row types every research-model and audit adapter returns, the rules a row must keep, and the adapter type itself. |
| `attribution/attribution_status.py` | 117 | production | Attribution, with REFUTED meaning something precise and narrow. |
| `attribution/economic_attribution.py` | 459 | production | What an economic number must carry before anyone may read it. |
| `attribution/producer_attribution.py` | 895 | production | Routing the bare-dict producers through the attribution contract. |
| `audit/attribution_decision.py` | 243 | production | Attribution, decided independently of whether a comparator exists. |
| `audit/attribution_model.py` | 510 | production | Genome-attributable value for PGx, driven by ONE testing-uptake parameter. |
| `audit/attribution_v2.py` | 308 | production | Attribution v2: the value of knowing earlier, computed from TIME. |
| `audit/cohort_contract.py` | 311 | production | Typed cohort-level contract over canonical per-genome economic results. |
| `audit/cohort_pilot.py` | 520 | production | Run a synthetic cohort through the canonical per-genome path and aggregate. |
| `audit/comparator_admissibility.py` | 229 | production | Whether a published comparator may certify THIS model's number. |
| `audit/coverage_ledger.py` | 178 | production | What "economic coverage" actually means, stage by stage. |
| `audit/eligibility_surfaces.py` | 152 | production | Which code may decide that dollars are bookable. Answer by design: one place, `econ/qualification/gateway.py` |
| `audit/evidence_grade.py` | 206 | production | Grade a model on its WEAKEST component, per parameter, not per citation. |
| `audit/fh_screening_printed.py` | 119 | production | The printed arithmetic of a population genomic screening evaluation for familial hypercholesterolemia in the United States (A45, 2026-11-28) |
| `audit/finding_disposition.py` | 241 | production | Exact economic disposition for every emitted finding. |
| `audit/frontier_ledger.py` | 312 | production | The value ledger behind Economic Frontier V5: one row per pathway and mechanism, gated to the genes a caller reports. |
| `audit/model_coverage.py` | 382 | production | Low modeled value is not low risk. Keeping those apart. |
| `audit/monetization.py` | 317 | production | What may be booked as a defensible dollar figure, and what may not. |
| `audit/no_value_reasons.py` | 149 | production | Why a pathway carries no bookable value, as a TYPE rather than a sentence. |
| `audit/numeric_coverage.py` | 370 | production | How many pathways carry a defensible number, and in which frame. |
| `audit/outcome_targets.py` | 733 | production | The outcome-targets ledger: each comparison of a model output with a target outside the model, recomputed (A5; review Q6). |
| `audit/pgx_evidence.py` | 151 | production | The pharmacogenomic decision evidence table, and the rules a row must meet. |
| `audit/pgx_value.py` | 88 | production | The economic value of a pharmacogenomic result, through the economic gateway. |
| `audit/portfolio_closure.py` | 827 | production | Whether all 36 economic pathways reach a defensible endpoint. |
| `audit/precision_gate.py` | 177 | production | Published is not precise, and a point estimate can hide its interval. |
| `audit/psa_eligibility.py` | 207 | production | Propagate the uncertainty that is published, and refuse to invent any. |
| `audit/published_models.py` | 252 | production | Published decision models rebuilt from their printed inputs through the engine's cohort solver (A16, 2026-11-23; route 08). |
| `audit/report_checks.py` | 114 | production | Internal-consistency identities the economic report must satisfy. |
| `audit/report_payload.py` | 676 | production | An economic payload builder used by tests and tools only; the report's payload is `report/payload.py::build_report_payload`. |
| `audit/research_grade.py` | 290 | production | Research-grade status of the pediatric economic models: a computed check, not a share. |
| `audit/rrr_audit.py` | 265 | production | Every registered relative risk reduction, traced to a primary source. |
| `audit/validation_ledger.py` | 213 | production | Certify every row: is its disposition CHECKED, or merely assigned? |
| `audit/validation_matrix.py` | 417 | production | The master 36-row validation table. One row per finding, no aggregates. |
| `audit/validation_profile.py` | 233 | production | Six independent verdicts per row, never collapsed into one boolean. |
| `audit/value_transition.py` | 229 | production | More data must be able to make the number smaller, or disappear. |
| `contracts.py` | 239 | production | The shapes of the `econ` results that later pipeline stages read: the per-finding economics, the value of |
| `decisions/decision_economics.py` | 483 | production | Decision-level economics: what was decided, what the information was worth. |
| `decisions/decision_registry.py` | 377 | production | Real GenomeLens pathways, expressed as decisions. |
| `lifecourse/case_input.py` | 157 | production | The input record for one genomic finding, with missingness made explicit. |
| `lifecourse/claims.py` | 144 | production | A claim ledger for reports, and the checks that keep a report honest. |
| `lifecourse/confirmatory.py` | 64 | production | What a confirmatory test is worth to the decision it informs. |
| `lifecourse/counterfactual.py` | 87 | tests only | World A (the genomic result is known) against World B (it is not). |
| `lifecourse/diagnosis_timing.py` | 136 | tools only | When usual care would have found the condition, as a distribution. |
| `lifecourse/exposure_tree.py` | 103 | production | Pharmacogenomic option value without assumed exposure. |
| `lifecourse/family_ledger.py` | 86 | production | Relatives' value, kept apart from the index person's. |
| `lifecourse/option_value.py` | 59 | production | Value deferred to the age at which an action becomes possible. |
| `lifecourse/population.py` | 166 | production | From the value of one identified case to the value of a screening program. |
| `lifecourse/status.py` | 115 | production | Value statuses, kinds of zero, and how precisely to display a number. |
| `lifecourse/streams.py` | 234 | tools only | Annual cost and QALY streams by age, and what can be read from them. |
| `lifecourse/uncertainty.py` | 129 | tests only | Distributions for probabilistic sensitivity analysis, seeded and checked. |
| `lifetime/archetype_scorecard.py` | 582 | production | Which three pathways best TEST the lifetime architecture. |
| `lifetime/brca1/decision_problem.py` | 264 | production | The BRCA1 decision problem, typed so it cannot drift. |
| `lifetime/brca1/mortality_hr_audit.py` | 232 | production | The BRCA1 mortality hazard ratio, and why it is not an input. |
| `lifetime/brca1/penetrance.py` | 287 | production | Age-banded BRCA1 penetrance, and the conditioning that makes it usable. |
| `lifetime/brca1/states.py` | 307 | production | The BRCA1 state space and one cycle of the cohort, conserved by construction. |
| `lifetime/composed_mortality.py` | 201 | production | A mortality effect assembled from parts, with the parts on show. |
| `lifetime/dataset_registry.py` | 257 | production | Every mortality dataset, its role, and what it has earned. |
| `lifetime/integration.py` | 247 | production | How a survival curve becomes life-years, and which rule is right. |
| `lifetime/mortality.py` | 172 | production | A fail-closed background-mortality loader, built to be the production authority; today only tools use it. |
| `lifetime/outputs.py` | 389 | production | The four lifetime outputs, as four distinct types. |
| `lifetime/survival.py` | 200 | production | Survival, and life-years derived from survival alone. |
| `market_prices.py` | 49 | production | The market price of each test or analysis this program produces, bought separately (US, 2026; ledger E-927). |
| `methods/ancestry_portability.py` | 22 | production | How much of its accuracy a European-derived polygenic score keeps in other ancestries. |
| `methods/cohort_psa.py` | 187 | production | Probabilistic sensitivity analysis over the general cohort solver, drawing from the parameter registry (A41, 2026-11-27). |
| `methods/cohort_simulator.py` | 800 | production | Cohort Simulator — from "what is MY genome worth" to "what is a MARKET worth" |
| `methods/cohort_solver.py` | 337 | production | A general cohort state-transition solver for any number of states (A15, 2026-11-23; route 08). |
| `methods/decision.py` | 750 | production | Decision-analytic outputs: what to resolve, what to choose, what it costs |
| `methods/display.py` | 59 | production | Money as the engine prints it: the one number formatter the engine needs, with no dependency on the product. |
| `methods/engine.py` | 1,757 | production | Cost-effectiveness engine: pooling, state transitions, and disaggregated output |
| `methods/evppi.py` | 195 | production | EVPPI by regression on the PSA's own draws: what resolving one sampled parameter would be worth (L1-04, 2026-11-19). |
| `methods/exposure_semantics.py` | 392 | production | What `p_rx` actually MEANS, per pathway, and whether it may be multiplied. |
| `methods/expression_state.py` | 256 | production | Genotype -> biochemistry -> organ damage, resolved from real measurements. |
| `methods/frontier.py` | 713 | production | HEOR Frontier — the deliverables a health-economics reviewer expects |
| `methods/hema.py` | 603 | production | Uncertainty outputs in the form HEMA asks for, computed from ONE set of PSA draws. |
| `methods/incremental_information.py` | 212 | production | Who actually caused the management change: the genome, or the blood test? |
| `methods/intervention_effect.py` | 365 | production | What `rrr` must be, what it actually is, and where the two differ. |
| `methods/markov.py` | 431 | production | Markov State-Transition Cohort Model + Budget Impact Analysis |
| `methods/modeled_uncertainty.py` | 713 | production | Row-level uncertainty for the modeled total, from ranges the SOURCES print. |
| `methods/pce.py` | 119 | production | 2013 ACC/AHA Pooled Cohort Equations: 10-year hard ASCVD risk. |
| `methods/penetrance_horizon.py` | 157 | production | Convert a lifetime penetrance to the horizon a model actually prices. |
| `methods/pool_inputs.py` | 295 | production | The inputs a disease pool may use, prepared ONCE for every engine. |
| `methods/survival_evidence.py` | 391 | production | Survival evidence: a registry for the layer GenomeLens does not have. |
| `methods/uncertainty_register.py` | 208 | production | The uncertainty assessment (HEMA report 2, section 3.5): what is uncertain in the pooled reference case, why, how it is represented, |
| `output/literature_draft.py` | 101 | production | Offline reader for the draft literature dossiers (tools/literature_dossier.py builds them). 2026-10-19. |
| `output/plain.py` | 411 | production | Plain-language health economics: the same results, said in English |
| `parameters/cost_utility_registry.py` | 546 | production | Sourced US costs and health-state utilities, with their hazards attached. |
| `parameters/curated_field_sources.py` | 205 | production | Which numbers in the two curated tables a cited source actually prints: one map, read by the provenance audit and by the |
| `parameters/currency.py` | 208 | production | A cost from another country or another year, in target-year US dollars, by one stated convention. |
| `parameters/external_cea.py` | 339 | production | Published economic evaluations, each with the question it answers. |
| `parameters/fh_discovehr.py` | 131 | production | What Abul-Husn et al. (Science 2016;354(6319):aaf7000, PMID 28008010, doi 10.1126/science.aaf7000) print about familial hypercholesterolemia |
| `parameters/gene_anchors.py` | 550 | production | One gene → economics mapping, and one stated contract per field. |
| `parameters/instrument_check.py` | 151 | production | What the outcome ledger found about the CAD score's instrument, read for the in-band statin row's caveat and its scenario (A25, 2026-11-25;  |
| `parameters/params.py` | 2,196 | production | Parameter provenance registry for the economic model |
| `parameters/pediatric_registry_values.py` | 281 | production | Carrier values built from the pediatric registry (data/pediatric_registry). |
| `parameters/penetrance_table.py` | 345 | production | One penetrance basis per gene, and what the model does when a gene has none (A18, 2026-11-24; review B4). |
| `parameters/reference_versions.py` | 90 | production | The exact reference-data versions an economic result relies on. |
| `parameters/shared_test_cost.py` | 188 | production | Genome acquisition is a SHARED cost. Charge it once, not per finding. |
| `parameters/usual_care_detection.py` | 138 | production | What usual care would have found anyway, declared once per decision (A18, 2026-11-24; review B4). |
| `parameters/voi_priors.py` | 213 | production | Registry-backed priors for value-of-information analysis. |
| `partner/decisions.py` | 138 | production | The clinical and carrier decisions of one run, for the version 2.0 partner record (milestone C15, 2026-11-23). |
| `partner/partner_export.py` | 585 | production | `genomelens_partner_v1` — the versioned machine-readable partner contract. |
| `partner/partner_summary.py` | 551 | production | Partner-facing economic summary — the Layer A data contract. |
| `pathways/cancer/brca2_male_prostate.py` | 95 | production | BRCA2 in a man: PSA-based prostate screening, from the UK National Screening |
| `pathways/cancer/brca_men.py` | 81 | production | A man with a BRCA1/2 pathogenic variant: the two decisions beyond prostate |
| `pathways/cancer/lynch_surveillance.py` | 544 | production | Lynch syndrome surveillance economics, stratified by gene. |
| `pathways/cancer/monogenic_comparator.py` | 198 | production | Costed usual-care arms for monogenic cancer-risk management. |
| `pathways/cancer/palb2_surveillance.py` | 270 | production | PALB2 pathogenic variant in a woman: MRI surveillance, valued per carrier. |
| `pathways/cardio/lipid_evsi.py` | 367 | production | EVSI for a first lipid panel, by finite weighted enumeration. |
| `pathways/cross_modal.py` | 177 | production | One clinical benefit, however many genomic routes found it. |
| `pathways/eye/keratoconus_wgs.py` | 351 | production | Keratoconus from whole-genome sequencing alone: what a WGS result can say, and what it is worth (2026-10-13). |
| `pathways/gene_to_pathway.py` | 53 | production | Gene to economic pathway. One place, so lookups cannot disagree. |
| `pathways/iron/hfe_degraaff2017.py` | 302 | production | HFE C282Y homozygotes: a replication of de Graaff et al. 2017. |
| `pathways/iron/hfe_iron_pathways.py` | 661 | production | HFE hereditary hemochromatosis, rebuilt as a genotype -> biochemistry -> |
| `pathways/iron/hfe_joint_decision.py` | 360 | production | The HFE management decision, enumerated: four expression states x three actions. |
| `pathways/kidney/alport_pathway.py` | 524 | production | X-linked Alport syndrome (COL4A5), hemizygous male, found before kidney |
| `pathways/mendelian_pathways.py` | 248 | production | Non-pharmacogenomic pathways, built one at a time and only when complete. |
| `pathways/open_pathway_adjudication.py` | 497 | production | Terminal adjudication of the five pathways that were still open. |
| `pathways/pathway.py` | 1,313 | production | One canonical representation of an economically modeled pathway. |
| `pathways/pgx/cpic_level_a.py` | 162 | tools only | The CPIC level A gene-drug pairs, and what the engine does with each (route 05, lane B, B17, 2026-11-24). |
| `pathways/pgx/hla_b5801_strata.py` | 357 | production | HLA-B*58:01 and allopurinol: the published ancestry strata, and the gate that picks one (route 02, lane B, B13, 2026-11-24). |
| `pathways/pgx/pgx_cea_resolution.py` | 385 | production | Which CEA answered, whether its effect may be published, and its QALY. |
| `pathways/pgx/pgx_pathways.py` | 1,225 | production | Medication-specific pharmacogenomic economic pathways. |
| `pathways/pgx/pgx_value_qualification.py` | 579 | production | What qualifies each pharmacogenomic value, separately from whether to keep it. |
| `pathways/pgx/usual_care_comparator.py` | 260 | production | Costed usual-care arms for CYP2C19-guided antiplatelet therapy. |
| `pathways/read_scan_value.py` | 601 | production | What GenomeLens calculates for each finding of the read-level scans, beside the reason no published anchor supports it. 2026-11-08, decision |
| `pathways/reproductive/alpha_globin.py` | 147 | production | What an alpha-globin copy number read from the sequencing reads means for a couple's risk (G3 H-22 / D-A-112, the reproductive half, 2026-12 |
| `pathways/reproductive/cascade_value.py` | 348 | production | Family-cascade value, and one diagnostic-odyssey evaluation. |
| `pathways/reproductive/ivf_pgt_cost.py` | 75 | production | The cost of acting on a carrier result by IVF with preimplantation testing, sourced (route 09, lane B, B11, 2026-11-24). |
| `pathways/reproductive/msud_lifetime_cost.py` | 166 | production | The lifetime cost of a child with maple syrup urine disease, rebuilt at the engine's 3% from Bessey's supplementary cost tables (2026-11-30) |
| `pathways/reproductive/reproductive_canonical.py` | 1,404 | production | Canonical, componentized reproductive/carrier economics. |
| `pathways/reproductive/reproductive_information.py` | 350 | production | Reproductive decision information for a recessive carrier: what partner |
| `pathways/reproductive/reproductive_risk_costs.py` | 501 | production | A cost on every reproductive risk the carrier screen identifies. 2026-10-21. |
| `pathways/reproductive/reproductive_value.py` | 931 | production | Reproductive value of carrier status, reported as its own arm. |
| `pathways/reproductive/roh_panel_value.py` | 246 | production | A dollar value on the runs-of-homozygosity finding: the carrier-panel decision it informs. 2026-11-06. |
| `pathways/reproductive/roh_relatedness_value.py` | 173 | not classified | What a long-run F_ROH adds to the carrier-panel decision, if a couple's own kinship equals it: a labeled, conditional estimate. 2026-12-13. |
| `pathways/testing/test_substitution.py` | 258 | production | Replacement-cost valuation: the billable tests a sequenced genome displaces. |
| `program/newborn_cf.py` | 164 | tools only | Newborn screening for cystic fibrosis (CF): no screening, today's IRT-then-DNA screen, and genome sequencing as a third arm, per 100,000 US |
| `program/newborn_fp.py` | 168 | tools only | The parents' quality-of-life burden of a false-positive newborn screen, on one footing across the eight models (P2.6, 2026-12-03). |
| `program/newborn_iem.py` | 625 | tools only | The newborn-screening model for maple syrup urine disease (MSUD) and the wider group of inborn errors: five arms, a timing node, a false-pos |
| `program/newborn_krabbe.py` | 182 | tools only | Newborn screening for infantile Krabbe disease (IKD): no screening, today's two-tier screen (low GALC activity, then psychosine >= 10 nM |
| `program/newborn_mcad.py` | 436 | tools only | Newborn screening for medium-chain acyl-CoA dehydrogenase (MCAD) deficiency: no screening, today's tandem mass spectrometry (MS/MS), and |
| `program/newborn_pku.py` | 189 | tools only | Newborn screening for phenylketonuria (PKU): no screening (clinical identification), today's MS/MS phenylalanine screen, and genome |
| `program/newborn_pompe.py` | 185 | tools only | Newborn screening for infantile-onset Pompe disease (IOPD): clinical diagnosis, today's enzyme (GAA) screen, and genome sequencing as a |
| `program/newborn_psa.py` | 178 | tools only | Probabilistic sensitivity analysis and the value of information for the eight newborn-screening models (P2.4, 2026-12-01). |
| `program/newborn_psa_inputs.py` | 266 | tools only | The distribution of every uncertain input of the eight newborn-screening models, labeled, with its basis (P2.4, 2026-12-01). |
| `program/newborn_psa_tables.py` | 257 | tools only | The eight newborn models' input distributions, one table per model, each row with its label and its source's printed uncertainty (P2.4). |
| `program/newborn_scid.py` | 194 | tools only | Newborn screening for severe combined immunodeficiency (SCID): no screening, today's TREC screen, and genome sequencing as a third arm, |
| `program/newborn_sma.py` | 397 | tools only | Newborn screening for 5q spinal muscular atrophy (SMA): no screening, today's qPCR screen for the SMN1 exon 7 deletion, and genome |
| `program/newborn_xald.py` | 254 | tools only | Newborn screening for X-linked adrenoleukodystrophy (X-ALD) in boys: no screening, today's C26:0-lysophosphatidylcholine screen, and |
| `program/payer_budget.py` | 707 | production | The Tier 1 panel's budget impact for a health plan, built bottom-up from published figures that a plan can replace. |
| `program/program_view.py` | 319 | production | The program-level view for a payer: a plan's budget impact, the value of information about adopting the program, and the 50-genome public co |
| `program/second_tier.py` | 262 | tools only | The second-tier test optimizer: which marker and cutoff to add to a first-tier newborn screen so that false positives fall without |
| `program/tier1_panel.py` | 711 | production | The Tier 1 panel program sheet: a published model's figures for screening adults for Lynch syndrome, HBOC and FH. |
| `qualification/additivity.py` | 642 | production | May these modeled rows be added, or would adding them count something twice? |
| `qualification/benefit_identity.py` | 403 | production | One benefit id, one arm, one beneficiary — enforced where they are built. |
| `qualification/double_counting.py` | 1,169 | production | One clinical outcome receives one economic credit. |
| `qualification/economic_result.py` | 674 | production | Result-level qualification: one object, carried on every economic result. |
| `qualification/finding_provenance.py` | 181 | production | Finding-level provenance tier, derived from evidence actually present. |
| `qualification/finding_routing.py` | 367 | production | Where each reported finding goes economically, and why it goes there. |
| `qualification/gateway.py` | 946 | production | The economic-eligibility gateway: the one place a genomic finding was designed to become economic eligibility. |
| `qualification/grade_labels.py` | 245 | production | MODEL GRADE LABELS: the one line under a research value that says what its model rests on (project, 2026-11-02). |
| `qualification/identity.py` | 175 | production | Stable semantic identifiers for economic pathways. |
| `qualification/modeled_identity.py` | 548 | production | The identity and source context of every modeled-total row, authored at |
| `qualification/monetization_state.py` | 555 | production | Why a number exists, or does not: one method state per economic row. |
| `qualification/per_finding_reconcile.py` | 264 | production | ONE VERDICT PER FINDING, ON EVERY SURFACE (2026-09-27 audit). |
| `qualification/perspective.py` | 55 | production | Whose money a figure is: the one canonical perspective enum (A17, 2026-11-23; route 07; MISSING-CONSTRUCTS R2). |
| `qualification/qualification_reasons.py` | 210 | production | Typed blockers for economic results, so a refusal can be counted. |
| `qualification/qualified_surface.py` | 1,928 | production | One canonical set of qualified economic results, built before rendering. |
| `qualification/quantity_contract.py` | 205 | production | What each quantity IS: definition, sign, denominator, additivity. |
| `qualification/result_qualification.py` | 293 | production | What a number is worth believing, carried with the number. |
| `qualification/usual_care_attribution.py` | 182 | production | The genome's share of each modeled value, published beside the value (A18, 2026-11-24; review B4). |
| `qualification/validation_record.py` | 288 | production | THE VALIDATION RECORD: what the engine's models have been checked against, stated at the strength the check has (pre-freeze item 4, |
| `qualification/value_kind.py` | 275 | production | What *kind* of quantity a dollar figure is, and which kinds may be summed. |
| `qualification/value_mechanism.py` | 486 | production | HOW genomic information creates value, orthogonal to modality and disease. |
| `research/absolute_risk_bridge.py` | 1,499 | production | Vitals -> absolute risk: the bridge, and why it currently carries nothing. |
| `research/acmg_secondary_findings.py` | 237 | production | ACMG Secondary Findings v3.3, and the three traps in upgrading to it. |
| `research/alport_lifecourse.py` | 389 | tools only | X-linked Alport syndrome in a male: earlier RAAS blockade from genomic |
| `research/blocked_pathway_research.py` | 1,336 | production | What a search for the missing evidence actually returned, per pathway. |
| `research/case_result.py` | 985 | production | A case result: one structured finding, run through the production engine and |
| `research/conditional_pgx_model.py` | 366 | production | Two-arm conditional decision model for pharmacogenomic pathways. |
| `research/discovery_modifiers.py` | 1,364 | production | Clinical context modifies the USUAL-CARE arm, and usually downward. |
| `research/drug_action_econ.py` | 621 | not classified | What acting on a drug-response finding is worth against not acting, in QALYs and dollars, with the guideline's own text left out. |
| `research/dual_run.py` | 269 | production | Legacy and qualified economics, side by side, with the difference explained. |
| `research/exposure_reconstruction.py` | 205 | production | Reconstruct lifetime drug exposure from annual evidence, with bounds. |
| `research/genome_bloodwork_view.py` | 96 | production | The genome x bloodwork state ladder, resolved by the real resolver. |
| `research/hfe_induction_course.py` | 208 | production | Therapeutic phlebotomy burden in C282Y homozygotes, as a distribution. |
| `research/linked_evidence.py` | 146 | production | Linked-evidence value of a pharmacogenomic decision (2026-10-01). |
| `research/lipid_pathways.py` | 136 | production | APOB / familial-hypercholesterolemia lipid management. |
| `research/mortality_semantics.py` | 265 | production | What a mortality number MEANS, so two conventions cannot be confused. |
| `research/multi_outcome.py` | 219 | production | Interventions that change two things must model both. |
| `research/pathway_decisions.py` | 174 | production | A decided comparator and attribution status for every row. |
| `research/pathway_model_selection.py` | 164 | production | Choose the strongest available model per pathway, and say which it is. |
| `research/pediatric_models.py` | 4,784 | production | Economist's models for pediatric pathways (first pass 2026-10-05; researched models added 2026-10-07). |
| `research/pediatric_models_base.py` | 42 | production | Helpers the pediatric research models share: the discount rate, the threshold, present-value factors and the parameter record. |
| `research/pediatric_models_hh.py` | 183 | production | ped111 hereditary hemochromatosis (HFE C282Y/C282Y, autosomal recessive): a condition added to the pediatric registry 2026-10-13. |
| `research/pediatric_models_wave1.py` | 1,569 | production | Rare-disease wave 1 (2026-10-12): seven researched models ported from the author drafts in docs/research/pediatric/wave1/. |
| `research/pediatric_research_2026_10_30.py` | 937 | production | Pediatric parameter research of 2026-10-30: the unsourced drivers that keep researched models DEVELOPMENTAL, and the |
| `research/pgx_medication_context.py` | 963 | production | Medication context as a modality: one genotype, three economic states. |
| `research/pgx_triggers.py` | 532 | production | Future-exposure probabilities and reactive-testing counterfactuals for the |
| `research/phenotype_frequency.py` | 156 | production | Actionable-phenotype frequency by gene AND ancestry, from CPIC. |
| `research/prevent_chain.py` | 249 | production | From a risk percentage to a dollar, one link at a time, each attributed. |
| `research/prevent_chain_evidence.py` | 213 | production | Why the ASCVD primary-prevention refusal stands, link by link. |
| `research/psa.py` | 181 | production | Probabilistic sensitivity analysis, restricted to parameters that have a |
| `research/replacement_testing.py` | 280 | production | Replacement-testing value, and the component ledger that stops it being |
| `research/reproductive_state.py` | 1,050 | production | Carrier finding -> reproductive context -> which decision is live today. |
| `research/shared_cost_registry.py` | 300 | production | US unit costs shared across pathways, with one reference year. |
| `research/value_ledger.py` | 738 | production | The attribution ledger, and the longitudinal value of holding a genome. |
| `research/value_of_knowing_earlier.py` | 413 | production | The value of knowing earlier: health effect, discovery timing, attribution. |
| `research/vha_antiplatelet_model.py` | 299 | production | Genotype-guided P2Y12 selection after ACS or PCI, reconstructed. |
| `totals/gene_detection_values.py` | 133 | production | An economics consumer for the gene-detection screen: every one of its 62 conditions gets a labeled value or a specific reason (RC9 M-01, 202 |
| `totals/health_economics.py` | 6,949 | production | Health Economics — Clinical & Payer ROI for Genomic Interventions |
| `totals/modeled_total.py` | 8,268 | production | The modeled value of every finding, combined once. NOT the qualified total. |
| `totals/projected_value.py` | 885 | production | Beside every finding that has no sound economic value, the value GenomeLens projects on its own assumptions. 2026-10-21. |
| `totals/row_estimates.py` | 886 | production | Labeled, cited estimates for the report rows that would otherwise carry no figure (RC2, the project's report-completeness plan, 2026-12-01). |
| `totals/unanchored_variants.py` | 339 | production | A labeled expected-burden figure for a ClinVar pathogenic finding in a gene with no modeled condition (RC2b, 2026-12-01). |
| `totals/warfarin_genotype.py` | 198 | production | The person-level value of genotype-guided warfarin dosing for one VKORC1 x CYP2C9 genotype, with CYP4F2 as a modifier (E-885, the project's  |
| `voi/value_of_information.py` | 4,738 | production | Value-of-Information Health-Economics Engine |

<!-- END GENERATED: module table -->
