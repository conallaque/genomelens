# `wellness/`

> **Disclaimer.** For Research Use Only — Not for Clinical Decision-Making. Research-grade software, not clinically validated. Nothing here is medical advice: take any result to a practicing physician or a certified genetic counselor or clinical geneticist before acting on it. Provided as is and used at your own risk; the author accepts no liability for decisions made from these results (see LICENSE Sections 18–19). See [DISCLAIMER.md](../DISCLAIMER.md) and [LICENSE](../LICENSE) Sections 18–20.

Non-clinical-risk analyses: nutrition, exercise, supplements, bloodwork interpretation, gut health, detox and metals, longevity and biological age, immunogenetics.

| | |
|---|---|
| Layer | L1 analysis (see `ARCHITECTURE.md`) |
| May import | `core` only (target). It currently also reads a few `econ` and `risk` modules. |
| Start with | `bloodwork.py` (largest), `supplements.py`, `supplement_dashboard.py`, `nutrition*.py`, `exercise*.py`, `longevity.py` |

## Modules

<!-- BEGIN GENERATED: module table -->

42 modules. Status comes from `validation/production_reachability.json`; regenerate after any move.

| Module | Lines | Runs in | What it does (first docstring line) |
|---|---:|---|---|
| `addiction_genetics.py` | 489 | production | Addiction Genetics — alcohol, opioid, nicotine, cannabis susceptibility |
| `blood_type.py` | 981 | production | Blood Type Inference — ABO + Rh(D) |
| `bloodwork.py` | 2,702 | production | Blood-Work Analysis (comprehensive) |
| `bloodwork_ingest.py` | 873 | production | One ingestion boundary for `--bloodwork`, whatever the file actually is. |
| `contracts.py` | 65 | production | The shapes of the `wellness` results that later pipeline stages read: bloodwork, neurochemistry and immunogenetics. |
| `core.py` | 531 | production | Wellness Predictions |
| `detox.py` | 789 | production | Detoxification & Environmental Resilience Panel |
| `endocrine_context.py` | 83 | tests only | Qualitative reconciliation of PhenoAge with the endocrine picture. |
| `environmental_optimization.py` | 318 | production | Environmental Optimization — behavioral protocols the report should generate |
| `exercise.py` | 1,572 | production | Personalized Exercise Programming |
| `exercise_advanced.py` | 633 | production | Advanced Exercise Analytics |
| `exercise_protocols.py` | 571 | production | Exercise Protocols & Operational Tools |
| `genetic_age.py` | 204 | production | Genetic Longevity / Biological Age Proxy |
| `gut_health.py` | 331 | production | Gut Health & Microbiome Genetics Panel |
| `holistic_synthesis.py` | 591 | production | Holistic Synthesis — cross-panel pattern detection |
| `hormone_genetics.py` | 532 | validation only | Hormone-related genetic findings, with orientation safeguards. |
| `hormone_markers.py` | 283 | production | Hormone marker canon, aliases, and CONTENT-BASED provenance detection. |
| `hormone_panel_labs.py` | 183 | production | The measured hormone-panel analytes the bloodwork ingest recognizes and the clinical panel had left out: LH, FSH, prolactin, measured free a |
| `hormone_payload.py` | 123 | validation only | The single structured payload behind both the JSON and the HTML. |
| `hormone_reconciliation.py` | 213 | validation only | Genotype expectation against measured phenotype, and what follows. |
| `immunogenetics.py` | 747 | production | Immunogenetics — Viral / Bacterial / Parasitic Resistance & Historical Selection |
| `lab_loinc.py` | 69 | production | LOINC codes for the engine's lab markers (D14, 2026-11-23). |
| `lab_trends.py` | 442 | tests only | Lab results over time: each marker's results across several dated lab files, each beside the range ITS OWN lab printed |
| `lab_units.py` | 230 | production | Units for every laboratory marker in the biomarker catalog, and the conversions between them. |
| `life_stage_playbook.py` | 276 | production | Life-Stage Playbook — decade-by-decade priorities from your genome |
| `longevity.py` | 408 | production | Longevity Composite & Integrated Year-Long Plan |
| `metal_oxidative.py` | 507 | production | Metal Handling, Oxidative Defense & Neurodegeneration Panel |
| `neurochemistry.py` | 709 | production | Neurochemistry — dopamine, serotonin, plasticity, stress & reward profile |
| `neurochemistry_research.py` | 68 | production | Published neurochemistry and behavior inferences with a cited effect size and a stated replication status (RC7c2, 2026-12-03). |
| `nutrition.py` | 1,633 | production | Personalized Nutrition Plan |
| `nutrition_advanced.py` | 797 | production | Advanced Nutrition Analytics |
| `nutrition_protocols.py` | 710 | production | Nutrition Protocols & Operational Tools |
| `phenoage_inputs.py` | 419 | production | The canonical Levine 2018 PhenoAge input contract, in one place. |
| `phenoage_provenance.py` | 115 | validation only | Canonical Levine PhenoAge, with the provenance of every input exposed. |
| `prevent_domain.py` | 256 | production | The input domain AHA PREVENT was fitted on, and refusal outside it. |
| `supplement_dashboard.py` | 2,717 | production | Supplement dashboard: the self-contained HTML renderer for the supplement stack (v3) |
| `supplement_economics.py` | 630 | production | Health-economic pricing of the supplement section: test-first cost comparisons and priced safety/interaction decisions. |
| `supplement_intelligence.py` | 936 | production | Stack intelligence for the supplement section. |
| `supplement_safety.py` | 574 | production | Whole-gene supplement safety: the cards that tell someone NOT to take something, or to see a clinician first. |
| `supplements.py` | 1,890 | production | Personalized Supplement Stack |
| `urologic.py` | 291 | production | Urologic common-variant markers (research use only) |
| `vitamin_d_dosing.py` | 427 | production | Vitamin D dose computed from a MEASURED 25(OH)D and body mass index. |

<!-- END GENERATED: module table -->
