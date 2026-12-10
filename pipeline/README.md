# `pipeline/`

> **Disclaimer.** For Research Use Only — Not for Clinical Decision-Making. Research-grade software, not clinically validated. Nothing here is medical advice: take any result to a practicing physician or a certified genetic counselor or clinical geneticist before acting on it. Provided as is and used at your own risk; the author accepts no liability for decisions made from these results (see LICENSE Sections 18–19). See [DISCLAIMER.md](../DISCLAIMER.md) and [LICENSE](../LICENSE) Sections 18–20.

One run of the analysis, from parsed command-line arguments to the report files, as an ordered list of stages.

| | |
|---|---|
| Layer | L4 orchestration (see `ARCHITECTURE.md`) |
| May import | everything below it (`core`, the analysis packages, `econ`, `report`, `interpret`). `common.py` imports each name from where it is defined; optional analysis modules come through `modules.py`, which leaves a name `None` when its module cannot be imported. One exception: `modules.py` imports `tools.run.chat` for `--chat` mode (`ARCHITECTURE.md` section 5). |
| Start with | `__init__.py`: `_STAGES` (the run order) and `run_pipeline` (a short loop over it); the stage table in `ARCHITECTURE.md` shows what each stage calls and saves |

## How it fits together

- `stages/<name>.py`: one module per stage. Its `run(ctx)` holds the stage body; the docstring says what the stage does,
  which values it reads from earlier stages and which it saves for later ones. To change a step, open its stage module.
- `context.py`: `RunContext`, which carries those values from one stage to a later one.
- `common.py`: the shared imports and small helpers the stages use. Each stage imports from it, by name, exactly what it
  uses.

Before changing what a stage saves, look the value up in `CONNECTIONS.md` (or `python -m tools.dev.connections --value
<name>`): it lists every later stage that loads it and what they pass it to. When testing, patch a name in the stage
module that looks it up (for example `pipeline.stages.intake.parse_dna_file`), not in `pipeline`.

## Modules

<!-- BEGIN GENERATED: module table -->

33 modules. Status comes from `validation/production_reachability.json`; regenerate after any move.

| Module | Lines | Runs in | What it does (first docstring line) |
|---|---:|---|---|
| `common.py` | 837 | production | Shared imports and helpers for the pipeline stages. |
| `context.py` | 158 | production | `RunContext`: how values travel from one pipeline stage to a later one. |
| `modules.py` | 453 | production | The guarded import of every analysis module the pipeline calls (moved verbatim from `analyze.py`). |
| `read_scans.py` | 224 | production | The read-level scans run on an attached alignment after CYP2D6 and HLA: repeat expansions, mitochondrial DNA, clonal hematopoiesis, with no  |
| `stages/ancestry.py` | 55 | production | Stage 8 of 29: ancestry estimation. |
| `stages/ancient_dna.py` | 39 | production | Stage 28 of 29: the ancient-DNA novelty page. |
| `stages/annotations.py` | 167 | production | Stage 15 of 29: ancestral story, PharmGKB annotations, top-drugs screen. |
| `stages/clinical.py` | 186 | production | Stage 12 of 29: ClinVar clinical variants; gene detection. |
| `stages/compare_impute.py` | 103 | production | Stage 5 of 29: second-genome comparison; optional imputation. |
| `stages/consistency.py` | 219 | production | Stage 23 of 29: report consistency checks; reads the written report back and fills in the canonical economics headline; PDF. |
| `stages/core_analyses.py` | 274 | production | Stage 7 of 29: QC, drug-gene (PGx) calls, drug interactions, carrier screen, polygenic scores, traits, counseling triggers, references; PGS  |
| `stages/dashboard.py` | 147 | production | Stage 27 of 29: master dashboard, longevity plan, FHIR export, compare. |
| `stages/documents.py` | 256 | production | Stage 24 of 29: carrier report (the hypothetical-value section is added to its text), emergency card, narrative report. |
| `stages/economic_outputs.py` | 302 | production | Stage 26 of 29: findings-first economics and the economic-impact analysis. |
| `stages/family.py` | 88 | production | Stage 14 of 29: family planning, reproductive risk costs, immunogenetics. |
| `stages/health_economics.py` | 148 | production | Stage 17 of 29: per-finding health economics. |
| `stages/intake.py` | 179 | production | Stage 2 of 29: load the genome, detect the build, apply the region mask. |
| `stages/interpretation.py` | 161 | production | Stage 19 of 29: local-model interpretation: the batched engine, or tier 2, cross-category synthesis and per-module AI. |
| `stages/medications.py` | 40 | production | Stage 9 of 29: medication review. |
| `stages/pages.py` | 77 | production | Stage 25 of 29: supplements, exercise, nutrition and bloodwork pages. |
| `stages/panels.py` | 198 | production | Stage 11 of 29: metals, detox, urologic, gut, deep ancestry, ancient DNA, blood type, neurochemistry, addiction, traits, environment. |
| `stages/personal_results.py` | 179 | production | Stage 20 of 29: life-stage playbook, per-finding verdicts, personal economics, keratoconus, allergy. |
| `stages/reads.py` | 200 | production | Stage 3 of 29: attach BAM/CRAM; CYP2D6, HLA, repeat expansions, mitochondrial DNA, clonal hematopoiesis and SMN1/SMN2 from the reads. |
| `stages/render.py` | 315 | production | Stage 22 of 29: the main HTML report; then the supplement section, the batched interpretation and the reader-text pass are edited into its t |
| `stages/research_economics.py` | 168 | production | Stage 21 of 29: research models and the model audit, shown beside their reasons and never in a total or headline; partner records. |
| `stages/separate_arms.py` | 391 | production | Stage 16 of 29: separate-arm valuation (reproductive and other non-personal arms). |
| `stages/setup.py` | 113 | production | Stage 1 of 29: privacy classification, local-model check, retry mode and argument validation. |
| `stages/summary.py` | 164 | production | Stage 29 of 29: console summary; optional chat; exit code. |
| `stages/supplements_novel.py` | 183 | production | Stage 13 of 29: supplement stack; novel-variant predictors. |
| `stages/synthesis.py` | 313 | production | Stage 18 of 29: stated drug intake; value of information; holistic cross-panel synthesis; module context. |
| `stages/tier1.py` | 100 | production | Stage 6 of 29: tier-1 lookup, APOE, Y-DNA and mtDNA haplogroups. |
| `stages/vcf.py` | 121 | production | Stage 4 of 29: VCF enrichment and profiling; sequence evidence. |
| `stages/wellness.py` | 428 | production | Stage 10 of 29: wellness predictions, HLA imputation, runs of homozygosity, local ancestry, PheWAS, Mendelian randomization, longevity, quan |

<!-- END GENERATED: module table -->
