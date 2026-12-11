# Repository index

> **Disclaimer.** For Research Use Only — Not for Clinical Decision-Making. Research-grade software, not clinically validated. Nothing here is medical advice: take any result to a practicing physician or a certified genetic counselor or clinical geneticist before acting on it. Provided as is and used at your own risk; the author accepts no liability for decisions made from these results (see LICENSE Sections 18–19). See [DISCLAIMER.md](DISCLAIMER.md) and [LICENSE](LICENSE) Sections 18–20.

One line per directory and top-level file. For how the parts fit together, read `ARCHITECTURE.md`.
Each product package has a `README.md` with a generated table of its modules, their size and whether they run in production.
Module counts below are files that hold code (packages' `__init__.py` and the alias files left at old paths are not counted).

## Start here

| File | What it is |
|---|---|
| `ARCHITECTURE.md` | How a run flows, where features live, layers, vocabulary |
| `docs/reference/PROGRAM_INDEX.md` | Generated: where every part of the program lives and what connects to it. Each clinical topic followed through every package (the code that names it, the code that calls it, the pipeline values and report pages it reaches, its tests, decisions, sources and equations); every module's functions, classes and constants with what uses it and its tests, decisions, sources and equations; every public name A to Z; each decision, test file and data file (`python -m tools.dev.program_index`) |
| `CONNECTIONS.md` | Generated: each value passed between stages, where it is made, who reads it, which report page shows it; the connections calls do not show (in-place changes, text edits, tool-written data, optional imports) |
| `econ/AREAS.md` | Generated: where each clinical topic's economics lives, by its genes and terms: the home modules, every definition elsewhere that handles it, and the code shared across topics (`python -m tools.dev.areas --topic NAME`) |
| `docs/reference/SOURCES.md` | Generated: the reference sheet of every source the program cites (PubMed articles, DOIs, fee-schedule codes, datasets, web sites), where each is cited, and an audit of citations whose author or year disagrees with PubMed (`python -m tools.dev.sources_index`) |
| `docs/reference/ECONOMIC_MODELS.md` | How the program calculates its economic models, with equations: the notation, an index of every model, the three parts (engine and decisions, pediatric and conditions, reproductive/VOI/wellness), worked examples recomputed from the code, and a page of places where the code disagrees with itself (`tests/structure/test_economic_models_reference.py` keeps every named file and symbol real) |
| `*/contracts.py` | The typed shapes (`TypedDict`) of the 12 most-shared stage values, one per producing package; `CONNECTIONS.md` links each value to its contract |
| `CONTRIBUTING.md` | How to change the code safely: tests, golden outputs, conventions |
| `README.md` | Project overview and usage |
| `PRIVACY.md` | No personal genomic data in the repository, even the private one |
| `PROVENANCE.md` | Authorship and data statement |
| `docs/USAGE.md`, `docs/TROUBLESHOOTING.md` | Running the program; common problems |
| `docs/LOCAL_WEB.md` | The local web page (`python genomelens.py web`): drop files, set the options, run, open the reports |
| `docs/METHODS.md` | Scientific methods |

## Entry points

| File | Role |
|---|---|
| `genomelens.py` | One entry point with subcommands: `analyze`, `setup`, `web`, `tools`, `tool <name>`; each hands its arguments to the entry point below (`web` starts `tools/run/web.py`) |
| `cli.py` | Argument parser; the `dna-analyze` console script (`pyproject.toml`) calls `cli.main` |
| `analyze.py` | Argument checks, licensing mode, FASTQ preparation, then `pipeline.run_pipeline`. Re-exports the names it used to define (now in `core/`, `interpret/legacy/`, `pipeline/modules.py`) |
| `pipeline/` | The whole run, one module per stage (see the stage table in `ARCHITECTURE.md` and `pipeline/README.md`) |
| `setup.py` | One-time downloader of reference data (`--revel`, `--beagle`, ...). Not Python packaging |

## Product packages (layer in brackets; imports should only point down)

| Package | Layer | Modules | What it holds |
|---|---|---:|---|
| `core/` | L0 foundation | 130 | Genome input, build detection, QC, loci, identity, provenance, privacy, citations |
| `risk/` | L1 analysis | 61 | ClinVar variants, carrier status, polygenic scores, PheWAS, gene detection |
| `pgx/` | L1 analysis | 22 | CPIC/DPWG star alleles and phenotypes, medication review, PharmGKB, top drugs |
| `wellness/` | L1 analysis | 42 | Nutrition, exercise, supplements, bloodwork, gut, detox, longevity panels |
| `ancestry/` | L1 analysis | 18 | Y and mt haplogroups, admixture, local and deep ancestry |
| `econ/` | L2 economics | 228 | Health-economics engine, one subpackage per job (`econ/README.md`): parameters, methods, pathways by clinical area, qualification, value of information, totals. Half the modules are research or audit code that does not run in a report |
| `report/` | L3 presentation | 84 | HTML assembly: `assemble.py`, section builders in `pages/`, helpers in `components/`, payload, validation |
| `interpret/` | L3 presentation | 21 | Local-model interpretation: the batched engine, and `legacy/` (the per-category and per-module path the main report uses) |
| `pipeline/` | L4 orchestration | 33 | One run as 28 ordered stages (`ARCHITECTURE.md` section 3) |

## Outside the product

| Path | What it holds |
|---|---|
| `tools/` | 249 modules in groups (`builders/`, `audit/`, `dev/`, `release/`, `demo/`, `benchmark/`, `research/`, `run/`); `python genomelens.py tools` lists them. Old `tools/<name>.py` paths are aliases |
| `scripts/` | Sample builders, CPIC refresh, a personal-run shell helper |
| `tests/` | 1233 test files (`tests/README.md` gives the test count and measured time): `unit/` (1161 files, flat), `fixtures/`, `registry/`, `lifetime/`, `snapshots/`, `survival/`, `golden/` |
| `validation/` | Freeze and parity records; `production_reachability.json` (which modules run in production) |
| `docs/` | Methods and reference docs, `evidence/` audits and ledgers, `research/` dossiers, `routes/` product route records, `samples/`, `public_demo/`, `hor-pgx-deep-dive/` |
| `data/` | Shipped reference data and JSON registries; [`data/SNP_DATABASE.md`](data/SNP_DATABASE.md) describes the curated variant catalog and `data/PROVENANCE.md` where each file came from |
| `cpic_data/` | Vendored ClinPGx export (CPIC guideline annotations and variant JSON), CC BY-SA 4.0 (`cpic_data/LICENSE.txt`); the CC0 CPIC tables are in `data/cpic_cc0/` |
| `reference/` | Downloaded reference data (git-ignored; created by `setup.py`) |
| `data_manifests/`, `examples/`, `artifacts/` | Download manifests; synthetic examples; public benchmark artifacts |
| `runs/`, `private_runs/`, `benchmarks` | Local run outputs and a link to benchmark fixtures. Not product code; never commit personal data here |
| `.github/`, `.githooks/`, `.pre-commit-config.yaml` | CI (runs on `main` and pull requests), the privacy pre-commit hook |

## Top-level documents

Elsewhere, a document that opens with **Historical record** describes the program as it was on the date it gives, and one that opens with **Evidence record** is still the cited source of a value or rule; in both, paths, line numbers and counts are as of that date.

| File | Status |
|---|---|
| `README.md`, `PRIVACY.md`, `PROVENANCE.md`, `LICENSE`, `ARCHITECTURE.md`, `INDEX.md`, `CONTRIBUTING.md` | current |
| `CHANGELOG.md` | restarted 2026-11-25: the v2.0.0rc1 entry (the first batch) by area, with every error fixed named by its ledger ID; below it, the 7.1.0 entry and older (nothing from September to November 2026) |
| `GLOSSARY.md` | current: the program's terms |
| `docs/WHAT_V2_CHANGES.md` | current: what v2.0 changes, in one page, for readers who have not followed the work (carried by the documentation site, audience `partner`) |
| `docs/decisions/DECISION_LOG.md` | current: every project decision (partly generated, `python -m tools.dev.decision_log`) |
| `tests/README.md`, `data/PROVENANCE.md` | current: the test suite and its tiers; where each data file came from |
| `docs/PORTFOLIO.md` | the page that opened the repository until 2026-11-22 (the HEOR story and the verification record), kept as written |
| `docs/history/` | the historical records below, moved from the repository root on 2026-11-22; indexed in `docs/history/README.md` |
| `docs/history/ALLELE-RECONCILIATION.md` | evidence record (2026-09-10) behind `data/allele_reconciliation.tsv`; its row counts and plan are dated. The table is rebuilt by `tools/builders/build_allele_reconciliation.py` |
| `docs/history/WIRING_MAP.md` | superseded by `validation/production_reachability.json` |
| `docs/history/GENOMELENS_FREEZE_MANIFEST.md`, `docs/history/HORMONE_PUBLIC_VALIDATION_FREEZE.md` | historical freeze records |
| `docs/history/PUBLIC_VALIDATION_STAGE2.md`, `docs/history/PUBLIC_VALIDATION_STAGE4.md`, `docs/history/PUBLIC_WGS_BLOODWORK_VALIDATION.md` | historical validation records |
| `docs/history/PUBLIC_VALIDATION_STAGE3.md` | superseded (Stage 4 withdraws its labels) |
| `docs/history/BAM-FIRST-AUDIT.md`, `docs/history/TARGET1-BAM-FIRST-DESIGN.md` | historical design documents |
