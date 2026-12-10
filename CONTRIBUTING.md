# Changing GenomeLens safely

> **Disclaimer.** For Research Use Only — Not for Clinical Decision-Making. Research-grade software, not clinically validated. Nothing here is medical advice: take any result to a practicing physician or a certified genetic counselor or clinical geneticist before acting on it. Provided as is and used at your own risk; the author accepts no liability for decisions made from these results (see LICENSE Sections 18–19). See [DISCLAIMER.md](DISCLAIMER.md) and [LICENSE](LICENSE) Sections 18–20.

Read `ARCHITECTURE.md` first. This page says how to check that a change did what you meant and nothing else.

## 1. Two kinds of change

| Kind | Example | Rule |
|---|---|---|
| **Behavior-preserving** (refactor, move, rename, docs) | splitting a function, moving a module, adding a README | Every report figure and every test outcome must be identical before and after |
| **Value change** | a new parameter value, a new pathway, a fixed formula | Its own commit, with the before/after numbers stated and the decision recorded in `docs/decisions/DECISION_LOG.md` |

Never mix the two in one commit. A reviewer must be able to see every value change on its own.

## 2. The checks

`python -m tools.dev.gate` runs every check below that the CI workflow makes, on this machine, and keeps a report (`build/ci/`; `--tier smoke|core|full`, `--list`, `--only`, `--skip`). GitHub Actions is not available to the project for now, so this is the gate (`docs/DISTRIBUTION.md`).

1. **Test suite** (`tests/README.md` gives its size and measured time):
   ```bash
   pytest -q --ignore=tests/unit/test_real_data_html_json_parity.py
   ```
   The ignored file is left out locally. It renders real-genome samples from a local cache (`~/.cache/genomelens/pubval`) when one exists, and local runs never read real-genome data, so it is left out; CI's plain `pytest -q` runs it against the frozen artifacts in `validation/PARITY_ARTIFACTS/` (it needs PyMuPDF). While you work, `pytest -m smoke` or
   `pytest -m core` runs a measured subset (`tests/README.md`); run the full suite before you commit. A new test file
   must be measured into a tier (`tests/README.md` says how). `python -m tools.dev.test_map <module>` lists the test
   files that import a module. `python -m tools.dev.fast_suite run` runs the full suite on several workers and
   `fast_suite compare` proves the report matches a serial one (`tests/README.md`, "Running in parallel").
2. **Golden synthetic run**. The repository's synthetic test genome, no local model:
   ```bash
   python analyze.py data/test_genome.txt --no-ai --output /tmp/golden/report.html
   ```
   This writes the files named in `validation/golden/synthetic_no_ai.sha256`. For a behavior-preserving change they must be identical to the recorded baseline once timestamps, the build id and the ClinVar release's date and row count are blanked (the weekly ClinVar refresh moves those two, which says nothing about the code). The tool does all of it:
   ```bash
   python -m tools.dev.golden check          # compares with validation/golden/synthetic_no_ai.sha256
   python -m tools.dev.golden check --keep /tmp/after   # keep the normalized files to diff against a run of the previous commit
   ```
   A change that adds report content (a new section) also changes the golden outputs: check it with `--keep` on the
   previous commit and on yours, diff the two folders, and confirm only what you meant changed. Then, and after any reviewed,
   intended value change, `python -m tools.dev.golden record`. The record depends on the locally installed reference data.

   A fresh clone has no reference data, and its run leaves out what needs it (the PGS Catalog scores, the ClinVar table
   details), so it has its own record. There, use `python -m tools.dev.golden check --bare`, which compares with
   `validation/golden/synthetic_no_ai_bare.sha256`. A value change re-records both: `record` in a checkout with
   reference data, and `record --bare` in a fresh clone of the same commit. Each mode refuses the other kind of
   checkout, and both refuse a checkout whose `reference/` links point at nothing.

   Before a push, `python -m tools.dev.two_way_verify HEAD OUTDIR --reference PATH/TO/reference` runs both kinds of
   checkout at once from the committed tree (the suite, the synthetic run and both golden checks, about 30 minutes);
   `--baseline` compares its suite with an earlier run's report (`python -m tools.dev.junit_compare BEFORE.xml
   AFTER.xml` does that alone). `python -m tools.dev.ci_local JOB` runs a CI job's shell steps here, as CI writes them
   (`--list` names the jobs).
3. **Structure ratchets**: `tests/structure/test_structure_ratchets.py` fails on any new upward import, any new import cycle (module-level imports between product modules in `core/`, `risk/`, `pgx/`, `wellness/`, `ancestry/`, `econ/`, `report/`, `interpret/` and `pipeline/`; imports inside functions and under `if TYPE_CHECKING:` are left out, and each cycle is recorded as its import edges, so `import_cycles` lists the existing ones), any new product import of `tools/` or `tests/`, any new function over 300 lines or module over 1,500 lines, a new module without a docstring, or a new copy of a model constant (discount rate, willingness to pay, CPI, price year). The record is `validation/structure_ratchets.json`; when you remove a problem, lower it with `python -m tools.dev.code_metrics --write`.
4. **Privacy hook**: `.githooks/pre-commit` runs `tools/dev/privacy_guard.py` on every commit, but only once the clone is told to use it. A fresh clone is not, so run `git config core.hooksPath .githooks` once, before your first commit (`PRIVACY.md`). Do not bypass it. The guard refuses every page and data file a run writes, and `.gitignore` ignores them; `tests/structure/test_run_outputs_stay_private.py` fails when a new output is covered by neither.
5. **Connection map**: after changing what a stage loads, saves or passes on, or which page builder a report step calls, regenerate `CONNECTIONS.md` with `python -m tools.dev.connections` (`tests/structure/test_connections_fresh.py` fails until you do). If the change makes a stage change, in place, a value an earlier stage made, refresh the traced run first: `python -m tools.dev.connections_trace --write` (about a minute; `GENOMELENS_GOLDEN=1` runs its check in the suite). When a stage edits a document's text after it is built, or a tool writes a data file the program reads, declare it in `tools/dev/connections_seams.py` (`tests/structure/test_connections_seams.py` checks that each declaration still matches the code).
6. **Sources**: a new citation (a PMID, a DOI, a fee-schedule code) belongs in the reference sheet: run `python -m tools.dev.sources_index --fetch` to look up any new PMID on PubMed and regenerate `docs/reference/SOURCES.md` (`tests/structure/test_sources_index_fresh.py` fails until you do; it runs offline, so a PMID not yet looked up shows as such instead of failing). Check `docs/reference/sources/audit.md` for a citation whose author or year disagrees with PubMed.
7. **Labels**: cite code by function name, not `file.py:123` (`tests/structure/test_line_citations.py` rejects citations into moved code). A module that does not run in production carries a `Status:` line; after a move, regenerate them with `python -m tools.dev.status_lines` (`tests/structure/test_status_lines.py`). A stage's `Reads:` and `Writes:` lines must name exactly what it loads and saves (`tests/structure/test_stage_docstrings_match_code.py`).
8. **Contracts**: when a producer adds, removes or retypes a key of a contracted value, update its `TypedDict` in that package's `contracts.py` (one comment line per key: meaning, units, when it is missing). `tests/structure/test_contracts_match_runs.py` compares the contracts with `validation/contract_shapes.json`; refresh the synthetic block with `python -m tools.dev.contract_shapes --write` (about a minute; `GENOMELENS_GOLDEN=1` checks it in the suite). The public-genome block is refreshed only by an explicit run on a public genome (`--genome PATH --label NAME`, outputs deleted). `python -m tools.dev.type_ratchet` counts mypy errors over `pipeline/` and the contracts; lower the record with `--write` when you remove some.
9. **Economics code**: the golden run reaches only about 60% of the largest economics files, so a behavior-preserving change in `econ/` (moving or splitting code) gets more checks:
   - **Result fingerprints**: before the change, `python -m tools.dev.result_fingerprints record` (the full suite, about as long as a normal run; the record goes to `~/.cache/genomelens/`), then `python -m tools.dev.result_fingerprints stabilize RECORD`. Every function the change will move or split must be a target when the base is recorded (the five largest are by default; add others with `--target LABEL=module:qualname`): a target added afterwards has nothing to compare with. After the change, `python -m tools.dev.result_fingerprints check RECORD` reruns the test files that called a target and compares what each call returned; a moved function keeps its label, with its new place passed as `--target`.
   - **Coverage**: `python -m tools.dev.econ_coverage --check` (about 25 minutes) fails if the lines that neither the golden run nor the suite runs rose; `--gaps MODULE` lists them by function, and `--write` records an improvement.
   - **Invariants**: `tests/structure/test_econ_invariants.py` pins the curated table names that `params` discovers, the `CARRIER_VALUES` order and the pediatric tables after each revision pass; after an intended change, `python -m tools.dev.econ_invariants --write`.
   - **Mutation gate**: `python -m tools.dev.mutation_baseline --check` (about 90 seconds, with nothing else running: the gate edits files) compares the gate's table with `validation/mutation_gate.json` row for row.
   - **Area index**: after moving or renaming economics code, regenerate `econ/AREAS.md` with `python -m tools.dev.areas` (`tests/structure/test_areas_fresh.py` fails until you do). A new clinical topic gets its genes and terms in `tools/dev/areas.py`.
   - **Pediatric models**: after any change to `econ/research/pediatric_models.py`, rebuild the registry the program reads with `python3 -m tools.builders.build_pediatric_models` (`tests/unit/test_pediatric_registry_fresh.py` fails until you do).
   - **Model grade label**: every pediatric registry row and every other research-tier row prints one line under its value saying what its model rests on, from `econ/qualification/grade_labels.py` (the one reader), and the run's payload carries the table behind the lines (`model_grades`, printed in the HEOR dossier and the modeled-total section). The grade itself is generated into `data/pediatric_registry/research_grade.json` by the pediatric rebuild above; a new model needs a plain name in `PARAM_NAMES` (`econ/audit/research_grade.py`) for each input it can name, or `tests/unit/test_model_grade_labels.py` fails. A new renderer of a research value calls `report/model_grade_line.py`; `tests/unit/test_model_grade_every_surface.py` fails on a value printed without its line. The label says "not externally validated" and never "validated", following `econ/qualification/validation_record.py`.
10. **Program index**: `docs/reference/PROGRAM_INDEX.md` and the pages in `docs/reference/program/` are generated from the code by `python -m tools.dev.program_index` (about 6 seconds). Regenerate them after adding, removing or renaming a module, function, class or constant, changing a docstring's first sentence, an import, a citation or a decision ID, measuring a test into a tier, or editing a document they link into (the decision log, the economic-models pages, the sources sheet). Run it last, after the generators whose output it reads (`sources_index`, `decision_log`, `test_tiers`, `connections`). `tests/structure/test_program_index_fresh.py` fails until you do, and checks that every link reaches its anchor.
11. **Documents against the code**: a flag, a command, an environment variable or a default that a document names must be one the code has. `tests/structure/test_docs_flags_and_defaults.py` reads README.md, `docs/USAGE.md`, `docs/LOCAL_WEB.md` and every other page of the documentation site (a document marked `<!-- historical-record -->` is exempt), and fails when a command line names a flag its own parser lacks, a prose flag no file defines, a model called "the default" that is not the parser's (the default model is one constant, `PERSONAL_DEFAULT_MODEL` in `core/privacy_mode.py`), or a stated default (a port, the report file, an "off by default") that the code does not have. After changing one, fix the sentence, not the test; a flag that belongs to another program goes in the test's `OTHER_PROGRAMS` with its owner named.

## 3. Conventions (the target the restructure is moving toward)

- **Layers**: imports point down only (`ARCHITECTURE.md` section 5). Do not add a new upward import, even inside a function.
- **Product code never imports `tools/` or `tests/`.**
- **Size**: aim for modules under 800 lines and functions under 80. Do not grow a module that is already over 1,500 lines; add a new module instead.
- **Module header**: the first lines of every module say what it does, its layer, its inputs and outputs (with units and price year where relevant), and whether it runs in production.
- **One source per number**: read economic constants (willingness to pay, discount rate, CPI, price year) from `econ/parameters/params.py`; do not define a new copy.
- **Current behavior in code, history in the log**: comments describe what the code does now. Dates, audit rounds and project rulings go in `docs/decisions/DECISION_LOG.md`, with a short `# decision D-0xx` tag in the code if needed.
- **Tests named by behavior** (`test_partner_value_is_not_added_to_personal_total.py`), with the audit round or date in the docstring.
- **American English** in code, comments, strings and docs.

## 4. After moving or renaming a module

- Regenerate the reachability map: `python3 -m tools.dev.production_reachability --write`, then review the diff.
- Then the counts `ARCHITECTURE.md` quotes from it: `python -m tools.dev.doc_counts` (`tests/structure/test_doc_facts_fresh.py` fails until you do).
- Then the status lines: `python -m tools.dev.status_lines` (a module that moved in or out of production gains or loses its `Status:` line).
- Recording a project decision in a comment: give it a date, then `python -m tools.dev.decision_log` lists it in `docs/decisions/DECISION_LOG.md`.
- Regenerate the package README tables: `python -m tools.dev.package_tables`, and the stage table in `ARCHITECTURE.md`: `python -m tools.dev.stage_table` (`tests/structure/test_package_readmes_fresh.py` fails until you do).
- Then the program index: `python -m tools.dev.program_index` (`tests/structure/test_program_index_fresh.py`).
- Moving a module: `python -m tools.dev.move_modules --module OLD NEW --write` moves it, keeps an alias at the old path and fixes paths computed from `__file__`. Then run the suite: a test that reads the old FILE passes without checking anything, so plant a violation where the code now lives and confirm the test fails.
- Check `tools/dev/privacy_guard.py` if you moved anything under `tests/fixtures/`, `artifacts/` or `validation/`: it names those paths.
- The documentation site: a document that belongs in it is added to `tools/docs/pages.py`; `docs/DOCS_SITE.md` says how to build the site and what each audience may read.

## 5. Common tasks

Each recipe lists the files that change together. Finish every one with the checks in section 2, and regenerate the
generated documents in the order section 4 gives, the program index last.

### Add a curated variant (a row of `data/snp_database.json`)

1. Add the row, keyed by its current rsID. [`data/SNP_DATABASE.md`](data/SNP_DATABASE.md) gives every field. The risk
   and normal alleles are plus-strand GRCh38 letters; an allele a plus-strand genotype can never contain is refused at
   run time (`core.tier1.curated_letter_countable`).
2. Give it a position, so a whole-genome file with no rsIDs can match it:
   `python -m tools.builders.build_rsid_coordinates --only-missing` asks dbSNP for the rsIDs that have no row yet and
   adds them to `data/rsid_grch38_coordinates.tsv`. A row dbSNP merged into another rsID is a merge alias; use the
   current rsID instead.
3. Rebuild the tables derived from the database: `python -m tools.builders.refresh_dbsnp_alleles`
   (`data/dbsnp_alleles.tsv`), `python -m tools.builders.build_allele_reconciliation`,
   `python -m tools.builders.resolve_multiallelic_intent`, `python -m tools.audit.classify_ref_alt_swaps` (its TSV has
   Windows line endings: rewrite it only with this tool) and `python -m tools.audit.audit_coordinate_quality`.
4. A row that looks pathogenic but is a common association needs an entry in `core.curated_identity.ADJUDICATED`.
5. Tests: `tests/unit/test_curated_registry_positions.py` (every row placed or explained), the allele audit and the
   identity gate. A new row changes the synthetic report only when the test genome carries it; if the golden check
   moves, it is a value change (section 1).

### Add an economic pathway

1. Write the model in `econ/pathways/<area>/`, one module per clinical area. Every input goes in the parameter registry
   (`econ/parameters/params.py`) with its source, evidence tier and price year; read the willingness to pay, discount
   rate and price year from there.
2. Register what it values. A carrier or finding value is a `CarrierValue` row of `CARRIER_VALUES` in
   `econ/totals/modeled_total.py`, with its `decision_key`; the Alport block (`carrier_xl_alport_early_raas`) is a
   complete example. A gene-keyed pathway also gets its entry in `econ/pathways/gene_to_pathway.py`.
3. Declare the clinical topic (genes and terms) in `tools/dev/areas.py`, then `python -m tools.dev.areas`, and pin the
   new order with `python -m tools.dev.econ_invariants --write`.
4. Write its methods (`docs/pathways/ALPORT_METHODS.md` is the model) and its equations in
   `docs/reference/models/`.
5. It changes report figures: its own commit, before and after numbers, and a row in the decision log.

### Add a report section

The Biological intelligence markers section is a small, complete example.

1. The analysis, in its package: `risk/intelligence_markers.py` (`analyze_intelligence_markers`).
2. A stage calls it and saves the result: `pipeline/stages/clinical.py`, with the value added to its `Writes:` line and
   declared in `pipeline/context.py`. A later stage that reads it names it in its `Reads:` line.
3. The page builder, in `report/pages/`: `report/pages/intelligence_markers.py` (`build_intelligence_markers_html`),
   placed and given its navigation entry in `report/assemble.py`.
4. A typed contract for the value in the package's `contracts.py` if other code reads its keys.
5. Regenerate `CONNECTIONS.md` and the reachability map (section 4), then the program index. Tests:
   `tests/unit/test_intelligence_markers.py` is a template.

### Add a data file

1. Put it under `data/<area>/`. A file the program builds from a source gets a builder in `tools/builders/` that writes,
   in the file (a `_meta` block or a `#` header), its source, version or retrieval date, license and the builder's own
   module name.
2. `.gitignore` refuses every `.csv`, `.txt` and `.vcf`: a data file with one of those extensions is allowed back in by
   its exact path, one line per file, never by pattern (`.github/workflows/ci.yml`, job `dna-guard`).
3. Record where it came from in `data/PROVENANCE.md`.
4. If a tool writes a file the program reads, declare it in `tools/dev/connections_seams.py`.
5. The program index lists it and every module that names it (`docs/reference/program/data.md`).

### Record a project decision

1. Add a row to the table in `docs/decisions/DECISION_LOG.md`: its ID (the next `D-0xx`), date, the decision with its
   before and after, the code it affects, the tests that enforce it, and the project's words.
2. Name the ID where the code carries it out, as `decision D-0xx` in a comment or docstring.
3. `python -m tools.dev.decision_log`, then `python -m tools.dev.program_index`, which links each ID to that code.

## 6. Personal data

No personal genomic data, lab results or run outputs in the repository, including the private one (`PRIVACY.md`).
Use the synthetic fixtures under `data/` and `tests/fixtures/synthetic/`, or the declared public genomes.

## Internal references in the text

Comments, tests and documents cite the project's internal records: defect-ledger ids (`E-123`), work-stream labels
(`Lane B`) and commit ids from the private development history. Those records are not part of this release, so the
references cannot be followed here. They are kept because they date and explain each decision.

<!-- SPDX-FileCopyrightText: 2026 Conall R. Aque -->
<!-- SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0 -->
<!-- Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19). -->
