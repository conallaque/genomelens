# Data handling

> **Disclaimer.** For Research Use Only — Not for Clinical Decision-Making. Research-grade software, not clinically validated. Nothing here is medical advice: take any result to a practicing physician or a certified genetic counselor or clinical geneticist before acting on it. Provided as is and used at your own risk; the author accepts no liability for decisions made from these results (see LICENSE Sections 18–19). See [DISCLAIMER.md](../DISCLAIMER.md) and [LICENSE](../LICENSE) Sections 18–20.

What stays on your machine, what a run writes, where each file lands and how to remove it. This page is for the person who runs GenomeLens on a genome. It describes what the program does itself. The last section names the tests that hold each statement, and a statement they cannot hold says so. It is not legal advice and not a statement that the program meets any privacy law or standard: those are questions for counsel, and the program claims none of them ([Intended use](INTENDED_USE.md)).

## What stays on the machine

- **The genome and its findings** are read from the file you name and processed on this machine. The program has no upload step.
- **The model** that writes the interpretation text is a local Ollama model. A model name that marks a hosted model (`-cloud`, `:cloud` or `cloud/` in the name; Ollama forwards those to a hosted service) is refused before any connection is made, and before the input is read. A run with `--no-ai` uses no model.
- **The network.** The rehearsal of the personal command on the synthetic input completes with every connection that leaves the machine and every DNS lookup blocked and recorded: none was attempted. Downloads happen only when you ask for them. Setup fetches public reference files, and the local web page shows their sizes first and downloads nothing until you say yes.
- **The local web page** listens on 127.0.0.1 only and needs its session key on every request ([Local web page](LOCAL_WEB.md)).

What the program cannot control, and so does not claim: backups (Time Machine and others), cloud-synced folders, copies you make, the operating system's Trash and caches, other programs on the machine and, on a shared machine, an administrator account (what the program writes is owner-only, which does not hold against one). Not tested: a real genome run with the network blocked. The test above covers the rehearsal and its parts.

## What a run writes

A run writes its pages and data files into the folder `--output` names. With no `--output` that is the program's own folder (the checkout), where git ignores the files but they still sit inside the program: point `--output` at a folder outside the checkout ([Privacy rules](../PRIVACY.md)). Every file is personal: it holds the findings of the genome it was run on. The run's own index (`run_index.html`, `run_manifest.json`) lists them by name, in these groups:

<!-- run-files:start -->
| Group | Files |
|---|---|
| Start here | `start_here.html`, `personalized_plan.html`, `emergency_card.html`, `pgx_wallet_card.html`, `pgx_pharmacist_list.html`, `clinician_packet.html`, `narrative_report.html`, `carrier_report.html`, `genome_comparison.html`, `validation.html` |
| Economics | `economic_report.html`, `economics-findings-first.html`, `economics.html`, `economic_analysis.html`, `economic_genomics_summary.html`, `economic_heor_dossier.html`, `economic_payer_brief.html`, `economics-public.html`, `uncertainty.html` |
| Wellness and labs | `supplements.html`, `nutrition.html`, `exercise.html`, `longevity.html`, `bloodwork.html` |
| Ancestry | `ancient_dna.html` |
| Data files | `tier1_results.json`, `economics-payload.json`, `economics-reconciliation.txt`, `allergy.json`, `keratoconus.json`, `gene_detection.json`, `variant_watch.json`, `changelog.json`, `fhir_bundle.json` |
| Partner records | `partner_export.json`, `partner_export_v2.json`, `partner_summary.html` |
| About this list | `run_index.html`, `run_manifest.json` |
<!-- run-files:end -->

The main report (`report.html`, or the name `--output` gave it) is not in the table, and neither is the PDF that `--pdf` adds. `--pdf-desktop` also copies the PDF to the Desktop, a folder that macOS can sync to iCloud.

The index never lists the working files, which are as sensitive as the genome. Two are written beside `variant_watch.json` so that a later re-check can run without the genome: `carried_variants.tsv.gz`, every allele a person carries, and `readable_intervals.bed.gz`, the stretches the screen could read. The others are in the next section.

## Where files land outside the output folder

The **data home** is the folder named by `GENOMELENS_HOME` or, when that is not set, the checkout. An installed copy of the program refuses to run without it, so it never keeps anything in its install folder.

| Where | What it holds | Default place | What the program does about it |
|---|---|---|---|
| The web page's run folders | the files you upload, under their own file names (`inputs/`), the run's pages and `run.log` (`output/`; the log's first line is the command, input paths included), and `run.json` | `private_runs/web/<run id>/` in the data home, or the folder `GENOMELENS_PRIVATE_RUN_DIR` names | refuses a runs folder that is cloud-synced or that git would not ignore; its `web/` folder is owner-only (mode 700) |
| The library's run folders | `logs/`, `checkpoints/` and `artifacts/` of one run | `private_runs/<run id>/` | created owner-only (mode 700), the run folder and its three subfolders; ignored by git |
| The imputation cache | the genotypes imputed for a person (`--impute`), one file for each input file's content, reused by a later run of the same file | `cache/imputed_<16 hex>.parquet` in the data home | never removed by the program |
| The failed-categories list | the interpretation categories whose AI step failed, the model, the time, and the paths of the report and of the genome file | `failed_categories.json` in the data home | overwritten by each run; `--retry-failed` reads it |
| The work folder of a run from reads | aligned reads and called variants, the largest personal files the program makes | `~/fastq-work.nosync/<sample>`, or the folder `--work-dir` names | refused inside Desktop or Documents unless a folder in the path ends in `.nosync` |
| Read slices for the CYP2D6 and SMN callers | slices of the reads | the same work folder | the same refusal |
| A temporary folder | the imputation workspace: the chip as a VCF, the per-chromosome files, the imputed output | the system's temporary folder (`impute_...`), private to the process | removed when the run ends; if removal fails the run warns, names the folder and says it holds the person's genotypes |
| Two diagnostic files you can switch on | `GENOMELENS_PROMPT_AUDIT`: everything sent to the local model, the genetic context included; `GENOMELENS_DUMP_MT_INPUTS`: the economics step's inputs, with no lab values | where you point them | off unless you set them; put them outside the checkout |
| Reference data and tools | public files: the genome, ClinVar, scores, tools; and the position index the novel-variant screen makes beside a predictor table (`<table>.coverage.json`: the positions the public table has rows for, read from the table alone) | `reference/` in the data home; the tools folder | not personal data; an index that does not match its table is ignored, and deleting one only makes the next whole-genome run build it again |

## How each write is accounted for

Every place the program writes a file goes through one boundary, and a source scan fails if one does not (`emission_audit`). Four classes describe the run's data: `SYNTHETIC_PUBLIC`, `PUBLIC_REFERENCE`, `PRIVATE_PERSONAL` and `UNKNOWN`. A run must establish its class before it writes anything, and one that does not is refused; `UNKNOWN` is a declared class and is handled as personal.

Personal data may be written only where the run has accounted for the destination: `DECLARED_PRIVATE_ROOT` (a folder the run declared private when it started: the report's folder, the private run folders and the imputation cache), `REPO_GITIGNORED` (inside the checkout, at a path git ignores), `PROCESS_TEMPORARY` (a temporary folder private to the process) or `OPERATOR_ATTESTED_EXPORT` (a copy you asked for by name). Any other destination (`UNPROVEN`) is refused, not warned about.

The boundary does not read what a file contains: the writer declares it, and the declaration defaults to "may contain genomic or health data". A write under Desktop, Documents, iCloud Drive, Dropbox, Google Drive or OneDrive is allowed when you asked for it and is recorded as cloud-synced; a file written there outside the report's folder (a PDF copied to the Desktop) is counted, never named, in the run index.

## Deleting a run

The program offers no secure erase, and the web page can remove a file you uploaded to a run but not a whole run. By hand:

1. Stop the local web page if it is running.
2. Delete the run's files: for the web page, the folder `private_runs/web/<run id>/` (or in the folder you set); for a command-line run, the files the run index lists and the two working files above. Delete those files, not the folder, if the folder holds anything else: the index never lists a folder's other contents.
3. If you used `--impute`, delete `imputed_*.parquet` in the `cache` folder of the data home. The names are hashes of the input files, so they cannot be matched to a person by name; remove them all if you are unsure. The next `--impute` run rebuilds them, which takes 30 to 90 minutes.
4. Delete `failed_categories.json` in the data home: it holds the path of the genome file.
5. Delete the work folder of a run from reads (`~/fastq-work.nosync/<sample>` or the `--work-dir` folder).
6. Delete the copies you made: a PDF that `--pdf-desktop` put on the Desktop, anything you exported or shared, and the files you pointed the two diagnostic variables at.
7. Empty the Trash. The program cannot reach backups, the history of a cloud-sync service or Spotlight's index; check them yourself.

The command line reads the genome file you name and does not move, copy or delete it (not tested: that no code path ever does); what it derives from it is in the tables above. The web page keeps its own copy of what you upload, in the run's `inputs/` folder.

## What keeps a personal file out of git

- `.gitignore` names every page and data file a run writes, the private run folders and the imputation cache.
- The privacy guard refuses a commit that stages one ([Privacy rules](../PRIVACY.md) names it): a run's files by name, genomic files by extension, everything in the three private run folders (`private_runs/`, `analysis_runs/`, `.genomelens_runs/`), the imputation cache and the failed-categories list. It matches structure only and holds no value. It runs as a pre-commit hook once you have told the clone to use it (`git config core.hooksPath .githooks`); a fresh clone is not guarded until then.
- Structure tests keep these lists in step with what the program writes, so a new page or data file (html, json, txt or pdf) fails until both cover it.

## What this page does not say

- It makes no claim about HIPAA, GINA, state genetic-privacy law or any standard, and no claim about consent or ethics review for other people's data: those are for counsel.
- The program does not encrypt what it writes. Turn on the operating system's disk encryption. A run of a person's data writes owner-only: the run folders are mode 700, and every file the program writes, or a PDF renderer or the imputation cache writes for it, is mode 600 (the web page's `web/` folder was already mode 700). The folder you name with `--output` is yours: the program makes the files in it owner-only and does not change the folder's own mode. A run of synthetic or public data keeps the system's default modes.
- It says nothing about a copy of your data that you made, shared or synced.

## Checks

The page's own test, `tests/unit/test_data_handling_e24.py`, recomputes the run-files table from the run index, finds every location, flag and environment variable the page names in the code, reads the class and trust names from the emission module, measures the permissions the page states, and asks the privacy guard and git what the page says they refuse. It also checks that every test named below exists. The behavior behind the other statements is held elsewhere:

- No model that leaves the machine: `tests/unit/test_privacy_mode.py::test_a_cloud_model_is_refused_even_on_a_localhost_endpoint`, `tests/unit/test_privacy_mode.py::test_a_failed_decision_blocks_the_read`, `tests/unit/test_privacy_mode.py::test_no_source_file_imports_a_cloud_client`, `tests/unit/test_model_transport_policy.py::test_no_model_call_site_was_missed` and, for `--no-ai`, `tests/unit/test_local_model_gate.py::test_a_no_ai_run_needs_no_model_and_does_not_ask_the_daemon`.
- The network: `tests/unit/test_offline_personal_run.py::test_the_synthetic_release_candidate_runs_offline` and `tests/unit/test_offline_personal_run.py::test_a_cloud_model_is_refused_before_any_socket_is_opened`.
- Downloads only on your yes: `tests/unit/test_local_web_data.py::test_a_download_needs_confirm_true_and_a_list_of_allowed_options_and_never_starts_otherwise` and `tests/unit/test_data_setup.py::test_the_api_reports_what_is_missing_and_starts_nothing_until_asked`.
- The local web page: `tests/unit/test_local_web.py::test_the_server_listens_on_loopback_only`, `tests/unit/test_local_web.py::test_the_page_needs_its_key_and_loads_nothing_from_elsewhere` and `tests/unit/test_local_web.py::test_a_cloud_synced_or_tracked_runs_folder_is_refused`.
- Every write through one boundary: `tests/unit/test_artifact_emission_boundary.py` (its source scan finds no bypass).
- What keeps a personal file out of git: `tests/structure/test_run_outputs_stay_private.py`, `tests/structure/test_imputation_cache_stays_private_e20.py`, `tests/structure/test_private_run_store_refused_e21.py`, `tests/structure/test_failed_categories_refused_e22.py` and `tests/structure/test_private_folders_agree_e23.py`.

<!-- SPDX-FileCopyrightText: 2026 Conall R. Aque -->
<!-- SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0 -->
<!-- Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19). -->
