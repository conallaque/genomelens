# The local web page

> **Disclaimer.** For Research Use Only — Not for Clinical Decision-Making. Research-grade software, not clinically validated. Nothing here is medical advice: take any result to a practicing physician or a certified genetic counselor or clinical geneticist before acting on it. Provided as is and used at your own risk; the author accepts no liability for decisions made from these results (see LICENSE Sections 18–19). See [DISCLAIMER.md](../DISCLAIMER.md) and [LICENSE](../LICENSE) Sections 18–20.

`python genomelens.py web` starts a page on this Mac, at `http://127.0.0.1:8765`, where you drop the files for a run,
fill in the details, run the analysis and open the reports. The page runs the analysis for you with exactly the options
it shows: what `python analyze.py` would run, started as its own worker process (`serve/worker.py`, so a bundled desktop
app can start it too). The code is `tools/run/web.py` (server) and `tools/run/web_page.py` (the page).

## Start and stop

```text
python genomelens.py web                                   opens the browser at the address it prints
python genomelens.py web --runs-dir ~/genomelens-runs      keep runs somewhere else (see "Where files go")
python genomelens.py web --port 8800 --no-browser          another port; print the address only
```

The printed address carries the session key once. The browser keeps it, so `http://127.0.0.1:8765` opens directly
afterward. Ctrl-C stops the server and any run in progress.

## A run

1. **Files.** Drop them on the page, or open "Use a large file where it is" and type a path. A path is not copied,
   which suits a large BAM or FASTQ. The page suggests what each file is from its name; change it in the file's menu.
   Index files (`.tbi`, `.bai`, ...) are kept beside the file they index, and so is an earlier run's
   `variant_watch.json`. To compare with an earlier run of the page, choose it under "Compare with an earlier run":
   its `tier1_results.json` is read where it is, so the comparison also finds the `variant_watch.json` beside it and says
   which changes are ClinVar's own reclassifications. An uploaded `tier1_results.json` alone cannot do that; the page
   says so before the run starts.
2. **Details and options.** Each field is one option of `analyze.py`. Its flag is shown beside it, a short hint under
   it, and the parser's own help under "Details". An empty field keeps the pipeline's default. AI is off (`--no-ai`)
   unless you choose a model installed in the local Ollama.
3. **Run.** The bar at the bottom of the window always shows what is missing or wrong and holds the Run button. The
   page checks the command with the pipeline's own parser, so a bad value is marked on its field with the parser's
   message. One run at a time; others wait. While a run goes, the page shows the stage it has reached ("Stage 12 of
   29: ..."), read from the line the pipeline logs as each stage starts and kept in the run's `run.json` (`progress`),
   so a run that stops says where; when it finishes, the reports are grouped and linked, and the exact command and the log are one click away. Earlier runs
   are listed at the bottom. Runs are started with `caffeinate -im`, so the Mac does not sleep during a run
   (`scripts/run_personal.sh` uses `caffeinate -dim`, which also keeps the display awake).

## Earlier runs: pick two to compare, run one again

The list of earlier runs at the bottom of the page (2026-11-28) does three things beyond opening a run.

- **Compare.** Each finished run has a box. Pick two and **Compare the two selected runs** shows what changed between them, the earlier one compared with the later: what about the two runs can explain a
  difference (the genome file, the program, the ClinVar release, another reference table, the options, each with what it can change), the headline figures side by side, the findings that are new, gone or
  changed, and every other field that differs, counted and grouped (`GET /api/compare/<run>/<run>`, "Comparing two runs" below). A finished run that was compared with an earlier one also has **What changed since
  the earlier run** in its own card. Dollar figures are labeled as the model's estimates, as the main report states them.
- **Run again.** **Run again** on a finished run asks for the report length (as before, summary, professional or comprehensive) and whether to compare the new run with this one, then opens a new draft with the
  same files and options, nothing copied (`POST /api/runs/<run>/again`, "Running again" below). The files and options are in the form, so anything can be changed before **Run analysis**. The list marks a run
  made this way "(run again)".
- **Report length.** A run writes one main report, so choosing another length is a run again; the page says so in the dialog, and that no number, verdict or evidence grade depends on it.

The views are plain structure for now (a table, lists and folds in the page's own style); `tests/unit/test_local_web_runs_views.py` pins what they need to work.

## What maps to what

| On the page | Option |
|---|---|
| Genome | the main input: a chip export (`.txt`, `.csv`, `.tsv`; `.zip` and `.gz` are read too), a VCF/gVCF, FASTQ R1, or an indexed BAM/CRAM given alone (Aligned reads with no genome file: variants are called from it first) |
| Bloodwork | `--bloodwork` (JSON, a lab PDF, or a health-record XML) |
| Other files | `--bam`, `--reference`, `--fastq-r2`, `--cnv-vcf`, `--sv-vcf`, `--smn-calls`, `--hla-typing`, `--copy-number`, `--callable-regions`, `--compare-genome`, `--compare` |
| About you | `--age`, `--sex`, `--weight-kg`, `--height-cm`, `--latitude`, `--ancestry` |
| Medicines | `--medications`, `--current-drugs`, `--planned-drugs` |
| What you already know | `--already-known` |
| AI interpretation | `--model` or `--no-ai`, `--no-module-ai`, `--narrative` |
| Reports | `--report-mode`, `--pdf`, `--carrier-report`, `--no-emergency-card` (when switched off), `--fhir` |
| About your files | `--assay-scope`, `--assume-build`, `--sample`, `--callable-regions-assembly`, `--callable-regions-source`, `--callable-regions-vouch-indels` |
| Sequencing reads (FASTQ, or a BAM alone) | `--genes-only`, `--threads`, `--sample-name`, `--work-dir` |
| Advanced | `--licensed-sources`, `--commercial-safe`, `--seed`, `--impute`, `--impute-min-r2`, `--age-source`, `--sex-source` |

Not on the page: `--output` (each run has its own folder), `--chat` (a terminal session), `--retry-failed` (it
repairs the report named in the repository-root `failed_categories.json`), and `--pdf-desktop` (it copies to the
Desktop, which syncs to iCloud). A test fails when the parser gains an option that is neither on the page nor in this
list.

## Where files go

Each run is a folder `<runs root>/web/<run id>/`:

- `run.json`: the files and what each is used as, the options, the command, the times and the exit code;
- `inputs/`: the dropped files;
- `output/`: the reports and `run.log`.

The runs root is `GENOMELENS_PRIVATE_RUN_DIR` when it is set, else `private_runs/` under `GENOMELENS_HOME` when that is
set, else `private_runs/` in the checkout the server runs from (ignored by git). So by default runs belong to that one checkout: set `GENOMELENS_PRIVATE_RUN_DIR=~/genomelens-runs`
or pass `--runs-dir` to keep them beside terminal runs. The server refuses a runs root in a cloud-synced folder
(Desktop, Documents, iCloud Drive) or one that git would track. Files are readable by your user only. Nothing deletes a
run; remove its folder when you no longer need it.

## The local API (`genomelens serve`)

`python genomelens.py serve [--port 8766] [--runs-dir DIR]` serves the same runs to programs on this machine: version 1
of a JSON API on 127.0.0.1, described by `GET /v1/openapi.json` (OpenAPI 3.1, generated from the routes the server
answers). It shares the run store and the runner with this page (`serve/runs.py`), one server per runs folder: a second
page or API server on the same folder is refused while the first runs.

- **Access.** Every request, reads included, carries the runs folder's key in the `X-GenomeLens-Token` header; the server
  prints it when it starts. A cookie is never accepted, a request for another address is refused, and so is a request a
  browser marks as sent from a page (`Origin`, `Sec-Fetch-Site`). Every response carries a Content-Security-Policy that
  loads nothing.
- **A run.** `POST /v1/runs` creates one; `POST /v1/runs/{id}/inputs` adds a file by its full path (used where it is,
  never copied; a role such as `dna_file`, or one suggested from the name); `POST .../preview` and `POST .../start` take
  the page's options and an earlier run to compare with; `GET /v1/runs/{id}` gives its state, the stage it has reached,
  its outputs and the end of its log; `GET .../outputs/{name}` gives one file; `POST .../cancel` stops it.
- **Partner records.** `GET /v1/analyses` gives the partner record (`genomelens_partner_v1`, the contract in
  `econ/partner/`) of every run that succeeded, newest first, each checked again against the contract: a record that
  fails is never served, and its run is listed under `not_available` with the reason, as are runs that failed, stopped or
  have not finished. `GET /v1/analyses/{id}` gives one. A record written under an earlier version (1.0) is served as it
  was written; `GET /v1/analyses/schemas/{version}` gives each version's JSON Schema. A record goes out with its run's
  id, finish time, batch and label, never the genome's file name or path.
- **First-run data.** `GET /v1/setup` says which reference data is missing (the GRCh38 genome, ClinVar, AlphaMissense,
  gnomAD, the PGS Catalog scores) and what each piece costs, taken from `setup.py`'s own check; it opens no connection and
  downloads nothing, and neither does the server on its own. `POST /v1/setup/start` runs `genomelens setup` for exactly
  the pieces the request lists in `options` (from the six the analysis reads; not Beagle's 3 GB, not CADD's 81 GB, not
  `--all`), and only with `"confirm": true`, once the person has seen what is fetched. One download at a time; its last
  output lines come back with `GET /v1/setup`, and `POST /v1/setup/cancel` stops it. The files go under
  `GENOMELENS_HOME` (or the checkout) as `setup.py` always puts them. `GET /v1/setup` also names `linked_folder`: the folder the
  person's own reference data is linked from, or `null` (the page makes that link, "If you already have the data" below); **while it
  is set, `POST /v1/setup/start` is refused**, because a download would write into the person's folder.
- An installed copy of the program runs `serve` only with `GENOMELENS_HOME` set, as every other command that touches
  data.

## A batch of genomes (`genomelens batch`)

`python genomelens.py batch MANIFEST [--options FILE.json] [--runs-dir DIR] [--no-dashboard]` runs every genome a manifest lists, one
after another, as runs of the same runs folder, and collects their partner records.

- **The manifest** is a text file with one genome per line: its path, or a label, a tab and its path (a relative path is
  read from the manifest's folder; blank lines and lines starting with `#` are skipped). The label is your own name for
  the sample; it comes back beside the record. Labels must be unique. Every line is checked before anything runs, and
  one problem (a missing or empty file, a file that is not a genome, a repeated label) stops the batch with every problem
  listed and nothing made. A genome is a VCF, a consumer-array text, CSV or zip file, an R1 FASTQ with its mate beside
  it, or an indexed BAM or CRAM alone, from which variants are called first (hours for a whole genome; the option
  `genes_only` takes minutes).
- **The options** (`--options`) are a JSON object of this page's options, by name (as in `/v1/openapi.json`), for every
  genome, checked with the pipeline's own parser first. Without a model the runs use no AI.
- **The runs** appear on this page and in `/v1` with their reports, their log, their batch and their label. One analysis
  runs at a time, and the batch holds the runs folder: it does not start while a page or API server uses the folder, and
  neither starts while it runs.
- **The result** is `<runs root>/batches/<batch id>/partner_batch.json`, rewritten after each genome, so an interrupted
  batch keeps what finished. For each manifest line it gives the line number, the label, the run and its state, and
  either the run's partner record, checked again against the contract, or why there is none. It names no genome file
  or path. The exit code is 0 when every genome has a record, 1 when one or more has none, 2 when the batch was refused
  before it started, and 130 when it was interrupted.
- **The cohort dashboard** (`dashboard.html` and `dashboard.json`, beside the result, written when the batch ends or is interrupted and at least one genome has a record; `--no-dashboard` leaves it
  out; `python -m serve.cohort_dashboard BATCH/partner_batch.json [--out DIR] [--min-cell N]` makes one from a result later) describes the cohort and no genome: how many analyses finished and with
  what status, source and build, how completely each gene panel was read, how often each decision came up with its economic states, and quartiles of its expected present values. There is no label, run,
  line, file name, path or hash in it, no row for a genome, no minimum or maximum, no free text a record carries, and nothing is added across decisions. A count below 5 (`--min-cell`, at least 3) is
  never shown as a number: it reads "fewer than 5", a count that leaves fewer than 5 outside it reads "all but fewer than 5", small categories are merged into "other" until no hidden count can be found by
  subtraction, a decision that comes up in fewer genomes is not listed, and quartiles need 10 values and a median alone 5. With fewer than 5 analyses it says the cohort is too small to describe. It is
  written as a genome-derived file under the runs root (`core/artifact_emission.py`), so it can be shown or sent without a person in it, but it is still in the runs folder and not in git.

## Comparing two runs

`GET /api/compare/<run>/<run>` (the page's own API, which needs the page's key) says what differs between two finished runs of the runs folder, the first being the one to compare from.
It reads each run's `economics-payload.json`, `tier1_results.json` and `variant_watch.json` (a record a run lacks, or one that cannot be read, is named and not compared) and answers in four parts:

- **why**: what about the two runs can explain a difference, each with what it can change: the genome file (only whether the two files are the same is said; the file's hash is never returned),
  the program's build and report format, the ClinVar release, another reference table the model reads (the checksum is named when a table has the same date on another file), and each option of the
  form that differs. These are candidates, not proven causes. When nothing recorded about the two runs differs and the results do, it says so: runs of the same program on the same file are meant to agree.
- **headline**: the report's published pair of totals (`qualified_economics.headline`: the evidence-qualified and the assumption-driven total, both labeled as model estimates) and some counts and
  labels, side by side, as the records state them. Nothing is added up here.
- **findings**: the findings that are new, gone or changed, found by the finding's own identity. For a changed finding the fields that matter (its figures, evidence, tier and action) are named with
  both values and the rest are counted.
- **other**: every other field that differs, grouped by field (list items written `[*]`) with a count and up to three examples; the biggest group first, the first 60 groups listed and the rest counted.

It uses the same engine as the change audit (`core/record_diff.py`), so the audit and the page cannot disagree about what a difference is. It is read from the two runs' own folders, returned to the
page and kept nowhere: nothing is written, no path and no hash is carried, and the server's log (method, path, status) holds none of it. A run that has not finished, has no results or is the same run twice
is refused with a message.

## Running again

`POST /api/runs/<run>/again` (the page's own API; body `{"report_mode": "summary"|"professional"|"comprehensive"|"", "compare": true}`, both optional) makes a new draft run with the files and the
options of a run that has finished (succeeded, failed, canceled or interrupted; one that is queued or running is refused), and returns it with the files it could not carry over under `skipped`.
**Nothing is copied.** A file that was uploaded to the earlier run is used where it is, in that run's own `inputs/` folder (the new run's file says `from_run`); a file given by its path keeps its path.
A file that is no longer there is left out and named. The earlier run's own comparison input (an even earlier run) is not carried over: with `compare` (the default) the new run compares with the run it
repeats, which is what "Compare with an earlier run" does by hand, and a run without results has none to compare with. `report_mode` changes how much of the main report the new run writes, the one thing
a run again is most often given: a run writes one main report, so another length is another run, and no number, verdict or evidence grade depends on it (`docs/REPORT_MODES.md`). The earlier run's record is
never changed, and the draft starts like any other: its arguments are built and checked by the pipeline's own parser when it is previewed or started. The run listing (`GET /api/runs`) says which run a run
repeats (`again_of`).

## Privacy

- The server listens on 127.0.0.1 only and answers only requests addressed to `127.0.0.1` or `localhost` on its port,
  so a web site that points its own name at this machine is refused.
- The session key comes once in the printed address, then lives in an HttpOnly, SameSite=Strict cookie, and the page
  sends it in a header with every change. Another site can neither read the page nor start a run. The key is kept in
  `<runs root>/web/.session-token`; delete that file and restart to issue a new one.
- The page and the reports are served with a Content-Security-Policy that allows no other origin, so nothing is
  loaded from the internet. Links in the reports (PubMed, DOIs) open only when clicked.
- The server's only other connection is to the local Ollama daemon (127.0.0.1:11434), to list the installed models.
- The pipeline is unchanged. With AI on it still writes `failed_categories.json`, which names the input file, at the
  repository root (ignored by git), as a terminal run does.

## The quick guide: a short guide for a first visit

The header has a **Quick guide** button, and the page opens the same guide by itself once, on a first visit. (It is not called "Start here" because each run writes a page of that name about its own results.) It is the browser's own dialog (Escape closes
it, and the page behind it is inert), and it says in plain words what the page does and what to do first: get the reference data once, add a raw DNA
file (or use the synthetic test genome), check the details if you like, run the analysis and read the reports; and that nothing is uploaded, that it is
not medical advice, where the results stay, and how to quit. It calls nothing and loads nothing. That it was shown is remembered in the browser's own
storage (`genomelens.start-seen`); a browser that blocks storage (a private window) just shows it again next time. The text is in `tools/run/web_page.py`
and is pinned by `tests/unit/test_local_web_start.py`, which also checks that every control the guide names is on the page.

## First run: the reference data

The analysis reads public reference data (the human genome, ClinVar, AlphaMissense, gnomAD and the PGS Catalog scores) that is not part of the
program. A checkout fetches it with `genomelens setup`; the desktop app (`docs/DISTRIBUTION.md`), and any fresh install, has none of it, so the
page opens with a **Reference data** card above the form whenever something is missing. It lists each piece with what it costs (the figures
`setup.py` states: the genome is about 0.9 GB to download and 3.1 GB on disk, ClinVar about 380 MB, AlphaMissense about 0.6 GB, the PGS scores about
200 MB), says where the files will go, and offers **Download what is missing...**. That button downloads nothing: it opens a question that names
what will be fetched and how large it is, and only **Yes, download** starts it (the request says `confirm: true`; the server refuses any other).
One download runs at a time, its last lines of output are shown on the page, and **Stop the download** ends it. The card is hidden when everything
is present, and a piece the page does not offer (the 3 GB imputation panels, CADD) is listed as "from a terminal: genomelens setup". The card
opens no connection by itself: `GET /api/setup` is a read-only check of the folders (`serve/data_setup.py`, the same list as `genomelens setup
--check`); `POST /api/setup/start` and `/api/setup/cancel` need the page's key like every other change. `genomelens serve` has the same routes
under `/v1/setup`.

**If you already have the data** (a checkout's `reference` folder, for one), the card also offers **I already have this data on this Mac**: type the
full path of the folder that holds it (the one named `reference`, or the one that contains it), and **Use this folder...** opens a question that
names the folder; only **Yes, use this folder** makes the link (`POST /api/setup/link`, `confirm: true`). GenomeLens makes **one link**, in the place it keeps
its own reference data (`<home>/reference`), pointing at that folder, and **writes nothing into the folder**: nothing is copied, moved or renamed
(`serve/data_setup.py::link_existing`, tested to leave the folder's files, sizes and times as they were). It refuses a folder with none of the
pieces the analysis reads (and leaves no link behind, or keeps the old one), refuses its own data folder, and never replaces a folder that holds files
in its own place (an empty folder and an earlier link it does replace). **While the data is linked, the page and the API download nothing**, because
a download would write into your folder: to add or update pieces there, run `genomelens setup` yourself in a terminal, or **Stop using this folder**
(`POST /api/setup/unlink`), which removes only the link. A link cannot be changed while a download is running.

**How old ClinVar is, and a way to refresh it.** ClinVar publishes a new release about once a week, and a desktop app has no weekly job (the user's own Mac has one), so
when everything is on the Mac the page says so in one line, with the release the data holds and its age ("ClinVar release of November 16, 2026 (8 days old)"; in the
warning color past 35 days), and offers **Check for a newer ClinVar...**. That only asks: it says that it asks ClinVar's public server (NCBI) for the date of its latest
release and downloads about 380 MB only when that is newer than the person's; only **Yes, check ClinVar** starts `genomelens setup --clinvar-refresh`, through the same
request as any download (`confirm: true`). The release is read from the metadata file beside the table (`clinvar_plp_grch38.meta.json`, else GRCh37's; the date NCBI gave
its file) by `GET /api/setup` as `clinvar: {release, age_days, rows}`, with no network. While the data is linked from a folder of the person's own, no refresh runs from
the page (the line is replaced by the folder's card, which carries the same date).

## Tests

```text
pytest -q tests/unit/test_local_web.py tests/unit/test_local_web_data.py tests/unit/test_data_link.py tests/unit/test_local_web_start.py tests/unit/test_clinvar_freshness.py tests/unit/test_compare_runs.py tests/unit/test_run_again.py tests/unit/test_local_web_runs_views.py tests/unit/test_cohort_dashboard.py --ignore=tests/unit/test_real_data_html_json_parity.py
```

They use only the committed synthetic genome (`data/test_genome.txt`) and lab values made up in the test. One test runs
the real pipeline end to end with `--no-ai` (about 10 seconds).

<!-- SPDX-FileCopyrightText: 2026 Conall R. Aque -->
<!-- SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0 -->
<!-- Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19). -->
