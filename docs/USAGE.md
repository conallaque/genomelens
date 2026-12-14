# Running GenomeLens

> **Disclaimer.** For Research Use Only — Not for Clinical Decision-Making. Research-grade software, not clinically validated. Nothing here is medical advice: take any result to a practicing physician or a certified genetic counselor or clinical geneticist before acting on it. Provided as is and used at your own risk; the author accepts no liability for decisions made from these results (see LICENSE Sections 18–19). See [DISCLAIMER.md](../DISCLAIMER.md) and [LICENSE](../LICENSE) Sections 18–20.

Operational detail split out of the README on 2026-08-24. The README is the
overview; this is the manual. Nothing here was deleted — it was moved so the
front page could be read in three minutes instead of thirty-five.

Back to the [README](../README.md) · methods in [METHODS.md](METHODS.md)

---

## Quickstart

No bioinformatics experience needed. If you can copy-paste into a terminal, you can run
this. **Prerequisites:** Python 3.12+ (`python3 --version`) and your raw DNA file.

### 1 — Get your raw DNA file
- **23andMe:** Account → *Settings* → *Download raw data* → you get a `.txt` (or `.zip`).
- **AncestryDNA / MyHeritage / TellMeGen / FamilyTreeDNA:** each has a "download raw
  data" option in account settings → a `.txt`/`.csv`.
- **Whole genome:** the `.vcf` / `.vcf.gz` from your sequencing provider.

### 2 — Install (one time, ~2 minutes)
```bash
git clone https://github.com/conallaque/genomelens.git
cd genomelens
python3 -m venv .venv && source .venv/bin/activate
pip install -r requirements.txt
```

### 3 — Run it (fast path, no AI required)
```bash
# point it at wherever your file downloaded
python analyze.py ~/Downloads/genome.txt

open report.html          # macOS   ·   use  xdg-open report.html  on Linux
```
That's it — `report.html` opens in your browser with the full analysis (plus
`supplements.html`, `nutrition.html`, `exercise.html`, `personalized_plan.html`).
Add `--bloodwork labs.json` to fold in real lab values (this unlocks biological age
**and the full health-economics model**), or `--fhir` for an HL7 FHIR R4 bundle
(EHR-*format*-compatible; educational data, not a certified clinical record).

### 4 — Run it with the local AI (Ollama)
The local AI is **off by default**: a run makes no AI call unless you pass `--ai` or name a model with `--model`.
`--no-ai` is still accepted, so older commands keep working. Every AI block in the report opens with this line:
"Local AI interpretation: unverified, may contradict this report's findings; never use it for medical decisions."

The AI layer writes a plain-language interpretation of **every** section and powers an
offline Q&A chat — all running **locally**. GenomeLens itself sends nothing off your machine during analysis (see PRIVACY.md).
GenomeLens itself makes no network connection during analysis; the optional local AI runs through Ollama, a separate application, which may contact its own servers (for example to check for updates or model information) under Ollama's own settings and terms. See Ollama's documentation for its settings.

**a. Install Ollama** (free, one time) — download from
[ollama.com/download](https://ollama.com/download) (or `brew install ollama` on macOS),
then make sure it's running (open the Ollama app, or run `ollama serve`).

**b. Download a model** (one time):
```bash
ollama pull llama3.2:3b           # the default (2.0 GB)
ollama pull mistral-small:latest  # larger (14.3 GB); the model board also recommends it
```
The default is the model a run with `--ai` asks for when you do not pass `--model`, and `python analyze.py --help` names it.
`docs/evidence/LOCAL-MODEL-BOARD.md` compares the models installed on the author's Mac on the same prompts, with each
one's size. The model must be installed on your machine: a run stops before it reads your file when it is not, and a
cloud model is refused.

**c. Run — add `--ai`, or name a model with `--model` (which also turns the AI on):**
```bash
python analyze.py ~/Downloads/genome.txt --ai
# using a larger model instead of the default:
python analyze.py ~/Downloads/genome.txt --model mistral-small:latest
```

**d. Ask questions** — add `--chat` for an interactive Q&A grounded in your results:
```bash
python analyze.py ~/Downloads/genome.txt --ai --chat
```
The AI only ever sees your deterministic findings, and a guardrail rejects any number
it tries to invent (see [the interpretation module's reference](reference/program/interpret.md)).

> ### ⚠ Important — read before using the chat
>
> **This is not medical advice, and the AI is not a doctor or a genetic counselor.**
>
> - The chat assistant is an **educational tool only**. It cannot diagnose, cannot
>   prescribe, cannot interpret your results clinically, and must **never** be used to
>   start, stop, or change any medication, treatment, screening, or health decision.
> - **Language models make mistakes.** The grounding guardrail reduces fabricated
>   figures but **cannot eliminate error**. Anything the assistant says may be wrong,
>   incomplete, or misleading — including statements that sound confident and specific.
> - **Consumer and self-sequenced DNA data is not clinical-grade.** It carries false
>   positives and false negatives. A finding here is a *hypothesis to confirm*, never a
>   result to act on.
> - **A "clear" result does not mean you are not at risk.** Most disease risk is not
>   captured by this tool at all.
> - **Take every question or concern to a licensed physician and a board-certified
>   genetic counselor**, who can order accredited confirmatory testing and interpret it
>   in the context of your personal and family history. If you believe you may have a
>   medical emergency, contact emergency services immediately.
>
> By using this software you accept that it is provided for education and research
> **"as is", without warranty of any kind**, and that you are solely responsible for any
> decisions you make. See the [LICENSE](../LICENSE) and the disclaimers throughout this
> document.

### Reanalysis: what changed since your last run

Every whole-genome run writes `variant_watch.json` beside the report: the ClinVar-classified variants you carry, the ClinVar release that
answered, the engine version and your file's hash (never the genome itself). `python setup.py --clinvar` refreshes ClinVar (about weekly)
and keeps the release it replaces in `reference/clinvar/archive/`. Later, re-run on the same file and point `--compare` at the earlier
run's `tier1_results.json`:

```
python analyze.py /path/to/your.gvcf.gz --no-ai --compare /path/to/earlier/tier1_results.json --output /path/to/new.nosync/report.html
```

The changelog labels each change by its cause: `CLINVAR_RECLASSIFIED`, `CLINVAR_NEW_RECORD` or `CLINVAR_DROPPED` (ClinVar's own, in
either direction), `ENGINE_CHANGE` (this program reads the site differently), `INPUT_CHANGE`, or `UNATTRIBUTED` (the earlier release was
not archived). `python3 -m risk.variant_watch old/variant_watch.json new/variant_watch.json` prints the same diff on its own.

Without the genome, `python genomelens.py reanalyze /path/to/earlier/run/folder` re-checks the earlier run's saved
`variant_watch.json` against today's ClinVar and writes `reanalysis.json` and `reanalysis.html` into that folder (`--no-write`
prints only). It cannot see a variant ClinVar had not classified when the run was made; re-running on the file can.

`python setup.py --clinvar` (or `--clinvar-refresh` to force it) also builds a **watch table**, every uncertain and conflicting ClinVar
record in every gene (about 2.5 million rows, 10 MB), in the same pass, as a separate file that no other part of the program reads. The report
lists the ones you carry under **Variant watch** as *not actionable, not findings*: most uncertain variants are later reclassified as benign, a
few become pathogenic, and `--compare` will say when one you carry moves, with the cause. A typical genome carries a few hundred.

The report's **What was checked, gene by gene** table counts, for each ACMG actionable gene, how many of ClinVar's known pathogenic sites
your file reads. Use the **gVCF** (the file with reference blocks, e.g. DRAGEN's `*.hard-filtered.gvcf.gz`) or pass `--callable-regions`:
a variants-only VCF cannot show what is absent, so its genes read "Not checked". Keep genome results in a folder ending in `.nosync`
if you do not want iCloud to upload them.

### Findings in genes with no model: literature dossiers

For a pathogenic finding in a gene that has no health-economic model here, the report shows a **draft literature dossier**: for four
topics (prevalence or incidence, penetrance or lifetime risk, treatment or screening effect, utilities or costs), sentences from PubMed
abstracts that state a number, each with its PMID, year and study type. **No cost or QALY is computed from them and none enters any total.**
They are drafts: in a hand check of 30 top candidates a little over half were on target (before the last two filters were added), the rest were about a related thing (a different
statistic, an adjacent condition), so read the source before relying on one. 196 genes are drafted (`data/literature_dossiers/`).

They are built beforehand, from public gene lists, by a separate tool that never reads a genome and is the only part that uses the network:

```
python3 -m tools.literature_dossier --genes SERPINA1:"alpha-1 antitrypsin deficiency"
python3 -m tools.literature_dossier --clinvar-top 150        # genes with the most well-reviewed pathogenic ClinVar records and no model
```

Your run only reads the finished files, offline, so the genes you carry variants in are never sent anywhere. Every quote is checked as a
verbatim excerpt (30 words at most) of the abstract the tool fetched; the PMID comes from the fetch record. Turning a dossier into a priced
model is a human step.

### Using a whole genome instead of a chip?
Same commands — just point at your `.vcf`/`.vcf.gz` and fetch the predictor tables once:
```bash
python setup.py --predictors                      # AlphaMissense + gnomAD + REVEL (~4 GB)
python analyze.py ~/Downloads/genome.vcf.gz        # add --chat / --bloodwork as above
```
If you also have the aligned reads (an indexed BAM or CRAM of the same sample, on the same reference as the VCF), add
`--bam`. The VCF still supplies the variant calls; the reads add evidence a VCF cannot: depth and allele balance at
ClinVar disease positions, copy number, short tandem repeats, HLA typing, mitochondrial heteroplasmy and haplogroup.
Only the loci in question are read, so a large file is queried in seconds. GRCh38 and GRCh37 files both work; the build
is read from the file.
```bash
python analyze.py ~/Downloads/genome.vcf.gz --bam ~/Downloads/genome.bam --output ~/reports.nosync/report.html
```
With an indexed BAM or CRAM and no VCF, give the alignment as the main input: variants are called from it first (hours
over the whole genome; `--genes-only` calls the screened gene spans in minutes), then the run goes on as above with the
alignment attached. The reference must be the FASTA the reads were aligned to (`--reference`; the installed GRCh38 by
default), with its chromosomes named the same way (`chr1` or `1`).
```bash
python analyze.py ~/Downloads/genome.bam --genes-only --output ~/reports.nosync/report.html
```
`--output` is the report FILE path (default `report.html` in the repository folder); the other outputs are written
beside it. `python analyze.py --help` lists every flag.
Disk/RAM/runtime for both input types are in **Runs on any laptop**, below.

> **Disclaimer.** Not medical advice. Educational and research use only.
> Genetic predispositions are probabilistic; environment, lifestyle, and
> chance dominate most outcomes. Confirm any clinically actionable finding
> with a licensed physician and a board-certified genetic counselor.

---


## Runs on any laptop — no expensive setup

GenomeLens deliberately **trades speed for accessibility**. The heavy analyses use
tabix-indexed lookups that *stream* the genome region-by-region instead of loading it
into memory, so the whole thing runs on an ordinary laptop — just slower. No
workstation, no GPU, no cloud, and every tool is free and open-source. Developed and
tested on an **Apple M5 / 24 GB**; runs on macOS or Linux, Apple Silicon or Intel.

| Input | RAM | Disk | Typical runtime |
|---|---|---|---|
| **Standard chip** (23andMe / AncestryDNA / TellMeGen, ~0.6M SNPs) | ~2–4 GB (fine on 8 GB) | **< 1 GB** (the tool itself) | **~30 s–1 min** deterministic (see the AI note below ↓) |
| **Whole genome (~30×, VCF)** | **~8 GB** recommended (ran comfortably within 24 GB) | **~2–5 GB** for the practical predictor set (AlphaMissense ≈0.65 GB + gnomAD AF ≈3 GB + ClinVar ≈11 MB) **+ room for your VCF** (≈0.5–2 GB) | **~2–10 min** deterministic (≈2 min on GIAB; see the AI note below ↓) |

- The whole-genome **Phase-3 predictor scan is the slow part** — it queries every
  carried variant — and that is the speed-for-accessibility tradeoff. It's also a
  **one-time cost**: results cache, so you re-report and re-interpret instantly.
- **CADD is the only large table** (~81 GB if you host it locally, non-commercial).
  It's optional — skip it, or let the analyzer query it remotely on public data. The
  commercial-safe set (AlphaMissense + gnomAD) fits in **under 4 GB**.
- A **chip file needs no extra downloads at all** — the predictor/ClinVar tables are
  only used for whole-genome input.
- **The local AI is by far the slowest part — and it's entirely your choice.** The
  times above are the fast **deterministic** report (the default; `--no-ai` is the same). Turning the AI on (`--ai`) runs a
  local LLM interpretation for *every* module plus the summaries — dozens of calls. This
  is true for **both** a chip and a whole genome (the AI interprets the same modules
  either way), so **with AI on, both take a long time** — the total is dominated by your
  model, not your data:
  - **Small model** (e.g. `--model llama3.1:8b`): roughly **20–60 minutes**.
  - **Large / unfiltered model** (e.g. a 30B): **2–4+ hours** on a laptop.

  It's a deliberate **speed-for-accessibility** tradeoff — and a **one-time cost** (results
  cache, so re-reports are instant). You control it: pick a smaller `--model`, use
  `--no-module-ai` to keep only the executive summary, or leave out `--ai` and read the
  deterministic report immediately. Times are on an Apple M5; older/lower-RAM machines are
  slower — but it still *runs*, which is the whole point.

Bottom line: **you don't need an expensive rig to analyze your own genome.** A regular
laptop, some patience, and disk space is enough, and GenomeLens itself sends nothing off the machine during analysis.


## Features

### Core analyses
- **Curated SNP catalog** — thousands of variants annotated for disease risk,
  drug response, traits, methylation, detox, hormones, and more.
- **APOE genotype** — Alzheimer's risk and lipid metabolism inference.
- **Y-DNA haplogroup** — recursive tree walker (Macro-K → N/O/Q/P/R) with full
  N-subclade hierarchy (M231 → N1a1a → L1026/Z1936) and migration narratives.
- **mtDNA haplogroup** — maternal lineage classification.
- **Pharmacogenomics (PGx)** — CYP2D6, CYP2C19, CYP2C9, VKORC1, TPMT, DPYD,
  SLCO1B1, UGT1A1, HLA-B*57:01 etc. CPIC phenotypes + drug-level recs.
- **Polygenic Risk Scores (PRS)** — 20+ panels (CAD, T2D, breast/prostate
  cancer, Alzheimer's, …) with percentile, tier, and confidence.
- **Expanded PGS Catalog** — additional published polygenic scores.
- **Carrier status** — autosomal-recessive screening (CF, HH, FV Leiden, …).
- **Compound heterozygosity** — cross-variant interaction detection.
- **Trait predictions** — 100+ traits (eye, hair, taste, alcohol flush, …).
- **HLA imputation** — tag-SNP method for clinically relevant alleles.
- **Wellness predictions** — vitamin metabolism, sleep, fitness, stress.
- **ROH scan** — runs of homozygosity / consanguinity context.
- **Ancestry PCA + lineage cross-check** — global ancestry proportions from
  1000 Genomes, strand-aware and reconciled against the Y-DNA/mtDNA haplogroups
  (flags autosomal calls that contradict the deep paternal/maternal lineage).
- **Local ancestry painting** — chromosome-by-chromosome SVG ideogram.
- **Detoxification & environmental resilience** — Phase I/II xenobiotic handling
  (CYP1A1/1A2/1B1, GSTs, NQO1, EPHX1, NAT2), NRF2 antioxidant axis, and
  heavy-metal handling, with a wildfire-smoke resilience score + protocol.
- **Metal handling, oxidative defense & neurodegeneration** — LRRK2/GBA, HFE,
  G6PD, ATP7B, metallothioneins, ZIP transporters, catalase.
- **Gut-health panel** — FUT2 secretor status, lactase, histamine (AOC1), and
  related loci.
- **Top-prescribed-drugs screen + PharmGKB clinical annotations** — genotype
  actionability across the most common prescriptions.
- **Health economics** — modeled clinical/payer ROI for genomic interventions.
- **PheWAS** — phenome-wide biomarker percentile predictions (LDL, HDL, CRP,
  HbA1c, vitamin D, ferritin, testosterone, TSH, …).
- **Mendelian randomization** — causal-direction projections.
- **Genetic longevity** — biological-age proxy.
- **Reproductive simulator** — partner-by-partner offspring risk modeling.
- **Imputation** — Beagle 5.4 against 1000G Phase 3 (optional, ≈30-90 min).
- **QC** — callability grading, sex inference, file hash, format detection.

### V6 personalization modules
- **Comprehensive blood-work analysis** (`--bloodwork labs.json`) — two layers:
  (1) a clinical engine classifying ≈50 biomarkers against standard *and*
  functional/optimal ranges across 12 body systems, with ≈12 calculated markers
  (non-HDL, TG:HDL, ApoB:ApoA1, HOMA-IR, eGFR, transferrin saturation, NLR,
  FIB-4, …), genotype-aware interpretation (HFE, APOE, TCF7L2, MTHFR, GC, FUT2,
  ABCG2, UGT1A1, LPA), and per-system + overall health scores; and (2) the
  original genetics-vs-labs comparison flagging confirmed/partial/diverged rows
  with SD-scaled deltas.
- **Personalized supplement stack** — tiered (essential/recommended/optional)
  recommendations driven by methylation, vitamin, hormone, inflammation, and
  detox SNPs. Includes dose, timing, form, monthly cost, and interactions.
- **Personalized exercise programming** — ACTN3, ACE, COL1A1/5A1, PPARGC1A,
  IL6, BDNF, CLOCK driven power/endurance bias, injury risk, recovery speed,
  chronotype window, and a 7-day template.
- **Personalized nutrition plan** — FTO/TCF7L2/FADS/APOE-driven macro ratio,
  food emphasis/avoid lists, caffeine + alcohol + salt + lactose + gluten +
  methylation guidance, daily meal pattern.

### Clinical / portfolio outputs
- **HL7 FHIR R4 export** (`--fhir`) — clinically *actionable* finding **types**
  (PGx, carrier, HLA, APOE), genotype-derived and requiring confirmatory clinical
  testing, written as one plain HL7 FHIR R4 Bundle JSON for a genetic counselor or
  physician to review. It declares no profile of the HL7 Clinical Genomics guide,
  writes only LOINC codes looked up in LOINC 2.83, does not name the input file,
  and has not been tried in a receiving system. Not a certified clinical record.
- **PDF export** (`--pdf`) — paginated WeasyPrint render.
- **Emergency medical card** (`--emergency-card`) — one-page actionable summary
  for clinicians.
- **Narrative report** (`--narrative`) — warm, LLM-written prose summary.
- **Carrier-status standalone report** (`--carrier-report`).
- **Chat REPL** (`--chat`) — Q&A backed by local Ollama with full results
  loaded as context.
- **Compare runs** (`--compare prev.json`) — diff two analyses.

---


## Architecture

[`ARCHITECTURE.md`](../ARCHITECTURE.md) describes how a run flows: `analyze.py` checks the arguments and hands over to `pipeline.run_pipeline`, which runs the ordered stages in `pipeline/stages/`; each stage reads named values from the run context and writes its own. [`CONNECTIONS.md`](../CONNECTIONS.md) lists every value, where it is made and which page shows it.

---


## Installation

### 1. Clone

```bash
git clone https://github.com/conallaque/genomelens.git
cd genomelens
```

### 2. Python deps

```bash
python3 -m venv .venv
source .venv/bin/activate
pip install -r requirements.txt
```

`requirements.txt` minimally needs: `pandas`, `numpy`, `snps`, `scipy`,
`scikit-learn`, `requests`. Optional: `weasyprint` (PDF), `pysam` + Beagle 5.4
(imputation), and for lab PDFs `pypdf` (BSD-3-Clause) or `pdfminer.six` (MIT). `pymupdf` reads lab PDFs too and is
tried first when installed, but it is AGPL-3.0, so leave it out of any build sold or served to others unless it is
licensed; set `GENOMELENS_PDF_BACKEND=pypdf` to pin a permissive reader.

### 3. One-time data setup (≈3 GB)

```bash
python setup.py --all
```

Downloads 1000 Genomes reference data, GWAS summary statistics, and ancestry
PCA panels. Cached locally; subsequent runs are instant.

The data goes into `reference/` in this checkout, unless `GENOMELENS_HOME` names another folder: then everything a run
needs or keeps that is not code lives there instead, so a copy of the code installed elsewhere can share one set of data.
That is `reference/`, the private run folders (`private_runs/`), the imputation cache (`cache/`), the list of failed
interpretation categories (`failed_categories.json`) and, unless `GENOMELENS_TOOLS_DIR` is set, the external tools
(`tools/`). With neither variable set, the external tools go to `~/.genomelens/tools`. `GENOMELENS_PRIVATE_RUN_DIR`, when
set, still decides where private runs go.

```bash
export GENOMELENS_HOME=~/genomelens-data
python setup.py --all
```

### 4. (Optional) Local LLM via Ollama

```bash
brew install ollama          # macOS
ollama pull llama3.2:3b       # default model
ollama serve                  # in another shell
```

**Or a local OpenAI-compatible server.** A llama.cpp server or vLLM running on this machine can serve the model
instead of Ollama:

```bash
export GENOMELENS_MODEL_BACKEND=openai-compatible
export GENOMELENS_MODEL_ENDPOINT=http://127.0.0.1:8080   # the server's loopback address
```

Every model call, and the preflight before a run reads any input, then checks that the server runs weights on this
machine. A loopback address alone does not show that: a proxy on localhost can forward to a cloud service. So the
server is accepted only when it names, through its own API, a weights file or folder that exists on this machine and
holds at least 100 MB: llama.cpp's `/props` (`model_path`), or vLLM's `/v1/models` (the served model's `root`; start
vLLM with a local path, not a hub name). LM Studio names no path and is refused, as is any proxy, and cloud services
stay refused. One gap remains: a llama.cpp server started with `--rpc` sends work to other machines. It is refused
when its `/props` or its process arguments show it, which cannot always be read.

---


## Usage

```bash
# Basic — produces report.html
python analyze.py ~/Downloads/genome.csv

# Skip the AI tier (~3× faster, no Ollama needed)
python analyze.py genome.csv --no-ai

# Add imputation (one-time ~30-90 min, cached afterwards)
python analyze.py genome.csv --impute

# Generate a paginated PDF
python analyze.py genome.csv --pdf

# Medication review
python analyze.py genome.csv --medications "sertraline, ibuprofen, warfarin"

# Compare predictions to actual blood work
python analyze.py genome.csv --bloodwork labs.json

# Clinical EHR export
python analyze.py genome.csv --fhir

# All the bells and whistles
python analyze.py genome.csv --impute --pdf --carrier-report \
    --emergency-card --narrative --bloodwork labs.json --fhir --chat
```

The same analysis runs from a browser (`python genomelens.py web`), from another program on this machine
(`python genomelens.py serve`, a local API), or for many genomes at once (`python genomelens.py batch manifest.tsv`, one
genome per line, run one after another, their partner records collected in one `partner_batch.json`). See
[LOCAL_WEB.md](LOCAL_WEB.md).

### Choosing a report mode

`--report-mode` sets how much of the main report is written: `summary` (the findings, how far to trust them and what to do), `professional` (the clinical
evidence, pharmacogenomics, economics and references) or `comprehensive` (every section: the default, and the report as it always was). One run writes one
`report.html`; to keep two lengths, run again with another `--output`. A mode never changes a number or a grade, only which sections the report holds, and the
cover says which mode a file is. What each mode keeps, section by section, and how long each prints are in [REPORT_MODES.md](REPORT_MODES.md).

```bash
python analyze.py genome.txt --no-ai --report-mode summary --pdf
```

### `--bloodwork` formats

`--bloodwork` reads a JSON file like the one below, a lab report PDF, a structured health-record export (XML/CCDA), a
FHIR export of lab Observations (one resource, a Bundle, an array or newline-delimited JSON), or a CSV lab table with a
name column (Test, Name, Analyte, ...) and a value column (Value, Result), plus optional Unit, Date and Reference Range
columns. `core/bloodwork_ingest.py` decides by the file's content, not its extension, and the run log says which format
it read and how many markers it recognized.

Every value is converted to the unit the program's ranges use (for example glucose in mmol/L to mg/dL), and a unit the
program does not know for a marker is refused and listed rather than guessed. When one marker has several dated results,
the latest is used. A censored result ("<0.5") and a FHIR result that is not final are not read as measurements.

The JSON format:

```json
{
  "sex": "M",            "age": 41,
  "total_cholesterol": 210, "ldl": 142,     "hdl": 48,
  "triglycerides": 180,  "apob": 105,       "lp_a": 35,
  "fasting_glucose": 96, "hba1c": 5.7,      "fasting_insulin": 9,
  "crp": 2.4,            "homocysteine": 11, "uric_acid": 6.2,
  "alt": 28,             "ast": 24,          "ggt": 30,
  "bilirubin_total": 0.9, "creatinine": 1.0, "bun": 15,
  "tsh": 1.8,            "ferritin": 180,   "iron": 110, "tibc": 320,
  "vitamin_d": 22,       "vitamin_b12": 410, "folate": 12,
  "hemoglobin": 14.8,    "wbc": 6.1,        "platelets": 235,
  "neutrophils": 3.6,    "lymphocytes": 1.9, "magnesium": 2.0,
  "testosterone": 480,   "shbg": 32,        "omega3_index": 6.5,
  "systolic_bp": 128,    "diastolic_bp": 82, "resting_hr": 64
}
```

Every field is optional — supply whatever your panel reports and the rest is
skipped. Keys are case-insensitive and accept common synonyms (`ldl_c`, `hgb`,
`hb`, `b12`, `e2`, `sbp`, …). Adding `sex` and `age` unlocks sex-specific
reference ranges and the eGFR / FIB-4 calculated markers. Calculated markers
(non-HDL, TG:HDL, ApoB:ApoA1, HOMA-IR, transferrin saturation, …) are derived
automatically wherever their inputs are present.

**Biological age, AHA PREVENT 10-year cardiovascular risk, and 20+ literature-
cited composite indices** are computed automatically. For **longitudinal tracking**, pass a
history of dated panels and the report charts your trajectory over time:

```json
{
  "sex": "M", "age": 41,
  "history": [
    { "date": "2024-02-10", "ldl": 165, "hdl": 38, "hba1c": 6.0, "crp": 4.0 },
    { "date": "2025-03-01", "ldl": 105, "hdl": 52, "hba1c": 5.3, "crp": 0.9 }
  ]
}
```

The latest dated entry is the current panel; a value declared in `units` / `unit_system` (for example `"units": {"vitamin_d": "nmol/L"}`)
is converted for every entry.

#### Saying where the values came from

A labs file can say that some or all of its values are not laboratory results. The program reads three keys for this, each starting with an underscore:

- `"_synthetic_test_inputs": ["crp", "lymphocyte_pct"]`: these markers are made-up test values. `"_synthetic_test_inputs": true` says that every marker in the file is.
- `"_synthetic": "SYNTHETIC test labs; every number is made up"`: a sentence. It is read the way the program reads the words on a lab PDF page ("synthetic", "simulated",
  "placeholder", "test input" and the like; "NOT SYNTHETIC" is not a declaration), so a JSON file and a PDF that say the same thing are read the same way. When the
  sentence declares the data synthetic, every marker in the file is.
- `"_user_supplied_inputs": ["age"]`: these values were typed by the person, not measured by a laboratory.

A value declared synthetic is never read as measured. It does not reach the clinical panels, the count of measured markers, the longitudinal chart or any figure that is not
labeled a test result; the log line for the file counts it as synthetic, and the report's "What this report read" table says the file was declared synthetic as a whole.
Without any of these keys every value is read as measured.

Any other key that starts with an underscore is not read and is never a lab. The run says so in its log
(`WARNING: the bloodwork file has _name, which this program does not read; it changed nothing`) and names the key in the "What this report read" table, and the run goes on.
A declaration in a form that is not read (`"_synthetic": true`, which is not a sentence, or `"_synthetic_test_inputs": "crp"`, which is not a list) is named in the same way
and changes nothing: write the list, `true` or the sentence as above.

#### Vitamin D dose from your own labs

When a measured 25(OH)D is below 20 ng/mL, the supplement section computes the vitamin D dose from your level and your BMI instead of
printing a fixed range. Give your body size on the command line, or put `"bmi"` in the labs:

```bash
python analyze.py genome.vcf.gz --bloodwork labs.json --weight-kg 70 --height-cm 172
```

The dose is the point on the BMI-specific dose-response curve of Ekwaru 2014 (PMID 25372709; observational) that raises your level to 30 ng/mL,
capped at the 4,000 IU/day adult upper limit (anything higher is clinician-directed). Without a BMI the card keeps its fixed range and says why.
Weight and height are used for nothing else and are never printed in the run log; a run that gives either one is kept local-only by the
cloud-inference gate.

State the daily vitamin D dose you take with `d3_dose_iu_per_day`, once at the top level (your current dose) and/or inside each history entry
(the dose you were taking before that draw). Two or more dated 25(OH)D results with different stated doses give your own rise per 100 IU/day,
printed beside the computed dose as an estimate from n points. A missing dose is never assumed to be zero.

```json
{
  "d3_dose_iu_per_day": 2000,
  "history": [
    { "date": "2025-01-10", "vitamin_d": 15, "d3_dose_iu_per_day": 1000 },
    { "date": "2025-04-10", "vitamin_d": 18, "d3_dose_iu_per_day": 2000 }
  ]
}
```

A serum B12 of 200-300 pg/mL gets a "measure methylmalonic acid (MMA)" card instead of a product; below 200 pg/mL it is still a product.

---


## Output files

Every file is written beside the report named by `--output` (by default `report.html` in the repository folder).
`ARCHITECTURE.md` ("What a run writes") keeps the checked list of the files every run writes; the table adds the ones
that flags switch on.

| File | Trigger | Contents |
|---|---|---|
| `report.html` | always | The main report (Tier 1 + Tier 2 AI). |
| `tier1_results.json` | always | Machine-readable variant matches + summary. |
| `failed_categories.json` | AI run | Categories whose AI pass timed out — replay via `--retry-failed`. Kept in the checkout (or `GENOMELENS_HOME`), not beside the report. |
| `report.pdf` | `--pdf` | Paginated PDF of the main report. |
| `carrier_report.html` | `--carrier-report` | Standalone family-planning doc. |
| `emergency_card.html` | `--emergency-card` | One-page actionable summary. |
| `narrative_report.html` | `--narrative` | LLM-written prose summary. |
| `bloodwork.html` | `--bloodwork` | Comprehensive clinical panel (reference/optimal ranges, calculated markers, genotype-aware flags, system scores) + genetics-vs-labs comparison. |
| `economic_report.html` | auto | The six-page economic report. |
| `economic_analysis.html` | auto | The full model record behind the economic report. |
| `economics-payload.json` | auto | The structured economic result every economic page renders from. |
| `supplements.html` | auto | Tiered supplement stack with reasoning + chip gaps. |
| `exercise.html` | auto | Power/endurance bias + weekly template. |
| `nutrition.html` | auto | Macro ratios + food lists + daily plan. |
| `personalized_plan.html` | auto | **Master dashboard** synthesizing the four above. |
| `ancient_dna.html` | auto | A for-fun comparison with ancient genomes; never priced. |
| `fhir_bundle.json` | `--fhir` | HL7 FHIR R4 Bundle (DiagnosticReport + Provenance). |
| `changelog.json` | `--compare prev.json` | Diff vs. previous run. |

---


## Tech stack

- **Language:** Python 3.12+
- **Data:** pandas, numpy, scipy, scikit-learn
- **Genetics libs:** [`snps`](https://pypi.org/project/snps/) (file parsing),
  Beagle 5.4 (imputation), 1000 Genomes Phase 3 (reference panel)
- **AI:** Local Ollama runtime (`llama3.2:3b` default; any local chat model works, a cloud model is refused)
- **PDF:** WeasyPrint
- **Clinical export:** HL7 FHIR R4 + Clinical Genomics IG v2.0
- **Tested chips:** 23andMe (v3 / v4 / v5), AncestryDNA, MyHeritage, FTDNA,
  TellmeGen (Illumina GSA), Living DNA
- **OS:** macOS, Linux. Windows untested.

---


## Roadmap

- Additional PRS panels from PGS Catalog API
- Bring your own local model (an OpenAI-compatible server running on this machine; cloud services stay refused)
- Streamlit web UI for non-CLI users (still 100% local)

---


## Development

[`CONTRIBUTING.md`](../CONTRIBUTING.md) is the one place for how to change the code safely: the test command, the golden
check, the lint and type ratchets, the generated documents and the order to regenerate them. Read
[`ARCHITECTURE.md`](../ARCHITECTURE.md) for how a run flows and
[`docs/reference/PROGRAM_INDEX.md`](reference/PROGRAM_INDEX.md) for where each part lives. In short:

```bash
pip install -r requirements-dev.txt
pytest -q --ignore=tests/unit/test_real_data_html_json_parity.py   # full suite (the ignored file needs real-data fixtures)
pytest -m smoke                                                    # a measured fast subset (tests/README.md)
python -m tools.dev.golden check                                   # the synthetic report, compared with its recorded baseline
python -m tools.dev.lint_ratchet --check                           # lint findings per rule may only go down
```

[`tests/README.md`](../tests/README.md) gives the suite's current size, its tiers and its measured time.

### CI

[`.github/workflows/ci.yml`](../.github/workflows/ci.yml) runs on every push to `main`, on every
pull request, and on demand:

- **tests**: the full suite on Python 3.12 and 3.13, then an import of the
  CLI entry point and a full end-to-end report generation (`--no-ai`) from the
  committed synthetic genome, since a green suite alone does not prove the CLI starts.
- **lint and types**: ruff, whose finding count for each rule may only go
  down (`python -m tools.dev.lint_ratchet`, recorded in
  `validation/lint_ratchet.json`), and `mypy` on its configured set.
- **dna-guard**: asserts the `.gitignore` rules that keep genotype data out
  of the repository are still in place, that every tracked data file is one
  `.gitignore` names by exact path (or a synthetic fixture), that no file is
  tracked past an ignore rule, and runs the commit-time privacy guard over
  every tracked file.

`ruff format --check` is deliberately **not** gated: the formatter reflows
files, collapsing hand-aligned parameter tables and comment blocks that carry
most of this codebase's explanation.

### Extending it

*(The license is All Rights Reserved, so this is a note on how the code is organized rather than an invitation for pull requests.)*

A run is an ordered list of stages under `pipeline/stages/`, each a `run(ctx)` that reads named values from the run
context and writes its own (its docstring lists them, and a test checks the list). An analysis lives in its package
(`risk/`, `wellness/`, `pgx/`, `ancestry/`, `econ/`) and is called from a stage; its report section lives in
`report/pages/` and is placed by `report/assemble.py`. `CONNECTIONS.md` lists each value, where it is made and which page
shows it. The intelligence-markers section is a small, complete example: `risk/intelligence_markers.py` (analysis),
`pipeline/stages/clinical.py` (stage), `report/pages/intelligence_markers.py` (page),
`tools/builders/build_intelligence_markers.py` (its data file) and `tests/unit/test_intelligence_markers.py`.

**When adding genotype-based rules:**

- **Curated variants live in `data/snp_database.json`.** A new rsID also needs its GRCh38 position in
  `data/rsid_grch38_coordinates.tsv` (`python -m tools.builders.build_rsid_coordinates`) so whole-genome files without
  rsIDs can be matched; `tests/unit/test_curated_registry_positions.py` checks that every row is placed or explained.
  Use the shared dose and strand logic (`core/tier1.py`, `core/snp_registry.py`) rather than re-implementing it.
- **Surface gaps explicitly.** A silent `return []` when a variant is missing is indistinguishable to the user from
  "checked and absent". Say what could not be evaluated, as the QC page's "Not checked on this file" line does.
- **Document the variance-explained reality.** Common-variant polygenic
  predictions typically explain 5–20% of trait variance; phrase tier labels
  and thresholds accordingly. "Diverged" in `wellness/bloodwork.py` means "non-genetic
  driver dominating," not "the genetic prediction is wrong."
- **Add unit tests, and re-record the golden output when a figure changes on purpose** (`CONTRIBUTING.md` says how).
  `tests/unit/test_intelligence_markers.py` is a good template.

---

