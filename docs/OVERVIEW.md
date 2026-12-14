# GenomeLens: full overview

The short front page is [README.md](../README.md). Everything else lives here, grouped by what you want to do.

**Use it:** [Quick start](#quick-start) · [No coding needed](#no-coding-needed-the-drag-and-drop-page-mac) · [What your data file can and can't support](#what-your-data-file-can-and-cant-support) · [How a run works](#how-a-run-works)
**Understand the results:** [What a run reports](#what-a-run-reports) · [Health economics](#health-economics) · [Pediatric and newborn screening](#pediatric-and-newborn-screening)
**Trust it:** [Verification](#verification) · [Benchmark against PharmCAT](../validation/public_truth/pharmcat_concordance.md)
**Extend it:** [Optional Scientific Integrations](#optional-scientific-integrations)
**Know the terms:** [Privacy](#privacy) · [License](#license) · [Acknowledgments](#acknowledgments)

---

> **For Research Use Only — Not for Clinical Decision-Making.**
>
> Research-grade software, not clinically validated. Nothing here is medical advice: take any result to a practicing physician or a certified genetic counselor or clinical geneticist before acting on it. Provided as is and used at your own risk; the author accepts no liability for decisions made from these results (see LICENSE Sections 18–19).

**A privacy-preserving genomic research engine that connects genetic evidence to the
decisions it may inform, their uncertainty, and their health-economic consequences.** Cost-utility
analysis, value of information and budget impact — computed on real genomic data,
entirely on your own machine.

[![tests](https://github.com/conallaque/genomelens/actions/workflows/ci.yml/badge.svg?branch=main)](https://github.com/conallaque/genomelens/actions/workflows/ci.yml)
![python](https://img.shields.io/badge/python-3.12%2B-blue)
![offline](https://img.shields.io/badge/offline-100%25%20capable-purple)
![genomic processing](https://img.shields.io/badge/genomic%20processing-local-purple)
![AI](https://img.shields.io/badge/AI-optional%2C%20local-purple)
![input](https://img.shields.io/badge/input-chip%20%2B%20whole--genome%20VCF-blue)
![license](https://img.shields.io/badge/license-GL--NCREL%201.0%20%28source--available%29-lightgrey)

GenomeLens supports 100% offline operation, including optional AI-assisted interpretation through locally installed Ollama models, once the required software, reference data and models have been downloaded. No internet connection is required during offline analysis.

> **Release:** GenomeLens v2.0, the first public release.

> **Not medical advice — educational and research use.** An illustrative
> decision-analytic model, not a formal economic evaluation.

[What a run reports](#what-a-run-reports) · [Pediatric and newborn](#pediatric-and-newborn-screening) · [No coding needed](#no-coding-needed-the-drag-and-drop-page-mac) · [Quick start](#quick-start) · [How a run works](#how-a-run-works) ·
[Health economics](#health-economics) · [Verification](#verification) · [Status](#status) · [Documentation](#documentation) ·
[Repository map](#repository-map) · [Privacy](#privacy) · [License](#license)

---

## What a run reports

**See it on a made-up person:** the [results](../results/) folder has a full run's reports as PDFs, with screenshots.

| Area | What you get |
|---|---|
| **Pharmacogenomics** | CPIC/DPWG star-allele calling across 217 drugs — which medications published guidelines flag for avoidance, dose adjustment or a poor response. **Never medical advice:** these results are not clinically validated; take them to a practicing physician or a certified genetic counselor or clinical geneticist before any medication decision. HLA typing for drug-hypersensitivity risk. Drug–drug and gene–drug interactions. |
| **Clinical risk** | ClinVar pathogenic/likely-pathogenic screen, ACMG actionable genes, carrier status, and an offline computational screen (AlphaMissense) for rare variants beyond ClinVar. |
| **Polygenic risk** | PRS and PGS Catalog scores with coverage and an ancestry-transferability caveat, plus PheWAS biomarker predictions. |
| **Gut health** | Lactase persistence, FUT2 secretor status, celiac HLA-DQ2.5/DQ8 tags, histamine/DAO clearance, NOD2 and IL23R. |
| **Fitness** | Power vs endurance lean, strength trainability, recovery speed, VO2max response, plus lift-level protocol cards and HR/FTP zones. |
| **Nutrition** | Macronutrient pressures, caffeine and alcohol handling, lactose and gluten, folate/B12 methylation, and a 30-day meal plan with a shopping list. |
| **Supplements** | A ranked stack with the genotype behind each entry, an evidence tier, what to avoid, and a monthly cost. |
| **Blood work** | Genotype-aware interpretation of a supplied lab panel — clinical *and* optimal ranges, biological age (Levine PhenoAge), AHA PREVENT 10-year ASCVD risk, and longitudinal tracking. |
| **Ancestry & lineage** | AIM-based population inference, Neanderthal and ancient-population affinity, chromosome painting, and Y-DNA / mtDNA lineage chains showing every branch point and where the chip runs out. |
| **Other panels** | Detoxification enzymes, metals and oxidative handling, immunogenetics, neurochemistry (COMT/MAOA/BDNF), urologic, addiction genetics, blood type, sleep and chronotype. |
| **Pediatric and newborn** | For a child's genome (give the age with `--age`), research models of child-onset conditions, each valued against usual care and labeled a research model, not clinically supported. Separately, newborn-screening program models compare four arms (no screening, today's screen, genome sequencing in place of the screen, and sequencing added to the screen); they read no genome and run as tools. See [Pediatric and newborn screening](#pediatric-and-newborn-screening). |
| **Recommendations** | A master plan tying it together: decade-by-decade priorities, behavioral protocols, a printable summary card to discuss with a clinician, and a plain-language summary of what to actually do first. |

**What these analyses cost when bought separately.** Each report includes a market-price section: typical U.S. self-pay prices (2026) for the separate consumer and clinical tests whose subject matter a run covers, with ranges, sources and weak-figure flags, shown next to the typical list price of one clinical-grade whole-genome test. These are market prices, not values: they enter no total. A GenomeLens report is research-grade output and is not a substitute for any clinical test or for genetic counseling.

Findings that have a **real signal but no proven intervention** carry no dollar value and
say so — a risk you cannot act on is reported as exactly that, not priced.

## Pediatric and newborn screening

GenomeLens has two kinds of pediatric economics, and keeps them apart.

- **Child-onset conditions, in a run.** When a genome carries a result that a pediatric model covers, the economics show
  that model: a lifetime model of the child's outcome against usual care, built from published figures, with its
  uncertainty interval, the inputs that move it most and its named scenarios. The models cover conditions including
  retinoblastoma, long QT syndrome, CPVT, neonatal diabetes, congenital hyperinsulinism, Li-Fraumeni syndrome (TP53),
  Gorlin syndrome, Marfan syndrome, NF1, NF2, tuberous sclerosis, von Hippel-Lindau disease, Wilson disease, Gaucher
  disease, Alagille syndrome, Dravet syndrome and GLUT1 deficiency.
- **Labeled as research.** Every pediatric model is shown as a research model, not clinically supported, and none is
  validated. RPE65 and AADC gene therapy are never shown as a headline.
- **Priced for the child's age.** Give the child's age with `--age` (whole years, 0 to 120); without it, the age comes
  from `--bloodwork` if one is given. Each model has an age rule: once usual care or the first event would come before
  a result could act, the model gives no value for this child, and the value for a result at birth is kept only as a
  labeled reference scenario. Carrier values are not computed below age 18, because every registered source models a
  person identified as an adult. `--age-source TEXT` marks the age as an assumption, and every age-dependent value is
  then labeled research.
- **Newborn screening programs, as tools.** The models in `econ/program/` value a newborn-screening program, not a
  person. For cystic fibrosis, PKU, MCAD deficiency, SCID, 5q spinal muscular atrophy, infantile-onset Pompe disease,
  infantile Krabbe disease and X-linked adrenoleukodystrophy in boys, they compare four arms: no screening, today's
  screen, genome sequencing in place of the screen, and genome sequencing added to the screen. A separate model covers
  maple syrup urine disease and the wider group of inborn errors of metabolism. With them come the parents'
  false-positive burden, a second-tier test optimizer and a probabilistic sensitivity analysis. They read no genome,
  no run calls them, and none of their figures reaches a personal report.
  `python -m tools.release.build_newborn_iem_model --out DIR` writes the inborn-errors model's page. The layout of the
  four-arm models' cost-effectiveness results, with their methods and every result embargoed until after ISPOR 2027:
  [docs/samples/newborn-screening-results-template.md](samples/newborn-screening-results-template.md).

Where each part lives in the code: [docs/reference/program/features/pediatric.md](reference/program/features/pediatric.md).
The models' equations, parameters and sources: [docs/reference/models/pediatric-and-conditions.md](reference/models/pediatric-and-conditions.md).

## What your data file can and can't support

| You give it | You get |
|---|---|
| **Chip export** (genotyping array) | Common-variant findings, drug-gene calls from the positions tested ("Indeterminate" where a defining position is missing), polygenic scores, ancestry. No ClinVar whole-gene screen; rare positives carry a false-positive note. |
| **Whole-genome VCF** (variants only) | Adds the ClinVar screen and rare-variant predictors. Some drug-gene calls are labeled estimates, because the file can't prove a missing position was read. |
| **Whole-genome gVCF** | The best single file: it records what was read, so "matches reference" is a reading, not a guess. |
| **+ alignment** (`--bam`, BAM or CRAM) | Adds CYP2D6 copy number and hybrids, HLA typing, repeat expansions, mitochondrial detail and other read-level checks. |

**Chip data:** give a chip as its text export, or pass `--assay-scope ARRAY` with a chip VCF; otherwise a chip VCF is read as
sequencing and gets the rare-variant screen. Do not rely on rare-variant findings from chip data.

Details, feature by feature, are in [docs/DATA-FILE-EXPECTATIONS.md](DATA-FILE-EXPECTATIONS.md). On one public person
(NA12878, a research array, not a consumer export), the chip reproduced 60 to 73% of the whole genome's risk-allele
findings and 11 of its 15 high-significance ones, with no chip-only finding. A low-confidence chip drug-gene call
can be wrong: confirm it before acting.

## No coding needed: the drag-and-drop page (Mac)

1. Install **Python 3.12 or newer** from python.org.
2. On this GitHub page, click the green **Code** button, then **Download ZIP**, and unzip it.
3. Open **Terminal** (Applications → Utilities → Terminal).
4. Type `cd ` (with a space), drag the unzipped GenomeLens folder into the Terminal window, and press Return.
5. Install once: `python3 -m pip install -r requirements.txt`
6. Start the page: `python3 genomelens.py web`. Your browser opens the page at `http://127.0.0.1:8765`; the address
   Terminal prints carries a one-time key, and after that the browser remembers it.
7. **Drag your genome file onto the page**, fill in the details, and click **Run**. Your reports appear as links when it
   finishes. GenomeLens itself sends nothing off your computer during the run; see [PRIVACY.md](../PRIVACY.md) for the
   optional AI and how to run fully offline.

To stop, press Control-C in Terminal. More detail: [docs/LOCAL_WEB.md](LOCAL_WEB.md).

## Quick start

```bash
pip install -r requirements.txt
git config core.hooksPath .githooks     # the privacy check: refuses genome files and run outputs
python analyze.py data/test_genome.txt --no-ai --output /tmp/genomelens/report.html
```

The synthetic test genome needs nothing downloaded and no local model. The local AI interpretation is off by default;
`--ai` (or `--model NAME`) turns it on, and its text is unverified: never use it for medical decisions. `python genomelens.py web` opens a local page
that runs the same analysis for you ([docs/LOCAL_WEB.md](LOCAL_WEB.md)). The core report needs no downloads;
`python setup.py --check` lists the reference data this machine has, and the script's other flags fetch what the
fuller analyses use (imputation, expanded polygenic scores, PCA ancestry, the reference genome). Every option is in
[docs/USAGE.md](USAGE.md).

**Optional predictor scores under non-commercial terms.** REVEL (`setup.py --revel`), SpliceAI (`setup.py --spliceai`, a manual download)
and CADD (`setup.py --cadd`, guidance only) are optional downloads you make yourself, under their own non-commercial terms. They are
not shipped or redistributed here. Without REVEL and SpliceAI the report says they are not installed and shows no score from them;
`setup.py --predictors --commercial-safe` fetches only the commercially licensed set. See [docs/USE-RIGHTS.md](USE-RIGHTS.md) (B4 to B6).

## How a run works

```mermaid
flowchart LR
    G["Genome file<br/>chip export · VCF / gVCF<br/>optional BAM / CRAM"] --> R["Read<br/>stages 1–5"]
    R --> I["Interpret<br/>stages 6–15"]
    I --> P["Price<br/>stages 16–21"]
    P --> W["Write<br/>stages 22–29"]
    W --> O["Reports<br/>HTML · PDF · JSON"]
```

| Phase | Stages | What happens |
|---|---|---|
| **Read** | 1–5 | Privacy classification and argument checks; load the genome and detect its build; with a BAM or CRAM, CYP2D6, HLA, repeat expansions, mitochondrial DNA and clonal hematopoiesis from the reads; VCF enrichment; an optional second-genome comparison and imputation |
| **Interpret** | 6–15 | Tier-1 lookup, APOE and haplogroups; QC, drug-gene calls, the carrier screen and polygenic scores; ancestry; the medication review; wellness and specialty panels; ClinVar clinical variants; supplements and novel-variant predictors; family planning; annotations |
| **Price** | 16–21 | Separate-arm valuation; per-finding health economics; value of information; the optional local-model interpretation; personal economics; research models and model audits, each shown beside its reason and never added to a total |
| **Write** | 22–29 | The main report and its consistency checks; documents and pages; the economics reports (findings first, the six-page report and its editions, and for a public genome a public form); the dashboard; the ancient-DNA page |

The stage-by-stage table, generated from the code, is in [ARCHITECTURE.md](../ARCHITECTURE.md#3-the-run-stage-by-stage).

## Health economics

Full derivations, equations and citations: [`docs/METHODS.md`](METHODS.md).
The report: [Economics report sample.pdf](samples/Economics%20report%20sample.pdf) ·
the payload it renders from: [`econ-payload-sample.json`](samples/econ-payload-sample.json) ·
the main report's opening pages: [Synthetic report opening pages.pdf](Synthetic%20report%20opening%20pages.pdf).
All three come from the synthetic test genome on the v2.0 code (December 10, 2026).
Every economic model's equations: [`docs/reference/ECONOMIC_MODELS.md`](reference/ECONOMIC_MODELS.md).

In it: cost and QALYs reported **separately** with the ICER *withheld* under dominance ·
a **double-counting correction** showing what naive addition claimed and how much came out ·
an **adherence discount** charged to benefit *and* ongoing cost · findings with no
registry-backed pathway shown as *"not yet standardized"* rather than assigned an invented
value · probability reported as a **count** — *"cost-effective in N of M
simulations"* — beside its 95% interval, because a bare percentage cannot be told apart
from a model whose parameters stopped varying.

**Cost-utility analysis.** Cost, QALYs, ICER and INMB reported separately. 3% discounting
on both costs and QALYs (0/3/5% in sensitivity). The ICER is **withheld** in the dominance
quadrants rather than reported as a negative number.

**Findings pooled, not summed.** Twenty-one finding sources feed the model and five route
onto the same cardiometabolic anchor. Summing the findings they produce claimed a risk
reduction above 100% — not a probability. Pooling is complement-of-products on the risk
scale with a correlated-signal penalty, and each condition's cost of illness is charged
once.

**Trial efficacy discounted to real-world effectiveness.** Adherence enters inside the
pooling product, keyed on what acting asks of the person rather than which organ is
involved. It is charged to the benefit *and* the ongoing intervention cost — but not to
the one-off test cost, which is why it moves cost-effectiveness at all.

**Uncertainty.** Probabilistic sensitivity analysis rebuilding the pools inside every
draw, a CEAC, a one-way tornado, EVPI, EVPPI and breakeven. An earlier version reported a
strategy cost-saving in 100% of simulations because the finding-level parameters were
pinned outside the loop.

**Cohort model.** Three-state state-transition model against US life-table mortality, with
`p = 1 − e^(−rΔt)` (never `r·Δt`), Simpson's 1/3 within-cycle correction verified
against a second implementation by the same author, and cohort-conservation checks.
Verified, not validated: no cross-validation against an independently developed
model and no external validation against observed outcomes has been performed.

**Budget impact**, on ISPOR conventions that deliberately differ from CEA: short horizon,
population-scaled, undiscounted, uptake phased in, reported PMPM.

**Provenance.** Every parameter carries a tier. `tier="assumption"` **may not** cite a
source — the registry fails to load if it does, which makes anti-assumption-laundering a
machine-checked rule rather than a promise. The main report shows only registry-backed
expected net monetary benefit; the older curated per-finding figures are kept in
the payload for audit and are no longer presented as comparable estimates.

**Provenance coverage.** Two populations, reported separately rather than blended: **54 of 77** registry parameters are sourced (70.1%), and **117 of 401** curated-table figures resolve to their own PMID, DOI or payment file (29.2%). In the drug and gene tables a figure counts only if its own source prints it, and a source that declares its own genre mismatch is not counted, whatever identifier it quotes. The model prints its own coverage instead of claiming "sourced".

## Verification

The things you can check without trusting the model's own output:

| Check | What it proves |
|---|---|
| `tools/markov_check.R` | Independent base-R implementation of the Markov cohort trace. If the Python and R answers disagree, something is wrong. |
| `econ/parameters/params.py` | The provenance registry. `tier="assumption"` **may not** cite a source — the loader rejects it. Grep for `tier=` to see exactly which parameters are sourced and which are not. |
| Consistency gate | The PDF renderer **blocks** on broken arithmetic identities — costs must decompose, QALYs must sum, the ICER must match. `test_pdf_blocked_on_arithmetic_violation` |
| Test suite | Includes `test_psa_without_rebuild_understates_uncertainty` (rebuilding pools inside each PSA draw widens the interval) and `test_stacked_findings_do_not_sum_their_risk_reductions` (eight CAD findings sum to 2.4 and must pool below that). `test_voi_no_silent_drops` is narrower than its name: it asserts that a finding whose *source label* is unrecognized is recorded as unvalued rather than dropped — it does not cover a finding lost upstream of the economics, or one routed to the wrong anchor. |
| `test_readme_cites_only_tests_that_exist` | Asserts every test name cited on this page resolves to a real test. |

**Drug-gene definitions and the optional benchmark.** Drug-gene calls use CPIC definitions (CC0) and positions taken
from published papers (`data/pgx_definitions/`); they do not read PharmVar data. The optional GeT-RM benchmark uses a
small PharmVar-derived table, `validation/public_truth/pharmvar_star_sites.json`. It ships under its own license:
CC BY-SA 4.0, and PharmVar's terms allow research use only, with no sale of the data. The notice is in
`validation/public_truth/pharmvar_star_sites.LICENSE.md`.

To refresh that table to a newer PharmVar release, first read PharmVar's terms
(https://www.pharmvar.org/terms-and-conditions); the build needs network access. You also need three inputs that you
fetch by hand, because the CDC GeT-RM site refuses scripted downloads:
- the GeT-RM consolidated pharmacogenomics table (XLSX) from the CDC GeT-RM page;
- the GeT-RM SMN1/SMN2 paper's PDF (Prior et al., J Mol Diagn 2021);
- the 1000 Genomes 3,202-sample pedigree list.

Then run
`python3 -m tools.benchmark.public_truth_build --getrm GETRM.xlsx --smn-pdf SMN.pdf --ped g1k_3202_ped.txt --fetch`.
The command rewrites the table and the CPIC phenotype table, and rebuilds the two GeT-RM truth tables from your inputs. The
scorer (`tools/benchmark/public_truth_score.py`) reads the table from that path. The benchmark's measured results are
in [validation/public_truth/pharmcat_concordance.md](../validation/public_truth/pharmcat_concordance.md).

## Status

The module and cohort figures are from November 22, 2026; the test count was rechecked on December 13, 2026.

- **Every economics module reaches a report.** 76 of the 82 economics modules that once ran only in tools or tests now
  run whenever they apply, through `econ/adapters/` (stage 21). Research results and model audits sit beside their
  reasons and never enter a total, a headline or an AI prompt (decision D-044).
- **Prices in 2026 US dollars.** The willingness to pay is $118,891.36 per QALY (D-038). Registry parameters are
  restated from the price year each source states (D-039), the reproductive cost tables from their own price years, and
  pages read their price-year labels and the genome test price from the registry. The 2026 price index is still
  preliminary, the mean of January to September 2026; a test fails if it is not re-recorded after January 31, 2027.
- **Public cohort.** All 50 public genomes (30 PGP-HMS individuals; 20 GIAB, Platinum and 1000 Genomes parents) ran end
  to end on November 17, each input checked against its hash.
- **Checks.** More than 21,000 tests pass locally (December 13, 2026), and the golden synthetic run and the economic invariants hold.

## Optional Scientific Integrations

GenomeLens leans on the work of the scientific community. These optional add-ons bring in public resources that other groups built and maintain. Each one is installed by a setup flag, runs only on your own machine, and changes nothing in a report until you install it. Credit for the data and methods belongs to the people and organizations named below. GenomeLens's own contribution is the code that reads them and where it places them beside a finding; its report logic and health economics are its own work. Nothing here implies a partnership with, or an endorsement, affiliation or certification by, any of them.

### Optional Scientific Integrations: evidence packs

Eight optional packs add gene-level and variant-level context beside findings the program already reports. They are off until you install them, all processing stays on your machine, and nothing is looked up on the web while a report is written. A pack never creates a finding, never changes a call, a status or a headline, and carries no economic value. A machine without the packs gets exactly the same report as before.

```bash
python setup.py --evidence-packs            # about 35 MB to download (26 MB of it GenCC's export), about 2.3 MB kept; skipped for a pack already installed
python setup.py --evidence-packs-refresh    # download them again
python setup.py --evidence-packs-from FOLDER   # install from files you saved in a browser (for a host that refuses a download); fetches nothing
python setup.py --check                     # lists each pack (installed, not installed, damaged, or refused by its license row)
```

`--all` includes `--evidence-packs`; a pack that cannot be installed under `--all` alone does not change its exit status, and asked for by name it does. Each download is pinned by SHA-256 in `core/evidence_packs.py`; the files go to `reference/evidence_packs/` (never tracked by git), and a record beside each names its source URL, version, retrieval date, size and SHA-256 (and the source file's own Last-Modified date where the server gives one). GenCC's export (about 26 MB) is read in once and the raw file is not kept; the site limits downloads to 20 per IP per day.

If a host refuses a download (an HTTP 403 bot challenge, a timeout, a web page in place of the file), the installer says so in plain words, names the file's address, installs nothing, keeps any copy already installed, and leaves no partial pack. Open the address in a browser, save the file under the name the message gives into one folder, and run `python setup.py --evidence-packs-from FOLDER`: each file is checked exactly as a download is (its pinned SHA-256, or its columns for a file the source rewrites in place), and a wrong file is refused. The installer's requests carry a plain description of the setup step as their user agent, not a browser's.

| Pack | What it adds | Where it shows | Source and terms |
|---|---|---|---|
| **ClinGen dosage sensitivity** | ClinGen's haploinsufficiency and triplosensitivity scores for a gene (a loss is read against the first, a gain against the second) | Beside the genes of copy-number and structural-variant calls on the condition pages and the ACMG clinical-variants page | ClinGen, CC0 1.0. "Clinical Genome Resource. https://clinicalgenome.org [date accessed]". Cite Rehm HL et al., N Engl J Med 2015;372:2235 and the ClinGen Consortium, Genet Med 2025;27:101228. The ClinGen logo is not used |
| **ClinGen gene-disease validity** | ClinGen's classification (Definitive, Strong, Moderate, Limited, Disputed, Refuted) and disease for a gene, with its mode of inheritance | Under each finding on the ClinVar clinical-variants page, and on a condition page that reports a finding | The ClinGen extract already in `data/clingen/` (no new download); `--evidence-packs` switches the display on. CC0 1.0, attribution as above |
| **Gene2Phenotype (G2P)** | The gene-disease pair with its allelic requirement, mutation consequence and molecular mechanism | Under a finding in a gene that is already reported (the same two pages) | Gene2Phenotype, EMBL-EBI, https://www.ebi.ac.uk/gene2phenotype; EMBL-EBI terms of use. Cite Thormann A et al., Nat Commun 2019;10:2373. The OMIM and MIM columns, which belong to a third party, are dropped when the file is read in and no OMIM data is kept |
| **MANE** | Whether the transcript a page names is the MANE Select or a MANE Plus Clinical transcript of its gene (release v1.5), and which one MANE Select is when it is not | The transcript note under each condition on the condition pages | NCBI and EMBL-EBI, no restrictions; the National Library of Medicine requests acknowledgment. Cite Morales J et al., Nature 2022;604:310 |
| **GenCC** | GenCC's harmonized classification (Definitive, Strong, Moderate, Supportive, Limited, Disputed, Refuted, No Known Disease Relationship) for each gene-disease pair, with the disease, its mode of inheritance and the submitters behind each classification | Under a finding in a gene that is already reported (the same two pages) | GenCC, the Gene Curation Coalition, https://thegencc.org, and its contributing submitters; CC0 1.0. Cite DiStefano MT et al., Genet Med 2022;24:1732. Disease names are MONDO's (CC BY 4.0). The export's OMIM identifier and title columns and the submitters' free-text notes are dropped when the file is read in; no OMIM data is kept |
| **ClinGen clinical actionability** (adult and pediatric) | ClinGen's overall score for each released gene-condition topic of the gene, in ClinGen's own notation, with the date it was released and ClinGen's record address for the topic. The exports hold no assertion field, so none is shown and none is derived from a score. No intervention, surveillance or treatment text is read or kept: the page says only that the ClinGen actionability report holds what each score rests on | Only beside a finding the program reports as pathogenic or likely pathogenic for the person: on the ClinVar clinical-variants page (a dominant gene's variant, or two recessive alleles) and on a condition page (a pathogenic finding in a dominant gene, or two alleles in a recessive one). Never beside a carrier, a limited-review finding, one marked not reportable, or one whose inheritance is not settled | ClinGen, CC0 1.0: "Clinical Genome Resource. https://clinicalgenome.org [date accessed]". Cite Rehm HL et al., N Engl J Med 2015;372:2235 and the ClinGen Consortium, Genet Med 2025;27:101228. The ClinGen logo is not used. The exports' outcome and intervention text, component scores, curators' names and OMIM numbers are dropped when they are read in (about 0.2 MB to download, about 14 KB kept) |
| **CIViC** (germline evidence) | Matched exactly, or by class, never by gene alone: exactly by gene and protein change (a frameshift only by its full notation), or by dbSNP number against the genotype in your file, which is printed beside the item; and by class for an item CIViC names "Mutation" (or by its gene alone), which matches a variant the program reports in that gene as pathogenic or likely pathogenic for you, or "Loss-of-function" or "Truncating Mutation", which matches only a frameshift, stop-gain or canonical splice-site variant of that kind (never a VUS, a carrier-only finding or a limited-review finding). A class match says so on the page: CIViC lists this evidence for the class in the gene, and the reported variant is named. Predisposing items show CIViC's evidence level (with CIViC's word for it), rating, disease, significance, evidence direction and citation as CIViC gives them; a common variant is labeled as a common-variant association, which typically has a small effect. CIViC's export has no field for the allele, so the page says plainly that it cannot say whether your genotype includes it and suggests no risk either way. Drug-response items show only the drug names, evidence level, disease and citation, labeled "Cancer-treatment evidence from CIViC" and ending "See the guideline for this drug and cancer type."; never the evidence statement, what the variant does for or against the drug, or any advice | Predisposing items: under a variant that a gene-detection table reports as pathogenic, and in the report's closing section "Variants in this file with CIViC evidence" for a genotype at a dbSNP number. Drug-response items: that closing section (a variant the gene screen read, or a genotype in the file), and the emergency card, category "Cancer Treatment Evidence (CIViC)", at evidence level A or B for a variant the gene screen read | CIViC, CC0 1.0, https://civicdb.org; cite Griffith M et al., Nat Genet 2017;49:170. Only evidence of a Rare or Common Germline variant is kept (never a somatic, N/A, unknown or mixed item): 552 of the release's 5,030 items, 480 predisposing and 72 drug-response (46 of them are class items: 43 drug-response, 3 predisposing). A frameshift's first residue only, a methylation, an insertion, a deletion or amplification, any other class name and a genotype never match; a drug-response item for a gene the pharmacogenomics module already covers is not used. Prognostic, Diagnostic, Functional and Oncogenic evidence and the evidence statements are dropped (4.3 MB to download, about 9 KB kept) |
| **Regional missense constraint** | The region of the variant's transcript that holds its amino acid, with the observed and expected missense counts, their ratio and the file's p-value for the region. A region with fewer than 20% of the expected missense variants is labeled as reduced missense tolerance, the one cutoff the cited preprint names; every other region is shown by its numbers alone. The table lists only transcripts in which regions of differing tolerance were found, so a transcript that is absent from it gets no line. The amino-acid position is build-independent, and a transcript is used only when the table's region edges agree with the program's own protein for it | Under a missense variant that a gene-detection table reports as pathogenic | Includes data from the gnomAD v2.1.1 release (regional missense constraint), under the gnomAD CC0 terms; cite Chao KR et al., bioRxiv 2024 (preprint). The table's genomic coordinates, gene ids and chi-square are dropped (2.2 MB to download, about 0.36 MB kept) |

License and use rows for each pack are E1 to E8 in [docs/USE-RIGHTS.md](USE-RIGHTS.md) and [THIRD_PARTY_NOTICES.md](../THIRD_PARTY_NOTICES.md).

### Optional Scientific Integrations: experimental assay scores (MaveDB)

**An optional table of laboratory measurements, from CC0 and CC BY 4.0 score sets only.** Multiplexed assays of variant effect (deep mutational
scans, saturation genome editing) measure, in a laboratory, how thousands of variants of one gene behave in one experiment: protein abundance,
enzyme activity, cell growth. [MaveDB](https://www.mavedb.org) is the public repository of those measurements, one score set per experiment. With
this pack installed, a variant the report already lists shows the score each matching set gives it, labeled as an experimental functional-assay score
with the set's URN, its license and its own publication, and, where the set's investigators published ranges for their scores, the label of the range
it falls in. A score is research evidence from a laboratory assay, not a classification: it never creates or changes a call, a status or a headline,
carries no economic value, and the scores of different sets are never combined. A machine without the pack gets exactly the same report as before.

```bash
python setup.py --mavedb            # about 33 MB to download (gzip-encoded), capped at 150 MB; a few MB kept; skipped when installed
python setup.py --mavedb-refresh    # download it again
python setup.py --check             # says whether it is installed
```

`--all` does not include `--mavedb`; ask for it by name. The installer reads MaveDB's public API for the genes the program reports on (the
gene-detection panel, the ACMG SF list and the ClinVar screen's other gene maps, and the pharmacogenetic genes), not the whole database. It keeps
only score sets whose MaveDB license is CC0 or CC BY 4.0, reads each kept set's own record again just before fetching its scores (a set's license can
change after publication), and leaves out sets under a data-usage policy of their own and any set that mixes in a drug-selection arm of an assay (its title, short description or method text names a drug), and protein-level sets of genes no page shows. Only scores MaveDB itself
maps exactly are kept: protein-level sets on the MANE Select protein (matched by gene and protein change on the MANE Select transcript, version exact),
nucleotide-level sets at the exact GRCh38 allele (single-nucleotide changes, shown only for a GRCh38 input). On a GRCh37 input only the
gene-detection rows can show a score (by protein change); the ClinVar cards and novel-variant rows name no protein change, so they show none. The table goes to `reference/mavedb/`
(never tracked by git), and a record beside it names every set kept, its license as read on the day of the install, its publication and what was
left out and why. Nothing is looked up on the web while a report is written. MaveDB's own code (AGPL-3.0) is not used, only its data.

| Pack | What it adds | Where it shows | Source and terms |
|---|---|---|---|
| **MaveDB assay scores** | The experimental functional-assay score of each matching MaveDB score set for a variant the report already lists, with the set's URN, license and publication, and the label of the investigators' own published range where the set has one | Protein-level sets: under the variants a gene-detection condition lists, by protein change on the MANE Select transcript (the one page that names a protein change), so only for the genes of that panel. Nucleotide-level sets (saturation genome editing and the like): by the exact GRCh38 allele, under a gene-detection condition, a ClinVar finding card or a novel-variant predictor row, for a GRCh38 input only. A protein-level set of any other gene (the pharmacogenetic genes among them) is not downloaded, because no page could show it; a nucleotide-level set of such a gene (CYP2C9, CYP2C19) can show on a GRCh38 novel-variant row, as assay context with no drug or dosing wording | MaveDB, https://www.mavedb.org, per score set: only CC0 1.0 and CC BY 4.0 sets are kept (CC BY-SA, CC BY-NC-SA and "Other" sets are skipped). CC BY 4.0 sets are credited beside each score with a link to the license and a note of the changes. Cite Esposito D et al., Genome Biol 2019;20:223 ([doi:10.1186/s13059-019-1845-6](https://doi.org/10.1186/s13059-019-1845-6)) and Rubin AF et al., Genome Biol 2025;26:13 ([doi:10.1186/s13059-025-03476-y](https://doi.org/10.1186/s13059-025-03476-y)), and each score set's own publication |

License and use rows for the pack are M1 in [docs/USE-RIGHTS.md](USE-RIGHTS.md) and [THIRD_PARTY_NOTICES.md](../THIRD_PARTY_NOTICES.md).

### Optional Scientific Integrations: archaic-segment markers (Sprime)

**An optional table for the Deep Ancestry section, under CC BY 4.0, GRCh37 only.** The Deep Ancestry section already checks a small curated panel of
Neanderthal-tagged variants. With the archaic-segment table installed it also counts how many alleles your file carries at the variants that
the Sprime method (Browning et al., Cell 2018;173:53-61, [doi:10.1016/j.cell.2018.02.031](https://doi.org/10.1016/j.cell.2018.02.031)) called as
putatively archaic-derived in 1000 Genomes populations outside Africa and in Papuans, and lists the regions where most of the variants it reads carry one.
It also splits that count by which sequenced archaic genome carries the same allele, using the dataset's NMATCH and DMATCH columns: the Altai Neanderthal
genome only, the Altai Denisovan genome only, both, or neither or not comparable ("notcomp", where a genome is filtered at the site for quality). A match
means that genome has the same allele at that site. It does not by itself show which archaic population an allele came from.
It is population-history information only: it is not an ancestry percentage, ranks no group, and says nothing about health or traits. Nothing in the
economics reads it.

The call files are the dataset "Sprime results for 1000 Genomes non-African populations and SGDP Papuans"
([Mendeley Data, doi:10.17632/y7hyt83vxr.1](https://data.mendeley.com/datasets/y7hyt83vxr/1), CC BY 4.0, 20 archives, 49.5 MB). Its file links are behind the host's bot
challenge, so `setup.py` cannot fetch them and you download them yourself:

1. Open the dataset page in a browser and choose "Download All".
2. Build the table from what you downloaded (a folder of the twenty `*_sprime_results.tar.gz` files, or the zip):

```bash
python setup.py --archaic --archaic-from ~/Downloads/<the folder or the zip>
```

The installer checks each archive against the size and SHA-256 the dataset lists. It then merges the twenty populations into one table of autosomal single-nucleotide sites
(`reference/archaic/sprime_grch37.npz`, never tracked), with each site's NMATCH and DMATCH values. A site whose files give different values would be stored as not
comparable; the published files never do. Finally it writes the attribution and a note of what was changed into the table and the report.
`python setup.py --all` builds it too when the files are already in `reference/archaic/source/`, and skips it quietly otherwise. `python setup.py --check` says whether it is installed.
A table built before the split was added still works. The report adds one line saying that rebuilding it with the command above (`--archaic-from` rebuilds an existing table) adds the split.

The table is GRCh37 only. A GRCh38 file, or one whose build cannot be told, is not read, and the report says so: no coordinates are moved between builds.
A chip or genotype export is read at the sites it holds; a whole-genome gVCF is read through its reference blocks; a variants-only VCF, which cannot tell
homozygous reference from not covered, is not read. The count and its split are over the sites read, which the report prints beside them, so they are not comparable between
files with different coverage. Without the table the report is exactly what it was. Everything runs on your machine; nothing is sent anywhere.
See [docs/USE-RIGHTS.md](USE-RIGHTS.md) (P1) and [THIRD_PARTY_NOTICES.md](../THIRD_PARTY_NOTICES.md) for the terms and the credit.

## Documentation

| Read | For |
|---|---|
| [docs/WHAT_V2_CHANGES.md](WHAT_V2_CHANGES.md) | What v2.0 changes, in one page, for someone who has not followed the work |
| [CHANGELOG.md](../CHANGELOG.md) | Every change of v2.0 by area, and every error fixed by its number |
| [ARCHITECTURE.md](../ARCHITECTURE.md) | What a run does, its stages, where each feature lives, what runs in production |
| [docs/USAGE.md](USAGE.md) | How to run it, and every option |
| [docs/METHODS.md](METHODS.md) | Methods, derivations and citations |
| [docs/reference/ECONOMIC_MODELS.md](reference/ECONOMIC_MODELS.md) | Every economic model's equations |
| [docs/reference/PROGRAM_INDEX.md](reference/PROGRAM_INDEX.md) | Every module and test, by feature |
| [docs/reference/SOURCES.md](reference/SOURCES.md) | Every cited source, and where it is used |
| [CONNECTIONS.md](../CONNECTIONS.md) | Each value, from the stage that makes it to the pages that use it |
| [GLOSSARY.md](../GLOSSARY.md) | Health-economics, genomics and project terms, each with the code behind it |
| [CONTRIBUTING.md](../CONTRIBUTING.md) | How to prove a change did only what you meant |
| [PRIVACY.md](../PRIVACY.md) | The contributor privacy policy: what may never be committed |
| [PROVENANCE.md](../PROVENANCE.md) | Provenance statement: authorship, review and the data in this repository |
| [INDEX.md](../INDEX.md) | Every directory and document |

## Repository map

| Path | What is in it |
|---|---|
| `analyze.py`, `cli.py`, `genomelens.py` | Entry points |
| `pipeline/` | The run: one module per stage in `pipeline/stages/` |
| `core/` | Reading a genome, build detection, QC, identity, provenance, privacy mode, the tier-1 lookup |
| `risk/` | Pathogenic variants, carrier status, polygenic scores, PheWAS |
| `pgx/` | Drug-gene calls (CPIC/DPWG) and the medication review |
| `ancestry/` | Haplogroups and ancestry |
| `wellness/` | Wellness panels, bloodwork, supplements, nutrition, exercise |
| `interpret/` | The optional local-model interpretation |
| `econ/` | The health-economics engine, one subpackage per job ([`econ/README.md`](../econ/README.md)) |
| `report/` | The report pages and the economics payload |
| `data/`, `cpic_data/` | Registries and tables shipped with the repository; vendored CPIC |
| `reference/` | Downloaded reference data, not in git (see `setup.py`) |
| `validation/` | Golden records, validation and freeze records |
| `tests/` | The test suite ([`tests/README.md`](../tests/README.md)) |
| `tools/` | Standalone and developer tools, run with `python -m tools.<name>` ([`tools/README.md`](../tools/README.md)) |
| `docs/` | Methods, evidence, research dossiers, reference indexes and history |
| `examples/`, `runs/`, `data_manifests/`, `scripts/` | Worked examples, run recipes, public-dataset manifests and maintenance scripts |

## Privacy

- **No network calls** during analysis except optional Ollama (`localhost:11434`).
- DNA files never leave your machine.
- GenomeLens itself makes no network connection during analysis; the optional local AI runs through Ollama, a separate application, which may contact its own servers (for example to check for updates or model information) under Ollama's own settings and terms. See Ollama's documentation for its settings.
- `tier1_results.json` and HTML reports contain genotypes and should be
  treated as PHI — the bundled `.gitignore` prevents them being committed.
- Before your first commit, run `git config core.hooksPath .githooks`: it turns on the privacy check that refuses
  genome files and run outputs. [PRIVACY.md](../PRIVACY.md) says what may never be committed, to any remote.

## License

> **For Research Use Only — Not for Clinical Decision-Making.**

GenomeLens is **source-available** under the **GenomeLens Noncommercial Research and Education License 1.0**
(GL-NCREL 1.0, `LicenseRef-GenomeLens-NCREL-1.0`), a conditional copyright license. It is not an
OSI-approved open-source license (LICENSE Section 2.1).

**Designation (LICENSE Sections 1.3 and 2.2).** This release is designated under GL-NCREL 1.0. The license applies to the portions of this release
in which the copyright holder owns or is authorized to license the relevant rights. It does not apply to the
Third-Party Material identified in THIRD_PARTY_NOTICES.md, docs/USE-RIGHTS.md and component-level notices,
which remains under its own terms.

- **Free for authorized noncommercial use:** exploring your own genomic data, or another person's with
  lawful authority and informed consent (Section 4.1); teaching, coursework, theses and dissertations (4.2);
  independent and noncommercial institutional research (4.3); reproduction, validation, peer review,
  benchmarking and criticism, with no approval needed to publish favorable or unfavorable results (4.4);
  publication, including with commercial publishers (4.5); and noncommercial modification and
  redistribution under Section 8 (4.6). Ordinary grants, salaries and tuition do not by themselves make a
  use commercial (4.7); research directed toward a commercial sponsor's deliverables or advantage may
  (5.2).
- **Commercial use needs a separate signed agreement** (Sections 1.8, 5.1 and 5.3): for example paid
  consulting and HEOR work, fee-based interpretation, testing or clinical services, commercial R&D,
  internal commercial operations, paid or commercially directed hosted or API access, commercial
  redistribution or integration, and free outputs used to win paying customers. See
  [COMMERCIAL-LICENSING.md](../COMMERCIAL-LICENSING.md). Licensing contact: conallaque.genomelens@gmail.com.
- **Sharing:** include the notices and the full license text, mark your changes, provide covered source
  with executable or hosted versions, and do not charge for the licensed material itself (Section 8).
- **Third-party components keep their own terms;** the license conveys no third-party rights (Section 9).
  See [THIRD_PARTY_NOTICES.md](../THIRD_PARTY_NOTICES.md) and [docs/USE-RIGHTS.md](USE-RIGHTS.md).
- **Your data:** the licensor claims no ownership of your genome, health information or independent
  findings, and the license gives the licensor no right to receive, access or monitor your data (Sections
  12.1 and 12.3).
- **Not medical advice:** see [DISCLAIMER.md](../DISCLAIMER.md) and LICENSE Section 18.

Plain-language summary: [LICENSE-SUMMARY.md](../LICENSE-SUMMARY.md). Full terms: [LICENSE](../LICENSE). How to
cite: [CITATION.cff](../CITATION.cff).

### Authorship

GenomeLens is an independently developed project. No organization is represented as an owner, sponsor,
partner or endorser merely because of any relationship with its author (LICENSE Section 6.2). GenomeLens was
developed by Conall R. Aque with substantial AI-assisted engineering under his direction, selection,
arrangement, review and modification. Copyright is asserted only in qualifying human-authored expression,
original selection, coordination and arrangement, human modifications, and other material the licensor
lawfully holds or may license; no claim is made to solely AI-generated material lacking legal protection,
third-party material or unprotectable scientific knowledge (LICENSE Section 24.1). See
[PROVENANCE.md](../PROVENANCE.md).

Copyright © 2026 Conall R. Aque. All rights reserved except as expressly granted.

## Acknowledgments

Built on top of the work of countless GWAS consortia (PGC, UK Biobank, GIANT,
GLGC, MAGIC, Astle 2016, …), CPIC, ClinVar, PharmGKB, ISOGG, YFull, and the
PGS Catalog. Curated position tables are GRCh38 unless noted (dbSNP's GRCh37 placement rides along where a GRCh37 file needs it); polygenic scoring files
are read in whichever build matches the input, since a scoring file for the wrong
build does not degrade gracefully — it answers a different question.
