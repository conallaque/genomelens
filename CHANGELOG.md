> **Status:** restarted for v2.0 on 2026-11-25. The entries below 2.0.0rc1 stop at 7.1.0 (2026-08-23): nothing from September to November 2026 (the v1, v1.1 and v1.11 freezes) was written here, and the git history and `docs/history/` are the record of that period. See `INDEX.md` for the current documents.

# Changelog

> **Disclaimer.** For Research Use Only — Not for Clinical Decision-Making. Research-grade software, not clinically validated. Nothing here is medical advice: take any result to a practicing physician or a certified genetic counselor or clinical geneticist before acting on it. Provided as is and used at your own risk; the author accepts no liability for decisions made from these results (see LICENSE Sections 18–19). See [DISCLAIMER.md](DISCLAIMER.md) and [LICENSE](LICENSE) Sections 18–20.

All notable changes to this project are documented here. Format inspired by
[Keep a Changelog](https://keepachangelog.com/). From v2.0 the release has a name (v2.0), the package a PEP 440 version (2.0.0rc1, then 2.0.0), and the report a format version of its own
(`REPORT_VERSION`); every error fixed is named by its ID in the error ledger.

---

## [2.0.0rc1] — 2026-11-26 — v2.0, release candidate (the first four batches)

The release is named **v2.0** (the project's decision); this entry is what main holds after the fourth integration batch (November 26, 2026; its commit is in the batch log), compared with the `v1.11` tag. It was written in four passes, one for each batch (the first at `d9940651` on November 25, the second at `f92621c1`, the third at `defd9a36` and the fourth on November 26), and every area below lists them together.
The report format version, `REPORT_VERSION` 6.23.0, is a separate number and has not changed. The package version `2.0.0rc1` and the "v2.0 (release candidate)" cover label came with the second batch; at the freeze the cover label becomes "v2.0" and the package version 2.0.0.
Every error fixed is named by its ID in the error ledger (`build-notes/ERROR_LEDGER.md`, outside the repository; a copy that is refreshed with each batch is `validation/error_ledger.md`). An error is named here only when its fix is in main.
Nothing here is a public release: the repository is private.

### Economics
- Findings tables print a 10-year net present value, labeled as such; the "payback" column (which only repeated the midpoint of the horizon) is gone, and a true 3-year value stays in the data.
- The share of an averted cost that counts as saved is read from the parameter registry (0.40 to 0.80) instead of being typed in two places; the results for PMS2 in women at six ages between 43 and 50 and for MSH6 in men at 40 and 41 change sign.
- Whose money a figure is becomes part of its identity (no default): totals add only reference-case-perspective rows, and rows from other perspectives are held out and listed. Each figure declares only the perspective its inputs support.
- One CHEERS 2022 checklist, answered from the report's own data, and a reference-case alignment table beside ICER, NICE and the Second Panel; five items carry the project's statements.
- An outcome-targets ledger checks the models against published outputs, aggregate only (most of its checks against observed outcomes are misses, and the reports say so); the validation counts are derived from it. The legacy cohort model is cross-checked against the engine's under a rule written before any number was computed (consistent).
- Published models reproduced through a general cohort state-transition solver for any number of states (the introductory DARTH Sick-Sicker tutorial: 66 of 66 numbers; both tutorials print one treatment at two different prices in the same paper, and only one reproduces).
- A bottom-up payer budget analysis (years 1 to 5, per member per month, uptake, churn, cascade testing, induced costs; a plan's own counts replace the defaults; labeled "not product pricing advice") and a program sheet for a screening panel rebuilt from the printed figures of Guzauskas 2023.
- The cohort simulator's 26 inputs are registered as assumptions; the flat curated tables are counted field by field (392 figures; 111 resolve to a source) and four Lynch costs are sourced; thirteen more mutation tests cover the model arithmetic; a boundary test keeps the economics engine from importing the program's other layers.
- The report path refuses a provenance claim its inputs do not support.
- A cost or saving printed in 2019 dollars (the BRCA men rows, the CAD statin decisions) is restated to the price year before it is set against the 2026 threshold; a guard covers every decision that names a cost year, and a row-level scan finds a dated input that has no restatement (E-100, E-102).
- Polygenic panels count a locus once: a variant in strong linkage with another on the same panel (r² of 0.5 or more in the 1000 Genomes Europeans, a rule fixed before it was measured) is counted through the member with the largest published effect, which takes twelve variants off six panels, and the PheWAS trait models, the longevity weight and the 9p21 + Lp(a) finding follow (E-061, E-101). Each panel's score spread, percentile fill by ancestry group and variant frequencies, and the linkage within each locus, are measured against the 1000 Genomes.
- A polygenic percentile is read off the exact score distribution, not the normal curve (E-103, in part), and is pinned to an independent oracle on the CAD fixture. The CAD high tier states the odds the panel's own effects imply and drops the claim that trials support its figure; the CAD row's caveat quotes the ledger's measured shortfall beside a labeled scenario scaled by it. In one of three public smoke genomes the type 2 diabetes percentile falls from the 92nd to the 88th, below the top decile that its decision needs, so the decision no longer fires and the research value falls with it: that is the intended effect.
- Each decision carries the genome's share of its value (`usual_care`, `genomic_incremental_nmb`), "not calculated" until a usual-care detection probability is sourced. Each gene's penetrance estimate, its age and its basis are in one table that the horizon conversion, the pooled inputs and the labels read; the registered BRCA2 penetrance is the figure its source prints (E-003, E-025).
- A zero in the modeled total says which kind of zero it is, and a sum of no evidence-supported row no longer prints as "$0 ... every material input sourced" (E-060).
- The HFE research value leads with the Melbourne-calibrated model, whose miss against UK Biobank mortality is recorded; the CAD polygenic row moves to the research tier, and the outcome ledger records the odds the CAD panel's own effects imply for its top fifth, as found. Ten pediatric models have a recorded path from verification to external validation.
- The retail price comparison is a section of its own ("Commercial cost"), apart from the values; the six retail panels are in the payload with their prices labeled as assumed list prices, and the price the analysis charges stands beside the market price (E-306).
- Three polygenic panel allele frequencies that were not the frequency of their effect allele are set to the observed European ones and the panels are re-measured; the panels' frequencies are also recorded against an independent European reference, in and out of sample, and the panel-fit record names which curve each column is (E-104). The saved tier-1 summary carries each panel's percentile basis and its normal-curve percentile beside the exact one, so a real run's economics rows no longer call the exact percentile a European-centered normal curve (E-165, in part).
- A Mendelian randomization outcome gets one row, the one with the largest avoidable cost, and a row that fails the $100 test never holds the slot (E-368); a row whose exposure has a negative effect is worded from the sign of the person's exposure score, so a low SHBG or coffee score no longer reads as elevated (E-108).

### Clinical and laboratory
- Re-analysis without the genome: a saved snapshot is re-checked against the current ClinVar (`reanalyze`); the carried variants and readable stretches stay in the run folder (as sensitive as the genome, never committed or exported); a scheduled ClinVar refresh re-checks saved runs afterward.
- A run from an alignment alone (BAM or CRAM), with an inconclusive identity check logged.
- ClinVar findings carry their ACMG SF v3.3 label, and the buckets follow v3.3 (RB1, TTN, HFE and 35 other genes in; CDH1 and EPCAM out of "actionable" but still surfaced under their own label); no economic value moves.
- DPYD: HapB3 is typed (four of four EMA variants), the guidelines' dose disagreement and the Brooks 2022 threshold are stated, and a genotype that rests on HapB3 alone books no value.
- HLA-B*58:01 carriers get a value for allopurinol only inside a published ancestry stratum (Jutkowitz 2017) and only when the ancestry is an observation, not a model default.
- SMN1 and SMN2 copy numbers from the reads, by the pinned SMNCopyNumberCaller; on four public 30x genomes it matched the published MLPA copy numbers in 4 of 4. The pinned GATK HaplotypeCaller is a library (one GVCF per contig); no run calls it yet.
- Pharmacogenomic benefit identifiers are keyed by the drug decision, not the gene. Reproductive penetrance is carried as intervals with a status on every branch, and the cost of IVF with embryo testing is sourced and charged as an upper bound. The 47 curated rows whose name is not the variant their rsID is are flagged, not corrected.
- A finding's verdict is read from the decisions of its own drug: the CPIC SSRI no-change verdict no longer prints on the clopidogrel row (E-059). The CYP2D6 decision is split in two, opioid analgesia (codeine, tramadol) and tricyclic dosing, and the CPIC level A gene-drug pairs are listed with what the engine does with each.
- HLA-B*58:01 with allopurinol has one decision identity and one authored causal pair, and takes no credit; while the person's ancestry stratum is not established the modeled total books nothing from the decision, and the published strata are shown beside it, labeled and unapplied. The switch to febuxostat is priced at today's US generic price with the paper's brand price as a labeled scenario, and the cardiovascular break-even is stated at both prices (E-151, E-157, E-158, E-159).
- A direct `--hla-typing` file (a clinical HLA result) reaches the HLA section, the emergency card and the HLA economics row, and a typing file that is not a JSON object is reported instead of stopping the run (E-153, E-154).
- Carrier screen: what the reads show for each screened entry is on the carrier result and page, with no dollar value, and a test pins that every entry is reachable without rsIDs; BRCA1 185delAG has an identity per ALT with a same-edit check for indel spellings; the compound-heterozygote question has three phase states per gene (unknown, trans, cis), so a read-backed cis call can reach it, and compound heterozygotes are phased from the reads that span both variants; a callable-region mask the program vouches for can assert absence (E-049, E-050, E-051, E-155, E-161).
- Genotyping arrays: an array exported as VCF is read as a chip, not as a whole genome, and a chip's I and D calls are read for the panel's seven indels, labeled as array indel calls; the array study's positive predictive value is attached to chip positives for rare variants, and the array research data are in the license registry (E-054, E-055).
- SMN1 and SMN2 are also read from an attached alignment when the provider gave no SMN file, and a called SMN1 copy number is stated as the number, not as "no call" (E-001). The callers reviewed and refused for GBA, HBA1, HBA2 and PMS2 are recorded.
- The weekly re-check writes a what-changed page for each saved run, and keeps its history and page out of git and out of commits.
- The allele frequencies of the PheWAS, Mendelian randomization and genetic-age tables are read against the 1000 Genomes: the wrong frequencies and two SORT1 letters are corrected; six of the eight remaining letter-or-sign questions are settled from the GWAS Catalog's effect allele and direction (two stay open, with the reason), and four weights whose sign the catalog contradicts are flipped: platelets at ARHGEF3, total testosterone at SHBG, vitamin B12 at CUBN and FUT2 (E-163, E-164).
- The carrier panel's intent table is read under the panel's own variant labels: four of six entries that were identity-verified against an unknown intent row (CFTR G542X, W1282X, N1303K and PAH R261Q) are now confirmed in both rows, with no mismatch in the table, and HBB E6K and ACADM K304E stay unknown because their labels count the mature protein (E-057, in part).
- The novel-variant screen of a whole-genome VCF no longer asks a predictor table about every variant: the population frequency is looked up only for a variant the predictors report, and AlphaMissense and REVEL are asked about a position only when it lies in a run of positions the table has rows for (a position index, `<table>.coverage.json`, made once beside the table; a table that does not match its index is read position by position as before). The result is byte for byte the one the screen gave, checked on a whole public genome (4,000,097 records): the screen took 467 s and now takes 16 s once its two indexes exist (33 s the first time, which makes them); the audits that followed measured 212 to 270 s end to end for a 30x file after the change (660 to 725 s before); the profile is `docs/evidence/RUN-TIME-PROFILE.md`.

### Ancestry, labs, supplements and AI interpretation
- The Y tree: M269 is named correctly (R1b1a1b), positions are read in the file's build, a call that rests on one marker is labeled low, and the tree is corrected through a tracked overlay. For a GRCh38 whole-genome file the reader carries every Y-tree position, so reference blocks and calls at markers with no rsID count.
- Lab values: units are converted for every marker in the catalog and a unit that would be a guess is refused; FHIR Observation and CSV lab files are read; lab PDFs are read without PyMuPDF (AGPL) when it is absent; lab results over time, each against its own lab's range, with a LOINC code map.
- Supplement rules: firing rates by 1000 Genomes superpopulation; four rules that suggest a product to 93% to 100% of people carry a "baseline offer" label.
- The ancestry fallback panel is measured on 2,590 public founders and its typed frequencies are replaced by measured ones (33 of 60 typed values were outside the founders' interval); the mitochondrial panel is measured against HaploGrep 3 on 2,495 public founders and two systematic miscalls are fixed. The engine still makes no ancestry call from the fallback panel.
- Local-model interpretation: one transport for chat, the interactive mode and the narrative, and a fail-closed local OpenAI-compatible backend (a weights file of at least 100 MB on the machine; proxies and LM Studio refused); the truth envelope is enforced per finding, and chat and narrative text are checked too; an evaluation on synthetic findings, a held-out set written before any model ran on it, and a measured board of six local models.
- New: an aggregate-only report over a public cohort of runs; prototypes for a FHIR self-check, a draft cascade letter for a genetic counselor to review, and a worked HEOR example with invented numbers; a plain-language start-here page held to a reading level; pharmacist-facing pharmacogenomic cards (a wallet card and a one-page list); a usability test kit for five non-expert readers. Route records 19 to 22 are added.
- Ancestry panels are measured and the program is held to the measurement: an experiment finds what a PCA panel reaches on public founders from three chromosomes (markers chosen on a training half), the full PCA's confidence label follows the measured accuracy (high only for a clear margin from 400 or more markers), and the checked calls the program itself flags as ambiguous are counted beside its constant "high" label (E-039, E-042). A genome the ancestry module calls Admixed American is read as the Hispanic carrier-frequency group, with a note that this is approximate, where it had fallen to the European default as if no call had been made (E-162, E-350), and its polygenic percentile uses the AMR table, because the Hispanic ancestry attribute is read as the AMR group (E-107).
- Mitochondria: how far the read scan can be trusted as depth falls is measured on public samples; the section's floor, its depth note, its "confirm before acting" mark and its contamination wording follow the depth of the run, and scans started together no longer share a temporary file (E-038, E-040).
- The Y tree, continued: the table is lifted to GRCh37 and is read only from a Y worth reading, so a woman's mis-mapped Y calls cannot reach it; 13 backbone markers that had no GRCh38 address were given one; a heterozygous Y call casts no vote; and a call stopped above clades nothing could read is "under_resolved", not "resolved" (E-252, E-254, E-255, E-257). The heterozygous rule reverses a reading an earlier test pinned, and it is the project's to confirm.
- The Y tree, again: the E, J and O nodes of the hand-written backbone no longer exclude their own men (six votes that read ancestral in the men of their node are withheld, with the evidence beside each; a wider check on a public call set of more than a thousand men finds no man derived at those coordinates), and five more such votes are withheld, so the R1a men, who were all stopped at R1, are no longer stopped there; the caller is also measured against that call set's published haplogroups (E-258, E-260). Both change Y calls, and the first is the project's to confirm.
- Supplements: each product is graded by its recorded evidence tier, "Candidate" stands where its evidence is an association, and the priority word ("Recommended", "Essential") follows the tier (E-303).
- Local-model interpretation, continued: the personal default model is the one the measured board recommends on both sets (`llama3.2:3b`), read from one constant that the help text and USAGE.md are tested against (E-401, E-045); the board is run on the held-out set and says which verdicts hold; text that widens a permitted absence past its one variant is refused, a unit about a called finding may not state an absence, the scope check is measured on text it was not written from, and the harness checks each finding with the envelope the engine builds (E-043, E-250, E-251); the three watched words are read in context (E-044).
- New: drafts of a methods paper, a validation note and a one-page abstract, their figures pinned to the ledger by a test.
- An ancestry reference built from the PGS Catalog's 1000 Genomes panel (2,575 unrelated people, 30,000 common SNPs; built by `tools/builders/build_kgp_pca_panel.py`, kept out of the repository) and a principal-component model on it: held out, 98.5% of people are placed with their recorded superpopulation (99.5% at a margin of 5 nats or more; people of admixed American ancestry are the miss). When the reference is installed a polygenic percentile is ranked among the 100 reference people nearest the person in ancestry, with the European model's value kept beside it: the old percentile put 0% to 69% of a group at or above the 80th percentile where 20% belong, the new one is within sampling error in 35 of 35 group-by-panel cells of a ten-fold held-out test (`docs/evidence/PRS-ANCESTRY-CALIBRATION.md`). Without the reference the old value stands, labeled.

### Reports
- The main report is laid out in five parts with a contents column, four decision tiles, a drug-by-gene grid, folded long lists and light and dark cards.
- Every run writes a run index page and an output manifest beside its reports; the index lists the version 2 partner export.
- Each ClinVar finding shows its ACMG SF label; the reproductive range says what drives its spread, from the records in it.
- Three report modes: `--report-mode` takes `summary`, `professional` or `comprehensive` (the default). The professional report holds one compact pharmacogenomics table in which every finding is a row, with its folds collapsed in print, and a summary or professional report says its mode in a line. `docs/REPORT_MODES.md` states what each holds, with measured page counts, and a test checks the document against the code.
- Every recommendation line carries a grade from one report-wide evidence hierarchy, the per-variant lines of the category tables too; the pages whose lines record no evidence tier (the life-stage playbook, exercise, wellness, environmental optimization, holistic synthesis, longevity and the personalized plan) say in one line that they are general guidance with no grade, and a test holds every advice page to having grades or that line (E-300, E-312).
- Page one shows the panel coverage and four separate confidence questions; the header counts the curated variants from the table instead of a typed number; "source-checked" replaces "certified" for the rows the authors checked (E-304, E-313, E-305).
- The cognitive-genetics section sits in an exploratory part and is renamed "Neurodevelopment and Cognitive Genetics (exploratory research)"; its cells are whole sentences that name the trait, and its gene role sentences keep UniProt's hedges (E-402 to E-408).
- Print: every table fits the printed page and no word of the coverage table breaks in the middle; the report prints light whatever the browser's color scheme, and its header title may wrap on paper (E-301, E-315, E-318, E-319). Text keeps a contrast of 4.5:1 in both themes, and more sections are drawn as light cards in dark mode (E-308, E-311).
- Words, not codes: engine constants and benefit identities are said in words on every page, a badge does not repeat its qualification when that is its state, the perspective, horizon, discount rate and QALY value stand in one box, and the value-of-information section points at the commercial-cost section (E-307, E-317, E-360).
- The main report has an `h1`, a `main` landmark, underlined links in running text and keyboard-reachable table boxes (E-325); an acronym or gene symbol that ends an identity put in words keeps its capitals (E-366).
- The exported PDF is tagged, with its language and an outline of its headings (E-327); on paper the summary's gene symbols and identifiers print whole and a part heading stays in one piece (E-329). An axe-core runner (`tools/dev/a11y_axe.py`) checks the reports, `docs/ACCESSIBILITY.md` says which accessibility checks were and were not made, and the three report modes' page counts are measured again.

### Platform and distribution
- A partner contract with one name, a JSON Schema and a closed validator (version 1.1: `price_basis` required), and version 2.0 with the clinical and carrier decisions; partner records at `/v1/analyses` and `genomelens batch`; a versioned local API (`genomelens serve`, described by OpenAPI) with a job queue and a typed client.
- `GENOMELENS_HOME` for reference data, run folders and tools, and provenance without git; an installable package with an in-tree build backend that never runs `setup.py`.
- The local page gains `reanalyze`, an earlier-run choice and stage progress, and a first-run reference-data card that asks before it downloads, with an "I already have this data on this Mac" choice; the groundwork for a desktop bundle (workers instead of the script).
- An unsigned macOS app (checksum and first-open instructions), a local CI gate, the license texts the app carries, a documentation site built from the repository's documents, and supply-chain hygiene (a hash-locked environment, licenses, SBOM and a vulnerability scan).
- The golden check no longer breaks on the weekly ClinVar refresh (the release date and row count are masked); the full suite can run on several workers and is checked against the serial run.
- Linux: a build recipe (a pinned Python archive and the hash-locked wheels) with a container proof that runs the product and the launcher; the proof passed on Debian 12 (arm64) in a container on its second run. The runs found that the wheel must be mounted under its own name and that the local API and page could not start on a machine without git; both are fixed, and every other place the product runs git copes with its absence, pinned by a test (E-205, E-207).
- The local page takes the report mode, says how old ClinVar is and asks before checking for a newer one, and calls its first-visit guide the "Quick guide" because each run has a "Start here" page of its own (E-209, E-023).
- The documents are held to the code: a test reads every command, flag, default, environment variable and model name the documents state against the parsers and the constants (E-204, E-401), and the partner guide is tested against the server and the client. A statement of intended use, a limitations register whose numbers a test recomputes and the report-modes page are in the docs site, and a guard holds the outward-facing texts to the claims the program supports.
- A change audit compares two saved cohort runs of the same genomes and asks for a cause for every difference: list items are matched by content, a reordering is reported on request, and a cause can name one item. A status command follows a cohort run chunk by chunk; build ids are no longer hidden, because they move with the code (E-201, E-203). A cause can also give the exact change of a count (`delta`, for example a fall by exactly one at any count) and be limited to named genomes (`samples`), and a cause field the tool does not know is an error, so a misspelled band cannot silently widen a cause.
- The suite's timeline counts each test once, with every phase and each worker's start-up, records CPU seconds and reports the least wall time on free cores as an estimate that says what it leaves out; the WGS parity harness runs when its first test asks for it, not when pytest imports the file (E-022, E-200).
- The error ledger is a file of the repository (`validation/error_ledger.md`), with a test that its IDs are unique and every row has a severity and a state. The personal-run script no longer sets an execution-mode variable that no code reads, and a test checks that no script sets one (E-400).
- Privacy: the imputation cache is kept out of git and refused by the privacy guard (E-320); everything in the private run store is refused whatever the file is called (E-321), and so is the failed-categories list (E-322); the guard and `.gitignore` agree on every private run folder, tested in both directions (E-323). PRIVACY.md says where a run's data folder is and that the guard covers the cache, and the operator's data-handling sheet (`docs/DATA_HANDLING.md`) is held to the code by a test.
- The opt-in FHIR export (`--fhir`) says only what it can support: no profile is declared, addresses and references resolve, every LOINC code comes from a looked-up table with LOINC's names (a code not in the table cannot be written), an allelic state follows the dosage, and the input is neither described nor named (E-259).
- A freeze rehearsal kit in `tools/release`: a snapshot of the committed tree with a check that unpacks it, a tag script that the kit writes and never runs, and the identifying material for a US copyright deposit; the procedure is `docs/routes/SNAPSHOTS.md`.
- `genomelens batch` writes a cohort dashboard beside its result (`dashboard.html` and `dashboard.json`; `--no-dashboard` leaves it out): how many analyses finished and how, how completely each gene panel was read, how often each decision came up with its economic states and the quartiles of its values. It holds counts, shares and quartiles and no genome: no label, run, file name, path or hash, no minimum or maximum, nothing added across decisions, and a count below 5 is never shown as a number (a property test over random distributions checks that no hidden count can be found by subtraction).
- The change audit writes a small record of each audit (`--record`, committed as `validation/change_audit_record.json`): how many genomes were compared, how many fields differ, how many of those carry a named cause, and each cause with the number it explains. It holds counts and the causes' titles and no genome, path or value: the causes written for one genome are counted together in one entry that names none.
- The golden check can seed and compare a record for each report mode, and `docs/CHECKING_AN_INSTALL.md` chains the program's own checks into one list for checking an install.
- A share build profile (`GENOMELENS_BUILD_PROFILE=share`): a wheel built with it, and so an app built from that wheel, leaves out the research notes, route records, benchmarks, usability kits and run artifacts (the paths and scripts `share-exclude` lists in `pyproject.toml`); the default full profile packs everything. The golden harness, run in `--bare` mode in the three report modes on a copy of the tree made with the profile, gave outputs identical to the committed records, and a test shows that no kept Python file imports a module that was left out. The app's copy of `LICENSE` carries the one sentence the LGPL asks of the terms a program is given under (libquadmath), as draft wording; the repository's own `LICENSE` is unchanged.

### Changed outputs
The golden outputs of the synthetic test genome were re-recorded in both modes, each change tied to its cause: `report.html` re-laid out in five parts; the NPV (10y) column; the DPYD panel and the HapB3 row; ancestry bars from measured frequencies; the "baseline offer" label; the CHEERS checklist and the reference-case alignment page in the payer brief and the HEOR dossier; new keys for perspective in `economics-payload.json`; `partner_export.json` carries `genomelens_partner_v1.1`.
New files in a run: `partner_export_v2.json`, `run_index.html`, `run_manifest.json`, `start_here.html`, `pgx_wallet_card.html` and `pgx_pharmacist_list.html`.
The second and third batches re-recorded the golden outputs again, in both modes, each change tied to its commit: the cover, the emergency card's subtitle and the suggested citation say "v2.0 (release candidate)"; `report.html` gains a "Coverage and confidence" section, an exploratory part, grade pills and "Candidate" where evidence is an association, a "Commercial cost" section, a box that frames the analysis (perspective, horizon, discount rate, QALY value), the curated variant count from the table where a typed "400" had been, a plain "no evidence grade" line on the pages that record no tier, reader words in place of engine vocabulary, a compact pharmacogenomics section and a re-done stylesheet (contrast, print and dark mode); the clopidogrel row leaves the true-zero list and the CYP2D6 route in the economics page becomes two routes; the coverage block counts each locus once on the polygenic panels, and the CAD percentile moves from 61.1 to 64.8 under the exact rank (the tier stays Average). `economics-payload.json` decisions gain `usual_care` and `genomic_incremental_nmb`, `testing_decision` gains `market_price_items` and `charged_test_cost`, and the external checks gain a check and a miss; the HLA-B*58:01 caveat in `allergy.json` says the base case uses today's generic price.
Money, in the synthetic genome's payload: in the second batch only the prospective sequencing decision's figures moved (the value per finding and the expected values, because the registry now carries the BRCA2 penetrance its source prints); in the third no dollar total moved, and the new fields are list prices and a count.
The fourth batch re-recorded the golden outputs again, in both modes, and gave the professional and summary report modes their first records, so that a change to either mode's output now fails a check until it is re-recorded with a reason: the report's title is an `h1`, its contents heading an `h2`, the report sits in a `main` landmark, scrolling boxes get a tab stop and links in running text are underlined (E-325); two print rules keep a part's label, title and note on one page and a gene symbol whole (E-329); acronyms and gene symbols that end an identity put in words are in capitals (E-366); the coverage block counts the Y-DNA panel at fewer loci, because two sets of backbone votes are withheld (E-258, E-260, E-369); a Mendelian randomization row, the BMI to coronary artery disease row, returns to the findings and the unquantified lists, with the counts around it (E-368); and each polygenic panel in `tier1_results.json` carries `percentile_normal_curve` and `percentile_basis` beside its percentile (E-165). Money, in the synthetic genome's payload: no priced total moves; the projected-value appraisal, which rests wholly on assumptions and which the report keeps beside its "not clinically supported" caveat, falls because the returning row projects a negative value.

### Fixed
These errors were found and fixed since v1.11 and are in main (severity: S0 a wrong number, an unsafe claim or personal data reaching a report; S1 a misleading label, flag or boundary, or a silent drop; S2 a defect in a test, tool, document or generated file; S3 cosmetic).
- **E-002** (S2): a PMID cited in three places could not be resolved; it is 36112849.
- **E-004** (S1): the supplement rules' first population run measured ADH1B at 0.000 in every group, because the table's alleles are on the coding strand and the 1000 Genomes calls are not.
- **E-005** (S1): the Y backbone named M269 `R1b1a2`, so no R1b man resolved below M269, and a GRCh38 position was looked up in a GRCh37 file; M269 is R1b1a1b and positions are read in the file's build.
- **E-006** (S2): every weekly ClinVar refresh broke the golden check (release stamps in `economics-payload.json`).
- **E-007** (S0): a lab value in a unit other than the catalog's was read as if it were in the catalog's (a PDF glucose in mmol/L read as mg/dL).
- **E-008** (S1): the partner export called CYP2D6 structurally unresolved even after Cyrius resolved it from reads.
- **E-009** (S1): `--compare` mislabeled changes for snapshots 14 to 52 weeks old (the watch table is kept for 13 releases, the main table for 52).
- **E-010** (S2): three gaps found by a merge rehearsal: the program index did not know `serve/`, a status line, and an audit exclusion.
- **E-011** (S2): two `test_intelligence_markers` tests failed every week the ClinVar table moved; they are pinned to the release the committed table records (the table itself is not rebuilt).
- **E-012** (S1): the reproductive card's sentence "Treatment-era therapy cost drives most of the spread" was hard-coded and false for SERPINA1, HBB and PAH; it is built from the records in the range.
- **E-013** (S2): the report footer printed the golden harness's placeholder.
- **E-014** (S1): with the perspective guard and nothing else, one societal row beside the drug-gene rows would have crashed the whole report.
- **E-015** (S2): a plan said to register `hfe`, which contradicted the project's decision D-031; `hfe` stays unregistered.
- **E-016c** (S1): the HLA producer could not enforce a row's "not chargeable without an ancestry stratum" declaration, because it received only the HLA result.
- **E-017** (S2): Y-tree reference blocks were not read at markers with no rsID (GRCh38 files).
- **E-019** (S1): the macOS app carried the build machine's absolute path (user name and folders) in the package's install record; the wheel is now installed by name.
- **E-020** (S2): the emission audit counted `packaging/` as production code, and 12 raw writes in the app build scripts failed it; seven one-call exclusions with reasons.
- **E-021** (S2): `partner_export_v2.json` was named in no list of a run's outputs (`ARCHITECTURE.md`, the run index).
- **E-026** (S2): the declared production closure drifted from the code after the last Y-reader commit; regenerated.
- **E-027** (S1): the cohort report read only version 1.0 of the partner schema, so every genome run after the contract moved to 1.1 would have failed it.
- **E-028** (S1): the start-here and pharmacist pages hold a person's findings, but the privacy guard did not refuse them and the list of generated pages did not name them.
- **E-029** (S2): a path patch made the economics engine import `core.paths`, which the engine boundary forbids; the engine repeats the three-line rule.
- **E-031** (S2): the emission audit found 12 raw writes in memory buffers and private temporary folders; seven one-call exclusions, each with its reason.
- **E-032** (S2): the run index listed the three new outputs under "Other files"; each is now described.
- **E-033** (S2): the personal horizon is read from the registry as a float while the contract said int, so three strings would have printed "10.0 yr".
- **E-034** (S2): a pharmacist-cards test depended on `GENOMELENS_BUILD`, which an earlier test left set in a serial run (123 findings, not 35); the test pins the mode it is about.
- **E-035** (S2): HapB3 (rs56038477) was typed but the cached rsID gene map and the plus-strand table did not hold it; a test now covers every claimed rsID.
- **E-036** (S2): eight small drifts where parallel work met (the ACMG citation test, a scan for home-anchored genome paths, the wellness absence-claim ratchet, and others), each fixed with its test.
- **E-037** (S1): the first Y-reference-block commit turned four public women's gVCFs' Y section from "no Y data" into "partial", and its explicit Y calls could have counted toward the sex rule; Y rows are kept only for a file with at least 500 Y-table positions over at least 10 megabases.

Found already fixed when the twenty open blockers of `validation/open_blockers.md` were triaged (the fix predates the triage, and a test now pins each): **E-016a** (S0: three flat HLA rows booked an unconditional per-carrier value), **E-016e** (S1: refusal routes wrote 0 over a refused value), **E-016f** (S1: silent parameter defaults in the pharmacogenomic tree), **E-024** (S2: two tooling-side blockers), **E-047** (S1: local ancestry on a variant-only callset), **E-048** (S1: the accessor layer bypassing the callable mask), **E-150** (S2: two tests that did not test what they claimed).

Found and fixed in the second and third batches (an error whose fix has not reached main is not listed; E-041, E-103, E-163, E-300 and E-311 are fixed in part, as each says):
- **E-001** (S1): the variant watch's SMN statement read a key the result does not carry, so a called SMN1 copy number printed as "no call".
- **E-003** (S1): the repository's quotes for the four Lynch genes, labeled "Prospective Lynch Syndrome Database ... Table 1", were not that paper's Table 1; the penetrance table holds the paper's own figures.
- **E-025** (S1): the registered BRCA2 penetrance was 0.55, called ascertainment-corrected, where its source's abstract prints 69% for a clinic-ascertained cohort, and the reference-case sequencing decision rests on it; the registry carries the printed figure.
- **E-038** (S1): the mitochondrial scan could not run safely when scans started together (the scanner names its temporary file from the output path cut at the first dot of the whole path), and it left a sample's variant table beside a dotted parent folder.
- **E-039** (S1): the full ancestry PCA labeled every call "high" whatever its margin; on 1,250 public founders a call with a small margin was right 57% to 87% of the time.
- **E-040** (S1): the mitochondrial section printed "detection floor 1%" at any depth, though the scan misses real variants as depth falls.
- **E-049** (S1): the state the pipeline promotes to a confident genotype rested on a mask that could not assert absence, so a state whose own contract forbade absence claims was the basis for one.
- **E-050** (S1): the BAM remedy for the carrier false-negative problem was printed to the run log and reached no report and no economic consumer, and its scan visited only some of the panel's entries.
- **E-051** (S1): the BRCA1 185delAG entry's rsID has two ALTs and no record said which one the panel screens, so its declared identity stayed partial.
- **E-054** (S1): a genotyping array exported as VCF was stamped whole-genome, so a report said "not covered by this sequencing" about loci never probed, and the modules that read only arrays saw a genome.
- **E-055** (S1): the carrier screen refused every indel on a chip file, so a chip's F508del, BRCA2 6174delT, 185delAG and four more panel indels were silently never screened.
- **E-059** (S1): a gene-level adjudication was written onto a drug-specific finding: the CPIC SSRI no-change verdict printed on the clopidogrel row that four clopidogrel decisions price.
- **E-060** (S1): a sum of no evidence-supported row printed as "$0 ... every material input sourced", and the qualified card called zero "a measured zero" beside "no pathway is modeled end to end".
- **E-061** (S1): the CAD panel's score and variance counted the three 9p21 variants as independent when they are one signal (r² 0.85 to 0.97 among the 2,504 public 1000 Genomes samples), so its "top fifth" was neither a fifth nor the genome-wide score's.
- **E-100** (S1): the BRCA men rows set 2019-dollar costs against the 2026 threshold (found by the change audit on public genomes).
- **E-101** (S1): the 9p21 trio was also summed as three signals in the "9p21 + Lp(a)" compound coronary finding and in the longevity panel.
- **E-102** (S1): the CAD statin decisions netted a 2019-dollar saving directly against the 2026 threshold; the decisions now declare their cost year and are restated.
- **E-103** (S1, in part): a polygenic panel's percentile was read off a normal curve whose tails are the wrong shape for a score led by one rare large effect, so far more than 5% of people landed in a "top 5%" tier; it is the exact rank now, with the CAD tier text, the three panel frequencies it read are corrected (E-104), and the within-ancestry table for every panel stays in the ledger.
- **E-151** (S1): the HLA-B*58:01 / allopurinol decision's identity was authored in three places that disagreed and a fourth that had none.
- **E-153** (S1): `--hla-typing` reached the allergy section only, so a person's clinical HLA result never reached the HLA section, the emergency card or the HLA economics row.
- **E-250** (S1): the units about a called finding said an absence may be stated ("You do not carry p.Phe508del." for a heterozygous carrier).
- **E-255** (S1): the Y caller read every Y row the parser put in the frame with no floor, so once the table had a GRCh37 address a woman's mis-mapped Y calls reached it.
- **E-300** (S1, in part): recommendation lines were phrased as confidently as the two CPIC guideline lines, though the program's own records say no guideline backs them; they carry grades now, and the pages whose lines record no tier are E-312.
- **E-301** (S1): the PDF clipped the rightmost column of 40 tables (a table wider than the printable width scrolls on a screen and clips on paper).
- **E-303** (S1): a supplement ranked "Recommended" or "Essential" on association-tier evidence read "Recommended" beside an "Informational" pill.
- **E-304** (S1): page one showed the input grade and a 100% call rate and nothing of the panel coverage, which the data-quality section said deep in the report.
- **E-306** (S1): the retail comparison sat among the economic results, and the analysis charged a different price than the comparison used, with nothing to reconcile them.
- **E-407** (S1): six gene role sentences stated more than UniProt's function text, with its hedges dropped.
- **E-022** (S2): the parallel-run timeline recorded each test twice and only its call phase, so it could not say where half of a run's time went.
- **E-023** (S3): the local page had two things called "Start here": the first-visit guide and a run's own page.
- **E-041** (S2, in part): a test run after `--licensed-sources on` read the research build's larger drug list, because a run sets the build variable for the whole process; each test now gets the variable back as it found it. A second run in one process still keeps the first run's mode, which the ledger keeps open.
- **E-042** (S2): the ancestry panel experiment dropped every record without an rsID and crashed on the 1000 Genomes phase 3 files, which carry none.
- **E-043** (S3): the local-model checker accepted a text that widens the permitted absence of one variant to the condition or to a reassurance.
- **E-044** (S2): the harness counted watched words, not claims, and its first evidence text called every use a phrasing the checker misses; most uses in accepted held-out text are hedges.
- **E-045** (S2): a run without `--model` asked for `qwen3:14b`, which was never measured and is not installed on the author's Mac, so it stopped at its first stage; the default is the measured personal default (closed by E-401).
- **E-106** (S2): the economics parameter check imported the polygenic engine inside a function, against the rule that nothing under `econ/parameters` imports `risk`; the product side now hands the engine's CAD panel to the check. **E-365** (S2) is the same defect found again on the merged tree.
- **E-154** (S2): a typing file that holds valid JSON but not an object raised an AttributeError out of the allergy block; it is reported.
- **E-155** (S2): the carrier panel's compound-heterozygote question had one boolean for phase, read as "trans" by the recessive branch and as "no compound question" by the codominant one; it has three states.
- **E-156** (S2): the read-callability block emitted an empty placeholder on a line of its own, so every report gained a blank line in the carrier section; the page is byte-identical to the old one when no alignment states exist, pinned by checksum.
- **E-157** (S2): the allopurinol decision priced every HLA-B*58:01 carrier from the one stratum, the lowest, that the only US evaluation publishes, and booked a value the findings row refused; it books nothing while the stratum is not established.
- **E-158** (S2): the base case priced the switch at the paper's 2016 brand price, many times today's generic premium; the base case is today's US generic price and the brand price a labeled scenario.
- **E-159** (S3): a carrier whose ancestry stratum cannot be chosen got a row that said "not valued" and showed nothing of what the paper says; the published strata are shown, labeled and unapplied.
- **E-160** (S2): the CPIC level A module wrote its coverage document with a raw `write_text` from production code and failed the emission audit; the writer moved out of the product module.
- **E-161** (S2): the carrier page's read states scanned IRF6 rs642961 for the wrong allele (the panel's risk allele is the reference base) and gave read states to three entries the panel does not screen.
- **E-162** (S2): a genome the ancestry module calls Admixed American fell to the European model default as if no call had been made, because the resolver knew only "Hispanic"; the exact label is read as the Hispanic carrier-frequency group, with a note on the page. **E-350** (S2) is the same defect found again on the merged tree.
- **E-163** (S2, in part): the allele frequencies of the PheWAS, Mendelian randomization and genetic-age tables were never read against measured frequencies, and two SORT1 entries carried the minor allele's letter beside the common allele's frequency; the frequencies and the two letters are corrected, and six of the eight remaining letter-or-sign questions are settled from the GWAS Catalog (two stay open, and the entries that cannot be scored stay listed as such).
- **E-200** (S2): every test worker spent minutes collecting the suite before its first test, because the WGS parity test file ran the whole report harness when pytest imported it.
- **E-201** (S2): the change audit hid the build id as a field that differs on every run, but it moves only with the code, so a build change had no cause.
- **E-203** (S2): the change audit's "unexplained" count was read as a clean bill, but broad causes (wide ratio bands) can absorb a second defect; a lint lists every cause whose band is wider than 1%, and the audit runs the price-year scan as a standing rule.
- **E-204** (S3): `docs/LOCAL_WEB.md` said the page starts a run with `caffeinate -im` where the script uses `-dim`.
- **E-205** (S2): the first real run of the Linux proof failed at the product wheel, which was mounted as `product.whl`, a name pip refuses; it is mounted under its own name and both scripts refuse a name pip would refuse.
- **E-207** (S2): the local API and page could not start on a machine without git, because `git rev-parse` ran before anything was decided.
- **E-208** (S3): the changelog spelled out the partner contract's old name where only listed files may.
- **E-209** (S3): `--report-mode` was neither on the local page nor in the list of options the page leaves out.
- **E-251** (S2): the evaluation harness checked each synthetic finding with an envelope written from the facts, including an observed state, while the engine builds its envelope from the unit.
- **E-252** (S2): the Y caller said `resolved` for a call whose child clades it could not read at all; it says `under_resolved`.
- **E-253** (S3): the Y caller said `resolved` for a call that stopped above children the file did not test (a chip's R1 with R1a and R1b untested); it says `under_resolved` and names them, so most chip Y calls read "partial" with a lower confidence label, and the list of branches not tested reads reference blocks as the walk does.
- **E-254** (S2): a heterozygous Y genotype voted with its first allele, so a read that mapped to the Y from elsewhere cast a vote; it casts none. This is optional and the project's to confirm: it reverses a reading an earlier test pinned.
- **E-257** (S3): on GRCh38 the Y path stopped above the clade that GRCh37 reached for some public men, and 13 backbone markers had no GRCh38 address; they have one now, which fixes the O men. The other stops were a different error, E-258 (below).
- **E-302** (S2): two HTML ids occurred twice in the main report (`detoxification` and `wellness`), so a contents link or an anchor could land on the wrong section.
- **E-305** (S3): the model-audit text said "rows certified" for rows the authors themselves source-checked, which a reader takes for outside certification.
- **E-307** (S2): the economics page printed "REFUSED · REFUSED" (a badge repeating its qualification) and engine constants and ids as words.
- **E-308** (S2): hundreds of text elements were below 4.5:1 contrast in light and dark mode (the dim token, dimming by opacity, an undefined accent whose fallback always applied, fixed pale grays).
- **E-309** (S3): the only report was the comprehensive one, with nothing shorter for a personal or a professional reader.
- **E-310** (S3): the professional report held the pharmacogenomics section whole, with its folds printed open; a compact table leads the section, every finding is a row, and the folds collapse in print.
- **E-311** (S2, in part): after E-308, dozens of text elements were still below 4.5:1, because the stylesheet wrote amber, red, purple and pink text in fixed colors; those are on theme tokens, and the inline colors in other renderers stay listed for their owners.
- **E-312** (S2): the pages whose lines record no evidence tier (the life-stage playbook, exercise, wellness, environmental optimization, holistic synthesis, longevity and the personalized plan) gave a reader no sign that they carry no grade; each says so in one line.
- **E-313** (S2): the header of every report said "a curated variant database (400 SNPs)" while the table held more; it counts the table.
- **E-315** (S2): printed from a browser set to dark mode, the report kept the dark theme's tokens; paper is light whatever the scheme.
- **E-316** (S3): the compact pharmacogenomics table's cells were labels, a colon and a list; they are clauses.
- **E-317** (S2): the economics parity gate called a canonical result with no value "not rendered anywhere" unless its raw identity was in the page text, though the reader-text boundary says identities in words; and the boundary had no words for provisional identities.
- **E-318** (S3): the page header's title line was wider than the printable width once the version label grew; it may wrap on paper.
- **E-319** (S3): the printed coverage table's question column broke "Confidence" in the middle of a word.
- **E-351** (S2): the raw-locus membership ratchet counted a third `rsid not in snps_df.index` in the carrier module, the chip indel reader's guard.
- **E-352** (S2): three tests named the lumped CYP2D6 caption that the split retired.
- **E-353** (S2): the read-scan provider-file lookup had a silent broad handler and read the scan's call without a check.
- **E-354** (S2): the CYP2D6 split added two live findings to the validation scenarios, and the hand-written counts in the audit appendix, ledger and matrix did not follow.
- **E-355** (S2): testing became the best strategy in every draw of the synthetic BRCA1 scenario, so the uncertainty page's probability-gate test found nothing to withhold.
- **E-356** (S2): two tests written against an older contract failed where two pieces of work met (a read-scan stub without the SMN key, and a generic profile where the caller now names its tool).
- **E-357** (S2): two guards did not know a file the batch adds (the emission audit and the old-spelling test).
- **E-358** (S3): the portfolio closure document was stale against its own generator.
- **E-359** (S3): the error-ledger copy cites code lines and failed the line-citation test; the copy is marked a historical record, as the repository's other dated records are.
- **E-360** (S3): the public research sheets read "reproductive: cftr partner screening" once the reader-text boundary ran first, because a kind the public form does not know had no words.
- **E-361** (S3): the limitations register's panel table held the loci the panels asked for before each locus was counted once.
- **E-362** (S3): a test pinned the exact text of the batched fragment's gate, which the report modes changed.
- **E-363** (S3): one new ruff finding, a quoted annotation.
- **E-364** (S3): two tests failed on the merged tree because of the changelog's own text and the missing report-mode option on the local page (E-208, E-209).
- **E-400** (S3): the personal-run script set `GENOMELENS_EXECUTION_MODE=personal_local`, which no code reads; the line is gone.
- **E-401** (S3): the documents and `--help` said the default local model is `qwen3:14b` while the code made another the personal default; one constant decides, and the help and USAGE.md follow it.
- **E-402** (S3): in the neurodevelopment section's common-variant cell, every branch with an unreadable result gave bare-count fragments as its reasons; they are whole sentences.
- **E-403** (S3): the same cell's "not read: not looked up (no variant calls or chip genotypes)" reasons were fragments.
- **E-404** (S3): the reason a read check was not done nested parentheses on the page and in the run log.
- **E-405** (S3): the in-file cell said "None is classified disease-causing" with no antecedent, a "conflicting and uncertain" tally with no noun, and a reads tally that left out disease-allele positions.
- **E-406** (S3): UniProt accessions that open with the letter O were set in the monospace fallback, where O reads as zero.
- **E-408** (S3): the research score caveat said accuracy "falls outside that group, as the table shows" though the table has two groups on either side of the held-out value, and it called a squared partial correlation a share of all test-score variation.

Found and fixed in the fourth batch (E-057 and E-165 are fixed in part, as each says; E-103, E-163 and E-257 above are updated by it):
- **E-057** (S1, in part): six carrier-panel entries were declared identity-verified at a site whose sibling ALT is also a classified ClinVar record while their coordinate rows were `INTENT_UNKNOWN`; the builder now reads a carrier row under the panel's own variant label, which confirms four (CFTR G542X, W1282X, N1303K and PAH R261Q) in both rows, and HBB E6K and ACADM K304E stay unknown on purpose because their labels count the mature protein.
- **E-104** (S0): three polygenic panel allele frequencies were not the frequency of their effect allele (TP53 P72R in the breast panel, CLU in the Alzheimer's panel, APOA2 in the BMI panel), so every genome's z-score and percentile on those panels was off; they are the observed European frequencies now.
- **E-107** (S1): after the Admixed American alias, an AMR-called genome's ancestry attribute read "Hispanic", which the polygenic code mapped to no group, so its CAD percentile stayed European-centered and the AMR table never applied; the attribute is read as the AMR group.
- **E-108** (S1): a Mendelian randomization row whose exposure has a negative effect read "elevated {exposure}" with the action "Reduce {exposure}" when the person's score was low, the opposite of the data; the word follows the sign of the exposure score ("low", with the action "Raise ... exposure toward the average").
- **E-164** (S2): four weights in the PheWAS, Mendelian randomization and genetic-age tables pointed the wrong way against every source that reports a direction (platelets at ARHGEF3, total testosterone at SHBG, vitamin B12 at CUBN and FUT2); they are flipped, magnitudes kept.
- **E-165** (S1, in part): the saved tier-1 summary carried only a tier and a percentile per panel, so a real run's economics rows always named the stale "European-centered normal curve" as their percentile basis and the within-ancestry replacement never fired; the summary carries the basis now, and the within-ancestry score follows in a later batch.
- **E-258** (S1): the hand-written Y backbone's E, J and O nodes carried six markers that read ancestral in men of those clades, so on a whole-genome file their reference-block votes excluded the true branch; the six votes are withheld. This changes Y calls and is the project's to confirm.
- **E-259** (S2): the FHIR export called every input a consumer-chip file on GRCh37, put the input file's label inside the bundle, claimed profiles and codes the guide does not support, wrote LOINC codes that do not exist or mean something else, and wrote "Homozygous" for every variant call whatever its dosage; it claims only what it can support.
- **E-260** (S1): the Y caller stopped every R1a man at R1 and labeled the stop "resolved" with high confidence, because five backbone votes read ancestral in every man of their node; the five votes are withheld.
- **E-320** (S1): the imputation cache, which holds the genotypes imputed for a person, sat inside the checkout when `GENOMELENS_HOME` is unset and nothing ignored or refused it; `.gitignore` and the privacy guard now do.
- **E-321** (S2): the privacy guard refused a run's files by name and genomic files by extension but had no rule for the private run store itself, so a file no rule lists, such as the genome a person uploads to the local page, passed it; it refuses any path under `private_runs/`.
- **E-322** (S3): the failed-categories list (the categories whose AI step failed, the model, the time and two paths) was not refused by the guard; it is refused in any folder.
- **E-323** (S3): `.gitignore` named three private run folders and nothing asked the guard about them; the guard's rule names all three and a test holds it to `.gitignore` in both directions.
- **E-325** (S2): an accessibility check found, on the main report of every mode, no `h1`, no `main` landmark, links in running text not told apart from the text, and table boxes the keyboard could not reach; the title is the `h1`, `main` holds the report, links are underlined and table boxes are focusable.
- **E-366** (S3): the reader-text boundary printed a gene symbol in lower case wherever it put an identity in words ("provisional finding: apoe", "reproductive: cftr partner screening"); acronyms and gene symbols keep their capitals.
- **E-368** (S1): a Mendelian randomization row that failed the $100 test still took its outcome's one slot and hid a later, larger row for the same outcome; a row takes the slot only if it passes every test, and the largest avoidable cost keeps it.
- **E-327** (S3): the exported PDFs had no structure tree, no document language and no outline, so the longest report had no bookmark and a screen reader had nothing to navigate by; the PDF is exported tagged, with its language and an outline of its headings.
- **E-329** (S3): on paper the summary report's drug-by-gene grid split its gene headings ("CYP2 / D6", so a split CYP2C9 and CYP2C19 read alike) and the carrier table split "Genotype", "Variant" and "Pathogenic"; the two tables break a word only when nothing else fits.
- **E-369** (S3): the limitations register's panel table held the Y-DNA panel's loci from before the Y backbone votes were withheld, so its test failed; the table and the first limit's totals follow the program.
- **E-426** (S2), in part: the identifier tables in `data/` did not say which release of their source they copied, so a classification that had moved since could not be told from an error. `data/identifier_table_releases.json` now names, for every table of rsIDs, alleles, genes or classifications, how it was made and which release it reflects; where that cannot be established it says "unknown, rebuild needed" (five tables today) and does not guess. `data/PROVENANCE.md` carries the same block, the three builders (the ClinVar variants, the dbSNP alleles and the rsID gene map) record NCBI's own build and update time when they write a table, and a test fails for an identifier table with no entry. No row of any table changed. The per-variant sources of the typed polygenic, PheWAS and Mendelian-randomization tables are the other part of the entry.

### Not in this entry
Fixes that are in the error ledger but not yet in main (later addenda of the fourth batch, if any), and the errors the ledger lists as open or accepted, are not named here. The freeze adds its own lines: the cover label "v2.0" in place of "v2.0 (release candidate)" and the package version 2.0.0.

---

## [7.1.0] — 2026-08-23 — Real-world adherence, econ package, clean CI

### Added
- Adherence layer — trial efficacy discounted to real-world effectiveness on both benefit and ongoing cost
- Three adherence archetypes keyed on what acting asks of the person; all sampled in PSA
- Naive, pooled-efficacy and realized-effectiveness reported as three tiers, not one number
- Cost-effectiveness acceptability curve drawn as inline SVG; the table moves behind a disclosure
- CI workflow — tests on 3.10/3.11/3.12, ruff, mypy, end-to-end report, and a DNA guard
- `econ/` package grouping the eight health-economics modules

### Changed
- Emergency card is written on every run; `--no-emergency-card` opts out
- Personal economic sheet reports on the same adherence basis as the pooled analysis
- Published-model comparison now gates on each case's declared tolerance
- README: live CI badge, honest test count, real output listing instead of broken screenshots

### Fixed
- `weasyprint_available()` always returned True after an unused-import autofix removed the probe
- Closure captured a loop variable in the VCF writer and the decade planner
- mypy config applied `strict` globally from a per-module section — 2,250 reported errors were one config line
- Two trait rsIDs were fetched and never reported; marker count corrected 48 → 46
- ruff and mypy both clean

---

## [7.0.0] — 2026-08-23 — Economic model rebuilt on cited parameters

Most dollar figures changed, several went down substantially.

### Added
- Parameter registry — source, PMID/DOI, distribution and provenance tier per parameter
- Pooled cost–utility engine — findings combined on the risk scale, not summed
- Cost, QALYs, ICER and INMB reported separately
- Cohort state-transition model against the US life table
- PSA, CEAC, tornado, EVPI, EVPPI, breakeven
- Efficiency frontier with extended dominance
- Second Panel dual perspective, impact inventory, CHEERS 2022 checklist
- Subgroup analysis by age and sex; equity-weighted distributional analysis
- Prospective estimate of whole-genome sequencing value
- Plain-language layer — number needed to screen, healthy days, payback period
- mtDNA maternal lineage chain with per-branch evidence

### Changed
- Coverage reported against the whole model: ~350 parameters, 47% PMID/DOI, 99% sourced
- One budget-impact analysis, under ISPOR conventions
- The two cohort models scoped explicitly in `docs/METHODS.md` §20
- Withdrew the ≈$24,070 GIAB headline rather than updating it — not re-run since

### Fixed
- Eight finding sources summed onto one anchor, claiming a 79% risk reduction
- Same genotype valued twice across panels
- Unsourced longevity term producing 54% of the total on one genome
- Reproductive findings monetized against stated policy
- PSA reported cost-saving in 100% of runs — parameters pinned outside the loop
- Seven conditions sharing one QALY decrement
- Negative ICER reported alongside a "dominant" verdict
- EVPPI exceeding EVPI
- Budget impact crediting decades of savings to five years
- Strategy comparison built from hard-coded multipliers, on the wrong cost basis
- mtDNA marker at 12705 inverted; I/W/X reachable under R instead of N

### Tests
- 562 → 729

---

## [6.23.0] — 2026-07-30 — Phase 3 predictors + Value-of-Information health-economics engine

### Added

- **`novel_variants.py` (Phase 3)** — an offline computational-predictor screen for
  variants *not* in ClinVar. A pluggable predictor registry (AlphaMissense, REVEL, CADD,
  SpliceAI, gnomAD) is queried by `chrom:pos:ref:alt` via pysam/tabix; findings are labeled
  computational predictions, deduplicated against the Phase-2 ClinVar screen, and
  independently license-toggleable (`--commercial-safe`). Degrades gracefully when tables or
  `pysam` are absent.
- **`value_of_information.py`** — a decision-analytic health-economics engine: net monetary
  benefit with 3% discounting of costs and QALYs, sourced cost-of-illness and published
  pharmacogenomic cost-effectiveness inputs, ex-ante / ex-post / chip→WGS-marginal
  value-of-information, and a seeded Monte-Carlo PSA (CEAC + tornado). Runs on both chip and
  whole-genome input.
- **AI hallucination guardrails** — module interpretations are grounded only in the
  deterministic findings under a strict no-invention prompt, and a post-generation validator
  flags or drops any figure the model introduced that is not in the source data.
- **`setup.py` predictor downloaders** (`--predictors`, `--alphamissense`, …) and a tracked
  `reference/PREDICTOR_LICENSES.md` attribution manifest.

### Changed

- **rsID-independent build detection** — whole-genome VCFs whose variants lack rsIDs (e.g.
  GIAB) now resolve the reference build from the VCF header (`##contig` lengths) and via a
  new `--assume-build` flag, and proceed through the VCF-native modules instead of aborting.
- Version tag simplified to plain semantic versioning (dropped the `-premium` suffix).

### Tests

- +18 (novel-variant screen, VOI engine, AI grounding guard, section wiring); 386 passing.

### Validation

- Functional end-to-end run on the public **GIAB HG001 (NA12878)** genome with no runtime
  errors — build detection, Phase-2 ClinVar, Phase-3 predictors, and the health-economics
  engine. Outputs are computational estimates, not accuracy-validated against a clinical
  truth set.

## [6.22.1-premium] — 2026-07-28 — ClinVar auto-update

### Changed

- **`setup.py --clinvar` is now auto-updating.** Instead of blindly skipping an
  existing table, it HEADs NCBI for the ClinVar ``Last-Modified`` and compares
  it to a ``.meta.json`` sidecar written at last distill — re-downloading only
  when a newer ClinVar release exists (ClinVar republishes ~weekly). Offline
  with a table already present → keeps the existing one.
- **New `--clinvar-refresh`** forces an unconditional rebuild.
- The clinical-variants screen reads the sidecar's distill date and logs a
  freshness nudge (re-run `--clinvar`) once the local table is >45 days old;
  the report result now carries `clinvar_date` / `clinvar_stale`.

### Tests

- +1 (freshness fields surface + stale flag); 369 passing, 1 skipped.

## [6.22.0-premium] — 2026-07-28 — Phase 2: ClinVar rare/pathogenic-variant screen (WGS)

### Added

- **`clinical_variants.py`** — the sequencing-grade layer a chip can't reach.
  Streams a whole-genome/exome VCF against a distilled **ClinVar** table for
  known Pathogenic / Likely-pathogenic variants and classifies each:
  * **ACMG secondary finding (actionable)** / **carrier** (recessive het) /
    **affected** (recessive homozygous) / **possible compound heterozygote**
    (two distinct P/LP variants in one recessive gene — phase unknown) /
    dominant-risk / X-linked / **inheritance-unknown** (first-class, never guessed).
  * **Zygosity resolved against the matched ALT** (a `1/2` multiallelic sample
    is heterozygous for whichever ALT matched).
  * Confidence graded by **ClinVar review stars** (verified `CLNREVSTAT`
    mapping); only ≥1★ P/LP shown; VUS counted but not alarmed (flagged only in
    ACMG genes); 0★ excluded.
  * **Indel normalization** so anchor-base/left-alignment representation
    differences don't cause false negatives.
  * A **mandatory negative-result disclaimer** — an empty list explicitly does
    NOT mean "clear". Screening, not diagnosis; confirm in an accredited lab.
- **`setup.py --clinvar`** downloads ClinVar (GRCh37 + GRCh38) and distils each
  to a compact P/LP table (`reference/clinvar/`, gitignored); graceful-degrades
  when absent.
- New "Clinical Variants (ClinVar)" report section + nav + AI interpretation
  (fed into the module digest, per-module AI, exec summary, and chat).

### Fixed

- **Per-module AI 500 cascade on the local 30B model.** Changing Ollama
  `num_ctx` between calls forced a model **reload** that intermittently OOM'd
  → HTTP 500 (reproduced: 16384 OK, 4096 500, 16384 OK). Standardized on a
  single `AI_NUM_CTX = 16384` for every call (loads once, never reloads), added
  `keep_alive`, and a transient-5xx retry. See `docs/TROUBLESHOOTING.md`.
- Build detection was lost before the clinical-variants stage because
  pandas `.attrs` doesn't survive the enrichment `concat`; the detected build is
  now captured once and threaded as a local.

### Tests

- +29 (star/sig parsing, indel-normalized key, ALT-aware zygosity, full
  distill+screen across every classification branch, build gate, graceful
  degrade, negative-result disclaimer); 368 passing, 1 skipped.

## [6.21.0-premium] — 2026-07-26 — Dual input: consumer chip OR whole-genome VCF

The pipeline now accepts **either** a consumer chip export **or** a whole-genome/
exome VCF (`.vcf` / `.vcf.gz`) — Phase 1 of WGS support.

### Added

- **`genome_input.py`** — a dependency-free layer that:
  * detects input type (chip vs VCF);
  * converts VCF `GT` + REF/ALT into the pipeline's 2-char SNV genotype strings,
    with explicit, unit-tested rules for het/hom/haploid/multiallelic/no-call/
    indel/symbolic/out-of-range;
  * in a SINGLE streaming pass (stdlib `gzip`, memory-safe on a 100 GB file),
    **back-fills** curated registry positions the rsID-only VCF reader drops
    (the `snps` library skips every variant without an rsID — i.e. the entire
    position-only set), and **profiles** what the file contains that the
    pipeline can't yet interpret (total variants, count without rsID, count in
    ACMG actionable genes) — quantifying Phase-2 value with data.
- **Build safety:** back-fill selects GRCh37 vs GRCh38 positions from the
  auto-detected build and **refuses** (logs + skips) on `mixed`/`unknown` rather
  than guessing — a silently-wrong genotype at a curated clinical variant is
  worse than an absent one.
- CLI `dna_file` now documents VCF input.

### Scope (honest)

Phase 1 makes both inputs produce a report and recovers curated-catalog
coverage for position-only variants; a WGS VCF also improves common-variant /
PGS coverage. It does NOT yet interpret rare/novel variants, ACMG findings, or
structural/repeat variation — that's Phase 2 (needs a ClinVar database + real
sequencing). The profiler now reports exactly how much is being left on the
table.

### Tests

- +18 unit tests (13 genotype-conversion cases, input detection, build-gated
  back-fill, build-gate refusal, profiling counts); 339 passing, 1 skipped
  (the pre-existing tier1_results.json integration test, which skips when that
  runtime artifact is absent).

## [6.20.0-premium] — 2026-07-26 — AI upgrade: whole-genome context + AI on all tiers (fully local)

The local-LLM analysis previously reasoned only over the tier-1 SNP category
findings — blind to the 11 higher-order modules. This release makes the AI
reason over the whole person, and gives every module its own AI interpretation.

### Added

- **Shared `_build_module_context()`** — a per-section-budgeted digest of every
  higher-order module (holistic synthesis / Genome Leverage, bloodwork PhenoAge
  + flagged labs, immunogenetics, neurochemistry, addiction, deep ancestry,
  blood type, family planning, trait genetics, environmental optimization,
  ancestry + haplogroups). Pure, None-safe, budgeted so no module crowds out
  the others.
- **Executive summary + cross-category synthesis are now module-aware** — both
  receive the digest and are instructed to integrate genetics WITH measured
  labs and to surface cross-domain interactions (immunogenetics × inflammation
  labs, neurochemistry × addiction, ancestry-diet × metabolic markers, Genome
  Leverage × lab trajectory). Holistic synthesis now runs BEFORE the AI so its
  Leverage Score frames the summary.
- **AI on all tiers** — `ai_interpret_modules()` generates a per-module local-AI
  interpretation for each module section (🧠 callout injected under each
  heading). Skippable with `--no-module-ai`.
- **Chat assistant** now reasons over the same shared digest (was missing 8
  modules).
- **Thinking-model robustness** — `call_ollama` gains a `think` toggle; the
  synthesis/interpretation calls disable reasoning so the whole token budget
  produces the visible answer (previously a `<think>` block could consume the
  budget and strip to an EMPTY section). Added a salvage guard so stripping
  never silently yields "".

### Changed

- Confidence audit: CACNA1C (rs1006737) cross-psychiatric call downgraded to
  **low** individual-level confidence with sharper "a single OR~1.2 common
  variant barely moves your personal risk" framing. Expanded-PGS caveat now
  states plainly that a percentile is a rank, not a probability — for a
  low-base-rate condition like schizophrenia (~1%) even a high percentile is a
  small absolute risk.

### Tests

- +7 (module-context budgeting + per-section representation, spec/section-id
  alignment, AI-callout injector); 322 passing. Live local run on qwen3:14b
  confirmed non-empty output with the enlarged prompts + think=False.

## [6.19.1-premium] — 2026-07-26 — Top-down bug sweep (4 real bugs fixed)

Static analysis (ruff F/E9/B across 66 modules) + a full synthetic-genome
end-to-end run (`--no-ai`, exercising `--compare-genome`, `--age`, and
`--bloodwork`) surfaced and fixed four real bugs that the unit tests — all of
which pass genotypes/ages directly — could not catch:

### Fixed

- **`--compare-genome` crashed with NameError.** `analyze_multi_person` /
  `render_multi_person_html` were used in `pipeline.py` but never imported into
  its `from analyze import …` block (V39 regression). Now imported.
- **Life-stage age fallback silently no-op'd.** The `--bloodwork` age fallback
  read the wrong key path; age actually lives at
  `bloodwork_result["clinical"]["age_used"]`, not top level. Extracted into a
  tested `resolve_age()` helper so a run with `--bloodwork` (age 41) now
  correctly highlights the 40s decade.
- **`--retry-failed` crashed with NameError.** `retry_failed_categories()` used
  `_cat_id` / `_patch_ai_section_in_html` / `md_to_html` as bare names; these
  are only re-exported via the module `__getattr__` shim (attribute access),
  which does not fire for in-function global lookups. Now imported explicitly.
- **Bad-usage error path raised NameError.** `pipeline.py` called
  `parser.error(...)` with no `parser` in scope when `dna_file` was missing
  without `--retry-failed`; now logs a clean message and returns exit code 2.
- Cleaned a duplicate `triglycerides` dict key in a bloodwork test.

Confirmed NOT bugs: two B023 "loop variable in closure" warnings
(`imputation._allele`, `life_stage_playbook.add`) are false positives — both
closures are invoked synchronously within the same iteration.

### Tests

- +3 `resolve_age` unit tests locking the bloodwork age key path (regressed
  twice); 315 passing. Full `--no-ai` pipeline verified end-to-end on a
  synthetic genome with all 11 new report sections rendering.

## [6.19.0-premium] — 2026-07-26 — Multi-Person Comparison (KING-robust relationship)

### Added

- **`multi_person_module.py`** — compares two genomes via `--compare-genome PATH`,
  writing a standalone `genome_comparison.html`:
  * **Proper relationship inference** using the **KING-robust kinship estimator**
    (Manichaikul 2010): φ = (N_HetHet − 2·N_IBS0) / (N_Het_A + N_Het_B) over
    shared autosomal biallelic SNPs — robust to population structure, no allele
    frequencies needed. Standard thresholds classify duplicate/twin / 1st /
    2nd / 3rd-degree / unrelated; **IBS0 refines parent-child vs full-sibling**.
    (Deliberately NOT naive percent-identity, which calls unrelated same-ancestry
    people near-siblings.)
  * **Genotype concordance** reported descriptively, with an explicit note that
    concordance is not relationship.
  * **Couple carrier risk** — shared recessive carrier status → 25% child-affected
    risk, tied to the Family Planning module.
  * Confidence scales with shared-marker count; &lt;200 shared SNPs → Indeterminate.
- **Privacy:** the second genome is never written to the repo; `genome_comparison.html`
  is gitignored; outputs go beside the user's `--output` path.
- **New `--compare-genome` CLI flag.**
- `REPORT_VERSION` → 6.19.0-premium.

### Tests

- +9 multi-person tests (identical→twin, unrelated, parent-child refinement via
  IBS0, too-few-markers, zero-denominator safety, sex-chromosome exclusion,
  duplicate-rsID dedup, chip-scale runtime, standalone render) and **+2
  integration tests** verifying the V35-V39 result dicts actually thread through
  `build_html_report` into rendered section ids (the wiring the analyzer
  unit-tests don't cover). `king_kinship` is fully vectorized (whole-chip
  600k-marker comparison in <1 s) and deduplicates non-unique rsID indices; the
  life-stage age fallback reads bloodwork's actual `age_used` key. 312 passing.

## [6.18.0-premium] — 2026-07-26 — Life-Stage Playbook (decade-by-decade)

### Added

- **`life_stage_playbook.py`** — decade-by-decade priorities (20s/30s/40s/50s/
  60s+) synthesized from the whole genome. Runs LATE in the pipeline — after
  `holistic_synthesis` — because its key input is the Genome Leverage Score.
  * Each decade = an evidence-based preventive-medicine baseline modulated by
    genome-specific items, each **tagged to its source module** (CHRNA5 never-
    smoke → 20s; BDNF Val/Val plasticity window → 20s-30s; APOE ε4 → earlier
    cardio/cognitive prevention; IFITM3 → flu-vaccine emphasis; leverage tier
    → "environment dominates, invest early"; reproductive variants → carrier
    screening window).
  * **Age-aware:** the current decade is highlighted ("you are here"). Age comes
    from the new `--age` flag, else `--bloodwork` labs; if unknown, all decades
    render un-highlighted with an explicit note — no silent default that could
    tell a 55-year-old "your 20s."
- **New `--age` CLI flag.**
- New "Life-Stage Playbook" report section + nav entry.
- `REPORT_VERSION` → 6.18.0-premium.

### Tests

- +7 unit tests (age→decade highlighting for 24/47/none, CHRNA5 in 20s,
  leverage framing, all five decades, source-tagging); 301 passing.

## [6.17.0-premium] — 2026-07-26 — Environmental Optimization (actionable protocols)

### Added

- **`environmental_optimization.py`** — the "what to actually do differently"
  behavioral layer, three domains:
  * **Circadian light timing** — from CLOCK chronotype, a concrete morning-
    light / evening-dark / melatonin-timing protocol tuned to morning vs
    evening lean.
  * **Exercise-modality fit** — ACTN3 R577X + ACE I/D proxy → a power-vs-
    endurance lean with training-emphasis recommendations, framed as "shifts
    what responds fastest, not your ceiling."
  * **Vitamin-D seasonality** — vitamin-D-pathway variants (GC/CYP2R1/DHCR7/
    VDR) × **latitude** → a seasonal supplementation protocol. Latitude drives
    the recommendation (unambiguous); genotype modulates. Consumer-chip strand
    caveat stated explicitly.
- **New `--latitude` CLI flag** (default 40.0 °N) to tune vitamin-D seasonality.
- New "Environmental Optimization" report section + nav entry.
- `REPORT_VERSION` → 6.17.0-premium.

### Tests

- +7 unit tests (evening/morning chronotype protocols, power/endurance exercise
  lean, latitude-driven vitamin-D months, low-allele tendency, latitude-only
  guidance with no genotypes); 294 passing.

## [6.16.0-premium] — 2026-07-26 — Trait Genetics (honest genotype-level, no fabricated PGS)

### Added

- **`polygenic_traits.py`** — genotype-level single-variant trait reporting.
  A deliberate honesty decision: **no polygenic percentiles are invented.** A
  real trait PGS needs thousands of weighted variants standardized against a
  reference distribution; no trait PGS scoring files exist locally, so a
  percentile from a handful of SNPs would be fabrication. Instead:
  * **Chronotype & sleep** — CLOCK rs1801260 (morning/evening), PER2, ABCC9
    sleep-duration, DEC2 rare short-sleeper.
  * **Taste, smell & diet** — TAS2R38 bitter (PTC) tasting, OR6A2 cilantro
    soapy-taste, ABCC11 earwax/body-odor, asparagus anosmia, photic sneeze.
  * **Appearance & physical** — HERC2 eye color, MC1R red-hair/skin, IRF4
    freckling/photoaging, EDAR hair morphology.
  * **Structural no-score cap** for height (too polygenic to call from a chip),
    cognition and personality (low-signal + socially fraught). These return an
    *explanation of why no number is given*, not a score — a hard design limit,
    not a caveat bolted onto a fabricated value. Cognitive *style* stays in the
    Neurochemistry section (COMT/BDNF), framed as style, never an IQ measure.
- New "Trait Genetics" report section + nav entry.
- `REPORT_VERSION` → 6.16.0-premium.

### Tests

- +7 unit tests (TAS2R38 taster/non-taster, HERC2 eye, ABCC11 earwax, no
  percentile/score fields ever emitted, no-score polygenic notes present,
  empty input); 287 passing.

## [6.15.0-premium] — 2026-07-26 — Family Planning (reproductive genetics upgrade)

### Added

- **`family_planning.py` upgrade** — new `analyze_family_planning()` producing an
  in-report reproductive-genetics section (the existing standalone carrier page
  is untouched). Reasons quantitatively about what findings mean for future
  children, with two disciplines held throughout:
  * **Transmission probability ≠ disease probability.** Dominant variants show
    50% per-child transmission AND a separate penetrance descriptor — never
    collapsed into one scary number.
  * **mtDNA transmission is sex-gated.** A male passes essentially no mtDNA to
    his children; a female passes hers to all of them. The section renders the
    correct maternal-line note per inferred sex.
  * **Recessive compound risk** via Hardy-Weinberg random-partner math:
    P(child two-copy) = P(partner carrier) × 0.25 (carrier parent) or × 0.5
    (affected parent), with European carrier frequencies stated and a
    penetrance-adjusted clinical-risk range.
  * **Hereditary-cancer partner screening** — flags that most syndromes (HBOC,
    Lynch, Li-Fraumeni) are dominant (partner screening not the lever), while
    recessive MUTYH-associated polyposis is the one where partner screening
    genuinely matters.
- New "Family Planning" report section + nav entry.
- `REPORT_VERSION` → 6.15.0-premium.

### Tests

- +7 unit tests (HW math, transmission/penetrance separation, mtDNA sex-gating
  M/F, semi-dominant handling, MUTYH partner-relevance, affected-parent math);
  280 passing.

## [6.14.0-premium] — 2026-07-25 — Addiction Genetics module

### Added

- **New `addiction_genetics.py` module** packaging the well-established addiction
  genetics literature into a proper report section. 12 loci, 5 sub-panels:
  * **Alcohol** — ADH1B rs1229984, ALDH2 rs671 (Asian flush), CYP2E1
    rs2031920, ADH1C rs1693482, GABRA2 rs279858 (dependence-risk).
  * **Opioid / reward** — OPRM1 A118G rs1799971 (naltrexone response +
    opioid-dosing flag), DAT1 rs27072.
  * **Nicotine / stimulant** — CHRNA5 rs16969968, CYP2A6 rs1801272.
  * **Cannabis / endocannabinoid** — CNR1 rs2023239, FAAH C385A rs324420.
  * **Stress × substance-use** — CRHR1 rs110402, FKBP5 rs1360780 (gene ×
    childhood-adversity interaction).
- **Composite susceptibility profile** — separate alcohol tier + overall tier,
  each with narrative and driver counts.
- **Clinically-useful flags** — naltrexone response prediction (OPRM1 G-carrier
  → strong response), opioid post-surgical dose adjustment, "never start
  smoking" for CHRNA5 A-carriers, esophageal-cancer risk warning for ALDH2*2
  carriers who drink, trauma-informed-care alert for FKBP5 T-carriers.
- 11 new SNPs registered with primary-paper citations.
- Wired into pipeline, renderer (new "Addiction Genetics" section + nav entry).
- `REPORT_VERSION` → 6.14.0-premium.

### Tests

- +7 unit tests (ADH1B protection, ALDH2 esophageal flag, GABRA2 risk, OPRM1
  clinical flags, CHRNA5 never-smoke, alcohol strong-protection combo,
  empty-input); 273 passing.

## [6.13.0-premium] — 2026-07-25 — Holistic Synthesis: cross-panel patterns + Genome Leverage Score

### Added

- **New `holistic_synthesis.py` module** — the cross-panel pattern-detection
  layer that catches insights only visible when multiple modules are combined:
  * **FUT2 non-secretor × elevated hs-CRP** — non-secretor microbiome
    baseline may inflate CRP; trend matters more than absolute values.
  * **Fasting glucose ≥100 × HbA1c <5.7** — flags acute-stress /
    poor-sleep morning-of-draw pattern rather than real dysglycemia.
  * **APOE ε4 × elevated LDL/ApoB** — flags the ~2× lipid amplification
    that ε4 carriers face.
  * **CHRNA5 A-carrier × non-smoker** — recognizes an actively realized
    prevention success.
  * **Ancestral diet fit** — European + LCT + Yamnaya × EEF → Mediterranean
    + dairy diet is genetically appropriate, not just generically healthy.
  * **BDNF Val/Val + adaptive neurotype + young adult** — deliberate
    practice compounds materially more; window matters.
  * **HFE clear × ferritin > 300** — high ferritin without HFE points to
    inflammation, diet, alcohol, or fatty liver, not hemochromatosis.
  * **Coffee protocol synthesis** — COMT × MAOA × CYP1A2 → specific dose
    and timing recommendations.
- **Genome Leverage Score (0-100)** — composite of protective/adverse findings
  across APOE, PRS panels, longevity variants, immunogenetics headlines,
  neurochemistry composite, PhenoAge acceleration, and flagged clinical
  markers. Buckets into Very Favorable / Favorable / Balanced / Actionable Risk
  with a narrative on the "environment = trajectory" leverage implication.
- **Ranked priority actions** — top 6 cross-panel insights ranked by severity ×
  confidence × modifiability × actionability.
- New "Holistic Synthesis" report section rendered immediately after the
  Executive Summary (meta-view leads the report).
- `REPORT_VERSION` → 6.13.0-premium.

### Tests

- +6 unit tests (glucose/HbA1c discordance, FUT2×CRP, APOE×lipid,
  favorable-genome leverage, CHRNA5 prevention, empty-input); 266 passing.

## [6.12.0-premium] — 2026-07-25 — Neurochemistry module (COMT / MAOA / BDNF composite phenotype)

### Added

- **New `neurochemistry.py` module** packaging the "warrior vs worrier" COMT
  literature with MAOA, BDNF, DRD2/DRD4, 5-HTT, HTR2A, TPH2, CACNA1C, OPRM1,
  and CHRNA5 into a composite phenotype with concrete recommendations:
  * Stress-response profile (warrior/worrier/adaptive middle)
  * Plasticity tier (BDNF-driven learning capacity)
  * Stimulant response prediction, SSRI response prediction
  * Caffeine protocol (dose/timing tuned to genotype)
  * Meditation-style fit (focused-attention vs open-monitoring vs somatic)
  * Career neurotype signature
  * Addiction / substance flags (CHRNA5 smoking + OPRM1 opioid/naltrexone)
- 10 new SNPs registered (rs4633, rs6323, rs1800497, rs1800955, rs25531,
  rs1006737, rs6313, rs1799971, rs4570625, rs16969968).
- Wired into pipeline, report section (nav + body), chat context.
- `REPORT_VERSION` → 6.12.0-premium.

### Tests

- +8 unit tests (COMT classes, MAOA, BDNF, CHRNA5, composite completeness); 260 passing.

## [6.11.0-premium] — 2026-07-25 — Immunogenetics + Ancestral Story

Two big additions that connect the ancestry, viral-resistance, and historical-
selection threads into the story no consumer service tells.

### Added

- **New `immunogenetics.py` module** — comprehensive viral / bacterial /
  parasitic resistance + Historical Selection Timeline:
  * **Viral**: HIV/CCR5-Δ32 (rs333), norovirus & rotavirus/FUT2 (rs601338),
    hepatitis C spontaneous clearance/IL28B (rs12979860), hepatitis B/HLA-DPB1
    (rs9277535), COVID-19/OAS1 (rs2660) + 3p21.31 Neanderthal haplotype,
    influenza/IFITM3 (rs12252) + MX1, prion disease/PRNP codon 129 (rs1799990).
  * **Bacterial**: plague/ERAP2 rs2549794 (Black Death survivor allele — Klunk
    2022 Nature), sepsis & RSV/TLR4.
  * **Parasitic**: P. vivax malaria/Duffy (rs2814778), P. falciparum/HbS &
    G6PD deficiency.
  * **Autoimmune trade-offs**: PTPN22, STAT4, IRF5.
  * **Historical Selection Timeline** — every protective variant mapped to the
    historical pandemic that likely selected for it (Black Death, malaria
    endemic zones, kuru, endemic gut viruses, hepatotropic viruses).
- **New `ancestral_story.py` module** — long-form Ancestral Story narrative
  weaving haplogroups, deep-ancestry components (Yamnaya/EEF/WHG), and the
  immunogenetics selection timeline into a chapter-structured story. Two
  modes: deterministic template (always runs) and AI-enhanced (uses local
  Ollama when available — a rich structured prompt asks for religions,
  foods, wines, and historical events to be woven into a 2,000-4,000-word
  narrative).
- New report sections: **Immunogenetics** and **The Ancestral Story**, both
  wired into the pipeline, renderer, and chat context.
- `REPORT_VERSION` → 6.11.0-premium.

### Tests

- +8 unit tests (CCR5, FUT2, IL28B, PRNP, ERAP2, timeline, empty-input, story
  template mode); 252 passing.

## [6.10.0-premium] — 2026-07-25 — Blood type (ABO + RhD + FUT2 secretor)

### Added

- **New `blood_type.py` module** predicting ABO phenotype/genotype (A / B /
  AB / O — including hidden recessive-O carrier flag), Rh(D) status, and
  FUT2 secretor status. Wired into report + chat context.
  - **ABO**: uses rs8176719 (delG frameshift = O allele), rs8176746, rs8176747,
    rs7853989 for A-vs-B backbone discrimination. Correctly handles the
    recessive nature of O (A/O genotype → phenotype A).
  - **Rh(D)**: prefers dedicated tag SNPs (rs590787, rs676785, rs2280330, rs660,
    rs586178) when present. When absent, uses a **coverage-based inference**
    over the RHD gene body (chr1:25.58-25.68 Mb): homozygous RHD-deletion
    individuals have essentially no calls in this region.
  - **FUT2 rs601338 secretor status**: AA = non-secretor (protective against
    noroviruses), G-carriers = secretor.
  - Consolidated blood-group string (e.g. "A+") with population-frequency
    context and prominent "not a clinical typing" disclaimer.
- `REPORT_VERSION` → 6.10.0-premium.

### Tests

- +6 unit tests (Type-A/O, Type-O homozygous, Type-AB, RhD-negative via low
  coverage, secretor status, empty input); 244 passing.

## [6.9.0-premium] — 2026-07-25 — Deep ancestry: Neanderthal + ancient populations + N-S European axis + migration timelines

### Added

- **New `deep_ancestry.py` module** — a state-of-the-art upgrade of the ancestry
  section, comparable in depth to the blood-work engine. Four sub-analyses,
  every SNP grounded in published papers:
  1. **Neanderthal introgression estimate** using 10+ curated Neanderthal-
     derived / -tagged SNPs from Sankararaman 2014, Zeberg & Pääbo Nature 2020
     (3p21.31 COVID haplotype), Vernot & Akey 2014, and BNC2 / immune / X-linked
     adaptive-introgression loci. Reports affinity, an approximate percent
     bucket, and the specific carrying variants — with the honest caveat that
     consumer chips tag only a subset of the ~6,000 Neanderthal-introgressed
     SNPs (23andMe v5 typing).
  2. **Ancient-population affinity** — Yamnaya-Steppe / Anatolian-Neolithic
     Farmer (EEF) / Western Hunter-Gatherer (WHG) fingerprints from
     Mathieson 2015 & Allentoft 2015 (LCT lactase persistence = Yamnaya-derived,
     SLC24A5 = near-fixed in EEF, HERC2 blue eyes = WHG-first, etc.).
  3. **Sub-continental European axis** — a soft Northern-vs-Southern European
     index over LCT/HERC2/TYR/MC1R with a visual position marker.
  4. **Y-DNA & mtDNA migration timelines** — TMRCA (from ISOGG/YFull) and the
     specific migration narrative for the user's haplogroups (T1a1a → Near-East
     Neolithic ~8-15 kya; mtDNA V → Iberian post-LGM refugium ~15 kya; etc.).
- New report section **"Deep Ancestry"** rendered inline after the standard
  ancestry section, with a Neanderthal-affinity hero, ancient-population cards
  with progress bars, a visual N-S axis marker, and haplogroup timeline cards.
  Fed into the chat assistant context so questions about "Neanderthal /
  Yamnaya / Bronze Age / my haplogroups" ground in the user's actual variants.
- `REPORT_VERSION` → 6.9.0-premium.

### Tests

- +6 unit tests (Neanderthal scoring, ancient-pop ranking, N-S axis,
  haplogroup-timeline longest-prefix matching, end-to-end); 238 passing.

## [6.8.0-premium] — 2026-07-25 — Urologic & genitourinary panel

### Added

- **New Urologic module** (`urologic.py`) — a dedicated genotype screen for
  urologic conditions that the other panels didn't cover (specifically requested
  after the chat noted OAB was missing). 5 sub-panels, 15 registered SNPs:
  - **Bladder / OAB** — ADRB3 Trp64Arg (mirabegron target), CHRM3 M3 receptor
    (antimuscarinic OAB drugs), plus NAT2 acetylator × bladder-cancer risk
    (cross-referenced from detox).
  - **Prostate — BPH & cancer** — SRD5A2 V89L (5α-reductase / finasteride
    response) and A49T, **HOXB13 G84E** (the top hereditary prostate-cancer
    marker, flagged high-confidence), 8q24 loci (rs1447295, rs6983267), MSMB
    rs10993994.
  - **Kidney stones** — CLDN14 rs219780 (calcium-stone risk), SLC34A1
    rs4074995, CASR R990G, PKD1 rs2072499.
  - **Testicular germ-cell cancer** — KITLG rs995030, SPRY4 rs4324715.
  - **Androgen bioavailability** — SHBG rs1799941 (free-T interpretation).
- New report section **Urologic & Genitourinary Panel**, plus urologic context
  fed into the chat assistant so questions about OAB / BPH / prostate now
  ground in the user's actual variants.
- `REPORT_VERSION` → 6.8.0-premium.

### Tests

- +5 unit tests (registry consistency + panel behavior); 232 passing.

## [6.7.2-premium] — 2026-07-25 — Fix cross-category synthesis 400 (per-call num_ctx)

### Fixed

- 6.7.1 lowered the shared `num_ctx` in `call_ollama` to 4096 for speed on
  per-category batches, which was correct for those calls but caused the whole-
  report **cross-category synthesis** (and to a lesser extent the executive
  summary) to be rejected by Ollama with a 400 Bad Request when the assembled
  prompt exceeded 4k tokens.
- `call_ollama` now takes optional `num_ctx` and `num_predict` overrides.
  Per-category batches keep 4096/1024. Executive summary uses 8192/1536.
  Cross-category synthesis uses **16384/1800** and its prompt is capped at
  48k characters as a safety net. `REPORT_VERSION` → 6.7.2-premium.

## [6.7.1-premium] — 2026-07-25 — Tier-2 AI: streaming + smaller batches + auto-halving retry

### Fixed

- **Tier-2 AI runs no longer time out on qwen3:14b in reasoning mode.**
  Three coordinated changes:
  * `call_ollama` now **streams** by default (`stream=True`), with a 90-second
    read-idle guard instead of a wall-clock timeout. Long-generating reasoning
    models no longer silently trip the socket timeout; a call only dies if the
    stream actually stalls.
  * **AI_BATCH_MAX 15 → 8** and `num_ctx 8192 → 4096` — each per-category call
    now reliably finishes in 2–4 min on consumer hardware.
  * **Auto-halving retry:** when a batch does time out, the runner splits it
    in half and retries (down to AI_BATCH_MIN=2) instead of dropping the whole
    batch. Only irreducible failures are recorded for `--retry-failed`.
- `REPORT_VERSION` → 6.7.1-premium.

## [6.7.0-premium] — 2026-07-25 — AI chat assistant: deep mode + streaming + rich context

### Changed

- **Rebuilt the `--chat` REPL** into a genuinely useful assistant:
  - **Deep-mode system prompt** with a structured answering rubric (direct
    answer → what the data shows → mechanism → personal fit → action plan →
    uncertainty → clinician trigger → follow-ups). Default length now 500–1200
    words; a `/brief` toggle switches to concise 3–6-sentence answers.
  - **Streaming responses** — tokens print live as the model generates them,
    with `<think>` blocks filtered and inline bold rendered on the fly.
  - **Vastly richer context**: now surfaces bloodwork (PhenoAge biological age,
    10-yr mortality risk, PhenoAge levers, PREVENT ASCVD, flagged biomarkers
    with their genotype-aware notes), detox / smoke-resilience tier, longevity
    variants (FOXO3, APOE, CETP, KLOTHO, IL6, TP53), personal 10-yr economics,
    plus ancestry lineage cross-check — in addition to the existing PRS/PGx/
    carrier/traits/interactions.
  - **REPL commands**: `/help`, `/deep`, `/brief`, `/model <name>`, `/topic
    <name>`, `/context`, `/save <path>`, `/reset`, `/suggest`.
  - **Follow-up suggestions** printed after every answer, tailored to the
    topic (PGx / cardio / longevity / diet / detox / diabetes / …).
  - `num_ctx` bumped to 16384; temperature 0.4 → 0.35; `num_predict` 2048 for
    deep mode.
- `REPORT_VERSION` → 6.7.0-premium.

## [6.6.1-premium] — 2026-07-25 — Biological-aging economics grounded in the mortality model

### Changed

- The economic sheet's **biological-aging** line is now **high confidence**,
  earned honestly: instead of a hand-wavy per-year cost, it is derived from the
  PhenoAge clock's own validated 10-year mortality output — the person's modeled
  mortality risk vs the baseline for their chronological age — and valued in
  QALYs. PhenoAge is mortality-calibrated (each year of acceleration ≈ 9% higher
  all-cause mortality, HR 1.09/yr; Levine, Aging 2018). `REPORT_VERSION` → 6.6.1.

### Tests

- +1 test locking the grounded, high-confidence biological-aging item (226).

## [6.6.0-premium] — 2026-07-25 — Standalone personal economic-impact sheet

### Added

- **`economic_analysis.html`** — a new standalone page written during a full
  run, modeling the individual's 10-year economic impact of acting on their
  results: expected medical-cost avoidance + monetized quality-of-life (QALY)
  gains, net of intervention cost, across pharmacogenomic/carrier/PRS findings,
  PREVENT cardiovascular event avoidance, prediabetes→T2D prevention, and
  biological-age. Headline net value, per-finding table, and ROI vs the ~$700
  one-time analysis cost. QALYs monetized at the standard $100k/QALY threshold;
  prominent "illustrative model, not financial/medical advice" disclaimer.
- `analyze_personal_economics()` + `render_economic_analysis_html()` in
  `health_economics.py`; wired into the pipeline and `.gitignore`d as a
  genotype-derived output. On a real profile: modeled net ~$115k, ROI ~165×.
- `REPORT_VERSION` → 6.6.0-premium.

### Tests

- +2 unit tests (personal-economics modeling + empty case); 225 passing.

---

## [6.5.0-premium] — 2026-07-25 — AHA PREVENT CVD risk + longitudinal tracking

### Added

- **AHA PREVENT 2023 10-year ASCVD risk** — the current American Heart
  Association guideline model for atherosclerotic-cardiovascular-disease risk.
  Implemented with the **exact sex-specific coefficients** from Khan et al.
  (*Circulation* 2024), sourced from the `preventr` R package (v0.11.0) and a
  cross-validated open-source implementation, with correct variable centering,
  SBP/eGFR splines, and interaction terms; validated numerically (healthy 50F →
  ~1.3%, high-risk 65F → ~17%). Uses TC/HDL/SBP/eGFR (eGFR derived from
  creatinine) with optional smoker/BP-med/statin/diabetes flags; flags the 7.5%
  statin-consideration threshold. (This was the item deliberately deferred in
  6.4.0 pending verified coefficients — now shipped.)
- **Longitudinal tracking.** A `labs.json` may now carry a `"history"` array of
  dated panels (or be a top-level list). The report computes biological age,
  health score, ASCVD risk and every key marker **per visit** and renders a
  Trajectory-Over-Time section with direction-aware SVG sparklines (green =
  improving, red = worsening). Single-panel JSON is unchanged.
- `REPORT_VERSION` → 6.5.0-premium.

### Tests

- +3 unit tests (PREVENT reference values, PREVENT via clinical path,
  longitudinal trajectory); 223 passing. Golden snapshot refreshed.

---

## [6.4.0-premium] — 2026-07-25 — Interactive bio-age simulator + genetics×aging

### Added

- **Interactive in-browser biological-age simulator.** Sliders for the nine
  PhenoAge markers, pre-filled with the user's values; the biological age,
  delta and color recompute live in the browser using an embedded copy of the
  Levine formula (static fallback in PDF). A hands-on "what moves my age" tool.
- **Genetics × Aging tie-in.** Reads longevity-associated variants from the
  user's own genome — FOXO3 (rs2802292), APOE ε2/ε4, CETP (rs5882), KLOTHO
  KL-VS (rs9536314), IL6 (rs1800795), TP53 (rs1042522) — and shows the inherited
  longevity "lean" alongside the phenotypic PhenoAge clock, with the honest
  caveat that individual effect sizes are modest (meta-analysis of exceptional-
  longevity GWAS, Revelas 2018).
- `REPORT_VERSION` → 6.4.0-premium.

### Deliberately not shipped

- The AHA PREVENT 2023 10-year CVD risk equations were researched but **not**
  implemented: their exact coefficients live in journal supplementary tables
  that couldn't be verified end-to-end, and a CVD-risk calculator built on
  guessed coefficients would be clinically misleading. Left as a documented
  next step pending the verified coefficient set.

### Tests

- +2 unit tests (genetic-longevity reader, simulator render); 220 passing.
  Golden snapshot refreshed.

---

## [6.3.0-premium] — 2026-07-25 — Longevity simulator, visuals & expanded index panel

Builds on 6.2.0's biological-age clock with an interactive-style longevity
simulator, mortality estimation, data-visualization, and four more validated
indices — 20 composite scores in total.

### Added

- **Longevity levers (counterfactual simulator).** For each of the nine
  PhenoAge biomarkers, computes the biological-age cost vs its optimal value
  (holding the others fixed) and the total years recoverable if all were
  optimal — a quantified, actionable "what-if" ranked by impact.
- **Estimated 10-year mortality risk** surfaced directly from the PhenoAge
  Gompertz mortality score.
- **Data-visualization (inline SVG, no dependencies):** a biological-age gauge
  (younger↔older with chronological tick + biological marker) and a
  body-system radar/spider chart of the 12 panel scores.
- **Four more validated indices:** METS-IR (Bello-Chavolla 2018), Fatty Liver
  Index (Bedogni 2006), Aggregate Index of Systemic Inflammation (AISI), and
  the Prognostic Nutritional Index (Onodera 1984) — 20 composite scores total.
- `REPORT_VERSION` → 6.3.0-premium.

### Tests

- +4 unit tests (levers, mortality, METS-IR/FLI/PNI/AISI); 218 passing. Golden
  snapshot refreshed.

### Notes

- The longevity simulator is illustrative: it is a within-model counterfactual
  on the Levine PhenoAge equation, not a clinical outcome prediction.

---

## [6.2.0-premium] — 2026-07-25 — State-of-the-art blood-work: biological age + composite indices

Adds a research-grade layer of validated, literature-cited multi-marker indices
on top of the clinical engine — led by a mortality-calibrated biological-age
clock. Formulas were sourced from the primary papers (see citations in-report).

### Added

- **Biological Age (Levine PhenoAge, *Aging* 2018).** A 9-biomarker + age clock
  that predicts all-cause mortality better than chronological age, reported as
  biological age and age acceleration. **Inputs are SI-converted per the paper**
  (albumin g/L, creatinine µmol/L, glucose mmol/L, CRP mg/dL) — a step several
  popular online implementations skip, which silently corrupts the score.
  Validated against hand-computed vectors (healthy 40yo → ~32.7).
- **Cardiovascular:** Sampson–NIH LDL-C (current-generation calculation, better
  than Friedewald), Atherogenic Index of Plasma, Castelli Risk Index I.
- **Insulin resistance / metabolic:** TyG index, QUICKI, estimated average
  glucose (from HbA1c), and NCEP ATP III metabolic-syndrome criteria scoring.
- **Systemic inflammation:** SII, SIRI, and PLR composite blood-count indices.
- **Liver fibrosis:** FIB-4, APRI, and NAFLD Fibrosis Score.
- **Renal / acid–base:** albumin-corrected calcium and anion gap.
- New report section **"Advanced Risk & Aging Indices"** leading with the
  biological-age headline; every index carries its source-paper citation.
- `REPORT_VERSION` → 6.2.0-premium.

### Tests

- +8 unit tests validating each formula against hand-computed reference values
  (216 passing). Bloodwork golden snapshot refreshed to include the new
  ``advanced`` key.

---

## [6.1.0-premium] — 2026-07-24 — Comprehensive blood-work engine

Turns the bloodwork module from a genetics-only comparison into a full clinical
analysis. The original PheWAS genetic-prediction layer is preserved unchanged;
everything below is additive (attached under a new ``clinical`` key).

### Added

- **Clinical + optimal reference-range engine.** A ~50-biomarker catalog
  (lipids, glycemic, inflammation, liver, kidney, thyroid, iron, CBC,
  electrolytes, hormones, vitamins, blood pressure) classifies each value
  against BOTH standard clinical ranges and tighter functional/optimal ranges
  (Optimal / Normal / Borderline / High / Low / Critical), with sex-specific
  ranges where relevant.
- **~12 calculated markers** derived from whatever inputs are present: non-HDL,
  Total:HDL, TG:HDL (insulin-resistance proxy), ApoB:ApoA1, remnant cholesterol,
  HOMA-IR, eGFR (CKD-EPI 2021), transferrin saturation, neutrophil:lymphocyte
  ratio, mean arterial pressure, BUN:creatinine, FIB-4, and a free-testosterone
  estimate.
- **Genotype-aware interpretation.** Flagged biomarkers pull the user's own
  variants for context — e.g. high ferritin + HFE C282Y → hemochromatosis flag;
  high LDL/ApoB + APOE ε4; high glucose + TCF7L2; high homocysteine + MTHFR;
  low vitamin D + GC/CYP2R1; B12 + FUT2 secretor status; uric acid + ABCG2;
  isolated high bilirubin + UGT1A1 (Gilbert's); Lp(a) as a genetic risk factor.
- **Per-system and overall health scores**, priority out-of-range flag list,
  and a visual reference/optimal range bar per marker in the report.
- `REPORT_VERSION` → 6.1.0-premium.

### Tests

- +6 unit tests for the clinical engine (status tiers, sex-specific ranges,
  derived markers, scoring/flags, HFE genotype note, clinical attachment).
  Bloodwork golden snapshot refreshed to include the new ``clinical`` key.

---

## [6.0.0-premium] — 2026-07-24 — Ancestry lineage cross-check + Detoxification panel

Two headline additions and one real bug fix. No synthesized data — every new
finding is computed from the sample's own genotype against curated,
registry-backed markers.

### Fixed

- **Autosomal ancestry mis-called European samples as South/East Asian.** Two
  compounding defects in `ancestry_pca.py`: (1) the `SLC45A2` AIM (rs16891982),
  a C/G *palindrome*, had its effect allele hard-coded to the wrong strand, so a
  European `GG` genotype scored as "zero European alleles"; (2) `_dosage` was not
  strand-aware, so markers reported on the opposite strand (e.g. `LCT` rs4988235
  `AA`) read as dosage 0. On a real T1a1a sample this flipped the call from
  European to South Asian. Dosage is now strand-aware, palindromic markers are
  displayed but excluded from scoring, and the AIM panel is expanded. The same
  sample now resolves European with a decisive evidence margin.

### Added

- **Uniparental (Y-DNA / mtDNA) geographic cross-check.** The ancestry section
  now maps the terminal Y-DNA and mtDNA haplogroups to geographic expectations
  over the five 1000G superpopulations and renders a concordant / plausible /
  discordant verdict against the autosomal call. A discordant deep-lineage check
  forces autosomal confidence to "low" — a small panel that contradicts the deep
  paternal/maternal lineage is treated as the suspect, not the haplogroup.
- **Detoxification & Environmental Resilience section (`detox.py`).** Phase I
  bioactivation (CYP1A1/1A2/1B1, AHR), Phase II conjugation (EPHX1, NAT2, NQO1,
  GSTM1/T1/P1), the NRF2 antioxidant axis (NFE2L2, SOD2, GPX1, CAT, HMOX1) and
  heavy-metal handling (ALAD, AS3MT, PON1, metallothioneins). Produces a
  composite wildfire-smoke resilience index (the "activate-but-don't-clear"
  Phase I/II mismatch) and a genotype-personalized protocol (sulforaphane/NRF2,
  glutathione/NAC, selenium, plus AQI/HEPA/N95 behavioral guidance framed for
  Great Lakes / Upper-Peninsula wildfire-smoke seasons). 14 new SNPs registered.
- **Metal Handling, Oxidative Defense & Neurodegeneration section.** Wires the
  previously-orphaned `metal_oxidative.py` (LRRK2/GBA, HFE, G6PD, ATP7B,
  metallothioneins, ZIP transporters, catalase) into the report — it computed
  findings but was never rendered.

### Tests

- 193 → 203 passing. New `tests/registry/test_detox_registry_consistency.py`
  (registry coverage + smoke-resilience scoring) and
  `tests/unit/test_ancestry_crosscheck.py` (strand-aware dosage, palindrome
  exclusion, European call, and lineage concordance/discordance).

---

## [Unreleased] — 2026-07-08 — Depth pass: surface computed-but-dropped data

No new genotype rules and no invented data. A systematic audit of all ~29
`build_*`/`render_*` functions found fields that analysis modules already
compute (and route to the renderer) but the renderer silently discarded. This
pass surfaces the high-value ones and fixes one live rendering bug. Every value
below is produced by an existing module from the sample's own genotype or is
author-curated in `data/snp_database.json` — nothing is synthesized.

### Fixed

- **Endurance training plans rendered blank weeks (live bug).** In
  `render_exercise_html`, the sport-plan week body used a fallback chain
  (`schedule → weekly_template → focus`) that matched none of the keys the
  marathon / road-cycling / triathlon plans actually use
  (`weekly_mileage_km`, `key_workouts`) — so every week of those plans printed
  its phase label followed by an empty body. The renderer now surfaces every
  descriptive field present per week, and additionally shows the powerlifting
  `accessory` prescription it had also been dropping.
- **Nutrition advanced layer dropped when no polygenic scores (live bug).**
  `_render_advanced_sections` early-returned `""` whenever `polygenic_scores`
  was falsy, silently discarding the cardiometabolic dashboard, inflammation,
  histamine, detox, glycemic, periodization, food matrix, shopping list,
  recipes, **and** the entire protocols layer (30-day plan, glucose simulation,
  minerals, cycle-phase timing) — all computed and each already self-guarded.
  The PGS table is now the only block gated on `polygenic_scores`; every other
  section renders on its own data.

### Added — verified fields now shown

- **Curated variant catalog** — each row gains an expandable "Recommendation
  & context" block: `recommendation` (all 612 entries; previously only the
  one-line `summary` showed), `chip_coverage_note` (27 entries — so a chip gap
  isn't read as "confirmed absent"), and `cross_references` (24 entries).
  `analyze.py` now threads `chip_coverage_note` into each tier-1 record.
- **Carrier status** — the affected/carrier tables now show the variant
  `rsid` (dbSNP-linked), the `pathogenic_allele` that defines carrier status,
  the ethnicity-specific `carrier_frequency` (9 entries, e.g. "European ~1:25"),
  and any indel `chip_caveat` — all previously computed and dropped.
- **Polygenic risk scores** — each panel card gains a "Contributing variants"
  table (`result.used[]`): rsID, gene, effect allele, the sample's genotype,
  effect-allele copies, per-allele odds ratio (exp of the published log-OR),
  and effect-allele frequency — plus a note listing panel variants not typed
  on this chip (`result.missing[]`). Previously collapsed to a bare count.
- **PGx dose simulation** — per-gene contributions (`clearance`,
  `dose_factor`, `ae_rr`) are shown inline per gene, so for multi-gene drugs
  (e.g. warfarin VKORC1×CYP2C9) the combined estimate is auditable rather than
  an opaque product.
- **Health economics** — the findings table gains a QALY-gain column with
  per-finding cost-per-QALY (the standard cost-effectiveness metric), replacing
  reliance on the single payer-level aggregate.
- **PheWAS** — each biomarker trait gains an expandable "Evidence & contributing
  variants" block: the GWAS reference, the standardized Z-score against the
  reference mean/SD, the driving variants (rsID / effect allele / your copies /
  per-allele β), and the untyped panel SNPs. `phewas._score_trait` now returns
  the `used_variants` / `missing_variants` it already computed (additive
  contract change; the enriched entries also carry effect allele + AF).
- **Ancestry** — surfaces the `evidence_margin_nats` (which the module calls
  "the honest measure of confidence" — the best-vs-runner-up log-likelihood
  gap) and an expandable table of the ancestry-informative markers used, with
  LD-redundant markers flagged so they aren't read as independent evidence.
- **Expanded PGS (PGS Catalog)** — per-panel low-r² imputed-variant count and
  not-covered count added to the coverage line; section-level Elevated/High
  headline summary added (previously only the curated-PRS renderer had one).
- **Genetic longevity** — each panel (longevity / telomere / skin) now shows
  its Z-score and variant coverage; especially important for the telomere proxy
  which can rest on ≤2 variants.
- **Bloodwork** — each predicted row shows the genetic coverage (% callable +
  SNP count) behind the prediction, i.e. how much genotype the estimate rests on.
- **HLA** — untested alleles now name the specific tag SNP(s) missing from the
  chip instead of an opaque "Untested".
- **References** — the curated ClinVar clinical-significance assertion is shown
  per reference (previously dropped).
- **QC** — no-call count and average per-domain callability added to the data-
  quality header.
- **Local ancestry** — each discordant segment now shows its per-superpopulation
  log-likelihoods, the confidence gap, and the number of AIMs in the window.

### Added — top prescribed-drugs pharmacogenomic screen

- **`data/top_prescribed_drugs.json` + `top_drugs_screen.py` + a new report section.**
  A curated menu of the ~630 most commonly prescribed U.S. medications (generic
  names + class + brand) is screened against the genome. For each drug the
  pharmacogenomic relevance is computed entirely from **real bundled data** —
  `data/drug_database.json` (CPIC/DPWG drug↔gene↔marker↔dosing) and
  `cpic_data/drugs.tsv` (ClinPGx/PharmGKB per-drug CPIC-pair & clinical-
  annotation levels) — cross-referenced with the user's per-gene metabolizer
  phenotypes from `pgx.py`. Drugs are tiered: (1) **genotype-actionable** —
  the drug's gene is one where the user is a non-normal metabolizer (open);
  (2) relevant gene typed & normal; (3) PGx-relevant but the gene is
  unresolved on this chip (→ `--impute` would resolve many); (4) no known PGx
  interaction in the bundled databases. Tiers 2–4 are collapsed.
  **Accuracy contract:** the prescribed-drugs file supplies *only* names and
  classes; every gene link and evidence level is from CPIC/PharmGKB, and drugs
  with no database entry are reported as "no known interaction," never as a
  fabricated finding. The section is explicitly not a dosing instruction — the
  star-allele `pgx.py` section remains authoritative. Wired into the pipeline
  behind a graceful `try/except ImportError`.

### Added — new data & provenance

- **ClinPGx / PharmGKB clinical-variant annotations** (`pharmgkb_clinical.py` +
  a new report section). The downloaded `cpic_data/clinicalVariants.tsv`
  (~4,300 rsID-keyed rows, 591 drugs) was previously read by no module. Every
  variant on the chip is now cross-referenced against it; positions the user
  carries are reported with gene, genotype, drug(s), evidence level, and
  phenotype. **Accuracy guardrails (deliberate):** (1) evidence tiers are
  labeled as *ClinPGx/PharmGKB clinical-annotation levels* (per the bundled
  README), explicitly **not** CPIC guideline strength; (2) high-evidence
  (Level 1A/1B/2A/2B) positions are shown openly, the weak/unreplicated
  Level 3/4 long tail behind a collapsed, labeled disclosure; (3) framed as
  "a genotype at an annotated position," **not** a direction-of-effect call,
  because the source table carries no risk allele — the dedicated `pgx.py`
  star-allele section remains authoritative for the actionable genes (flagged
  ↗ PGx). Wired into the pipeline behind a graceful `try/except ImportError`.
- **Imputation provenance now flows to results.** `analyze.tier1_lookup` reads
  the `source` (`chip`/`imputed`) and `r2` columns that `--impute` adds to
  `snps_df`, records them on each variant, and the catalog flags imputed
  calls with an `imputed r²=…` badge. Audit of the impute path confirmed the
  merged chip+imputed frame is reassigned *before* tier1 matching and every
  analysis (so imputed variants already flow into all modules) and that no
  module filters them out; this closes the honesty gap so a large `--impute`
  run never presents a statistical call as a measured one.

### Notes

- Purely additive: no rows, fields, or sections were removed; existing columns
  are unchanged. Verified by the full suite (**193 passing**, +15 new tests:
  catalog context block + imputed-provenance threading, exercise & nutrition
  regression tests, the PheWAS producer contract, the PharmGKB module, and the
  top-prescribed-drugs screen). Each renderer change was additionally exercised
  by calling the
  build function directly with a producer dict. Golden snapshots unaffected
  (they cover the V6 personalization dicts, not the report HTML).
- The PRS "contributing variants" panel's note on untyped variants was
  corrected after review: untyped panel variants are **excluded** from the
  score (both raw score and expected mean/variance use typed variants only) —
  they are not treated as 0-copy reference, so there is no directional
  "downward bias"; lower coverage simply means a less complete estimate.
- **Registry mass-migration (58 → 612 records) was scoped and declined.**
  `data/snp_database.json` carries no GRCh37/38 coordinates or ancestral/derived
  alleles, so populating the coordinate-based registry from it would require
  unverifiable, fabricated coordinates. Deferred until a verified coordinate
  source (dbSNP/ClinVar dump) can be added offline.
- **Remaining audited opportunities (still deferred, lower value):** nutrition
  `polygenic_scores[].typed` per-locus genotypes + cycle-phase dosage lines;
  Y-DNA per-node migration narratives + structured `contradictions`; mtDNA
  per-marker derived/ancestral status; traits tested/not-tested counts;
  medications cataloged/uncataloged drug counts. All follow the same
  fabrication-free "surface a computed-but-dropped field" pattern.

---

## [Unreleased] — 2026-06-16 — Y-DNA correctness & registry completion

### Fixed

- **Y-DNA haplogroup analysis reported the wrong haplogroup.** The decision
  tree in `y_haplogroup.py` had corrupted marker data — duplicate/mis-mapped
  rsIDs (e.g. `rs2032658`, actually M207/R, was attached to the O node), wrong
  positions and flipped ancestral/derived alleles, some copied from the
  synthetic test genome. Combined with first-derived-child-wins descent it
  produced confident wrong calls (e.g. terminal O for a haplogroup-T sample
  with only 1/3 path markers confirmed). The backbone was rebuilt from the
  ISOGG Y-SNP index (verified rsID + GRCh37 position + ancestral→derived),
  rooted at CT so non-K lineages (I, J, E, G) are representable. Lookup now
  votes across several co-defining markers per node, skips strand-ambiguous
  (A/T, C/G) SNPs, reports only the deepest **confirmed** node (no
  over-calling), still descends through chip gaps toward genuinely confirmed
  downstream markers, and flags biologically-impossible contradictory calls.

### Added

- **`snp_registry`: registered the gut-health and metals/oxidative panel
  SNPs** that `gut_health.py` and `metal_oxidative.py` referenced but the
  registry did not know about (`rs4988235`, `rs10156191`, `rs2066844`,
  `rs11209026`, `rs34637584`, `rs1001179`, `rs1061472`, `rs8052394`,
  `rs28366003`), each with verified GRCh37/GRCh38 coordinates and + strand
  ancestral/derived alleles.
- **`rs1061472` (ATP7B K832R) is a documented strand flip.** carrier.py labels
  the coding-strand `G`; the registry stores canonical + strand `T/C`
  (complement(C) == G), so it reconciles as a strand flip, not a biology
  disagreement. Added to the locked strand-flip set in the carrier
  consistency test.

---

## [Unreleased] — 2026-05-29 — Accuracy & honesty pass

No new features — existing outputs made correct and honest about uncertainty.

### Fixed

- **Ancestry AIM heuristic over-weighted AMR for Southern Europeans.** Two
  causes addressed in `ancestry_pca.py`:
  - LD-correlated AIMs (the HERC2 eye-color pair, the EDAR pair, and the
    perfectly-correlated LCT/MCM6 pair) were treated as independent and
    double-/triple-counted the same signal. They are now grouped by `ld_block`
    and counted once.
  - Confidence is now driven by the **log-likelihood margin** between the best
    and runner-up population (not the softmax probability, which exaggerates
    small gaps on a tiny panel). Ambiguous calls (margin < 2.3 nats ≈ 10:1)
    are flagged and downgraded to *low*; the heuristic is capped at *moderate*.
    In a sweep of plausible Southern-European genotypes this downgrades ~91% of
    spurious AMR-primary calls to low confidence. The five-way numbers are now
    labeled *relative affinity*, not admixture proportions.

### Changed — explicit confidence + coverage on every score

Every score now reports an explicit confidence level and SNPs-covered-vs-expected,
and low-coverage results are downgraded or suppressed:

- **PGx** (`pgx.py`): genes with **0 defining variants typed** are now reported
  as *Indeterminate* instead of a confident "Normal Metabolizer", and an
  untyped HLA-B*57:01 tag is *Indeterminate* rather than a false "Negative".
  Per-gene confidence from defining-variant coverage.
- **Curated PRS** (`prs.py`): explicit confidence from callability; scores below
  3 typed variants suppressed; low-confidence scores excluded from headline
  findings.
- **Expanded PGS** (`pgs_catalog.py`): explicit confidence from coverage (a
  percentile from <40% of a scoring file is now flagged *low*).
- **mtDNA / Y haplogroups** (`mt_haplogroup.py`, `y_haplogroup.py`): explicit
  confidence and matched-vs-expected marker counts.

### Disclaimers

- Strengthened the global banner lead to "Informational and educational use
  only — not a clinical diagnostic" and added a "Reading the results" note on
  confidence/coverage labels (`renderers.py`).
- Added informational-use disclaimers to the Expanded-PGS and Y-DNA sections;
  relabeled the ancestry bars as relative affinity.

---

## [8.0.0] — 2026-05-17 — Decomposition + registry migration

V8 is a **foundation release**: zero new user-visible features, substantial
structural and correctness work under the hood. The pitch the V7 plan made
("the project is now contributable") is paid off here.

### Shipped

#### 1. analyze.py decomposition is complete

The monolithic `analyze.py` is split into focused modules:

| File | Lines | Role |
|---|---|---|
| `cli.py` | 196 | argparse parser + console-script entry point |
| `pipeline.py` | 818 | `run_pipeline(args)` — orchestration body |
| `renderers.py` | 3 097 | every `build_*_html` function + helpers |
| `analyze.py` | 1 055 | library functions (parse / tier1 / tier2) + lazy back-compat shim |

`analyze.py` dropped from **4 876 lines (pre-V7)** → **1 758 lines (post-V7)** →
**1 055 lines (post-V8)**: a 78 % reduction over the two foundation releases.

Backwards compatibility: `from analyze import build_html_report` still works
via a lazy `__getattr__` shim. The shim is *lazy* on purpose — an eager
re-export caused a hard circular-import deadlock when `analyze.py` is run as
a script (renderers needs `analyze.CATEGORY_ORDER` at module-load time,
which doesn't exist yet during the second-load of analyze.py as the
`analyze` module). Don't reinstate the eager shim.

#### 2. Registry migration — three modules

| Module | Status | rsIDs registered | Notes |
|---|---|---|---|
| `supplements.py` | ✅ full (V7 PoC) | all 16 rule SNPs | proof-of-concept; behavior byte-preserved |
| `carrier.py` | ✅ partial | 13 direct + 3 strand-flipped (16 of 49) | 33 deferred (mostly indels) |
| `wellness.py` | ✅ partial | 25 of 34 | 9 obscure variants deferred |
| `traits.py` | ✅ partial | 16 of 48 | 32 phenotype SNPs deferred |

Every migrated module now ships an `audit_against_registry()` function that
runs at import time and **fails fast** if a rsID disagrees with the registry
on real biology (not strand). Strand flips (e.g. SERPINA1 PiZ, PAH R408W,
APOB R3500Q — historically reported on gene-coding strand vs registry's
+ strand convention) are explicitly tolerated and locked by tests.

Cross-module consistency tests live in `tests/registry/`:

- `test_carrier_registry_consistency.py` — 4 tests
- `test_wellness_registry_consistency.py` — 3 tests
- `test_traits_registry_consistency.py` — 3 tests

#### 3. Reconciliation log

**carrier.py — strand-flipped variants (kept on gene-coding strand for
clinical recognizability):**

- `rs28929474` SERPINA1 Z allele — carrier-side "A" is the gene-coding
  strand allele (Glu342→Lys). dbSNP reports the same biological change as
  "C→T" on the GRCh37 + strand of chr14 (SERPINA1 is on the − strand).
  No biology disagreement; registered as C→T on + strand.
- `rs5030858` PAH R408W — same situation. Carrier "A" = coding-strand
  variant; registry C→T = + strand of chr12 (PAH on − strand).
- `rs5742904` APOB R3500Q — same situation. Carrier "A" = coding-strand
  variant; registry C→T = + strand of chr2 (APOB on − strand).

These three were the only disagreements surfaced by the migration audit.
All resolved as strand conventions, not biology. The audit now treats
"local == complement(registry)" as `strand_flipped` rather than
`disagreed`, and tests lock that set against accidental future changes.

#### 4. Imputation provenance schema + reference-build auto-detection

New `provenance.py` module wires two annotations onto every parsed
DataFrame:

- **`snps_df["source"]`** — one of `"chip"`, `"imp_high_r2"`,
  `"imp_low_r2"`. `parse_dna_file` tags every row `"chip"`. The
  imputation hook (`tag_imputed_rows`) lets the imputation module
  overwrite rows with their Beagle DR2-based confidence tag. **Schema
  only — downstream consumers (PRS, PheWAS) do not yet read this
  column.** See "Deferred to V8.1" below.
- **`snps_df.attrs["build"]`** — `"grch37"`, `"grch38"`, `"mixed"`, or
  `"unknown"`. Auto-detected by sampling registry SNPs whose positions
  are known in both builds. The TellmeGen-style "mixed coordinates"
  case is now an explicit return value and a warning rather than
  silent breakage.

14 new tests in `tests/unit/test_provenance.py` cover both schema
operations + all five build-detection outcomes.

#### 5. Test infrastructure tightened

- **145 tests passing** in ~70 ms (was 121 at end of V7).
- 6 golden snapshots locked the V6 outputs byte-exactly through three
  major refactors (renderers extraction, pipeline extraction, registry
  migration). None drifted — the snapshots paid for themselves.
- New `tests/registry/` directory holds the cross-module consistency
  tests.

### Deferred to V8.1

**Confidence intervals on PRS and PheWAS.** Investigated and deferred:
`prs.py` stores per-variant `log_or` and `af` but **not** standard errors
or variance. Computing CIs without SE data would mean inventing them —
the exact "fake rigor" failure mode the advisor flagged. V8.1 should:

1. Extend `prs.py` panel entries with a `log_or_se` field, sourced from
   the cited GWAS summary statistics.
2. Add a `confidence_interval(score, vars_used)` helper that propagates
   per-variant SE through the score's variance.
3. Surface 95 % CIs alongside every percentile in the report (PRS,
   PheWAS, MR).

**Ancestry-stratified PRS.** Same problem: the codebase has only EUR
effect sizes. Per-population scaling would require either fabricating
scaling factors (rejected) or downloading per-population PGS Catalog
files and re-deriving (hours of data work). V8.1 should:

1. Use `ancestry_pca` output to infer a primary ancestry call
   (EUR / AFR / EAS / SAS / AMR).
2. Apply the cross-population PRS attenuation literature (typical
   ~30-50 % R² reduction in AFR vs EUR for EUR-derived scores) as
   either a global down-weight or per-panel calibrated factors.
3. Surface a "PRS calibration: derived for European populations,
   your inferred ancestry is X — interpret with caution" disclaimer
   on every non-EUR sample.

**Imputation provenance flowing downstream.** Schema landed; scoring
modules still ignore the `source` column. V8.1 should:

1. Update `prs._score_panel` to down-weight `imp_low_r2` variants
   (suggested: 0.5× weight) and skip them entirely if `--strict`.
2. Same for `phewas._score_trait`.
3. Surface per-panel provenance breakdown in the report cards
   ("LDL PRS: 18/22 variants typed directly, 3 imputed high-R², 1 low-R²").

**carrier.py indel schema extension.** 33 of carrier.py's 49 variants
are indels (CFTR ΔF508, HEXA 1278insTATC, BRCA1 185delAG, …). The
`SNPRecord` dataclass currently requires `ancestral` and `derived` to
be single-base A/T/C/G. V8.1 should:

1. Add an `IndelRecord` variant of `SNPRecord` (or extend `SNPRecord`
   with `kind: Literal["snv", "indel"]` and `inserted_seq` /
   `deleted_seq` fields).
2. Update `carrier.audit_against_registry` to handle indels.

**Remaining module migrations.** `pgx.py`, `phewas.py`, `prs.py`, `hla.py`
not yet migrated. These hold per-variant **effect sizes** alongside
metadata — they need the same registry schema extension that CIs need
(`log_or_se`, effect-size CI fields). One coherent V8.1 work-stream.

**`tests/registry/test_no_duplicate_rsids.py`.** The migration playbook
mentioned this — a meta-test that greps the codebase and asserts no
rsID metadata dict outside `snp_registry.py`. Worth adding once the
remaining modules are migrated (otherwise it would block them).

### Migration commands

```bash
git diff v7.0.0..v8.0.0 --stat | tail -20  # see what changed
pytest tests/                              # 145 tests, ~70 ms
pytest --snapshot-update tests/golden/     # only with deliberate review
```

### Reconciliation against published literature

Sources cited per registry entry in `snp_registry.py`. Notable sources for
the V8 additions:

- HFE C282Y, H63D — Feder 1996 (Nat Genet)
- F5 Leiden — Bertina 1994 (Nature); ClinVar 642
- F2 G20210A — Poort 1996; ClinVar 13310
- TREM2 R47H — Guerreiro 2013, Jonsson 2013 (NEJM)
- HBB sickle-cell — ClinVar 15333; Pauling 1949
- APOE ε4/ε2 — Corder 1993 (Science)
- SOD2 Ala16Val — Sutton 2003 (Pharmacogenetics)
- COL5A1 — Mokone 2006
- DIO2 Thr92Ala — Panicker 2009
- FOXO3 longevity — Willcox 2008 (PNAS)
- GPX1 Pro198Leu — Forsberg 2000
- TERT telomere length — Codd 2013

---

## [7.0.0] — 2026-05-17 — Consolidation

Foundation release: zero user-visible features, large durability gain.

- `snp_registry.py` — unified SNP metadata (single source of truth)
- `tests/` — first pytest suite, 121 tests, golden-snapshot regression
- `requirements.txt`, `pyproject.toml`, `.github/workflows/ci.yml`,
  `.pre-commit-config.yaml` — first time the project has any of these
- `cli.py` — CLI parser extracted from `analyze.py`
- `docs/MIGRATION_PLAYBOOK.md` — step-by-step migration recipe
- `supplements.py` migrated to the registry as a proof-of-concept

See `README.md` "What's new in V7" for the full V7 changelog.

---

## [6.0.0] — V6 Personalization

- `bloodwork.py` — `--bloodwork labs.json` for predicted-vs-actual comparison
- `supplements.py`, `exercise.py`, `nutrition.py` — V6 personalization
- `fhir_export.py` — `--fhir` for HL7 FHIR R4 clinical export
- `personalized_plan.py` — master dashboard synthesizing the V6 outputs

---

## [5.0.0] and earlier

Pre-changelog. See git history for V1-V5 evolution. Major milestones:

- V1: curated SNP catalog + APOE genotype
- V2: Y-DNA + mtDNA haplogroup analysis
- V3: imputation + medications + carrier-report + chat + compare
- V4: wellness predictions
- V5: HLA / ROH / local ancestry / PheWAS / MR / genetic age / PGx
      simulation / reproductive simulator / emergency card / narrative
