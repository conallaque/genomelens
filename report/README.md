# `report/`

> **Disclaimer.** For Research Use Only — Not for Clinical Decision-Making. Research-grade software, not clinically validated. Nothing here is medical advice: take any result to a practicing physician or a certified genetic counselor or clinical geneticist before acting on it. Provided as is and used at your own risk; the author accepts no liability for decisions made from these results (see LICENSE Sections 18–19). See [DISCLAIMER.md](../DISCLAIMER.md) and [LICENSE](../LICENSE) Sections 18–20.

Report assembly: turns module and economic results into the HTML and JSON files a person reads.

| | |
|---|---|
| Layer | L3 presentation (see `ARCHITECTURE.md`) |
| May import | everything below (L0-L2). It must not import `tools`. |
| Start with | `assemble.py` (`build_html_report`, which puts the main report together), `pages/` (one module per area of the report), `components/` (shared HTML helpers), `findings_first.py`, `payload.py`, `validate.py`, `econ_anchor.py` |

## Read before changing anything here

- The main report's section builders are in `pages/` (`pages/economics/` for the economics sections), grouped by area: find a section by its `build_*_html` function name. `assemble.py` calls them: `build_html_report` runs the steps in `_BUILD_STEPS` (each prepares one part of the page and lists what it reads and writes), then `_render_document` joins the parts of the page in order. The stylesheet is `components/report_css.py`.
- `renderers.py` is a re-export shim kept so `from report.renderers import X` keeps working; new code imports from the defining module. Its `source_text()` returns the source of the modules it re-exports, for checks that read the renderer's text.
- `econ_report.py` is not on the production path (tests only).

## Modules

<!-- BEGIN GENERATED: module table -->

87 modules. Status comes from `validation/production_reachability.json`; regenerate after any move. 1 more files are aliases left at old paths by the restructure (each names the module's new home in its first line) and are not listed.

| Module | Lines | Runs in | What it does (first docstring line) |
|---|---:|---|---|
| `accessibility.py` | 88 | production | Keyboard access to the boxes of a page that scroll sideways (E25, ledger E-325), and a main landmark on every page (E-326). |
| `allergy_section.py` | 164 | production | The "Allergies & Hypersensitivity Genetics" report section (risk/allergy_genetics.analyze_allergy_genetics -> HTML). |
| `assemble.py` | 2,510 | production | `build_html_report`: assembles the main HTML report from the section builders. |
| `batched_interpretation.py` | 385 | production | Render batched interpretation into report HTML. Presentation only. |
| `calculated_total.py` | 659 | production | The calculated total beside the evidence-qualified one, at the top of the report and of Part 2. |
| `case_result_html.py` | 318 | tools only | HTML for a case result (`econ.case_result.run_case`). |
| `clinician_packet.py` | 231 | production | clinician_packet.html: a printable hand-off for a clinician or a pharmacist, built from the content of the run's other pages (E40). |
| `cohort_report.py` | 370 | tools only | The synthetic cohort pilot report. A formatter, and nothing else. |
| `compare.py` | 240 | production | Report Comparison / Changelog |
| `components/html.py` | 353 | production | Small HTML helpers the report sections share: escaping, badges, table headers, Markdown, notes. |
| `components/provenance_label.py` | 74 | production | A provenance label with its basis, as one piece of HTML: the label, then the source or basis in small text. |
| `components/report_css.py` | 1,110 | production | The stylesheet of the main HTML report (moved verbatim out of the document template in |
| `components/report_layout_css.py` | 234 | production | The main report's page layout (C9, 2026-11-23): a one-line sticky header, the contents column, the five parts. |
| `components/shared.py` | 56 | production | Imports the report sections share (moved verbatim from the top of `report/renderers.py`). |
| `counseling.py` | 255 | production | Genetic Counseling Triggers |
| `dosage.py` | 223 | production | Optional risk-copy dosage: the three questions a consumer may ask. |
| `econ_anchor.py` | 963 | production | One machine-readable anchor for every rendered canonical economic figure. |
| `econ_names.py` | 43 | production | Plain names for the economics ledger's raw ids (RC7 G7, the coordinator's ruling of 2026-12-03). |
| `econ_report.py` | 1,822 | tests only | A second economic report renderer, used by tests only; the production economic report is `report/economic_report.py`. |
| `economic_charts.py` | 275 | production | PRE-FREEZE ADDITIONS TO THE AUDIENCE EDITIONS (2026-10-23): action versus inaction, value by age, the validation record, a payer |
| `economic_cheers.py` | 449 | production | One CHEERS 2022 checklist, and the reference-case alignment table, read from the payload (A4, 2026-11-22; review Q7). |
| `economic_editions.py` | 684 | production | AUDIENCE EDITIONS of the economic report (project, 2026-10-22): one engine, one set of validated figures, a lead page for each |
| `economic_opportunity.py` | 1,742 | production | Pages 1-5 of the individual economic report (release pass 3, 2026-09-28). |
| `economic_report.py` | 997 | production | THE SIX-PAGE ECONOMIC REPORT (project, 2026-10-22: "a six-page presentation-ready report, with the complete model record retained |
| `economic_views.py` | 1,127 | production | SHARED VIEW COMPONENTS of the six-page economic report and its audience editions (project, 2026-10-22: the report upgraded for HEOR |
| `evidence_banners.py` | 73 | production | The evidence statement that heads a page whose lines are genotype-led and carry no grade of their own (external review, 2026-11-24, P0-3). |
| `evidence_context.py` | 586 | production | Gene-level and variant-level context lines from the optional evidence packs, as the report pages print them (`core/evidence_packs.py`). |
| `findings_first.py` | 2,706 | production | The findings-first economics report — pages 1 and 2. |
| `formatting.py` | 523 | production | Shared report formatting: escaping, prose normalization, number rendering. |
| `gene_detection_html.py` | 394 | production | Report section for the gene-detection screen (risk.gene_detection): one block per condition, a table of what the file carries. |
| `hormone_html.py` | 114 | validation only | HTML for the hormone section, rendered from the payload and nothing else. |
| `mave_context.py` | 122 | production | Experimental functional-assay scores from the optional MaveDB pack, as the report pages print them beside variants they already report |
| `model_grade_line.py` | 108 | production | The model-grade line printed under a research value, on every surface (project, 2026-11-02). |
| `multi_person.py` | 379 | production | Multi-Person Comparison — two genomes side by side |
| `narrative.py` | 483 | production | Natural Language Full Report |
| `newborn_iem_page.py` | 224 | tools only | The newborn-screening model's page: MSUD and the wider inborn errors, five arms, the thresholds a gene panel's price would have to meet. A f |
| `pages/ancestry.py` | 698 | production | Report sections for ancestry, deep ancestry, the ancestral story, local ancestry and blood type. |
| `pages/ancient_dna.py` | 672 | production | The ancient-DNA page (`ancient_dna.html`): a for-fun comparison of a genome with Viking-age Scandinavians and with |
| `pages/ancient_dna_charts.py` | 226 | production | Charts for the ancient-DNA page: lineage bars, then-versus-now dots and allele trajectories through time. |
| `pages/carrier.py` | 509 | production | Report sections for carrier screening and genetic counseling. |
| `pages/clinical.py` | 668 | production | Report sections for clinical variants, the variant watchlist, novel variants, keratoconus, imputation and references. |
| `pages/commercial_cost.py` | 115 | production | The commercial-cost section: what this testing costs to BUY, kept apart from what it is worth (external review, 2026-11-24, P2). |
| `pages/coverage.py` | 134 | production | The coverage block of page one: four separate questions about how far to trust this report (external review, 2026-11-24, P1-3). |
| `pages/economics/categories.py` | 875 | production | Economic categories and headline parts: how each finding's economic result is labeled and grouped. |
| `pages/economics/frame.py` | 39 | production | The analysis frame: the choices every dollar figure of the report rests on, in one box (external review, 2026-11-24, P2). |
| `pages/economics/personal_sheet.py` | 594 | production | The personal economic-analysis page (`economic_analysis.html`) and its blocks. |
| `pages/economics/pooled.py` | 993 | production | The pooled (payer) value-of-information economics: WGS decision, plain summary, decision layer, CEAC. |
| `pages/economics/research_models.py` | 370 | production | The research-model rows on the reports (project, Phase 9): the economics report's research section and the main report's block. |
| `pages/economics/summary.py` | 1,096 | production | The canonical economic summary and the modeled-total section. |
| `pages/economics/tables.py` | 1,190 | production | The economics tables: finding routing, qualified economics and the per-finding economics section. |
| `pages/economics/voi.py` | 959 | production | The value-of-information page: personalized and pooled sections. |
| `pages/family.py` | 517 | production | Report sections for family planning, reproductive risk and the separate (non-personal) value arms. |
| `pages/haplogroups.py` | 562 | production | Report sections for Y-DNA and mtDNA haplogroups. |
| `pages/intelligence_markers.py` | 587 | production | The "Biological intelligence markers" report section (`risk/intelligence_markers.py`). |
| `pages/model_audit.py` | 111 | production | The main report's model-audit appendix (project, Phase 9): audits that describe GenomeLens's models, not the person. |
| `pages/pgx.py` | 1,134 | production | Report sections for pharmacogenomics: drug-gene calls, interactions, medications, PharmGKB, top drugs. |
| `pages/pgx_compact.py` | 178 | production | The pharmacogenomics section's lead as one compact table, for the professional report (Lane E, E7; the coordinator's ruling of 2026-11-25). |
| `pages/pharmcat.py` | 79 | production | The PharmCAT second opinion inside the pharmacogenomics section: GenomeLens's call, PharmCAT's call and whether they agree, gene by gene. 20 |
| `pages/polygenic.py` | 1,168 | production | Report sections for polygenic scores, traits, biological and genetic age, PheWAS and Mendelian randomization. |
| `pages/provenance.py` | 108 | production | What this report read: the program, the input and every reference snapshot, on one table near the front (B8, Lane E's handover to |
| `pages/qc.py` | 211 | production | Report section for genome quality control: call rate, sex check, panel callability. |
| `pages/read_scans.py` | 297 | production | The main report's read-level section: repeat expansions, mitochondrial DNA and clonal hematopoiesis from the attached alignment. 2026-11-07. |
| `pages/roh.py` | 293 | production | Report section for runs of homozygosity. |
| `pages/wellness.py` | 1,067 | production | Report sections for wellness: holistic synthesis, life-stage playbook, environment, panels, HLA, urologic, detoxification and metals. |
| `partner_report.py` | 600 | production | Layer A — the partner executive overview. A formatter, and nothing else. |
| `payload.py` | 1,861 | production | The canonical report payload — one normalized view of every economic result. |
| `personalized_plan.py` | 461 | production | Personalized Plan — Master Dashboard |
| `pgx_cards.py` | 369 | production | Pharmacist-facing pharmacogenomic cards: a wallet card and a one-page list, from the decisions the engine already made |
| `pilot_onepager.py` | 143 | no importer | The pilot concept one-pager. A commercial/research description, not a result. |
| `production_parity.py` | 250 | tests only | Per-entity parity between the structured result and the PRODUCTION HTML. |
| `program_budget.py` | 126 | tools only | The Tier 1 panel's budget-impact page. A formatter, and nothing else. |
| `program_sheet.py` | 89 | production | The Tier 1 panel program sheet as a page. A formatter, and nothing else. |
| `program_view.py` | 194 | production | The program view's page and its report section: a payer's budget impact, the value of information about adopting, and the public cohort as c |
| `public_export.py` | 93 | production | The PUBLIC demonstration report: the findings-first design, rendered from an ALLOWLIST of the payload. |
| `reader_text.py` | 355 | production | Reader wording at the write boundary (release review, 2026-09-28). |
| `reading_level.py` | 145 | tests only | The reading level of English text, as an estimate: Flesch-Kincaid grade, Flesch reading ease and plain counts (D12, |
| `reconcile.py` | 156 | production | Cross-path reconciliation: why one finding carries two dollar figures. |
| `renderers.py` | 125 | production | Re-export shim: the report section builders now live in `report/pages/`, `report/components/` and |
| `roh_context.py` | 85 | not classified | A context line under a homozygous pathogenic finding that lies inside a long run of homozygosity, when an installed evidence pack says the c |
| `run_index.py` | 294 | production | The run index: one page linking every file a run wrote, and the same list as a manifest for programs. |
| `standalone_page.py` | 88 | production | The shell and stylesheet of a standalone page the documents stage writes beside the report (E39). |
| `start_here.py` | 382 | production | A plain-language "start here" page for the person a DNA report is about (D12, 2026-11-23). |
| `uncertainty_report.py` | 467 | production | uncertainty.html: the HEMA 2026 uncertainty outputs for the pooled reference case, in three layers (HEMA report 2, 6.3, Appendix A). |
| `urologic_detection_html.py` | 260 | production | Report section for the urologic gene screen: the conditions of the registry whose section is "urologic" (risk.gene_detection), grouped by ca |
| `validate.py` | 1,478 | production | Consistency checks that run before a report is rendered. |
| `validate_research.py` | 96 | production | The payload checks for the research models and the model audit (Phase 9), run by `report/validate.py::validate_payload`. |
| `validation_page.py` | 419 | production | validation.html: how well each part of the program works, from the validation records kept with it (E39). |

<!-- END GENERATED: module table -->
