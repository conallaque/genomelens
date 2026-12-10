# Verification and validation status

> **Disclaimer.** For Research Use Only — Not for Clinical Decision-Making. Research-grade software, not clinically validated. Nothing here is medical advice: take any result to a practicing physician or a certified genetic counselor or clinical geneticist before acting on it. Provided as is and used at your own risk; the author accepts no liability for decisions made from these results (see LICENSE Sections 18–19). See [DISCLAIMER.md](../DISCLAIMER.md) and [LICENSE](../LICENSE) Sections 18–20.

*As of 2026-11-27, on the build of batch 5. A status page in the form two published checklists ask for: what has been done to check the economic engine, against what, and how each check came out, with "not done" written where nothing has been done. It gives no score and no threshold, it is not an evaluation of any model, and it does not reproduce either checklist's items: use the papers' own forms.*

## The two checklists

**AdViSHE** (Assessment of the Validation Status of Health-Economic decision models; Vemer and colleagues, 2016) is a form in which the people who built a health-economic model report which validation efforts they made, how they made them, where the outcomes are written down and how those came out, so that a user of the model can see whether confidence is justified or more validation is needed. It has 13 questions that cover four aspects of a model: the conceptual model, the input data, the implemented software program and the model outcomes. Its last part is for techniques the form does not list. It gives no score and no threshold, and it does not replace the user's own checks.

**TECH-VER** (the TECHnical VERification checklist; Büyükkaramikli and colleagues, 2019) is a checklist for a reviewer, preferably one who did not build the model, to verify the model's technical implementation. It has five domains: input calculations, event-state (patient flow) calculations, result calculations, uncertainty analysis calculations, and other overall checks. For the calculations it recommends three kinds of test in order, going on to the next only when the one before fails: tests against what is expected beforehand (black-box), going through the code line by line (white-box), and rebuilding the model in parallel (replication).

The repository holds no completed AdViSHE form and no completed TECH-VER checklist. Review checks have been made, and their findings are in the error ledger (`validation/error_ledger.md`): its By column names an "Opus check" and an "E-409 review" beside the builders' lanes, and each row is fixed with a test, accepted with its reason, or left open in the open. None of those used either checklist, and this page does not say how much of the engine they covered. It is the builders' own account in the checklists' terms, not a form filled in by someone else.

## Words used here

*Verified* means the code does what its notes say, under tests. *Source-checked* means the authors checked rows against their sources. A model that *reproduces a published model* matched that model's output. None of these is an outside validation, and no model has been validated against observed outcomes ([Intended use](INTENDED_USE.md)).

The outcome ledger (`data/validation/outcome_targets.json`) files each comparison under one of six kinds, which follow the ISPOR-SMDM task force's vocabulary (Eddy and colleagues, 2012):

- **verification**: the model's code reproduces the outputs its source prints.
- **cross validity**: the model's result set beside another model's result for the same decision.
- **external validity**: the model's result set beside outcomes observed in a population.
- **predictive validity**: the model's forecast set beside events observed afterward.
- **calibration target**: the model is fitted to a figure. It matches by construction, and the record never counts it as a check.
- **recomputation of printed arithmetic**: a source's printed totals put through the arithmetic its conclusions rest on.

The task force names a fifth kind, **face validity**: experts evaluate a model's structure, data sources, assumptions and results. The ledger has no such kind, because an outside expert's judgment is not something the code can recompute.

A comparison is recorded as it comes out. A miss is a recorded state, never an expected failure, and nothing is tuned toward its target.

## Status by AdViSHE's four aspects

| Aspect | Done here, and how it came out | Where to read it | Not done |
|---|---|---|---|
| The conceptual model | Each registered carrier value is labeled with its basis: a published model's printed result, or a hypothetical, assumption-based value built here. More values are hypothetical than published, the published ones rest on few analyses (rows are not independent studies), and the report says which is which. | The model-audit appendix of the economic report; `econ.qualification.validation_record`; [Model governance](MODEL-GOVERNANCE.md) | The ledger holds no face-validity entry: an expert's judgment is not something the code recomputes, and review checks enter the ledger as defect rows. The structure of a hypothetical value is its builders' own. |
| The input data | The authors checked registered values against their sources. Restated adult values are put back into their sources' printed terms to see whether they invert, and the record counts how many do and how many do not. A value with no published model is labeled hypothetical and assumption-based. The program's reading of one public genome (HG002) was compared with the public benchmark truth set and with a second assay of the same person. | `econ.qualification.validation_record`; [HG002 validation results](HG002-VALIDATION-RESULTS.md) (a historical record) | This page does not claim that every registered value was checked against its source: the source-checked rows are the ones the authors checked ([Intended use](INTENDED_USE.md)). The reference data's release is recorded in a run's payload and printed in the report's "What this report read" section. |
| The implemented software program | Tests; the golden check, which compares every output of a synthetic genome's run with a recorded run ([Checking an install](CHECKING_AN_INSTALL.md)); the mutation gate, which breaks each critical guard and requires a test to fail; the change audit, which requires a named cause for every difference between two builds; the connection map of what each stage hands to the next ([Connections](../CONNECTIONS.md)). Models rebuilt from published sources were compared with the outputs those sources print: some reproduce every printed number and some do not, and every one is recorded as found. | `tools/dev/golden.py`; `tools/dev/mutation_gate.py`; `tools/dev/change_audit.py`; the outcome ledger | No completed TECH-VER checklist is in the repository, and the repository records no second programmer rebuilding the engine's own models in parallel. |
| The model outcomes | Results are set beside other models' results (cross validity) and beside observed outcomes (external validity), each recorded as found. The "Validation record" section of the HEOR technical dossier is computed from the ledger, and `tests/unit/test_outcome_targets_ledger.py` recomputes every entry on each run, so a miss cannot grow and a pass cannot break without the ledger changing. | The "Validation record" section of the HEOR technical dossier (`report/economic_charts.py`); `data/validation/outcome_targets.json` | No model has been externally validated against observed outcomes, and the ledger holds no predictive-validity comparison. |
| Other techniques | Whether a reader can read the output and leaves with no dangerous misread: the usability kit, with rules fixed before any session (the kit is not part of this release). Reporting, not validation: the CHEERS 2022 checklist is printed with the economic report. What a controlled pilot would measure: a pilot protocol, a template that is not part of this release. | `tools/usability/summarize_sessions.py`; `report/economic_cheers.py` | No pilot has been agreed (the protocol is a template), and the repository holds no scored reader session: `docs/usability/` has only the blank record. |

The counts the dossier prints (how many comparisons were made, how many missed) are not repeated here, because they move with the ledger: read them in the "Validation record" section, which is computed from it.

## Status by TECH-VER's five domains

| Domain | What the repository has of this kind | Not done |
|---|---|---|
| Input calculations | The recomputation entries of the ledger: restated values and a source's printed arithmetic, recomputed and set beside what the source prints. | The repository records no independent check of every input calculation. |
| Event-state (patient flow) calculations | The verification entries of the ledger: models rebuilt from published sources, run on the sources' own inputs and set beside the outputs those sources print. | The repository records no independent line-by-line review of a model's flow. |
| Result calculations | The additivity rule, which decides for each published sum whether its rows may be added or would count something twice ([Additivity](ADDITIVITY.md)); the recomputation of a source's printed totals. | The repository records no independent check of the totals. |
| Uncertainty analysis calculations | `econ/methods/hema.py` turns one set of probabilistic-sensitivity-analysis draws into expected net benefit, the probability that each option is best, the expected loss of choosing each and the expected value of perfect information, and pins its identities in `tests/unit/test_hema.py`. `report/uncertainty_report.py` prints them as `uncertainty.html`, and prints every probability statement, and when the pooled result is not evidence-qualified each carries the provenance label "Calculated from published data" with its basis (project, 2026-11-29; it was withheld before). `econ/audit/psa_eligibility.py` records which published uncertainty may be propagated: the program does not invent a standard error for a value whose source publishes none. The module of distributions `econ/lifecourse/uncertainty.py` is used by tests only (the reachability record classes it `TEST_ONLY`, and no production module imports it); the one adapter that lists it, the Alport adapter, records that the probabilistic analysis it is for is not installed until a project decision (`MAPPING_PENDING`). | The repository records no independent check of how the draws are constructed. |
| Other overall checks | The golden check, the change audit, the mutation gate, the connection map, and the tests that read the pages a report writes. | The repository records no review that applied this checklist's overall checks. |

Of the three kinds of test: the black-box kind is what the ledger and the economics tables' invariants (`tools/dev/econ_invariants.py`) hold the model to; the white-box kind (line by line) is the builders' own work and what review checks found, which enters the ledger as rows, and the repository records no independent line-by-line review of the engine's own models; the replication kind is the rebuild of published models, and the repository records no rebuild of the engine's own models in parallel by another programmer.

## What would move a row

An observed-outcome cohort for the conditions where a registry exists, in which the engine's own score can be computed. A published independent model of the same decision, with full text that can be read. An outside reviewer who applies TECH-VER to the executable model with its sources. An outside expert who judges whether the structures and the results look right to someone who knows the disease.

## What this page does not claim

- It does not make any model validated, certified or clinical-grade. [Intended use](INTENDED_USE.md) says that none is.
- It does not claim that a pass in the ledger is more than agreement with a source or a calibration.
- It does not claim that the checks are exhaustive: the builders chose them.
- It does not claim that the list of checks is complete: the repository's own tools are named here, and a check that is not named here is not claimed.

## Sources

- Vemer P, Corro Ramos I, van Voorn GAK, Al MJ, Feenstra TL. AdViSHE: A Validation-Assessment Tool of Health-Economic Models for Decision Makers and Model Users. PharmacoEconomics 2016;34(4):349-361. doi:10.1007/s40273-015-0327-2
- Büyükkaramikli NC, Rutten-van Mölken MPMH, Severens JL, Al M. TECH-VER: A Verification Checklist to Reduce Errors in Models and Improve Their Credibility. PharmacoEconomics 2019;37(11):1391-1408. doi:10.1007/s40273-019-00844-y
- Eddy DM, Hollingworth W, Caro JJ, Tsevat J, McDonald KM, Wong JB. Model transparency and validation: a report of the ISPOR-SMDM Modeling Good Research Practices Task Force-7. Medical Decision Making 2012;32(5):733-743. doi:10.1177/0272989X12454579

## Checks

`tests/unit/test_verification_status_e35.py` holds this page to the code: the six kinds are the ledger's, every statement about what the record holds (no externally validated model, no predictive comparison, more hypothetical values than published, some reproductions and some misses, calibrations never counted) is read from the ledger and the validation record, the uncertainty modules are what the page says (the distributions are test-only and no production module imports them, the draws' outputs are pinned by identities and gated), the ledger's By column names the review checks the page cites, no other document names either checklist, each tool named exists and is what the page says, the page repeats no count that moves with the ledger, and the page is in the docs site and under the claims guard.

<!-- SPDX-FileCopyrightText: 2026 Conall R. Aque -->
<!-- SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0 -->
<!-- Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19). -->
