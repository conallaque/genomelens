# Pre-freeze status, 2026-10-21

> **Disclaimer.** For Research Use Only — Not for Clinical Decision-Making. Research-grade software, not clinically validated. Nothing here is medical advice: take any result to a practicing physician or a certified genetic counselor or clinical geneticist before acting on it. Provided as is and used at your own risk; the author accepts no liability for decisions made from these results (see LICENSE Sections 18–19). See [DISCLAIMER.md](../DISCLAIMER.md) and [LICENSE](../LICENSE) Sections 18–20.

<!-- historical-record -->
> **Historical record**, written 2026-10-21. It describes the program as it was then: paths, line numbers, counts and test results may no longer match the code. For the current program read [`ARCHITECTURE.md`](../ARCHITECTURE.md) and [`docs/reference/PROGRAM_INDEX.md`](../docs/reference/PROGRAM_INDEX.md).

Scope: every section of `validation/open_blockers.md` (29, last edited 2026-09-23) and the defects recorded since, checked against
the code at `a2b74fb`. The triage was made by a read-only reviewer; the three highest-impact claims (pediatric age limit, abacavir
`p_rx`, read-level callability) were re-read in the source by the author of this pass before they were relied on.

## Fixed in this pass

| Item | What changed | Where it is pinned |
|---|---|---|
| Parity: 26 unmatched dollar figures in `report.html` | The payload now carries every amount the supplement section can print (`wellness/supplement_economics.money_figures`), and the audit admits a verbatim literature quote beside its PMID (`tools/econ_parity._dossier_quoted_figures`) | HG002 run-directory audit |
| Visual gate: report pages 7 and 111 | Ancestry-axis container height and leverage-score line height | `visual_gate.py` on HG002 |
| `screened_negative` never checked for an alternate allele | `core/reads._alternate_evidence`; new state `alternate_observed`; indel sites use `ReadSource.indel_support`; a check that cannot run is `not_assessable` | `tests/unit/test_reads_layer.py`. On the HG002 slice it correctly reports IRF6 rs642961 (125 of 273 reads) |
| `ped099` and other `activating_only` rows fired on a record with no allele detail | `econ/modeled_total._has_allele_detail`: such a record is skipped (the gate's documented direction is toward no value) | `tests/unit` pediatric and nd_gate groups |
| Proxy-tier parameters printed as "derived" | `econ/pediatric_registry_values._inputs` prefixes the source text with "PROXY, a published figure for a different population or condition" | pediatric tests |
| `setup.py --revel` (three faults) | Streams the zip, accepts a member without a `.csv` extension, skips "." positions, sorts on disk | `tests/unit/test_setup_revel.py` (synthetic zip; the real 0.5 GB file was not downloaded) |
| A test that only grepped `pipeline.py` for two strings | Replaced by two tests that run the pipeline: a mask on an undetectable build is refused (exit 2); the same mask on a detectable build is not refused by that rule | `tests/unit/test_callable_region_mask.py` |

## Not changed, and why

* **Project decisions** (policy, not defects): the uncalled-site contract (a or b); what a second allele is worth
  (`CANDIDATE_ANCHOR_COLLISIONS`); who owns the anchored carrier diseases; whether VCV000017662 is per-ALT evidence for BRCA1
  185delAG; the abacavir `p_rx` horizon (0.02 in one table, 0.0004 in the other); the pediatric age rule (an age-specific value,
  or a refusal past infancy: only 2 of 58 modelled calculations set `max_age`); whether refused flat constants keep printing under
  the 2026-10-21 hypothetical tier; the cross-item totals policy; how external cost-effectiveness studies are keyed.
* **Needs research, not code**: the personal sheet's unsourced constants (`_PREDIAB_PROGRESSION_10YR`, `_T2D_COST`, `_T2D_QALY`,
  `_DPP_COST_10YR`, the biological-age multipliers). `_DPP_RRR` is already the 10-year 0.34. Their current state is visible and
  labelled assumption, never headline-eligible.
* **Could not be reproduced without a genome that carries the row**: a person-perspective pediatric row printing "ΔCost $0" with
  no insurer cost. The cause is located (`report/econ_anchor.py` entities for the conditional and lifetime rows get no
  `payer_components`), but the display was not changed blind. To be checked on the cohort run.
* **Still open, lower dollar impact**: local-ancestry AIMs skipped when absent; raw index tests in `ancestry/pca.py`,
  `mt_haplogroup.py`, `risk/pgs_catalog.py`, `core/provenance.py`; `ASSESS_CARRIER_CALLABILITY_IS_LOGGED_ONLY` (now checks the
  alternate allele, still feeds no report); registry loops that write 0 for unvalued rows; silent parameter defaults in
  `value_of_information.py`; `verification.json` substring matching (`tools/verify_pediatric_research.py`); bloodwork whitespace
  layout; unreachable cost-of-inaction block; VOI payload blocks not gated on state; pooled zeros without a pool.
* `v1.11-labdose` (`6c1538f`, vitamin D dosed from a measured 25(OH)D) is a local branch, not merged.

## Known and accepted at this commit

* `reference/setup_manifest.json` differs from the committed copy: it describes this machine's installed references and is not
  part of the model.
