# `interpret/`

> **Disclaimer.** For Research Use Only — Not for Clinical Decision-Making. Research-grade software, not clinically validated. Nothing here is medical advice: take any result to a practicing physician or a certified genetic counselor or clinical geneticist before acting on it. Provided as is and used at your own risk; the author accepts no liability for decisions made from these results (see LICENSE Sections 18–19). See [DISCLAIMER.md](../DISCLAIMER.md) and [LICENSE](../LICENSE) Sections 18–20.

Sectioned, batched, resumable local-model interpretation. Deterministic code does the computation; the local model interprets small, already-normalized units.

| | |
|---|---|
| Layer | L3 presentation (see `ARCHITECTURE.md`) |
| May import | everything below (L0-L2). |
| Start with | `engine.py` (the batched engine). `legacy/` holds the per-category and per-module interpretation the main report uses (moved from `analyze.py`); it is kept apart because its placeholder prose must never come from the batched modules. |

## Modules

<!-- BEGIN GENERATED: module table -->

21 modules. Status comes from `validation/production_reachability.json`; regenerate after any move.

| Module | Lines | Runs in | What it does (first docstring line) |
|---|---:|---|---|
| `batching.py` | 325 | production | Adaptive batching, and the failure recovery that makes it safe. |
| `budget.py` | 221 | production | Token budgeting for local-model interpretation. |
| `candidates.py` | 1,145 | production | Candidate extraction: bounded modality results -> interpretation units. |
| `engine.py` | 340 | production | Orchestration: retry once, then split, and never lose a finding. |
| `legacy/categories.py` | 621 | production | The legacy per-category AI interpretation (tier 2), cross-category synthesis and failed-category retries. |
| `legacy/module_ai.py` | 475 | production | The legacy per-module AI interpretation: one grounded note under each module's heading. |
| `output_checks.py` | 70 | production | Checks on free text a local model writes outside the batched engine: the chat's answers and the narrative report. |
| `ownership.py` | 221 | production | Which interpretation route owns a clinical DECISION. |
| `progress.py` | 177 | production | Run-level progress, wired to the engine's existing hook. |
| `proposals.py` | 321 | tools only | THE AI PROPOSAL CHANNEL AND ITS CONTRIBUTION LEDGER (closure pass, 2026-09-28). |
| `reconcile.py` | 677 | production | Section reconciliation over STRUCTURED outputs. |
| `response_recovery.py` | 184 | production | Conservative recovery of a structured response from model output. |
| `run.py` | 436 | production | The production entry point, behind a feature flag. |
| `runstore.py` | 436 | production | Checkpointing, resume, and the coverage invariant. |
| `schema.py` | 222 | production | The contract for what a local model may return, and what it may not. |
| `sections.py` | 345 | production | The section taxonomy, and why it is a VIEW rather than a partition. |
| `synthesis.py` | 270 | production | Global synthesis: cross-section reasoning, and nothing else. |
| `transport.py` | 198 | production | The model call, reusing the transport that is already hardened. |
| `truth_envelope.py` | 561 | production | Deterministic clinical truth, and validation of model prose against it. |
| `work_ids.py` | 129 | production | Opaque model-facing work IDs. |
| `workunits.py` | 213 | production | Canonical work-unit accounting, and checkpoint membership identity. |

<!-- END GENERATED: module table -->
