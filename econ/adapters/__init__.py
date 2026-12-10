# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Adapters that bring the research models, the life-course and lifetime models and the model audits into the reports (Phase 9).

Layer: L2 economics; imports `core`, `risk`, `pgx`, `wellness` and `econ`, never `report`, `tools` or `pipeline`. Stage 21
(`pipeline/stages/research_economics.py`) builds the run's `RunFacts` (`facts.py`) and calls `registry.run_all`, which runs each
adapter of each family file in its own handler and returns rows (`rows.py`) that every surface shows beside their reasons and no
total or headline ever reads. How to add an adapter, with a worked example: `econ/adapters/README.md`.
"""
