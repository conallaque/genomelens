# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Program-level economics: what a screening program is worth to a population or a payer, from published figures.

Layer: L2 economics, program level. The engine prices one genome; nothing here reads one. This package imports `core/`
and `econ/` and is never imported by `econ/` (`tests/structure/test_program_boundary.py`), so a program figure cannot
reach a person's report, total or headline by an import. The first module is the Tier 1 panel program sheet
(`econ/program/tier1_panel.py`, A6, route 07), which a tool writes as a separate file
(`tools/release/build_tier1_panel_sheet.py`).
"""
