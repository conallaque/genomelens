# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The stage table in ARCHITECTURE.md is generated from the stage modules (`python -m tools.dev.stage_table`)."""
from tools.dev import stage_table


def test_the_stage_table_matches_the_code():
    assert stage_table.main(["--check"]) == 0, "stale: run `python -m tools.dev.stage_table`"
