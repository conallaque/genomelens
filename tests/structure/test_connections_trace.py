# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Opt-in check: a fresh traced synthetic run changes in place exactly what `validation/connections_trace.json` records.

Skipped unless GENOMELENS_GOLDEN=1, because it runs the whole program (about a minute). After changing what a stage
changes in place, rerun `python -m tools.dev.connections_trace --write`, then `python -m tools.dev.connections`:

    GENOMELENS_GOLDEN=1 pytest -q tests/structure/test_connections_trace.py   (or: python -m tools.dev.connections_trace --check)
"""
import os

import pytest

from tools.dev import connections_trace

pytestmark = [pytest.mark.golden, pytest.mark.slow,
              pytest.mark.skipif(os.environ.get("GENOMELENS_GOLDEN") != "1", reason="set GENOMELENS_GOLDEN=1 to run")]


def test_traced_run_matches_record():
    assert connections_trace.main(["--check"]) == 0, "rerun `python -m tools.dev.connections_trace --write` and review"
