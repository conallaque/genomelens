# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Structural ratchets: the code may get better but not worse.

Each list in `validation/structure_ratchets.json` records today's known problems (upward imports, import cycles among
product modules at module level, product code importing tools or tests, very long functions and modules, missing module docstrings, duplicated model constants). A new entry fails
the test. An entry that disappears is an improvement: run `python -m tools.dev.code_metrics --write` to lower the record.
"""
import json
from pathlib import Path

import pytest

from tools.dev import code_metrics

RECORD = json.loads((Path(__file__).resolve().parents[2] / "validation" / "structure_ratchets.json").read_text())
CURRENT = code_metrics.compute()
LISTS = [k for k, v in RECORD.items() if isinstance(v, list)]


@pytest.mark.parametrize("key", LISTS)
def test_no_new_structural_problem(key):
    new = sorted(set(CURRENT[key]) - set(RECORD[key]))
    assert not new, (
        f"{key}: new entries {new}. Fix them, or if the change is intended and reviewed, "
        "record it with `python -m tools.dev.code_metrics --write`.")


def test_long_function_count_does_not_grow():
    assert CURRENT["functions_over_100_lines_count"] <= RECORD["functions_over_100_lines_count"], (
        "more functions over 100 lines than recorded; split the new long function")
