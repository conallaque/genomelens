# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Opt-in check: a fresh synthetic run records the same contract shapes as `validation/contract_shapes.json`.

Skipped unless GENOMELENS_GOLDEN=1, because it runs the whole program (about a minute). After changing a contracted
value's keys, rerun `python -m tools.dev.contract_shapes --write` and update the contract:

    GENOMELENS_GOLDEN=1 pytest -q tests/structure/test_contract_shapes_fresh.py   (or: python -m tools.dev.contract_shapes --check)
"""
import os

import pytest

from tools.dev import contract_shapes

pytestmark = [pytest.mark.golden, pytest.mark.slow,
              pytest.mark.skipif(os.environ.get("GENOMELENS_GOLDEN") != "1", reason="set GENOMELENS_GOLDEN=1 to run")]


def test_synthetic_shapes_match_record():
    assert contract_shapes.main(["--check"]) == 0, "rerun `python -m tools.dev.contract_shapes --write` and review"
