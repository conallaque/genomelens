# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Ruff's finding count for each rule does not rise, and a rule with no findings stays at none (`tools/dev/lint_ratchet.py`)."""
import importlib.util

import pytest

from tools.dev import lint_ratchet


def test_a_rule_missing_from_the_record_is_held_at_zero():
    assert lint_ratchet.rose({"F821": 1, "I001": 900}, {"I001": 912}) == {"F821": (0, 1)}
    assert lint_ratchet.rose({"I001": 913}, {"I001": 912}) == {"I001": (912, 913)}
    assert lint_ratchet.rose({"I001": 911}, {"I001": 912}) == {}


@pytest.mark.skipif(importlib.util.find_spec("ruff") is None, reason="ruff is not installed")
def test_ruff_findings_do_not_rise():
    if lint_ratchet.ruff_version() != lint_ratchet.recorded()["ruff"]:
        pytest.skip("the record was made with another ruff version")
    assert lint_ratchet.main(["--check"]) == 0, "new ruff findings; see the printed list"
