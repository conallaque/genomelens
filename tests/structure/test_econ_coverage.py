# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The economics coverage record (`validation/econ_coverage.json`) is consistent, and, opt-in, still holds.

The fast checks read the record only: it lists real econ modules, its counts fit inside each module's executable
lines, and its total is the sum. The full check measures again (the golden run and the whole suite, about 25
minutes), so it is skipped unless GENOMELENS_COVERAGE=1:

    GENOMELENS_COVERAGE=1 pytest -q tests/structure/test_econ_coverage.py   (or: python -m tools.dev.econ_coverage --check)
"""
import json
import os
import sys

import pytest

from tools.dev import econ_coverage as cov


@pytest.fixture(scope="module")
def record() -> dict:
    return json.loads(cov.RECORD.read_text())          # read here, so a missing record fails these tests, not collection


def test_the_record_lists_real_econ_modules_and_adds_up(record):
    real = set(cov.modules())
    listed = set(record["modules"])
    assert listed <= real, f"recorded but not a real econ module (moved or removed): {sorted(listed - real)[:5]}"
    for path, m in record["modules"].items():
        assert 0 <= m["unrun"] <= m["executable"] and m["golden"] <= m["executable"] and m["suite"] <= m["executable"], path
    for key, total in record["total"].items():
        assert total == sum(m[key] for m in record["modules"].values()), key


def test_compare_catches_a_rise_in_unrun_lines():
    old = {"total": {"unrun": 10}, "modules": {"econ/a.py": {"executable": 50, "unrun": 4}}}
    rose = {"total": {"unrun": 11}, "modules": {"econ/a.py": {"executable": 50, "unrun": 5}}}
    assert len(cov.compare(old, rose)) == 2
    resized = {"total": {"unrun": 10}, "modules": {"econ/a.py": {"executable": 60, "unrun": 6}}}
    assert cov.compare(old, resized) == [], "a module whose size changed is judged by the total only"


def test_line_ranges_are_compressed():
    assert cov._ranges([3, 4, 5, 9, 11, 12]) == "3-5, 9, 11-12"


@pytest.mark.slow
@pytest.mark.skipif(os.environ.get(cov.OPT_IN) != "1", reason=f"set {cov.OPT_IN}=1 to run")
@pytest.mark.skipif(sys.version_info < (3, 12), reason="sys.monitoring needs Python 3.12 or later")
def test_coverage_has_not_fallen():
    assert cov.main(["--check"]) == 0, "rerun `python -m tools.dev.econ_coverage --check` for the modules that fell"
