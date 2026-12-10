# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""A test that changes `GENOMELENS_BUILD` does not change it for the next test (lane B, phase 3; ledger E-041).

`analyze.main` sets the variable for the whole process when `--licensed-sources` is given and nothing restored it, so the next test read the other build's drug list. The autouse fixture in
`tests/conftest.py` gives it back. Each pair below is two tests in file order: the first leaks on purpose (it stands for a run of the entry point), the second must see what was there before
the first. The order is the point; with a parallel runner the two may run apart, and the second then passes for the weaker reason, never fails for a false one.
"""
from __future__ import annotations

import os

import pytest

VAR = "GENOMELENS_BUILD"


class TestWhenTheBuildWasPinnedBeforeTheTest:
    @pytest.fixture(autouse=True, scope="class")
    def _pinned(self):
        before = os.environ.get(VAR)
        os.environ[VAR] = "commercial"
        yield
        if before is None:
            os.environ.pop(VAR, None)
        else:
            os.environ[VAR] = before

    def test_one_a_run_that_leaves_the_personal_build_behind(self):
        assert os.environ[VAR] == "commercial"
        os.environ[VAR] = "personal"                         # what `analyze.main(["--licensed-sources", "on", ...])` does, and never undid

    def test_two_the_next_test_still_sees_the_pinned_build(self):
        assert os.environ.get(VAR) == "commercial"


class TestWhenNoBuildWasSetBeforeTheTest:
    @pytest.fixture(autouse=True, scope="class")
    def _unset(self):
        before = os.environ.pop(VAR, None)
        yield
        if before is not None:
            os.environ[VAR] = before

    def test_one_a_run_that_sets_a_build_and_leaves_it(self):
        assert VAR not in os.environ
        os.environ[VAR] = "personal"

    def test_two_the_next_test_sees_no_build_set(self):
        assert VAR not in os.environ, "the default (commercial) applies again"


def test_the_entry_point_really_does_set_it_for_the_whole_process():
    """The premise: the leak is real. A licensed-sources run writes the process environment (so the fixture is needed), and the fixture then undoes it."""
    import inspect

    import analyze
    assert 'os.environ["GENOMELENS_BUILD"] = "personal" if _ls == "on" else "commercial"' in inspect.getsource(analyze.main)
