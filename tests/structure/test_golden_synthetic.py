# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Opt-in golden check: every output of the synthetic no-AI run matches the recorded checksums.

Skipped unless GENOMELENS_GOLDEN=1, because it runs the whole program (about 40 seconds). The outputs depend on the
locally installed reference data, so there are two records: one for a checkout with reference data, and one for a
fresh clone without it (`--bare`). Each test runs where its record applies. Run it before committing any
behavior-preserving change:

    GENOMELENS_GOLDEN=1 pytest -q tests/structure/test_golden_synthetic.py      (or: python -m tools.dev.golden check)
"""
import os

import pytest

from tools.dev import golden

pytestmark = [pytest.mark.golden, pytest.mark.slow,
              pytest.mark.skipif(os.environ.get("GENOMELENS_GOLDEN") != "1", reason="set GENOMELENS_GOLDEN=1 to run")]


@pytest.mark.skipif(not golden.reference_data_present(),
                    reason="needs the downloaded reference data in reference/; a fresh clone runs the bare check below")
def test_synthetic_run_matches_record():
    assert golden.main(["check"]) == 0, "outputs changed; rerun the previous commit with `--keep` and diff the folders"


@pytest.mark.skipif(golden.reference_data_present(), reason="reference data is installed, so the check above applies")
def test_synthetic_run_without_reference_data_matches_bare_record():
    assert golden.main(["check", "--bare"]) == 0, "outputs changed; rerun the previous commit with `--keep` and diff"
