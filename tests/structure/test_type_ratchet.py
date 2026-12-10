# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The mypy error count over `pipeline/` and the typed contracts does not rise (`tools/dev/type_ratchet.py`)."""
import importlib.util

import pytest

from tools.dev import type_ratchet


@pytest.mark.skipif(importlib.util.find_spec("mypy") is None, reason="mypy is not installed")
def test_mypy_error_count_does_not_rise():
    assert type_ratchet.main(["--check"]) == 0, "new mypy errors; see the printed list"
