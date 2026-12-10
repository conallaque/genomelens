# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Every product module that does not run in production says so in its docstring (`tools/dev/status_lines.py`).

After a move, regenerate `validation/production_reachability.json` and then `python -m tools.dev.status_lines`.
"""
from tools.dev import status_lines


def test_status_lines_match_production_reachability():
    assert status_lines.main(["--check"]) == 0, "run `python -m tools.dev.status_lines` and commit the result"
