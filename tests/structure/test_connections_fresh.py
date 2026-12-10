# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""`CONNECTIONS.md` and `validation/connections.json` match the code.

After changing what a stage loads, saves or passes on, or a report step's page builders, regenerate them with
`python -m tools.dev.connections`.
"""
from tools.dev import connections


def test_connection_map_is_current():
    assert connections.main(["--check"]) == 0, "run `python -m tools.dev.connections` and commit the result"
