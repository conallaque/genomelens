# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The decision log's harvested sections match the code (`python -m tools.dev.decision_log`), and every
`# decision D-0xx` tag in product code names a row of the log's own table."""
from tools.dev import decision_log


def test_the_harvested_decisions_are_current():
    assert decision_log.main(["--check"]) == 0, "stale: run `python -m tools.dev.decision_log`"


def test_every_decision_tag_has_a_row():
    missing = decision_log.unresolved_tags()
    assert not missing, f"tags with no row in docs/decisions/DECISION_LOG.md: {missing}"
