# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The error ledger (`validation/error_ledger.md`): every ID is unique, and every row has a severity and a state.

The ledger is the build-out's record of the errors found, whoever found them (its header gives the severities, the
states and the ID blocks). The push rule ("an open S0 or S1 blocks the next push") reads two columns, so a row that repeats an
ID, or has no severity or no state, would hide an error from the rule. The file is a copy of the working ledger, refreshed at
each batch; this test is what keeps a refreshed copy honest.
"""
from __future__ import annotations

import collections
import re
from pathlib import Path

LEDGER = Path(__file__).resolve().parents[2] / "validation" / "error_ledger.md"
_ROW = re.compile(r"^\| (E-\d{3}[a-z]?) \| ")
_SEVERITY = re.compile(r"^S[0-3]\b")     # "S3 (was S1)" is allowed: a row may be re-rated, and says so
_STATES = ("fixed", "open", "accepted", "recorded", "partly", "split", "closed", "mitigated", "half")


def _rows() -> list[tuple[int, list[str]]]:
    rows = []
    for number, line in enumerate(LEDGER.read_text(encoding="utf-8").splitlines(), 1):
        if _ROW.match(line):
            rows.append((number, [cell.strip() for cell in line.strip().strip("|").split(" | ")]))
    return rows


def test_the_ledger_exists_and_has_rows():
    assert LEDGER.is_file(), "validation/error_ledger.md is missing"
    assert len(_rows()) >= 50, "the ledger has far fewer rows than the batch-2 copy; was it truncated?"


def test_every_id_is_unique():
    counts = collections.Counter(cells[0] for _, cells in _rows())
    repeated = sorted(i for i, n in counts.items() if n > 1)
    assert not repeated, f"IDs used by more than one row (take new IDs from the writer's own block): {repeated}"


def test_every_row_has_a_severity_and_a_state():
    bad = []
    for number, cells in _rows():
        if len(cells) < 6:
            bad.append(f"line {number} ({cells[0]}): {len(cells)} cells, expected 6 (ID, found, by, severity, what, state)")
            continue
        if not _SEVERITY.match(cells[3]):
            bad.append(f"line {number} ({cells[0]}): severity {cells[3]!r} is not S0 to S3")
        state = " | ".join(cells[5:])
        first = re.match(r"[*_\s]*([A-Za-z]+)", state)         # a state in bold or italics (a lane's emphasis) is still a state
        if not first or first.group(1).lower() not in _STATES:
            bad.append(f"line {number} ({cells[0]}): state does not start with one of {_STATES}: {state[:60]!r}")
    assert not bad, "\n".join(bad)
