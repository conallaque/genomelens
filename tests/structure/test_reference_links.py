# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Reference data linked into `reference/` from a shared store must resolve.

Tests that need downloaded reference data skip when their file is missing, which is right on a fresh clone: it has no
links at all. A link that points at nothing would make those tests skip silently instead, so it fails loudly here.
"""
from pathlib import Path

REFERENCE = Path(__file__).resolve().parents[2] / "reference"


def test_no_reference_link_points_at_nothing():
    broken = sorted(p.name for p in REFERENCE.iterdir() if p.is_symlink() and not p.exists())
    assert not broken, f"these reference/ links point at nothing; repair or remove them: {broken}"
