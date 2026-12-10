# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Final audit R2 F3: the 18-year pediatric ceiling is exclusive, so a person aged exactly 18.0 is never priced by both a child row and an adult row."""
from econ.modeled_total import _within_max_age


def test_the_global_ceiling_is_exclusive():
    assert _within_max_age(17.99, 18.0)
    assert not _within_max_age(18.0, 18.0)
    assert not _within_max_age(18.1, 18.0)


def test_a_rows_own_smaller_limit_stays_inclusive():
    assert _within_max_age(1.0, 1.0) and not _within_max_age(1.01, 1.0)


def test_unknown_age_or_limit_is_not_excluded():
    assert _within_max_age(None, 18.0) and _within_max_age(5, None)
