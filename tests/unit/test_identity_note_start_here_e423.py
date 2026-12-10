# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""E-423: the start-here page says when a high-significance row it counts is flagged (its rsID is not the variant the row names).

The page names the genes of the high-significance rows; a flagged row's gene may not be where the letters read were. Flag, not neutralize:
the page says how many are flagged and that the report gives the reason under the row (`report/assemble.py::_identity_line`)."""
from __future__ import annotations

import pytest

from report import reading_level as R
from report import start_here as S
from tests.unit.test_start_here import _page, _tier1


def _variants(n_high, n_flag):
    return [{"gene": f"G{i}", "variant_name": f"v{i}", "my_genotype": "AG", "significance": "high", "risk_copies": 1,
             **({"identity_note": "Flagged, not corrected: a test note."} if i < n_flag else {})} for i in range(n_high)]


@pytest.mark.parametrize("n_high,n_flag", [(1, 1), (7, 1), (13, 3)])
def test_the_page_says_how_many_high_rows_are_flagged_within_the_reading_targets(n_high, n_flag, tmp_path):
    page = _page(tmp_path, tier1=_tier1(variants=_variants(n_high, n_flag)))
    text = R.visible_text(page)
    want = "1 of these rows is flagged." if n_flag == 1 else f"{n_flag} of these rows are flagged."
    assert want in text and "The report says why, under the row." in text
    level = R.measure_html(page)
    assert level.misses() == [], (level.misses(), level.as_dict())


def test_no_flag_no_sentence(tmp_path):
    assert "flagged" not in R.visible_text(_page(tmp_path, tier1=_tier1(variants=_variants(5, 0))))
    assert all(f["flagged"] is False for f in S.facts_from_run(tmp_path).high)
