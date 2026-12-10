# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""E-134: a list with no findings has no mean adherence; it used to report 1.0, which the cohort note could print as "mean adherence 1.0"."""
from __future__ import annotations

from econ.totals import health_economics as he
from report.pages.economics import personal_sheet as ps


def test_an_empty_cohort_basis_reports_no_mean_adherence():
    _items, corr = he._corrected_cohort_items({"findings_with_economics": []})
    assert corr["mean_adherence"] is None


def test_a_basis_of_findings_still_reports_its_mean():
    from tests.unit.test_cohort_refusal_invariant import _PRICED
    items, corr = he._corrected_cohort_items({"findings_with_economics": [dict(_PRICED)]})
    assert len(items) == 1 and corr["mean_adherence"] == items[0]["adherence"] == 0.5


def test_the_sheet_says_not_defined_instead_of_a_percent():
    assert ps._mean_adherence_text(None) == "not defined (no items)"
    assert ps._mean_adherence_text(0.5) == "50%"
