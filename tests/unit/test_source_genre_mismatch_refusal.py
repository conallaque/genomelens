# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""A source that cannot estimate the quantity may not carry the value.

Three curated entries declare "SOURCE-GENRE MISMATCH" in their own `src`:
a narrative review reporting no clinical outcome, a guideline that makes
no recommendation for the gene in question, a paper about a different
intervention. `tests/unit/test_econ_params.py` already names all three and
correctly refuses to count them toward citation coverage.

Nothing stopped the dollars. Documenting the broken citation lowered the
coverage statistic and left the figure standing -- COMT alone contributed
roughly $94.5m and 3,235 QALYs to the cohort totals. The refusal existed
and did not reach the money.

These entries are NOT deleted. The genotypes are real and the curated
figures stay visible beside them; they simply carry nothing, like every
other refused row.
"""
from __future__ import annotations

import pandas as pd
import pytest

from econ.health_economics import (NEUROCHEMISTRY_ECONOMICS,
                                   WELLNESS_ECONOMICS,
                                   _src_declares_genre_mismatch,
                                   analyze_health_economics)
from econ.pathway import NOT_PRICED_BASES, economic_refusal

#: The three the repository documents. Kept here so adding a fourth
#: without wiring it is visible.
DECLARED_MISMATCHES = [
    (NEUROCHEMISTRY_ECONOMICS, "COMT"),
    (NEUROCHEMISTRY_ECONOMICS, "OPRM1"),
    (WELLNESS_ECONOMICS, "Nutrition"),
]


@pytest.mark.parametrize("table,key", DECLARED_MISMATCHES,
                         ids=[k for _t, k in DECLARED_MISMATCHES])
def test_the_entry_still_declares_its_mismatch(table, key) -> None:
    """If an entry is re-sourced, this fails and the refusal should be
    reconsidered rather than left running on a stale premise."""
    assert _src_declares_genre_mismatch({"src": table[key]["src"]})


@pytest.mark.parametrize("src,expected", [
    ("SOURCE-GENRE MISMATCH. CPIC makes no COMT recommendation", True),
    ("MISATTRIBUTED + SOURCE-GENRE MISMATCH. Kranzler 2013", True),
    ("source-genre mismatch, lowercase", True),
    ("Healy et al. (2008) Lancet Neurol", False),
    ("", False),
])
def test_the_detector_reads_the_declaration(src, expected) -> None:
    assert _src_declares_genre_mismatch({"src": src}) is expected


def test_a_finding_with_no_src_is_not_refused() -> None:
    """Absence of a declaration is not a declaration."""
    assert _src_declares_genre_mismatch({}) is False


def test_the_basis_is_registered_as_not_priced() -> None:
    assert "source-genre-mismatch" in NOT_PRICED_BASES
    reason = economic_refusal({"registry_basis": "source-genre-mismatch"})
    assert reason and "does not estimate the quantity" in reason


# ── end to end ──────────────────────────────────────────────────────────

def _comt_run():
    return analyze_health_economics(
        findings={}, snps_df=pd.DataFrame(),
        neurochemistry_result={"available": True, "findings": [
            {"gene": "COMT", "name": "Val158Met", "genotype": "AA",
             "phenotype": "worrier", "impact": "informative"}]})


def _comt_rows(result):
    return [f for f in (result.get("findings_with_economics") or [])
            if "COMT" in str(f.get("finding", ""))]


def test_the_mismatch_row_carries_no_money() -> None:
    rows = _comt_rows(_comt_run())
    assert rows, "the COMT row vanished; it should be visible and unpriced"
    row = rows[0]
    assert row["registry_basis"] == "source-genre-mismatch"
    assert row["outcome_value"] is None      # withheld, not zero
    assert row["qaly_gain"] is None


def test_the_mismatch_row_is_still_reported() -> None:
    """Refused, not erased. The genotype is real."""
    row = _comt_rows(_comt_run())[0]
    assert row.get("finding")
    assert economic_refusal(row), "a refused row must state why"


def test_the_curated_figure_is_preserved_for_display() -> None:
    """The correction is visible rather than banked."""
    row = _comt_rows(_comt_run())[0]
    assert row["curated_outcome_value"] == NEUROCHEMISTRY_ECONOMICS["COMT"]["outcome_value"]
    assert row["curated_qaly_gain"] == NEUROCHEMISTRY_ECONOMICS["COMT"]["qaly_gain"]


def test_the_source_reaches_the_record() -> None:
    """The gate depends on it. `src` lived only in the table, so nothing
    downstream could act on a citation that disqualifies itself."""
    row = _comt_rows(_comt_run())[0]
    assert "src" in row and row["src"]
