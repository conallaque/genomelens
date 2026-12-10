# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""External review, 2026-11-24 (Lane E, P0-2): a dollar zero is printed only when it is a measured or modeled zero.

The modeled total's evidence-supported value is the sum of the rows whose every material input is sourced. With no such row the sum
is empty, and the hero tile, the modeled-total card, the figure at the higher threshold, the uncertainty line and each sex branch
printed it as "$0" under "Every material input sourced": the same page then said, elsewhere, "not $0" of what was not valued. In the
public cohort (run at 302d0acbd1) 3 of 30 genomes had no evidence-supported row at all. Now the payload records how many rows the
total rests on and, when it is exactly zero, what kind of zero it is (`coverage.evidence_zero_kind`, the `ZeroKind` vocabulary of
`econ/lifecourse/status.py`), and every page that prints the figure says which: "none supported" for the sum of no row, "$0" with
"a measured zero" for rows valued at zero by a trial's null result or a guideline's no change in care.

Each test fails on the code at batch 1 (0f5603ad). Synthetic inputs only: one hand-made PGx phenotype per scenario."""
from __future__ import annotations

import pytest
from _zero_kinds_e2 import (
    MEASURED_NULL,
    NO_CHANGE,
    NONE_SUPPORTED,
    POSITIVE,
    mt_of,
    sex_unresolved_mt,
)

from econ import modeled_total as MT
from econ.lifecourse.status import ZeroKind


# ── the payload ────────────────────────────────────────────────────────────────────────────────────────────────────────────
def test_the_sum_of_no_row_is_recorded_as_not_established_never_as_a_zero_figure():
    mt = mt_of(NONE_SUPPORTED)
    assert mt["available"] and mt["evidence_supported_value"] == 0.0
    assert mt["coverage"]["n_evidence_rows"] == 0
    assert mt["coverage"]["evidence_zero_kind"] == ZeroKind.INSUFFICIENT_EVIDENCE.value


@pytest.mark.parametrize("scenario, kind", [(MEASURED_NULL, ZeroKind.TRUE_MODELED_ZERO), (NO_CHANGE, ZeroKind.NO_CHANGE_IN_CARE)])
def test_rows_valued_at_zero_by_a_trial_or_a_guideline_are_a_measured_zero(scenario, kind):
    mt = mt_of(scenario)
    assert mt["evidence_supported_value"] == 0.0 and mt["coverage"]["n_evidence_rows"] >= 1
    assert mt["coverage"]["evidence_zero_kind"] == kind.value


def test_a_positive_evidence_supported_value_has_no_zero_kind():
    mt = mt_of(POSITIVE)
    assert mt["evidence_supported_value"] > 0 and mt["coverage"]["evidence_zero_kind"] is None


def test_a_total_that_is_not_summed_is_not_a_zero_either():
    assert MT.evidence_zero_kind(None, []) is None and MT.evidence_zero_kind(12.5, [{"status": "x"}]) is None
    assert MT.evidence_zero_kind(0.0, []) == ZeroKind.INSUFFICIENT_EVIDENCE.value


def test_each_sex_branch_carries_its_own_zero_kind():
    mt = sex_unresolved_mt()
    assert set(mt["sex_branches"]) == {"SEX_KNOWN_FEMALE", "SEX_KNOWN_MALE"}
    for br in mt["sex_branches"].values():
        assert br["evidence_supported_value"] == 0.0 and br["evidence_zero_kind"] == ZeroKind.INSUFFICIENT_EVIDENCE.value
