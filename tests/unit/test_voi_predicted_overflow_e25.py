# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""E-25: the summary row of predicted-damaging variants says where each one went, so its counts add up."""
from econ.voi.value_of_information import _PREDICTED_REPORT_CAP, _PREDICTED_VARIANT_CAP, _log_predicted_overflow


def test_the_overflow_row_accounts_for_every_variant():
    rows: list = []
    total, unanchored = 42, 12
    _log_predicted_overflow(rows, total, unanchored)
    (row,) = rows
    extra, summarised = total - _PREDICTED_VARIANT_CAP, unanchored - _PREDICTED_REPORT_CAP
    assert row["label"].startswith(f"{extra + summarised} further") and f"{extra} lie past the cap of {_PREDICTED_VARIANT_CAP}" in row["reason"]
    assert f"{summarised} were examined and not named" in row["reason"] and f"{total} in all are accounted for" in row["reason"]
    assert "The cap is a method choice" in row["reason"] and "swamping" in row["reason"]
