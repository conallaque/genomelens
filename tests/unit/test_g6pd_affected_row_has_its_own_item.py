# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""RC2 strict: HG03372's 'G6PD Deficiency affected' row (a disease row, no drug named) carries its own labeled item, the same one the oxidant-drug row gets."""
from __future__ import annotations

import pytest

from core import provenance_labels as pl
from econ.totals import row_estimates as re_

AFFECTED = {"gene": "G6PD", "label": "G6PD Deficiency affected", "finding": "G6PD Deficiency affected"}
OXIDANT = {"gene": "G6PD", "finding": "G6PD deficiency", "drug": "OXIDATIVE DRUGS"}
UNRELATED = {"gene": "HFE", "label": "HFE modifier"}


@pytest.mark.parametrize("row", [AFFECTED, OXIDANT])
def test_both_g6pd_rows_get_a_labeled_flagged_item(row):
    est = re_.build(rows=[row], wtp=118_891.36, pgx_unresolved=[])
    g = [e for e in est if e["kind"] == "g6pd_oxidant_drugs"]
    assert len(g) == 1                                   # one figure per finding, never two
    shown = re_.shown_for(row, est)
    assert [s["estimate"] for s in shown] == ["g6pd_oxidant_drugs"]
    s = shown[0]
    assert s["label"] == pl.CALCULATED_FROM_PUBLISHED and s["flag"] and s["basis"] and s["value_usd"] == 0.0


def test_both_rows_in_one_genome_still_one_estimate():
    est = re_.build(rows=[AFFECTED, OXIDANT], wtp=118_891.36, pgx_unresolved=[])
    assert [e["kind"] for e in est].count("g6pd_oxidant_drugs") == 1


def test_an_unrelated_row_gets_no_g6pd_item():
    est = re_.build(rows=[UNRELATED], wtp=118_891.36, pgx_unresolved=[])
    assert not [e for e in est if e["kind"] == "g6pd_oxidant_drugs"]
    assert not [s for s in re_.shown_for(UNRELATED, est) if s["estimate"] == "g6pd_oxidant_drugs"]
