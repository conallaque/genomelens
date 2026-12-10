# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""G3 H-24 / L9: a carrier row carries what the reads say about its own position (2026-12-03). PUBLIC GENOME HG00096 reproduction.

The page printed HFE H63D (called CG) in the carrier table and, in a separate block, "24 of 51 usable reads carry the alternate allele G"; HLA-DQA1 DQ2.5 printed as a carrier while the block said "6.0x usable depth,
below the 10x floor, not assessed". Two voices about one position. Each row now says its call AND the reads' statement about it.
"""
from __future__ import annotations

from report.pages.carrier import _evidence_cell
from risk.carrier import attach_read_basis

CC = {"positions": {
    "rs1799945": {"state": "alternate_observed", "reason": "24 of 51 usable reads carry the alternate allele G: the reads show the variant, whatever the callset says"},
    "rs2187668": {"state": "not_assessable", "reason": "6.0x usable depth, below the 10x floor"}}}


def test_rows_in_every_bucket_get_their_own_reads_statement():
    res = {"carriers": [{"rsid": "rs1799945"}, {"rsid": "rs2187668"}], "unresolved": [{"rsid": "rs2187668"}], "n_x": 3, "carrier_state": "x"}
    assert attach_read_basis(res, CC) == 3
    assert res["carriers"][0]["read_basis"].startswith("Reads: alternate allele seen in the reads: 24 of 51")
    assert res["carriers"][1]["read_basis"] == "Reads: not assessable from the reads: 6.0x usable depth, below the 10x floor"


def test_the_evidence_cell_prints_it_beside_the_call():
    c = {"rsid": "rs1799945", "evidence_state": "positive", "depth": 51, "read_basis": "Reads: alternate allele seen in the reads: 24 of 51 usable reads"}
    cell = _evidence_cell(c)
    assert "Variant detected" in cell and 'class="ev-reads"' in cell and "24 of 51" in cell


def test_a_row_the_reads_did_not_cover_is_left_alone():
    res = {"carriers": [{"rsid": "rsZ"}]}
    assert attach_read_basis(res, CC) == 0 and "read_basis" not in res["carriers"][0]
