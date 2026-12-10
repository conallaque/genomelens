# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""G3 D-A-518: the data-quality table's Y-DNA row counts the Y positions the walk actually read (2026-12-03). PUBLIC GENOME HG00096 reproduction.

The run resolved a Y haplogroup from 3,693 chrY rows back-filled at Y-tree positions (52 explicit calls, 3,641 reference blocks) while the coverage table said "Y-DNA 4.9%, 2 of 41": the panel asked for the 41
Y markers that carry an rsID and looked each up BY rsID, but the back-fill keys its rows by position ("Y:<pos>"), so every marker the file answered at its position read as "no coverage". A locus whose rsID
is absent now falls back to its own position's row.
"""
from __future__ import annotations

import pandas as pd

from core import assay
from core.panel_callability import _resolve_one
from core.panel_coverage import Resolution
from core.rsid_coordinates import lookup
from core.y_reference import y_key

RS = "rs2032595"      # Y marker M168


def _frame(rows):
    df = pd.DataFrame(rows).set_index("rsid")
    return assay.stamp(df, assay.WGS)


def test_a_marker_answered_by_a_reference_block_at_its_position_counts_as_called():
    p = lookup(RS).pos
    df = _frame([{"rsid": y_key(p), "chrom": "Y", "pos": p, "genotype": None, "alt_dosage": 0, "source": "wgs_refblock", "depth": 30, "block_span": f"{p - 5}-{p + 5}", "ref_base": lookup(RS).ref}])
    out = _resolve_one(df, RS)
    assert out.resolution in (Resolution.REFERENCE_BLOCK_HOM_REF, Resolution.EXPLICIT_HOM_REF), out


def test_a_marker_with_no_row_of_either_kind_stays_unanswered():
    df = _frame([{"rsid": "rs1", "chrom": "1", "pos": 5, "genotype": "AA", "source": "wgs"}])
    assert _resolve_one(df, RS).resolution not in (Resolution.REFERENCE_BLOCK_HOM_REF, Resolution.EXPLICIT_HOM_REF, Resolution.EXPLICIT_VARIANT)
