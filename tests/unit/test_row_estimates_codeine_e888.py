# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""A CYP2D6 intermediate metabolizer's codeine or tramadol row carries a cited zero in place of the curated placeholder (E-888). SYNTHETIC ROWS ONLY."""
from __future__ import annotations

from core import provenance_labels as pl
from econ.totals import projected_value as pv
from econ.totals import row_estimates as re_

WTP = 118_891.36


def _row(phenotype, drug="codeine / tramadol", gene="CYP2D6"):
    return {"gene": gene, "drug": drug, "phenotype": phenotype, "finding": f"{gene} {phenotype} ({drug})", "category": "Pharmacogenomics", "not_valued_reason": "x"}


def test_only_an_intermediate_cyp2d6_codeine_or_tramadol_row_gets_the_estimate():
    kw = dict(pgx_unresolved=[], wtp=WTP)
    (e,) = re_.build(**kw, rows=[_row("Intermediate Metabolizer")])
    assert e["kind"] == "codeine_tramadol_im" and e["value_usd"] == 0.0 and e["label"] == pl.CALCULATED_FROM_PUBLISHED
    for r in (_row("Poor Metabolizer"), _row("Ultrarapid Metabolizer"), _row("Normal Metabolizer"), _row("Intermediate Metabolizer", drug="amitriptyline"), _row("Intermediate Metabolizer", gene="CYP2C19")):
        assert "codeine_tramadol_im" not in [x["kind"] for x in re_.build(**kw, rows=[r])]


def test_the_zero_is_cited_flagged_and_follows_published_nulls():
    (e,) = re_.build(pgx_unresolved=[], wtp=WTP, rows=[_row("Intermediate Metabolizer")])
    for pmid in ("25989235", "33420349", "33935773", "38440181"):
        assert pmid in e["basis"]
    assert "Not in any total" in e["basis"] and "no intermediate-specific effect" in e["flag"] and e["text"].startswith("About zero")
    assert "poor and ultrarapid" in e["flag"]                          # a different decision, not valued here


def test_it_replaces_the_curated_placeholder_as_the_rows_one_figure():
    row = _row("Intermediate Metabolizer")
    est = re_.build(pgx_unresolved=[], wtp=WTP, rows=[row])
    e = pv.entry_for(row, {"row_estimates": est, "decisions": [], "testing_strategy": []})
    assert e["state"] == pv.PERSON_ESTIMATE and e["projected_value"] == 0.0 and "PMID 33420349" in e["source"]
    other = pv.entry_for(_row("Poor Metabolizer"), {"row_estimates": est, "decisions": [], "testing_strategy": []})
    assert other["state"] != pv.PERSON_ESTIMATE                         # a poor metabolizer's row keeps its own path
    assert re_.shown_for(row, est)[0]["estimate"] == "codeine_tramadol_im"
