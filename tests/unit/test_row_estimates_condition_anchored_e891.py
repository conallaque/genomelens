# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""IRF6 cleft cost for a child carrying the genotype, and the plain no-figure rows for F11, EYA1 and HLA-DRB1 (E-891). SYNTHETIC ROWS ONLY."""
from __future__ import annotations

from core import provenance_labels as pl
from econ.totals import row_estimates as re_

WTP = 118_891.36
IRF6 = {"gene": "IRF6", "finding": "Cleft lip / palate"}


def _build(rows):
    return re_.build(pgx_unresolved=[], wtp=WTP, rows=rows)


def test_irf6_is_estimated_from_cited_risk_prevalence_and_cost():
    (e,) = _build([IRF6])
    assert e["kind"] == "irf6_cleft_child" and e["label"] == pl.ESTIMATED
    a = 0.18
    mean_rr = (1 - a) ** 2 + 2 * a * (1 - a) * 1.68 + a * a * 2.40
    assert e["value_usd"] == round(0.0017 * 1.68 / mean_rr * 101_000, 2)
    for cite in ("PMID 18836445", "PMID 19747722", "PMID 25046664", "Not in any total"):
        assert cite in e["basis"]
    assert "price year" in e["basis"] and "low confidence" in e["flag"]


def test_irf6_estimate_reaches_only_the_susceptibility_row():
    es = _build([IRF6])
    assert [x["estimate"] for x in re_.shown_for(IRF6, es, WTP)] == ["irf6_cleft_child"]
    vdw = {"gene": "IRF6", "finding": "IRF6 pathogenic (ClinVar, dominant risk)"}
    assert not [x for x in re_.shown_for(vdw, es, WTP) if x["estimate"] == "irf6_cleft_child"]


def test_unpriceable_genes_say_so_plainly_with_the_evidence_found():
    rows = [{"gene": g, "finding": f"{g} pathogenic (ClinVar, dominant risk)"} for g in ("F11", "EYA1", "HLA-DRB1")]
    es = _build(rows)
    assert [e["value_usd"] for e in es] == [None, None, None]
    for r in rows:
        (s,) = [x for x in re_.shown_for(r, es, WTP) if x["estimate"].startswith("no_figure_")]
        assert s["text"].startswith("No figure: no usable evidence") and s["flag"] == "no usable evidence found"
    assert "PMID 41009375" in es[0]["basis"] and "PMID 15146463" in es[1]["basis"]


def test_other_genes_are_untouched():
    assert _build([{"gene": "BRCA1", "finding": "BRCA1 pathogenic (ClinVar, dominant risk)"}]) == []
