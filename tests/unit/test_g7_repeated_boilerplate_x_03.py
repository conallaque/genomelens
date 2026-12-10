# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""RC7 G7 (X-03 / S-02): a sentence printed once per rare variant is printed once (2026-12-03). On the PDF of a public genome the predictor sentence "AlphaMissense estimates whether a missense substitution impairs protein function; it does
not establish that this variant causes disease in any person" appeared 421 times on 85 pages, once on every card of the novel-variants screen. It now stands once above the cards; each card keeps what is its own (a multi-base note, the
"Research tier, not clinically supported" label, its scores). The finding's `interpretation` field in the data is unchanged, byte for byte.
"""
from __future__ import annotations

from report.pages.clinical import build_novel_variants_html
from risk.novel_variants import B_RARE, STANDARD_INTERPRETATION


def _f(i, mnv=""):
    interp = STANDARD_INTERPRETATION + (" " + mnv if mnv else "")
    return {"gene": f"G{i}", "chrom": "1", "pos": 100 + i, "ref": "A", "alt": "G", "zygosity": "het", "predictor_strength": "moderate predictor signal", "frequency_basis": "gnomAD AF 1e-5",
            "interpretation": interp, "evidence": "AlphaMissense likely pathogenic (0.97)", "predictor_category": "likely_damaging", "gene_basis": "annotated"}


def _nv(findings):
    return {"available": True, "n_predicted_damaging": len(findings), "n_confirmed_rare": len(findings), "buckets": {B_RARE: findings}, "bucket_labels": {B_RARE: "Rare"},
            "predictors_used": [], "negative_disclaimer": "n", "disclaimer": "d", "n_uncertain": 0}


def test_the_predictor_sentence_is_printed_once_not_once_per_card():
    html = build_novel_variants_html(_nv([_f(i) for i in range(12)]))
    assert html.count("does not establish that this variant causes disease") == 1
    assert html.count("Research tier, not clinically supported") == 12, "each card keeps its own label"


def test_a_cards_own_note_is_kept():
    html = build_novel_variants_html(_nv([_f(1, "Adjacent carried SNVs may be one multi-base change.")]))
    assert "Adjacent carried SNVs may be one multi-base change." in html


def test_the_data_field_is_unchanged():
    f = _f(1)
    assert f["interpretation"] == STANDARD_INTERPRETATION
    assert STANDARD_INTERPRETATION.startswith("Computational prediction of protein damage only. AlphaMissense estimates whether a missense substitution impairs protein function;")


def test_no_internal_lane_or_ticket_label_prints_in_the_pgx_qualification_text():
    """N-04: "SPLIT AT THE BOOKING IDENTITY (lane B, B17)" was a developer's note printed in the report."""
    import inspect

    from econ.pathways.pgx import pgx_value_qualification as pvq
    src = inspect.getsource(pvq)
    assert "SPLIT AT THE BOOKING IDENTITY" not in src and "each decision has its own identity" in src
