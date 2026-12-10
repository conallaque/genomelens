# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The ROH section shows the long-run F_ROH its context sentence reads, the corrected F_ROH when chromosomes were skipped, and the runs that overlap a disease gene in an open table
(hidden values HV-26 and HV-37; the project's ruling of 2026-11-29). SYNTHETIC results only.
"""
from __future__ import annotations

import re

from report.pages.roh import build_roh_html


def _text(html: str) -> str:
    return re.sub(r"\s+", " ", re.sub(r"<[^>]+>", " ", html))


def _result(**over) -> dict:
    runs = [{"chrom": "11", "start_bp": 5_000_000, "end_bp": 14_500_000, "length_mb": 9.5, "n_snps": 900, "disease_genes": [{"gene": "HBB", "condition": "beta thalassemia"}]},
            {"chrom": "2", "start_bp": 1_000_000, "end_bp": 3_000_000, "length_mb": 2.0, "n_snps": 200}]
    r = {"available": True, "n_runs": 2, "total_roh_mb": 11.5, "f_roh": 0.0040, "n_short": 0, "n_medium": 1, "n_long": 1, "f_roh_long": 0.0033, "long_roh_mb": 9.5,
         "scanned_autosomal_mb": 2875.0, "denominator_complete": True, "skipped_variant_only": [], "runs": runs, "context_tier": "typical", "population_context": "Typical."}
    r.update(over)
    return r


def test_the_long_run_f_roh_is_a_tile_beside_the_total():
    text = _text(build_roh_html(_result()))
    assert "0.0033" in text and "Long runs (8 Mb and over): 9.5 Mb" in text


def test_when_chromosomes_were_skipped_the_f_roh_over_the_scanned_length_is_printed_labeled():
    text = _text(build_roh_html(_result(scanned_autosomal_mb=1830.0, denominator_complete=False, skipped_variant_only=["7", "9"])))
    assert f"F_ROH over the 1,830 Mb that were scanned: {11.5 / 1830:.4f}" in text and "chromosomes 7, 9 were not scanned" in text
    assert "Calculated from published data" in text and "understates it" in text
    assert "that were scanned" not in _text(build_roh_html(_result())), "nothing to correct when every chromosome was scanned"


def test_the_runs_that_overlap_a_disease_gene_are_in_an_open_table_before_the_fold():
    html = build_roh_html(_result())
    before_fold = html.split('<details class="roh-table')[0]
    assert "Runs that overlap a disease-relevant gene" in before_fold and "HBB (beta thalassemia)" in _text(before_fold)
    assert "chr2" not in before_fold.split("Runs that overlap")[1], "only the annotated runs are lifted out"
