# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Project decision 12-03, "Show the estimate": a CYP2D6 call that CPIC leaves Indeterminate because an allele has uncertain or unknown function shows a labeled Estimated activity-score range and the
expected phenotype at each end BESIDE the Indeterminate, on the gene card and on every CYP2D6 drug row. CPIC's own text and every recommendation line stay byte-identical.

PUBLIC TRUTH: NA18519 is *106/*29 (GeT-RM / Cyrius paper; tools/benchmark/validate_hard_genes.py). CPIC lists *106 as uncertain function (no activity value) and *29 as decreased function (0.5), so the
estimate is 0.5 (*106 no function) to 1.5 (*106 normal function). SYNTHETIC GENOME; the diplotype is the public sample's call.
"""
from __future__ import annotations

import html
import re
from pathlib import Path

import pytest

from core.cyp2d6_cyrius import Cyp2d6Call
from core.tier1 import parse_dna_file
from pgx.core import analyze_pgx
from report.pages.pgx import build_pgx_html

GENOME = str(Path(__file__).resolve().parents[2] / "data" / "test_genome.txt")


@pytest.fixture(scope="module")
def frame():
    return parse_dna_file(GENOME)


@pytest.fixture(scope="module")
def result(frame):
    return analyze_pgx(frame, cyp2d6_read_call=Cyp2d6Call("called", "*106/*29", "PASS"))


def test_the_gene_result_stays_indeterminate_and_carries_a_labeled_range(result):
    g = result["per_gene"]["CYP2D6"]
    assert g["phenotype_code"] == "IND" and g["activity_score"] is None and "*106" in g["phenotype"], "CPIC's own assignment is unchanged"
    assert g["expected_activity_label"] == "Estimated"
    assert g["expected_activity_range"] == {"low": 0.5, "high": 1.5}
    assert g["expected_phenotype_range"] == {"low": "Intermediate Metabolizer", "high": "Normal Metabolizer"}
    line = g["expected_activity_line"]
    assert "0.50" in line and "1.50" in line and "Intermediate Metabolizer" in line and "Normal Metabolizer" in line
    assert "allele function uncertain per CPIC; not CPIC's assignment" in line
    assert "CPIC" in g["expected_activity_source"] and "*106" in g["expected_activity_basis"]


def test_the_card_shows_the_estimate_beside_the_indeterminate(result):
    page = html.unescape(build_pgx_html(result))
    assert "Indeterminate" in page and "Estimated" in page
    assert page.count("not CPIC's assignment") >= 1


def test_every_cyp2d6_drug_row_shows_the_estimate_beside_cpics_indeterminate(result):
    page = html.unescape(build_pgx_html(result))
    rows = re.findall(r'<div class="db-drug-call">.*?</div>(?:<div class="db-drug-estimate">.*?</div>)?', page)
    cyp = [r for r in rows if "CYP2D6" in r and "*106" in r]
    assert cyp, "CYP2D6 drug rows exist"
    assert all('db-drug-estimate' in r and "Estimated" in r and "0.50" in r for r in cyp), [r[:200] for r in cyp if 'db-drug-estimate' not in r][:2]


def test_no_recommendation_line_changes(frame, result):
    base = analyze_pgx(frame)
    for gene, g in result["per_gene"].items():
        assert g["drug_recs"] == base["per_gene"][gene]["drug_recs"], gene


def test_a_determinate_call_gets_no_estimate(frame):
    g = analyze_pgx(frame, cyp2d6_read_call=Cyp2d6Call("called", "*1/*29", "PASS"))["per_gene"]["CYP2D6"]
    assert g["phenotype_code"] != "IND" and not g.get("expected_activity_range")
