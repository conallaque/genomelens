# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""E15 (the neurodevelopment check's list of same-class sentences, 2026-11-25: `report/pages/pgx_compact.py:112` printed "not read: {drugs}", a fragment after a colon).

The compact pharmacogenomics table's finding and verdict cells are now whole clauses, with the drugs set in the sentence ("A", "A and B", "A, B and C") and a sentence of their own when a gene
lists no drug. These tests render each of the three kinds of row with 0, 1, 2 and 3 drugs (a change row names one drug each), read the sentences, and hold the committed chip's real table to the
same shape: no finding cell is a label, a colon and a list. Each fails on the code at E14. Synthetic inputs only."""
from __future__ import annotations

import contextlib
import html as htmllib
import io
import re
from pathlib import Path

import pytest

from report.pages.pgx_compact import _drug_phrase, build_pgx_compact_table_html

ROOT = Path(__file__).resolve().parents[2]
DRUGS = ["warfarin", "codeine", "clopidogrel"]


def _plain(cell: str) -> str:
    return " ".join(htmllib.unescape(re.sub(r"<[^>]+>", " ", cell)).split())


def _gene(phenotype: str, code: str, drugs: list[str], *, indeterminate: bool = False) -> dict:
    return {"gene": "ZZZ1", "phenotype": phenotype, "phenotype_code": code, "phenotype_class": "pheno-nm", "indeterminate": indeterminate,
            "activity_score": 2.0, "baseline_activity": 2.0, "callable_variants": 1, "total_variants": 1, "variant_calls": [],
            "drug_recs": [{"drug": d} for d in drugs], "confidence": "high", "cpic_guideline": "A made-up guideline"}


def _cells(html: str, cls: str) -> list[tuple[str, str]]:
    """(finding, verdict) of each row of a kind: the last three cells of a row are finding, verdict and grade."""
    out = []
    for row in re.findall(rf'<tr class="{cls}">(.*?)</tr>', html, re.S):
        tds = re.findall(r"<td[^>]*>(.*?)</td>", row, re.S)
        out.append((_plain(tds[-3]), _plain(tds[-2])))
    return out


def _none(n: int) -> list[tuple[str, str]]:
    pgx = {"actionable_findings": [], "per_gene": {"ZZZ1": _gene("Normal Metabolizer (NM)", "NM", DRUGS[:n])}}
    return _cells(build_pgx_compact_table_html(pgx), "pgx-ct-none")


def _unread(n: int) -> list[tuple[str, str]]:
    pgx = {"actionable_findings": [], "per_gene": {"ZZZ1": _gene("Indeterminate", "IND", DRUGS[:n], indeterminate=True)}}
    return _cells(build_pgx_compact_table_html(pgx), "pgx-ct-unread")


def _change(n: int) -> list[tuple[str, str]]:
    found = [{"gene": "ZZZ1", "drug": d, "recommendation": "Use an alternative.", "guideline": "CPIC"} for d in DRUGS[:n]]
    pgx = {"actionable_findings": found, "per_gene": {"ZZZ1": _gene("Poor Metabolizer (PM)", "PM", DRUGS[:n])}}
    return _cells(build_pgx_compact_table_html(pgx), "pgx-ct-change")


# ── the drug list in a sentence ──────────────────────────────────────────────────────────────────────────────────────────
@pytest.mark.parametrize("names, text", [([], ""), (["A"], "A"), (["A", "B"], "A and B"), (["A", "B", "C"], "A, B and C"), (["A", "B", "C", "D"], "A, B, C and D")])
def test_the_drugs_are_set_in_the_sentence(names, text):
    assert _drug_phrase(names) == text


def test_a_drug_name_is_escaped_in_the_sentence():
    pgx = {"actionable_findings": [], "per_gene": {"ZZZ1": _gene("Normal Metabolizer (NM)", "NM", ["A&B"])}}
    html = build_pgx_compact_table_html(pgx)
    assert "the guideline lists no change for A&amp;B" in html and "A&B" not in html


# ── each kind of row, with 0, 1, 2 and 3 drugs ───────────────────────────────────────────────────────────────────────────
NONE = {0: "the guideline names no drug for this gene", 1: "the guideline lists no change for warfarin",
        2: "the guideline lists no change for warfarin and codeine", 3: "the guideline lists no change for warfarin, codeine and clopidogrel"}
UNREAD = {0: "the gene was not read, and the guideline names no drug for it", 1: "the gene was not read, so the guideline cannot be applied to warfarin",
          2: "the gene was not read, so the guideline cannot be applied to warfarin and codeine",
          3: "the gene was not read, so the guideline cannot be applied to warfarin, codeine and clopidogrel"}


@pytest.mark.parametrize("n", [0, 1, 2, 3])
def test_a_row_for_a_gene_that_was_read_with_no_change_is_a_clause(n):
    (finding, verdict), = _none(n)
    assert finding == NONE[n] and verdict == "no action is listed for this phenotype"


@pytest.mark.parametrize("n", [0, 1, 2, 3])
def test_a_row_for_a_gene_that_was_not_read_is_a_clause(n):
    (finding, verdict), = _unread(n)
    assert finding == UNREAD[n] and verdict == "no recommendation applies because the gene's call is Indeterminate"


def test_a_row_with_a_recommendation_is_a_clause_for_each_drug():
    assert [f for f, _ in _change(1)] == ["the guideline has a recommendation for warfarin"]
    assert [f for f, _ in _change(2)] == ["the guideline has a recommendation for warfarin", "the guideline has a recommendation for codeine"]
    assert [v for _, v in _change(2)] == ["See the CPIC guideline for this drug and phenotype (cpicpgx.org)."] * 2, "the verdict is the pointer to the guideline (DRUG-HIDE-01)"


@pytest.mark.parametrize("kind, n", [("none", 0), ("none", 1), ("none", 2), ("none", 3), ("unread", 0), ("unread", 1), ("unread", 2), ("unread", 3), ("change", 1), ("change", 2)])
def test_no_cell_the_template_writes_is_a_label_a_colon_and_a_list(kind, n):
    for finding, verdict in {"none": _none, "unread": _unread, "change": _change}[kind](n):
        assert ":" not in finding and finding.startswith("the "), finding
        if kind != "change":
            assert ":" not in verdict, verdict


# ── the committed chip's real table ──────────────────────────────────────────────────────────────────────────────────────
@pytest.fixture(scope="module")
def chip_table() -> str:
    with contextlib.redirect_stdout(io.StringIO()):
        from pgx.core import analyze_pgx
        from pipeline.common import parse_dna_file
        pgx = analyze_pgx(parse_dna_file(str(ROOT / "data" / "test_genome.txt")))
    return build_pgx_compact_table_html(pgx)


def test_every_finding_cell_of_the_real_table_is_a_clause(chip_table):
    found = 0
    for cls in ("pgx-ct-change", "pgx-ct-none", "pgx-ct-unread"):
        for finding, verdict in _cells(chip_table, cls):
            found += 1
            assert ":" not in finding and finding.startswith("the "), finding
            if cls != "pgx-ct-change":
                assert ":" not in verdict, verdict
    # non-vacuity: the chip's table has rows of the two kinds it can have (its genes with no defining variant typed are not read; the rest carry a recommendation);
    # a gene read with no change listed is covered by the synthetic rows above
    assert found >= 4 and _cells(chip_table, "pgx-ct-unread") and _cells(chip_table, "pgx-ct-change")
