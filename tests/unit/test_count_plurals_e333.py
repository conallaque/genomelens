# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""E-333 (R8-12): the PheWAS category headers and the MR cards say "1 trait" and "1 SNP scored", not "1 traits" and "1 SNPs scored".

Rendered from the producers' own output on the committed synthetic chip (not a person), whose PheWAS has one-trait categories and whose MR
cards score one SNP, and from the same output with the counts set to 0, 2 and many."""
from __future__ import annotations

import contextlib
import copy
import io
import re
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[2]


@pytest.fixture(scope="module")
def chip():
    with contextlib.redirect_stdout(io.StringIO()):
        from pipeline.common import parse_dna_file
        from risk.mendelian_randomization import analyze_mr
        from risk.phewas import analyze_phewas
        df = parse_dna_file(str(ROOT / "data" / "test_genome.txt"))
        return analyze_phewas(df), analyze_mr(df)


def _counts(html, cls):
    return re.findall(rf'<span class="{cls}">(\d+) ([^<]+)</span>', html)


def _right(n, one, many):
    return one if int(n) == 1 else many


def test_each_phewas_category_count_agrees_with_its_number(chip):
    from report.pages.polygenic import build_phewas_html
    got = _counts(build_phewas_html(chip[0]), "phewas-cat-count")
    assert got and any(n == "1" for n, _ in got), "the synthetic chip has a one-trait category"
    assert all(w == _right(n, "trait", "traits") for n, w in got), got


def test_each_mr_card_count_agrees_with_its_number(chip):
    from report.pages.polygenic import build_mr_html
    mr = copy.deepcopy(chip[1])
    ok = [f for f in mr["findings"] if f.get("status") == "ok"]
    assert ok, "the synthetic chip has scored MR cards"
    for f, n in zip(ok, (0, 1, 2, 17) * len(ok), strict=False):
        f["n_used"] = n
    got = re.findall(r'<span class="mr-coverage">(\d+) ([^<]+)</span>', build_mr_html(mr))
    assert {n for n, _ in got} >= {"1"} and all(w == _right(n, "SNP scored", "SNPs scored") for n, w in got), got
