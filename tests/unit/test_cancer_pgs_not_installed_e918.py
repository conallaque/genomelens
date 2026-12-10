# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""A cancer polygenic score whose scoring file is not installed says so in words, and never prints a score, a tier or a zero (ledger E-918, 2026-12-06). SYNTHETIC: an empty store, an empty genome."""
from __future__ import annotations

import pandas as pd
import pytest

from report.pages.polygenic import build_expanded_pgs_html
from risk import pgs_catalog
from risk.pgs_cancers import CANCER_CONDITIONS

pytest.importorskip("pandas")


def _frame():
    return pd.DataFrame({"genotype": []}, index=pd.Index([], name="rsid"))


def test_every_cancer_panel_with_its_file_absent_reads_not_scored_with_the_file_named(tmp_path, monkeypatch):
    monkeypatch.setattr(pgs_catalog, "PGS_DIR", tmp_path)                       # the store exists and holds no scoring file
    got = pgs_catalog.analyze_expanded_pgs(_frame())
    for slug in CANCER_CONDITIONS:
        res = got["panels"][slug]["result"]
        assert res["status"] == "not_downloaded", slug
        assert res["reason"].startswith("Not scored: the scoring file ") and got["panels"][slug]["pgs_id"] in res["reason"] and "setup.py --pgs" in res["reason"], slug
        assert not {"percentile", "tier", "z_score", "raw_score"} & set(res), slug      # no number of any kind


def test_the_page_prints_the_reason_on_a_withheld_card_with_no_tier(tmp_path, monkeypatch):
    monkeypatch.setattr(pgs_catalog, "PGS_DIR", tmp_path)
    html = build_expanded_pgs_html(pgs_catalog.analyze_expanded_pgs(_frame()))
    assert html.count("prs-card-na") >= len(CANCER_CONDITIONS) and "Not scored: the scoring file " in html
    assert 'class="prs-tier' not in html


def test_an_absent_store_says_not_scored_too(tmp_path, monkeypatch):
    monkeypatch.setattr(pgs_catalog, "PGS_DIR", tmp_path / "missing")
    got = pgs_catalog.analyze_expanded_pgs(_frame())
    assert got["available"] is False and got["reason"].startswith("Not scored: the PGS scoring files are not installed")
    assert "Not scored" in build_expanded_pgs_html(got)
