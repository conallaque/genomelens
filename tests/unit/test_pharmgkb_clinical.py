# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""ClinPGx/PharmGKB clinical-variant annotation module.

THE DATASET IS LICENCE-GATED. ClinPGx is CC BY-SA 4.0 with a publisher
clause on top -- "Under no circumstances can PharmGKB data be sold for
other's private or commercial use" -- so a commercial build refuses to read
it and returns LICENSE_DISABLED. That is the DEFAULT, because the safe
answer to "may we ship this?" when nobody has checked is no.

The functional tests below therefore run under a research build. They are
not weakened: they assert the same behavior they always did, in the build
where the behavior is lawful. The gate itself is asserted separately, so
removing it fails a test rather than quietly re-enabling a restricted asset.
"""

import importlib
import os

import pandas as pd
import pytest

from pgx import pharmgkb as pg


@pytest.fixture
def research_build(monkeypatch):
    """Run the module as a non-commercial build, where the asset is usable."""
    monkeypatch.setenv("GENOMELENS_BUILD", "research")
    importlib.reload(pg)
    yield pg
    monkeypatch.delenv("GENOMELENS_BUILD", raising=False)
    importlib.reload(pg)


# ── the licence gate ──────────────────────────────────────────────────────

def test_a_commercial_build_refuses_the_dataset(monkeypatch):
    """The default. LICENSE_DISABLED is a typed reason code, not prose."""
    monkeypatch.setenv("GENOMELENS_BUILD", "commercial")
    importlib.reload(pg)
    df = pd.DataFrame({"genotype": ["AG"]}, index=["rs1801133"])
    res = pg.analyze_pharmgkb_clinical(df)
    assert res["available"] is False
    assert res["reason_code"] == "LICENSE_DISABLED"
    assert res["disposition"] == "DO_NOT_BUNDLE"


def test_the_gate_defaults_closed_when_the_build_is_unspecified(monkeypatch):
    """An unset variable must not be read as permission."""
    monkeypatch.delenv("GENOMELENS_BUILD", raising=False)
    importlib.reload(pg)
    df = pd.DataFrame({"genotype": ["AG"]}, index=["rs1801133"])
    assert pg.analyze_pharmgkb_clinical(df)["reason_code"] == "LICENSE_DISABLED"


def test_a_missing_dataset_is_distinguishable_from_a_licence_refusal(
        research_build, monkeypatch):
    """Two different failures that both produce no annotations. Merging them
    would hide whichever one is actually happening."""
    monkeypatch.setattr(research_build, "_TSV_CACHE", None)
    monkeypatch.setattr(research_build, "_TSV_PATH",
                        research_build._TSV_PATH.with_name("__absent__.tsv"))
    df = pd.DataFrame({"genotype": ["AG"]}, index=["rs1801133"])
    res = research_build.analyze_pharmgkb_clinical(df)
    assert res["available"] is False
    assert res["reason_code"] == "MISSING_DATASET"


def test_no_data_returns_unavailable():
    assert pg.analyze_pharmgkb_clinical(None)["available"] is False


def test_only_clean_rsids_parsed(research_build):
    pg = research_build
    # star alleles / HGVS variants must be excluded (handled by pgx.py)
    import re
    for row in pg._load_table():
        assert re.fullmatch(r"rs\d+", row["rsid"]), row["rsid"]
        assert row["gene"], "empty-gene rows must be dropped"


def test_typed_variant_is_reported_and_tiered(research_build):
    pg = research_build
    tbl = pg._load_table()
    assert tbl, "clinicalVariants.tsv should be present"
    rsids = list(dict.fromkeys(t["rsid"] for t in tbl))[:200]
    df = pd.DataFrame({"genotype": ["AG"] * len(rsids)}, index=rsids)
    res = pg.analyze_pharmgkb_clinical(df)
    assert res["available"]
    assert res["n_typed_variants"] == res["n_high"] + res["n_low"]
    # every high entry's best level is a strong tier; low entries are 3/4
    for e in res["high"]:
        assert e["best_level"] in ("1A", "1B", "2A", "2B")
    for e in res["low"]:
        assert e["best_level"] in ("3", "4")
    # each entry carries a genotype and at least one annotation
    for e in res["high"] + res["low"]:
        assert e["genotype"] and e["annotations"]


def test_untyped_rsids_excluded(research_build):
    pg = research_build
    df = pd.DataFrame({"genotype": ["AA"]}, index=["rs_not_in_table_999999"])
    res = pg.analyze_pharmgkb_clinical(df)
    assert res["available"]
    assert res["n_typed_variants"] == 0
