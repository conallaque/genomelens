# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""UNREACHABLE_FLAT_TABLES_WITHOUT_A_PRODUCER_GUARD, the PheWAS half (2026-10-21).

`PHEWAS_CATEGORY_ECONOMICS` is eight flat per-category constants ($15,000 to
$50,000 and 0.30 to 0.80 QALY). No production result reaches it, because three
tier vocabularies are disjoint: the analyzer emits "High marker score", its own
headline filter wants "Very high", and the economics producer wants "Very
High" / "High". The refusal is installed at the producer before any tier fix
aligns them. Synthetic inputs only.
"""
from __future__ import annotations

import pandas as pd
import pytest

import econ.health_economics as he
from econ.pathway import economic_refusal
from econ.qualified_surface import collect
from risk import phewas

ECON_TIERS = {"Very High", "Very Low", "High", "Low"}   # `_phewas_findings`
HEADLINE_TIERS = set(phewas.HEADLINE_TIERS)              # `analyze_phewas`, aligned with what it emits since HV-55


def _every_emitted_tier(monkeypatch) -> set[str]:
    tiers = set()
    for dose in (0, 1, 2):
        monkeypatch.setattr(phewas, "_dose", lambda df, rsid, allele, d=dose: d)
        r = phewas.analyze_phewas(pd.DataFrame(), sex=None)
        tiers |= {t["result"]["tier"] for t in r["traits"].values()
                  if t["result"].get("status") == "ok"}
    return tiers


def test_the_three_tier_vocabularies_are_disjoint(monkeypatch):
    emitted = _every_emitted_tier(monkeypatch)
    assert emitted, "the panel scored nothing; the check would be vacuous"
    assert emitted >= HEADLINE_TIERS, "the headline lists tiers the analyzer emits (HV-55)"
    assert not emitted & ECON_TIERS
    assert not HEADLINE_TIERS & ECON_TIERS


def test_no_analyzer_output_reaches_the_economics_rows(monkeypatch):
    monkeypatch.setattr(phewas, "_dose", lambda df, rsid, allele: 2)
    r = phewas.analyze_phewas(pd.DataFrame(), sex=None)
    assert r["headline"], "the extreme marker scores reach the section headline (HV-55)"
    assert he._phewas_findings(r) == [], "and still no economics row: the producer's guard reads other tier words"


HEADLINE = {"headline": [{"category": "Lipids", "trait": "LDL cholesterol",
                          "tier": "High", "percentile": 99,
                          "predicted_value": 150, "unit": "mg/dL"}]}


def _econ():
    return he.analyze_health_economics({}, None, phewas_result=HEADLINE)


def test_a_row_that_does_arrive_is_refused_with_its_figure_kept():
    (row,) = [f for f in _econ()["findings_with_economics"]
              if f["category"] == "PheWAS Biomarker"]
    assert economic_refusal(row) == he._PHEWAS_NOT_VALUED
    assert row["outcome_value"] in (None, 0) and row["qaly_gain"] in (None, 0.0)   # refused: no counted value (None since the zero-rows repair)
    assert row["curated_outcome_value"] == he.PHEWAS_CATEGORY_ECONOMICS[
        "Lipids"]["outcome_value"]


def test_the_ledger_and_the_cohort_decline_it():
    econ = _econ()
    offsets = [r for r in collect(economics_result=econ).results
               if r.quantity in ("EXPECTED_COST_OFFSET", "NPV_BENEFIT_MINUS_SPEND")
               and "extreme-tier lipid" in str(r.source_finding).lower()]
    assert offsets and all(r.value is None for r in offsets)
    p = he.scale_to_payer(econ, 100_000)
    assert (p.get("total_cost_averted") or 0) == 0


def test_plant_the_guard_is_not_vacuous(monkeypatch):
    """Without the refusal the same row publishes its flat constant."""
    monkeypatch.setattr(he, "_PHEWAS_NOT_VALUED", "")
    (row,) = [f for f in _econ()["findings_with_economics"]
              if f["category"] == "PheWAS Biomarker"]
    assert not economic_refusal(row)
    assert row["outcome_value"] > 0 and row["qaly_gain"] > 0


def test_the_section_prints_the_extremes_labeled_and_says_how_many_more_there_are(monkeypatch):
    """HV-55: the extremes list fills and is labeled by provenance; past 15 it says how many more there are instead of dropping them silently."""
    from report.pages.polygenic import build_phewas_html
    monkeypatch.setattr(phewas, "_dose", lambda df, rsid, allele: 2)
    r = phewas.analyze_phewas(pd.DataFrame(), sex=None)
    html = build_phewas_html(r)
    assert "Notable marker-score extremes" in html and "Calculated from published data" in html
    if len(r["headline"]) > 15:
        assert f"and {len(r['headline']) - 15} more" in html
