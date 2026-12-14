# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Part A: the context line under a homozygous pathogenic finding inside a long run of homozygosity (`report/roh_context.py`).

SYNTHETIC TEST FIXTURE -- NOT A REAL PERSON. A made-up finding and made-up runs; the evidence packs are stubbed, never installed.
"""
from __future__ import annotations

import copy

from report import roh_context as RC
from report.pages.clinical import build_clinical_variants_html
from risk.roh import summarize_runs

FINDING = {"chrom": "7", "pos": 117_500_000, "ref": "C", "alt": "T", "gene": "GENEA", "condition": "x", "significance": "Pathogenic", "stars": 2, "vc": "snv",
           "zygosity": "homozygous", "is_vus": False, "interpretation": "i", "inheritance": "AR"}


def _roh(length_mb: float = 14.2, chrom: str = "7"):
    start = 110_000_000
    run = {"chrom": chrom, "start_bp": start, "end_bp": start + int(length_mb * 1e6), "length_mb": length_mb, "n_snps": 900}
    return summarize_runs([run], 2881.0, "t", {}, [])


def _packs(monkeypatch, g2p=None, gencc=None):
    g2p = [{"disease": "d", "confidence": "definitive", **r} for r in g2p] if g2p is not None else None
    gencc = [{"disease": "d", "classifications": [{"classification": "Definitive", "submitters": ["s"]}], **r} for r in gencc] if gencc is not None else None
    monkeypatch.setattr(RC.EP, "installed", lambda p: (p == "g2p" and g2p is not None) or (p == "gencc" and gencc is not None))
    monkeypatch.setattr(RC.EP, "g2p_for", lambda g: g2p or [])
    monkeypatch.setattr(RC.EP, "gencc_for", lambda g: gencc or [])


def test_positive_control_line_with_length(monkeypatch):
    _packs(monkeypatch, g2p=[{"allelic_requirement": "biallelic_autosomal"}], gencc=[{"moi": ["Autosomal recessive"]}])
    out = RC.homozygous_in_roh_html(FINDING, _roh())
    assert "Both copies are affected at this position" in out and "14.2 Mb" in out and "one shared ancestor" in out
    assert "Gene2Phenotype and GenCC" in out and "does not change this finding" in out


def test_one_pack_is_enough(monkeypatch):
    _packs(monkeypatch, gencc=[{"moi": ["Autosomal recessive"]}])
    assert "GenCC list" in RC.homozygous_in_roh_html(FINDING, _roh())


def test_packs_not_installed_shows_nothing(monkeypatch):
    _packs(monkeypatch)
    assert RC.homozygous_in_roh_html(FINDING, _roh()) == ""


def test_negatives(monkeypatch):
    _packs(monkeypatch, g2p=[{"allelic_requirement": "biallelic_autosomal"}])
    het = dict(FINDING, zygosity="heterozygous")
    assert RC.homozygous_in_roh_html(het, _roh()) == ""
    assert RC.homozygous_in_roh_html(dict(FINDING, is_vus=True), _roh()) == ""
    assert RC.homozygous_in_roh_html(FINDING, _roh(length_mb=5.0)) == ""            # not a long run
    assert RC.homozygous_in_roh_html(FINDING, _roh(chrom="8")) == ""                # elsewhere
    assert RC.homozygous_in_roh_html(dict(FINDING, chrom="X"), _roh()) == ""
    assert RC.homozygous_in_roh_html(FINDING, None) == ""
    assert RC.homozygous_in_roh_html(FINDING, summarize_runs([], 2881.0, "t", {}, []) | {"context_tier": "unavailable"}) == ""     # ROH not assessed
    _packs(monkeypatch, g2p=[{"allelic_requirement": "biallelic_autosomal"}, {"allelic_requirement": "monoallelic_autosomal"}])
    assert RC.homozygous_in_roh_html(FINDING, _roh()) == ""                         # a gene with a dominant entry too is left alone


def _cv():
    return {"available": True, "n_plp": 1, "n_actionable": 0, "n_carrier": 0, "n_affected": 1, "n_scanned": 10, "buckets": {"affected": [dict(FINDING)]},
            "negative_disclaimer": "n", "disclaimer": "d", "assay_scope": "UNKNOWN", "assay_scope_note": ""}


def test_page_unchanged_without_roh_or_without_packs(monkeypatch):
    def page(roh):
        return build_clinical_variants_html(copy.deepcopy(_cv()), roh)
    _packs(monkeypatch)                                                              # no pack installed
    base = page(None)
    assert build_clinical_variants_html(copy.deepcopy(_cv())) == base and page(_roh()) == base      # runs present, no pack installed
    _packs(monkeypatch, g2p=[{"allelic_requirement": "biallelic_autosomal"}])
    base_packs = page(None)
    assert page(summarize_runs([], 2881.0, "t", {}, [])) == base_packs               # packs present, no ROH segment
    line = RC.homozygous_in_roh_html(FINDING, _roh())
    assert line and page(_roh()).replace(line, "") == base_packs                     # the one line is the whole difference
