# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Every HLA row carries the same field types on every path (index audit follow-up, 2026-11-14).

SYNTHETIC INPUTS -- NOT A REAL PERSON. `chip_caveat` was a bool, a string or None depending on the path; `confidence`
for the same no-tag state was "unable" on one path and "none" on two; `frequency` and `clinical` were None on some
paths, so a card could print "None". A tag whose identity conflicts now carries its explanation in `identity_note`,
which the HLA card shows (it used to sit in `chip_caveat`, where only a generic caveat was shown).
"""
from __future__ import annotations

import pandas as pd
import pytest

from pgx import hla


def _check(rows):
    for r in rows:
        assert isinstance(r["chip_caveat"], bool), r
        assert isinstance(r.get("frequency", ""), str), r
        assert isinstance(r.get("clinical", []), list), r
        if r["status"] in ("no_tag_available", "untested"):
            assert r["confidence"] == "unable", r


def test_rows_from_an_empty_genome_are_consistent():
    empty = pd.DataFrame(columns=["genotype"])
    empty.index.name = "rsid"
    _check(hla.analyze_hla(empty)["alleles"] if "alleles" in hla.analyze_hla(empty) else
           hla.analyze_hla(empty)["results"])


def test_a_tag_identity_conflict_is_explained_and_shown(monkeypatch):
    import core.curated_identity as ci

    class _No:
        may_supply_a_dosage_basis = False

    monkeypatch.setattr(ci, "tag_verdict", lambda *_a, **_k: _No())
    empty = pd.DataFrame(columns=["genotype"])
    empty.index.name = "rsid"
    out = hla.analyze_hla(empty)
    rows = out.get("alleles") or out.get("results")
    _check(rows)
    conflicted = [r for r in rows if r.get("identity_refused")]
    assert conflicted and all("NOT a negative result" in r["identity_note"] for r in conflicted)
    from report.pages.wellness import build_hla_html
    html = build_hla_html(out)
    assert "not registered at that site" in html


@pytest.mark.parametrize("row", [{"allele": "HLA-B*57:01", "status": "negative", "dosage": 0}])
def test_direct_typing_sets_a_boolean_caveat(row):
    typed = hla.apply_direct_typing(row, {"allele": "HLA-B*57:01"},
                                    {"alleles": ["B*07:02", "B*08:01"], "source": "synthetic"})
    assert typed["chip_caveat"] is False
