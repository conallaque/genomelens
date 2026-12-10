# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""UNKEYED_WELLNESS_ROWS_IN_THE_CANONICAL_LEDGER (audit close-out 2026-10-21).

A wellness trait row has no gene, so the ledger's provisional key (which needs
one) never formed and every wellness row entered the canonical set with an
empty benefit id: three refused rows were one unkeyed bucket. The producer
declares the trait category as `condition`; the ledger now keys on it,
provisionally and counted. Synthetic inputs only.
"""
from __future__ import annotations

import pytest

import econ.health_economics as he
from econ.qualified_surface import collect, pgx_row_identity
from econ.result_qualification import ResultQualification as R

PREDICTIONS = [
    {"category": "Fitness", "trait": "Fitness", "result": "reduced response"},
    {"category": "Nutrition", "trait": "Vitamin D", "result": "reduced synthesis"},
    {"category": "Sleep", "trait": "Sleep", "result": "poor sleep efficiency"},
]


@pytest.fixture(scope="module")
def econ():
    return he.analyze_health_economics({}, None,
                                       wellness_result={"predictions": PREDICTIONS})


def _wellness(q):
    return [r for r in q.results
            if str(r.source_finding).split(" — ")[0] in ("Fitness", "Vitamin D", "Sleep")]


def test_every_wellness_row_carries_a_benefit_id(econ):
    q = collect(economics_result=econ)
    rows = _wellness(q)
    assert len(rows) == 6                      # offset + NPV for each of three
    assert all(r.benefit_id for r in rows), [r.benefit_id for r in rows]
    assert all(r.benefit_id.startswith("provisional:trait:wellness_trait:")
               for r in rows)


def test_the_three_categories_are_three_keys_not_one_bucket(econ):
    q = collect(economics_result=econ)
    ids = {r.benefit_id for r in _wellness(q)}
    assert ids == {"provisional:trait:wellness_trait:fitness",
                   "provisional:trait:wellness_trait:nutrition",
                   "provisional:trait:wellness_trait:sleep"}


def test_the_key_does_not_move_with_the_display_text():
    a = {"kind": "wellness_trait", "condition": "Nutrition", "gene": "",
         "finding": "Vitamin D Synthesis Efficiency - one wording"}
    b = dict(a, finding="a different wording entirely")
    assert pgx_row_identity(a)[0] == pgx_row_identity(b)[0]


def test_the_provisional_key_is_counted_and_asserts_no_identity(econ):
    q = collect(economics_result=econ)
    d = q.bucket()
    assert d["provisional_trait_keyed_count"] == 6
    assert d["provisional_gene_keyed_count"] == 0
    for r in _wellness(q):
        assert r.economic_identity is None             # nothing asserted
        assert r.qualification.status is R.REFUSED     # still refused
        assert r.value is None                          # still never booked
        assert not r.headline_eligible


def test_a_row_without_a_gene_or_a_trait_is_still_unkeyed():
    """The branch is scoped: another gene-less producer is not given a key it
    never declared."""
    assert pgx_row_identity({"kind": "detox", "gene": "", "condition": "x"})[0] == ""
    assert pgx_row_identity({"kind": "wellness_trait", "gene": ""})[0] == ""


def test_gene_keyed_rows_are_unchanged():
    assert pgx_row_identity({"kind": "neurochem", "gene": "BDNF"}) == (
        "provisional:gene:monogenic:bdnf", "monogenic")
