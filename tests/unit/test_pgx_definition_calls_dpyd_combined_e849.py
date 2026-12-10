# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""DPYD: one chromosome can carry several single-variant alleles, so a genome with three or more variants still gets its pairs listed (ledger E-849, 2026-12-05). SYNTHETIC gVCFs; no real person.

CPIC defines every DPYD allele as ONE variant (c.85T>C, c.1627A>G, c.496A>G ...). A genome that is homozygous for one and heterozygous for another, or heterozygous at three sites, fits no pair of
single alleles, so the card named nothing (Lane E, development set: c.85T>C beside c.1627A>G, c.1896T>C or c.496A>G in most of the misses). A chromosome may now be a combination "A + B" of alleles at
DIFFERENT positions. Phase stays unknown unless the genome's own reads settle it, so every split that fits is listed and none is chosen. The card's activity score, phenotype and every
recommendation string are untouched (DPYD stays name-only).
"""
from __future__ import annotations

import pytest

from pgx import core
from pgx import definition_calls as C

pytest.importorskip("pysam")

A9 = "c.85T>C (*9A)"
A5 = "c.1627A>G (*5)"
A496 = "c.496A>G"
A1024 = "c.1024G>A"


def _call(tmp_path, a, b):
    from tests.unit._pgx_definition_fixtures import synthetic_reader
    tag = "".join(ch for ch in f"D{a}{b}" if ch.isalnum())[:40]
    return C.call_gene("DPYD", None, synthetic_reader(tmp_path, "DPYD", a, b, tag))


def test_homozygous_c85_with_a_second_homozygous_and_a_het_is_named(tmp_path):
    got = _call(tmp_path, f"{A1024} + {A5} + {A9}", f"{A5} + {A9}")
    assert got["diplotype"] == f"{A1024} + {A5} + {A9}/{A5} + {A9}", got


def test_homozygous_c85_with_a_het_second_variant_is_named(tmp_path):
    got = _call(tmp_path, f"{A496} + {A9}", A9)
    assert got["diplotype"] == f"{A496} + {A9}/{A9}", got


def test_two_het_variants_list_both_splits_and_name_neither(tmp_path):
    got = _call(tmp_path, A9, A5)
    assert got["diplotype"] is None and len(got["pairs"]) == 2, got
    assert f"{A9}/{A5}" in got["pairs"] and f"Reference/{A5} + {A9}" in got["pairs"]


def test_three_het_variants_list_every_split(tmp_path):
    got = _call(tmp_path, f"{A9} + {A5}", A496)
    assert got["diplotype"] is None and len(got["pairs"]) == 4, got        # 2 ** (3 - 1) ways to put three unphased het variants on two chromosomes


def test_a_pair_that_already_fit_is_unchanged(tmp_path):
    assert _call(tmp_path, A9, A9)["diplotype"] == f"{A9}/{A9}"
    assert _call(tmp_path, "Reference", "Reference")["diplotype"] == "Reference/Reference"


def test_only_dpyd_combines_alleles():
    assert C.COMBINE_ALLELES == ("DPYD",)


def test_the_card_keeps_its_own_fields_for_a_combined_call(tmp_path):
    from core import evidence
    from tests.unit._pgx_definition_fixtures import synthetic_reader
    evidence.set_active_reader(synthetic_reader(tmp_path, "DPYD", f"{A496} + {A9}", A9, "cardd"))
    try:
        got = C.card_fields("DPYD", core._dpyd_gene_def(), {"phenotype": "kept", "phenotype_code": "NM"})
    finally:
        evidence.set_active_reader(None)
    assert set(got) == {"cpic_diplotype"}, got
