# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Read-backed phasing resolves allele pairs only inside one phase set (ledger E-834, 2026-12-04; PGX-EXCEED-PHARMCAT plan item 4). SYNTHETIC gVCFs; no real person.

TPMT *1/*3A (both changes on one copy) and *3B/*3C (one on each) give the same letters at the two defining sites. Unphased, both pairs are listed and none is named. The integrator's
conditions for phasing: only variants phased in the SAME phase set filter pairs; nothing is inferred across blocks or from unphased genotypes; no phase-set tag means pairs stay listed.
"""
from __future__ import annotations

import pytest

from pgx import definition_calls as C

pytest.importorskip("pysam")

S1, S2 = 18130687, 18138997           # TPMT *3C and *3B sites (both inside *3A)


def _phase(gt, ps=100, old="0/1"):
    old = f"GT:DP:GQ:AD\t{old}:30"
    return (old, f"GT:PS:DP:GQ:AD\t{gt}:{ps}:30") if ps is not None else (old, f"GT:DP:GQ:AD\t{gt}:30")


def _call(tmp_path, a, b, rewrite, name):
    from tests.unit._pgx_definition_fixtures import synthetic_reader
    return C.call_gene("TPMT", None, synthetic_reader(tmp_path, "TPMT", a, b, name, rewrite=rewrite))


def test_unphased_both_pairs_are_listed(tmp_path):
    got = _call(tmp_path, "*1", "*3A", None, "u")
    assert got["diplotype"] is None and set(got["pairs"]) == {"*1/*3A", "*3B/*3C"} and not got.get("phasing"), got


def test_cis_in_one_phase_set_names_the_pair(tmp_path):
    got = _call(tmp_path, "*1", "*3A", {S1: _phase("0|1"), S2: _phase("0|1")}, "cis")
    assert got["diplotype"] == "*1/*3A" and got["resolved_by_phasing"] and got["phasing"]["pairs_before"] == 2 and got["phasing"]["pairs_after"] == 1, got


def test_trans_in_one_phase_set_names_the_other_pair(tmp_path):
    got = _call(tmp_path, "*3B", "*3C", {S1: _phase("0|1"), S2: _phase("1|0", old="1/0")}, "trans")
    assert got["diplotype"] == "*3B/*3C" and got["resolved_by_phasing"], got


def test_two_different_phase_sets_infer_nothing_across_blocks(tmp_path):
    got = _call(tmp_path, "*1", "*3A", {S1: _phase("0|1", 100), S2: _phase("0|1", 200)}, "blocks")
    assert got["diplotype"] is None and len(got["pairs"]) == 2 and not got.get("resolved_by_phasing"), got


def test_a_phased_genotype_with_no_phase_set_says_nothing(tmp_path):
    got = _call(tmp_path, "*1", "*3A", {S1: _phase("0|1", None), S2: _phase("0|1", None)}, "nops")
    assert got["diplotype"] is None and len(got["pairs"]) == 2, got


def test_an_unphased_genotype_that_carries_a_phase_set_says_nothing(tmp_path):
    got = _call(tmp_path, "*1", "*3A", {S1: _phase("0/1"), S2: _phase("0/1")}, "unph")
    assert got["diplotype"] is None and len(got["pairs"]) == 2, got


def test_one_phased_site_beside_an_unphased_one_says_nothing(tmp_path):
    got = _call(tmp_path, "*1", "*3A", {S1: _phase("0|1")}, "half")
    assert got["diplotype"] is None and len(got["pairs"]) == 2, got
