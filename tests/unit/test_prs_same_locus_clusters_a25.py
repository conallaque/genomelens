# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""A25 (2026-11-25; E-061, the coordinator's ruling): the variants of one polygenic panel that sit at one locus, measured on 1000 Genomes, and the rule that counts a signal once.

A score that adds two variants in strong linkage counts one signal twice. The CAD panel's three 9p21 variants (r2 0.85 to 0.97) were counted three times; 1p13 was cut to
one variant in an earlier audit for the same reason. `data/validation/prs_ld_clusters.json` holds the measurement (aggregate only: r2 and a count per pair and
superpopulation) and the decisions of the rule fixed before it (`lane-a.md`, A25): r2 in the European group of at least 0.5 is one signal, counted once through the member
with the largest absolute published log odds ratio; 0.2 up to 0.5 is listed and left alone.

This file pins the rule, the stored decisions, the part of the measurement that can be recomputed from committed data (the CAD sites), and that the file holds no genotype.
Public data and published numbers only.
"""
from __future__ import annotations

import gzip
import json

import pytest

from tools.research import build_prs_ld_clusters as B

DOC = json.loads(B.OUT.read_text(encoding="utf-8"))


# ── the rule ─────────────────────────────────────────────────────────────────────────────────────────────────────────────────

@pytest.mark.parametrize("r2,expected", [(0.9692, "one signal"), (0.5, "one signal"), (0.4999, "partial"), (0.2, "partial"), (0.1999, "separate"), (0.0, "separate"), (None, "separate")])
def test_the_rule_draws_the_line_at_half_inclusive_and_calls_a_monomorphic_variant_separate(r2, expected):
    assert B.decide(r2) == expected


def test_a_chain_of_edges_is_one_signal_even_when_the_ends_are_not_joined():
    members = [("a", "A", 0.10), ("b", "A", 0.30), ("c", "A", 0.20), ("d", "A", 0.05)]
    comps = B.components(members, [("a", "b"), ("b", "c")])
    assert comps == [["a", "b", "c"], ["d"]]
    assert B.kept(["a", "b", "c"], members) == "b"                       # the largest absolute log odds ratio


def test_the_kept_member_is_the_largest_absolute_effect_and_a_tie_goes_to_the_first():
    members = [("x", "A", -0.60), ("y", "A", 0.50), ("z", "A", 0.60)]
    assert B.kept(["x", "y", "z"], members) == "x"                       # |-0.60| ties |0.60|: the first in the panel's order
    assert B.kept(["y", "z"], members) == "z"


def test_the_rule_applied_to_made_up_r2_values_counts_each_component_once():
    members = [("a", "A", 0.2), ("b", "A", 0.3), ("c", "A", 0.1)]
    r2 = {"a|b": {"n": {"EUR": 10}, "r2": {"EUR": 0.7}}, "a|c": {"n": {"EUR": 10}, "r2": {"EUR": 0.3}}, "b|c": {"n": {"EUR": 10}, "r2": {"EUR": 0.1}}}
    out = B.apply_rule({"panel": {"locus": members}}, r2)["panel"]["locus"]
    assert out["counted_once"] == [{"keep": "b", "drop": ["a"]}]
    assert [(p["a"], p["b"]) for p in out["partial_linkage_left_as_is"]] == [("a", "c")] and out["partial_linkage_left_as_is"][0]["r2_eur"] == 0.3


# ── the stored measurement ───────────────────────────────────────────────────────────────────────────────────────────────────

def test_the_stored_decisions_are_the_rule_applied_to_the_stored_r2_values():
    assert B.check_consistent(DOC) == []


def test_a_stored_decision_that_disagrees_with_its_r2_is_caught():
    bad = json.loads(json.dumps(DOC))
    bad["clusters"]["Coronary Artery Disease"]["9p21"]["pairs"][0]["decision"] = "separate"
    assert B.check_consistent(bad)


def test_the_9p21_trio_is_one_signal_counted_through_its_largest_effect():
    c = DOC["clusters"]["Coronary Artery Disease"]["9p21"]
    assert c["counted_once"] == [{"keep": "rs10757278", "drop": ["rs1333049", "rs2383206"]}]
    eur = {(p["a"], p["b"]): p["r2"]["EUR"] for p in c["pairs"]}
    assert eur[("rs10757278", "rs1333049")] == pytest.approx(0.969, abs=0.002) and eur[("rs1333049", "rs2383206")] == pytest.approx(0.848, abs=0.002)


def test_the_clusters_the_rule_leaves_alone_are_listed_with_their_pairs():
    """LPA, PCSK9, ADIPOQ, TERT and CLPTM1L, MC4R, and two 8q24 pairs are independent signals on the measurement; the file says so rather than leaving them out."""
    left = {(panel, locus) for panel, loci in DOC["clusters"].items() for locus, c in loci.items() if not c["counted_once"]}
    assert ("Coronary Artery Disease", "LPA") in left and ("Coronary Artery Disease", "PCSK9") in left
    assert ("Type 2 Diabetes", "ADIPOQ") in left and ("Prostate Cancer", "TERT and CLPTM1L") in left and ("BMI / Obesity Tendency", "MC4R") in left
    q = DOC["clusters"]["Prostate Cancer"]["8q24"]
    assert q["counted_once"] == [{"keep": "rs6983267", "drop": ["rs10505477"]}]               # rs1447295 and rs10086908 are separate signals
    assert [p["decision"] for p in q["pairs"]].count("separate") == 5


def test_the_apoe_alleles_are_separate_signals_and_the_tomm40_variant_is_counted_through_the_epsilon_4_variant():
    c = DOC["clusters"]["Alzheimer's Disease (Late-onset)"]["APOE and TOMM40"]
    pairs = {(p["a"], p["b"]): p for p in c["pairs"]}
    assert pairs[("rs429358", "rs7412")]["decision"] == "separate"                          # the two APOE-defining variants are not one signal
    assert c["counted_once"] == [{"keep": "rs429358", "drop": ["rs6857"]}]


def test_the_cad_pairs_are_reproduced_from_the_committed_fixtures():
    """The CAD rows of the file are recomputable from data in the repository (the 14 sites of A5); the 26 other sites were fetched and are not committed."""
    ids, group = B._read_samples()
    wanted = {r: e for r, e, _ in B.CLUSTERS["Coronary Artery Disease"]["9p21"] + B.CLUSTERS["Coronary Artery Disease"]["LPA"] + B.CLUSTERS["Coronary Artery Disease"]["PCSK9"]}
    dos = B._read_dosages(None, wanted, len(ids))
    eur = [i for i, s in enumerate(ids) if group[s] == "EUR"]
    for panel_pair in DOC["clusters"]["Coronary Artery Disease"].values():
        for p in panel_pair["pairs"]:
            v = B._r2([dos[p["a"]][i] for i in eur], [dos[p["b"]][i] for i in eur])
            assert v == pytest.approx(p["r2"]["EUR"], abs=2e-4), (p["a"], p["b"])


def test_the_file_is_aggregate_only():
    """No sample id and no genotype: only rsids, counts and r2."""
    text = B.OUT.read_text(encoding="utf-8")
    with gzip.open(B.FIXTURES / "cad14_1000g_phase3_samples.txt.gz", "rt") as fh:
        some = [s.strip() for s in fh if s.strip()][:50]
    assert not any(s in text for s in some)
    assert "0|1" not in text and "1|1" not in text
    for panel in DOC["clusters"].values():
        for locus in panel.values():
            for p in locus["pairs"]:
                assert set(p) == {"a", "b", "n", "r2", "decision"}
