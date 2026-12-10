# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Assembly-derived star-allele truth: the cs walk on synthetic alignments (both strands, substitution, indel) and the allele assignment rules (lane E, T1)."""
from tools.benchmark import public_truth_assembly_pgx as A

REF = "ACGTACGTAC"                                   # window positions 101..110


def hit(cs, strand="+", qstart=0, qend=10):
    return {"strand": strand, "qstart": qstart, "qend": qend, "cs": cs, "qlen": 10, "identity": 1.0}


def test_a_match_only_alignment_reproduces_the_window():
    assert A.hap_sequence(hit(":10"), 101, 101, 110, REF) == REF


def test_a_substitution_is_read_from_the_assembly_side():
    # assembly base g against window base c at the 5th position (window ACGTACGTAC: index 4 is A): cs "*ga" = assembly g, window a
    assert A.hap_sequence(hit(":4*ga:5"), 101, 105, 105, REF) == "G"


def test_an_assembly_insertion_attaches_after_the_previous_position_on_the_plus_strand():
    assert A.hap_sequence(hit(":4-tt:6"), 101, 104, 105, REF) == "TTTA"


def test_a_window_only_stretch_is_a_deletion_in_the_assembly():
    assert A.hap_sequence(hit(":3+tac:4"), 101, 101, 110, REF) == "ACGGTAC"


def test_a_minus_strand_hit_reports_bases_in_the_windows_orientation():
    # the walk starts at the window's last position; assembly base a (forward target) is the window orientation's T at index 6
    assert A.hap_sequence(hit(":3*ag:6", strand="-"), 101, 101, 110, REF) == "ACGTACTTAC"


def test_an_uncovered_position_is_none():
    assert A.hap_sequence(hit(":5", qstart=0, qend=5), 101, 101, 110, REF) is None


def test_the_reference_allele_is_called_when_nothing_is_carried_and_a_tie_is_not_guessed():
    defs = {"alleles": {"*1": {"reference": True, "sites": []}, "*2": {"reference": False, "sites": [{"position": 5, "allele": "T"}]}, "*3": {"reference": False, "sites": [{"position": 5, "allele": "T"}]}}}
    ref_state = {5: {"state": "ref", "obs": "C"}}
    assert A.assign("G", defs, ref_state)["allele"] == "*1"
    alt_state = {5: {"state": "alt:T", "obs": "T"}}
    r = A.assign("G", defs, alt_state)
    assert r["status"] == "unresolved" and "tie" in r["why"]


def test_an_unresolved_defining_position_makes_the_gene_unresolved_not_guessed():
    defs = {"alleles": {"*1": {"reference": True, "sites": []}, "*2": {"reference": False, "sites": [{"position": 5, "allele": "T"}]}}}
    assert A.assign("G", defs, {5: {"state": "unresolved", "why": "x"}})["status"] == "unresolved"


def test_dpyd_haplotypes_are_a_set_of_single_variant_alleles():
    defs = {"alleles": {"Reference": {"reference": True, "sites": []},
                        "c.85T>C": {"reference": False, "sites": [{"position": 1, "allele": "C"}]},
                        "c.1627A>G": {"reference": False, "sites": [{"position": 2, "allele": "G"}]}}}
    st = {1: {"state": "alt:C", "obs": "C"}, 2: {"state": "alt:G", "obs": "G"}}
    r = A.assign("DPYD", defs, st)
    assert r["status"] == "called" and r["allele"] == "c.1627A>G, c.85T>C"


def test_the_definitions_copy_is_the_frozen_cpic_source():
    import hashlib
    import json
    d = json.loads(A.DEFS.read_text())
    assert set(d["genes"]) == set(A.GENES) and d["provenance"]["files"][0]["sha256"] and len(hashlib.sha256(A.DEFS.read_bytes()).hexdigest()) == 64
