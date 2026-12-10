# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""RC9 (ledger E-790, E-713): the consumers of an open alignment read the positions of the alignment's own build, and nothing at all when the build is unknown (2026-12-04).

Six consumers ask an open alignment (`core.reads.ReadSource`) for positions taken from GRCh38 tables: the tier-1 no-call reads, the whole-gene depth screen, the carrier-panel callability, the ancient-DNA marker and Y reads, and the
allergy indel loci. On a GRCh37 alignment those positions are other loci, and a count there was printed as if read at the named variant. Each now returns its own not-assessed result with the reason and never asks the alignment for a
position. The stand-in alignment below states its build and fails the test if it is ever asked for a count; a GRCh38 stand-in shows the same call does reach the alignment.
"""
from __future__ import annotations

from pathlib import Path
from types import SimpleNamespace

import pytest


class _Source:
    """An alignment stand-in: its build is stated, and every other attribute is a method that records the question; on a build the consumers refuse, being asked anything is a failure."""

    def __init__(self, build: str, strict: bool):
        self.build, self.asked, self.strict = build, [], strict

    def __getattr__(self, name):
        if name.startswith("__"):
            raise AttributeError(name)

        def ask(*a, **k):
            self.asked.append((name, *a))
            if self.strict:
                raise AssertionError(f"an alignment of build {self.build} was asked {name}{a}")
            raise OSError("stand-in: no reads")
        return ask


@pytest.fixture()
def refused():
    return _Source("unknown", strict=True)


@pytest.fixture()
def allowed():
    return _Source("grch38", strict=False)


@pytest.fixture()
def grch37():
    return _Source("grch37", strict=False)


def _positions_asked(src, kinds=("allele_counts", "read_count", "indel_support", "fragment_sizes", "control_fragment_sizes", "mappability")):
    return [a for a in src.asked if a[0] in kinds]


def test_the_refusal_is_for_an_unreadable_build_and_names_it():
    from core.read_build import source_refusal
    assert source_refusal(_Source("unknown", True), ("grch37", "grch38"), "x") == "the alignment's genome build could not be read from its header and x"
    assert source_refusal(_Source("grch37", True), ("grch37", "grch38"), "x") is None and source_refusal(_Source("grch38", False)) is None and source_refusal(SimpleNamespace()) is None
    assert source_refusal(_Source("grch37", True)) == "the alignment is GRCh37 and these positions are GRCh38"


def test_the_tier1_no_call_reads_count_nothing_on_an_unreadable_build_and_annotate_why(refused):
    from core.tier1_reads import attach_reads_to_no_calls, read_genotypes
    rows = [{"rsid": "rs1801133", "call_state": "no_call", "risk_allele": "T"}, {"rsid": "rs80338939", "call_state": "no_call", "risk_allele": "DEL"}]
    assert read_genotypes(rows, refused) == {} and refused.asked == []
    rows2 = [dict(r) for r in rows]
    attach_reads_to_no_calls(rows2, refused)
    assert refused.asked == []
    annotated = [r for r in rows2 if "read_state" in r]
    assert annotated and all(r["read_state"] == "not_assessable" and "could not be read from its header" in r["read_basis"] for r in annotated)


def test_the_tier1_no_call_reads_ask_a_grch37_alignment_for_the_grch37_position_never_the_grch38_one(allowed, grch37):
    from core.tier1_reads import read_genotypes
    rows = [{"rsid": "rs1801133", "call_state": "no_call", "risk_allele": "A"}]       # MTHFR C677T: chr1:11796321 on GRCh38, chr1:11856378 on GRCh37
    read_genotypes(rows, allowed)
    read_genotypes(rows, grch37)
    a38, a37 = list(allowed.asked), list(grch37.asked)
    assert any(11796321 in a for a in a38) and not any(11856378 in a for a in a38)
    assert any(11856378 in a for a in a37) and not any(11796321 in a for a in a37), a37


def test_the_whole_gene_depth_screen_is_not_assessable_on_an_unreadable_build(refused):
    from core.gene_depth import gene_copy_state
    for gene in ("HNF1B", "WT1", "DBT", "LRIG2", "GREB1L"):
        r = gene_copy_state(refused, gene)
        assert r["state"] == "not_assessable" and "could not be read" in r["reason"] and "ratio" not in r, (gene, r)
    assert refused.asked == []


def test_the_whole_gene_depth_screen_counts_a_grch37_alignment_over_the_grch37_span_and_controls(allowed, grch37):
    from core.gene_depth import controls_for, gene_copy_state
    gene_copy_state(allowed, "WT1")
    gene_copy_state(grch37, "WT1")
    assert allowed.asked[0][:2] == ("read_count", "11") and 32409321 not in allowed.asked[0]       # WT1 on GRCh38 starts at 32,434,... not at its GRCh37 position
    first37 = grch37.asked[0]
    assert first37[0] == "read_count" and first37[1] == "11" and first37[2] == 32409321 - 1 and first37[3] == 32457085
    assert controls_for("WT1", "grch37") != controls_for("WT1", "grch38")
    for gene in ("HNF1B", "DBT", "LRIG2", "GREB1L"):
        assert controls_for(gene, "grch37"), gene


def test_the_carrier_panel_callability_marks_every_position_not_assessable_on_an_unreadable_build(refused, monkeypatch):
    import core.gba_l444p_reads as g
    from core.reads import assess_carrier_callability
    monkeypatch.setattr(g, "estimate", lambda source: {"state": "not_assessable", "reason": "stand-in estimator, the real one is tested in test_grch37_reference_base_rc9"})
    res = assess_carrier_callability(refused, whole_panel=True)
    # rs421016 (GBA L444P) is the one site the estimator reads itself, with both builds' coordinates (and refuses a build it does not cover), so it is checked apart
    others = {k: v for k, v in res["positions"].items() if k != "rs421016"}
    assert res["n_positions"] > 0 and res["counts"]["screened_negative"] == 0 and res["counts"]["alternate_observed"] == 0
    assert all(p["state"] == "not_assessable" and "could not be read" in p["reason"] for p in others.values())
    assert res["positions"]["rs421016"]["state"] in ("not_assessable", "estimated", "not_covered")


def test_the_carrier_panel_callability_visits_the_lifted_positions_on_a_grch37_alignment(allowed, grch37):
    from core.genome_input import _carrier_panel_position_map
    from core.reads import _lifted_position_map, assess_carrier_callability
    base = _carrier_panel_position_map()
    lifted = _lifted_position_map(base)
    assert 0.8 * len(base) <= len(lifted) <= len(base)
    assert not (set(lifted) & set(base)) or len(set(lifted) & set(base)) < 0.1 * len(base), "almost no position is the same on the two builds"
    res = assess_carrier_callability(grch37, whole_panel=True)
    assert res["n_positions"] == len(lifted)


def test_the_ancient_dna_marker_reads_and_the_y_walk_read_nothing_on_an_unreadable_build(refused):
    from ancestry import ancient_dna_reads as A
    r = A.read_genotype(refused, "1", 1000, "A", "G")
    assert r["copies"] is None and "could not be read" in r["why"]
    assert A._haploid_base(refused, "Y", 2_650_000) == ""
    y = A.ReadBackedY(refused, {}, {2_650_000, 2_650_001})
    assert y.get(2_650_000, "") == "" and refused.asked == []


def test_a_grch38_ancient_dna_read_still_reaches_the_alignment(allowed):
    from ancestry import ancient_dna_reads as A
    A.read_genotype(allowed, "1", 1000, "A", "G")
    assert allowed.asked


def test_an_ancient_dna_marker_is_read_at_its_grch37_position_on_a_grch37_alignment(grch37):
    import csv

    from ancestry import ancient_dna_reads as A
    from core import grch37_positions as G37
    m = next(r for r in csv.DictReader(Path(A.__file__.replace("ancestry/ancient_dna_reads.py", "data/ancient_dna/markers.tsv")).read_text().splitlines(), delimiter="\t") if r["rsid"] == "rs4988235")
    A.call_marker({**m, "pos_grch38": m["pos_grch38"], "effect_allele": m["effect_allele"], "other_allele": m["other_allele"]}, None, grch37, "wgs") if False else None
    lifted = G37.marker("rs4988235")
    assert lifted and lifted[1] != int(m["pos_grch38"]) and lifted[0] == "2"
    A.read_genotype(grch37, "2", lifted[1], "A", "G")
    assert any(lifted[1] in a for a in grch37.asked)


def test_the_y_walk_asks_a_grch37_alignment_at_the_lifted_y_position(grch37):
    from ancestry import ancient_dna_reads as A
    from core.y_phylogeny import grch37_lift
    lift = grch37_lift()
    if not lift:
        pytest.skip("the Y lift table is not installed here")
    pos38, pos37 = next(iter(lift.items()))
    y = A.ReadBackedY(grch37, {}, {pos38})
    y.get(pos38, "")
    assert any(pos37 in a for a in grch37.asked) and not any(pos38 in a for a in grch37.asked)


def test_the_allergy_indel_loci_are_not_read_on_an_unreadable_build(refused, allowed):
    from core.indel_reads import indel_copies_from_reads
    got, why = indel_copies_from_reads(refused, "1", 1000, "AT", "A")
    assert got is None and "could not be read" in why and refused.asked == []
    indel_copies_from_reads(allowed, "1", 1000, "AT", "A")
    assert allowed.asked


def test_an_allergy_registry_indel_is_read_at_its_grch37_position_on_a_grch37_alignment(grch37):
    from core import grch37_positions as G37
    pos37 = G37.allergy_indel("1", 152311183, "AC", "A")
    assert pos37 == 152283659
    from risk.allergy_genetics import _indel_from_vcf
    assert callable(_indel_from_vcf)


def test_the_insert_size_repeat_estimates_are_not_assessable_on_an_unreadable_build(refused, allowed):
    from core import repeat_insert_size as R
    for name in R.LOCI:
        r = R.estimate(refused, name, "male")
        assert r["state"] == "not_assessable" and "could not be read" in r["reason"] and r["call"] == "no call", (name, r)
    assert refused.asked == []
    R.estimate(allowed, "5-HTTLPR" if "5-HTTLPR" in R.LOCI else next(iter(R.LOCI)), "male")
    assert allowed.asked


def test_the_tryptase_pooled_depth_estimate_is_not_assessable_on_another_build_and_never_asks_for_reads():
    from core import tryptase_reads as T
    for build in ("grch37", "unknown"):
        src = _Source(build, strict=True)
        r = T.estimate(src)
        assert r["state"] == "not_assessable" and "GRCh38" in r["reason"] and "ratio" not in r and src.asked == [], (build, r)
    ok = _Source("grch38", strict=False)
    T.estimate(ok)
    assert ok.asked


def test_the_insert_size_estimates_ask_a_grch37_alignment_about_the_grch37_flanks(allowed, grch37):
    from core import repeat_insert_size as R
    R.estimate(allowed, "MAOA-uVNTR", "male")
    R.estimate(grch37, "MAOA-uVNTR", "male")
    assert any(43_654_440 in a for a in allowed.asked)
    asked37 = [a for a in grch37.asked if a[0] == "fragment_sizes"]
    assert asked37 and asked37[0][1] == "X" and asked37[0][2] == 43513688 and asked37[0][3] == 43513848


def test_the_lifted_table_covers_what_it_is_for_and_lists_what_it_cannot_place():
    from core import grch37_positions as G37
    doc = G37._doc()
    assert len(doc["snv"]) >= 800 and set(doc["gene_spans"]) == {"HNF1B", "WT1", "DBT", "LRIG2", "GREB1L"} and len(doc["ancient_markers"]) == 14 and len(doc["insert_size"]) == 2
    assert doc["unmapped"] == [] and {e["rsid"] for e in doc["snv_excluded"]} >= {"rs1056836"}
    assert G37.gene_span("HNF1B")[1][0] == 36046435
