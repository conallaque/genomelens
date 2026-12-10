# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The builder of the backbone's GRCh38 coordinates (`tools/builders/lift_y_backbone.py`, D8e): the inverse lift of a chain, its fail-closed rules, and that the committed rows are what it makes.

The chain here is written by hand (three small chains, so no public file is needed); the real chain and the project's GRCh38 are used only when their paths are given, to re-derive the committed rows.
"""
from __future__ import annotations

import gzip
import os
from pathlib import Path

import pytest

from core import y_coordinates
from tools.builders import lift_y_backbone as B
from tools.builders import lift_y_positions as L

# Chain 1 (score 1000): GRCh38 chrY [0, 85) is GRCh37 chrY [10, 90): a block of 50, five bases only in GRCh38, a block of 30.
# Chain 2 (score 2000): the same GRCh37 range [100, 120) aligned to GRCh38 chrX: a site there is not a chrY site.
# Chain 3 (score 500, then 500): two chains over GRCh37 [200, 210) that map to different GRCh38 chrY places: ambiguous.
# Chain 4 (score 900): a reversed chain over GRCh37 [300, 310).
CHAIN = """chain 1000 chrY 1000 + 0 85 chrY 1000 + 10 90 1
50 5 0
30

chain 2000 chrX 1000 + 500 520 chrY 1000 + 100 120 2
20

chain 500 chrY 1000 + 700 710 chrY 1000 + 200 210 3
10

chain 500 chrY 1000 + 800 810 chrY 1000 + 200 210 4
10

chain 900 chrY 1000 + 900 910 chrY 1000 - 690 700 5
10
"""


@pytest.fixture()
def lifter(tmp_path):
    path = tmp_path / "t.chain.gz"
    with gzip.open(path, "wt", encoding="ascii") as fh:
        fh.write(CHAIN)
    return L.InverseLifter(L.read_blocks(path, target=None, query="chrY")), L.Lifter(L.read_blocks(path))


def test_a_position_in_a_block_lifts_and_the_forward_lift_returns_it(lifter):
    inverse, forward = lifter
    # GRCh37 1-based 11 is the first base of block one, 60 its last, 61 the first of block two (GRCh38 has five extra bases between them), 90 the last
    assert [inverse.lift(p37)[0] for p37 in (11, 60, 61, 90)] == [1, 50, 56, 85]
    for p37 in (11, 35, 60, 61, 75, 90):
        p38, _why = inverse.lift(p37)
        assert forward.lift(p38) == (p37, "")


def test_a_position_in_no_block_is_not_mapped(lifter):
    inverse, _ = lifter
    assert inverse.lift(10) == (None, "unmapped") and inverse.lift(91) == (None, "unmapped") and inverse.lift(1) == (None, "unmapped")


def test_a_position_whose_best_chain_aligns_to_another_contig_is_dropped_not_guessed(lifter):
    inverse, _ = lifter
    assert inverse.lift(105) == (None, "other_contig_or_strand")


def test_chains_of_equal_score_that_disagree_make_it_ambiguous(lifter):
    inverse, _ = lifter
    assert inverse.lift(205) == (None, "ambiguous")


def test_a_reversed_chain_is_not_used(lifter):
    inverse, _ = lifter
    assert inverse.lift(305)[0] is None


def _marker(name="MX", pos37=11, anc="A", der="G"):
    return B.Marker("T", name, "", pos37, anc, der)


def test_a_marker_is_given_a_coordinate_only_where_the_grch38_base_is_one_of_its_alleles(lifter, monkeypatch):
    inverse, _ = lifter
    monkeypatch.setattr(B, "has_grch38_address", lambda m, known: False)
    rows, dropped = B.derive(inverse, lambda pos38: "G", [_marker()], set())
    assert [r[:6] for r in rows] == [("MX", "T", 11, 1, "A", "G")] and dropped == {}
    rows, dropped = B.derive(inverse, lambda pos38: "C", [_marker()], set())
    assert rows == [] and dropped == {"MX": "the GRCh38 base C is neither A nor G"}
    rows, dropped = B.derive(inverse, lambda pos38: "G", [_marker(pos37=95)], set())
    assert rows == [] and dropped == {"MX": "unmapped"}


def test_a_marker_that_already_has_an_address_is_left_alone(lifter, monkeypatch):
    inverse, _ = lifter
    monkeypatch.setattr(B, "has_grch38_address", lambda m, known: True)
    assert B.derive(inverse, lambda pos38: "G", [_marker()], set()) == ([], {})


def test_the_builder_keeps_the_rows_it_did_not_make_and_reproduces_the_ones_it_did():
    kept, names = B.split_existing(y_coordinates.TABLE)
    assert len(kept) == 8 and len(names) == 7, "the header and the seven Ensembl rows"
    assert all(line.split("\t")[6].startswith("Ensembl") for line in kept[1:])
    text = y_coordinates.TABLE.read_text(encoding="utf-8")
    assert B.render(kept, [tuple(line.split("\t")) for line in text.splitlines()[8:]]) == text


@pytest.mark.skipif(not (os.environ.get("GENOMELENS_HG38TOHG19_CHAIN") and os.environ.get("GENOMELENS_GRCH38_FASTA")),
                    reason="set GENOMELENS_HG38TOHG19_CHAIN and GENOMELENS_GRCH38_FASTA to the UCSC chain and the GRCh38 reference to re-derive the committed rows")
def test_the_committed_rows_are_what_the_chain_and_the_reference_give():
    assert B.main(["--chain", os.environ["GENOMELENS_HG38TOHG19_CHAIN"], "--fasta", os.environ["GENOMELENS_GRCH38_FASTA"], "--out", str(Path(y_coordinates.TABLE)), "--check"]) == 0
