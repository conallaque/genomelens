# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The alpha-globin genes from the reads (B21, core/hba_reads.py, 2026-11-28): what the pooled counts are said to show, on SYNTHETIC alignments built from the real site table.

Validation on public genomes is in validation/paralog_panel_hba2_hba1_2026-11-28.json; here the words are pinned: what is said for four copies, one gene copy fewer, two fewer, an extra copy, and what is never said
(a negative result from a no-call, a diagnosis, a named deletion).
"""
from __future__ import annotations

import json
import pathlib

import pytest

from core import hba_reads as H
from core import paralog_pooled as P
from tests.unit.test_paralog_pooled import make_alignment

pysam = pytest.importorskip("pysam")

PAIR = P.load_pair("HBA2_HBA1")


def _call(tmp_path: pathlib.Path, **kw) -> H.HbaCall:
    kw.setdefault("depth", 60.0)
    return H.interpret(P.read_pair(make_alignment(tmp_path / "x.bam", PAIR, **kw), PAIR))


def test_the_pair_loads_with_its_stable_sites_and_one_control():
    assert (PAIR.gene, PAIR.paralog, PAIR.chrom) == ("HBA2", "HBA1", "chr16") and PAIR.gene_unique is None and PAIR.paralog_unique is None
    assert len(PAIR.sites) == 27 and sum(s.stable for s in PAIR.sites) == 22 and PAIR.controls == ((260000, 270000),)
    assert {s.gene_pos for s in PAIR.sites if not s.stable} == {172_240, 172_417, 172_418, 172_870, 173_707}
    assert PAIR.gene_block == (171_989, 173_729) and PAIR.paralog_block == (175_795, 177_541)


def test_four_copies_are_the_usual_arrangement(tmp_path):
    c = _call(tmp_path)
    assert c.status == "called" and (c.pooled.gene_cn, c.pooled.paralog_cn, c.pooled.total_cn) == (2, 2, 4)
    assert c.statements[0].startswith("Four copies of the alpha-globin gene unit") and "usual arrangement" in c.statements[0]
    assert "does not look for point variants" in c.statements[-1]


def test_one_gene_copy_fewer_is_said_as_a_pattern_and_to_be_confirmed(tmp_path):
    c = _call(tmp_path, c_gene=1, c_par=2)
    assert (c.pooled.gene_cn, c.pooled.paralog_cn, c.pooled.total_cn) == (1, 2, 3)
    text = " ".join(c.statements)
    assert "Three copies of the alpha-globin gene unit" in text and "3.7 kb and 4.2 kb single-gene deletions" in text and "usually causes no symptoms" in text
    assert "clinical alpha-globin gene test" in c.engine_reading()["HBA"]["screen_note"]


def test_two_copies_are_not_told_apart_as_two_single_deletions_or_one_double(tmp_path):
    c = _call(tmp_path, c_gene=1, c_par=1)
    text = " ".join(c.statements)
    assert c.pooled.total_cn == 2 and "cannot tell them apart" in text and "hydrops fetalis" in text


def test_an_extra_copy_is_said_to_be_an_extra_copy(tmp_path):
    c = _call(tmp_path, c_gene=2, c_par=3)
    assert c.pooled.total_cn == 5 and any("5 copies" in s and "an extra copy" in s for s in c.statements)


def test_a_depth_halfway_between_two_numbers_is_no_call_never_normal(tmp_path):
    c = _call(tmp_path, c_gene=1.5, c_par=2.0)
    assert c.status == "no_call" and len(c.statements) == 1 and "could not be called" in c.statements[0] and "not a negative result" in c.statements[0]


def test_a_hand_made_hybrid_pattern_is_worded_as_a_5_prime_hybrid():
    p = P.PooledCall("called", "x", "HBA2", "HBA1", None, None, 1, 2, 1 / 3, 0.31, 22, 27, (), ("HBA2_171997",), (), 3.1, 3)
    c = H.interpret(p)
    assert any("hybrid gene with HBA2 sequence at its 5' end" in s for s in c.statements)


def test_an_unreadable_alignment_is_not_assessed_and_the_slice_folder_is_removed(tmp_path):
    bad = tmp_path / "bad.bam"
    bad.write_bytes(b"not an alignment")
    c = H.call_hba(str(bad), tmp_path / "work")
    assert c.status == "not_assessed" and "not a negative result" in c.statements[0]
    assert not list((tmp_path / "work").iterdir())


def test_call_hba_slices_reads_and_cleans_up(tmp_path):
    src = make_alignment(tmp_path / "person.bam", PAIR, depth=60.0, c_gene=1, c_par=2)
    c = H.call_hba(src, tmp_path / "work")
    assert c.status == "called" and c.pooled.total_cn == 3 and list((tmp_path / "work").iterdir()) == [] and pathlib.Path(src).exists()


def test_the_engine_reading_has_no_diagnosis_words(tmp_path):
    r = _call(tmp_path, c_gene=1, c_par=2).engine_reading()["HBA"]
    assert r["status"] == "called" and "diagnos" not in json.dumps(r["statements"]).lower()
