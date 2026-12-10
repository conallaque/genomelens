# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""GBA from the reads (B21, core/gba_reads.py, 2026-11-27): what the pooled counts at the GBA1 and GBAP1 sites are said to show, on SYNTHETIC alignments built from the real site table.

The thresholds are validated on public genomes in validation/paralog_panel_gba1_gbap1_2026-11-28.json; here the words are pinned: what is said for a normal genome, an extra pseudogene copy, a gene copy that carries the
pseudogene's sequence (a tract), a lone L444P shift, and what is never said (a negative result from a no-call, a diagnosis).
"""
from __future__ import annotations

import json
import pathlib

import pytest

from core import gba_reads as G
from core import paralog_pooled as P
from tests.unit.test_paralog_pooled import make_alignment

pysam = pytest.importorskip("pysam")

PAIR = P.load_pair("GBA1_GBAP1")
L444P_INDEX = next(i for i, s in enumerate(PAIR.sites) if s.site_id == G.L444P_SITE_ID)


def _call(tmp_path: pathlib.Path, **kw) -> G.GbaCall:
    return G.interpret(P.read_pair(make_alignment(tmp_path / "x.bam", PAIR, **kw), PAIR))


def test_a_normal_genome_is_called_normal_and_the_words_do_not_overclaim(tmp_path):
    c = _call(tmp_path, depth=60.0)
    assert c.status == "called" and c.l444p["status"] == "not_supported"
    text = " ".join(c.statements)
    assert "each have two copies" in text and "not a clinical negative" in text and "55 bp deletion" in text
    assert "L444P" not in text.replace("c.1448 (L444P)", "")


def test_a_third_pseudogene_copy_is_said_to_be_common_and_harmless_in_itself(tmp_path):
    c = _call(tmp_path, c_gene=2, c_par=3, depth=60.0)
    assert (c.pooled.gene_cn, c.pooled.paralog_cn) == (2, 3)
    assert any("GBAP1 has 3 copies" in s and "not a risk in themselves" in s for s in c.statements)


def test_a_deleted_gene_copy_is_said_plainly(tmp_path):
    c = _call(tmp_path, c_gene=1, c_par=2, depth=60.0)
    assert any("GBA1 has 1 copy" in s for s in c.statements)


def test_one_gene_copy_carrying_the_pseudogene_base_at_c1448_alone_is_a_supported_l444p_but_still_a_screen(tmp_path):
    c = _call(tmp_path, depth=80.0, convert={L444P_INDEX: 1})
    assert c.status == "called" and c.l444p["status"] == "supported_one_copy"
    assert abs(c.l444p["fraction"] - 0.25) < 0.05 and c.l444p["expected_if_one_gba1_copy_carries_it"] == 0.25
    assert any("support one copy of c.1448T>C (L444P)" in s for s in c.statements)
    r = c.engine_reading()["GBA"]
    assert r["screen_note"].startswith("A screen from short reads") and "diagnos" not in json.dumps(r["statements"]).lower()


def test_a_run_of_sites_that_reads_like_the_pseudogene_is_a_recombinant_pattern_not_a_diagnosis(tmp_path):
    first = L444P_INDEX - 1                      # the sites either side of c.1448 and c.1448 itself: one GBA1 copy carries the pseudogene's sequence (three of the ten are polymorphic sites and are not used)
    convert = {i: 1 for i in range(first, first + 10)}
    c = _call(tmp_path, depth=60.0, convert=convert)
    (t,) = c.pooled.tracts
    assert t.direction == "more_paralog_like" and t.sites >= 5 and t.first_gene_pos <= 155_235_252 <= t.last_gene_pos
    text = " ".join(c.statements)
    assert "gene conversion or a recombinant allele" in text and "cannot say which" in text
    assert c.l444p["status"] in ("supported_one_copy", "possible")


def test_a_pseudogene_copy_that_carries_gene_like_sequence_is_not_a_risk(tmp_path):
    # two gene copies and two pseudogene copies, but the PSEUDOGENE copies read gene-like over a run: build it as fewer paralog-like reads by making both gene copies carry the paralog base elsewhere is
    # not the same thing; the direct way is a third gene-like source, so test the words on a hand-made call instead
    p = P.PooledCall("called", "x", "GBA1", "GBAP1", 2.0, 2.0, 2, 2, 0.5, 0.45, 59, 63, (P.Tract(155_235_203, 155_235_252, 4, 0.69, "more_gene_like"),), (), (("GBA1_155235252", 80, 0.78),))
    c = G.interpret(p)
    assert any("pseudogene copy carries gene-like sequence" in s and "not a risk allele in itself" in s for s in c.statements)
    assert c.l444p["status"] == "shifted_gene_like" and any("AWAY from the pseudogene's base, which is not L444P" in s for s in c.statements)


def test_a_no_call_is_never_worded_as_normal(tmp_path):
    c = _call(tmp_path, depth=8.0)
    assert c.status == "no_call" and c.l444p["status"] == "not_assessable"
    assert len(c.statements) == 1 and "could not be called" in c.statements[0] and "not a negative result" in c.statements[0]


def test_an_unreadable_alignment_is_not_assessed(tmp_path):
    bad = tmp_path / "bad.bam"
    bad.write_bytes(b"not an alignment")
    c = G.call_gba(str(bad), tmp_path / "work")
    assert c.status == "not_assessed" and "not a negative result" in c.statements[0]
    assert not list((tmp_path / "work").iterdir()), "the private slice folder is removed"


def test_call_gba_slices_reads_and_cleans_up(tmp_path):
    src = make_alignment(tmp_path / "person.bam", PAIR, depth=60.0, convert={L444P_INDEX: 1})
    c = G.call_gba(src, tmp_path / "work")
    assert c.status == "called" and c.l444p["status"] == "supported_one_copy"
    assert list((tmp_path / "work").iterdir()) == [], "no copy of the person's reads is left behind"
    assert pathlib.Path(src).exists()


def test_the_registry_names_the_in_house_reader():
    from core.caller_licensing import (
        HARD_GENES_WITHOUT_A_PERMISSIVE_CALLER,
        IN_HOUSE_READERS,
        audit,
    )
    assert set(IN_HOUSE_READERS) <= set(HARD_GENES_WITHOUT_A_PERMISSIVE_CALLER) and "GBA" in IN_HOUSE_READERS
    assert audit()["in_house_readers"] == ["GBA", "HBA1", "HBA2", "PMS2"]
