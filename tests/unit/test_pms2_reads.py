# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""PMS2 and its pseudogene from the reads (B21, core/pms2_reads.py, 2026-11-28): what the pooled counts are said to show, on SYNTHETIC alignments built from the real site table, and the standing limit.

Validation on public genomes is in validation/paralog_panel_pms2_pms2cl_2026-11-28.json. Here the words are pinned: the copies of each locus, a run of shifted sites (a conversion), and above all that exons 12 to 15 are
said to be unreadable by short reads EVERY time, including when nothing else is said, and that a no-call is never a negative result.
"""
from __future__ import annotations

import json
import pathlib

import pytest

from core import paralog_pooled as P
from core import pms2_reads as M
from tests.unit.test_paralog_pooled import make_alignment

pysam = pytest.importorskip("pysam")

PAIR = P.load_pair("PMS2_PMS2CL")


def _call(tmp_path: pathlib.Path, **kw) -> M.Pms2Call:
    kw.setdefault("depth", 60.0)
    return M.interpret(P.read_pair(make_alignment(tmp_path / "x.bam", PAIR, **kw), PAIR))


def test_the_pair_loads_with_the_paralog_on_the_other_strand():
    assert (PAIR.gene, PAIR.paralog, PAIR.chrom) == ("PMS2", "PMS2CL", "chr7") and PAIR.gene_unique == (5_990_500, 6_009_500) and PAIR.paralog_unique is None
    assert len(PAIR.sites) == 236 and sum(s.stable for s in PAIR.sites) == 194
    s0 = PAIR.sites[0]
    comp = str.maketrans("ACGT", "TGCA")
    assert s0.par_gene_like == s0.gene_allele.translate(comp) and s0.par_own == s0.paralog_allele.translate(comp)


def test_the_exon_distribution_of_the_sites_is_what_the_module_says_it_is():
    exons = {11: (5_986_759, 5_987_620), 12: (5_982_824, 5_982_991), 13: (5_978_596, 5_978_696), 14: (5_977_588, 5_977_757), 15: (5_970_925, 5_973_542)}
    n = {e: sum(1 for s in PAIR.sites if a <= s.gene_pos <= b) for e, (a, b) in exons.items()}
    assert n == {11: 24, 12: 0, 13: 1, 14: 1, 15: 7}


def test_normal_copies_say_so_and_still_carry_the_standing_limit(tmp_path):
    c = _call(tmp_path)
    assert c.status == "called" and (c.pooled.gene_cn, c.pooled.paralog_cn) == (2, 2)
    assert c.statements[0].startswith("PMS2 and its pseudogene PMS2CL each have two copies") and c.statements[-1] == M.AMBIGUOUS_NOTE
    assert "exons 12 to 15 cannot be read by short reads" in c.statements[-1] and "is not a negative result" in c.statements[-1]
    assert any("not a Lynch syndrome result" in s for s in c.statements)


def test_a_missing_pms2_copy_is_said_with_its_scope_and_to_be_confirmed(tmp_path):
    c = _call(tmp_path, c_gene=1, c_par=2)
    text = " ".join(c.statements)
    assert (c.pooled.gene_cn, c.pooled.paralog_cn) == (1, 2) and "PMS2 has 1 copy" in text and "exons 1 to 10" in text and "confirm by MLPA" in text
    assert c.statements[-1] == M.AMBIGUOUS_NOTE


def test_an_extra_pseudogene_copy_is_said_not_to_affect_pms2(tmp_path):
    c = _call(tmp_path, c_gene=2, c_par=3)
    assert (c.pooled.gene_cn, c.pooled.paralog_cn) == (2, 3) and any("PMS2CL has 3 copies" in s and "does not by itself affect PMS2" in s for s in c.statements)


def test_a_conversion_run_is_said_to_be_common_and_not_a_finding(tmp_path):
    convert = {i: 1 for i in range(100, 108)}
    c = _call(tmp_path, convert=convert)
    (t,) = c.pooled.tracts
    assert t.direction == "more_paralog_like" and t.sites >= 5
    text = " ".join(c.statements)
    assert "a gene conversion" in text and "common in the population and are not a finding by themselves" in text


def test_a_no_call_is_never_a_negative_result_and_keeps_the_limit(tmp_path):
    c = _call(tmp_path, depth=8.0)
    assert c.status == "no_call" and "could not be called" in c.statements[0] and "not a negative result" in c.statements[0] and c.statements[-1] == M.AMBIGUOUS_NOTE


def test_an_unreadable_alignment_is_not_assessed_and_the_slice_folder_is_removed(tmp_path):
    bad = tmp_path / "bad.bam"
    bad.write_bytes(b"not an alignment")
    c = M.call_pms2(str(bad), tmp_path / "work")
    assert c.status == "not_assessed" and not list((tmp_path / "work").iterdir()) and c.statements[-1] == M.AMBIGUOUS_NOTE


def test_call_pms2_slices_reads_and_cleans_up(tmp_path):
    src = make_alignment(tmp_path / "person.bam", PAIR, depth=60.0, c_gene=1, c_par=2)
    c = M.call_pms2(src, tmp_path / "work")
    assert c.status == "called" and c.pooled.gene_cn == 1 and list((tmp_path / "work").iterdir()) == [] and pathlib.Path(src).exists()


def test_the_engine_reading_names_the_unreadable_exons_and_has_no_diagnosis_words(tmp_path):
    r = _call(tmp_path).engine_reading()["PMS2"]
    assert r["paralog_ambiguous_exons"] == "12-15" and r["screen_note"].startswith("A screen from short reads")
    assert "diagnos" not in json.dumps(r["statements"]).lower()
