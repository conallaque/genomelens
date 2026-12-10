# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The maternal lineage with an alignment attached (decision D-040): the reads' call where the variant file could make none,
the read scan's whole-genome haplogroup beside it, and nothing changed for a run without an alignment. 2026-11-07."""
from __future__ import annotations

from types import SimpleNamespace

from ancestry.ancient_dna import _mt_personal
from ancestry.mt_haplogroup import combine_with_reads
from core.mito_reads import MitoScan
from pipeline.stages import tier1
from report.pages.haplogroups import build_mtdna_html

FILE_NO_DATA = {"status": "no_data", "not_callable_reason": "variant_only_callset", "haplogroup": "Unknown", "confidence": "low",
                "message": "The maternal lineage was not callable from this input.", "mt_snp_count": 0}
READS_H = {"status": "called", "haplogroup": "H", "confidence": "moderate", "positions_read": 19, "n_markers_expected": 20,
           "n_markers_matched": 19, "n_markers_derived": 4, "mt_snp_count": 19, "assay_noun": "sequencing", "path": [],
           "message": "mtDNA haplogroup called as H (moderate confidence) from 4 derived / 19 matched markers."}
FILE_U = {"status": "called", "haplogroup": "U", "confidence": "high", "message": "mtDNA haplogroup called as U.", "path": []}
FULL = {"haplogroup": "H13a1a1a", "quality": 1.0, "tool": "HaploGrep 3 v3.3.2", "tree": "phylotree-rcrs@17.3", "contamination": "NO"}


def test_a_file_that_cannot_call_takes_the_reads_call_labeled_as_such():
    out = combine_with_reads(FILE_NO_DATA, READS_H, FULL)
    assert out["source"] == "reads" and out["haplogroup"] == "H" and out["status"] == "called"
    assert out["file_message"] == FILE_NO_DATA["message"] and "from the reads" in out["message"]
    assert out["full_haplogroup"]["haplogroup"] == "H13a1a1a" and out["full_haplogroup"]["within_call"] is True


def test_a_call_the_file_made_is_kept_and_a_disagreeing_whole_genome_call_is_flagged():
    out = combine_with_reads(FILE_U, READS_H, FULL)
    assert out["source"] == "file" and out["haplogroup"] == "U"
    assert out["full_haplogroup"]["within_call"] is False                     # H13a1a1a is not inside U


def test_containment_is_undecided_where_the_comparison_tree_stops():
    n_call = {"status": "called", "haplogroup": "N", "confidence": "moderate"}
    assert combine_with_reads(n_call, None, {**FULL, "haplogroup": "A2"})["full_haplogroup"]["within_call"] is None
    l_call = {"status": "called", "haplogroup": "L", "confidence": "moderate"}
    assert combine_with_reads(l_call, None, {**FULL, "haplogroup": "L3e2b"})["full_haplogroup"]["within_call"] is True
    assert combine_with_reads(FILE_NO_DATA, None, FULL)["full_haplogroup"]["within_call"] is None
    assert combine_with_reads(FILE_NO_DATA, None, FULL)["status"] == "no_data"       # no reads call: still not called


def test_the_page_says_where_the_call_came_from_and_a_run_without_reads_shows_neither_line():
    html = build_mtdna_html(combine_with_reads(FILE_NO_DATA, READS_H, FULL))
    assert "Called from your reads" in html and "19 of 20 read" in html and "SNPs available" not in html
    assert "H13a1a1a" in html and "PhyloTree 17.3" in html and "match quality 100%" in html and "falls within H" in html
    for plain in (build_mtdna_html(FILE_U), build_mtdna_html(FILE_NO_DATA)):
        assert "Called from your reads" not in plain and "Whole mitochondrial genome" not in plain
    no_panel = build_mtdna_html(combine_with_reads(FILE_NO_DATA, None, FULL))
    # The whole-genome call is the call shown when the panel has none (2026-11-12), not "No mtDNA Data" beside it.
    assert "No mtDNA Data" not in no_panel and '<div class="mtdna-call">H13a1a1a</div>' in no_panel


def test_a_disagreement_and_a_contamination_flag_are_printed():
    html = build_mtdna_html(combine_with_reads(FILE_U, None, {**FULL, "contamination": "YES"}))
    assert "does not fall within U" in html and "possible mix of two mitochondrial genomes" in html


def test_the_ancient_dna_page_does_not_call_a_reads_result_the_files():
    you = _mt_personal(combine_with_reads(FILE_NO_DATA, READS_H, FULL), {"haplogroup": "H", "confidence": "moderate", "positions_read": 19})
    assert you["status"] == "compared" and you["call"] == "H" and you["file_call"] is None


def test_stage_six_asks_the_reads_only_when_the_file_cannot_call(monkeypatch):
    import ancestry.ancient_dna_reads as vr
    asked = []
    monkeypatch.setattr(vr, "mt_from_reads", lambda rs: asked.append(rs) or dict(READS_H))
    scan = MitoScan("called", (), haplogroup="H13a1a1a", haplogroup_quality=1.0, contamination="NO", mean_depth=12800.5,
                    provenance={"mutserve": "v2.0.3", "haplogrep3": "v3.3.2", "haplocheck": "v1.3.3", "tree": "phylotree-rcrs@17.3"})
    rs = SimpleNamespace()
    out = tier1._with_reads(dict(FILE_NO_DATA), rs, scan)
    assert asked == [rs] and out["source"] == "reads" and out["full_haplogroup"]["tool"] == "HaploGrep 3 v3.3.2"
    kept = tier1._with_reads(dict(FILE_U), rs, MitoScan("not_assessed", reason="Java 17 is not installed"))
    assert len(asked) == 1 and kept["source"] == "file" and "full_haplogroup" not in kept


def test_the_ancient_dna_page_names_the_whole_genome_call_when_the_read_scan_made_one():
    from report.pages.ancient_dna import _maternal_html
    empty = {"distribution": [], "n_classified": 0, "n_individuals": 0, "status": "not_compared"}
    panels = {"viking": {"maternal": dict(empty)}, "celtic": {"maternal": dict(empty)}}
    reads_mt = {"haplogroup": "H", "confidence": "moderate", "positions_read": 19}
    you = _mt_personal(combine_with_reads(FILE_NO_DATA, READS_H, FULL), reads_mt)
    assert you["full_call"]["haplogroup"] == "H13a1a1a"
    html = _maternal_html({"you": {"mt": you}, "panels": panels})
    assert "H13a1a1a" in html and "not made here yet" not in html and "PhyloTree 17.3" in html
    plain = _mt_personal(dict(READS_H), reads_mt)                       # no read scan: the page keeps its old sentence
    assert "full_call" not in plain
    assert "not made here yet" in _maternal_html({"you": {"mt": plain}, "panels": panels})
