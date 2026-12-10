# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The rare-variant list for a file on the older build, the build of the user's own files (D28b).

SYNTHETIC GENOME, CHAIN SEGMENTS AND TABLES -- NOT A REAL PERSON. The frequency table, the score tables and the gene models are for the newer build, so the older build's alleles are moved there first (`risk/grch37_lift.py`). What is held here: a moved allele is
looked up and named where it landed and shown with the file's own coordinates; ClinVar's status is read by the file's coordinates and never by the moved ones; an allele that cannot be moved, or whose reference bases differ at the new place, is not listed (an unseen
allele at a wrong place would read as "not seen in gnomAD"); an insertion or deletion is matched to gnomAD in its left-aligned form; a missing genome or a missing table says so; and a file on the newer build is untouched.

The names of these tests carry no build token on purpose: a test's name is part of its temporary folder, and a table path that names a build is read as that build (E-266).
"""
from __future__ import annotations

import pysam
import pytest
from test_gene_rare_variants import _allele, _substitution, _toy_model, _write_tables

from risk import gene_rare_variants as G
from risk import novel_variants as NV
from risk.grch37_lift import LiftTable

OFFSET = 30                                   # a position of the older build is the newer build's minus this, inside the toy segment
SEGMENTS = LiftTable({"7": [(40, 400, OFFSET)]})
LEFT_OUT_NONE = {"no_segment": 0, "reference_differs": 0, "no_contig": 0}


@pytest.fixture(scope="module")
def toy():
    return _toy_model()


def _fasta(tmp_path, s, name="GRCh38.fa", contig="7"):
    path = tmp_path / name
    path.write_text(f">{contig}\n" + "".join(s[1:]) + "\n")
    pysam.faidx(str(path))
    return path


def _file_allele(pos38, ref, alt, zyg="heterozygous"):
    return {"chrom": "7", "pos": pos38 - OFFSET, "ref": ref, "alt": alt, "zygosity": zyg}


def test_an_older_build_allele_is_looked_up_and_named_where_it_landed_and_shown_where_the_file_has_it(tmp_path, monkeypatch, toy):
    s, model = toy
    pos, ref, alt = _substitution(s, model, "missense_variant")
    _write_tables(tmp_path, [(pos, ref, alt, "0.00005")], am_rows=[(pos, ref, alt, "R5G", "0.91", "likely_pathogenic")])
    monkeypatch.setattr(NV, "REFERENCE_DIR", tmp_path)
    out = G.scan({"TOYP": [_file_allele(pos, ref, alt)]}, "grch37", models={"TOYP": model}, fasta=_fasta(tmp_path, s), lift=SEGMENTS)
    assert out["available"] is True and out["lifted_from"] == "grch37" and out["left_out"] == LEFT_OUT_NONE and out["build"] == "grch37"
    (row,) = out["genes"]["TOYP"]["rare"]
    assert (row["chrom"], row["pos"], row["ref"], row["alt"]) == ("7", pos - OFFSET, ref, alt), "the row shows the file's own coordinates"
    assert row["grch38"] == {"chrom": "7", "pos": pos, "ref": ref, "alt": alt}, "and says where the tables were read"
    ann = model.annotate(pos, ref, alt)
    assert row["consequence"] == {"term": "missense_variant", "type": "missense", "hgvs_c": ann.hgvs_c, "hgvs_p": ann.hgvs_p, "location": ann.location, "splice_region": ann.splice_region}
    assert row["gnomad"]["state"] == "CONFIRMED_RARE" and row["alphamissense"]["score"] == pytest.approx(0.91)


def test_an_allele_that_cannot_be_moved_or_whose_reference_base_differs_is_not_listed_and_is_never_called_unseen(tmp_path, monkeypatch, toy):
    s, model = toy
    pos, ref, alt = _substitution(s, model, "missense_variant")
    other = pos + 1
    _write_tables(tmp_path, [(pos, ref, alt, "0.00005")])
    monkeypatch.setattr(NV, "REFERENCE_DIR", tmp_path)
    alleles = {"TOYP": [_file_allele(pos, ref, alt),                                   # moves, and gnomAD has it
                        _file_allele(other, s[other], "A" if s[other] != "A" else "C"),    # moves, and gnomAD does not have it: unseen, at a validated place
                        _file_allele(other + 1, "A" if s[other + 1] != "A" else "C", "T"),  # the file's reference base is not the genome's there
                        {"chrom": "7", "pos": 10, "ref": "A", "alt": "T", "zygosity": "heterozygous"},   # outside every segment
                        {"chrom": "7", "pos": 400, "ref": s[430] + s[431], "alt": s[430], "zygosity": "heterozygous"}]}   # the segment ends after the file's position 400: its second base is past it
    out = G.scan(alleles, "grch37", models={"TOYP": model}, fasta=_fasta(tmp_path, s), lift=SEGMENTS)
    rows = {r["pos"]: r for r in out["genes"]["TOYP"]["rare"]}
    assert sorted(rows) == [pos - OFFSET, other - OFFSET] and rows[other - OFFSET]["gnomad"]["state"] == "ABSENT_FROM_GNOMAD"
    assert out["left_out"] == {"no_segment": 2, "reference_differs": 1, "no_contig": 0}, "nothing that could not be placed was looked up at a guess"


def test_clinvars_status_is_read_by_the_files_coordinates_and_never_by_the_moved_ones(tmp_path, monkeypatch, toy):
    s, model = toy
    pos, ref, alt = _substitution(s, model, "missense_variant")
    _write_tables(tmp_path, [(pos, ref, alt, "0.00005")])
    monkeypatch.setattr(NV, "REFERENCE_DIR", tmp_path)
    older = {"available": True, "findings": [], "watchlist": {"available": True, "items": [{"chrom": "7", "pos": pos - OFFSET, "ref": ref, "alt": alt, "kind": "U"}]}}
    newer = {"available": True, "findings": [], "watchlist": {"available": True, "items": [{"chrom": "7", "pos": pos, "ref": ref, "alt": alt, "kind": "C"}]}}
    kw = {"models": {"TOYP": model}, "fasta": _fasta(tmp_path, s), "lift": SEGMENTS}
    (row,) = G.scan({"TOYP": [_file_allele(pos, ref, alt)]}, "grch37", clinvar_result=older, **kw)["genes"]["TOYP"]["rare"]
    assert row["clinvar"] == "uncertain"
    (row,) = G.scan({"TOYP": [_file_allele(pos, ref, alt)]}, "grch37", clinvar_result=newer, **kw)["genes"]["TOYP"]["rare"]
    assert row["clinvar"] == "not listed", "a record at the moved position is another build's record, not the file's"


def test_an_insertion_or_deletion_is_matched_to_gnomad_in_its_left_aligned_form(tmp_path, monkeypatch):
    seq = ["N", *"ACG" + "T" * 6 + "GACCA" + "G" * 6 + "ATCG" + "ACGTACGTAC" * 8]
    _write_tables(tmp_path, [(3, "GT", "G", "0.001")])                                         # gnomAD writes the run's deletion at its leftmost anchor
    monkeypatch.setattr(NV, "REFERENCE_DIR", tmp_path)
    flat = LiftTable({"7": [(0, 90, 0)]})
    file_allele = {"chrom": "7", "pos": 8, "ref": "TT", "alt": "T", "zygosity": "heterozygous"}   # the same deletion, written right-aligned inside the run
    out = G.scan({"TOYP": [file_allele]}, "grch37", models={}, fasta=_fasta(tmp_path, seq), lift=flat)
    (row,) = out["genes"]["TOYP"]["rare"]
    assert row["gnomad"]["state"] == "CONFIRMED_RARE" and row["gnomad"]["weak_absence"] is False, "found, because it was written the way gnomAD writes it"
    assert (row["pos"], row["ref"], row["alt"]) == (8, "TT", "T") and row["grch38"] == {"chrom": "7", "pos": 3, "ref": "GT", "alt": "G"}


def test_without_the_newer_builds_genome_nothing_is_moved_and_the_reason_is_given(tmp_path, monkeypatch, toy):
    s, model = toy
    _write_tables(tmp_path, [(100, "A", "G", "0.0002")])
    monkeypatch.setattr(NV, "REFERENCE_DIR", tmp_path)                                         # no genome/ folder here
    out = G.scan({"TOYP": [_allele(100, "A", "G")]}, "grch37", models={"TOYP": model}, lift=SEGMENTS)
    assert out["available"] is False and "genes" not in out
    assert out["reason"] == ("this file is GRCh37, its positions are moved to GRCh38 and checked against the GRCh38 reference genome before anything is looked up, "
                             "and that genome is not installed (`python setup.py` installs it)")
    (tmp_path / "genome").mkdir()
    _fasta(tmp_path / "genome", s)
    (tmp_path / "genome" / "GRCh38.fa.fai").unlink()
    assert G.scan({"TOYP": [_allele(100, "A", "G")]}, "grch37", models={"TOYP": model}, lift=SEGMENTS)["available"] is False, "a genome without its index is not used"


def test_a_table_for_the_older_build_alone_is_refused_and_what_installs_the_right_one_is_said(tmp_path, monkeypatch, toy):
    s, model = toy
    _write_tables(tmp_path, [(100, "A", "G", "0.0002")], build_token="hg19")
    monkeypatch.setattr(NV, "REFERENCE_DIR", tmp_path)
    out = G.scan({"TOYP": [_file_allele(130, s[130], "A" if s[130] != "A" else "C")]}, "grch37", models={"TOYP": model}, fasta=_fasta(tmp_path, s), lift=SEGMENTS)
    assert out["available"] is False and "genes" not in out
    assert out["reason"] == ("no frequency table is available for this build (the table on disk is for GRCh37 and this list reads GRCh38 tables; "
                             "`python setup.py --predictors --build grch38` installs one for GRCh38)"), out["reason"]


def test_a_file_on_the_newer_build_is_untouched_by_all_of_this(tmp_path, monkeypatch, toy):
    s, model = toy
    pos, ref, alt = _substitution(s, model, "missense_variant")
    _write_tables(tmp_path, [(pos, ref, alt, "0.00005")])
    monkeypatch.setattr(NV, "REFERENCE_DIR", tmp_path)
    out = G.scan({"TOYP": [_allele(pos, ref, alt)]}, "grch38", models={"TOYP": model})
    assert out["lifted_from"] is None and out["left_out"] is None
    (row,) = out["genes"]["TOYP"]["rare"]
    assert "grch38" not in row and row["pos"] == pos, "no second coordinate, no genome needed"


def test_without_the_lift_table_a_commercial_build_gives_a_file_on_the_older_build_one_sentence_and_no_list(tmp_path, monkeypatch, toy):
    """The table is derived from a UCSC chain file whose terms allow non-commercial use only; the commercial export leaves it out (core/data_licence.py, grch37_gene_lift)."""
    from risk import grch37_lift
    s, model = toy
    _write_tables(tmp_path, [(100, "A", "G", "0.0002")])
    monkeypatch.setattr(NV, "REFERENCE_DIR", tmp_path)
    assert grch37_lift.table_available() is True, "the vendored table is here"
    monkeypatch.setattr(grch37_lift, "TABLE", tmp_path / "left_out.tsv.gz")
    assert grch37_lift.table_available() is False
    out = G.scan({"TOYP": [_file_allele(130, s[130], "A" if s[130] != "A" else "C")]}, "grch37", models={"TOYP": model}, fasta=_fasta(tmp_path, s))
    assert out["available"] is False and "genes" not in out
    assert out["reason"] == ("this file is GRCh37, and the table that moves its positions to GRCh38 is not in this build "
                             "(it is derived from a UCSC chain file whose terms allow non-commercial use only, so a commercial build leaves it out)")
    # a file on the newer build never needed it
    pos, ref, alt = _substitution(s, model, "missense_variant")
    _write_tables(tmp_path / "newer", [(pos, ref, alt, "0.00005")])
    monkeypatch.setattr(NV, "REFERENCE_DIR", tmp_path / "newer")
    assert G.scan({"TOYP": [_allele(pos, ref, alt)]}, "grch38", models={"TOYP": model})["available"] is True
