# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The build a predictor table declares is read from its file name and from nothing above it (E-266).

`table_build` is the gate between a person's genome and a coordinate-keyed table: a table for the wrong build answers a question about other variants and says nothing about it. It read a build token (`hg19`, `grch37`, `b37`, ...) anywhere in the table's
FULL path, so a home folder, a drive or a temporary folder named for a build changed what every table under it declared. The first build in the token map wins, so a GRCh38 table under a folder named `hg19...` read as GRCh37: refused for a GRCh38 genome (the
screen switched itself off) and, worse, ACCEPTED for a GRCh37 genome (a GRCh38 table scored GRCh37 coordinates, with nothing in the result to say so). The documented intent is "which build a predictor table FILENAME declares", and the registry's globs
are not recursive: a table is always a file directly in `reference/<subdir>/`, so the only folders in its path are the registry's own and the ones above the reference folder, which belong to the machine, not to the table.

No test here carries a build token in its own name: pytest puts a test's name in its temporary folder, which is how this was found.
"""
from __future__ import annotations

import pathlib

import pytest
from test_novel_variants import _make_am_table, _write_vcf

from risk import novel_variants as nv

pysam = pytest.importorskip("pysam")


def test_the_name_of_a_table_is_read_and_the_folders_above_it_are_not():
    base = "/home/me/hg19-projects/b37-trials/reference"
    assert nv.table_build(f"{base}/gnomad/gnomad.af_only.hg38.vcf.gz") == "grch38", "a home folder named for the older build does not make a newer-build table older"
    assert nv.table_build(f"{base}/alphamissense/AlphaMissense_hg19.tsv.gz") == "grch37"
    assert nv.table_build(f"{base}/revel/revel_all_chromosomes.tsv.gz") is None, "a table that names no build stays silent (unverifiable) whatever its home folder is called"
    other = "/data/GRCh38_stuff/reference"
    assert nv.table_build(f"{other}/spliceai/spliceai_scores.hg19.vcf.gz") == "grch37", "and the other way round"


def test_the_same_name_declares_the_same_build_wherever_the_table_is_and_whatever_kind_of_path_it_is_given_as():
    name = "gnomad.af_only.hg38.vcf.gz"
    for path in (name, f"./{name}", f"/{name}", f"C:\\hg19\\reference\\gnomad\\{name}", f"https://example.org/hg19/b37/{name}", str(pathlib.Path("/tmp/b37") / name), pathlib.Path("/tmp/hg19") / name):
        assert nv.table_build(path) == "grch38", path
    assert nv.table_build("/tmp/hg38/gnomad.vcf.gz") is None and nv.table_build("") is None


def test_a_newer_build_table_is_not_taken_for_the_older_build_because_a_folder_above_the_reference_folder_is_named_for_it(tmp_path, monkeypatch):
    ref = tmp_path / "hg19_analysis" / "reference"
    monkeypatch.setattr(nv, "REFERENCE_DIR", ref)
    _make_am_table(ref, [("1", "1000", "C", "T", "0.97", "likely_pathogenic")])            # alphamissense/AlphaMissense_hg38.tsv.gz
    vcf = _write_vcf(tmp_path, [("1", "1000", "C", "T", "0/1")])
    older = nv.analyze_novel_variants(vcf, "grch37")
    assert older["available"] is False and "grch38" in older["reason"], "a GRCh38 table must be refused for a GRCh37 genome, whatever the folder above it is called"
    newer = nv.analyze_novel_variants(vcf, "grch38")
    assert newer["available"] is True and [p["table_build"] for p in newer["predictors_used"] if p["name"] == "AlphaMissense"] == ["grch38"]


def test_the_registry_reports_the_builds_of_the_tables_on_disk_by_their_names(tmp_path, monkeypatch):
    ref = tmp_path / "b37_home" / "reference"
    monkeypatch.setattr(nv, "REFERENCE_DIR", ref)
    _make_am_table(ref, [("1", "1000", "C", "T", "0.97", "likely_pathogenic")])
    p = next(x for x in nv._registry() if x.name == "AlphaMissense")
    assert p.resolve("grch38") is True and p.build == "grch38"
    assert p.resolve("grch37") is False and "keyed on grch38" in p.reject_reason
