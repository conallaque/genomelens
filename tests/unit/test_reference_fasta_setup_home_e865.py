# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""E-865: the reference FASTA is found under the setup home (`GENOMELENS_HOME`) of the alignment's build, not beside the code (RC9, 2026-12-05).

`core/variant_norm.py` and `core/reads.py` looked for reference/genome/GRCh38.fa next to the code and ignored GENOMELENS_HOME, so an installed copy printed "Carrier indel matching disabled" with the FASTA sitting in its setup home. One function, `core.paths.reference_fasta(build)`, now answers for both builds.
"""
from __future__ import annotations

import pytest

from core import paths


def test_the_fasta_of_each_build_is_under_the_setup_home(tmp_path, monkeypatch):
    monkeypatch.setenv("GENOMELENS_HOME", str(tmp_path))
    assert paths.reference_fasta("grch38") == tmp_path / "reference" / "genome" / "GRCh38.fa"
    assert paths.reference_fasta("GRCh37") == tmp_path / "reference" / "genome" / "hs37d5.fa"
    with pytest.raises(KeyError):
        paths.reference_fasta("grch36")


def test_without_a_home_it_is_this_checkout(monkeypatch):
    monkeypatch.delenv("GENOMELENS_HOME", raising=False)
    assert paths.reference_fasta("grch38") == paths.SCRIPT_DIR / "reference" / "genome" / "GRCh38.fa"


def test_the_normalizer_honors_a_home_set_after_import(tmp_path, monkeypatch):
    from core import variant_norm
    monkeypatch.setenv("GENOMELENS_HOME", str(tmp_path))
    assert variant_norm._default_fasta() == str(tmp_path / "reference" / "genome" / "GRCh38.fa")
    with pytest.raises(variant_norm.NormalizationError, match=str(tmp_path).replace("\\", "/")[:30]):       # an empty home: the error names the home's path, not a path beside the code
        variant_norm.Reference()


def test_the_read_source_looks_for_the_fasta_of_its_own_build_under_the_home(tmp_path, monkeypatch):
    pysam = pytest.importorskip("pysam")
    from core.reads import ReadSource
    monkeypatch.setenv("GENOMELENS_HOME", str(tmp_path))
    d = tmp_path / "reference" / "genome"
    d.mkdir(parents=True)
    seen = []
    real = pysam.FastaFile
    monkeypatch.setattr(pysam, "FastaFile", lambda p: seen.append(p) or (_ for _ in ()).throw(OSError("stand-in")))
    for build, name in (("grch38", "GRCh38.fa"), ("grch37", "hs37d5.fa")):
        (d / name).write_text(">1\nA\n")
        (d / (name + ".fai")).write_text("1\t1\t3\t1\t2\n")
        src = ReadSource.__new__(ReadSource)
        src.build = build
        src.contig_len = {}
        assert src.reference_bases("1", 0, 1) is None
        assert seen[-1] == str(d / name), (build, seen)
    pysam.FastaFile = real
