# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""A gnomAD table keyed on the other build is refused with the command that installs the right one (ledger E-872, 2026-12-06).

The refusal told every predictor's user to run `python setup.py --predictors --build <build>`. For AlphaMissense that is right. For gnomAD it was not: `--predictors` installs the AlphaMissense table of the
build but only the GRCh38 gnomAD table, so a person with a GRCh37 genome who followed the program's own message never got the GRCh37 table. `python setup.py --gnomad --build grch37` (E-876) does. The gnomAD
refusal now names that command; the sentence for every other predictor is unchanged, character for character, and the reason still starts with the predictor's name (the screen's own wording reads that).

Synthetic tables only (a row or two in each, named for the build they claim).
"""
from __future__ import annotations

import re
from pathlib import Path

import pytest
from test_novel_variants import _make_am_table, _write_vcf

from risk import novel_variants as nv

pysam = pytest.importorskip("pysam")

ROOT = Path(nv.__file__).resolve().parents[1]
GNOMAD_HEAD = "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"


def _gnomad(root, name, chrom="chr1"):
    d = root / "gnomad"
    d.mkdir(parents=True, exist_ok=True)
    raw = d / name
    raw.write_text(GNOMAD_HEAD + f"{chrom}\t1000\t.\tC\tT\t.\tPASS\tAF=0.0001\n")
    pysam.tabix_index(str(raw), preset="vcf", force=True)                    # writes <name>.gz and its index


def _tsv(root, subdir, name, row):
    d = root / subdir
    d.mkdir(parents=True, exist_ok=True)
    raw = d / name[:-3]
    raw.write_text(row)
    pysam.tabix_compress(str(raw), str(d / name), force=True)
    pysam.tabix_index(str(d / name), seq_col=0, start_col=1, end_col=1, force=True)
    raw.unlink()


def _predictor(name):
    return next(p for p in nv._registry() if p.name == name)


@pytest.fixture
def ref(tmp_path, monkeypatch):
    monkeypatch.setattr(nv, "REFERENCE_DIR", tmp_path)
    return tmp_path


def test_a_grch38_gnomad_table_refused_for_a_grch37_genome_names_the_gnomad_command(ref):
    _gnomad(ref, "gnomad.af_only.hg38.vcf")
    p = _predictor("gnomAD")
    assert p.resolve("grch37") is False
    assert p.reject_reason == ("gnomAD table on disk is keyed on grch38 but the input genome is grch37; refusing to score coordinates against the wrong build "
                               "(run `python setup.py --gnomad --build grch37`)")


def test_a_grch37_gnomad_table_refused_for_a_grch38_genome_names_the_gnomad_command_for_grch38(ref):
    _gnomad(ref, "gnomad.af_only.b37.vcf", chrom="1")
    p = _predictor("gnomAD")
    assert p.resolve("grch38") is False
    assert p.reject_reason == ("gnomAD table on disk is keyed on grch37 but the input genome is grch38; refusing to score coordinates against the wrong build "
                               "(run `python setup.py --gnomad --build grch38`)")


def test_every_other_predictors_refusal_is_unchanged_character_for_character(ref):
    _make_am_table(ref, [("1", "1000", "C", "T", "0.97", "likely_pathogenic")])                    # AlphaMissense_hg38.tsv.gz
    p = _predictor("AlphaMissense")
    assert p.resolve("grch37") is False
    assert p.reject_reason == ("AlphaMissense table on disk is keyed on grch38 but the input genome is grch37; refusing to score coordinates against the wrong build "
                               "(run `python setup.py --predictors --build grch37`)")
    _tsv(ref, "revel", "revel_hg19.tsv.gz", "1\t1000\tC\tT\t0.5\n")
    r = _predictor("REVEL")
    assert r.resolve("grch38") is False
    assert r.reject_reason == ("REVEL table on disk is keyed on grch37 but the input genome is grch38; refusing to score coordinates against the wrong build "
                               "(run `python setup.py --predictors --build grch38`)")


def test_the_reason_still_starts_with_the_predictors_name_and_a_table_that_names_no_build_is_still_accepted(ref):
    _gnomad(ref, "gnomad.af_only.hg38.vcf")
    p = _predictor("gnomAD")
    assert not p.resolve("grch37") and p.reject_reason.startswith("gnomAD")
    (ref / "gnomad" / "gnomad.af_only.hg38.vcf.gz").rename(ref / "gnomad" / "gnomad_sites.vcf.gz")
    (ref / "gnomad" / "gnomad.af_only.hg38.vcf.gz.tbi").rename(ref / "gnomad" / "gnomad_sites.vcf.gz.tbi")
    assert p.resolve("grch37") is True and p.reject_reason == ""                          # unverifiable is not wrong: unchanged


def test_the_hint_names_options_and_a_build_that_setup_py_accepts():
    src = (ROOT / "setup.py").read_text()
    assert 'add_argument("--gnomad"' in src
    choices = re.search(r'add_argument\("--build", choices=\(([^)]*)\)', src)
    assert choices, "setup.py no longer declares --build with choices"
    accepted = set(re.findall(r'"([^"]+)"', choices.group(1)))
    assert {"grch37", "grch38"} <= accepted


def test_the_screen_still_reads_the_refusal_as_a_gnomad_refusal_and_quotes_the_new_hint(ref):
    d = ref / "alphamissense"
    d.mkdir(parents=True)
    raw = d / "AlphaMissense_hg19.tsv"
    raw.write_text("chr1\t1000\tC\tT\thg19\tU1\tT1\tp.X\t0.97\tpathogenic\n")
    pysam.tabix_compress(str(raw), str(raw) + ".gz", force=True)
    pysam.tabix_index(str(raw) + ".gz", seq_col=0, start_col=1, end_col=1, force=True)
    raw.unlink()
    _gnomad(ref, "gnomad.af_only.hg38.vcf")
    res = nv.analyze_novel_variants(_write_vcf(ref, [("1", 1000, "C", "T", "0/1")]), "grch37")
    assert res["frequency_screen_performed"] is False
    assert any(x.startswith("gnomAD table on disk is keyed on grch38") and "`python setup.py --gnomad --build grch37`" in x for x in res["dropped_build_mismatch"])
    assert "the GRCh38 gnomAD table on disk was refused" in res["frequency_screen_reason"]
