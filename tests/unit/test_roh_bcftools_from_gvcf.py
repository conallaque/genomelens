# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Runs of homozygosity on a sequence callset: its genotypes at the marker backbone, read by the pinned bcftools roh (RC7 R-10 / N-05).

THE DEFECT. The ROH scan refused every sequence callset ("not assessed ... needs reference blocks or a callable-region mask"), even a
gVCF that has the blocks, and the ROH economics read "not assessed" with it.

THE PATH (risk/roh_hmm.py, the coordinator's ruling 2026-12-02). The backbone markers are genotyped from the file's own evidence (PASS
records; reference blocks at the 8x floor; a callable-regions mask for a variants-only file) and read by bcftools roh as bundled with
pysam (1.23.1, MIT/Expat), pinned. Validated on the public NA12878 DRAGEN gVCF (validation/roh_bcftools_na12878.md).

THE FIXTURE. tests/fixtures/gvcf_blocks/synthetic_chr22.g.vcf.gz: SYNTHETIC chr22 with a planted 10 Mb run at 20-30 Mb and a thin block
at 40-41 Mb (PROVENANCE.md beside it: 15,449 bytes, SHA-256 b682e14d...ecb7).
"""
from __future__ import annotations

import gzip
import hashlib
from pathlib import Path
from types import SimpleNamespace

import pytest

pytest.importorskip("pysam")

ROOT = Path(__file__).resolve().parents[2]
FIX = ROOT / "tests" / "fixtures" / "gvcf_blocks" / "synthetic_chr22.g.vcf.gz"
RUN = (20_000_001, 30_000_000)


def test_the_fixture_is_the_one_its_provenance_names():
    assert hashlib.sha256(FIX.read_bytes()).hexdigest() == "b682e14df89afa15b6c27b87cb6115fa0f25af356a337cba7b31be20a077ecb7"


@pytest.fixture(scope="module")
def result():
    from risk.roh_hmm import detect_roh_hmm
    return detect_roh_hmm(str(FIX), "grch38")


def test_the_gvcf_is_assessed_and_the_planted_run_is_found(result):
    from risk.roh import was_assessed
    assert was_assessed(result) and result["parameters"]["tool"] == "bcftools roh 1.23.1 (pysam)"
    long_runs = [r for r in result["runs"] if r["length_mb"] >= 8]
    assert len(long_runs) == 1
    (r,) = long_runs
    assert r["chrom"] == "22" and abs(r["start_bp"] - RUN[0]) < 300_000 and abs(r["end_bp"] - RUN[1]) < 300_000
    assert result["n_long"] == 1 and result["f_roh_long"] > 0


def test_blocks_type_markers_and_a_thin_block_does_not(result):
    m = result["parameters"]["markers"]
    assert m["reference_block"] > 0 and m["record"] > 0 and m["callable_mask"] == 0
    from risk.roh_hmm import genotype_backbone
    rows, _ = genotype_backbone(str(FIX))
    assert not [p for c, p, *_ in rows if 40_000_001 <= p <= 41_000_000]      # MIN_DP 3: below the floor, never typed


def test_a_variants_only_file_with_a_mask_finds_the_same_run(tmp_path):
    from core.callable_regions import CallableRegionMask
    from risk.roh_hmm import detect_roh_hmm
    vo = tmp_path / "variants_only.vcf"
    with gzip.open(FIX, "rt") as f:
        vo.write_text("".join(ln for ln in f if ln.startswith("#") or "<NON_REF>\t.\tPASS\tEND=" not in ln))
    import pysam
    pysam.tabix_compress(str(vo), str(vo) + ".gz", force=True)
    mask = CallableRegionMask.from_intervals([("22", 10_500_000, 40_000_000), ("22", 41_000_000, 50_800_000)], name="m.bed",
                                             assembly="grch38")
    r = detect_roh_hmm(str(vo) + ".gz", "grch38", mask=mask)
    assert r["parameters"]["markers"]["callable_mask"] > 0
    assert any(x["length_mb"] >= 8 and abs(x["start_bp"] - RUN[0]) < 300_000 for x in r["runs"])


def test_a_variants_only_file_without_blocks_or_mask_is_not_assessed(tmp_path):
    from risk.roh_hmm import detect_roh_hmm
    vo = tmp_path / "variants_only.vcf"
    with gzip.open(FIX, "rt") as f:
        vo.write_text("".join(ln for ln in f if ln.startswith("#") or "<NON_REF>\t.\tPASS\tEND=" not in ln))
    import pysam
    pysam.tabix_compress(str(vo), str(vo) + ".gz", force=True)
    r = detect_roh_hmm(str(vo) + ".gz", "grch38")
    assert r["context_tier"] == "unavailable" and r["parameters"]["reason"] == "too_few_markers_genotyped"
    plain = detect_roh_hmm(str(vo), "grch38")                                # a plain-text file cannot be looked up: stated, not raised
    assert plain["context_tier"] == "unavailable" and plain["parameters"]["reason"] == "not_indexable"


def test_another_bcftools_version_is_refused_not_run(monkeypatch):
    from risk import roh_hmm
    monkeypatch.setattr(roh_hmm, "bcftools_version", lambda: "1.99")
    r = roh_hmm.detect_roh_hmm(str(FIX), "grch38")
    assert r["context_tier"] == "unavailable" and r["parameters"]["reason"] == "bcftools_not_pinned"


def test_a_build_with_no_backbone_says_so():
    from risk.roh_hmm import detect_roh_hmm
    r = detect_roh_hmm(str(FIX), "grch36")
    assert r["context_tier"] == "unavailable" and r["parameters"]["reason"] == "no_backbone_for_build" and "GRCh37 or GRCh38" in r["population_context"]


def test_the_wellness_stage_takes_this_path_for_a_sequence_callset(monkeypatch):
    import pandas as pd

    from core import assay
    from pipeline.stages.wellness import _sequence_roh
    df = pd.DataFrame({"chrom": ["22"], "pos": [1], "genotype": ["AG"]})
    df.attrs[assay.ATTR] = assay.WGS
    r = _sequence_roh(SimpleNamespace(dna_file=str(FIX)), "grch38", df, lambda *_: None)
    assert r is not None and r["parameters"]["method"] == "bcftools_roh"


def test_the_page_names_the_method(result):
    from report.pages.roh import build_roh_html
    html = build_roh_html(result)
    assert "bcftools roh 1.23.1 (pysam), a hidden Markov model" in html and "from its reference blocks" in html
    assert "Runs of homozygosity were not assessed" not in html
