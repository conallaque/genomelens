# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The backbone builder's guards, especially the ones about spending network.

An earlier attempt streamed ~10 GB of 1000 Genomes with no size estimate and
had to be killed. These tests pin the properties that make that impossible to
repeat by accident, plus the two correctness invariants -- allele identity and
a present AF -- that decide whether the resulting ROH call means anything.

Nothing here touches the network: every test runs against the argument parser,
the estimator, or a synthetic shard on disk.
"""

import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parent.parent.parent
sys.path.insert(0, str(ROOT / "tools"))

import build_roh_backbone as B  # noqa: E402


# ── network discipline ────────────────────────────────────────────────────
def test_there_is_no_whole_genome_flag():
    """A whole-genome pull is ~3-4h and must be a sequence of explicit
    per-chromosome decisions, not one flag someone types at midnight."""
    parser_opts = set()
    import argparse
    ap = argparse.ArgumentParser()
    # reconstruct by introspecting main's parser through a failed parse
    with pytest.raises(SystemExit):
        B.main(["--all"])
    src = (ROOT / "tools" / "builders" / "build_roh_backbone.py").read_text()
    assert '"--all"' not in src and "'--all'" not in src
    assert '--chrom", required=True' in src, "chromosome must be mandatory"
    del parser_opts, ap


def test_chrom_is_required():
    with pytest.raises(SystemExit):
        B.main([])


def test_the_default_is_estimate_only_and_downloads_nothing(monkeypatch):
    """Running without --execute must not open a socket. Enforced by making
    the build path explode if it is reached."""
    def _boom(*a, **k):
        raise AssertionError("build_shard reached without --execute")
    monkeypatch.setattr(B, "build_shard", _boom)
    assert B.main(["--chrom", "22"]) == 0


def test_execute_reaches_the_build_path(monkeypatch):
    """Vacuity guard for the test above: --execute must actually build, or
    that test proves nothing."""
    calls = []
    monkeypatch.setattr(B, "build_shard",
                        lambda *a, **k: calls.append(a) or Path("x"))
    assert B.main(["--chrom", "22", "--execute"]) == 0
    assert calls, "--execute did not reach build_shard"


# ── the estimate is calibrated against measurement, not idealized ─────────
def test_the_estimate_brackets_the_measured_chr22_yield():
    """chr22 at 15 kb measured 2,264 markers. A uniform-density model predicts
    3,387 -- 50% high, because the acrocentric short arm carries almost no
    common variation. The estimate must bracket the real number rather than
    quote the optimistic one."""
    est = B.estimate("22", 15_000)
    lo, hi = (est["markers_after_thinning_low"],
              est["markers_after_thinning_max"])
    assert lo <= 2264 <= hi, f"measured 2,264 outside predicted {lo}-{hi}"
    assert lo < hi, "a range whose ends are equal is a point estimate"


def test_every_chromosome_can_be_estimated():
    for chrom in B.CHROM_LENGTHS:
        est = B.estimate(chrom, 15_000)
        assert est["approx_seconds"] > 0
        assert est["markers_after_thinning_low"] > 0


# ── correctness invariants ────────────────────────────────────────────────
def test_a_missing_shard_raises_rather_than_returning_empty(tmp_path):
    """An empty marker set makes a chromosome look interrogated-and-clear
    instead of unbuilt. Those must not be the same return value."""
    with pytest.raises(FileNotFoundError, match="unbuilt|not.*built|--execute"):
        B.load_backbone("22", shard_dir=tmp_path)


def test_a_shard_round_trips_with_af_present(tmp_path):
    (tmp_path / "chr22.tsv").write_text(
        "# header\n#chrom\tpos\tref\talt\taf\n"
        "22\t10510000\tA\tG\t0.42\n22\t10525000\tC\tT\t0.31\n")
    rows = B.load_backbone("22", shard_dir=tmp_path)
    assert len(rows) == 2
    assert rows[0] == {"chrom": "22", "pos": 10510000, "ref": "A",
                       "alt": "G", "af": 0.42}
    assert all(isinstance(r["af"], float) for r in rows), (
        "bcftools roh --AF-dflt defaults to [skip], so a marker reaching the "
        "HMM without a usable AF is silently dropped from the model")


def test_the_af_band_excludes_rare_markers():
    """Rare variants add sites without adding information to a homozygosity
    HMM. The band is declared, not incidental."""
    assert 0 < B.AF_MIN < 0.5 < B.AF_MAX < 1
    assert B.AF_MIN == 0.10 and B.AF_MAX == 0.90


def test_the_source_uses_unprefixed_contig_names():
    """This source names contigs `22`, not `chr22`. Passing the wrong form
    returns an empty region silently -- indistinguishable from a chromosome
    with no common variation."""
    assert "/ALL.chr{chrom}." in B.SOURCE_URL, "filename is chr-prefixed"
    src = (ROOT / "tools" / "builders" / "build_roh_backbone.py").read_text()
    assert "-r {chrom}" in src, "region argument must NOT be chr-prefixed"


def test_thinning_is_physical_and_the_ld_bias_is_recorded():
    """LD-pruning against the sample's own genotypes contaminates the test.
    Distance thinning leaves residual LD, which biases ROH calls UP -- that
    direction must be written down, not left for a reader to rediscover."""
    doc = B.__doc__ or ""
    assert "LD-prune" in doc or "LD prun" in doc
    assert "UP" in doc, "the direction of the residual-LD bias must be stated"


# ── the install gates ─────────────────────────────────────────────────────
#: chr22 built cleanly: measured yield at 15 kb thinning, reaching the far end.
_GOOD = dict(kept=2264, last_pos=50_600_000, seen=98_000, dropped_ref=10,
             thin_bp=15_000)


def test_a_clean_chr22_shard_is_accepted():
    """Vacuity guard. If the gates rejected a good shard they would be
    useless, and every rejection test below would pass for the wrong reason."""
    assert B.shard_problems("22", **_GOOD) == []


def test_a_stream_that_died_mid_chromosome_is_rejected():
    """THE ONE THAT MATTERS. A truncated stream renames to a complete-looking
    shard and every downstream F_ROH is then computed on part of a
    chromosome, with nothing anywhere saying so -- a partial answer presented
    as a whole one.

    33.5 Mb is where this build was actually observed mid-stream.
    """
    bad = _GOOD | {"last_pos": 33_500_000, "kept": 1159}
    problems = B.shard_problems("22", **bad)
    assert problems, "a two-thirds shard was accepted as complete"
    assert any("truncated" in p for p in problems), problems


def test_a_shard_with_too_few_markers_is_rejected():
    assert any("outside the expected" in p
               for p in B.shard_problems("22", **(_GOOD | {"kept": 40})))


def test_a_shard_with_implausibly_many_markers_is_rejected():
    """Too many means the thinning or the AF filter stopped applying."""
    assert any("outside the expected" in p
               for p in B.shard_problems("22", **(_GOOD | {"kept": 90_000})))


def test_a_high_ref_mismatch_rate_is_reported_as_a_convention_error():
    """The FASTA names contigs `chr22` and the VCF names them `22`. Getting
    that wrong fails REF verification on nearly every marker, which must read
    as a wiring error and not as a data-quality signal."""
    bad = _GOOD | {"kept": 1200, "dropped_ref": 1064}
    problems = B.shard_problems("22", **bad)
    assert any("convention" in p for p in problems), problems


def test_the_gates_are_wired_into_the_write_path():
    """A gate that is only called from a test does not gate anything."""
    src = (ROOT / "tools" / "builders" / "build_roh_backbone.py").read_text()
    assert "problems = shard_problems(" in src
    install = src.index("partial.rename(final)\n")
    check = src.index("if problems:")
    assert check < install, (
        "the gate must run BEFORE the shard is installed, or it only reports "
        "on a file that is already live")
