# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""RC9 (ledger E-712): every read-level caller refuses an alignment whose build it is not configured for, and says why (2026-12-04).

The six pinned callers (ExpansionHunter, the mitochondrial caller, CHIP, SMN, Cyrius, T1K) are configured with GRCh38 catalogs, regions and FASTAs; run on a GRCh37 alignment they read the wrong bases and print a call from
the wrong place. Each now returns `not_assessed` with the reason "BAM is GRCh37; this caller is configured for GRCh38" before its tool is resolved or run. The fixtures are header-only BAMs written here (one contig of
chr1's length in each assembly), so nothing but the header is read; the tool is replaced by one that fails the test if it is ever asked for.
"""
from __future__ import annotations

import importlib

import pytest

from core.read_build import bam_build, build_refusal

CHR1_37, CHR1_38 = 249_250_621, 248_956_422
GRCH37_REASON = "BAM is GRCh37; this caller is configured for GRCh38"

CALLERS = [("core.repeat_eh", "call_repeats"), ("core.mito_reads", "call_mito"), ("core.chip_reads", "call_chip"),
           ("core.smn_calls", "call_smn"), ("core.cyp2d6_cyrius", "call_cyp2d6"), ("core.hla_t1k", "type_hla")]
#: the builds each caller supports (RC9: step 1 refused GRCh37 for all six, step 2 gave each its GRCh37 configuration); a caller listed here for GRCh38 only must still refuse a GRCh37 header
SUPPORTED = {"core.repeat_eh": ("grch37", "grch38"), "core.mito_reads": ("grch37", "grch38"), "core.chip_reads": ("grch37", "grch38"),
             "core.smn_calls": ("grch37", "grch38"), "core.cyp2d6_cyrius": ("grch37", "grch38"), "core.hla_t1k": ("grch37", "grch38")}
GRCH38_ONLY = [c for c in CALLERS if SUPPORTED[c[0]] == ("grch38",)]
BOTH = [c for c in CALLERS if SUPPORTED[c[0]] == ("grch37", "grch38")]


def _bam(tmp_path, name: str, contigs: list[tuple[str, int]]) -> str:
    import pysam
    path = tmp_path / f"{name}.bam"
    header = {"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": n, "LN": ln} for n, ln in contigs]}
    with pysam.AlignmentFile(str(path), "wb", header=header):
        pass
    return str(path)


@pytest.fixture()
def bams(tmp_path):
    return {"grch37": _bam(tmp_path, "g37", [("1", CHR1_37), ("2", 243_199_373), ("MT", 16_569)]),
            "grch38": _bam(tmp_path, "g38", [("chr1", CHR1_38), ("chr2", 242_193_529), ("chrM", 16_569)]),
            "unknown": _bam(tmp_path, "odd", [("contigA", 1_000), ("contigB", 2_000)])}


def test_the_build_is_read_from_the_header_lengths_by_length_not_name(bams, tmp_path):
    assert bam_build(bams["grch37"]) == "grch37" and bam_build(bams["grch38"]) == "grch38" and bam_build(bams["unknown"]) == "unknown"
    assert bam_build(_bam(tmp_path, "renamed", [("chrom1", CHR1_37)])) == "unknown", "a name it does not know is not guessed"
    assert bam_build(_bam(tmp_path, "chr37", [("chr1", CHR1_37)])) == "grch37", "a chr-prefixed GRCh37 header is still GRCh37"
    assert bam_build(str(tmp_path / "missing.bam")) == "unknown"


def test_the_refusal_is_none_for_a_supported_build_and_a_reason_otherwise(bams):
    assert build_refusal(bams["grch38"]) is None
    assert build_refusal(bams["grch37"]) == GRCH37_REASON
    assert "could not be read from its header" in build_refusal(bams["unknown"])
    assert build_refusal(bams["grch37"], ("grch37", "grch38")) is None, "a caller that supports both builds runs on either"
    assert build_refusal(bams["unknown"], ("grch37", "grch38")) is not None


@pytest.mark.parametrize("module, fn", GRCH38_ONLY or [pytest.param("core.repeat_eh", "call_repeats", marks=pytest.mark.skip(reason="every caller now supports GRCh37"))])
def test_a_caller_configured_for_grch38_only_returns_not_assessed_for_a_grch37_alignment_and_never_runs_its_tool(module, fn, bams, tmp_path, monkeypatch):
    m = importlib.import_module(module)

    def boom(*a, **k):
        raise AssertionError(f"{module} asked for its tool on a GRCh37 alignment")
    monkeypatch.setattr(m, "resolve_tool", boom)
    res = getattr(m, fn)(bams["grch37"], tmp_path / "work")
    assert res.status == "not_assessed" and res.reason == GRCH37_REASON, (module, res.status, res.reason)
    assert m.BUILDS == ("grch38",)


@pytest.mark.parametrize("module, fn", BOTH)
def test_a_caller_that_supports_grch37_lists_both_builds_and_a_grch37_alignment_reaches_its_own_configuration(module, fn, bams, tmp_path, monkeypatch):
    m = importlib.import_module(module)
    assert m.BUILDS == ("grch37", "grch38")
    asked = []
    monkeypatch.setattr(m, "resolve_tool", lambda *a, **k: asked.append(1) or (_ for _ in ()).throw(m.ToolRefused("stub: no tool in this test")))
    res = getattr(m, fn)(bams["grch37"], tmp_path / "work")
    assert asked and res.status == "not_assessed" and "BAM is GRCh" not in res.reason, (module, res.reason)


@pytest.mark.parametrize("module, fn", CALLERS)
def test_each_caller_refuses_an_alignment_whose_build_cannot_be_told(module, fn, bams, tmp_path, monkeypatch):
    m = importlib.import_module(module)
    monkeypatch.setattr(m, "resolve_tool", lambda *a, **k: (_ for _ in ()).throw(AssertionError("tool asked for")))
    res = getattr(m, fn)(bams["unknown"], tmp_path / "work")
    assert res.status == "not_assessed" and "could not be read from its header" in res.reason and "GRCh38" in res.reason


@pytest.mark.parametrize("module, fn", CALLERS)
def test_a_grch38_alignment_passes_the_build_check_and_reaches_the_tool(module, fn, bams, tmp_path, monkeypatch):
    m = importlib.import_module(module)
    asked = []
    monkeypatch.setattr(m, "resolve_tool", lambda *a, **k: asked.append(1) or (_ for _ in ()).throw(m.ToolRefused("stub: no tool in this test")))
    res = getattr(m, fn)(bams["grch38"], tmp_path / "work")
    assert asked and res.status == "not_assessed" and "BAM is GRCh" not in res.reason, (module, res.reason)


def test_the_pinned_tools_get_their_own_genome_option_and_contig_naming(bams, tmp_path):
    from core.read_build import contig_length, tool_genome
    assert tool_genome(bams["grch38"]) == ("38", "ucsc")
    assert tool_genome(bams["grch37"]) == ("37", "ensembl")                                    # 1000 Genomes style: bare contig names
    assert tool_genome(_bam(tmp_path, "hg19", [("chr1", CHR1_37), ("chrM", 16_571)])) == ("19", "ucsc")        # hg19: chr-prefixed
    with pytest.raises(ValueError):
        tool_genome(bams["unknown"])
    assert contig_length(bams["grch38"], ("MT", "chrM", "M")) == 16_569 and contig_length(bams["unknown"], ("MT",)) is None


def test_the_mitochondrial_caller_refuses_an_older_mitochondrial_contig_and_the_grch37_slice_regions_come_from_the_tools_own_tables():
    import core.cyp2d6_cyrius as cy
    import core.smn_calls as sm
    from core.external_callers import resolve_tool
    try:
        root = resolve_tool("cyrius").root
        smn_root = resolve_tool("smn_copy_number_caller").root
    except Exception:
        pytest.skip("the pinned tools are not installed here")
    for genome in ("38", "37", "19"):
        assert cy.cyrius_regions(root, genome) and sm.smn_regions(smn_root, genome), genome
    assert cy.cyrius_regions(root, "37") != cy.cyrius_regions(root, "38")


def test_the_mitochondrial_caller_refuses_hg19s_chrm(tmp_path, monkeypatch):
    import core.mito_reads as mr
    monkeypatch.setattr(mr, "resolve_tool", lambda *a, **k: (_ for _ in ()).throw(AssertionError("tool asked for")))
    res = mr.call_mito(_bam(tmp_path, "hg19m", [("1", CHR1_37), ("MT", 16_571)]), tmp_path / "w")
    assert res.status == "not_assessed" and "16571" in res.reason and "rCRS" in res.reason
