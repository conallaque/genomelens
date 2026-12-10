# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""RC9 step 2 (ledger E-713): the read-level callers have a GRCh37 configuration, pinned FASTA included, and the cross-build record shows they agree on the same public sample (2026-12-04).

What is checked here without any alignment: the GRCh37 CHIP exon table is the GRCh38 one moved by one constant per exon (and agrees with the two FASTAs where they are installed); the ExpansionHunter catalog and extra locus for
GRCh37; the T1K window; the pinned hs37d5 entry in setup (its decoder reproduces a stream that ends in stray bytes); and the committed record of the six callers on HG002's GRCh37 and GRCh38 alignments.
"""
from __future__ import annotations

import gzip
import json
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[2]


def test_the_chip_exon_table_for_grch37_is_the_grch38_one_moved_by_one_offset_per_exon():
    d37 = json.loads((ROOT / "data/chip/chip_regions_grch37.json").read_text())
    d38 = json.loads((ROOT / "data/chip/chip_regions_grch38.json").read_text())
    assert d37["build"] == "GRCh37" and set(d37["genes"]) == set(d38["genes"]) and not d37["unmapped"]
    assert d37["intervals"] == sum(len(g["cds"]) for g in d38["genes"].values()) == 1237
    for sym, g in d37["genes"].items():
        g38 = d38["genes"][sym]
        assert g["chrom"] == g38["chrom"] and g["transcript"] == g38["transcript"] and g["strand"] == g38["strand"], sym
        for (a37, b37), (a38, b38), off in zip(g["cds"], g38["cds"], g["offset_to_grch38"], strict=True):
            assert (a37 + off, b37 + off) == (a38, b38), sym
    assert 0 < len(d37["reference_differences"]) <= 3 and {r["gene"] for r in d37["reference_differences"]} == {"ASXL1", "BCORL1", "KRAS"}


@pytest.mark.skipif(not (Path(__import__("os").environ.get("GENOMELENS_PUBLIC_DATA", "/nonexistent-public-data")) / "validation-public/ref-hs37d5/hs37d5.fa").is_file() or not (Path(__import__("os").environ.get("GENOMELENS_PUBLIC_DATA", "/nonexistent-public-data")) / "reference/genome/GRCh38.fa").is_file(),
                    reason="the hs37d5 and GRCh38 FASTAs are not installed here")
def test_every_grch37_exon_interval_has_the_grch38_bases_but_for_the_recorded_differences():
    import pysam
    d37 = json.loads((ROOT / "data/chip/chip_regions_grch37.json").read_text())
    d38 = json.loads((ROOT / "data/chip/chip_regions_grch38.json").read_text())
    f37 = pysam.FastaFile(str(Path(__import__("os").environ.get("GENOMELENS_PUBLIC_DATA", "/nonexistent-public-data")) / "validation-public/ref-hs37d5/hs37d5.fa"))
    f38 = pysam.FastaFile(str(Path(__import__("os").environ.get("GENOMELENS_PUBLIC_DATA", "/nonexistent-public-data")) / "reference/genome/GRCh38.fa"))
    n_diff = 0
    for sym, g in list(d37["genes"].items()):
        for (a37, b37), (a38, b38) in zip(g["cds"], d38["genes"][sym]["cds"], strict=True):
            s37, s38 = f37.fetch(g["chrom"], a37 - 1, b37).upper(), f38.fetch(g["chrom"], a38 - 1, b38).upper()
            assert len(s37) == len(s38)
            n_diff += sum(x != y for x, y in zip(s37, s38, strict=True))
    assert n_diff == sum(len(r["grch37_positions"]) for r in d37["reference_differences"]) == 3


def test_a_grch37_call_is_looked_up_in_gnomad_at_its_grch38_position_by_the_exons_offset():
    from core.chip_reads import lift_lookup
    seen = []
    look = lift_lookup(lambda c, p, r, a: seen.append((c, p, r, a)) or 0.01, [("20", 31_000_000, 31_000_100, 1_412_000)])
    assert look("20", 31_000_050, "A", "G") == 0.01 and seen == [("20", 32_412_050, "A", "G")]
    assert look("20", 31_000_140, "A", "G") == 0.01, "within reach of the exon (splice sites and padding)"
    assert look("20", 40_000_000, "A", "G") is None and look("7", 31_000_050, "A", "G") is None, "no exon nearby: no frequency, never a guess"
    assert lift_lookup(None, [("20", 1, 2, 3)]) is None


def test_the_repeat_caller_has_a_grch37_catalog_and_the_extra_locus_moved_with_its_tract():
    import core.repeat_eh as eh
    root = Path(__import__("os").environ.get("GENOMELENS_PUBLIC_DATA", "/nonexistent-public-data")) / "tools/expansion_hunter-v5.0.0"
    assert eh.default_reference("grch37").name == "hs37d5.fa" and eh.default_reference("grch38").name == "GRCh38.fa"
    assert [e["ReferenceRegion"] for e in eh.extra_loci("grch37")] == ["2:176957786-176957831"] and [e["ReferenceRegion"] for e in eh.extra_loci()] == ["2:176093058-176093103"]
    assert eh.catalog_path(root, "grch37").parts[-2] == "grch37" and eh.catalog_path(root, "grch38").parts[-2] == "grch38"
    if not root.is_dir():
        pytest.skip("ExpansionHunter is not installed here")
    c37, c38 = eh.load_catalog(root, "grch37"), eh.load_catalog(root, "grch38")
    assert {e["LocusId"] for e in c38} - {e["LocusId"] for e in c37} == {"NOTCH2NL"}, "the pinned tool's GRCh37 catalog has no NOTCH2NL"
    assert next(e for e in c37 if e["LocusId"] == "HOXD13")["ReferenceRegion"] == "2:176957786-176957831"


def test_the_t1k_window_follows_the_build():
    import core.hla_t1k as t
    assert t.MHC_BY_BUILD["grch38"] == t.MHC and t.MHC_BY_BUILD["grch37"][0] == "6" and t.MHC_BY_BUILD["grch37"][1] < t.MHC[1]


def test_the_pinned_hs37d5_entry_has_a_size_two_hashes_a_layout_and_a_decoder_that_ignores_trailing_bytes(tmp_path):
    import importlib

    S = importlib.import_module("setup")
    assert S.GENOME37_GZ_BYTES == 901_788_727 and len(S.GENOME37_GZ_SHA256) == 64 and len(S.GENOME37_SHA256) == 64 and S.GENOME37_EXPECT == {"n_sequences": 86, "chr1_length": 249250621}
    assert S.GENOME37_URL.startswith("https://1000genomes.s3.amazonaws.com/technical/reference/phase2_reference_assembly_sequence/hs37d5")
    payload = b">1\nACGT\n" * 5000
    g = tmp_path / "x.gz"
    g.write_bytes(gzip.compress(payload) + gzip.compress(b">2\nTTTT\n") + b"\x01|\x00stray")
    S._gunzip_ignoring_trailing_bytes(g, tmp_path / "x.fa")
    assert (tmp_path / "x.fa").read_bytes() == payload + b">2\nTTTT\n"


def test_the_committed_cross_build_record_shows_the_callers_agreeing_on_the_same_public_sample():
    f = sorted((ROOT / "validation").glob("grch37_callers_hg002_*.json"))
    assert f
    doc = json.loads(f[-1].read_text())
    assert doc["sample"] == "HG002" and "GRCh37" in doc["builds"] and "GRCh38" in doc["builds"]
    agree = doc["agreement"]
    assert agree["cyrius"]["agree"] and agree["smn"]["agree"] and agree["t1k"]["agree"] and agree["mito"]["agree"]
    assert agree["eh"]["loci_compared"] >= 29 and agree["eh"]["differences"] <= 3
    assert agree["chip"]["agree"]


def test_the_committed_consumer_record_shows_the_open_alignment_consumers_agreeing_across_builds_and_names_the_gaps():
    rec = json.loads(next(iter(sorted((ROOT / "validation").glob("grch37_consumers_hg002_*.json")))).read_text())
    t = rec["tier1_no_call_reads"]
    assert t["counted_on_both"] >= 800 and t["genotype_agree"] == t["counted_on_both"] and t["disagree"] == []
    assert "rs6025" in t["counted_only_grch38"] and len(t["counted_only_grch38"]) == 14
    assert all(v["match"] for v in rec["whole_gene_depth"].values()) and set(rec["whole_gene_depth"]) == {"HNF1B", "WT1", "DBT", "LRIG2", "GREB1L"}
    assert rec["carrier_callability"]["state_agree"] >= rec["carrier_callability"]["common"] - 1 and rec["carrier_callability"]["only_grch38"] == ["rs6025"]
    assert rec["ancient_dna_markers"]["copies_agree"] == rec["ancient_dna_markers"]["markers"] == 14
    assert rec["allergy_indels"]["copies_agree"] == rec["allergy_indels"]["loci"] == 4
    assert all(v["match"] for v in rec["insert_size"].values())
    md = (ROOT / "validation" / "grch37_callers_hg002_2026-12-04.md").read_text()
    for consumer in ("Tier-1 no-call reads", "Whole-gene depth", "Carrier-panel callability", "Ancient-DNA markers", "Allergy indel loci", "Insert-size repeat estimates"):
        assert consumer in md
