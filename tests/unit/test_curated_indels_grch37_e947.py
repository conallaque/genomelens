# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""E-947: the 12 curated tier-1 indels (CFTR F508del, W1282X, N1303K, SMPD1 R608del, CHEK2 1100delC, GJB2 35delG and 167delT, BRCA1 5382insC, NOD2 1007fs, MMP1 1G/2G, ACE I/D, CCR5 delta32) are rows of the tier-1 table on a GRCh37 callset as on GRCh38.

A reference block over one types it (hom-reference), an explicit record is matched on its normalized allele key against the hs37d5 sequence (a stand-in sequence here), and a row that did not lift is a marker listed as not read on GRCh37, never left out.
SYNTHETIC records at the public GRCh37 coordinates `data/grch37_positions.json` lifts (`curated_indels`)."""
from __future__ import annotations

import zlib

import pandas as pd
import pytest

from core import genome_input as gi
from core import grch37_positions as G37

RSIDS = {"rs113993960": "CFTR F508del", "rs121908769": "CFTR W1282X", "rs121909001": "CFTR N1303K", "rs120074118": "SMPD1 R608del", "rs555607708": "CHEK2 1100delC", "rs80338939": "GJB2 35delG", "rs80338942": "GJB2 167delT",
         "rs80357906": "BRCA1 5382insC", "rs2066847": "NOD2 1007fs", "rs1799750": "MMP1 1G/2G", "rs1799752": "ACE I/D", "rs333": "CCR5 delta32"}
HDR = ("##fileformat=VCFv4.2\n##reference=GRCh37\n##source=DeepVariant\n" + "".join(f"##contig=<ID={c}>\n" for c in range(1, 23))
       + '##ALT=<ID=*,Description="x">\n##INFO=<ID=END,Number=1,Type=Integer,Description="End">\n##FORMAT=<ID=GT,Number=1,Type=String,Description="GT">\n##FORMAT=<ID=GQ,Number=1,Type=Integer,Description="GQ">\n'
       + '##FORMAT=<ID=MIN_DP,Number=1,Type=Integer,Description="MIN_DP">\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tSAMPLE\n')


class _SparseRef:
    """A stand-in for the hs37d5 sequence: the curated indels' own REF bases where they sit, pseudo-random bases elsewhere (deterministic), so normalization has a sequence to left-align in."""

    path = "stand-in"

    def __init__(self):
        self.overlay = {}
        for _rs, (c, p, ref, _alt) in G37.curated_indels().items():
            for i, b in enumerate(ref):
                self.overlay[(c, p + i)] = b

    def contig(self, chrom):
        return str(chrom)

    def fetch(self, chrom, start0, end0):
        if end0 <= start0 or start0 < 0:
            return ""
        return "".join(self.overlay.get((str(chrom), i + 1)) or "ACGT"[zlib.crc32(f"{chrom}:{i}".encode()) % 4] for i in range(start0, end0))

    def close(self):
        pass


@pytest.fixture
def stub_reference(monkeypatch):
    import core.paths
    import core.variant_norm as vn
    monkeypatch.setattr(vn, "Reference", lambda *_a, **_k: _SparseRef())
    monkeypatch.setattr(core.paths, "reference_fasta", lambda build: "stand-in")


def _frame():
    return pd.DataFrame({"chromosome": pd.Series(dtype=str), "position": pd.Series(dtype=int), "genotype": pd.Series(dtype=str)}, index=pd.Index([], name="rsid"))


def _run(tmp_path, body, build="grch37"):
    p = tmp_path / "t.vcf"
    p.write_text(HDR + body)
    return gi.enrich_and_profile_vcf(_frame(), str(p), build)


def _block(c, a, b, dp=35):
    return f"{c}\t{a}\t.\tN\t<*>\t0\t.\tEND={b}\tGT:GQ:MIN_DP\t0/0:60:{dp}\n"


def test_every_curated_indel_lifts_to_grch37_and_none_is_unmapped():
    got = G37.curated_indels()
    assert set(got) == set(RSIDS) and G37.curated_indels_unmapped() == []
    for rs, (c, p, ref, alt) in got.items():
        assert c and p > 0 and ref and alt and ref != alt, rs


@pytest.mark.parametrize("rs", sorted(RSIDS))
def test_a_reference_block_over_the_site_types_the_row_hom_reference(tmp_path, rs):
    c, p, ref, _alt = G37.curated_indel(rs)
    df, _prof = _run(tmp_path, _block(c, p - 40, p + len(ref) + 60))
    assert rs in df.index and df.loc[rs, "source"] == "wgs_refblock" and df.loc[rs, "alt_dosage"] == 0, RSIDS[rs]


@pytest.mark.parametrize("rs", sorted(RSIDS))
def test_an_explicit_heterozygous_record_is_matched_and_typed(tmp_path, stub_reference, rs):
    c, p, ref, alt = G37.curated_indel(rs)
    df, prof = _run(tmp_path, f"{c}\t{p}\t.\t{ref}\t{alt},<*>\t50\tPASS\t.\tGT:GQ:MIN_DP\t0/1:50:30\n")
    assert not prof.get("indel_matching_disabled")
    assert rs in df.index and df.loc[rs, "source"] == "wgs" and float(df.loc[rs, "alt_dosage"]) == 1.0, RSIDS[rs]


def test_one_base_blocks_that_run_across_the_event_type_it_and_a_gap_does_not(tmp_path):
    rs = "rs120074118"                                              # SMPD1 R608del, REF of four bases
    c, p, ref, _alt = G37.curated_indel(rs)
    contiguous = _block(c, p - 5, p) + _block(c, p + 1, p + 1) + _block(c, p + 2, p + len(ref) + 20)
    df, _ = _run(tmp_path, contiguous)
    assert df.loc[rs, "source"] == "wgs_refblock" and df.loc[rs, "depth"] == 35
    df, _ = _run(tmp_path, _block(c, p - 5, p) + _block(c, p + 2, p + len(ref) + 20))        # one base of the event is covered by nothing
    assert rs not in df.index or df.loc[rs, "source"] != "wgs_refblock"
    df, _ = _run(tmp_path, _block(c, p - 5, p) + f"{c}\t{p + 1}\t.\tG\tA\t40\tPASS\t.\tGT:GQ:MIN_DP\t0/1:40:30\n" + _block(c, p + 2, p + 30))   # a variant inside the event's bases
    assert rs not in df.index or df.loc[rs, "source"] != "wgs_refblock"


def test_the_lowest_depth_of_the_blocks_that_cover_the_event_is_the_depth_of_the_row(tmp_path):
    rs = "rs120074118"
    c, p, ref, _alt = G37.curated_indel(rs)
    df, _ = _run(tmp_path, _block(c, p - 5, p, dp=40) + _block(c, p + 1, p + len(ref) + 5, dp=22))
    assert df.loc[rs, "depth"] == 22


def test_an_indel_that_did_not_lift_is_a_marker_row_listed_as_not_read_on_grch37(tmp_path, monkeypatch):
    lifted = {k: v for k, v in G37.curated_indels().items() if k != "rs333"}
    monkeypatch.setattr(G37, "curated_indels", lambda: lifted)
    monkeypatch.setattr(G37, "curated_indels_unmapped", lambda: [{"rsid": "rs333", "why": "the event does not map in one piece"}])
    gi._ci.lifted_indel_rsids.cache_clear()
    try:
        df, prof = _run(tmp_path, _block("1", 1_000_000, 1_000_100))
    finally:
        gi._ci.lifted_indel_rsids.cache_clear()
    assert df.loc["rs333", "source"] == "wgs_unreconciled" and df.loc["rs333", "genotype"] is None
    assert prof["indel_not_read_on_grch37"] == [{"rsid": "rs333", "why": "not read on GRCh37: the event does not map in one piece"}]


def test_grch38_is_unchanged(tmp_path):
    """A block over a curated indel still types it on GRCh38 from the coordinate registry, and no GRCh37 table is read."""
    from core.rsid_coordinates import lookup
    c = lookup("rs113993960")
    df, prof = _run(tmp_path, _block(str(c.chrom), int(c.pos) - 40, int(c.pos) + 60), build="grch38")
    assert df.loc["rs113993960", "source"] == "wgs_refblock" and "indel_not_read_on_grch37" not in prof and "_pending_lifted_indels" not in prof
