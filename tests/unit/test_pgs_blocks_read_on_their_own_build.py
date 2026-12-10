# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""PGS Catalog scores read a gVCF's reference blocks with the reference base of the callset's OWN build (RC7 R-01, 2026-12-02).

THE DEFECT. The coordinate join expands a block-covered score position to "homozygous for the reference base", and took that base
from the only FASTA installed, GRCh38, whatever the callset's build. At 5,000 GRCh37 positions of PGS000018 the GRCh38 base was one
of the score's two alleles 49% of the time (chance): a GRCh37 gVCF's block positions took arbitrary doses. The join also read a block
at any depth, where every other block reader needs DEFAULT_MIN_BLOCK_DEPTH, and ignored a callable-regions mask.

THE FIX. A FASTA is used only when it is the build's (`fasta_matches_build`). For GRCh37 the base comes from the same variant's GRCh38
position in the score's GRCh38 harmonized file (`grch37_reference_codes`), and only when it is one of the variant's alleles. Blocks
are read at the depth floor; a mask gives reference where the file has no record. SYNTHETIC: made-up scoring files and sequence.
"""
from __future__ import annotations

import contextlib
import gzip
import io

import numpy as np
import pytest

from risk import pgs_catalog as P

HM = "rsID\tchr_name\tchr_position\teffect_allele\tother_allele\teffect_weight\tallelefrequency_effect\thm_rsID\thm_chr\thm_pos\n"
#: three score variants: (rsid, GRCh37 pos, GRCh38 pos, effect, other)
VARS = [("rs1", 1_000_100, 1_064_720, "G", "A"), ("rs2", 1_000_200, 1_064_820, "C", "T"), ("rs3", 1_000_300, 1_064_920, "T", "C")]
#: the true reference bases: GRCh38 at the GRCh38 positions; at the GRCh37 positions GRCh38's own sequence holds other bases
REF38 = {(1, 1_064_720): "A", (1, 1_064_820): "C", (1, 1_064_920): "G",       # rs3's GRCh38 base G is neither T nor C: refused
         (1, 1_000_100): "C", (1, 1_000_200): "G", (1, 1_000_300): "A"}        # what the old code read at GRCh37 positions


def _fake_reference_bases(_path, needed):
    out = np.zeros(len(needed), dtype=np.uint8)
    for i, k in enumerate(np.asarray(needed).tolist()):
        b = REF38.get((k // 10**9, k % 10**9))
        out[i] = P._ALLELE_CODE.get(b, 0) if b else 0
    return out


@pytest.fixture
def world(tmp_path, monkeypatch):
    for build, col in (("GRCh37", 1), ("GRCh38", 2)):
        with gzip.open(tmp_path / f"PGS999999_hmPOS_{build}.txt.gz", "wt") as f:
            f.write(f"#pgs_id=PGS999999\n#genome_build={build}\n#HmPOS_build={build}\n" + HM)
            for v in VARS:
                f.write(f"{v[0]}\t1\t{v[col]}\t{v[3]}\t{v[4]}\t0.5\t0.3\t{v[0]}\t1\t{v[col]}\n")
    monkeypatch.setattr(P, "PGS_DIR", tmp_path)
    monkeypatch.setattr(P, "CONDITIONS", {"synthetic": {"pgs_id": "PGS999999", "label": "Synthetic", "short": "SYN"}})
    monkeypatch.setattr(P, "reference_bases", _fake_reference_bases)
    monkeypatch.setattr(P, "fasta_matches_build", lambda path, build: str(build).lower() == "grch38")
    monkeypatch.setattr(P, "REFERENCE_FASTA", tmp_path / "GRCh38.fa")
    (tmp_path / "GRCh38.fa").write_text(">1\nN\n")
    return tmp_path


def _gvcf(tmp_path, depth=30, name="s.g.vcf"):
    p = tmp_path / name
    p.write_text("##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS\n"
                 f"1\t1000000\t.\tN\t<NON_REF>\t.\tPASS\tEND=1000400\tGT:MIN_DP\t0/0:{depth}\n")
    return p


def test_a_grch37_block_takes_the_variants_own_reference_base(world):
    with contextlib.redirect_stdout(io.StringIO()):
        res = P.analyze_expanded_pgs(None, vcf_path=str(_gvcf(world)), build="grch37")
    r = res["panels"]["synthetic"]
    assert r["scoring_path"] == "coordinate"
    # rs1: reference A is the OTHER allele -> dose 0; rs2: reference C is the EFFECT allele -> dose 2; rs3: refused (G is neither).
    # The old code read GRCh38's own bases at the GRCh37 positions (C, G, A) and scored all three, none of them truly.
    out = r["result"]
    assert out["coverage"]["missing"] == 1 and out["n_hom_reference"] == 2      # rs1 AA and rs2 CC: both reference homozygotes (D-A-402)
    keys = np.array(sorted(P._pack("1", v[1]) for v in VARS), dtype=np.int64)
    codes = P.grch37_reference_codes({"synthetic": P.parse_pgs_scoring_file(world / "PGS999999_hmPOS_GRCh37.txt.gz")}, keys, world / "GRCh38.fa")
    assert [P._CODE_ALLELE.get(int(c), "") for c in codes] == ["A", "C", ""]


def test_the_grch38_fasta_is_never_read_at_grch37_positions(world):
    seen = []
    orig = P.reference_bases

    def spy(path, needed):
        seen.extend(int(k) for k in np.asarray(needed).tolist())
        return orig(path, needed)
    P.reference_bases = spy
    try:
        with contextlib.redirect_stdout(io.StringIO()):
            P.analyze_expanded_pgs(None, vcf_path=str(_gvcf(world)), build="grch37")
    finally:
        P.reference_bases = orig
    assert seen and all(k % 10**9 in {v[2] for v in VARS} for k in seen)      # only GRCh38 positions were looked up


def test_a_thin_block_is_not_read_as_reference():
    keys = np.array([P._pack("1", 1_000_100)], dtype=np.int64)
    ref = np.array([P._ALLELE_CODE["A"]], dtype=np.uint8)
    import tempfile
    from pathlib import Path
    d = Path(tempfile.mkdtemp())
    with contextlib.redirect_stdout(io.StringIO()):
        a1, _ = P.build_coordinate_genotypes(_gvcf(d, depth=3), keys, ref)
        b1, _ = P.build_coordinate_genotypes(_gvcf(d, depth=30, name="ok.g.vcf"), keys, ref)
    assert int(a1[0]) == 0 and int(b1[0]) == P._ALLELE_CODE["A"]


def test_a_callable_mask_gives_reference_where_the_file_has_no_record(tmp_path):
    from core.callable_regions import CallableRegionMask
    mask = CallableRegionMask.from_intervals([("1", 999_999, 1_000_500)], name="m.bed", assembly="grch38")
    p = tmp_path / "v.vcf"
    p.write_text("##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS\n"
                 "1\t1000200\t.\tCA\tC\t50\tPASS\t.\tGT\t0/1\n")                # a record of its own at the second position
    keys = np.array([P._pack("1", 1_000_100), P._pack("1", 1_000_200), P._pack("1", 2_000_000)], dtype=np.int64)
    ref = np.array([P._ALLELE_CODE["A"]] * 3, dtype=np.uint8)
    with contextlib.redirect_stdout(io.StringIO()):
        a1, _ = P.build_coordinate_genotypes(p, keys, ref, mask=mask)
    assert [int(x) for x in a1] == [P._ALLELE_CODE["A"], 0, 0]       # inside, no record: reference; own record: kept; outside: unread


@pytest.mark.skipif(not (P.REFERENCE_FASTA.exists()), reason="the GRCh38 FASTA (reference/genome/GRCh38.fa) is not installed")
def test_the_installed_fasta_is_grch38_and_not_grch37():
    assert P.fasta_matches_build(P.REFERENCE_FASTA, "grch38") and not P.fasta_matches_build(P.REFERENCE_FASTA, "grch37")


def test_the_hg19_exceptions_override_the_mapping(world, monkeypatch):
    """Where the reference allele changed between the assemblies the mapping's base is wrong; the sidecar, read from UCSC hg19, says
    so (25,807 of 7,599,223 installed positions), and a base of 0 means no block may type the position."""
    side = world / "exc.tsv.gz"
    with gzip.open(side, "wt") as f:
        f.write("# test\npacked_key\tgrch37_base\n" f"{P._pack('1', 1_000_100)}\tG\n" f"{P._pack('1', 1_000_200)}\t0\n")
    monkeypatch.setattr(P, "PGS_GRCH37_EXCEPTIONS", side)
    keys = np.array(sorted(P._pack("1", v[1]) for v in VARS), dtype=np.int64)
    codes = P.grch37_reference_codes({"synthetic": P.parse_pgs_scoring_file(world / "PGS999999_hmPOS_GRCh37.txt.gz")}, keys,
                                     world / "GRCh38.fa")
    assert [P._CODE_ALLELE.get(int(c), "") for c in codes] == ["G", "", ""]


def test_the_committed_sidecar_names_its_source():
    with gzip.open(P.PGS_GRCH37_EXCEPTIONS, "rt") as f:
        head = f.readline() + f.readline()
    assert "UCSC hg19" in head and "249,250,621" in head


def test_with_no_fasta_of_the_build_blocks_are_refused_and_the_result_says_why(world, monkeypatch):
    monkeypatch.setattr(P, "fasta_matches_build", lambda path, build: False)       # the installed FASTA is neither build
    with contextlib.redirect_stdout(io.StringIO()) as out:
        res = P.analyze_expanded_pgs(None, vcf_path=str(_gvcf(world)), build="grch37")
    assert "no reference FASTA of this callset's build (grch37)" in res["block_reference"]["refused"]
    assert "REFUSED reference-block expansion" in out.getvalue()
    r = res["panels"]["synthetic"]["result"]
    assert r["coverage"]["missing"] == 3                                       # no block position was given a dose


def test_a_grch37_run_records_where_its_block_bases_came_from(world):
    with contextlib.redirect_stdout(io.StringIO()):
        res = P.analyze_expanded_pgs(None, vcf_path=str(_gvcf(world)), build="grch37")
    assert "GRCh38 position" in res["block_reference"]["source"] and "UCSC hg19" in res["block_reference"]["source"]
