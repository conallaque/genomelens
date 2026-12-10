# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""E-799: a registry row in a segment whose strand is flipped between GRCh37 and GRCh38 counts the same risk alleles on both builds (RC9, 2026-12-05).

MSMB rs10993994 is A/G on GRCh38 and T/C on GRCh37, so a GRCh37 genotype "CT" was compared with the curated risk allele A as letters and counted zero where the same person on GRCh38 ("AG") counts one. The scan
(`tools/builders/scan_inverted_segments.py`) found exactly two such rows among the 837 registry SNVs that have a GRCh37 position (MSMB rs10993994 and rs2289823 on chr15); 19 more rows with only a GRCh38 position all map on the same strand.
"""
from __future__ import annotations

import os

import pandas as pd
import pytest

from core import strand_segments as S

_RC = {"A": "T", "C": "G", "G": "C", "T": "A"}
_HG002_37 = os.path.join(__import__("os").environ.get("GENOMELENS_PUBLIC_DATA", "/nonexistent-public-data") + "/hg002-rehearsal", "inputs/HG002.deepvariant.grch37.vcf.gz")
_HG002_38 = os.path.join(__import__("os").environ.get("GENOMELENS_PUBLIC_DATA", "/nonexistent-public-data") + "/hg002-rehearsal", "inputs38/HG002.deepvariant.grch38.vcf.gz")


def test_the_scan_found_msmb_and_one_more_and_their_flanks_are_reverse_complements():
    from core import grch37_positions as G37
    seg = G37._doc()["inverted_segments"]
    assert set(seg) == {"rs10993994", "rs2289823"}
    for rs, v in seg.items():
        assert v["ref37"] == _RC[v["ref38"]], rs
    assert seg["rs10993994"] == {"chrom": "10", "pos37": 51549496, "pos38": 46046326, "ref37": "T", "ref38": "A"}
    assert G37._doc()["inverted_scan"]["scanned"] >= 800


@pytest.mark.parametrize("gt, want", [("TC", "AG"), ("CT", "GA"), ("T/C", "A/G"), ("T|C", "A|G"), ("TT", "AA"), ("tc", "ag"), ("--", "--"), ("", ""), ("DI", "DI"), ("ATC", "TAG"), ("T./.", "T./.")])
def test_complement_genotype(gt, want):
    assert S.complement_genotype(gt) == want


def test_a_grch37_frame_has_its_inverted_rows_complemented_once():
    df = pd.DataFrame({"genotype": {"rs10993994": "TC", "rs1801133": "AG"}})
    df.attrs["build"] = "grch37"
    assert S.to_grch38_orientation(df) == 1
    assert df.genotype.to_dict() == {"rs10993994": "AG", "rs1801133": "AG"}
    assert S.to_grch38_orientation(df) == 0 and df.genotype["rs10993994"] == "AG"          # a second call changes nothing


@pytest.mark.parametrize("build", ["grch38", "unknown", None])
def test_other_builds_are_never_touched(build):
    df = pd.DataFrame({"genotype": {"rs10993994": "TC"}})
    if build:
        df.attrs["build"] = build
    assert S.to_grch38_orientation(df) == 0 and df.genotype["rs10993994"] == "TC"


def test_the_curated_risk_allele_is_counted_after_the_flip():
    import json
    from pathlib import Path
    row = json.loads((Path(__file__).resolve().parents[2] / "data" / "snp_database.json").read_text())["rs10993994"]
    risk = row["risk_allele"]
    for gt37 in ("TT", "TC", "CC"):
        df = pd.DataFrame({"genotype": {"rs10993994": gt37}})
        df.attrs["build"] = "grch37"
        S.to_grch38_orientation(df)
        before = gt37.count(risk)
        after = df.genotype["rs10993994"].count(risk)
        assert after == gt37.translate(str.maketrans("TCAG", "AGTC")).count(risk) and (gt37 == "TT") <= (after == 2), (gt37, before, after)


def test_hg002_gives_the_same_msmb_genotype_and_risk_count_on_both_builds():
    """One public person (GIAB HG002), the same DeepVariant calls on a GRCh37 and a GRCh38 alignment, read through the production VCF path: the genotype at rs10993994 is the same two letters after the flip, and the curated risk allele is counted the same."""
    if not (os.path.exists(_HG002_37) and os.path.exists(_HG002_38)):
        pytest.skip("the public HG002 callsets are not on this machine")
    import json
    import tempfile
    from pathlib import Path

    import pysam

    from core import genome_input as G
    risk = json.loads((Path(__file__).resolve().parents[2] / "data" / "snp_database.json").read_text())["rs10993994"]["risk_allele"]
    out = {}
    for build, path, region in (("grch37", _HG002_37, ("10", 51549490, 51549500)), ("grch38", _HG002_38, ("chr10", 46046320, 46046332))):
        src = pysam.VariantFile(path)
        d = tempfile.mkdtemp()
        p = os.path.join(d, "t.vcf")
        Path(p).write_text(str(src.header) + "".join(str(r) for r in src.fetch(*region)))
        pysam.tabix_compress(p, p + ".gz", force=True)
        pysam.tabix_index(p + ".gz", preset="vcf", force=True)
        df = pd.DataFrame({"genotype": {}})
        df.index.name = "rsid"
        df, _ = G.enrich_and_profile_vcf(df, p + ".gz", build)
        df.attrs["build"] = build
        S.to_grch38_orientation(df)
        out[build] = df.genotype.get("rs10993994")
    assert out["grch37"] is not None and out["grch38"] is not None
    assert sorted(out["grch37"]) == sorted(out["grch38"]) and out["grch37"].count(risk) == out["grch38"].count(risk) == 1, out
