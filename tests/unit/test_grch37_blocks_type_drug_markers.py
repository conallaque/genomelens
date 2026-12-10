# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""A GRCh37 gVCF's reference blocks type the drug-database markers inside them (RC7 P-06, 2026-12-02).

THE DEFECT. On GRCh37 the coordinate registry's rows carry GRCh38's REF, so the intake kept them match-only: a GRCh37 gVCF typed a
registry position only where it wrote a record, and every drug-database marker inside a reference block went unread ("drug-database
matches miss markers a WGS should type"). Now each GRCh37 row carries its GRCh37 base, read from UCSC hg19
(`data/rsid_grch37_reference_bases.tsv`), and a row whose base is the registry's REF is typed by a block, as on GRCh38.

THE WHOLE PATH. A synthetic GRCh37 gVCF with one reference block over a drug-database marker's GRCh37 position, through the real intake
(core.genome_input.enrich_and_profile_vcf) to the drug-database matcher (pgx.core.analyze_drug_database). SYNTHETIC ONLY.
"""
from __future__ import annotations

import contextlib
import io

import pandas as pd
import pytest

from core.vcf_callable import _GRCH37_REF_FILE, _grch37_ref_agrees


def _marker():
    """A drug-database marker whose GRCh37 base agrees with the registry's REF, with its GRCh37 position and base."""
    from pgx.core import _load_drug_database
    markers = {m for e in _load_drug_database() for m in (e.get("snp_markers") or [])}
    for line in _GRCH37_REF_FILE.read_text().splitlines():
        f = line.split("\t")
        if not line.startswith("#") and f[0] in markers and f[5] == "yes":
            return f[0], f[1], int(f[2]), f[3]
    pytest.skip("no drug-database marker in the GRCh37 sidecar")


def _frame(tmp_path, block_depth=30):
    from core.genome_input import enrich_and_profile_vcf
    rs, chrom, pos, _base = _marker()
    p = tmp_path / "s.g.vcf"
    p.write_text("##fileformat=VCFv4.2\n" f"##contig=<ID={chrom},length=249250621>\n"
                 '##INFO=<ID=END,Number=1,Type=Integer,Description="End">\n'
                 '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
                 '##FORMAT=<ID=MIN_DP,Number=1,Type=Integer,Description="Min depth">\n'
                 "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS\n"
                 f"{chrom}\t{pos - 50}\t.\tN\t<NON_REF>\t.\tPASS\tEND={pos + 50}\tGT:MIN_DP\t0/0:{block_depth}\n")
    e = pd.DataFrame(columns=["chrom", "pos", "genotype"])
    e.index.name = "rsid"
    with contextlib.redirect_stdout(io.StringIO()):
        df, _ = enrich_and_profile_vcf(e, str(p), "grch37", log=lambda *a, **k: None)
    return rs, df


def test_the_sidecar_is_read_from_hg19_and_mostly_agrees():
    text = _GRCH37_REF_FILE.read_text()
    assert "UCSC hg19" in text and "249,250,621" in text
    agree = _grch37_ref_agrees()
    assert len(agree) > 800                     # 851 GRCh37 substitution rows; nearly all agree with the GRCh38 REF


def test_a_grch37_block_types_a_drug_marker_and_the_drug_database_sees_it(tmp_path):
    from core.locus_resolution import resolve_locus
    from pgx.core import analyze_drug_database
    rs, df = _frame(tmp_path)
    assert rs in df.index and df.loc[rs, "source"] == "wgs_refblock"
    assert resolve_locus(df, rs).genotype                        # a reference genotype, not "not typed"
    with contextlib.redirect_stdout(io.StringIO()):
        hits = analyze_drug_database(df)
    assert any(rs in {m["rsid"] for m in h["matched_snps"]} for h in hits)


def test_a_thin_block_still_does_not_type_it(tmp_path):
    from core.locus_resolution import resolve_locus
    rs, df = _frame(tmp_path, block_depth=3)
    assert rs not in df.index or not resolve_locus(df, rs).genotype
