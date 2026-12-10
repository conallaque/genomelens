# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""A site the ABO evidence table prints a genotype for is counted as answered by the coverage tile (Lane C's rc26 audit, 2026-12-02).

THE DEFECT. On HG006, NA12877 and NA12878 the cohort runs with the callset's own confident regions (`--callable-regions`). Inside them a variant-only file's silent SNP is
hom-reference, and the ABO typer reads it so: the evidence table printed GG, CC and GG at rs8176746, rs8176747 and rs7853989. The coverage tile (core.panel_callability) had no
resolution for that state and counted the same three sites as missing, so the page read 1 of 4 beside four typed sites.

THE WHOLE PATH. The real intake on a public slice: the GIAB HG006 v4.2.1 benchmark VCF and its benchmark BED, cut to chr9:133,250,000-133,280,000
(tests/fixtures/abo_mask/PROVENANCE.md has the source and hashes), parsed and enriched as the vcf stage does, the BED installed as the intake stage installs `--callable-regions`.

THE OTHER HALF. A mask vouches for SNVs only: with no record at the O-allele insertion (rs8176719) the mask must not make it answered.
"""
from __future__ import annotations

import contextlib
import io
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[2]
FIX = ROOT / "tests" / "fixtures" / "abo_mask"
VCF, BED = FIX / "HG006_ABO_region.vcf", FIX / "HG006_ABO_region.bed"
PANEL = "ABO / blood type"
SNPS = ("rs8176746", "rs8176747", "rs7853989")
HAS_FASTA = (ROOT / "reference" / "genome" / "GRCh38.fa").exists()


def _frame(vcf: Path):
    with contextlib.redirect_stdout(io.StringIO()):
        from core import assay, genome_input
        from pipeline.common import parse_dna_file
        df = parse_dna_file(str(vcf))
        df, _ = genome_input.enrich_and_profile_vcf(df, str(vcf), "grch38", log=lambda *a, **k: None)
        assay.stamp_from_path(df, str(vcf))
        df.attrs["build"] = "grch38"           # the vcf stage re-stamps the build after enrichment
    return df


def _mask():
    from core.callable_regions import CallableRegionMask
    return CallableRegionMask.from_bed(str(BED), name=BED.name, assembly="grch38", source="GIAB HG006 v4.2.1 benchmark regions")


def _page_and_tile(df):
    from core import panel_callability as P
    from core.callable_regions import use_mask
    from wellness.blood_type import analyze_abo
    with use_mask(_mask()), contextlib.redirect_stdout(io.StringIO()):
        abo = analyze_abo(df)
        loci = P._panels()[PANEL]
        outcomes = {r: P._resolve_one(df, r) for r in loci}
    page = {e["rsid"]: e for e in abo["evidence"] if e["rsid"] in loci}
    return page, outcomes


def _printed(e: dict) -> bool:
    """The table prints a reading for the site: a genotype string, or (for the insertion, which has none) a dosage reading."""
    return (e["gt"] not in ("—", "", None)) or "by dosage" in e["interpretation"]


def test_a_mask_resolved_snp_is_printed_and_counted():
    page, tile = _page_and_tile(_frame(VCF))
    for r in SNPS:
        assert page[r]["gt"] not in ("—", "", None), r
        assert tile[r].resolution.is_called and tile[r].resolution.value == "mask_confident_hom_ref", r


def test_every_site_the_page_prints_is_a_site_the_tile_counts():
    page, tile = _page_and_tile(_frame(VCF))
    assert {r for r, e in page.items() if _printed(e)} == {r for r, o in tile.items() if o.resolution.is_called}


@pytest.mark.skipif(not HAS_FASTA, reason="the GRCh38 insertion record is matched against the reference FASTA (reference/genome/GRCh38.fa), not installed here")
def test_hg006_reads_four_of_four():
    from core import panel_callability as P
    from core.callable_regions import use_mask
    df = _frame(VCF)
    page, tile = _page_and_tile(df)
    assert "by dosage" in page["rs8176719"]["interpretation"]
    with use_mask(_mask()):
        assert P.measure(df, PANEL, P._panels()[PANEL]).called == 4


def test_the_mask_does_not_answer_the_insertion_without_its_record(tmp_path):
    lines = [ln for ln in VCF.read_text().splitlines(keepends=True) if not ln.startswith("chr9\t133257521\t")]
    assert len(lines) == len(VCF.read_text().splitlines()) - 1
    vcf = tmp_path / "HG006_ABO_no_insertion.vcf"
    vcf.write_text("".join(lines))
    page, tile = _page_and_tile(_frame(vcf))
    assert not tile["rs8176719"].resolution.is_called
    assert not _printed(page["rs8176719"])
    assert all(tile[r].resolution.is_called for r in SNPS)


def test_the_summary_reports_mask_resolved_loci_apart_from_blocks():
    from core import panel_callability as P
    from core.callable_regions import use_mask
    df = _frame(VCF)
    with use_mask(_mask()), contextlib.redirect_stdout(io.StringIO()):
        row = next(p for p in P.summarize(df)["panels"] if p["panel"] == PANEL)
    assert row["mask_resolved"] == 3 and row["block_resolved"] == 0
