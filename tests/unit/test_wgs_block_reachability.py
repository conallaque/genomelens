# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Do downstream features actually consume block-resolved WGS evidence?

Reachability proven by EXECUTION against a synthetic block-compressed VCF
run through the real loader — not by imports, and not by asserting that a
registry exists.

THE CHAIN UNDER TEST:

    synthetic gVCF-style VCF (explicit rows + END= reference blocks)
      -> core/genome_input.enrich_and_profile_vcf
      -> snps_df rows with source="wgs_refblock", genotype=None
      -> core/locus_resolution.effect_allele_dose  (orientation via registry)
      -> wellness/genetic_age / exploratory panel

WHY genotype IS None ON A BLOCK ROW, and why that is right:
`core/genome_input.py` refuses to synthesize a genotype string for a
block-resolved hom-ref, because panels that do `genotype.count(allele)` then
read a hom-reference position as HOMOZYGOUS AFFECTED wherever the risk allele
happens to equal the reference base. Its comment records four such entries
and three false "affected" claims. The dose is therefore derived from the
GRCh38 reference base instead of counted out of a fabricated string.
"""
from __future__ import annotations

import warnings

import pandas as pd
import pytest

from core.locus_resolution import effect_allele_dose
from core.rsid_coordinates import lookup

EXPLORATORY = [("ASMT", "rs4446909"), ("NOS3", "rs1799983"),
               ("COMT", "rs4680"), ("BDNF", "rs6265"),
               ("CACNA1C", "rs1006737"), ("HTR2A", "rs6313"),
               ("TPH1", "rs1800532"), ("DDC", "rs921451"),
               ("MTHFR", "rs1801133"), ("PPARA", "rs1800206")]

EXPLICIT = {"rs4680", "rs429358"}


def _write_block_vcf(path, rsids):
    """A gVCF-style VCF: a couple of explicit variants, the rest covered by
    reference blocks that SPAN the locus (START < pos < END)."""
    head = ["##fileformat=VCFv4.2", "##reference=GRCh38",
            '##INFO=<ID=END,Number=1,Type=Integer,Description="End">',
            '##FORMAT=<ID=GT,Number=1,Type=String,Description="GT">',
            '##FORMAT=<ID=DP,Number=1,Type=Integer,Description="DP">',
            "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tSAMPLE"]
    recs = []
    for rs in rsids:
        c = lookup(rs)
        if c is None:
            continue
        ch = f"chr{c.chrom}"
        if rs in EXPLICIT:
            recs.append((c.chrom, c.pos, f"{ch}\t{c.pos}\t{rs}\t{c.ref}\t"
                                         f"{c.alt.split(',')[0]}\t50\tPASS\t.\t"
                                         f"GT:DP\t0/1:30"))
        else:
            recs.append((c.chrom, c.pos - 20,
                         f"{ch}\t{c.pos - 20}\t.\t{c.ref}\t.\t50\tPASS\t"
                         f"END={c.pos + 20}\tGT:DP:GQ\t0/0:32:60"))

    def key(t):
        ch = t[0]
        return (int(ch) if ch.isdigit()
                else {"X": 23, "Y": 24, "MT": 25}.get(ch, 26), t[1])

    path.write_text("\n".join(head + [r[2] for r in sorted(recs, key=key)])
                    + "\n")
    return path


def _load(path):
    from core.genome_input import enrich_and_profile_vcf
    empty = pd.DataFrame(
        columns=["genotype", "chrom", "pos", "source", "alt_dosage"]
    ).set_index(pd.Index([], name="rsid"))
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        return enrich_and_profile_vcf(empty, str(path), "grch38",
                                      log=lambda *a, **k: None)


@pytest.fixture(scope="module")
def loaded(tmp_path_factory):
    from wellness.genetic_age import LONGEVITY_VARIANTS
    rsids = [rs for _g, rs in EXPLORATORY] + [v[0] for v in
                                              LONGEVITY_VARIANTS]
    p = _write_block_vcf(tmp_path_factory.mktemp("wgs") / "blocks.vcf",
                         sorted(set(rsids)))
    df, prof = _load(p)
    assert not df.empty, "the loader produced nothing to test against"
    return df, prof


# ── the loader reaches the registry's positions ──────────────────────────

def test_reference_blocks_are_recognised_at_all(loaded) -> None:
    """Negative control: if the fixture's blocks were not parsed as blocks,
    every assertion below would be about explicit rows."""
    _df, prof = loaded
    assert prof["reference_blocks"] > 10
    assert prof.get("refblock_resolved", 0) > 10


def test_every_exploratory_locus_reaches_the_dataframe(loaded) -> None:
    """These loci are NOT in the curated registry. They arrive only because
    the back-fill denominator now includes the coordinate registry."""
    df, _ = loaded
    missing = [rs for _g, rs in EXPLORATORY if rs not in df.index]
    assert missing == [], missing


def test_a_block_row_carries_no_genotype_string_by_design(loaded) -> None:
    """Guards the decision in core/genome_input.py: a synthesized
    "reference base twice" made panels read hom-ref as homozygous-affected."""
    df, _ = loaded
    blocks = [rs for _g, rs in EXPLORATORY
              if "refblock" in str(df.loc[rs].get("source") or "")]
    assert blocks, "the fixture must produce block rows"
    for rs in blocks:
        assert df.loc[rs].get("genotype") is None, rs
        assert int(df.loc[rs].get("alt_dosage")) == 0, rs


# ── orientation is resolved, never assumed ───────────────────────────────

def test_hom_ref_is_not_automatically_scored_as_non_carrier(loaded) -> None:
    """§6. A block hom-ref means two REFERENCE alleles. Whether that is
    two copies of the effect allele depends on which allele the reference
    carries, and that comes from the registry."""
    df, _ = loaded
    ref_is_effect = effect_allele_dose(df, "rs2802292", "G")   # ref G
    ref_not_effect = effect_allele_dose(df, "rs7412", "T")     # ref C
    assert lookup("rs2802292").ref == "G"
    assert lookup("rs7412").ref == "C"
    assert ref_is_effect == 2, "hom-ref at a site whose REF is the effect allele"
    assert ref_not_effect == 0, "hom-ref at a site whose REF is not"


def test_an_explicit_heterozygote_still_counts_normally(loaded) -> None:
    df, _ = loaded
    assert effect_allele_dose(df, "rs4680", "A") == 1


def test_a_locus_without_a_registry_coordinate_is_unresolved(loaded) -> None:
    """Guessing 0 would silently score every unmappable locus as
    non-carrier."""
    df, _ = loaded
    assert effect_allele_dose(df, "rs999999999", "A") is None


# ── the two visibly broken features ──────────────────────────────────────

def test_biological_age_returns_on_block_compressed_wgs(loaded) -> None:
    from wellness.genetic_age import analyze_genetic_age
    df, _ = loaded
    r = analyze_genetic_age(df)
    assert r.get("available") is True, r.get("reason")
    assert r["longevity"]["n_used"] == r["longevity"]["n_total"]


def test_the_old_dose_would_have_used_almost_nothing(loaded) -> None:
    """The counterfactual, on the identical frame. The old function counted
    letters in a genotype string, and a block row has none — so all but the
    explicitly-called loci returned None."""
    from wellness.genetic_age import LONGEVITY_VARIANTS
    df, _ = loaded

    def old_dose(d, rsid, allele):
        if rsid not in d.index:
            return None
        gt = d.loc[rsid].get("genotype")
        if gt is None:
            return None
        s = str(gt).upper().replace(" ", "").replace("-", "")
        return None if len(s) != 2 else s.count(allele.upper())

    old = sum(1 for rs, ea, *_ in LONGEVITY_VARIANTS
              if old_dose(df, rs, ea) is not None)
    new = sum(1 for rs, ea, *_ in LONGEVITY_VARIANTS
              if effect_allele_dose(df, rs, ea) is not None)
    assert old < new, f"old={old} new={new}"
    assert new == len(LONGEVITY_VARIANTS)


def test_every_exploratory_locus_resolves_and_none_mentions_a_chip(loaded
                                                                   ) -> None:
    from core.panel_coverage import (LocusOutcome, PanelCoverage, Resolution)
    df, _ = loaded
    outs = []
    for _gene, rs in EXPLORATORY:
        src = str(df.loc[rs].get("source") or "")
        res = (Resolution.REFERENCE_BLOCK_HOM_REF if "refblock" in src
               else Resolution.EXPLICIT_VARIANT)
        outs.append(LocusOutcome(rs, res, source_record_type=src))
    cov = PanelCoverage("exploratory", "wgs", tuple(outs)).as_dict()
    assert cov["requested_loci"] == 10
    assert cov["unresolved_loci"] == 0
    assert cov["callable_fraction"] == 1.0
    assert cov["reference_block_hom_ref_calls"] >= 8
    assert not any("chip" in o["status"].lower() for o in cov["loci"])


# ── the symbolic ALT a real gVCF writes on a block ───────────────────────

@pytest.mark.parametrize("symbolic", ["<NON_REF>", "<*>"])
def test_blocks_written_with_a_symbolic_alt_are_still_blocks(tmp_path, symbolic):
    """GATK writes `<NON_REF>` and DeepVariant/Strelka write `<*>` as the ALT of
    a reference block; only a few callers write `.`. Detection tested the
    placeholder `.` alone, so a GATK or DeepVariant gVCF -- the usual form of
    a 30x genome -- got no block back-fill at all and every homozygous-
    reference locus read as not tested."""
    p = _write_block_vcf(tmp_path / "blocks.vcf",
                         sorted({rs for _g, rs in EXPLORATORY}))
    p.write_text(p.read_text().replace("\t.\t50\tPASS\tEND=",
                                       f"\t{symbolic}\t50\tPASS\tEND="))
    df, prof = _load(p)
    assert prof["reference_blocks"] > 5
    assert prof.get("refblock_resolved", 0) > 5, prof
    blocks = [rs for _g, rs in EXPLORATORY
              if "refblock" in str(df.loc[rs].get("source") if rs in df.index else "")]
    assert blocks
