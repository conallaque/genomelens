# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""GRCh37 whole-genome VCFs without rsIDs must reach the PGx caller
(2026-09-26: 30 of 30 public PGP genomes read "0 of N defining variants
typed" while their files held CYP2C19*2, SLCO1B1*5 and TPMT*3 calls).
Synthetic files only."""
import gzip

import pandas as pd

from core.genome_input import enrich_and_profile_vcf
from pgx.core import analyze_pgx

HDR = ("##fileformat=VCFv4.2\n##reference=hg19.fa\n"
       "##contig=<ID=chr10,length=135534747>\n"
       "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS\n")


def _vcf(tmp_path, body, name="s.vcf.gz"):
    p = tmp_path / name
    with gzip.open(p, "wt") as f:
        f.write(HDR + body)
    return str(p)


def _frame():
    return pd.DataFrame(columns=["chrom", "pos", "genotype"]).rename_axis("rsid")


def test_a_grch37_cyp2c19_star2_call_without_an_rsid_is_typed(tmp_path):
    # rs4244285 (CYP2C19*2), dbSNP GRCh37 10:96541616 G>A
    v = _vcf(tmp_path, "chr10\t96541616\t.\tG\tA\t50\tPASS\t.\tGT\t0/1\n")
    df, _prof = enrich_and_profile_vcf(_frame(), v, "grch37")
    assert "rs4244285" in df.index
    r = analyze_pgx(df)["per_gene"]["CYP2C19"]
    assert r["callable_variants"] >= 1
    assert "Intermediate" in r["phenotype"]


def test_a_grch37_reference_block_types_a_registry_site_only_where_hg19_agrees(tmp_path):
    # RC7 P-06 (2026-12-02). This test pinned "never": on GRCh37 the registry's stored base is GRCh38's, so no reference call could
    # be inferred. Each GRCh37 row now carries its GRCh37 base, read from UCSC hg19 (data/rsid_grch37_reference_bases.tsv), and a row
    # whose base IS the registry's REF is typed by a block at the depth floor, as on GRCh38. rs4244285 (*2) agrees.
    v = _vcf(tmp_path, "chr10\t96541000\t.\tG\t<NON_REF>\t.\tPASS\tEND=96542000\tGT:MIN_DP\t0/0:30\n",
             name="block.vcf.gz")
    df, _prof = enrich_and_profile_vcf(_frame(), v, "grch37")
    assert df.loc["rs4244285", "source"] == "wgs_refblock"
    assert analyze_pgx(df)["per_gene"]["CYP2C19"]["callable_variants"] >= 1


def test_a_thin_grch37_block_still_types_nothing(tmp_path):
    v = _vcf(tmp_path, "chr10\t96541000\t.\tG\t<NON_REF>\t.\tPASS\tEND=96542000\tGT:MIN_DP\t0/0:3\n", name="thin.vcf.gz")
    df, _prof = enrich_and_profile_vcf(_frame(), v, "grch37")
    r = analyze_pgx(df)["per_gene"]["CYP2C19"]
    assert r["callable_variants"] == 0 and "Indeterminate" in r["phenotype"]


def test_a_registry_row_whose_hg19_base_is_one_of_its_alleles_is_typed_by_a_block_against_the_hg19_base(tmp_path):
    # CYP3A5 rs776746 (*3): hg19 reads C at 7:99,270,539 where the registry's REF is T. C is one of the row's own alleles, so a block there IS a statement (homozygous for the hg19 base:
    # two copies of C), and the effect allele is counted against the hg19 base (E-716), never the GRCh38 REF. (RC9, 2026-12-05: this was "never typed", the P-06 rule, which left a GRCh37
    # gVCF with no CYP3A5 row and no tacrolimus line.)
    from core.locus_resolution import allele_dose
    hdr7 = HDR.replace("##contig=<ID=chr10,length=135534747>", "##contig=<ID=chr7,length=159138663>")
    p = tmp_path / "cyp3a5.vcf.gz"
    with gzip.open(p, "wt") as f:
        f.write(hdr7 + "chr7\t99270000\t.\tN\t<NON_REF>\t.\tPASS\tEND=99271000\tGT:MIN_DP\t0/0:30\n")
    df, _prof = enrich_and_profile_vcf(_frame(), str(p), "grch37")
    df.attrs["build"] = "grch37"
    assert df.loc["rs776746", "source"] == "wgs_refblock"
    assert allele_dose(df, "rs776746", "C").dose == 2 and allele_dose(df, "rs776746", "T").dose == 0


def test_a_strand_flipped_row_is_never_counted_from_a_block(tmp_path):
    # MSMB rs10993994 sits in a strand-flipped segment (E-799): hg19 reads T where the registry's alleles are A and G (the complements). A block there makes a row (the curated GRCh37 position),
    # but the effect allele cannot be oriented against the hg19 base, so the dose is not stated: never a count taken against the wrong strand.
    from core.locus_resolution import allele_dose
    p = tmp_path / "msmb.vcf.gz"
    with gzip.open(p, "wt") as f:
        f.write(HDR + "chr10\t51549000\t.\tN\t<NON_REF>\t.\tPASS\tEND=51550000\tGT:MIN_DP\t0/0:30\n")
    df, _prof = enrich_and_profile_vcf(_frame(), str(p), "grch37")
    df.attrs["build"] = "grch37"
    d = allele_dose(df, "rs10993994", "A")
    assert d.dose is None and not d.callable


def test_no_call_at_the_site_stays_indeterminate(tmp_path):
    v = _vcf(tmp_path, "chr10\t96541616\t.\tG\tA\t50\tPASS\t.\tGT\t./.\n", name="nc.vcf.gz")
    df, _prof = enrich_and_profile_vcf(_frame(), v, "grch37")
    r = analyze_pgx(df)["per_gene"]["CYP2C19"]
    assert r["callable_variants"] == 0


def test_a_filtered_grch37_record_is_seen_not_typed(tmp_path):
    v = _vcf(tmp_path, "chr10\t96541616\t.\tG\tA\t5\tLowQual\t.\tGT\t0/1\n", name="lq.vcf.gz")
    df, _prof = enrich_and_profile_vcf(_frame(), v, "grch37")
    r = analyze_pgx(df)["per_gene"]["CYP2C19"]
    assert r["callable_variants"] == 0


def test_cyp2d6_intermediate_from_snv_calls_is_technically_unresolved():
    import econ.modeled_total as MT
    rows = [{"kind": "pgx", "gene": "CYP2D6", "label": "CYP2D6 Intermediate Metabolizer (IM)",
             "phenotype": "Intermediate Metabolizer (IM)"},
            {"kind": "pgx", "gene": "CYP2D6", "label": "CYP2D6 Poor Metabolizer (PM)",
             "phenotype": "Poor Metabolizer (PM)"}]
    kept, excl = MT.technically_unresolved_pgx(rows[:1])
    assert not kept and excl and excl[0]["reason"] == MT.EXCL_CYP2D6_CNV
    kept, excl = MT.technically_unresolved_pgx(rows[1:])
    assert kept and not excl


def test_warfarin_needs_both_cyp2c9_and_vkorc1():
    import econ.modeled_total as MT
    c9 = {"kind": "pgx", "gene": "CYP2C9", "label": "CYP2C9 Intermediate Metabolizer (IM) (warfarin)"}
    vk = {"kind": "pgx", "gene": "VKORC1", "label": "VKORC1 Intermediate Warfarin Sensitivity"}
    kept, excl = MT.technically_unresolved_pgx([c9])
    assert not kept and "VKORC1 is not called" in excl[0]["reason"]
    kept, excl = MT.technically_unresolved_pgx([vk])
    assert not kept and "CYP2C9 is not called" in excl[0]["reason"]
    kept, excl = MT.technically_unresolved_pgx([c9, vk])
    assert len(kept) == 2 and not excl



def test_the_callers_gene_list_decides_warfarin_even_when_rows_are_merged():
    import econ.modeled_total as MT
    merged = {"kind": "pgx", "gene": "CYP2C9", "label": "CYP2C9 Intermediate Metabolizer (warfarin)"}
    kept, excl = MT.technically_unresolved_pgx([merged], pgx_called=["CYP2C9", "VKORC1"])
    assert kept and not excl
    kept, excl = MT.technically_unresolved_pgx([merged], pgx_called=["CYP2C9"])
    assert not kept and "VKORC1 is not called" in excl[0]["reason"]
