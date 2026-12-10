# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""A defining site with no record in a variants-only whole-genome VCF is read as reference and labeled an estimate (ledger E-912, 2026-12-06). SYNTHETIC genome, invented values.

On a whole-genome VCF that writes records only where the genome differs from the reference, an absent record at a defining site most likely means reference. That is not a read: nothing
in the file confirms it. So the call is named, labeled Estimated with the plain reason and a lower confidence, and only when the input is a whole-genome sequence callset (never an array,
an exome, a panel or an excerpt), the gene's region was plainly called, and the file carries no reference blocks (where an absent site is one the caller did not cover).
"""
from __future__ import annotations

import pandas as pd
import pytest

from core import assay
from pgx import definition_calls as C

pysam = pytest.importorskip("pysam")

_HDR = ("##fileformat=VCFv4.2\n##contig=<ID=chr10,length=133797422>\n##contig=<ID=chr1,length=248956422>\n##contig=<ID=chr2,length=242193529>\n##contig=<ID=chr3,length=198295559>\n##INFO=<ID=END,Number=1,Type=Integer,Description=\"End\">\n"
        "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n##FORMAT=<ID=DP,Number=1,Type=Integer,Description=\"Depth\">\n"
        "##FILTER=<ID=PASS,Description=\"All filters passed\">\n##FILTER=<ID=LowQual,Description=\"Low quality\">\n"
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n")


def _reader(tmp_path, gene="CYP2C9", het_at=None, block=False, dense=True, filt="PASS", dp=30, contigs=3):
    from core.evidence import EvidenceReader
    g = C.genes()[gene]
    _ref, _own, _u, kind = C._tokens(gene)
    lo, hi = min(kind), max(kind)
    rows = []
    if dense:
        pos = lo - 19_000
        while pos < hi + 19_000:
            if all(abs(pos - k) > 5 for k in kind):
                rows.append((pos, f"chr{g['chrom']}\t{pos}\t.\tA\tC\t50\t{filt}\t.\tGT:DP\t0/1:{dp}"))
            pos += 1000
    if not dense and not het_at:
        rows.append((lo - 5000, f"chr{g['chrom']}\t{lo - 5000}\t.\tA\tC\t50\tPASS\t.\tGT:DP\t0/1:{dp}"))      # a few records: the region does not look called
    if het_at:
        p, ref, alt = het_at
        rows.append((p, f"chr{g['chrom']}\t{p}\t.\t{ref}\t{alt}\t50\tPASS\t.\tGT:DP\t0/1:{dp}"))
    if block:
        rows.append((lo - 18_500, f"chr{g['chrom']}\t{lo - 18_500}\t.\tA\t<NON_REF>\t.\t.\tEND={lo - 18_400}\tGT:DP\t0/0:30"))
    rows.sort()
    others = [f"chr{c}\t{1000 * i + 5000}\t.\tA\tC\t50\t{filt}\t.\tGT:DP\t0/1:{dp}" for c in range(1, contigs + 1) for i in range(12)]
    if str(g["chrom"]) in ("1", "2", "3"):
        others = [r for r in others if not r.startswith(f"chr{g['chrom']}\t")]
    path = tmp_path / f"{gene}_{abs(hash((het_at, block, dense, filt, dp)))}.vcf"
    path.write_text(_HDR.replace("chr10", f"chr{g['chrom']}") + ("\n".join([r for _p, r in rows] + others) + "\n"))
    gz = str(path) + ".gz"
    pysam.tabix_compress(str(path), gz, force=True)
    pysam.tabix_index(gz, preset="vcf", force=True)
    return EvidenceReader(gz)


def _frame(kind=assay.WGS, basis="a VCF with no array evidence in its header"):
    df = pd.DataFrame({"genotype": []}, index=pd.Index([], name="rsid"))
    assay.stamp(df, kind)
    df.attrs[assay.ATTR_BASIS] = basis
    return df


def test_no_record_at_any_defining_site_reads_reference_and_says_it_is_an_estimate(tmp_path):
    got = C.call_gene("CYP2C9", _frame(), _reader(tmp_path))
    assert got["diplotype"] == "*1/*1"
    ra = got["reference_assumed"]
    assert ra["n"] == ra["of"] > 0 and "not confirmed by reference-block depth" in ra["statement"]
    assert got["confidence"]["tier"] == "Moderate" and any("read as reference" in r for r in got["confidence"]["reasons"])


def test_the_card_names_the_estimate_with_its_plain_reason(tmp_path, monkeypatch):
    from core import evidence
    from pgx import core
    reader = _reader(tmp_path)
    monkeypatch.setattr(evidence, "active_reader", lambda: reader)
    out = C.card_fields("CYP2C9", core.GENES["CYP2C9"], {"phenotype": "Indeterminate — no defining variants typed", "phenotype_code": "IND"}, _frame())
    assert out["cpic_diplotype"] == "*1/*1" and out["phenotype_estimated"] and out["phenotype_label"] == "Estimated"
    assert out["reference_estimate_line"].startswith("Estimated *1/*1 (") and "no variant record at the defining sites in a whole-genome VCF; not confirmed by reference-block depth" in out["reference_estimate_line"]
    assert out["indeterminate"] is False


def test_a_site_with_a_record_is_read_and_the_rest_are_estimated(tmp_path):
    ref, own, _u, kind = C._tokens("CYP2C9")
    g = C.genes()["CYP2C9"]
    star2 = g["alleles"]["*2"]["sites"][0]
    got = C.call_gene("CYP2C9", _frame(), _reader(tmp_path, het_at=(star2["position"], g["grch38_reference"][str(star2["position"])], star2["allele"])))
    assert got["diplotype"] == "*1/*2"
    assert 0 < got["reference_assumed"]["n"] < got["reference_assumed"]["of"]


@pytest.mark.parametrize("frame", [
    _frame(assay.ARRAY, "declared ARRAY (--assay-scope)"),
    _frame(assay.WGS, "declared WES (--assay-scope)"),
    _frame(assay.WGS, "declared PANEL (--assay-scope)"),
    _frame(assay.WGS, "declared VCF_EXCERPT (--assay-scope)"),
    _frame(assay.UNKNOWN, ""),
])
def test_an_array_exome_panel_excerpt_or_unstamped_input_never_assumes_reference(tmp_path, frame):
    got = C.call_gene("CYP2C9", frame, _reader(tmp_path))
    assert "reference_assumed" not in got and got["diplotype"] is None


def test_no_frame_at_all_never_assumes_reference(tmp_path):
    assert "reference_assumed" not in C.call_gene("CYP2C9", None, _reader(tmp_path))


def test_the_floor_is_three_records_in_the_gene_region_not_a_density(tmp_path):
    """A low-diversity gene has few variants; what is asked is that the region holds a few records at all, while the genome-wide calling is judged from the file."""
    got = C.call_gene("CYP2C9", _frame(), _reader(tmp_path, dense=False, het_at=None))
    assert "reference_assumed" not in got       # one record in the region is below the floor of three
    from pgx import definition_calls as D
    ref, own, _u, kind = D._tokens("CYP2C9")
    assert D.ASSUME_MIN_GENE_RECORDS == 3 and len(kind) > 3


def test_a_file_with_records_on_one_chromosome_only_is_not_assumed(tmp_path):
    got = C.call_gene("CYP2C9", _frame(), _reader(tmp_path, contigs=0))
    assert "reference_assumed" not in got


def test_a_region_the_file_barely_called_is_not_assumed(tmp_path):
    got = C.call_gene("CYP2C9", _frame(), _reader(tmp_path, dense=False))
    assert "reference_assumed" not in got


def test_a_file_with_reference_blocks_is_not_assumed(tmp_path):
    """In a gVCF a position with no block was not covered; absence there is not reference."""
    got = C.call_gene("CYP2C9", _frame(), _reader(tmp_path, block=True))
    assert "reference_assumed" not in got


def test_a_region_whose_records_mostly_fail_the_filter_is_not_assumed(tmp_path):
    got = C.call_gene("CYP2C9", _frame(), _reader(tmp_path, filt="LowQual"))
    assert "reference_assumed" not in got


def test_a_region_called_at_very_low_depth_is_not_assumed(tmp_path):
    got = C.call_gene("CYP2C9", _frame(), _reader(tmp_path, dp=3))
    assert "reference_assumed" not in got


def test_cyp2b6_with_no_record_reads_reference_and_says_it_is_an_estimate(tmp_path):
    from pgx import drug_phenotypes as D
    got = D.call_gene("CYP2B6", _frame(), _reader(tmp_path, gene="CYP2B6"))
    assert got["diplotype"] == "*1/*1" and got["phenotype_estimated"] and got["phenotype_label"] == "Estimated"
    assert got["reference_estimate_line"].startswith("Estimated *1/*1 (") and "not confirmed by reference-block depth" in got["note"]


def test_cyp2b6_on_an_array_or_exome_never_assumes_reference(tmp_path):
    from pgx import drug_phenotypes as D
    for frame in (_frame(assay.ARRAY, "declared ARRAY (--assay-scope)"), _frame(assay.WGS, "declared WES (--assay-scope)")):
        got = D.call_gene("CYP2B6", frame, _reader(tmp_path, gene="CYP2B6"))
        assert "reference_assumed" not in got and got["phenotype"] == "Indeterminate"


def _card(tmp_path, monkeypatch, gene, frame=None):
    from core import evidence
    from pgx import core
    reader = _reader(tmp_path, gene=gene)
    monkeypatch.setattr(evidence, "active_reader", lambda: reader)
    result = {"phenotype": "Indeterminate — no defining variants typed", "phenotype_code": "IND", "indeterminate": True, "callable_variants": 0, "activity_score": None}
    return C.card_fields(gene, core.GENES[gene], result, _frame() if frame is None else frame)


def test_vkorc1_with_no_record_is_an_estimated_normal_sensitivity(tmp_path, monkeypatch):
    out = _card(tmp_path, monkeypatch, "VKORC1")
    assert out["phenotype"] == "Normal Warfarin Sensitivity" and out["phenotype_code"] == "NM" and out["indeterminate"] is False
    assert out["phenotype_estimated"] and out["phenotype_label"] == "Estimated" and "not confirmed by reference-block depth" in out["reference_estimate_line"]


def test_dpyd_never_takes_the_no_record_estimate_and_stays_not_determined(tmp_path, monkeypatch):
    """Owner, 2026-12-06: "Keep not determined". On a variants-only whole-genome VCF that qualifies for every other gene, DPYD gets no Estimated normal and no dosing sentence."""
    out = _card(tmp_path, monkeypatch, "DPYD")
    for key in ("reference_estimate_line", "reference_estimate_label", "phenotype_estimated", "phenotype_label", "phenotype", "phenotype_code", "indeterminate", "activity_score", "call_status"):
        assert key not in out, key


@pytest.mark.parametrize("gene", ["VKORC1"])
def test_an_array_or_exome_never_gets_the_baseline_estimate(tmp_path, monkeypatch, gene):
    for frame in (_frame(assay.ARRAY, "declared ARRAY (--assay-scope)"), _frame(assay.WGS, "declared WES (--assay-scope)")):
        out = _card(tmp_path, monkeypatch, gene, frame)
        assert "reference_estimate_line" not in out


def test_dpyd_assumes_no_reference_at_all_so_its_card_is_exactly_as_before(tmp_path):
    """Owner, 2026-12-06: "Keep not determined". On a file that qualifies for every other gene, DPYD's definition read takes no absent site as reference: no assumed positions, no named pair from them."""
    got = C.call_gene("DPYD", _frame(), _reader(tmp_path, gene="DPYD"))
    assert "reference_assumed" not in got and got.get("diplotype") is None


def _grch37_reader(tmp_path, gene):
    """A synthetic variants-only GRCh37 VCF: records every kilobase across the gene's lifted span, none at any lifted defining site."""
    from core import position_resolver as P
    from core.evidence import EvidenceReader
    _ref, _own, _u, kind = C._tokens(gene)
    sites = [x for x in (P.cpic_site(gene, p, "grch37") for p in kind) if x is not None]
    chrom = sites[0].chrom
    lo, hi = min(x.pos for x in sites), max(x.pos for x in sites)
    taken = {x.pos for x in sites}
    rows = [f"{chrom}\t{q}\t.\tA\tC\t50\tPASS\t.\tGT:DP\t0/1:30" for q in range(lo - 19_000, hi + 19_000, 1000) if all(abs(q - t) > 5 for t in taken)]
    rows += [f"{c}\t{1000 * i + 5000}\t.\tA\tC\t50\tPASS\t.\tGT:DP\t0/1:30" for c in ("1", "2", "3") if c != chrom for i in range(12)]
    rows.sort(key=lambda r: (r.split("\t")[0], int(r.split("\t")[1])))
    hdr = "##fileformat=VCFv4.2\n" + "".join(f"##contig=<ID={c},length=250000000>\n" for c in sorted({chrom, "1", "2", "3"}))
    hdr += ('##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Depth">\n'
            '##FILTER=<ID=PASS,Description="All filters passed">\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n')
    path = tmp_path / f"{gene}_37.vcf"
    path.write_text(hdr + "\n".join(rows) + "\n")
    gz = str(path) + ".gz"
    pysam.tabix_compress(str(path), gz, force=True)
    pysam.tabix_index(gz, preset="vcf", force=True)
    return EvidenceReader(gz, assembly="grch37")


def test_a_grch37_variants_only_file_reads_reference_at_the_lifted_positions(tmp_path):
    reader = _grch37_reader(tmp_path, "CYP2C9")
    got = C.call_gene("CYP2C9", _frame(), reader)
    ra = got["reference_assumed"]
    assert ra["n"] == ra["of"] > 0 and got["diplotype"] == "*1/*1"


def test_an_unsupported_build_never_assumes_reference(tmp_path):
    reader = _grch37_reader(tmp_path, "CYP2C9")
    reader.assembly = "grch36"
    assert "reference_assumed" not in C.call_gene("CYP2C9", _frame(), reader)


def _vcf(tmp_path, name, rows):
    """A tiny multi-chromosome variants-only VCF: rows are (contig, pos, filter, genotype)."""
    hdr = "##fileformat=VCFv4.2\n" + "".join(f"##contig=<ID={c},length=1000000>\n" for c in ("1", "2", "3"))
    hdr += ('##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Depth">\n'
            '##FILTER=<ID=PASS,Description="p">\n##FILTER=<ID=RefCall,Description="r">\n##FILTER=<ID=LowQual,Description="l">\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n')
    rows = sorted(rows, key=lambda r: (r[0], r[1]))
    path = tmp_path / f"{name}.vcf"
    path.write_text(hdr + "\n".join(f"{c}\t{p}\t.\tA\tC\t50\t{f}\t.\tGT:DP\t{g}:30" for c, p, f, g in rows) + "\n")
    gz = str(path) + ".gz"
    pysam.tabix_compress(str(path), gz, force=True)
    pysam.tabix_index(gz, preset="vcf", force=True)
    from core.evidence import EvidenceReader
    return EvidenceReader(gz)


def test_refcall_records_at_the_telomere_do_not_fail_the_file_and_the_calling_is_judged_along_the_chromosome(tmp_path):
    """DeepVariant writes many low-confidence RefCall records near each telomere (its own "this site is reference"); a file whose telomeres are crowded with them and whose body passes still qualifies."""
    from core import variants_only
    rows = [(c, 100 + 10 * i, "RefCall", "0/0") for c in ("1", "2", "3") for i in range(120)] + [(c, p, "PASS", "0/1") for c in ("1", "2", "3") for p in range(260_000, 262_000, 100)] \
        + [(c, p, "PASS", "0/1") for c in ("1", "2", "3") for p in range(510_000, 512_000, 100)]
    assert variants_only.file_blocker(_vcf(tmp_path, "refcall", rows)) is None


def test_a_body_that_fails_the_filter_still_blocks_even_with_a_clean_start(tmp_path):
    from core import variants_only
    rows = [(c, 100 + 10 * i, "PASS", "0/1") for c in ("1", "2", "3") for i in range(20)] + [(c, p, "LowQual", "0/1") for c in ("1", "2", "3") for p in range(260_000, 262_000, 20)] \
        + [(c, p, "LowQual", "0/1") for c in ("1", "2", "3") for p in range(510_000, 512_000, 20)]
    assert "failed the caller's filter" in variants_only.file_blocker(_vcf(tmp_path, "badbody", rows))
