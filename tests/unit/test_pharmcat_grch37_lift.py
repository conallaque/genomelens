# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""PharmCAT on a GRCh37 file (core/pharmcat_lift37.py): its positions moved to GRCh38, the reference-base trap (E-716), missing sites, the license gate.

The synthetic GRCh37 gVCF holds reference blocks over CYP3A5 rs776746 (GRCh37 7:99270539, reference C; GRCh38 reference T) and CYP2D6 rs16947 (GRCh37 22:42523943,
reference A; GRCh38 reference G). A GRCh37 reference call at either is the GRCh38 ALTERNATE allele; written as "reference" it would call CYP3A5 *1 (an expressor)
for a person who is *3/*3."""
from __future__ import annotations

import gzip
import json
import shutil
from pathlib import Path

import pytest

from core import pharmcat_calls as PC
from core import pharmcat_lift37 as L
from report.pages.pharmcat import build_pharmcat_html

ROWS = L.load_table()
BY_RSID = {r["rsid"]: r for r in ROWS}
HEAD = ("##fileformat=VCFv4.2\n##contig=<ID=7,length=159138663>\n##contig=<ID=22,length=51304566>\n"
        '##INFO=<ID=END,Number=1,Type=Integer,Description="End">\n##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS\n")
BLOCKS = ("7\t99270500\t.\tA\t<NON_REF>\t.\t.\tEND=99270600\tGT\t0/0\n"
          "22\t42523900\t.\tC\t<NON_REF>\t.\t.\tEND=42524000\tGT\t0/0\n")


def _rec(text: str, rsid: str) -> list[str]:
    return next(line.split("\t") for line in text.splitlines() if not line.startswith("#") and line.split("\t")[2] == rsid)


def test_the_table_places_every_position_and_marks_the_seven_reference_differences():
    assert len(ROWS) == 1226 and all(r["lifted"] for r in ROWS)
    assert (BY_RSID["rs776746"]["pos37"], BY_RSID["rs776746"]["ref37"], BY_RSID["rs776746"]["ref38"]) == (99270539, "C", "T")
    assert (BY_RSID["rs16947"]["pos37"], BY_RSID["rs16947"]["ref37"], BY_RSID["rs16947"]["ref38"]) == (42523943, "A", "G")
    assert sorted(r["rsid"] for r in ROWS if r["ref_differs"]) == sorted(
        ["rs1801265", "rs6025", "rs776746", "rs3758581", "rs1135840", "rs16947", "rs1058164"])


def test_a_grch37_reference_block_becomes_the_grch38_alternate_at_the_trap_sites():
    rows = [BY_RSID["rs776746"], BY_RSID["rs16947"]]
    res = L.lift_genotypes(rows, HEAD + BLOCKS, gvcf=True)
    a, b = _rec(res.vcf_text, "rs776746"), _rec(res.vcf_text, "rs16947")
    assert (a[0], a[1], a[3], a[4], a[9]) == ("chr7", "99672916", "T", "C", "1/1"), "CYP3A5 *3/*3 on GRCh38, not reference"
    assert (b[0], b[1], b[3], b[4], b[9]) == ("chr22", "42127941", "G", "A", "1/1")
    assert res.n_ref_converted == 2 and res.n_written == 2 and not res.missing


def test_variants_only_file_reads_an_absent_site_as_grch37_reference_and_counts_it():
    res = L.lift_genotypes([BY_RSID["rs776746"]], HEAD, gvcf=False)
    assert _rec(res.vcf_text, "rs776746")[9] == "1/1" and res.n_absent_read_as_ref == 1


def test_a_heterozygous_record_is_written_against_the_grch38_reference():
    het = HEAD + "7\t99270539\trs776746\tC\tT\t50\tPASS\t.\tGT\t0/1\n"
    r = _rec(L.lift_genotypes([BY_RSID["rs776746"]], het, gvcf=False).vcf_text, "rs776746")
    assert (r[3], r[4], r[9]) == ("T", "C", "0/1"), "one C (GRCh38 alternate) and one T (GRCh38 reference)"


def test_uncovered_no_call_and_unlifted_sites_are_missing_with_their_reason_never_reference():
    rows = [BY_RSID["rs776746"], BY_RSID["rs16947"], {**BY_RSID["rs3758581"], "lifted": False, "reason": "chains of equal score disagree"}]
    nocall = HEAD + "22\t42523943\trs16947\tA\tG\t.\t.\t.\tGT\t./.\n"
    res = L.lift_genotypes(rows, nocall, gvcf=True)
    why = {m["rsid"]: m["reason"] for m in res.missing}
    assert why["rs776746"].startswith("no record") and why["rs16947"] == "no genotype at this position"
    assert why["rs3758581"] == "not lifted: chains of equal score disagree"
    assert res.n_written == 0 and "rs776746" not in res.vcf_text


def test_a_haploid_call_stays_haploid_and_a_position_without_an_rsid_is_named_by_place():
    x = next(r for r in ROWS if r["chrom"] == "chrX" and r["rsid"] == "." and len(r["ref38"]) == 1 and not r["ref_differs"])
    blk = HEAD.replace("##contig=<ID=7", "##contig=<ID=X,length=155270560>\n##contig=<ID=7") + f"X\t{x['pos37'] - 5}\t.\tA\t<NON_REF>\t.\t.\tEND={x['pos37'] + 5}\tGT\t0\n"
    line = next(v.split("\t") for v in L.lift_genotypes([x], blk, gvcf=True).vcf_text.splitlines() if v.startswith("chrX\t"))
    assert (int(line[1]), line[9]) == (x["pos38"], "0")
    assert L.lift_genotypes([x], HEAD, gvcf=True).missing[0]["rsid"] == f"chrX:{x['pos38']}"


def test_the_gate_a_build_without_the_table_says_not_run(tmp_path, monkeypatch):
    monkeypatch.setattr(L, "TABLE", tmp_path / "absent.tsv.gz")
    monkeypatch.setattr(L, "table_available", lambda path=None: False)
    vcf = tmp_path / "x.vcf"
    vcf.write_text(HEAD)
    r = PC.run_pharmcat(str(vcf), "grch37", tmp_path)
    assert r.status == PC.NOT_RUN and "not in this build" in r.reason
    from core.data_licence import ASSETS, CommercialUse
    assert ASSETS["grch37_pharmcat_lift"].commercial_use is CommercialUse.UNREVIEWED


def test_the_section_names_the_lift_and_lists_every_missing_position():
    d = json.loads((Path(__file__).resolve().parents[1] / "fixtures" / "pharmcat" / "na12878_pharmcat_genes.json").read_text())
    lift = {"n_positions": 1226, "n_written": 1224, "n_absent_read_as_ref": 1200, "n_ref_converted": 5,
            "missing": [{"gene": "CFTR", "rsid": "rs1", "reason": "no record: the site is not covered in this gVCF"},
                        {"gene": "CFTR", "rsid": "rs2", "reason": "no record: the site is not covered in this gVCF"}]}
    run = {"status": PC.RAN, "genes": d["genes"], "pharmcat_version": "3.4.0", "data_version": d["data_version"], "absent_to_ref": False, "gvcf": False, "lift": lift}
    html = build_pharmcat_html({"per_gene": {}}, run)
    assert L.LIFT_LABEL in html and "1,200 positions this variants-only file does not list" in html
    assert "Positions PharmCAT read as missing (2 of 1,226)" in html and "rs1, rs2" in html and "print-open" in html
    assert "--absent-to-ref" not in html


def _installed() -> bool:
    try:
        from core.external_callers import java_home, resolve_tool
        from core.paths import reference_dir
        resolve_tool(PC.TOOL_KEY, allow_copyleft=True)
        return java_home() is not None and (reference_dir() / "genome" / "GRCh38.fa.fai").is_file() and shutil.which("bcftools") is not None
    except Exception:
        return False


@pytest.mark.skipif(not _installed(), reason="PharmCAT, Java 17, bcftools or the GRCh38 reference is not on this machine")
def test_a_real_run_on_a_synthetic_grch37_gvcf_calls_cyp3a5_star3_homozygous(tmp_path):
    g = tmp_path / "synthetic.grch37.g.vcf.gz"
    g.write_bytes(gzip.compress((HEAD + BLOCKS).encode()))
    r = PC.run_pharmcat(str(g), "grch37", tmp_path)
    assert r.status == PC.RAN, r.reason
    assert [d["label"] for d in r.genes["CYP3A5"]["diplotypes"]] == ["*3/*3"]
    lift = r.lift
    assert lift["n_ref_converted"] == 2 and lift["n_absent_read_as_ref"] == 0
    assert lift["n_written"] + len(lift["missing"]) == 1226 and all(m["reason"].startswith("no record") for m in lift["missing"])
