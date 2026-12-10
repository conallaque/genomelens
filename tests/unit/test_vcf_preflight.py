# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""A VCF is one person's genotypes or it is refused.

SYNTHETIC TEST FIXTURE -- NOT A REAL PERSON. Tiny hand-written VCFs.
"""
from __future__ import annotations

import gzip

import pytest

from core import qc, vcf_preflight as pre

HDR = ("##fileformat=VCFv4.2\n##reference=GRCh38\n"
       "##contig=<ID=chr1,length=248956422>\n")
ROW = "chr1\t1000\t.\tC\tT\t50\tPASS\t.\t"


def _vcf(tmp_path, cols, rows, name="t.vcf"):
    p = tmp_path / name
    p.write_text(HDR + "#" + "\t".join(cols) + "\n" + rows)
    return str(p)


BASE = ["CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO"]


def test_a_single_sample_vcf_passes(tmp_path):
    p = _vcf(tmp_path, BASE + ["FORMAT", "S1"], ROW + "GT\t0/1\n")
    assert pre.check(p).n_samples == 1


def test_a_sites_only_vcf_is_refused(tmp_path):
    p = _vcf(tmp_path, BASE, ROW.rstrip("\t") + "\n")
    with pytest.raises(pre.VcfPreflightError, match="SITES-ONLY"):
        pre.check(p)


def test_a_sites_only_vcf_with_format_column_but_no_sample_is_refused(tmp_path):
    p = _vcf(tmp_path, BASE + ["FORMAT"], ROW + "GT\n")
    with pytest.raises(pre.VcfPreflightError, match="SITES-ONLY"):
        pre.check(p)


def test_a_multi_sample_vcf_without_a_choice_is_refused(tmp_path):
    p = _vcf(tmp_path, BASE + ["FORMAT", "A", "B"], ROW + "GT\t0/1\t1/1\n")
    with pytest.raises(pre.VcfPreflightError, match="MULTI-SAMPLE"):
        pre.check(p)


def test_an_unknown_sample_name_is_refused(tmp_path):
    p = _vcf(tmp_path, BASE + ["FORMAT", "A", "B"], ROW + "GT\t0/1\t1/1\n")
    with pytest.raises(pre.VcfPreflightError, match="not in this VCF"):
        pre.check(p, sample="C")


def test_the_chosen_sample_is_extracted_not_the_first(tmp_path):
    p = _vcf(tmp_path, BASE + ["FORMAT", "A", "B"],
             ROW + "GT\t0/1\t1/1\n" + ROW.replace("1000", "2000") + "GT\t0/0\t0/1\n")
    out = pre.single_sample_view(p, "B", str(tmp_path / "private"))
    text = open(out).read()
    chrom_line = [l for l in text.splitlines() if l.startswith("#CHROM")][0]
    assert chrom_line.endswith("FORMAT\tB")
    rows = [l.split("\t") for l in text.splitlines() if not l.startswith("#")]
    assert [r[9] for r in rows] == ["1/1", "0/1"]
    assert (tmp_path / "private") in __import__("pathlib").Path(out).parents
    assert pre.check(out).n_samples == 1


def test_a_gzipped_multi_sample_is_detected(tmp_path):
    p = tmp_path / "m.vcf.gz"
    with gzip.open(p, "wt") as f:
        f.write(HDR + "#" + "\t".join(BASE + ["FORMAT", "A", "B"]) + "\n")
    assert pre.inspect_vcf(str(p)).n_samples == 2


def test_the_pipeline_refuses_before_any_analysis(tmp_path):
    import cli
    import pipeline
    out = str(tmp_path / "out" / "report.html")
    multi = _vcf(tmp_path, BASE + ["FORMAT", "A", "B"], ROW + "GT\t0/1\t1/1\n", "m.vcf")
    sites = _vcf(tmp_path, BASE, ROW.rstrip("\t") + "\n", "s.vcf")
    for path in (multi, sites):
        args = cli.build_parser().parse_args([path, "--no-ai", "--output", out])
        assert pipeline.run_pipeline(args) == 2


def test_the_cli_declares_sample_and_assay_scope():
    import cli
    a = cli.build_parser().parse_args(["x.vcf"])
    assert a.sample is None and a.assay_scope == "UNKNOWN"
    b = cli.build_parser().parse_args(["x.vcf", "--sample", "S", "--assay-scope", "WES"])
    assert b.sample == "S" and b.assay_scope == "WES"
    with pytest.raises(SystemExit):
        cli.build_parser().parse_args(["x.vcf", "--assay-scope", "WHOLE"])


def test_the_file_hash_is_labelled_for_what_it_is(tmp_path):
    p = tmp_path / "f.txt"
    p.write_bytes(b"abc")
    import hashlib
    full = hashlib.sha256(b"abc").hexdigest()
    assert qc._file_sha256(str(p)) == full
    assert qc._file_hash(str(p)) == full[:16]
    from report import narrative
    import inspect
    assert "first 16 hex" in inspect.getsource(narrative._render_narrative_html)


def test_the_clinvar_section_states_the_assay_scope_and_the_structural_limit():
    from report import renderers
    r = {"available": True, "n_plp": 0, "n_scanned": 3, "buckets": {},
         "negative_disclaimer": "x", "disclaimer": "y", "n_actionable": 0,
         "n_carrier": 0, "n_affected": 0, "vus_in_acmg": [],
         "assay_scope": "VCF_EXCERPT",
         "assay_scope_note": "Declared an EXCERPT of a callset."}
    html = renderers.build_clinical_variants_html(r)
    assert "Assay scope: VCF_EXCERPT" in html and "EXCERPT" in html
    assert "structural and copy-number variants" in html


def test_an_undeclared_scope_is_stated_as_such():
    from risk import clinical_variants as cvm
    assert "not declared" in cvm.SCOPE_NOTES["UNKNOWN"]
    # ARRAY was added in lane B, phase 3: a genotyping array exported as VCF is declared as such, not as sequence
    assert set(cvm.SCOPE_NOTES) == {"WGS", "WES", "PANEL", "VCF_EXCERPT", "ARRAY", "UNKNOWN"}
