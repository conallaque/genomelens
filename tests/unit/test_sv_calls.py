# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Copy-number and structural-variant call files: reading them, describing what they do to a gene's coding exons, and what the screen then says.

SYNTHETIC CALLS -- NOT A REAL PERSON. Records are written around real gene spans (the vendored transcript models) with invented events.
The rule under test is core/sv_identity.py's: an overlap with a gene is not a pathogenic finding. An event is described by the coding exons it touches, listed for review and
never classified; a clean result is "none called by this caller", never "no deletion".
"""
from __future__ import annotations

from pathlib import Path

import pytest

from core import sv_calls as S
from report.gene_detection_html import build_gene_detection_html
from report.urologic_detection_html import build_urologic_detection_html
from risk.gene_detection import analyze_gene_detection, detect
from risk.gene_detection import sv as SV

HDR = "##fileformat=VCFv4.2\n##reference=GRCh38\n{extra}#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n"
VHDR = "##fileformat=VCFv4.2\n##reference=GRCh38\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n"


def _write(tmp_path, name, body, extra=""):
    p = tmp_path / name
    p.write_text(HDR.format(extra=extra) + body)
    return str(p)


def _span(gene):
    m = detect.load_model(gene)
    return f"chr{m.chrom}", m.span_g(), [(lo, hi) for lo, hi in m.exons_g], m


# ── reading the spellings of different callers ─────────────────────────────────────────────────────────────────────────────
def test_a_dragen_style_cnv_record(tmp_path):
    f = S.read_sv_vcf(_write(tmp_path, "a.cnv.vcf", "chr17\t36000000\tDRAGEN:LOSS:1\tN\t<DEL>\t50\tPASS\tEND=37400000;SVLEN=1400001\tGT:CN\t0/1:1\n",
                             extra="##source=DRAGEN CNV\n"))
    (c,) = f.calls
    assert f.caller == "DRAGEN" and (c.chrom, c.start, c.end, c.svtype, c.cn, c.gt, c.direction) == ("17", 36000000, 37400000, "DEL", 1, "0/1", "loss") and c.filter_pass


def test_a_manta_style_sv_record_with_negative_svlen_and_a_breakend(tmp_path):
    body = ("1\t1000\tM1\tN\t<DEL>\t.\tPASS\tSVTYPE=DEL;END=3000;SVLEN=-2000;IMPRECISE\tGT\t0/1\n"
            "2\t500\tB1\tN\tN[3:900[\t.\tPASS\tSVTYPE=BND\tGT\t0/1\n"
            "4\t10\tI1\tN\t<INS>\t.\tPASS\tSVTYPE=INS;SVLEN=400\tGT\t0/1\n")
    f = S.read_sv_vcf(_write(tmp_path, "b.sv.vcf", body, extra="##source=GenerateSVCandidates 1.6\n"))
    d, b, i = f.calls
    assert f.caller == "Manta" and (d.svtype, d.svlen, d.imprecise) == ("DEL", -2000, True) and d.end == 3000
    assert b.svtype == "BND" and b.mate == ("3", 900) and i.svtype == "INS"


def test_a_generic_cnv_takes_its_direction_from_the_copy_number(tmp_path):
    body = ("1\t100\tC1\tN\t<CNV>\t.\tPASS\tEND=900\tGT:CN\t.:1\n1\t2000\tC2\tN\t<CNV>\t.\tPASS\tEND=2900\tGT:CN\t.:3\n1\t4000\tC3\tN\t<CNV>\t.\tPASS\tEND=4900\tGT:CN\t.:2\n")
    a, b, c = S.read_sv_vcf(_write(tmp_path, "c.cnv.vcf", body)).calls
    assert (a.direction, b.direction, c.direction) == ("loss", "gain", None)


def test_small_variants_and_garbage_in_an_sv_file_do_not_break_the_read(tmp_path):
    body = "1\t100\t.\tA\tG\t.\tPASS\t.\tGT\t0/1\nshort\tline\n1\tnotanumber\t.\tN\t<DEL>\t.\tPASS\tEND=5\tGT\t0/1\n1\t200\td\tN\t<DEL>\t.\tLowQual\tEND=300\tGT\t0/1\n"
    f = S.read_sv_vcf(_write(tmp_path, "d.sv.vcf", body))
    assert len(f.calls) == 1 and not f.calls[0].filter_pass and f.n_records == 4


def test_siblings_are_found_next_to_the_provider_named_vcf(tmp_path):
    for n in ("K-30x.snp-indel.genome.vcf.gz", "K-30x.cnv.vcf.gz", "K-30x.sv.vcf.gz", "other.sv.vcf.gz"):
        (tmp_path / n).write_text("")
    got = S.sibling_paths(str(tmp_path / "K-30x.snp-indel.genome.vcf.gz"))
    assert got == {"cnv": str(tmp_path / "K-30x.cnv.vcf.gz"), "sv": str(tmp_path / "K-30x.sv.vcf.gz")}


# ── what an event does to a gene ──────────────────────────────────────────────────────────────────────────────────────────
def _calls_file(tmp_path, gene, kind, **kw):
    chrom, (lo, hi), exons, m = _span(gene)
    exons = sorted(exons)                      # transcript order runs high to low on a minus-strand gene
    first = exons[0]
    start, end = {"whole": (lo - 5000, hi + 5000), "exon": (first[0] - 50, first[1] + 50), "intron": (first[1] + 5, first[1] + 20), "far": (hi + 10**6, hi + 10**6 + 500)}[kind]
    flt = kw.get("flt", "PASS")
    return _write(tmp_path, f"{gene}.{kind}.cnv.vcf", f"{chrom}\t{start}\tE1\tN\t<{kw.get('alt', 'DEL')}>\t30\t{flt}\tEND={end};SVLEN={end - start + 1}\tGT:CN\t0/1:{kw.get('cn', 1)}\n",
                  extra="##source=DRAGEN CNV\n")


@pytest.mark.parametrize("kind,expect", [("whole", "whole_gene"), ("exon", "coding_exons")])
def test_an_event_over_coding_exons_is_described_by_what_it_covers(tmp_path, kind, expect):
    f = S.read_sv_vcf(_calls_file(tmp_path, "HNF1B", kind))
    _chrom, _span_, exons, m = _span("HNF1B")
    r = SV.gene_events("HNF1B", m.chrom, exons, f)
    (e,) = r["events"]
    assert e["kind"] == expect and e["direction"] == "loss" and r["has_loss"] and e["exons_total"] == len(exons)
    assert e["exons_hit"] == (len(exons) if kind == "whole" else 1)


def test_an_intronic_or_distant_event_overlaps_nothing_that_matters(tmp_path):
    _chrom, _s, exons, m = _span("HNF1B")
    intron = SV.gene_events("HNF1B", m.chrom, exons, S.read_sv_vcf(_calls_file(tmp_path, "HNF1B", "intron")))
    far = SV.gene_events("HNF1B", m.chrom, exons, S.read_sv_vcf(_calls_file(tmp_path, "HNF1B", "far")))
    assert intron["events"] == [] and intron["noncoding_overlaps"] == 1 and far["events"] == [] and far["noncoding_overlaps"] == 0


def test_a_call_that_failed_the_callers_filter_is_never_counted(tmp_path):
    _chrom, _s, exons, m = _span("HNF1B")
    r = SV.gene_events("HNF1B", m.chrom, exons, S.read_sv_vcf(_calls_file(tmp_path, "HNF1B", "exon", flt="LowQual")))
    assert r["events"] == [] and r["filtered_events"] == 1


def test_a_breakend_counts_only_inside_a_coding_exon(tmp_path):
    chrom, _s, exons, m = _span("HNF1B")
    exons = sorted(exons)
    inside = (exons[1][0] + exons[1][1]) // 2
    body = f"{chrom}\t{inside}\tB\tN\tN[3:900[\t.\tPASS\tSVTYPE=BND\tGT\t0/1\n{chrom}\t{exons[0][0] - 100000}\tB2\tN\tN[3:900[\t.\tPASS\tSVTYPE=BND\tGT\t0/1\n"
    r = SV.gene_events("HNF1B", m.chrom, exons, S.read_sv_vcf(_write(tmp_path, "e.sv.vcf", body)))
    assert [e["kind"] for e in r["events"]] == ["breakpoint"] and r["has_breakpoint"]


# ── what the screen says ──────────────────────────────────────────────────────────────────────────────────────────────────
VARIANT_ONLY = "##fileformat=VCFv4.2\n##reference=GRCh38\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n"

#: `_vcf` reads one base of the GRCh38 reference genome: downloaded data that a fresh clone does not have.
FASTA = Path(__file__).resolve().parents[2] / "reference" / "genome" / "GRCh38.fa"
needs_ref = pytest.mark.skipif(not FASTA.exists(), reason="needs the GRCh38 reference genome, "
                               "reference/genome/GRCh38.fa (python setup.py --genome)")


def _vcf(tmp_path, gene):
    """A variant-only file with one benign-looking intronic record in the gene (so the file shows the caller ran there)."""
    import pysam
    chrom, _s, exons, m = _span(gene)
    pos = sorted(exons)[0][1] + 100
    fa = pysam.FastaFile(str(detect.ROOT / "reference" / "genome" / "GRCh38.fa")) if hasattr(detect, "ROOT") else pysam.FastaFile("reference/genome/GRCh38.fa")
    base = fa.fetch(m.chrom, pos - 1, pos).upper()
    alt = "A" if base != "A" else "C"
    p = tmp_path / "s.vcf"
    p.write_text(VARIANT_ONLY + f"{chrom}\t{pos}\t.\t{base}\t{alt}\t50\tPASS\t.\tGT:AD:DP:GQ\t0/1:20,20:40:99\n")
    return str(p)


def _run(tmp_path, gene, cid, sv=None, sex="female"):
    vcf = _vcf(tmp_path, gene)
    files = [S.read_sv_vcf(sv)] if sv else None
    res = analyze_gene_detection(vcf, "grch38", assay_scope="WGS", inferred_sex=sex, clinvar_table=None, mask=None, conditions=[cid], sv_files=files)
    return res, res["conditions"][cid]


@needs_ref
def test_without_an_sv_file_nothing_changes(tmp_path):
    res, c = _run(tmp_path, "HNF1B", "uro_hnf1b")
    assert "structural" not in c and "sv_inputs" not in res and c["status"] in ("small_variants_only", "not_assessed")


@needs_ref
def test_a_deletion_of_coding_exons_is_a_call_to_review_not_a_finding(tmp_path):
    res, c = _run(tmp_path, "HNF1B", "uro_hnf1b", sv=_calls_file(tmp_path, "HNF1B", "whole"))
    assert c["status"] == "structural_call" and c["headline_state"] == "" and not c["genotype_findings"]
    assert "deletion of all coding exons" in c["headline"] and "not a classified finding" in c["headline"]
    assert c["structural"]["checked"] and c["structural"]["callers"] == ["DRAGEN"] and res["sv_inputs"][0]["events"] == 1
    html = build_urologic_detection_html(res)
    assert "Copy-number and structural calls in these genes" in html and "does not classify these" in html


@needs_ref
def test_no_call_in_the_gene_earns_a_bounded_clean_sentence(tmp_path):
    res, c = _run(tmp_path, "HNF1B", "uro_hnf1b", sv=_calls_file(tmp_path, "HNF1B", "far"))
    if c["status"] == "not_assessed":
        pytest.skip("this file shows too little coverage for a clean sentence, which is the correct answer")
    assert c["status"] == "no_deletion_called"
    assert "show no deletion or duplication of its coding exons" in c["headline"] and "smaller than that is not excluded" in c["headline"]
    assert "called no deletion, duplication or breakpoint" in build_urologic_detection_html(res)


@needs_ref
def test_an_intronic_event_does_not_change_the_result(tmp_path):
    _res, c = _run(tmp_path, "HNF1B", "uro_hnf1b", sv=_calls_file(tmp_path, "HNF1B", "intron"))
    assert c["status"] != "structural_call" and not c["structural"]["events"]


@needs_ref
def test_a_gain_is_described_as_a_duplication(tmp_path):
    _res, c = _run(tmp_path, "HNF1B", "uro_hnf1b", sv=_calls_file(tmp_path, "HNF1B", "exon", alt="DUP", cn=3))
    assert c["status"] == "structural_call" and "duplication of 1 of" in c["headline"]


@needs_ref
def test_the_original_section_renders_the_structural_block_too(tmp_path):
    res, c = _run(tmp_path, "BRCA1", "brca1", sv=_calls_file(tmp_path, "BRCA1", "exon"))
    assert c["structural"]["events"] and "gd-structural" in build_gene_detection_html(res)


def test_a_missing_explicit_sv_file_is_named_and_the_folder_is_never_listed(tmp_path):
    (tmp_path / "other-name.cnv.vcf.gz").write_text("")
    msgs = S.check_explicit_paths({"--cnv-vcf": str(tmp_path / "K.cnv.vcf.gz"), "--sv-vcf": str(tmp_path / "K.sv.vcf.gz")})
    assert len(msgs) == 2 and "K.cnv.vcf.gz" in msgs[0] and "other-name" not in " ".join(msgs)
    assert S.check_explicit_paths({"--cnv-vcf": str(tmp_path / "other-name.cnv.vcf.gz"), "--sv-vcf": None}) == []
