# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""A genotyping array exported as VCF is read as a chip, not stamped as a whole genome (lane B, phase 3; open defect S1).

THE DEFECT. `core/assay.stamp_from_path` stamped every VCF whole-genome, and the VCF stage re-stamped it whole-genome after enrichment, so an array's genotypes exported as VCF were read as
sequence: the report said "not covered by this sequencing" about loci that were never probed, the read-only-on-arrays modules (ROH, the chip reliability note on a positive) saw a genome, and a missing
call looked like a reference call. Now a VCF is sequence-derived UNLESS its own header or FORMAT keys say it is an array's, or the person declares it (`--assay-scope ARRAY`); a declaration of a
sequence scope beats the header; a file with only weak signals (no depth, rsIDs everywhere) is NOT called an array. SYNTHETIC files and frames only: no genome is read.
"""
from __future__ import annotations

import gzip
from types import SimpleNamespace

import pandas as pd
import pytest

from core import assay as A
from core.rsid_coordinates import lookup
from pipeline.context import RunContext

COLS = "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n"


def vcf(tmp_path, header_lines=(), rows=(("1", 100, "rs1", "A", "G", "GT", "0/1"),), name="in.vcf"):
    text = "##fileformat=VCFv4.2\n" + "".join(f"{h}\n" for h in header_lines) + COLS
    text += "".join(f"{c}\t{p}\t{i}\t{r}\t{a}\t50\tPASS\t.\t{fmt}\t{gt}\n" for c, p, i, r, a, fmt, gt in rows)
    path = tmp_path / name
    path.write_text(text)
    return str(path)


# ── the evidence ────────────────────────────────────────────────────────────────────────────────

@pytest.mark.parametrize("header, token", [
    ("##source=gtc2vcf 1.20", "gtc2vcf"),
    ("##bcftools_convertCommand=convert --tsv2vcf 23andme.txt -f ref.fa -s me", "tsv2vcf"),
    ("##source=Illumina GenomeStudio 2.0 Infinium Global Screening Array", "genomestudio"),
    ("##source=Axiom Analysis Suite 5.1", "axiom"),
    ("##source=AncestryDNA export", "ancestrydna"),
])
def test_a_header_that_names_an_array_tool_or_vendor_is_array_evidence(tmp_path, header, token):
    ok, why = A.vcf_array_evidence(vcf(tmp_path, [header]))
    assert ok and token in why


def test_the_arrays_intensity_keys_and_allele_labels_are_array_evidence(tmp_path):
    ok, why = A.vcf_array_evidence(vcf(tmp_path, rows=[("1", 100, "rs1", "A", "G", "GT:BAF:LRR", "0/1:0.49:0.02")]))
    assert ok and "BAF and LRR" in why
    ok, why = A.vcf_array_evidence(vcf(tmp_path, ['##INFO=<ID=ALLELE_A,Number=1,Type=Integer,Description="a">']))
    assert ok and "ALLELE_A" in why


@pytest.mark.parametrize("header", [
    "##source=GATK HaplotypeCaller 4.7.0.0", "##source=DRAGEN 4.2.4 (Illumina)", "##source=PLINKv1.90", "##bcftools_callCommand=call -mv", "##reference=file:///ref/GRCh38.fa",
])
def test_a_sequencing_header_or_a_name_that_does_not_decide_is_not_array_evidence(tmp_path, header):
    ok, why = A.vcf_array_evidence(vcf(tmp_path, [header], rows=[("1", 100, "rs1", "A", "G", "GT:DP:GQ", "0/1:30:99")]))
    assert not ok and why.startswith("no array evidence")


def test_weak_signals_alone_do_not_make_an_array(tmp_path):
    """Genotypes only, an rsID on every record, no depth: a phased reference extract or a genotype-only panel looks exactly like that, and is sequence-derived."""
    rows = [("1", 100 + i, f"rs{i}", "A", "G", "GT", "0|1") for i in range(300)]
    ok, _why = A.vcf_array_evidence(vcf(tmp_path, rows=rows))
    assert not ok


def test_an_unreadable_file_is_not_shown_to_be_an_array_and_never_raises(tmp_path):
    assert A.vcf_array_evidence(str(tmp_path / "missing.vcf")) == (False, "unreadable")
    bad = tmp_path / "bad.vcf.gz"
    bad.write_bytes(b"not gzip at all")
    assert A.vcf_array_evidence(str(bad))[0] is False


def test_a_gzipped_array_vcf_is_read_too(tmp_path):
    path = tmp_path / "chip.vcf.gz"
    with gzip.open(path, "wt") as fh:
        fh.write("##fileformat=VCFv4.2\n##source=gtc2vcf 1.20\n" + COLS + "1\t100\trs1\tA\tG\t.\t.\t.\tGT\t0/1\n")
    assert A.vcf_array_evidence(str(path))[0] is True


# ── the stamp ───────────────────────────────────────────────────────────────────────────────────

def frame():
    df = pd.DataFrame({"chrom": ["1"], "pos": [100], "genotype": ["AG"]}, index=["rs1"])
    df.index.name = "rsid"
    return df


def test_an_array_vcf_is_stamped_as_a_chip_and_is_not_a_variant_only_callset(tmp_path):
    f = A.stamp_from_path(frame(), vcf(tmp_path, ["##source=gtc2vcf 1.20"]))
    assert A.assay_of(f) == A.ARRAY and f.attrs["variant_only_callset"] is False
    assert "gtc2vcf" in f.attrs[A.ATTR_BASIS]


def test_a_sequencing_vcf_is_still_stamped_whole_genome(tmp_path):
    f = A.stamp_from_path(frame(), vcf(tmp_path, ["##source=GATK HaplotypeCaller"], rows=[("1", 100, ".", "A", "G", "GT:DP", "0/1:30")]))
    assert A.assay_of(f) == A.WGS and "variant_only_callset" not in f.attrs and "no array evidence" in f.attrs[A.ATTR_BASIS]


def test_a_text_export_is_still_a_chip(tmp_path):
    txt = tmp_path / "genome.txt"
    txt.write_text("# rsid\tchromosome\tposition\tgenotype\nrs1\t1\t100\tAG\n")
    f = A.stamp_from_path(frame(), str(txt))
    assert A.assay_of(f) == A.ARRAY and "variant_only_callset" not in f.attrs


def test_declaring_array_stamps_a_plain_vcf_as_a_chip(tmp_path):
    f = A.stamp_from_path(frame(), vcf(tmp_path, rows=[("1", 100, "rs1", "A", "G", "GT", "0/1")]), declared="ARRAY")
    assert A.assay_of(f) == A.ARRAY and "declared ARRAY" in f.attrs[A.ATTR_BASIS]


def test_declaring_a_sequence_scope_beats_the_header_and_the_conflict_is_recorded(tmp_path):
    f = A.stamp_from_path(frame(), vcf(tmp_path, ["##source=gtc2vcf 1.20"]), declared="WGS")
    assert A.assay_of(f) == A.WGS and "gtc2vcf" in f.attrs["genomelens_assay_conflict"]
    for scope in ("WES", "PANEL", "VCF_EXCERPT"):
        assert A.assay_of(A.stamp_from_path(frame(), vcf(tmp_path), declared=scope)) == A.WGS


def test_an_undeclared_or_unknown_scope_leaves_the_decision_to_the_evidence(tmp_path):
    for declared in (None, "", "UNKNOWN"):
        assert A.assay_of(A.stamp_from_path(frame(), vcf(tmp_path, ["##source=gtc2vcf 1.20"]), declared=declared)) == A.ARRAY
        assert A.assay_of(A.stamp_from_path(frame(), vcf(tmp_path), declared=declared)) == A.WGS


# ── the pipeline reads it the same way at both stamping sites ───────────────────────────────────

def _stage_frame(tmp_path, header, fmt, gt, assay_scope="UNKNOWN"):
    c = lookup("rs75961395")                                         # CFTR G85E: a carrier-panel SNV the registry places
    rows = [(str(c.chrom), int(c.pos), ".", c.ref.upper(), "A", fmt, gt)]
    path = vcf(tmp_path, header, rows=rows)
    empty = pd.DataFrame(columns=["chrom", "pos", "genotype"])
    empty.index.name = "rsid"
    empty.attrs["build"] = "grch38"
    A.stamp_from_path(empty, path, declared=assay_scope)             # what intake did
    ctx = RunContext(SimpleNamespace(dna_file=path, assay_scope=assay_scope))
    ctx.snps_df, ctx.detected_build = empty, "grch38"
    from pipeline.stages import vcf as stage
    stage.run(ctx)
    return ctx.snps_df


def test_the_vcf_stage_keeps_an_array_vcf_a_chip(tmp_path):
    f = _stage_frame(tmp_path, ["##source=gtc2vcf 1.20"], "GT:BAF:LRR", "0/1:0.5:0.0")
    assert A.assay_of(f) == A.ARRAY and f.attrs.get("variant_only_callset") is False


def test_the_vcf_stage_still_stamps_a_sequencing_vcf_whole_genome(tmp_path):
    f = _stage_frame(tmp_path, ["##source=GATK HaplotypeCaller"], "GT:DP", "0/1:30")
    assert A.assay_of(f) == A.WGS


def test_the_vcf_stage_honors_a_declaration(tmp_path):
    f = _stage_frame(tmp_path, [], "GT:DP", "0/1:30", assay_scope="ARRAY")
    assert A.assay_of(f) == A.ARRAY


# ── what reads the stamp ────────────────────────────────────────────────────────────────────────

def test_a_chip_positive_exported_as_vcf_gets_the_chip_reliability_note_and_a_sequenced_one_does_not(tmp_path):
    from risk.carrier import analyze_carriers
    chip = analyze_carriers(_stage_frame(tmp_path, ["##source=gtc2vcf 1.20"], "GT:BAF:LRR", "0/1:0.5:0.0"))
    seq = analyze_carriers(_stage_frame(tmp_path, ["##source=GATK HaplotypeCaller"], "GT:DP", "0/1:30"))
    g85e = next(r for r in chip["carriers"] if r["rsid"] == "rs75961395")
    assert g85e["array_ppv"]["tier"] == "research" and chip["array_ppv_summary"]["annotated"] >= 1
    assert all("array_ppv" not in r for r in seq["carriers"]) and "array_ppv_summary" not in seq


def test_runs_of_homozygosity_are_not_refused_as_sequence_input_for_an_array_vcf(tmp_path):
    """ROH is refused for a sequence callset (it cannot represent homozygous reference) and is valid on an array's genotypes."""
    from risk.roh import detect_roh
    rows = [{"chrom": "1", "pos": 1_000_000 + 10_000 * i, "genotype": "AA" if i % 5 else "AG"} for i in range(400)]
    df = pd.DataFrame(rows, index=[f"rs{i}" for i in range(400)])
    df.index.name = "rsid"
    df.attrs["build"] = "grch37"
    chip = A.stamp_from_path(df.copy(), vcf(tmp_path, ["##source=gtc2vcf 1.20"]))
    seq = A.stamp_from_path(df.copy(), vcf(tmp_path, ["##source=GATK HaplotypeCaller"], rows=[("1", 100, ".", "A", "G", "GT:DP", "0/1:30")]))
    assert (detect_roh(seq).get("parameters") or {}).get("reason") == "sequence_input_unsupported"
    assert (detect_roh(chip).get("parameters") or {}).get("reason") != "sequence_input_unsupported"


# ── the declaration is a choice the program offers ──────────────────────────────────────────────

def test_the_assay_scope_flag_accepts_array_and_the_report_has_words_for_it():
    import cli
    from risk.clinical_variants import SCOPE_NOTES
    from tools.run import web_page
    assert cli.build_parser().parse_args(["x.vcf", "--assay-scope", "ARRAY"]).assay_scope == "ARRAY"
    assert "array" in SCOPE_NOTES["ARRAY"].lower() and "not looked for" in SCOPE_NOTES["ARRAY"]
    assert "ARRAY" in web_page._PAGE
