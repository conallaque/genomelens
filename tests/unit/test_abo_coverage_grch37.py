# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""ABO blood-type coverage reads 4 of 4 when a GRCh37 VCF holds all four sites (P1, 2026-12-01, the project's request: "blood abo type coverage should be at 4/4 and not 75%").

The cause, reproduced on public PGP genomes (rc23 change audit, 8 of 50 at 3 of 4): the O-allele determinant rs8176719 is an insertion that dbSNP spells with an empty REF, and its GRCh37
`original_pos` (esummary) counts the base after the insertion point, while a VCF writes the insertion at its anchor, one base earlier (freeBayes: TA>TCA at 9:136,132,908). The record
never met its rsID, so ABO read "B or O" and the panel 3 of 4; and an explicit dosage record was not counted as covered even where it was read. SYNTHETIC VCFs only.
"""
from __future__ import annotations

import contextlib
import io

import pandas as pd
import pytest

from core import panel_callability as PC
from core.genome_input import enrich_and_profile_vcf
from core.locus_resolution import explicit_dosage_evidence, resolve_locus
from wellness.blood_type import _ABO_MARKERS, analyze_abo

HEADER = ["##fileformat=VCFv4.1", "##source=freeBayes v0.9.21", "##contig=<ID=chr9,length=141213431,assembly=hg19>",
          '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">', "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS"]
#: the three substitution markers on GRCh37 (B backbone, homozygous), as a public genome's file writes them
SNVS = ["chr9\t136131315\t.\tC\tG\t50\tPASS\t.\tGT\t1/1", "chr9\t136131322\t.\tG\tT\t50\tPASS\t.\tGT\t1/1", "chr9\t136131592\t.\tG\tC\t50\tPASS\t.\tGT\t1/1"]
MARKERS = list(_ABO_MARKERS)


def _frame(tmp_path, records):
    p = tmp_path / "abo.vcf"
    p.write_text("\n".join(HEADER + records) + "\n")
    e = pd.DataFrame(columns=["chrom", "pos", "genotype"])
    e.index.name = "rsid"
    with contextlib.redirect_stdout(io.StringIO()):
        df, _ = enrich_and_profile_vcf(e, str(p), "grch37", log=lambda *a: None)
    return df


def _coverage(df):
    return PC.measure(df, "ABO / blood type", MARKERS, "wgs")


@pytest.mark.parametrize("gt,copies,o_alleles", [("1/1", 2, 0), ("0/1", 1, 1)])
def test_a_freebayes_insertion_record_types_the_o_allele_and_all_four_sites_are_covered(tmp_path, gt, copies, o_alleles):
    df = _frame(tmp_path, [*SNVS, f"chr9\t136132908\t.\tTA\tTCA\t50\tPASS\t.\tGT\t{gt}"])
    assert int(df.loc["rs8176719", "alt_dosage"]) == copies and df.loc["rs8176719", "source"] == "wgs"
    cov = _coverage(df)
    assert (cov.called, cov.requested_loci) == (4, 4)
    r = analyze_abo(df)
    ev = {e["rsid"]: e for e in r["evidence"]}
    assert ev["rs8176719"]["interpretation"].endswith(f"→ {o_alleles} O allele(s)")
    assert r["common_o1_deletion_copies"] == o_alleles


def test_the_minimal_spelling_of_the_same_insertion_matches_too(tmp_path):
    df = _frame(tmp_path, [*SNVS, "chr9\t136132908\t.\tT\tTC\t50\tPASS\t.\tGT\t0/1"])
    assert int(df.loc["rs8176719", "alt_dosage"]) == 1 and _coverage(df).called == 4


@pytest.mark.parametrize("ref,alt", [("TA", "TGA"), ("TC", "TCC")])
def test_another_insertion_or_one_inside_a_run_of_the_inserted_base_is_not_read_as_rs8176719(tmp_path, ref, alt):
    """TA>TGA inserts another base; TC>TCC inserts C beside a C, which could be the same event written at another position. Neither is typed; the record stays a marker."""
    df = _frame(tmp_path, [*SNVS, f"chr9\t136132908\t.\t{ref}\t{alt}\t50\tPASS\t.\tGT\t1/1"])
    assert "rs8176719" not in df.index or pd.isna(df.loc["rs8176719"].get("alt_dosage"))
    assert _coverage(df).called == 3


def test_a_file_with_no_record_at_the_insertion_reads_three_of_four_with_the_reason(tmp_path):
    df = _frame(tmp_path, SNVS)
    cov = _coverage(df)
    assert cov.called == 3
    (o,) = [x for x in cov.outcomes if x.locus_id == "rs8176719"]
    assert o.resolution.name in ("NO_COVERAGE", "UNSUPPORTED_MULTIALLELIC", "NO_COORDINATE")


def test_a_chip_without_the_deletion_probe_reads_three_of_four():
    chip = pd.DataFrame({"chrom": ["9"] * 3, "pos": [136131315, 136131322, 136131592], "genotype": ["GG", "TT", "CC"], "source": ["chip"] * 3},
                        index=pd.Index(["rs8176747", "rs8176746", "rs7853989"], name="rsid"))
    assert PC.measure(chip, "ABO / blood type", MARKERS, "array").called == 3


def test_the_shared_rule_counts_an_explicit_dosage_and_never_a_plain_block():
    rows = pd.DataFrame({"chrom": ["9", "9"], "pos": [133257521, 133257521], "genotype": [None, None], "alt_dosage": [1, 0], "source": ["wgs", "wgs_refblock"]},
                        index=pd.Index(["rs8176719", "rs8176719"], name="rsid"))
    assert explicit_dosage_evidence(resolve_locus(rows.iloc[[0]], "rs8176719")) is True
    assert explicit_dosage_evidence(resolve_locus(rows.iloc[[1]], "rs8176719")) is False
    assert explicit_dosage_evidence(None) is False


# ── no record in the file: the reads settle it (core/abo_reads.py) ──────────────────────────────────────────────────────────────────

pysam = pytest.importorskip("pysam")
ANCHOR37 = 136132908


def _bam(path, n_ins, n_ref):
    """A synthetic alignment at the GRCh37 anchor: `n_ins` reads carrying the 1-base C insertion after the anchor, `n_ref` without it."""
    hdr = {"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": "9", "LN": 141213431}]}
    tmp = str(path) + ".u.bam"
    with pysam.AlignmentFile(tmp, "wb", header=hdr) as af:
        for i in range(n_ins + n_ref):
            a = pysam.AlignedSegment()
            a.query_name, a.reference_id, a.mapping_quality, a.flag, a.reference_start = f"r{i}", 0, 60, 0, ANCHOR37 - 50
            if i < n_ins:
                a.query_sequence, a.cigartuples = "A" * 50 + "C" + "A" * 49, [(0, 50), (1, 1), (0, 49)]
            else:
                a.query_sequence, a.cigartuples = "A" * 100, [(0, 100)]
            a.query_qualities = pysam.qualitystring_to_array("I" * len(a.query_sequence))
            af.write(a)
    pysam.sort("-o", str(path), tmp)
    pysam.index(str(path))
    return str(path)


@pytest.mark.parametrize("n_ins,n_ref,copies", [(0, 30, 0), (15, 15, 1), (30, 0, 2)])
def test_with_no_record_in_the_file_the_reads_type_the_insertion_and_all_four_count(tmp_path, n_ins, n_ref, copies):
    from core import abo_reads
    from core.reads import ReadSource
    df = _frame(tmp_path, SNVS)                                         # a freeBayes-style file: no record at rs8176719
    reading = abo_reads.o_allele_from_reads(ReadSource(_bam(tmp_path / "a.bam", n_ins, n_ref)), df, "grch37")
    assert reading["dosage"] == copies and str(copies) in reading["reason"]
    df = abo_reads.apply(df, reading)
    assert df.loc["rs8176719", "source"] == "wgs_reads" and int(df.loc["rs8176719", "alt_dosage"]) == copies
    assert _coverage(df).called == 4
    r = analyze_abo(df)
    assert r["common_o1_deletion_copies"] == 2 - copies                   # 0 insertion reads is O/O: the reference carries the deletion


def test_a_fraction_between_the_bands_or_thin_depth_leaves_three_of_four_with_the_counts(tmp_path):
    from core import abo_reads
    from core.reads import ReadSource
    df = _frame(tmp_path, SNVS)
    for n_ins, n_ref, state in [(5, 25, "alternate_observed"), (3, 7, "not_assessable")]:
        reading = abo_reads.o_allele_from_reads(ReadSource(_bam(tmp_path / f"b{n_ins}.bam", n_ins, n_ref)), df, "grch37")
        assert reading["dosage"] is None and reading["state"] == state and reading["reason"]
        assert _coverage(abo_reads.apply(df, reading)).called == 3


def test_a_file_that_answers_the_site_is_not_read_again(tmp_path):
    from core import abo_reads
    from core.reads import ReadSource
    df = _frame(tmp_path, [*SNVS, "chr9\t136132908\t.\tTA\tTCA\t50\tPASS\t.\tGT\t0/1"])
    assert abo_reads.o_allele_from_reads(ReadSource(_bam(tmp_path / "c.bam", 30, 0)), df, "grch37") is None


# ── no record and no alignment: an Estimated reading, never a read site (the coordinator, 2026-12-02, under the project's "estimate, don't refuse") ──────────────

def test_a_variant_only_file_with_no_record_shows_an_estimated_o_and_coverage_stays_three_of_four(tmp_path):
    from core import provenance_labels as PL
    from report.pages.ancestry import _abo_estimate_html
    df = _frame(tmp_path, SNVS)
    r = analyze_abo(df)
    e = r["estimate"]
    assert (e["phenotype"], e["genotype"], e["label"], e["flag"]) == ("O", "O/O", PL.ESTIMATED, "estimated: site not read")
    assert "may instead be uncovered" in e["basis"] and "not counted as read" in e["basis"]
    assert r["common_o1_deletion_copies"] is None                       # the measured call is unchanged: the site was not read
    assert _coverage(df).called == 3
    html = _abo_estimate_html(r)
    assert 'data-prov="estimated"' in html and "O/O" in html and "site not read" in html


@pytest.mark.parametrize("records", [
    [*SNVS, "chr9\t136132908\t.\tTA\tTCA\t50\tPASS\t.\tGT\t0/1"],       # the file read the site
    [*SNVS, "chr9\t136132908\t.\tTC\tTCC\t50\tPASS\t.\tGT\t1/1"],       # a record the file wrote and could not be read here: seen, so no estimate
])
def test_no_estimate_where_the_file_has_a_record_at_the_site(tmp_path, records):
    assert analyze_abo(_frame(tmp_path, records))["estimate"] is None


def test_no_estimate_on_a_chip():
    chip = pd.DataFrame({"chrom": ["9"] * 3, "pos": [136131315, 136131322, 136131592], "genotype": ["GG", "TT", "CC"], "source": ["chip"] * 3},
                        index=pd.Index(["rs8176747", "rs8176746", "rs7853989"], name="rsid"))
    assert analyze_abo(chip)["estimate"] is None
