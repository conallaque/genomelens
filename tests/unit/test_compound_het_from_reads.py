# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Two heterozygous pathogenic variants in a recessive gene: phased from the reads, or "phase unknown" with the reason (route 05, lane B, B16, 2026-11-24).

The ClinVar pass (`risk/clinical_variants.py`) used to flag every such pair "possible compound heterozygote" and count it as affected-consistent, whichever chromosome copies the variants sat on. With a phase reader
(`core/read_phasing.py`, built from the attached alignment) the pass reads it: opposite copies is an affected compound heterozygote, the same copy is a carrier, and a pair the reads cannot phase stays "possible" and says why.
SYNTHETIC findings and synthetic alignments: a made-up chromosome and made-up reads.
"""
from __future__ import annotations

import pysam
import pytest

from core.read_phasing import UNKNOWN, PhaseCall, make_phase_reader
from risk.clinical_variants import _classify

GENE = "CFTR"                      # a recessive gene in the carrier list


def finding(pos, ref, alt, zyg="heterozygous", gene=GENE):
    return {"gene": gene, "chrom": "7", "pos": pos, "ref": ref, "alt": alt, "zygosity": zyg, "stars": 2, "is_vus": False, "condition": "cystic fibrosis",
            "significance": "Pathogenic", "vc": "single nucleotide variant", "mc": "", "allele_fraction": None, "depth": None}


PAIR = [finding(1000, "A", "G"), finding(1100, "C", "T")]


def reader_returning(status, reason="", informative=12):
    calls = []

    def read(sites):
        calls.append(sites)
        return PhaseCall(status, reason, fragments={"informative": informative, "alt_alt": informative, "ref_ref": 0, "alt_ref": 0, "ref_alt": 0, "dropped": 0}, distance_bp=100)
    read.calls = calls
    return read


def by_category(result, category):
    return [f for f in result["findings"] if f["category"] == category]


def test_without_a_reader_the_pair_is_possible_and_both_are_counted_as_affected_as_before():
    r = _classify([dict(f) for f in PAIR], 100, "female")
    assert [f["category"] for f in r["findings"]] == ["possible_compound_het"] * 2
    assert r["n_affected"] == 2 and r["n_carrier"] == 0 and "compound_het_phase" not in r
    assert "Phase is unknown without parental testing." in r["findings"][0]["interpretation"] and "phase" not in r["findings"][0]


def test_opposite_copies_make_an_affected_compound_heterozygote():
    r = _classify([dict(f) for f in PAIR], 100, "female", reader_returning("trans"))
    assert [f["category"] for f in r["findings"]] == ["affected"] * 2
    assert r["n_affected"] == 2 and r["n_carrier"] == 0
    f = r["findings"][0]
    assert "OPPOSITE copies" in f["interpretation"] and "12 fragments" in f["interpretation"] and "not assumed" in f["interpretation"]
    assert f["phase"]["status"] == "trans" and f["phase"]["method"] == "reads"
    assert r["compound_het_phase"][GENE]["status"] == "trans"


def test_the_same_copy_makes_a_carrier_and_no_longer_counts_as_affected():
    r = _classify([dict(f) for f in PAIR], 100, "female", reader_returning("cis"))
    assert [f["category"] for f in r["findings"]] == ["carrier"] * 2
    assert r["n_affected"] == 0 and r["n_carrier"] == 2
    assert "SAME copy" in r["findings"][0]["interpretation"] and "not a compound heterozygote" in r["findings"][0]["interpretation"]


def test_a_pair_the_reads_cannot_phase_stays_possible_and_names_the_reason():
    r = _classify([dict(f) for f in PAIR], 100, "female", reader_returning(UNKNOWN, "only 2 fragments cover both sites (at least 3 are needed)"))
    assert [f["category"] for f in r["findings"]] == ["possible_compound_het"] * 2 and r["n_affected"] == 2
    text = r["findings"][0]["interpretation"]
    assert "POSSIBLE compound heterozygote" in text and "Phase could not be established from the reads: only 2 fragments" in text and "Parental testing or long reads" in text
    assert "Phase is unknown without parental testing." not in text
    assert r["findings"][0]["phase"]["status"] == "unknown"


def test_the_reader_is_asked_once_per_gene_with_the_two_alleles():
    reader = reader_returning("trans")
    _classify([dict(f) for f in PAIR], 100, "female", reader)
    assert len(reader.calls) == 1
    assert [(s.chrom, s.pos, s.ref, s.alt) for s in reader.calls[0]] == [("7", 1000, "A", "G"), ("7", 1100, "C", "T")]


def test_a_homozygous_variant_in_the_gene_is_affected_and_is_not_phased():
    reader = reader_returning("cis")
    r = _classify([finding(1000, "A", "G", zyg="homozygous"), finding(1100, "C", "T")], 100, "female", reader)
    assert reader.calls == []
    assert {f["category"] for f in r["findings"] if f["zygosity"] == "homozygous"} == {"affected"}


def test_one_variant_is_a_carrier_and_a_dominant_gene_is_untouched():
    reader = reader_returning("trans")
    one = _classify([finding(1000, "A", "G")], 100, "female", reader)
    assert one["findings"][0]["category"] == "carrier" and reader.calls == []
    ad = _classify([finding(5, "A", "G", gene="BRCA2"), finding(50, "C", "T", gene="BRCA2")], 100, "female", reader)
    assert reader.calls == [] and all(f["category"] != "possible_compound_het" for f in ad["findings"])


def test_two_genes_are_phased_separately():
    reader = reader_returning("trans")
    r = _classify([dict(f) for f in PAIR] + [finding(300, "A", "T", gene="HEXA"), finding(380, "G", "A", gene="HEXA")], 100, "female", reader)
    assert len(reader.calls) == 2 and set(r["compound_het_phase"]) == {GENE, "HEXA"}


# ── with real (synthetic) reads, through the reader the stage builds ─────────────────────────────

def _bam(path, fragments, contig="7"):
    """fragments: list of (allele at 1000, allele at 1100); reads of 150 bases start at 959 and cover both sites."""
    header = {"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": contig, "LN": 5000}]}
    with pysam.AlignmentFile(str(path), "wb", header=header) as out:
        for i, (a, b) in enumerate(fragments):
            seq = ["T"] * 150
            seq[999 - 959], seq[1099 - 959] = a, b
            r = pysam.AlignedSegment(out.header)
            r.query_name, r.query_sequence, r.flag, r.reference_id = f"f{i}", "".join(seq), 0, 0
            r.reference_start, r.mapping_quality, r.cigar = 959, 60, [(0, 150)]
            r.query_qualities = pysam.qualitystring_to_array("I" * 150)
            out.write(r)
    pysam.index(str(path))
    return str(path)


@pytest.mark.parametrize("fragments, category, status", [
    ([("G", "T")] * 6 + [("A", "C")] * 6, "carrier", "cis"),
    ([("G", "C")] * 6 + [("A", "T")] * 6, "affected", "trans"),
    ([("G", "T")] * 2, "possible_compound_het", "unknown"),
])
def test_the_pair_is_phased_from_the_alignment(tmp_path, fragments, category, status):
    reader = make_phase_reader(_bam(tmp_path / "a.bam", fragments))
    r = _classify([dict(f) for f in PAIR], 100, "female", reader)
    assert {f["category"] for f in r["findings"]} == {category} and r["compound_het_phase"][GENE]["status"] == status


def test_no_alignment_leaves_the_pair_possible_with_that_reason():
    r = _classify([dict(f) for f in PAIR], 100, "female", make_phase_reader(None))
    assert {f["category"] for f in r["findings"]} == {"possible_compound_het"}
    assert "no alignment is attached" in r["findings"][0]["interpretation"]


def test_the_clinical_stage_builds_the_reader_only_from_an_attached_alignment():
    import inspect

    import pipeline.stages.clinical as clinical
    src = inspect.getsource(clinical.run)
    assert "make_phase_reader(args.bam" in src and 'getattr(args, "bam", None)' in src
