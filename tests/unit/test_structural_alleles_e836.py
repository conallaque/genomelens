# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""CYP2A6 *4 whole-gene deletion counted from read depth, on GRCh37 and GRCh38 (ledger E-836, 2026-12-05). SYNTHETIC alignments; no real person.

Reads are laid down evenly across the control windows and, inside the deleted stretch, at 1, 1/2 or 0 times that density, as two, one or no copies of it would give.
"""
from __future__ import annotations

import pytest

from core import structural_alleles as S

pysam = pytest.importorskip("pysam")

CHR1 = {"GRCh37": 249_250_621, "GRCh38": 248_956_422}


def _bam(tmp_path, build, inside_factor, control_factors=(1.0,), per_kb=80, mapq=60, name="s", gene="CYP2A6"):
    spec = S.LOCI[gene][build]
    header = {"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": "chr1", "LN": CHR1[build]}, {"SN": "chr19", "LN": 60_000_000}, {"SN": "chr4", "LN": 190_000_000}, {"SN": "chr22", "LN": 51_000_000}]}
    path = tmp_path / f"{name}.bam"
    reads = []
    for wins, factors in ((spec["inside"], [inside_factor * S.LOCI[gene]["scale"]]), (spec["control"], list(control_factors))):
        for (_c, a, b), f in zip(wins, factors * len(wins) if len(factors) == 1 else factors, strict=True):
            step = int(1000 / max(per_kb * f, 1e-9)) if f > 0 else 0
            if step:
                reads += list(range(a, b - 100, step))
    with pysam.AlignmentFile(str(path), "wb", header=header) as out:
        for i, pos in enumerate(sorted(reads)):
            r = pysam.AlignedSegment(out.header)
            r.query_name, r.query_sequence, r.flag, r.reference_id = f"{name}{i}", "A" * 100, 0, {"UGT2B17": 2, "GSTM1": 0, "GSTT1": 3}.get(gene, 1)
            r.reference_start, r.mapping_quality, r.cigar = pos, mapq, [(0, 100)]
            r.query_qualities = pysam.qualitystring_to_array("I" * 100)
            out.write(r)
    pysam.index(str(path))
    return str(path)


_GENE_BUILDS = [(g, b) for g in ("CYP2A6", "UGT2B17", "GSTM1", "GSTT1") for b in ("GRCh37", "GRCh38") if not (g == "GSTT1" and b == "GRCh38")]


@pytest.mark.parametrize(("gene", "build"), _GENE_BUILDS)
@pytest.mark.parametrize(("factor", "copies", "deleted"), [(1.0, 2, 0), (0.5, 1, 1), (0.0, 0, 2)])
def test_copies_from_depth_on_both_builds(tmp_path, gene, build, factor, copies, deleted):
    got = S.call_structural(_bam(tmp_path, build, factor, gene=gene), genes=(gene,))[gene]
    assert got.status == "called" and got.build == build
    assert (got.copies, got.deleted_copies) == (copies, deleted), got
    assert got.confidence == "High"
    d = got.as_dict()
    assert d["label"] == "Calculated from read depth" and d["basis"]["control_reads"] > 0 and d["meaning"]


def test_low_mapping_quality_reads_are_not_counted(tmp_path):
    got = S.call_structural(_bam(tmp_path, "GRCh38", 1.0, mapq=5), genes=("CYP2A6",))["CYP2A6"]
    assert got.status == "not_assessed" and "too thin" in got.reason


def test_thin_controls_are_not_assessed_not_normal(tmp_path):
    got = S.call_structural(_bam(tmp_path, "GRCh38", 1.0, per_kb=1), genes=("CYP2A6",))["CYP2A6"]
    assert got.status == "not_assessed" and got.copies is None


def test_uneven_controls_lower_the_confidence(tmp_path):
    got = S.call_structural(_bam(tmp_path, "GRCh38", 1.0, control_factors=(1.0, 0.6, 1.0)), genes=("CYP2A6",))["CYP2A6"]
    assert got.status == "called" and got.confidence != "High"


def test_more_than_two_copies_is_not_called_as_a_deletion_state(tmp_path):
    got = S.call_structural(_bam(tmp_path, "GRCh37", 1.5), genes=("CYP2A6",))["CYP2A6"]
    assert got.status == "gain_suspected" and got.deleted_copies is None


def test_unreadable_alignment_is_not_assessed(tmp_path):
    bad = tmp_path / "x.bam"
    bad.write_text("not a bam")
    got = S.call_structural(str(bad), genes=("CYP2A6",))["CYP2A6"]
    assert got.status == "not_assessed" and got.copies is None


def test_gstt1_is_never_called_on_grch38_where_the_gene_is_on_an_alternate_contig(tmp_path):
    """A GRCh38 alignment cannot show GSTT1: with no reads there, the gene would read as deleted. It is 'not assessable', with the reason, whatever the depth."""
    for factor in (1.0, 0.0):
        spec = S.LOCI["GSTT1"]["GRCh38"]
        assert spec.get("unassessable") and "inside" not in spec
        header = {"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": "chr1", "LN": CHR1["GRCh38"]}, {"SN": "chr22", "LN": 50_818_468}]}
        path = tmp_path / f"g38_{factor}.bam"
        with pysam.AlignmentFile(str(path), "wb", header=header):
            pass
        pysam.index(str(path))
        got = S.call_structural(str(path), genes=("GSTT1",))["GSTT1"]
        assert got.status == "not_assessed" and got.copies is None and got.deleted_copies is None and "alternate contig" in got.reason and got.build == "GRCh38"
