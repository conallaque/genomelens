# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""ABO from a REAL DRAGEN gVCF: one O deletion + a heterozygous backbone is B/O.

1000 Genomes HG00096 (public; tests/fixtures/public_dragen/PROVENANCE.md),
DRAGEN 3.7.6. At the O site DRAGEN writes T -> TC, 0/1 (one functional
allele: GRCh38 carries the O deletion), and all three backbone SNPs are
heterozygous. The O1 allele sits on an A backbone, so the second allele is B.
The engine printed "AB (rare)" / "A/B (with O?)" for this state, on chip and
whole-genome input alike, because it counted the O allele's A backbone as a
functional A.
"""
from __future__ import annotations

import os
import pathlib

import pandas as pd
import pytest

from analyze import parse_dna_file
from core import genome_input as gi
from core.variant_norm import _DEFAULT_FASTA
from wellness.blood_type import analyze_abo

FIX = (pathlib.Path(__file__).resolve().parents[1] / "fixtures" / "public_dragen"
       / "HG00096_ABO.snp-indel.genome.vcf.gz")

#: The O allele is a one-base deletion, and reading it from the gVCF normalizes it against the GRCh38 reference
#: genome: downloaded data that a fresh clone does not have.
needs_ref = pytest.mark.skipif(not os.path.exists(_DEFAULT_FASTA), reason="needs the GRCh38 reference genome, "
                               "reference/genome/GRCh38.fa (python setup.py --genome)")


def _load():
    df = parse_dna_file(str(FIX))
    df2, _ = gi.enrich_and_profile_vcf(df, str(FIX), "grch38")
    return df2


@needs_ref
def test_a_real_dragen_bo_heterozygote_types_as_group_b():
    r = analyze_abo(_load())
    assert r["phenotype"] == "B"
    assert r["genotype"] == "B/O"
    assert r["common_o1_deletion_copies"] == 1
    assert r["carries_hidden_O"] is True


@needs_ref
def test_every_abo_marker_is_read_from_the_real_file():
    ev = {e["rsid"]: e["interpretation"] for e in analyze_abo(_load())["evidence"]}
    # rs41302905 (ABO*O.02) is read since 2026-10-14: HG00096 is C/C there, no O2 allele
    assert set(ev) == {"rs8176719", "rs8176746", "rs8176747", "rs7853989", "rs41302905"}
    assert ev["rs41302905"].startswith("0 copy")
    assert "by dosage" in ev["rs8176719"]
    assert not any("undetermined" in v or "not" in v.split("→")[0] for v in ev.values())


def _synthetic(o_dose: int, backbone: dict) -> pd.DataFrame:
    """Chip-style frame: D/I at the O site, bases at the backbone SNPs."""
    gt = {"rs8176719": "".join(sorted("D" * (2 - o_dose) + "I" * o_dose))}
    gt.update(backbone)
    df = pd.DataFrame({"genotype": gt})
    df.index.name = "rsid"
    return df


def test_the_same_state_on_a_chip_is_also_b_over_o():
    het = {"rs8176746": "GT", "rs8176747": "CG", "rs7853989": "CG"}
    r = analyze_abo(_synthetic(1, het))
    assert (r["phenotype"], r["genotype"]) == ("B", "B/O")


def test_one_deletion_on_a_homozygous_a_backbone_is_still_a_over_o():
    hom_a = {"rs8176746": "GG", "rs8176747": "CC", "rs7853989": "GG"}
    r = analyze_abo(_synthetic(1, hom_a))
    assert (r["phenotype"], r["genotype"]) == ("A", "A/O")


def test_disagreeing_backbone_snps_do_not_produce_a_call():
    mixed = {"rs8176746": "GT", "rs8176747": "CC", "rs7853989": "CG"}
    r = analyze_abo(_synthetic(1, mixed))
    assert r["confidence"] == "low" and r["phenotype"] == "A or B"


def test_no_o_allele_and_a_heterozygous_backbone_stays_ab():
    het = {"rs8176746": "GT", "rs8176747": "CG", "rs7853989": "CG"}
    r = analyze_abo(_synthetic(2, het))
    assert r["phenotype"] == "AB"
