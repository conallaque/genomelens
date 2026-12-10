# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""A variant too common in the population to cause a rare disease does not raise "limited review".

SYNTHETIC GENOTYPES -- NOT A REAL PERSON. The variant is a public ClinVar record of SLC3A1 (chr2:44320435 G>A, conflicting classifications, one review star, common in gnomAD). The population
frequency is injected, so the test does not need the gnomAD table. A variant that meets the two-star pathogenic bar is never suppressed by frequency.
"""
from __future__ import annotations

import pytest

from risk.gene_detection import analyze_gene_detection, detect
from tools import uro_readings as U

HDR = "##fileformat=VCFv4.2\n##reference=GRCh38\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n"


def _run(tmp_path, monkeypatch, af, pos=44320435, ref="G", alt="A", cid="uro_slc3a1"):
    monkeypatch.setattr(detect, "_population_af", lambda *a: af)
    p = tmp_path / "s.vcf"
    p.write_text(HDR + f"chr2\t{pos}\t.\t{ref}\t{alt}\t50\tPASS\t.\tGT:AD:DP:GQ\t0/1:20,20:40:99\n")
    res = analyze_gene_detection(str(p), "grch38", assay_scope="WGS", inferred_sex="male", clinvar_table=None, mask=None, conditions=[cid])
    return res["conditions"][cid]


def test_a_common_conflicting_variant_does_not_make_limited_review(tmp_path, monkeypatch):
    c = _run(tmp_path, monkeypatch, af=0.544)
    assert c["status"] != "limited_review"
    row = next(r for r in c["attention"] + c["other"] if r["pos"] == 44320435)
    assert row["common_in_population"] is True and row["population_af"] == 0.544 and not row["conflicting_includes_plp"] and not row["pathogenic"]


def test_the_same_variant_without_frequency_evidence_still_makes_limited_review(tmp_path, monkeypatch):
    assert _run(tmp_path, monkeypatch, af=None)["status"] == "limited_review"
    assert _run(tmp_path, monkeypatch, af=0.001)["status"] == "limited_review"          # rare enough that the caution stands


def test_the_threshold_is_five_percent(tmp_path, monkeypatch):
    assert _run(tmp_path, monkeypatch, af=detect.COMMON_AF)["status"] != "limited_review"
    assert _run(tmp_path, monkeypatch, af=detect.COMMON_AF - 0.0001)["status"] == "limited_review"


def test_a_two_star_pathogenic_variant_is_never_suppressed_by_frequency(tmp_path, monkeypatch):
    a = next(x for x in U._plp_annotations("SLC3A1"))
    c = _run(tmp_path, monkeypatch, af=0.30, pos=a["pos"], ref=a["ref"], alt=a["alt"])
    row = next(r for r in c["attention"] if r["pos"] == a["pos"])
    assert row["pathogenic"] is True and "common_in_population" not in row       # frequency is not even looked up for it
