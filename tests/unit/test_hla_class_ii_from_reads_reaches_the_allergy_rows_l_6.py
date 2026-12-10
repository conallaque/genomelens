# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""G3 L6 / D-A-318: HLA class II typed from the reads answers the allergy registry's class II rows, and only those (2026-12-03). PUBLIC GENOME HG00096 reproduction.

T1K typed class I and class II from the same MHC reads (its index holds both), but the stage kept only class I, so eight allergy entries read "the typing result does not cover HLA-DRB1*15:01-DQB1*06:02 ... at the
resolution the allele name needs". The class II alleles of genes with two confident alleles now travel beside the class I ones under their own key (`class_ii_alleles`), and ONLY the allergy section merges them into
the typing it reads; the HLA imputation, the drug-gene cards and every other consumer of `hla_from_reads["alleles"]` see exactly what they saw before.
"""
from __future__ import annotations

from core.hla_t1k import CLASS_I, CLASS_II, HlaAllele, HlaTyping, hla_input_from_typing
from risk.allergy_genetics import (
    STATE_DETECTED,
    STATE_NOT_DETECTED,
    STATE_UNRESOLVED,
    _read_hla,
    allergy_hla_typing,
)


def _a(name, q=10.0):
    return HlaAllele(name, q, 5.0)


def _typing():
    return HlaTyping("called", genes={
        "HLA-A": (_a("A*01:01"), _a("A*02:01")), "HLA-B": (_a("B*07:02"), _a("B*08:01")), "HLA-C": (_a("C*07:01"), _a("C*07:02")),
        "HLA-DRB1": (_a("DRB1*15:01"), _a("DRB1*03:01")), "HLA-DQB1": (_a("DQB1*06:02"), _a("DQB1*02:01")),
        "HLA-DQA1": (_a("DQA1*01:02"), _a("DQA1*05:01", q=0.0)),          # one allele below the confidence bar: the gene is not used
        "HLA-DPB1": (_a("DPB1*04:01"), _a("DPB1*02:01")),
    }, provenance={"tag": "v1.0.10"})


def test_class_ii_is_carried_beside_class_i_and_only_for_genes_with_two_confident_alleles():
    out = hla_input_from_typing(_typing())
    assert set(CLASS_II) == {"HLA-DRB1", "HLA-DQA1", "HLA-DQB1", "HLA-DPB1"} and set(CLASS_I) == {"HLA-A", "HLA-B", "HLA-C"}
    assert sorted(out["alleles"]) == ["A*01:01", "A*02:01", "B*07:02", "B*08:01", "C*07:01", "C*07:02"], "the class I list is exactly what it was"
    assert sorted(out["class_ii_alleles"]) == ["DPB1*02:01", "DPB1*04:01", "DQB1*02:01", "DQB1*06:02", "DRB1*03:01", "DRB1*15:01"]
    assert out["method"] == "direct" and out["resolution"] == "two_field"


def test_the_allergy_section_alone_merges_them():
    out = hla_input_from_typing(_typing())
    merged = allergy_hla_typing(out)
    assert "DRB1*15:01" in merged["alleles"] and "B*07:02" in merged["alleles"]
    assert "class_ii_alleles" not in out["alleles"] and "DRB1*15:01" not in out["alleles"], "the original is untouched"
    assert allergy_hla_typing(None) is None and allergy_hla_typing({"alleles": ["B*57:01"], "method": "direct"})["alleles"] == ["B*57:01"]


def test_a_class_ii_entry_is_now_detected_or_absent_instead_of_unresolved():
    entry = {"variants": [{"label": "HLA-DRB1*15:01-DQB1*06:02 haplotype", "hla_allele": "DRB1*15:01"}]}
    state, why, _ = _read_hla(entry, allergy_hla_typing(hla_input_from_typing(_typing())))
    assert state == STATE_DETECTED and not why
    absent = {"variants": [{"label": "HLA-DRB1*11:04", "hla_allele": "DRB1*11:04"}]}
    assert _read_hla(absent, allergy_hla_typing(hla_input_from_typing(_typing())))[0] == STATE_NOT_DETECTED
    without = hla_input_from_typing(_typing())
    assert _read_hla(entry, {k: v for k, v in without.items() if k != "class_ii_alleles"})[0] == STATE_UNRESOLVED


def test_a_typing_that_did_not_run_gives_nothing():
    assert hla_input_from_typing(HlaTyping("not_assessed", reason="x")) is None
