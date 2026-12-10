# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""A P/LP finding's inheritance reads ClinGen and its own ClinVar condition, not only four hand-kept gene sets (RC7 D-A-204, D-A-312).

THE DEFECTS (risk/clinical_variants.py):
  D-A-204  a gene on the recessive set was always "carrier, typically unaffected", even when the finding's own ClinVar condition named a dominant
           form; a gene in no set was "inheritance not determined" even when ClinGen curates its one mode.
  D-A-312  one copy in a dominant ACMG gene that ClinGen also curates for a recessive childhood disorder (BRCA2 and Fanconi anemia D1, the
           mismatch-repair genes and constitutional mismatch-repair deficiency) read only as "a dominant gene": no carrier meaning, and the gene
           never reached the reproductive arm.
Source: ClinGen gene-disease validity, data/clingen/inheritance_modes.json (tools/builders/build_clingen_inheritance.py). SYNTHETIC findings only.
"""
from __future__ import annotations

import pytest

from risk import inheritance_modes as I
from risk.clinical_variants import _classify


def _f(gene, condition="x", zygosity="heterozygous", i=1):
    return dict(chrom="13", pos=1000 + i, ref="A", alt="G", gene=gene, condition=condition, significance="Pathogenic", stars=2,
                vc="single_nucleotide_variant", is_vus=False, mc="frameshift_variant", zygosity=zygosity)


def _one(*a, **kw):
    return _classify([_f(*a, **kw)], 0, "female")["findings"][0]


@pytest.mark.parametrize("gene,disorder", [("BRCA2", "Fanconi anemia complementation group D1"), ("BRCA1", "Fanconi anemia, complementation group S"),
                                           ("PALB2", "Fanconi anemia complementation group N"), ("MLH1", "mismatch repair cancer syndrome 1")])
def test_one_copy_in_a_dominant_acmg_gene_also_names_its_recessive_disorder(gene, disorder):
    f = _one(gene)
    assert f["category"] == "actionable"                                     # the dominant reading and its pricing route stay
    assert f["recessive_carrier_of"]["disease"] == disorder
    assert "single copy can confer risk" in f["interpretation"] and "carrier of " + disorder in f["interpretation"]
    assert "partner testing" in f["interpretation"]


def test_two_copies_in_such_a_gene_read_consistent_with_the_recessive_disorder():
    f = _one("MLH1", zygosity="homozygous")
    assert "two P/LP copies are consistent with it" in f["interpretation"] and f["category"] == "actionable"


def test_a_limited_recessive_curation_counts_only_for_a_gene_accepted_by_name():
    # ClinGen: RAD51C and Fanconi anemia O is Limited; accepted by name (coordinator, 2026-12-02) and labeled with its level
    assert I.recessive_disorder("RAD51C")["classification"] == "Limited" and "RAD51C" in I.ACCEPTED_LIMITED_RECESSIVE
    assert "(ClinGen Limited)" in _one("RAD51C")["interpretation"]
    assert all(c["classification"] != "Limited" for g in ("BRCA2", "MLH1", "TTN") for c in I.curations(g))


def test_a_recessive_gene_reads_dominant_only_when_its_own_condition_names_the_dominant_form():
    dom = _one("HBB", condition="Beta-thalassemia, dominant inclusion body type")
    assert dom["category"] == "dominant_risk" and dom["inheritance"] == "AR/AD" and "dominant beta-thalassemia" in dom["interpretation"]
    assert dom["recessive_carrier_of"]["disease"].startswith("beta-thalassemia")
    trait = _one("HBB", condition="Sickle cell anemia")
    assert trait["category"] == "carrier" and "typically unaffected" in trait["interpretation"] and "recessive_carrier_of" not in trait
    ad = _one("GBA1", condition="Gaucher disease, autosomal dominant form")
    assert ad["category"] == "dominant_risk"


def test_a_gene_in_no_set_takes_clingen_single_mode():
    assert I.single_mode("RAD51C") == "AD"
    f = _one("RAD51C")
    assert f["inheritance"] == "AD" and f["category"] == "dominant_risk" and f["inheritance_source"] == "ClinGen gene-disease validity"
    assert I.single_mode("NOT_A_GENE") is None and _one("NOT_A_GENE")["category"] == "uncertain_inheritance"


def test_a_dual_mode_acmg_gene_reaches_the_reproductive_carriers():
    from econ.voi.value_of_information import reproductive_carrier_genes
    cvr = _classify([_f("BRCA2", i=1), _f("CFTR", i=2), _f("APC", i=3), _f("MLH1", zygosity="homozygous", i=4)], 0, "female")
    assert reproductive_carrier_genes(cvr) == ["BRCA2", "CFTR"]        # APC: no recessive curation; two copies of MLH1 are not a carrier
