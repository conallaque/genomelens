# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""R3 (Chen et al., JAMA Netw Open 2023;6(9):e2331162, PMID 37656460): a pair of variants whose phase is unknown is not always an affected genotype.

Parental testing of 55 newborns with two variants in a gene found 7 (12.7%) on the same copy (in cis), so the pair was not compound heterozygous. The note is shown wherever a pair is
reported as unphased: the classifier's "possible compound heterozygote" text and the gene-detection page's unphased reading. It is flagged as one study's figure. SYNTHETIC text only."""
from __future__ import annotations

from report.gene_detection_html import _PHASE_TEXT, _phase_note
from risk.clinical_variants import _PHASE_UNKNOWN_TEXT, CIS_PHASE_NOTE, _classify, _phase_text
from tests.unit.test_audit_regressions_round7 import _cv


def test_the_note_names_the_paper_its_figure_and_that_it_is_one_study():
    for needle in ("In one newborn-screening study", "7 of 55", "12.7%", "in cis", "Chen et al., JAMA Netw Open 2023;6(9):e2331162, p. 4, PMID 37656460", "not always an affected genotype"):
        assert needle in CIS_PHASE_NOTE, needle


def test_an_unphased_pair_in_a_recessive_gene_carries_the_note_beside_the_possible_compound_heterozygote_wording():
    assert "POSSIBLE compound heterozygote" in _PHASE_UNKNOWN_TEXT and CIS_PHASE_NOTE in _PHASE_UNKNOWN_TEXT and _PHASE_UNKNOWN_TEXT.endswith("Phase is unknown without parental testing.")
    rows = [dict(_cv("CFTR"), pos=100, alt="A"), dict(_cv("CFTR"), pos=200, alt="C")]
    findings = _classify(rows, 1000, "female")["findings"]
    two = [f for f in findings if f["category"] == "possible_compound_het"]
    assert two and all("7 of 55" in f["interpretation"] and "PMID 37656460" in f["interpretation"] for f in two)


def test_a_pair_whose_phase_the_reads_could_not_settle_carries_it_too_and_a_read_backed_pair_does_not():
    class Call:
        status, fragments, reason = "unknown", {"informative": 0}, "no fragment covers both sites"
    cat, text = _phase_text(Call())
    assert cat == "possible_compound_het" and "12.7%" in text and "Phase could not be established from the reads" in text
    class Trans:
        status, fragments, reason = "trans", {"informative": 5}, ""
    assert "12.7%" not in _phase_text(Trans())[1]


def test_the_gene_detection_page_says_it_only_for_an_unphased_pair_in_its_own_element_and_leaves_the_phase_sentences_alone():
    from report.gene_detection_html import _cis_note
    unknown = _cis_note({"relation": "unknown", "basis": "none"})
    assert 'class="gd-cis-note"' in unknown and "7 of 55" in unknown and "PMID 37656460" in unknown and "gd-phase" not in unknown and "In this file:" not in unknown
    assert _cis_note(None) == "" and _cis_note({}) == ""                                       # a finding with no pair has no phase to be unknown
    assert _cis_note({"relation": "cis", "basis": "read-backed phase set"}) == "" and _cis_note({"relation": "trans", "basis": "two alleles at one position"}) == ""
    for key, sentence in _PHASE_TEXT.items():
        assert "12.7" not in sentence and "Chen" not in sentence, key                           # the file's own phasing sentences stay free of literature
    assert _phase_note({"relation": "unknown", "basis": "none"}) == ""                          # the original design: no phase sentence without phase


def test_the_brittle_cornea_possible_compound_heterozygote_carries_it_and_the_two_copies_reading_does_not():
    from econ import keratoconus_wgs as K
    from tests.unit.test_keratoconus_assessment import BCS1_1STAR, BCS1_2STAR, _cvr, _f, _pgs
    two = K.person_assessment(_pgs(50.0), _cvr(_f(BCS1_2STAR, "ZNF469", "Brittle cornea syndrome 1", "heterozygous"),
                                              _f(BCS1_1STAR, "ZNF469", "Brittle cornea syndrome 1", "heterozygous", stars=1)), age=30)
    assert two["level"] == "possibly_affected" and "phase is unknown" in two["headline"] and "7 of 55" in two["headline"] and "PMID 37656460" in two["headline"]
    hom = K.person_assessment(_pgs(50.0), _cvr(_f(BCS1_2STAR, "ZNF469", "Brittle cornea syndrome 1", "homozygous")), age=12)
    assert hom["level"] == "affected_consistent" and "12.7%" not in hom["headline"]
