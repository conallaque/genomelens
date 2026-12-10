# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Every registered effect traced to a primary source. None survived."""

from econ.rrr_audit import AUDIT, ParameterStatus, audit, by_pathway


def test_no_registered_value_matches_its_published_source():
    """D6. Ten of ten. Not one carries a PMID, an interval, an effect
    measure, a population or a denominator -- each is a bare decimal
    beside an author-year string."""
    a = audit()
    assert a["parameters"] == 10
    assert a["registered_matching_published"] == 0
    assert a["carrying_a_pmid_in_the_registry"] == 0


def test_the_cited_genres_cannot_supply_the_parameter():
    """Seven cite a dosing guideline, which states what to do GIVEN a
    genotype and never estimates whether testing changes events. Two
    cite a cost-effectiveness analysis, which CONSUMES an effect, so
    citing it as the source is circular. One cites a genotype
    association, which establishes who is at risk."""
    g = audit()["by_source_genre"]
    assert g["a dosing guideline"] == 7
    assert g["a cost-effectiveness analysis"] == 2
    assert g["a genotype-association study"] == 1
    assert sum(g.values()) == 10


def test_only_two_parameters_are_usable_in_a_base_case():
    assert audit()["usable_in_a_base_case"] == 2
    usable = [a for a in AUDIT if a.status.usable_in_a_base_case]
    assert {a.gene for a in usable} == {"TPMT", "HLA-B*57:01"}


def test_the_powered_for_effect_is_not_the_observed_one():
    """The antiplatelet registration is the reduction the trial was
    POWERED to detect and did not find. Using it as though observed
    inverts the trial's meaning."""
    c = [a for a in AUDIT if a.gene == "CYP2C19"][0]
    assert c.registered_rrr == 0.50
    assert c.significant is False
    assert c.status is ParameterStatus.SCENARIO_ONLY
    assert "POWERED" in c.note


def test_the_thiopurine_denominator_is_the_whole_question():
    """Per carrier the conversion is 0.89; per patient tested it is 0.07
    and null. The registered 0.70 matches neither."""
    t = [a for a in AUDIT if a.gene == "TPMT"][0]
    assert t.registered_rrr == 0.70
    assert t.converted_rrr == 0.89
    assert not t.registered_matches_published
    assert "tenfold" in t.denominator or "differ tenfold" in t.denominator


def test_a_copied_parameter_is_flagged_where_the_trial_excluded_the_gene():
    """One thiopurine gene's value is copied from the other, whose trial
    did not screen it -- and the two have OPPOSITE ancestry gradients,
    so the copy is wrong in a population-specific direction."""
    n = [a for a in AUDIT if a.gene == "NUDT15"][0]
    assert n.status is ParameterStatus.GUIDELINE_NO_EFFECT_ESTIMATE
    assert "OPPOSITE ancestry gradients" in n.note


def test_the_strongest_evidence_was_registered_too_conservatively():
    """The screening registration UNDERSTATES its trial: screening did
    not reduce confirmed hypersensitivity, it eliminated it."""
    h = [a for a in AUDIT if a.gene == "HLA-B*57:01"][0]
    assert h.registered_rrr == 0.95 and h.converted_rrr == 1.00
    assert h.status is ParameterStatus.VALID_EFFECT
    assert h.significant is True


def test_two_genes_on_one_decision_are_not_two_parameters():
    """A decision has one effect. A second registered value for the
    same decision is a duplicate, not new evidence."""
    shared = by_pathway()["warfarin_dosing"]
    assert len(shared) == 2
    assert {a.gene for a in shared} == {"CYP2C9", "VKORC1"}
    assert any(a.status is ParameterStatus.GUIDELINE_NO_EFFECT_ESTIMATE
               for a in shared)
