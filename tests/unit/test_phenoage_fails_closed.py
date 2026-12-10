# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Biological age is a laboratory result, and a DNA-only run cannot produce one.

Levine's PhenoAge takes nine blood biomarkers plus chronological age. None of
the nine is derivable from a genome. A run with no bloodwork must therefore
say so rather than emit a number, and the two ways of having no number --
no labs supplied at all, versus labs that miss some of the nine -- are
different facts a reader needs kept apart.

The failure this guards is specific and was live once: a report that prints
a biological age computed from a MODEL_DEFAULT chronological age, which is
not the person's age at all.
"""

import pytest

from wellness.bloodwork import _phenoage


_COMPLETE = dict(albumin_gdl=4.2, creatinine_mgdl=0.9, glucose_mgdl=90,
                 crp_mgL=0.5, lymph_pct=30, mcv=90, rdw=13, alp=70,
                 wbc=6.0, age=40)


def test_a_complete_panel_produces_a_number():
    """Anti-vacuity: the refusals below must not be the only outcome."""
    v = _phenoage(**_COMPLETE)
    assert isinstance(v, float)
    assert 0 < v < 150


@pytest.mark.parametrize("missing", sorted(_COMPLETE))
def test_any_missing_input_refuses_loudly(missing):
    """Nine biomarkers and an age, all required. A silent substitution for
    any one of them would produce a plausible number from incomplete data."""
    args = dict(_COMPLETE, **{missing: None})
    with pytest.raises(ValueError, match="not a number"):
        _phenoage(**args)


def test_the_error_names_the_missing_input():
    """A refusal that does not say which input is missing cannot be acted
    on, and invites the caller to guess."""
    with pytest.raises(ValueError, match="crp"):
        _phenoage(**dict(_COMPLETE, crp_mgL=None))


def test_a_dna_only_run_says_it_cannot_be_derived_from_dna():
    """The report line, not the core. This is where a reader is told."""
    from pipeline import _biological_age_summary_line as _biological_age_line
    line = _biological_age_line(bloodwork_result=None, bloodwork_supplied=False)
    assert "not computed" in line
    assert "cannot be derived from DNA" in line


def test_incomplete_labs_give_a_different_reason_than_no_labs():
    """Same absent number, different facts. Collapsing them leaves a user who
    DID supply labs unable to tell what went wrong.

    Originally this asserted the literal "nine markers", because the supplied-
    labs branch said so unconditionally. That turned out to be a THIRD
    conflation: on 2026-09-22 a NameError in the bloodwork renderer aborted
    the advanced-indices block, and 32 successfully ingested markers were
    reported as insufficient lab coverage -- sending the reader to fix their
    labs for a scope bug. The branch now names which of the causes applies,
    so the assertion checks the distinction rather than one phrase.
    """
    from pipeline import _biological_age_summary_line as _biological_age_line
    no_labs = _biological_age_line(bloodwork_result=None,
                                   bloodwork_supplied=False)
    named_gap = _biological_age_line(
        bloodwork_result={"clinical": {"advanced": {
            "biological_age_unavailable": {"missing": ["CRP", "RDW"]}}}},
        bloodwork_supplied=True)
    crashed = _biological_age_line(bloodwork_result={},
                                   bloodwork_supplied=True)
    assert len({no_labs, named_gap, crashed}) == 3, (
        "three different causes must not print the same sentence")
    # A real coverage gap names the markers it is waiting on.
    assert "CRP" in named_gap and "RDW" in named_gap
    # A computation failure must NOT be described as a coverage gap.
    assert "did not cover" not in crashed
    assert "not a statement about lab coverage" in crashed


def test_a_supplied_result_is_rendered_with_its_chronological_anchor():
    """An acceleration figure without the chronological age it is measured
    against is uninterpretable."""
    from pipeline import _biological_age_summary_line as _biological_age_line
    line = _biological_age_line(
        bloodwork_result={"clinical": {"advanced": {"biological_age": {
            "phenoage": 33.3, "chronological": 40, "accel": -6.7}}}},
        bloodwork_supplied=True)
    assert "33.3" in line and "40" in line and "-6.7" in line
