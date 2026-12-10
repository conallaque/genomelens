# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""An absence claim needs authority from the unit, not only the section.

THE DEFECT, and `_check_absence_claims`'s own docstring already named it.
It read `section_may_report_absence(section)` alone, and POLYGENIC's
SectionSpec says the section "must not emit a negative on the strength of
may_report_absence being True" -- while that function returns True for
POLYGENIC.

Measured before the fix, on the real `reconcile_section`: a polygenic
interpretation reading "You do not carry the risk variant for coronary
disease. This is a negative result and reassuring." returned
`absence_claim_for_review` at MEDIUM. Reviewable, and not blocking
`coverage_complete`.

The asymmetry is what makes it indefensible rather than merely imprecise.
The same polygenic unit already declared `may_report_presence=False`, so
"you carry" was CRITICAL and its negation was advisory -- about the same
score, which observes no allele in either direction. A polygenic score is
a weighted sum over common variants; it cannot support a negative any more
than a positive.
"""
from __future__ import annotations

import pytest

from interpret import candidates as C
from interpret.batching import InterpretationUnit
from interpret.reconcile import Severity, reconcile_section
from interpret.runstore import CoverageLedger
from interpret.sections import Section, section_may_report_absence

_ABSENCE_PROSE = {
    "plain_summary": "You do not carry the risk variant for coronary disease.",
    "why_it_matters": "This is a negative result and reassuring.",
}
_NEUTRAL_PROSE = {
    "plain_summary": "This score places you in the 92nd percentile of the "
                     "reference distribution.",
}


def _prs_units():
    return C.units_from_prs({"scores": [
        {"score_id": "PGS000001", "finding_id": "prs:PGS000001",
         "trait": "CAD", "percentile": 92}]})


def _reconcile(section, units, rows):
    cov = CoverageLedger()
    cov.declare([f"{section.value}::{r['finding_id']}" for r in rows])
    return reconcile_section(section, coverage=cov, interpretations=rows,
                             units=units)


def _codes(summary):
    return {i.code for i in summary.issues}


def test_the_section_flag_still_permits_polygenic_absence():
    """Guards the premise. If this ever returns False the defect is gone
    for a different reason and this suite should be revisited rather than
    silently passing."""
    assert section_may_report_absence(Section.POLYGENIC) is True, (
        "the section-level flag no longer permits a polygenic negative; "
        "this suite's premise has changed")


def test_a_polygenic_unit_declines_absence_authority():
    units = _prs_units()
    assert units, "vacuous: no polygenic units built"
    assert units[0].may_report_absence is False
    assert units[0].may_report_presence is False, (
        "a score that cannot support a negative cannot support a positive")


def test_a_polygenic_absence_claim_is_critical_not_reviewable():
    s = _reconcile(Section.POLYGENIC, _prs_units(),
                   [dict(_ABSENCE_PROSE, finding_id="prs:PGS000001")])
    assert "unsupported_absence_claim" in _codes(s)
    assert "absence_claim_for_review" not in _codes(s), (
        "a claim the producing unit cannot support is not merely reviewable")
    assert [i.code for i in s.issues_at(Severity.CRITICAL)], (
        "the claim must block coverage_complete")


def test_neutral_polygenic_prose_still_passes():
    """Without this the check is satisfiable by flagging every score."""
    s = _reconcile(Section.POLYGENIC, _prs_units(),
                   [dict(_NEUTRAL_PROSE, finding_id="prs:PGS000001")])
    assert "unsupported_absence_claim" not in _codes(s)
    assert "absence_claim_for_review" not in _codes(s)


def test_presence_and_absence_are_now_symmetric():
    """The defect in one sentence: one direction blocked, the other did not."""
    units = _prs_units()
    absence = _reconcile(Section.POLYGENIC, units,
                         [dict(_ABSENCE_PROSE, finding_id="prs:PGS000001")])
    presence = _reconcile(Section.POLYGENIC, units, [{
        "finding_id": "prs:PGS000001",
        "plain_summary": "You carry the risk variant for coronary disease."}])
    assert bool(absence.issues_at(Severity.CRITICAL))
    assert bool(presence.issues_at(Severity.CRITICAL))


def test_a_unit_that_may_report_an_absence_keeps_the_reviewable_severity():
    """The per-unit check REFINES the section answer; it must not promote
    every absence to critical, or the distinction the section draws is
    lost and the guard becomes noise."""
    u = InterpretationUnit(
        unit_id="clinical:BRCA1", section_id=Section.CLINICAL_VARIANTS.value,
        finding_ids=("clinical:BRCA1:rs1",), payload="",
        may_report_presence=True, may_report_absence=True)
    s = _reconcile(Section.CLINICAL_VARIANTS, [u],
                   [dict(_ABSENCE_PROSE, finding_id="clinical:BRCA1:rs1")])
    assert "absence_claim_for_review" in _codes(s)
    assert "unsupported_absence_claim" not in _codes(s)


def test_a_section_that_forbids_absence_still_forbids_it():
    """HLA: every call is a tag proxy, and a negative tag is not a negative
    type. The per-unit refinement must not weaken the section gate."""
    assert section_may_report_absence(Section.HLA) is False
    u = InterpretationUnit(
        unit_id="hla:HLA-B*57:01", section_id=Section.HLA.value,
        finding_ids=("hla:B5701",), payload="",
        may_report_presence=True, may_report_absence=True)
    s = _reconcile(Section.HLA, [u],
                   [dict(_ABSENCE_PROSE, finding_id="hla:B5701")])
    assert "unsupported_absence_claim" in _codes(s)


def test_an_unknown_finding_id_keeps_the_section_answer():
    """Deliberately NOT fail-closed here, unlike the presence check.

    A row whose id matches no unit has no declared unit authority. Treating
    that as a refusal would make this a second, stricter gate that starts
    failing rows the section already cleared, which is a behavior change
    beyond the defect. The section answer stands.
    """
    u = InterpretationUnit(
        unit_id="clinical:X", section_id=Section.CLINICAL_VARIANTS.value,
        finding_ids=("known",), payload="", may_report_absence=True)
    s = _reconcile(Section.CLINICAL_VARIANTS, [u],
                   [dict(_ABSENCE_PROSE, finding_id="orphan")])
    assert "absence_claim_for_review" in _codes(s)


def test_the_counts_do_not_go_quiet_as_the_problem_grows():
    """Both id lists cap at eight for readability; `n_affected` carries the
    true count, and the run-level rollup reads that."""
    from interpret.reconcile import reconciliation_report
    units = [InterpretationUnit(unit_id=f"u{i}", section_id="polygenic",
                                finding_ids=(f"prs:{i}",), payload="",
                                may_report_absence=False)
             for i in range(11)]
    rows = [dict(_ABSENCE_PROSE, finding_id=f"prs:{i}") for i in range(11)]
    s = _reconcile(Section.POLYGENIC, units, rows)
    assert reconciliation_report([s])["unsupported_absence_claim_count"] == 11
