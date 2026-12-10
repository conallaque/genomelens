# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Naming a caller is not adopting one, and must not license an absence.

The capability matrix gained five descriptive fields so a backlog row reading
"specialized caller required" names what would close it. The risk they
introduce is precisely that they LOOK like progress: a row with a caller, an
input, a license and an adapter reads as supported, and the one thing that
must never follow from documentation is permission to report an absence.

`may_report_absence` stays derived from the detection and normalization axes
alone. Filling in every descriptive field moves nothing.
"""

from pathlib import Path

import pytest

from core.capability_matrix import (MODALITY_CAPABILITY, may_report_absence,
                                    negative_claim_wording)
from core.genomic_finding import Modality

_REPEAT = MODALITY_CAPABILITY[Modality.REPEAT_EXPANSION]
_HLA = MODALITY_CAPABILITY[Modality.HLA]

ROOT = Path(__file__).resolve().parents[2]


def test_naming_a_caller_does_not_license_an_absence():
    """The failure this prevents: documentation read as capability."""
    assert _REPEAT.external_caller
    assert _REPEAT.licence_status != "unreviewed"
    assert not may_report_absence(Modality.REPEAT_EXPANSION)
    assert "NOT assessed" in negative_claim_wording(Modality.REPEAT_EXPANSION)


def test_the_absence_rule_ignores_every_descriptive_field():
    """Structural: filling all five must not change the answer."""
    import dataclasses
    filled = dataclasses.replace(
        _REPEAT, external_caller="anything", caller_input_required="anything",
        adapter_status="designed", licence_status="cleared",
        implementation_status="complete")
    assert filled.may_report_absence is _REPEAT.may_report_absence is False


def test_implementation_status_is_honest():
    """If a status flips, it must be because something was built.

    `adapter_status` for repeats moved from "not designed" to "DESIGNED,
    not wired" and this test failed -- correctly. It is not relaxed; the
    claim is now TIED TO THE ARTIFACT, so the field cannot be edited to
    look finished without the module and its rules actually existing.
    """
    # HLA class I and CYP2D6 from the reads were built 2026-10-20: each status says so only because the adapter exists and stage 3 calls it
    assert _HLA.implementation_status.startswith("built") and "class I" in _HLA.implementation_status
    from core import cyp2d6_cyrius, hla_t1k
    stage = (ROOT / "pipeline" / "stages" / "reads.py").read_text()
    assert callable(hla_t1k.type_hla) and "type_hla" in stage
    _PGX = MODALITY_CAPABILITY[Modality.PGX_HAPLOTYPE]
    assert _PGX.implementation_status.startswith("built") and "CYP2D6" in _PGX.implementation_status
    assert callable(cyp2d6_cyrius.call_cyp2d6) and "call_cyp2d6" in stage
    assert "Cyrius" in _PGX.limitation and "Ultrarapid is reachable" in _PGX.limitation
    # the repeat caller was built 2026-11-07 (decision D-040): the status says so only because the adapter, the pinned tool's registry entry and the stage call exist
    assert _REPEAT.implementation_status.startswith("built")
    from core import repeat_eh
    from core.caller_licensing import DEPENDENCIES
    assert repeat_eh.TOOL_KEY in DEPENDENCIES and callable(repeat_eh.call_repeats)
    assert "run_read_scans" in (ROOT / "pipeline" / "stages" / "reads.py").read_text()


def test_a_designed_adapter_claim_requires_the_adapter_to_exist():
    """The forgery this blocks: writing 'DESIGNED' into a status string."""
    if "DESIGNED" not in _REPEAT.adapter_status.upper() and "WIRED" not in _REPEAT.adapter_status.upper():
        pytest.skip("adapter not claimed as designed or wired")
    from core.repeat_calls import (REPEAT_RULES, RepeatCall,  # noqa: F401
                                   RepeatCallStatus, categorize)
    assert {"HTT", "AR"} <= set(REPEAT_RULES)
    for rule in REPEAT_RULES.values():
        # a primary source read directly, or STRchive's curated record at a Definitive or Moderate grade (tools/builders/build_repeat_rules.py)
        assert ("GeneReviews" in rule.source or rule.verification == "read_directly"
                or (rule.tier == "strchive" and "STRchive" in rule.source and rule.verification in ("strchive_definitive", "strchive_moderate")))


def test_designed_is_not_wired_and_says_so():
    """A designed adapter with no caller behind it must not read as
    capability -- the absence rule is the thing that must not move."""
    assert "WIRED for runs with --bam" in _REPEAT.adapter_status           # said where it runs, and only there
    assert not may_report_absence(Modality.REPEAT_EXPANSION)


# ── the findings themselves, pinned ───────────────────────────────────────

def test_the_repeat_caller_licence_records_the_tag_divergence():
    """ExpansionHunter is Apache-2.0 at tag v5.0.0 and PolyForm Strict on
    master. A search summary reported only 'Apache 2.0'. Pinning the tag is
    the whole finding -- tracking master would be a commercial-use breach."""
    lic = _REPEAT.licence_status
    assert "APACHE-2.0 AT TAG v5.0.0" in lic
    assert "PolyForm Strict" in lic
    assert "v5.0.0" in _REPEAT.external_caller


def test_the_hla_licence_separates_the_tool_from_its_database():
    """Every HLA caller depends on IPD-IMGT/HLA, whose terms are not the
    tool's. A permissive tool license does not carry the database with it."""
    lic = _HLA.licence_status
    assert "IPD-IMGT/HLA" in lic
    assert "SEPARATE" in lic.upper()


def test_the_hla_entry_does_not_answer_the_gpl_subprocess_question():
    """A legal question recorded as open rather than guessed at."""
    assert "legal question" in _HLA.licence_status


def test_neither_modality_is_blocked_on_ingestion():
    """Both callers need aligned reads, and --bam already supplies them.
    Recording this stops 'we have no BAM' being repeated as a reason."""
    for cap in (_REPEAT, _HLA):
        assert "BAM" in cap.caller_input_required
        assert "not blocked on ingestion" in cap.caller_input_required


@pytest.mark.parametrize("modality", list(Modality))
def test_every_modality_still_answers_the_absence_question(modality):
    """Anti-vacuity: the new fields must not have broken the matrix."""
    assert isinstance(may_report_absence(modality), bool)


def test_the_read_typing_rows_still_grant_no_absence_at_the_modality_level():
    """Direct typing exists only for runs with an alignment, and only for class I (HLA) and CYP2D6 (PGx): a modality-wide absence stays refused."""
    assert not may_report_absence(Modality.HLA) and not may_report_absence(Modality.PGX_HAPLOTYPE)
    assert "from a variant file alone every call is a tag proxy" in _HLA.limitation and "Class II is not typed" in _HLA.limitation
