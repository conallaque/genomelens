# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Interaction extraction: real schema, stable identity, unflattened state.

Three defects in one function, all confirmed against production code:

1. The extractor read `detail`/`text`/`rsids`. `pgx/interactions.py` emits
   `title`, `severity`, `variants`, `interpretation`, `action`. Neither
   clinical text field matched, so BOTH were dropped before the model saw
   them.
2. Identity fell back to `f"pattern{i}"` -- and since no `genes` key is ever
   emitted, that fallback fired on every row. Removing one upstream pattern
   renumbered every later finding.
3. `claim_type` was the constant "not a pathogenic disease state", which
   flattened HFE C282Y homozygosity into the language of a mild modifier.
"""
from __future__ import annotations

from interpret.candidates import units_from_interactions

MTHFR = {"title": "MTHFR C677T Homozygous (T/T)", "severity": "moderate",
         "variants": ["rs1801133 (T/T)"],
         "interpretation": "Reduced enzyme activity affects folate cycling.",
         "action": "Ensure adequate folate intake; discuss with a clinician."}

HFE_HOM = {"title": "HFE C282Y Homozygous", "severity": "high",
           "variants": ["rs1800562 (A/A)"],
           "interpretation": "Highest-risk genotype for hereditary "
                             "hemochromatosis.",
           "action": "Iron studies: ferritin and transferrin saturation."}

OTHER = {"title": "COMT/MAOA modifier", "severity": "low",
         "variants": ["rs4680 (A/A)", "rs6323 (T)"],
         "interpretation": "Catecholamine clearance modifier.",
         "action": "Awareness only."}


def _payloads(rows):
    return {u.finding_ids[0]: u.payload
            for u in units_from_interactions({"findings": rows})}


# ── 1. the real fields survive ───────────────────────────────────────────

def test_interpretation_and_action_survive_extraction() -> None:
    p = list(_payloads([MTHFR]).values())[0]
    assert "Reduced enzyme activity affects folate cycling" in p
    assert "Ensure adequate folate intake" in p


def test_title_severity_and_variants_survive() -> None:
    p = list(_payloads([MTHFR]).values())[0]
    assert "MTHFR C677T Homozygous" in p
    assert "moderate" in p
    assert "rs1801133" in p


# ── 2. identity is derived from biology, never from position ─────────────

def test_same_interaction_gets_the_same_id() -> None:
    a = list(_payloads([MTHFR]))[0]
    b = list(_payloads([MTHFR]))[0]
    assert a == b


def test_inserting_an_unrelated_pattern_first_does_not_move_ids() -> None:
    before = _payloads([MTHFR, HFE_HOM])
    after = _payloads([OTHER, MTHFR, HFE_HOM])
    for fid in before:
        assert fid in after, f"{fid} moved when an unrelated pattern was added"


def test_removing_an_unrelated_pattern_does_not_move_ids() -> None:
    before = _payloads([OTHER, MTHFR, HFE_HOM])
    after = _payloads([MTHFR, HFE_HOM])
    for fid in after:
        assert fid in before


def test_no_positional_identity_remains() -> None:
    ids = list(_payloads([MTHFR, HFE_HOM, OTHER]))
    assert not any("pattern0" in i or "pattern1" in i or "pattern2" in i
                   for i in ids), f"positional identity survived: {ids}"


def test_different_biology_gets_different_ids() -> None:
    ids = set(_payloads([MTHFR, HFE_HOM, OTHER]))
    assert len(ids) == 3


def test_identity_survives_a_title_reword() -> None:
    reworded = dict(MTHFR, title="MTHFR 677 TT (renamed for the report)")
    assert list(_payloads([MTHFR]))[0] == list(_payloads([reworded]))[0], (
        "identity must key on the variants, not the display title")


def test_a_pattern_without_variants_still_gets_a_content_derived_id() -> None:
    bare = {"title": "Some pattern", "severity": "low",
            "interpretation": "x", "action": "y"}
    other = {"title": "A different pattern", "severity": "low",
             "interpretation": "x", "action": "y"}
    ids = list(_payloads([bare, other]))
    assert len(set(ids)) == 2
    assert not any("pattern0" in i or "pattern1" in i for i in ids)


# ── 3. clinical state is not flattened ───────────────────────────────────

def test_high_severity_is_not_flattened_to_a_benign_modifier() -> None:
    p = _payloads([HFE_HOM])[list(_payloads([HFE_HOM]))[0]]
    assert "HIGH-RISK GENOTYPE" in p
    assert "not a pathogenic disease state" not in p


def test_high_severity_still_refuses_to_diagnose() -> None:
    """Genotype is not disease. The fix must not swing the other way."""
    p = _payloads([HFE_HOM])[list(_payloads([HFE_HOM]))[0]]
    assert "Not a diagnosis" in p
    assert "unresolved without" in p


def test_low_and_moderate_severity_keep_the_susceptibility_framing() -> None:
    for row in (MTHFR, OTHER):
        p = _payloads([row])[list(_payloads([row]))[0]]
        assert "SUSCEPTIBILITY / RISK MODIFICATION" in p
        assert "HIGH-RISK GENOTYPE" not in p
