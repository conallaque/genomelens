# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Typed failure codes, and no genomic content in diagnostics.

Prose reasons stay -- a reader needs the sentence. What a sentence cannot do
is let a caller COUNT: "how much of this report is blocked on coverage versus
license versus a missing capability?" is answered by grouping codes, and
answering it by matching English misclassifies every phrasing the matcher has
not seen.

Separately: a diagnostic may carry identifiers and must not carry content. An
rsID or gene symbol says WHERE; an allele string says WHAT THIS PERSON HAS,
and a log is the wrong place for it.
"""

import pytest

from core.reason_codes import ReasonCode, redacted


def test_codes_separate_data_quality_from_everything_else():
    """The distinction that decides whether more sequencing would help."""
    quality = {c for c in ReasonCode if c.is_data_quality}
    assert quality == {ReasonCode.MISSING_LOCUS, ReasonCode.UNCALLABLE,
                       ReasonCode.LOW_COVERAGE}


def test_a_specialized_caller_gap_is_not_a_data_quality_problem():
    """More reads will never produce a repeat expansion count from a
    small-variant caller. Filing it as coverage would send someone to
    re-sequence a sample that was already adequate."""
    assert not ReasonCode.SPECIALIZED_CALLER_REQUIRED.is_data_quality


def test_a_licence_block_is_not_a_data_quality_problem():
    assert not ReasonCode.LICENSE_DISABLED.is_data_quality


def test_a_policy_refusal_is_not_a_data_quality_problem():
    """A deliberate refusal must never look like a defect to be fixed."""
    assert not ReasonCode.POLICY_BLOCKED.is_data_quality


# ── redaction ─────────────────────────────────────────────────────────────

def test_an_allele_string_is_redacted():
    out = redacted("rs8176719 had genotype AGGCTA")
    assert "AGGCTA" not in out
    assert "[redacted]" in out


def test_a_slashed_genotype_is_redacted():
    assert "CC/TT" not in redacted("observed CC/TT at the locus")


def test_an_rsid_survives_redaction():
    """An identifier says WHERE and is what makes a diagnostic actionable.
    Redacting it would make the message useless without making it safer."""
    assert "rs1801133" in redacted("rs1801133 could not be called")


def test_a_gene_symbol_survives_redaction():
    """Short uppercase runs are gene symbols, not sequence. Over-redacting
    would strip CFTR, BRCA1 and every other name a reader needs."""
    assert "CFTR" in redacted("CFTR locus uncallable")
    assert "HFE" in redacted("HFE not assayed")


def test_redaction_handles_empty_input():
    assert redacted("") == ""
    assert redacted(None) == ""


def test_the_licence_gate_emits_a_real_code():
    """End-to-end: the ClinPGx refusal uses the typed vocabulary rather than
    a bespoke string."""
    import importlib
    import os

    import pandas as pd
    os.environ["GENOMELENS_BUILD"] = "commercial"
    import pgx.pharmgkb as pk
    importlib.reload(pk)
    df = pd.DataFrame({"genotype": ["AG"]}, index=["rs1801133"])
    res = pk.analyze_pharmgkb_clinical(df)
    assert res["reason_code"] == ReasonCode.LICENSE_DISABLED.value
    os.environ.pop("GENOMELENS_BUILD", None)
    importlib.reload(pk)
