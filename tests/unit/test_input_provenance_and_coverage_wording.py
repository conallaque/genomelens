# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Input provenance labeling, and WGS coverage wording that does not overclaim.

Two defects found in Run 03's output:

* The economics page chose between "Synthetic input" and "Personal genomic
  input" from one boolean, so an operator-attested public benchmark genome
  described itself as the operator's personal health information -- inside an
  artifact whose purpose is to be shown to other people.
* The QC grade said "every position interrogated ... Report findings are
  well-supported". The APOE defect is the counter-example: rs7412 was
  sequenced, covered by a reference block and correctly resolved, and the
  APOE module still could not consume it.
"""
from __future__ import annotations

import pytest

from core.input_provenance import (InputProvenance, PERSONAL,
                                   PUBLIC_BENCHMARK, SYNTHETIC, UNKNOWN,
                                   from_env)


# ── input provenance ─────────────────────────────────────────────────────

def test_unknown_is_treated_as_personal() -> None:
    p = InputProvenance()
    assert p.kind == UNKNOWN
    assert p.treat_as_personal is True
    assert p.publishable is False
    assert "treated as personal" in p.label


def test_public_benchmark_is_not_called_personal() -> None:
    p = InputProvenance(kind=PUBLIC_BENCHMARK, attested_by="operator")
    assert "Personal genomic input" not in p.label
    assert "a published research genome, not a personal one" in p.label and "operator" not in p.label    # reader wording (final audit)
    assert p.publishable and not p.treat_as_personal


def test_public_benchmark_still_says_it_is_a_real_person() -> None:
    """Publishable is not the same as free to republish wholesale."""
    p = InputProvenance(kind=PUBLIC_BENCHMARK)
    assert "still a real human genome" in p.note
    assert "curated, not" in p.note


def test_personal_is_labelled_personal() -> None:
    p = InputProvenance(kind=PERSONAL)
    assert p.label == "Personal genomic input."
    assert p.treat_as_personal and not p.publishable


def test_synthetic_asserts_no_human_genome() -> None:
    p = InputProvenance(kind=SYNTHETIC)
    assert "no human genome" in p.label.lower()
    assert p.publishable


def test_an_invalid_kind_is_refused() -> None:
    with pytest.raises(ValueError):
        InputProvenance(kind="public")          # near-miss must not pass


@pytest.mark.parametrize("env,expected", [
    ({}, UNKNOWN),
    ({"GENOMELENS_INPUT_PROVENANCE": ""}, UNKNOWN),
    ({"GENOMELENS_INPUT_PROVENANCE": "public"}, UNKNOWN),      # near-miss
    ({"GENOMELENS_INPUT_PROVENANCE": "unknown"}, UNKNOWN),
    ({"GENOMELENS_INPUT_PROVENANCE": "public_benchmark"}, PUBLIC_BENCHMARK),
    ({"GENOMELENS_INPUT_PROVENANCE": "SYNTHETIC"}, SYNTHETIC),
])
def test_declaration_is_explicit_and_fails_safe(env, expected) -> None:
    assert from_env(env).kind == expected


def test_provenance_never_claims_to_change_biology() -> None:
    """Serialized for the manifest; carries no analytical field."""
    d = InputProvenance(kind=PUBLIC_BENCHMARK).as_dict()
    assert set(d) == {"kind", "attested_by", "source_note",
                      "treat_as_personal", "publishable"}


# ── the rendered label follows the declaration ───────────────────────────

def test_rendered_label_follows_declaration() -> None:
    from core import input_provenance as ip
    from report.findings_first import _input_label

    ip.reset()
    assert "treated as personal" in _input_label(False)

    ip.record(InputProvenance(kind=PUBLIC_BENCHMARK, attested_by="operator"))
    label = _input_label(False)
    assert "Personal genomic input" not in label
    assert "Public benchmark" in label

    assert "no human genome" in _input_label(True).lower()
    ip.reset()


# ── coverage wording ─────────────────────────────────────────────────────

def _qc_code_lines() -> str:
    """Source with comment lines stripped.

    The replacement text documents the old wording in a comment so the
    reasoning survives; a raw grep would match that explanation and report a
    defect that no longer renders. Only emitted strings are checked here."""
    import core.qc as qc
    out = []
    for line in open(qc.__file__, encoding="utf-8"):
        stripped = line.lstrip()
        if stripped.startswith("#"):
            continue
        out.append(line)
    return "".join(out)


def test_wgs_grade_no_longer_claims_interpretation_quality() -> None:
    code = _qc_code_lines()
    assert "every position interrogated" not in code
    assert "Report findings are well-supported." not in code


def test_wgs_grade_separates_input_quality_from_interpretation() -> None:
    code = _qc_code_lines()
    assert "grades the INPUT only" in code
    assert "coverage ledger" in code
