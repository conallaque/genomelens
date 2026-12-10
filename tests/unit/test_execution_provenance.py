# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Execution provenance: a local-first product must never mislabel a run.

Run 02's report cover said "Professional-grade local genomic analysis" and its
privacy section said "All analysis runs entirely on your local machine", while
interpretation went to `gpt-oss:120b-cloud`. Both were false, and neither was
a rendering bug -- execution mode was never carried as data.
"""
from __future__ import annotations

import pytest

from core.execution_provenance import (DETERMINISTIC_ONLY, FULLY_LOCAL,
                                       LOCAL_WITH_CLOUD_INTERPRETATION,
                                       detect, model_is_cloud)


@pytest.mark.parametrize("model", [
    "gpt-oss:120b-cloud", "GPT-OSS:120B-CLOUD", "something:cloud",
    "cloud/llama",
])
def test_cloud_models_are_detected(model) -> None:
    assert model_is_cloud(model)


@pytest.mark.parametrize("model", [
    "gpt-oss:20b", "qwen3:14b", "llama3.2:3b", "", None,
])
def test_local_models_are_not_flagged_as_cloud(model) -> None:
    assert not model_is_cloud(model)


def test_run02_configuration_is_not_called_local() -> None:
    """The exact Run-02 setup."""
    p = detect("gpt-oss:120b-cloud", interpretation_used=True)
    assert p.mode == LOCAL_WITH_CLOUD_INTERPRETATION
    assert p.fully_local is False
    assert "NOT fully local" in p.privacy_statement
    assert "cloud-model interpretation" in p.cover_tagline
    for banned in ("runs entirely on your local machine",
                   "nothing left this computer"):
        assert banned not in p.privacy_statement


def test_a_local_model_run_may_claim_local() -> None:
    p = detect("gpt-oss:20b", interpretation_used=True)
    assert p.mode == FULLY_LOCAL and p.fully_local
    assert "entirely on your" in p.privacy_statement
    assert "cloud" not in p.cover_tagline.lower()


def test_no_interpretation_is_deterministic_only() -> None:
    p = detect("gpt-oss:120b-cloud", interpretation_used=False)
    assert p.mode == DETERMINISTIC_ONLY
    assert p.fully_local, "nothing was sent if no model ran"
    assert "no model interpretation" in p.cover_tagline.lower()


def test_cloud_statement_still_says_the_raw_genome_was_not_uploaded() -> None:
    """Precision matters in both directions: derived findings left the
    machine, the raw genome did not."""
    p = detect("gpt-oss:120b-cloud", interpretation_used=True)
    assert "raw genome file was not uploaded" in p.privacy_statement
    assert "Derived clinical findings" in p.privacy_statement


def test_serialisable_for_the_run_manifest() -> None:
    d = detect("gpt-oss:120b-cloud", interpretation_used=True).as_dict()
    assert d["fully_local"] is False and d["mode"].startswith("local_")


# ── the RENDERED claim, not just the object ──────────────────────────────

def test_rendered_privacy_paragraph_follows_the_run() -> None:
    """Run 02's report carried this sentence as a literal in renderers.py, so
    it was right by accident on local runs and wrong on cloud runs."""
    from core import execution_provenance as prov
    from report.renderers import _privacy_statement

    prov.record(prov.detect("gpt-oss:120b-cloud", interpretation_used=True))
    cloud = _privacy_statement()
    assert "NOT fully local" in cloud
    assert "All analysis runs entirely on your local machine" not in cloud

    prov.record(prov.detect("gpt-oss:20b", interpretation_used=True))
    local = _privacy_statement()
    assert "entirely on your local machine" in local
    assert "cloud" not in local.lower()

    prov.reset()
    unset = _privacy_statement()
    assert "not recorded" in unset, (
        "an unrecorded run must not inherit a local-only claim")
