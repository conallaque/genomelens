# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""A manifest may not advertise tests it cannot enable as coverage.

`unverified-wgs-30x` names nine tests in `needed_by`. None can run: the
resolver refuses the fixture for unverified provenance BEFORE touching the
filesystem, so the skip is constant and installing the file changes
nothing. The skip reason read like an environment problem, and the
manifest presented the nine as live coverage.

Dead tests counted as coverage is the specific dishonesty this pins.
"""
from __future__ import annotations

import json
import pathlib

import pytest

from core.benchmarks import (COVERAGE_ACTIVE, COVERAGE_NOT_ELIGIBLE,
                             MANIFEST_DIR, VERIFIABLE_PUBLIC_STATUSES,
                             coverage_report, coverage_status, get, registry)


def test_every_benchmark_reports_a_coverage_status() -> None:
    for row in coverage_report():
        assert row["coverage_status"] in (
            "ACTIVE", "SKIPPED_NO_FIXTURE", "SKIPPED_NOT_ELIGIBLE")


def test_an_ineligible_fixture_claims_no_live_coverage() -> None:
    for row in coverage_report():
        if row["coverage_status"] != COVERAGE_ACTIVE:
            assert row["claims_live_coverage"] == 0, row["benchmark_id"]


def test_ineligibility_is_reported_ahead_of_absence() -> None:
    """A fixture refused on provenance stays refused however many copies
    are on disk. Reporting "not installed" sends someone looking for a
    download that cannot help."""
    status, reason = coverage_status("unverified-wgs-30x")
    assert status == COVERAGE_NOT_ELIGIBLE
    assert "does not change this" in reason


@pytest.mark.parametrize("manifest", sorted(MANIFEST_DIR.glob("*.json")),
                         ids=lambda p: p.stem)
def test_a_manifest_that_cannot_deliver_says_so(manifest) -> None:
    """If `needed_by` is non-empty and the fixture is not ACTIVE, the
    manifest must carry a coverage_status naming that."""
    blob = json.loads(manifest.read_text())
    bid = blob["benchmark_id"]
    status, _reason = coverage_status(bid)
    if status == COVERAGE_ACTIVE or not blob.get("needed_by"):
        return
    assert blob.get("coverage_status") == status, (
        f"{bid} advertises {len(blob['needed_by'])} test(s) in needed_by "
        f"and is {status}; the manifest must record that rather than "
        f"presenting them as coverage")
    assert blob.get("coverage_status_note", "").strip()


def test_the_number_the_freeze_gate_reads() -> None:
    """DEAD TESTS CLAIMED AS COVERAGE must be zero. A dead test is one an
    unavailable fixture advertises while the manifest stays silent."""
    # The manifest filename does not match the benchmark id
    # (`public-wgs.json` holds `unverified-wgs-30x`), so index by content.
    by_id = {}
    for m in MANIFEST_DIR.glob("*.json"):
        blob = json.loads(m.read_text())
        by_id[blob.get("benchmark_id", m.stem)] = blob

    undeclared = []
    for row in coverage_report():
        if row["coverage_status"] == COVERAGE_ACTIVE:
            continue
        blob = by_id.get(row["benchmark_id"], {})
        if row["advertised_but_unavailable"] and not blob.get("coverage_status"):
            undeclared.append(row["benchmark_id"])
    assert undeclared == [], (
        f"benchmarks advertising coverage they cannot deliver, with no "
        f"coverage_status in the manifest: {undeclared}")
