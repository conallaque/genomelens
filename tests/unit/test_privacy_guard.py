# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The guard that stops personal health data reaching a commit.

On 2026-09-23 personal values were found in committed test fixtures and had
to be purged from local history and from a private remote's branches and
tags. A force-push does not erase objects, so the cost was a support request
and an open window where the data stayed addressable by SHA.

Every path below is invented. The guard itself contains no personal values,
and this suite asserts that.
"""
import re
from pathlib import Path

import pytest

from tools.privacy_guard import (APPROVED_FIXTURE_DIRS, PUBLIC_ARTIFACT_ALLOW,
                                 RULES, check)


def _refused(path: str) -> bool:
    return bool(check([path]))


# ── A. approved synthetic fixtures may be committed ───────────────────────
@pytest.mark.parametrize("path", [
    "tests/fixtures/synthetic/panel.json",
    "tests/fixtures/synthetic/tiny.vcf",
    "tests/fixtures/synthetic/bloodwork_example.json",
    "tests/fixtures/synthetic/reads.bam",
])
def test_synthetic_fixtures_in_the_approved_directory_are_allowed(path):
    """A guard that blocks all test data leaves a project with none, and
    that is how someone reaches for a real file instead."""
    assert not _refused(path), f"{path} should be committable"


# ── B. a personal bloodwork export is rejected ────────────────────────────
@pytest.mark.parametrize("path", [
    "genomelens-inputs/Bloodwork_Summary_2099.json",
    "Bloodwork_Export.pdf",
    "some/dir/my_bloodwork_results.csv",
    "Lab_Results_Jan2099.pdf",
    "Health_Summary_Report.pdf",
])
def test_a_personal_lab_export_outside_the_fixture_directory_is_rejected(path):
    assert _refused(path), f"{path} should be refused"


# ── C. a personal genomic input is rejected ───────────────────────────────
@pytest.mark.parametrize("path", [
    "genomelens-inputs/sample.vcf.gz",
    "data/personal.bam",
    "my_genome.cram",
    "raw/calls.gvcf.gz",
    "genome_v5_full.txt",
    "AncestryDNA_raw.zip",
    "23andMe_genome.txt",
])
def test_a_personal_genomic_input_is_rejected(path):
    assert _refused(path), f"{path} should be refused"


# ── D. a generated personal report is rejected ────────────────────────────
@pytest.mark.parametrize("path", [
    "report.html",
    "genomelens-runs/run-01/report.html",
    "carrier_report.pdf",
    "bloodwork.html",
    "longevity.html",
])
def test_a_generated_personal_report_is_rejected(path):
    """A rendered report contains the findings themselves -- it is the
    output, not the input, and it is just as disclosing."""
    assert _refused(path), f"{path} should be refused"


# ── E. public benchmark artifacts remain allowed ──────────────────────────
@pytest.mark.parametrize("path", [
    "artifacts/public-benchmarks/HG002/report-public.html",
    "artifacts/public-benchmarks/HG004/report-public.pdf",
    "validation/PARITY_ARTIFACTS/PUBLIC_001.payload.json",
])
def test_public_benchmark_artifacts_are_still_allowed(path):
    """These are deliberately committed so a reader can verify the pipeline
    runs on data whose provenance is public."""
    assert not _refused(path), f"{path} should remain committable"


def test_a_lookalike_public_path_is_not_waved_through():
    """The public allowance is narrow on purpose: one directory, one
    filename shape. A personal report parked nearby must still be caught."""
    assert _refused("artifacts/public-benchmarks/HG002/report.html")
    assert _refused("artifacts/my-run/report-public.html")


# ── the guard must not become a copy of the data it protects ──────────────
def test_the_guard_encodes_no_personal_values():
    """A detector built from someone's private values IS that data, and it
    would need updating -- with more private data -- whenever they change."""
    src = "\n".join(ln for ln in Path("tools/dev/privacy_guard.py").read_text().splitlines() if "SPDX-" not in ln)
    # No bare decimals that could be a lab result or an age threshold.
    numbers = re.findall(r"(?<![\w.])\d+\.\d+(?![\w.])", src)
    assert not numbers, f"numeric literals that could be personal: {numbers}"
    for token in ("age ==", "age=", "phenoage", "chronological"):
        assert token.lower() not in src.lower(), (
            f"{token!r} suggests a personal value is encoded")


def test_every_rule_carries_a_reason():
    """A refusal a contributor cannot act on gets bypassed."""
    for rx, why in RULES:
        assert why and len(why) > 15, f"{rx.pattern} has no usable reason"


def test_the_whole_tracked_tree_currently_passes():
    """Anti-vacuity, and a live check: if this fails, something personal is
    tracked right now."""
    import subprocess
    tracked = subprocess.run(["git", "ls-files"], capture_output=True,
                             text=True).stdout.splitlines()
    assert len(tracked) > 100, "expected a populated repository"
    assert check(tracked) == [], "personal material is currently tracked"


def test_the_hook_is_wired_to_the_guard():
    hook = Path(".githooks/pre-commit")
    assert hook.is_file(), "no pre-commit hook in the repository"
    assert "tools.privacy_guard" in hook.read_text()
    assert APPROVED_FIXTURE_DIRS and PUBLIC_ARTIFACT_ALLOW
