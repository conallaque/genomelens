# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The personal-genetic-data ignore rules must not be widened by pattern.

`.gitignore` opens with a blanket `*.csv` / `*.txt` and states the policy for
getting anything back:

    allowed back in ONE FILE AT A TIME, by exact path, never by pattern --
    a directory-wide or extension-wide exception here is how a genome file
    eventually slips through.

A fix that un-ignored four vendor license files used `!cpic_data/**/LICENSE.txt`
and `!cpic_data/CREATED_*.txt` instead, which is exactly the widening that
sentence forbids. Nothing checked, so the policy and the file disagreed and
only the file was executable.

These tests assert the POLICY, not a file list, so adding a legitimate new
exception does not break them -- adding a wildcard one does.
"""
from __future__ import annotations

import pathlib
import re
import subprocess

import pytest

ROOT = pathlib.Path(__file__).resolve().parents[2]
GITIGNORE = ROOT / ".gitignore"

#: Extensions the blanket rules exist to protect. A negation restoring one of
#: these must name a single file.
GUARDED_SUFFIXES = (".csv", ".txt")


def _negations() -> list[tuple[int, str]]:
    out = []
    for i, raw in enumerate(GITIGNORE.read_text().splitlines(), start=1):
        line = raw.strip()
        if line.startswith("!") and not line.startswith("!#"):
            out.append((i, line[1:]))
    return out


def test_no_negation_reopens_a_guarded_extension_by_pattern():
    offenders = []
    for lineno, pat in _negations():
        if not pat.endswith(GUARDED_SUFFIXES):
            continue
        if any(ch in pat for ch in "*?[") :
            offenders.append(f".gitignore:{lineno}: !{pat}")
    assert not offenders, (
        "negations restoring a .csv/.txt must name ONE EXACT PATH; these use "
        "wildcards, which is the directory- or extension-wide exception the "
        "file's own policy forbids:\n  " + "\n  ".join(offenders))


@pytest.mark.parametrize("candidate", [
    # Shapes a raw consumer-genotype export actually takes, placed where a
    # wildcard negation would have let them through.
    "cpic_data/genome_raw.txt",
    "cpic_data/drugs/23andMe_v5.txt",
    "cpic_data/clinicalVariants/AncestryDNA.txt",
    "cpic_data/my_dna.txt",
    "data/some_export.csv",
    "genome.txt",
    "sample.vcf",
    "sample.vcf.gz",
])
def test_genotype_shaped_files_stay_ignored(candidate):
    """Negative control. The un-ignore must not have opened a hole."""
    r = subprocess.run(["git", "check-ignore", "-q", candidate],
                       cwd=ROOT, capture_output=True)
    assert r.returncode == 0, f"{candidate} is NOT ignored"


def test_the_vendor_licence_travels_with_the_vendor_data():
    """If the data is tracked, its license must be too.

    The `*.txt` rule ate `cpic_data/LICENSE.txt` while four README.pdfs were
    force-added, so the tree was tracked with the publisher's READMEs kept and
    its license dropped -- the inverse of the attribution condition.
    """
    tracked = set(subprocess.run(
        ["git", "ls-files", "cpic_data/"], cwd=ROOT,
        capture_output=True, text=True).stdout.split())
    if not tracked:
        pytest.skip("cpic_data is not tracked in this checkout")
    # Every directory holding tracked payload needs a tracked LICENSE.txt.
    dirs = {f.rsplit("/", 1)[0] for f in tracked if "/" in f}
    for d in sorted(dirs):
        assert f"{d}/LICENSE.txt" in tracked, (
            f"{d} has tracked data but no tracked license")
