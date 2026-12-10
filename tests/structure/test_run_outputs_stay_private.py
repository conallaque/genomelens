# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Every file a run writes stays out of git: ignored by `.gitignore`, and refused by the privacy guard if forced in.

A run writes its pages and data files beside the report, wherever the output path points, and each one holds the
findings of whoever's genome was read. The names come from the synthetic run's outputs (the golden record) and from
every quoted output name in the pipeline's stages, which also covers what only a VCF or BAM run writes. A new output
fails here until `.gitignore` and `tools/dev/privacy_guard.py` both cover it.
"""
import re
import subprocess
from pathlib import Path

from tools.dev import golden, privacy_guard

ROOT = Path(__file__).resolve().parents[2]
_OUTPUT_NAME = re.compile(r'"([a-z0-9_\-]+\.(?:html|json|txt|pdf))"')


def output_names() -> set[str]:
    names = set(golden.read_record())
    for stage in (ROOT / "pipeline" / "stages").glob("*.py"):
        names |= set(_OUTPUT_NAME.findall(stage.read_text()))
    return names


def _paths() -> list[str]:
    """Each output at the repository root and one folder down, where a run's output path may put it."""
    return [p for name in sorted(output_names()) for p in (name, f"out/{name}")]


def test_the_output_names_are_read():
    names = output_names()
    assert {"report.html", "allergy.json", "keratoconus.json", "variant_watch.json"} <= names and len(names) > 25


def test_every_run_output_is_ignored_by_git():
    done = subprocess.run(["git", "check-ignore", "--stdin"], cwd=ROOT, input="\n".join(_paths()),
                          capture_output=True, text=True)
    ignored = set(done.stdout.split())
    missing = [p for p in _paths() if p not in ignored]
    assert not missing, f"add these run outputs to .gitignore: {missing}"


def test_every_run_output_is_refused_by_the_privacy_guard():
    refused = {p for p, _ in privacy_guard.check(_paths())}
    missing = [p for p in _paths() if p not in refused]
    assert not missing, f"tools/dev/privacy_guard.py lets these run outputs through: {missing}"


def test_the_public_benchmark_report_is_still_allowed():
    assert not privacy_guard.check(["artifacts/public-benchmarks/HG002/report-public.html"])
