# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""E23 (ledger E-323): `.gitignore` and the privacy guard name the same private run folders.

`.gitignore` has a section, "Private run outputs", that names the folders where a run keeps its data: `private_runs/` (the local web page and `core/personal_run.py`), `analysis_runs/` (the interpretation run store's
usual root, which saves a model's readings of a person's findings) and `.genomelens_runs/`. The release probe (`tools/release/personal_readiness.py`) and `tests/unit/test_personal_run_contract.py` ask git about them, so
the ignore side was checked; the guard side was not, and the guard listed none of them until E21 added the first. The test reads the section and holds the guard to it: a folder added to the ignore section that the guard does
not refuse fails here, and so does one the guard drops. The section is read by its heading, so a renamed heading fails the first test. Fails at E22. Synthetic inputs only: the paths are invented.
"""
from pathlib import Path

from core import personal_run
from tools.dev import privacy_guard

ROOT = Path(__file__).resolve().parents[2]
HEADING = "Private run outputs"


def private_folders() -> set[str]:
    """The folder names in `.gitignore`'s private-run section: the lines that end in a slash, with a leading `**/` taken off."""
    lines = (ROOT / ".gitignore").read_text(encoding="utf-8").splitlines()
    start = next(i for i, line in enumerate(lines) if line.startswith("# ──") and HEADING in line)
    names = set()
    for line in lines[start + 1:]:
        if line.startswith("# ──"):
            break
        line = line.strip()
        if line and not line.startswith("#") and line.endswith("/"):
            names.add(line.removeprefix("**/").rstrip("/"))
    return names


def test_the_section_is_read_and_holds_the_folders_the_program_uses():
    names = private_folders()
    assert {personal_run.DEFAULT_RUN_ROOT.name, "analysis_runs", ".genomelens_runs"} <= names, names


def test_the_guard_refuses_every_file_in_every_folder_the_ignore_section_names():
    paths = [p for name in sorted(private_folders()) for p in (f"{name}/run-1/x.json", f"{name}/run-1/sections/s1/b1.json", f"out/{name}/run-1/failures/b.json", f"{name}/run-1/inputs/raw.txt")]
    refused = {p for p, _ in privacy_guard.check(paths)}
    assert refused == set(paths), f"tools/dev/privacy_guard.py lets these through: {sorted(set(paths) - refused)}"


def test_the_guard_names_no_private_folder_the_ignore_section_lacks():
    """The other direction: a folder the guard refuses as a run store is one `.gitignore` ignores, so the two cannot drift apart by a deletion."""
    rule = next(rx for rx, why in privacy_guard.RULES if "private run store" in why)
    in_the_guard = set(rule.pattern.removeprefix("(^|/)(").removesuffix(")/").replace("\\.", ".").split("|"))
    assert in_the_guard == private_folders(), (in_the_guard, private_folders())


def test_the_rule_is_narrow():
    """A whole folder name as a path component: a page that mentions it and a fixture in the approved folder pass."""
    allowed = ["docs/analysis_runs.md", "tools/not_analysis_runs/readme.md", "docs/genomelens_runs_notes.md", "tests/fixtures/synthetic/analysis_runs/run-1/b.json"]
    assert not privacy_guard.check(allowed), privacy_guard.check(allowed)
