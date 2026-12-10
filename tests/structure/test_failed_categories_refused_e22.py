# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""E22 (ledger E-322): the failed-categories list is refused by the privacy guard, not only ignored.

`interpret/legacy/categories.py::write_failed_categories` saves a small JSON file under the data home (the checkout when `GENOMELENS_HOME` is unset): the interpretation categories whose AI step failed, the
model, the time and two paths, the report's and the input genome file's (`"report_path"`, `"dna_file"`). A path can carry a name. `.gitignore` ignores the file (a line of its own), but the guard had no rule for it,
so a forced add passed; `test_run_outputs_stay_private.py` could not see it either, because it reads the names the pipeline stages write and this one is written by the interpretation step. The name comes from
`core.paths.failed_categories_path()`, the one `--retry-failed` reads. The refusal tests fail at E21. Synthetic inputs only: the paths are invented.
"""
import inspect
import subprocess
from pathlib import Path

from core import paths
from interpret.legacy import categories
from tools.dev import privacy_guard

ROOT = Path(__file__).resolve().parents[2]
NAME = paths.failed_categories_path().name


def test_the_name_is_the_one_the_writer_and_the_reader_use():
    assert NAME == "failed_categories.json" and categories.FAILED_CATEGORIES_PATH.name == NAME


def test_the_file_keeps_the_two_paths_the_rules_reason_names():
    """If this fails the rule's reason text is stale, not the rule wrong: the payload no longer names the report's or the genome file's path."""
    source = inspect.getsource(categories.write_failed_categories)
    assert '"report_path"' in source and '"dna_file"' in source


def test_the_guard_refuses_the_list_wherever_it_sits():
    found = [NAME, f"out/{NAME}", f"private_runs/web/run-1/output/{NAME}", NAME.upper()]
    refused = {p for p, _ in privacy_guard.check(found)}
    assert refused == set(found), f"tools/dev/privacy_guard.py lets these through: {sorted(set(found) - refused)}"


def test_the_guard_says_why():
    (_, why), = privacy_guard.check([NAME])
    assert "failed-categories" in why and "paths" in why


def test_git_ignores_it_too():
    done = subprocess.run(["git", "check-ignore", "--stdin"], cwd=ROOT, input=f"{NAME}\nout/{NAME}", capture_output=True, text=True)
    assert set(done.stdout.split()) == {NAME, f"out/{NAME}"}


def test_the_rule_is_narrow():
    """A whole file name: a page that mentions it, a longer name and a fixture in the approved folder pass."""
    allowed = ["docs/failed_categories.md", f"data/not_{NAME}", f"tests/fixtures/synthetic/{NAME}"]
    assert not privacy_guard.check(allowed), privacy_guard.check(allowed)
