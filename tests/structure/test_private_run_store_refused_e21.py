# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""E21 (ledger E-321): nothing in the private run store can be committed, whatever the file is called.

The privacy guard refused a run's files by name (`test_run_outputs_stay_private.py` keeps that list in step with the pages and data files the pipeline writes) and genomic files by extension, so a file the rules do not
name passed. The store holds such files: the local web page keeps the genome the person uploaded under the name they gave it (`<run id>/inputs/raw.txt` has no provider name and no genomic extension), `run.json`,
and `output/run.log`, whose first line is the command with the input's path. `.gitignore` already ignores the store (`core/personal_run.py` asks git, `tests/unit/test_personal_run_contract.py` checks the answer, and the
web page refuses a runs root that git would not ignore, `serve/runs.py`), so only a forced add or an edited ignore file could stage one, but a guard that works by a list of names fails on exactly the file nobody
has listed. The guard now refuses the folder: every path with the store's folder name as a component. The name is taken from `core.personal_run.DEFAULT_RUN_ROOT` and the subfolders from `PrivateRunDir.as_dict()`,
so a rename or a new subfolder fails here first. The rule covers the default folder name only: a runs root the operator sets with `GENOMELENS_PRIVATE_RUN_DIR` inside the checkout under another name must be
git-ignored (the web page refuses one that is not), and one outside the checkout is not in the working tree. Each refusal test fails at E20. Synthetic inputs only: the paths are invented.
"""
import subprocess
from pathlib import Path

from core import personal_run
from tools.dev import privacy_guard

ROOT = Path(__file__).resolve().parents[2]
STORE = personal_run.DEFAULT_RUN_ROOT.name
SUBDIRS = personal_run.PrivateRunDir(root=Path(STORE), run_id="run-0").as_dict()["subdirs"]
# what a run keeps there: the folders `PrivateRunDir` makes, and the local web page's layout (`serve/runs.py`: `web/<run id>/run.json`, `inputs/` with the files the person uploaded, `output/` with the pages and `run.log`)
STORE_FILES = [f"{STORE}/run-0/{sub}/{name}" for sub in SUBDIRS for name in ("run.log", "notes", "batch-1.json", "anything.tsv")]
WEB_FILES = [f"{STORE}/web/run-1/run.json", f"{STORE}/web/run-1/inputs/raw.txt", f"{STORE}/web/run-1/inputs/export.csv", f"{STORE}/web/run-1/output/run.log"]
FILES = STORE_FILES + WEB_FILES


def test_the_store_is_named_the_way_the_rule_expects():
    assert STORE == "private_runs" and SUBDIRS == ["logs", "checkpoints", "artifacts"]


def test_the_guard_refuses_every_file_in_the_store_whatever_it_is_called():
    refused = {p for p, _ in privacy_guard.check(FILES)}
    assert refused == set(FILES), f"tools/dev/privacy_guard.py lets these through: {sorted(set(FILES) - refused)}"


def test_the_guard_refuses_an_uploaded_genome_that_no_name_rule_knows():
    """The case that matters most: the person's own file, uploaded as `raw.txt`, is refused by the folder and by nothing else."""
    upload = f"{STORE}/web/run-1/inputs/raw.txt"
    assert privacy_guard.check([upload]) and not privacy_guard.check([upload.removeprefix(f"{STORE}/web/run-1/")])


def test_the_guard_refuses_the_store_wherever_it_sits_in_a_path():
    paths = [f"out/{STORE}/run-0/logs/run.log", f"{STORE}/web/run-9/output/run.log"]
    assert {p for p, _ in privacy_guard.check(paths)} == set(paths)


def test_the_guard_says_why():
    (_, why), = privacy_guard.check([STORE_FILES[0]])
    assert "private run" in why and "genome" in why


def test_git_ignores_them_too():
    done = subprocess.run(["git", "check-ignore", "--stdin"], cwd=ROOT, input="\n".join(FILES), capture_output=True, text=True)
    assert set(done.stdout.split()) == set(FILES)


def test_the_rule_is_narrow():
    """The folder name has to be a whole path component: a page that only mentions it, and a fixture in the approved folder, pass."""
    allowed = [f"docs/{STORE}.md", f"docs/{STORE}_notes.md", f"tools/not_{STORE}/readme.md", f"tests/fixtures/synthetic/{STORE}/run-0/logs/run.log"]
    assert not privacy_guard.check(allowed), privacy_guard.check(allowed)
