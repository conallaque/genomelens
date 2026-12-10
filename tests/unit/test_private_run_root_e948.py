# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The runs root is made owner-only and no test makes the real one (ledger E-948).

`Path.mkdir(parents=True, mode=0o700)` gives the mode to the LAST folder only and makes a missing parent with the umask's default, so `PrivateRunDir.create()` and
`RunStore` left `private_runs/` itself at mode 755 (a run folder inside it was 700). A test that used the real default root left that folder behind in the checkout,
where another test's `git status --porcelain --ignored` snapshot saw it appear: test_local_web's end-to-end run failed on the race in a per-tip parallel suite.
"""
from __future__ import annotations

import ast
import os
import stat
from pathlib import Path

import pytest

from core import personal_run as pr

TESTS = Path(__file__).resolve().parent.parent


def _mode(path: Path) -> int:
    return stat.S_IMODE(path.stat().st_mode)


@pytest.fixture
def umask():
    old = os.umask(0o022)
    yield lambda m: os.umask(m)
    os.umask(old)


@pytest.mark.parametrize("mask", [0o000, 0o022, 0o077])
def test_a_new_runs_root_and_its_run_are_mode_700_whatever_the_umask(tmp_path, umask, mask):
    umask(mask)
    root = tmp_path / "above" / "runs"
    run = pr.new_run(root=root, run_id="run-x")
    made = run.create()
    assert _mode(root) == 0o700 and _mode(made) == 0o700
    assert all(_mode(made / sub) == 0o700 for sub in ("logs", "checkpoints", "artifacts"))


def test_a_runs_root_an_earlier_version_made_wider_is_narrowed(tmp_path):
    root = tmp_path / "runs"
    root.mkdir()
    os.chmod(root, 0o755)
    pr.new_run(root=root, run_id="run-x").create()
    assert _mode(root) == 0o700


def test_a_missing_folder_above_the_root_keeps_the_default_mode_and_is_not_touched_when_it_exists(tmp_path):
    above = tmp_path / "shared"
    above.mkdir()
    os.chmod(above, 0o755)
    pr.ensure_private_folder(above / "runs")
    assert _mode(above) == 0o755 and _mode(above / "runs") == 0o700


def test_a_path_that_is_a_file_is_refused_and_left_alone(tmp_path):
    a_file = tmp_path / "runs"
    a_file.write_text("x")
    os.chmod(a_file, 0o644)
    with pytest.raises(FileExistsError):
        pr.ensure_private_folder(a_file)
    assert _mode(a_file) == 0o644


def test_the_web_store_makes_its_root_and_web_folder_mode_700(tmp_path, umask):
    umask(0o022)
    from serve.runs import RunStore
    store = RunStore(tmp_path / "above" / "runs")
    assert _mode(store.root) == 0o700 and _mode(store.web) == 0o700


def test_the_batches_folder_under_the_root_is_mode_700(tmp_path, umask):
    umask(0o022)
    root = tmp_path / "runs"
    pr.ensure_private_folder(root)
    pr.ensure_private_folder(root / "batches")
    assert _mode(root / "batches") == 0o700


def test_the_private_roots_the_pipeline_names_are_not_made_by_naming_them(tmp_path, monkeypatch):
    """`private_roots_for` only lists the folders a run may write personal files into; it must not create the default root (a stage-1 call in every run)."""
    from pipeline.stages.setup import private_roots_for
    monkeypatch.setattr(pr, "DEFAULT_RUN_ROOT", tmp_path / "private_runs")
    roots = private_roots_for(tmp_path / "out" / "report.html")
    assert tmp_path / "private_runs" in roots
    assert not (tmp_path / "private_runs").exists() and not (tmp_path / "out").exists()


def _calls_of_new_run_on_the_default_root(tree: ast.AST) -> list[int]:
    """Lines of `new_run(...)` calls that name no `root=` and whose result is not only asked `.is_gitignored` (a question that makes nothing)."""
    asked_only = {id(n.value) for n in ast.walk(tree) if isinstance(n, ast.Attribute) and n.attr == "is_gitignored"}
    lines = []
    for n in ast.walk(tree):
        if isinstance(n, ast.Call):
            name = n.func.attr if isinstance(n.func, ast.Attribute) else getattr(n.func, "id", "")
            if name == "new_run" and not any(k.arg == "root" for k in n.keywords) and id(n) not in asked_only:
                lines.append(n.lineno)
    return lines


def test_no_test_makes_a_run_in_the_real_default_root():
    """A run made without `root=` lands in `<checkout>/private_runs/`, a folder another test's `git status --ignored` snapshot can see appear."""
    offenders = {}
    for path in sorted(TESTS.rglob("test_*.py")):
        found = _calls_of_new_run_on_the_default_root(ast.parse(path.read_text(encoding="utf-8")))
        if found and path.name != Path(__file__).name:
            offenders[str(path.relative_to(TESTS))] = found
    assert not offenders, f"tests that make a run in the real default root: {offenders}"
