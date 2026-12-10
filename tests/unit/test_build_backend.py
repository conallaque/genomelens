# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The in-tree build backend (`build_backend/genomelens_build.py`) and an installed copy's home (2026-11-22).

What is pinned here, on a small throwaway git project that uses the real backend (so no test builds the real 100 MB wheel
or runs pip; the install itself was proven by hand, see build-notes/lane-c.md, C5):

- the backend never executes `setup.py` (the reference-data downloader): a planted one that would leave a mark leaves none;
- a wheel holds only files git tracks under `include`: an ignored file in an included folder, an untracked file and an
  unlisted tracked folder never reach it; a tracked symbolic link is refused;
- the wheel is consistent: every `RECORD` hash and size, the entry points and the metadata match `pyproject.toml`;
- the version and the build record name the commit, `.dirty` on a changed tree, and the installed `core/build_stamp.py`
  reads the same commit from it; the build leaves the tree exactly as it was;
- a source archive rebuilds the same wheel without git;
- on the real tree: what a wheel would hold includes what the code reads and nothing git ignores, nothing the privacy
  guard refuses, no test, no `reference/`, no `artifacts/`;
- an installed copy refuses to run without `GENOMELENS_HOME`; a checkout never does;
- the emission audit (`core/artifact_emission.py`) sees both archive writes and lists each as a stated exclusion, and
  finds no other write in the backend (2026-11-23: a `zipfile.ZipFile(path)` was invisible to it, and two in-memory
  `RECORD` writes were counted as bypasses);
- the share profile (`GENOMELENS_BUILD_PROFILE=share`): the wheel leaves out the paths
  `share-exclude` names and nothing else, says so in its build record (a full build's record has no `profile` key), refuses
  an unknown profile and a share profile with nothing to leave out, and, on the real tree, leaves out nothing that the kept
  Python files import.
"""
from __future__ import annotations

import base64
import hashlib
import importlib.util
import json
import shutil
import subprocess
import sys
import tarfile
import zipfile
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[2]
BACKEND = ROOT / "build_backend" / "genomelens_build.py"


def _git(cwd: Path, *args: str) -> str:
    done = subprocess.run(["git", "-c", "core.hooksPath=/dev/null", "-c", "user.name=test", "-c", "user.email=test@localhost",
                           *args], cwd=cwd, capture_output=True, text=True, check=True)
    return done.stdout


def _load(path: Path, name: str):
    spec = importlib.util.spec_from_file_location(name, path)
    module = importlib.util.module_from_spec(spec)
    old, sys.dont_write_bytecode = sys.dont_write_bytecode, True   # no __pycache__ in the tree the tests inspect
    try:
        spec.loader.exec_module(module)
    finally:
        sys.dont_write_bytecode = old
    return module


_PYPROJECT = '''[build-system]
requires = []
build-backend = "genomelens_build"
backend-path = ["build_backend"]

[project]
name = "mini-tool"
dynamic = ["version"]
description = "A small project for the backend's tests"
readme = "README.md"
requires-python = ">=3.12"
dependencies = ["pandas>=2.0"]

[project.optional-dependencies]
Extra_One = ["numpy>=1.26", "scipy>=1.11; python_version >= '3.12'"]

[project.scripts]
mini = "mini_cli:main"

[tool.genomelens.build]
base-version = "1.2.3"
include = ["mini_cli.py", "setup.py", "core", "data", "README.md"]
'''


def _project(tmp_path: Path) -> Path:
    """A committed git project with the real backend, the real `core/build_stamp.py`, a `setup.py` that would leave a mark
    if anything ran it, an ignored file inside an included folder, an untracked file and a tracked folder not included."""
    p = tmp_path / "proj"
    (p / "build_backend").mkdir(parents=True)
    shutil.copy(BACKEND, p / "build_backend" / "genomelens_build.py")
    (p / "pyproject.toml").write_text(_PYPROJECT)
    (p / "README.md").write_text("# mini\n")
    (p / "mini_cli.py").write_text("def main():\n    print('ok')\n")
    (p / "setup.py").write_text("from pathlib import Path\nPath(__file__).with_name('SETUP_WAS_RUN').write_text('x')\n")
    (p / "core").mkdir()
    (p / "core" / "__init__.py").write_text("")
    shutil.copy(ROOT / "core" / "build_stamp.py", p / "core" / "build_stamp.py")
    (p / "data").mkdir()
    (p / "data" / "table.tsv").write_text("a\tb\n")
    (p / "tests").mkdir()
    (p / "tests" / "test_x.py").write_text("def test_x():\n    pass\n")
    (p / ".gitignore").write_text("data/ignored.tsv\n")
    _git(p, "init", "-q")
    _git(p, "add", "-A")
    _git(p, "commit", "-qm", "base")
    (p / "data" / "ignored.tsv").write_text("a person's data\n")          # ignored by git, inside an included folder
    (p / "core" / "untracked.py").write_text("x = 1\n")                   # untracked, inside an included folder
    return p


def _wheel(project: Path, out: Path, name: str = "backend_under_test") -> tuple[Path, object]:
    out.mkdir(parents=True, exist_ok=True)
    backend = _load(project / "build_backend" / "genomelens_build.py", name)
    return out / backend.build_wheel(str(out)), backend


def _names(whl: Path) -> set[str]:
    with zipfile.ZipFile(whl) as zf:
        return set(zf.namelist())


@pytest.fixture
def project(tmp_path):
    return _project(tmp_path)


def test_a_wheel_holds_only_tracked_files_from_include_and_never_runs_setup_py(project, tmp_path):
    whl, _ = _wheel(project, tmp_path / "dist")
    names = _names(whl)
    tree = {n.removeprefix("genomelens_tree/") for n in names if n.startswith("genomelens_tree/")}
    assert tree == {"mini_cli.py", "setup.py", "core/__init__.py", "core/build_stamp.py", "data/table.tsv", "README.md",
                    "core/build_info.json"}
    assert "genomelens_tree.pth" in names and not (project / "SETUP_WAS_RUN").exists()
    with zipfile.ZipFile(whl) as zf:
        assert zf.read("genomelens_tree.pth") == b"genomelens_tree\n"
        assert zf.read("genomelens_tree/setup.py") == (project / "setup.py").read_bytes()      # copied, never run


def test_the_wheel_is_consistent_with_its_record_and_with_pyproject(project, tmp_path):
    whl, _ = _wheel(project, tmp_path / "dist")
    with zipfile.ZipFile(whl) as zf:
        dist_info = next(n.split("/")[0] for n in zf.namelist() if n.endswith(".dist-info/RECORD"))
        rows = [line.split(",") for line in zf.read(f"{dist_info}/RECORD").decode().splitlines()]
        assert {r[0] for r in rows} == set(zf.namelist())
        for path, digest, size in rows:
            if path.endswith("RECORD"):
                assert (digest, size) == ("", "")
                continue
            data = zf.read(path)
            assert digest == "sha256=" + base64.urlsafe_b64encode(hashlib.sha256(data).digest()).rstrip(b"=").decode()
            assert int(size) == len(data)
        meta = zf.read(f"{dist_info}/METADATA").decode()
        assert zf.read(f"{dist_info}/entry_points.txt").decode() == "[console_scripts]\nmini = mini_cli:main\n"
        assert "Tag: py3-none-any" in zf.read(f"{dist_info}/WHEEL").decode()
    head = meta.split("\n\n", 1)[0].splitlines()
    assert "Name: mini-tool" in head and "Requires-Python: >=3.12" in head and "Requires-Dist: pandas>=2.0" in head
    assert "Provides-Extra: extra-one" in head
    assert 'Requires-Dist: numpy>=1.26; extra == "extra-one"' in head
    assert 'Requires-Dist: scipy>=1.11; (python_version >= \'3.12\') and extra == "extra-one"' in head
    assert meta.endswith("# mini\n") and whl.name.startswith("mini_tool-1.2.3+g") and whl.name.endswith("-py3-none-any.whl")


def test_the_version_and_the_build_record_name_the_commit_and_a_changed_tree(project, tmp_path):
    head = _git(project, "rev-parse", "--short", "HEAD").strip()
    whl, _ = _wheel(project, tmp_path / "clean")
    with zipfile.ZipFile(whl) as zf:
        info = json.loads(zf.read("genomelens_tree/core/build_info.json"))
    # the untracked file planted after the commit makes the tree changed, as `git status` (and the stamp) count it
    assert info["commit"] == head and info["dirty"] is True and info["version"] == f"1.2.3+g{head}.dirty" and info["built_at"]
    # the whole hash too (2026-11-23): the outputs that print more than the short form read it from an installed copy
    assert info["commit_full"] == _git(project, "rev-parse", "HEAD").strip() and info["commit_full"].startswith(head)
    (project / "core" / "untracked.py").unlink()
    (project / "data" / "ignored.tsv").unlink()
    whl, _ = _wheel(project, tmp_path / "really-clean", "backend_clean")
    with zipfile.ZipFile(whl) as zf:
        info = json.loads(zf.read("genomelens_tree/core/build_info.json"))
    assert info["dirty"] is False and info["version"] == f"1.2.3+g{head}"
    (project / "data" / "table.tsv").write_text("changed\n")
    whl, _ = _wheel(project, tmp_path / "dirty", "backend_dirty")
    assert whl.name == f"mini_tool-1.2.3+g{head}.dirty-py3-none-any.whl"


def test_the_installed_code_reads_the_commit_the_wheel_was_built_from(project, tmp_path):
    whl, _ = _wheel(project, tmp_path / "dist")
    site = tmp_path / "site"
    with zipfile.ZipFile(whl) as zf:
        zf.extractall(site)
    assert not (site / "genomelens_tree" / ".git").exists()
    stamp = _load(site / "genomelens_tree" / "core" / "build_stamp.py", "installed_stamp_under_test")
    head = _git(project, "rev-parse", "--short", "HEAD").strip()
    dirty = bool(_git(project, "status", "--porcelain").strip())
    assert stamp.code_commit() == (head, dirty)


def test_the_build_leaves_the_tree_exactly_as_it_was(project, tmp_path):
    before = _git(project, "status", "--porcelain", "--ignored")
    _wheel(project, tmp_path / "dist")
    backend = _load(project / "build_backend" / "genomelens_build.py", "backend_sdist_status")
    backend.build_sdist(str(tmp_path / "dist"))
    assert _git(project, "status", "--porcelain", "--ignored") == before


def test_a_source_archive_rebuilds_the_same_wheel_without_git(project, tmp_path):
    first, backend = _wheel(project, tmp_path / "from-checkout")
    sdist = tmp_path / "sdist"
    sdist.mkdir()
    archive = sdist / backend.build_sdist(str(sdist))
    with tarfile.open(archive) as tf:
        members = tf.getnames()
        tf.extractall(tmp_path / "unpacked", filter="data")
    top = tmp_path / "unpacked" / members[0].split("/")[0]
    assert not (top / ".git").exists() and not any("ignored.tsv" in m or "untracked.py" in m for m in members)
    again, _ = _wheel(top, tmp_path / "from-sdist", "backend_from_sdist")
    assert again.name == first.name and _names(again) == _names(first)
    with zipfile.ZipFile(first) as a, zipfile.ZipFile(again) as b:
        build_a = json.loads(a.read("genomelens_tree/core/build_info.json"))
        build_b = json.loads(b.read("genomelens_tree/core/build_info.json"))
        assert {k: build_a[k] for k in ("commit", "commit_full", "dirty", "version")} == {
            k: build_b[k] for k in ("commit", "commit_full", "dirty", "version")}
        assert a.read("genomelens_tree/data/table.tsv") == b.read("genomelens_tree/data/table.tsv")


def test_a_tracked_symbolic_link_is_refused(project, tmp_path):
    (project / "core" / "link.py").symlink_to(project / "mini_cli.py")
    _git(project, "add", "core/link.py")
    _git(project, "commit", "-qm", "link")
    backend = _load(project / "build_backend" / "genomelens_build.py", "backend_link")
    with pytest.raises(backend.BuildError, match="symbolic links"):
        backend.build_wheel(str(tmp_path))


# ── the real tree ─────────────────────────────────────────────────────────────────────────────────────────────────────────

def test_the_real_tree_packages_what_the_code_reads_and_nothing_private():
    from tools.dev import privacy_guard
    backend = _load(BACKEND, "real_backend_under_test")
    files = backend.packaged_files()
    tops = {f.split("/")[0] for f in files}
    assert {"analyze.py", "cli.py", "genomelens.py", "setup.py", "core", "econ", "pipeline", "report", "tools", "data",
            "cpic_data", "validation", "docs", "data_manifests", "examples"} <= tops
    assert not tops & {"tests", "reference", "artifacts", "build_backend", "runs", "scripts", ".github"}
    assert "core/paths.py" in files and "core/build_info.json" not in files
    done = subprocess.run(["git", "check-ignore", "--stdin"], cwd=ROOT, input="\n".join(files), capture_output=True,
                          text=True)
    assert done.stdout.strip() == ""                                    # nothing git ignores
    assert not privacy_guard.check(files)                               # nothing the privacy guard refuses
    import tomllib
    text = (ROOT / "pyproject.toml").read_text()
    system = tomllib.loads(text)["build-system"]
    assert "pgs_scores" not in text
    assert system == {"requires": [], "build-backend": "genomelens_build", "backend-path": ["build_backend"]}


# ── the share profile ─────────────────────────────────────────────────────────────────────────────────────────────────────

_SHARE_PYPROJECT = _PYPROJECT.replace('include = ["mini_cli.py", "setup.py", "core", "data", "README.md"]',
                                      'include = ["mini_cli.py", "setup.py", "core", "data", "docs", "README.md"]\nshare-exclude = ["docs/research/"]')


def _project_with_docs(project: Path) -> Path:
    (project / "pyproject.toml").write_text(_SHARE_PYPROJECT)
    (project / "docs" / "research").mkdir(parents=True)
    (project / "docs" / "GUIDE.md").write_text("# guide\n")
    (project / "docs" / "research" / "notes.md").write_text("research notes\n")
    _git(project, "add", "-A")
    _git(project, "commit", "-qm", "docs")
    return project


def test_the_share_profile_leaves_out_the_listed_paths_names_itself_and_changes_nothing_else(project, tmp_path, monkeypatch):
    _project_with_docs(project)
    monkeypatch.delenv("GENOMELENS_BUILD_PROFILE", raising=False)
    full, _ = _wheel(project, tmp_path / "full", "backend_full")
    monkeypatch.setenv("GENOMELENS_BUILD_PROFILE", "share")
    share, _ = _wheel(project, tmp_path / "share", "backend_share")
    kept = {n for n in _names(full) if n.startswith("genomelens_tree/")}
    shared = {n for n in _names(share) if n.startswith("genomelens_tree/")}
    assert "genomelens_tree/docs/research/notes.md" in kept and "genomelens_tree/docs/GUIDE.md" in kept
    assert shared == kept - {"genomelens_tree/docs/research/notes.md"}                       # exactly the listed path, nothing else
    with zipfile.ZipFile(full) as a, zipfile.ZipFile(share) as b:
        full_info = json.loads(a.read("genomelens_tree/core/build_info.json"))
        share_info = json.loads(b.read("genomelens_tree/core/build_info.json"))
    assert "profile" not in full_info and share_info["profile"] == "share"                   # a full build's record is as it was
    assert {k: v for k, v in share_info.items() if k not in ("profile", "built_at")} == {k: v for k, v in full_info.items() if k != "built_at"}
    assert share.name == full.name                                                          # the version names the commit, not the profile


def test_an_unknown_profile_and_a_share_profile_with_nothing_to_leave_out_are_refused(project, tmp_path, monkeypatch):
    backend = _load(project / "build_backend" / "genomelens_build.py", "backend_profiles")
    monkeypatch.setenv("GENOMELENS_BUILD_PROFILE", "other")
    with pytest.raises(backend.BuildError, match="profiles are full, share"):
        backend.packaged_files()
    monkeypatch.setenv("GENOMELENS_BUILD_PROFILE", "share")
    with pytest.raises(backend.BuildError, match="share-exclude"):                           # the throwaway project names nothing to leave out
        backend.packaged_files()
    monkeypatch.setenv("GENOMELENS_BUILD_PROFILE", "full")
    assert "core/build_stamp.py" in backend.packaged_files()                                 # `full` is the default, named or not


def test_on_the_real_tree_the_share_profile_leaves_out_only_the_listed_paths_and_nothing_the_kept_code_imports(monkeypatch):
    import ast
    import tomllib
    backend = _load(BACKEND, "real_backend_share_under_test")
    monkeypatch.delenv("GENOMELENS_BUILD_PROFILE", raising=False)
    full = backend.packaged_files()
    monkeypatch.setenv("GENOMELENS_BUILD_PROFILE", "share")
    share = backend.packaged_files()
    leave_out = tuple(tomllib.loads((ROOT / "pyproject.toml").read_text())["tool"]["genomelens"]["build"]["share-exclude"])
    assert set(share) <= set(full) and set(full) - set(share) == {f for f in full if f.startswith(leave_out)}
    assert all(any(f.startswith(prefix) for f in full) for prefix in leave_out)              # no entry names nothing: a stale entry fails here
    assert len(set(full) - set(share)) > 100                                                 # and the list does something
    # a Python file that is kept never imports a module that is left out (the program reads none of what the share profile drops)
    left_modules = tuple(prefix.removesuffix(".py").rstrip("/").replace("/", ".") for prefix in leave_out if prefix.startswith("tools/"))
    assert left_modules, "the share profile leaves out a tools folder, so the import check has something to look for"
    hits = []
    for f in share:
        if not f.endswith(".py"):
            continue
        tree = ast.parse((ROOT / f).read_text(encoding="utf-8"), filename=f)
        for node in ast.walk(tree):
            names: list[str] = []
            if isinstance(node, ast.Import):
                names = [a.name for a in node.names]
            elif isinstance(node, ast.ImportFrom):
                names = [node.module or ""] + [f"{node.module or ''}.{a.name}" for a in node.names]
            elif isinstance(node, ast.Call) and getattr(node.func, "attr", getattr(node.func, "id", "")) == "import_module" and node.args \
                    and isinstance(node.args[0], ast.Constant) and isinstance(node.args[0].value, str):
                names = [node.args[0].value]
            hits += [(f, n) for n in names if any(n == m or n.startswith(m + ".") for m in left_modules)]
    assert not hits, f"kept files import modules the share profile leaves out: {hits[:5]}"


# ── an installed copy's home ──────────────────────────────────────────────────────────────────────────────────────────────

def test_an_installed_copy_refuses_to_run_without_a_home_and_a_checkout_never_does(tmp_path, monkeypatch):
    core = tmp_path / "site" / "genomelens_tree" / "core"
    core.mkdir(parents=True)
    shutil.copy(ROOT / "core" / "paths.py", core / "paths.py")
    installed = _load(core / "paths.py", "installed_paths_under_test")
    monkeypatch.delenv("GENOMELENS_HOME", raising=False)
    assert not installed.is_installed_copy()                            # no build record yet: an unpacked tree
    installed.require_home()
    (core / "build_info.json").write_text(json.dumps({"commit": "abc1234", "dirty": False}))
    assert installed.is_installed_copy()
    with pytest.raises(SystemExit) as stopped:
        installed.require_home()
    assert "GENOMELENS_HOME" in str(stopped.value) and "Desktop" in str(stopped.value)
    monkeypatch.setenv("GENOMELENS_HOME", str(tmp_path / "home"))
    installed.require_home()
    monkeypatch.delenv("GENOMELENS_HOME")
    from core import paths
    assert not paths.is_installed_copy()                                # the checkout this suite runs in
    paths.require_home()


def test_the_emission_audit_sees_both_archive_writes_and_nothing_else_in_the_backend():
    from core import artifact_emission as ae
    sites = ae.discover_write_sites(ROOT)
    rel = "build_backend/genomelens_build.py"
    assert [s for s in sites["bypasses"] if s["file"] == rel] == []
    excluded = sorted((s["func"], s["call"]) for s in sites["excluded"] if s["file"] == rel)
    assert excluded == [("build_sdist", "open"), ("build_wheel", "open")]
    assert all(s["reason"].startswith("build-time only") for s in sites["excluded"] if s["file"] == rel)
