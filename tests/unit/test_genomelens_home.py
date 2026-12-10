# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Where a run's data lives, and the code's provenance without git (2026-11-22): `core/paths.py`, `core/personal_run.py`,
`core/build_stamp.py`.

What is pinned here:

- `GENOMELENS_HOME` unset (or blank) leaves every path where it was: the checkout's `reference/`, `private_runs/` and
  `failed_categories.json`, and the same resolved run root as before;
- set, those move under it, and `GENOMELENS_PRIVATE_RUN_DIR` still wins for the run folders;
- a checkout states git's commit, as before, even with a stray build record beside the code; an installed copy (no `.git`)
  states the commit it was built from, and with no record, "unknown" rather than a guess.

Synthetic paths only; the subprocesses import the modules fresh, so the variable is read as a real process reads it.
"""
from __future__ import annotations

import importlib.util
import json
import os
import re
import shutil
import subprocess
import sys
from pathlib import Path

from core import build_stamp, paths

ROOT = Path(__file__).resolve().parents[2]


def _fresh(code: str, **env: str) -> str:
    """Run `code` in a fresh interpreter from the checkout, with `env` added (and the home variables otherwise unset)."""
    base = {k: v for k, v in os.environ.items() if k not in (paths.HOME_ENV, "GENOMELENS_PRIVATE_RUN_DIR")}
    done = subprocess.run([sys.executable, "-c", code], cwd=ROOT, env={**base, **env}, capture_output=True, text=True,
                          check=True)
    return done.stdout.strip()


# ── the home ──────────────────────────────────────────────────────────────────────────────────────────────────────────────

def test_unset_or_blank_the_home_is_the_checkout(monkeypatch):
    monkeypatch.delenv(paths.HOME_ENV, raising=False)
    assert paths.home() == paths.SCRIPT_DIR == ROOT
    assert paths.reference_dir() == ROOT / "reference"
    assert paths.failed_categories_path() == ROOT / "failed_categories.json"
    monkeypatch.setenv(paths.HOME_ENV, "   ")
    assert paths.home() == ROOT


def test_set_the_home_holds_the_reference_data_and_the_failed_categories(monkeypatch, tmp_path):
    monkeypatch.setenv(paths.HOME_ENV, str(tmp_path))
    assert paths.home() == tmp_path
    assert paths.reference_dir() == tmp_path / "reference"
    assert paths.failed_categories_path() == tmp_path / "failed_categories.json"
    monkeypatch.setenv(paths.HOME_ENV, "~/somewhere")
    assert paths.home() == Path.home() / "somewhere"


def test_the_engine_finds_the_home_by_the_same_rule_as_core_paths(monkeypatch, tmp_path):
    """`econ/parameters/reference_versions.py` may not import `core` (A13's boundary), so it repeats `core.paths.home()`'s rule;
    this keeps the two from drifting: unset, blank, set, and a `~` path give the same folder."""
    from econ.parameters import reference_versions as rv
    for value in (None, "", "   ", str(tmp_path), "~/somewhere"):
        if value is None:
            monkeypatch.delenv(paths.HOME_ENV, raising=False)
        else:
            monkeypatch.setenv(paths.HOME_ENV, value)
        assert rv._home().resolve() == paths.home().resolve(), value


def test_the_default_run_root_is_the_same_path_as_before():
    assert _fresh("import core.personal_run as p; print(p.DEFAULT_RUN_ROOT)") == str(ROOT.resolve() / "private_runs")


def test_the_run_root_follows_the_home_and_the_explicit_variable_still_wins(tmp_path):
    code = "import core.personal_run as p; print(p.DEFAULT_RUN_ROOT); print(p.run_root())"
    default, root = _fresh(code, **{paths.HOME_ENV: str(tmp_path)}).splitlines()
    assert default == root == str(tmp_path.resolve() / "private_runs")
    explicit = tmp_path / "elsewhere"
    _, root = _fresh(code, **{paths.HOME_ENV: str(tmp_path), "GENOMELENS_PRIVATE_RUN_DIR": str(explicit)}).splitlines()
    assert root == str(explicit)


_PATHS = ("import core.imputation as i, core.external_callers as e, tools.run.fastq_to_bam as f, setup as s;"
          "print(i.REF_DIR); print(i.CACHE_DIR); print(e.TOOLS_ROOT); print(f.DEFAULT_REF); print(s.REF_DIR)")


def _default_paths(user_home: Path, **extra: str) -> list[str]:
    """The five paths a fresh process prints with no `GENOMELENS_HOME` and no `GENOMELENS_TOOLS_DIR`, and `~` pointing at `user_home`
    (the tools' default depends on the person's own home folder, so the test names one rather than reading the machine's)."""
    env = {k: v for k, v in os.environ.items() if k not in ("GENOMELENS_TOOLS_DIR", paths.HOME_ENV)}
    done = subprocess.run([sys.executable, "-c", _PATHS], cwd=ROOT, capture_output=True, text=True, check=True,
                          env={**env, "HOME": str(user_home), **extra})
    return done.stdout.split("\n")[:5]


def test_every_default_path_is_where_it_was(tmp_path):
    ref, cache, tools, fasta, setup_ref = _default_paths(tmp_path)
    assert ref == str(ROOT / "reference") and cache == str(ROOT / "cache")
    assert fasta == str(ROOT.resolve() / "reference" / "genome" / "GRCh38.fa")
    assert setup_ref == str(ROOT / "reference")
    # the tools: with nothing set, a per-user folder
    assert tools == str(tmp_path / ".genomelens" / "tools")


def test_the_explicit_folder_and_the_home_win_over_the_default(tmp_path):
    assert _default_paths(tmp_path, GENOMELENS_TOOLS_DIR=str(tmp_path / "mine"))[2] == str(tmp_path / "mine")
    assert _default_paths(tmp_path, **{paths.HOME_ENV: str(tmp_path / "data")})[2] == str(tmp_path / "data" / "tools")


def test_set_the_home_holds_the_reference_data_the_cache_and_the_tools(tmp_path):
    env = {k: v for k, v in os.environ.items() if k != "GENOMELENS_TOOLS_DIR"}
    run = lambda **extra: subprocess.run([sys.executable, "-c", _PATHS], cwd=ROOT, capture_output=True, text=True,  # noqa: E731
                                         check=True, env={**env, paths.HOME_ENV: str(tmp_path), **extra}).stdout.split("\n")[:5]
    ref, cache, tools, fasta, setup_ref = run()
    assert ref == setup_ref == str(tmp_path / "reference") and cache == str(tmp_path / "cache")
    assert tools == str(tmp_path / "tools")
    assert fasta == str(tmp_path.resolve() / "reference" / "genome" / "GRCh38.fa")
    assert run(GENOMELENS_TOOLS_DIR=str(tmp_path / "my-tools"))[2] == str(tmp_path / "my-tools")


#: A join of the code's own folder with data that lives under the home (`core/paths.py`).
_JOIN = re.compile(r'(SCRIPT_DIR|ROOT|_REPO|parents\[\d\]|parent\.parent)\s*/\s*'
                   r'"(reference|private_runs|failed_categories\.json|cache)"')

#: The product code: every product package (`tools/dev/doc_counts.py::PRODUCT_PACKAGES`), the local runner, and the
#: entry scripts. The developer tools (`tools/builders/`, `tools/demo/`, ...) read the checkout's `reference/` on purpose.
_PRODUCT = ("core", "risk", "pgx", "wellness", "ancestry", "econ", "report", "interpret", "pipeline", "serve", "tools/run")
_ENTRY = ("analyze.py", "cli.py", "genomelens.py", "setup.py")

#: Lines in other lanes' files that still make that join. Each is a one-line swap in
#: `build-notes/lane-c-C4-cross-lane.patch` (Lanes A, B and D), which the coordinator applies at merge and then empties
#: this set.
_PENDING_IN_OTHER_LANES: set[tuple[str, str]] = set()   # emptied at the merge: the C4 patch is applied (batch 1)


def test_no_product_module_joins_the_checkout_with_the_data_under_the_home():
    """Product code finds `reference/`, `private_runs/`, `cache/` and `failed_categories.json` through `core/paths.py`, so
    `GENOMELENS_HOME` moves all of them. The only exceptions are the other lanes' lines the C4 patch changes."""
    assert _JOIN.search('X = SCRIPT_DIR / "reference" / "clinvar"') and _JOIN.search('Path(__file__).parent.parent / "cache"')
    files = [p for d in _PRODUCT for p in (ROOT / d).rglob("*.py")] + [ROOT / f for f in _ENTRY]
    found = {(str(p.relative_to(ROOT)), line.strip()) for p in files
             for line in p.read_text(encoding="utf-8").splitlines() if _JOIN.search(line)}
    assert found <= _PENDING_IN_OTHER_LANES, sorted(found - _PENDING_IN_OTHER_LANES)   # one may be fixed before the patch


# ── provenance without git ────────────────────────────────────────────────────────────────────────────────────────────────

def _installed_copy(tmp_path: Path, record: dict | None):
    """`core/build_stamp.py` copied into a folder with no `.git` (as in an installed package), with an optional build
    record, imported under its own name."""
    pkg = tmp_path / "site" / "core"
    pkg.mkdir(parents=True)
    shutil.copy(ROOT / "core" / "build_stamp.py", pkg / "build_stamp.py")
    if record is not None:
        (pkg / "build_info.json").write_text(json.dumps(record))
    spec = importlib.util.spec_from_file_location(f"installed_build_stamp_{len(str(tmp_path))}", pkg / "build_stamp.py")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def test_an_installed_copy_states_the_commit_it_was_built_from(tmp_path):
    bs = _installed_copy(tmp_path, {"commit": "abc1234", "dirty": False, "version": "0.0.0"})
    assert not (tmp_path / "site" / ".git").exists()
    assert bs.code_commit() == ("abc1234", False)
    assert bs.build_stamp()["marker"].startswith(f"{bs.MARKER_PREFIX} abc1234")


def test_an_installed_copy_built_from_a_changed_tree_says_so(tmp_path):
    bs = _installed_copy(tmp_path, {"commit": "abc1234", "dirty": True})
    assert bs.code_commit() == ("abc1234", True) and "abc1234+dirty" in bs.build_stamp()["marker"]


def test_an_installed_copy_with_no_record_and_no_repository_says_unknown(tmp_path):
    bs = _installed_copy(tmp_path, None)
    assert bs.code_commit() == ("unknown", False)


def test_a_checkout_asks_git_even_beside_a_stray_build_record(tmp_path, monkeypatch):
    stray = tmp_path / "build_info.json"
    stray.write_text(json.dumps({"commit": "0000000", "dirty": False}))
    monkeypatch.setattr(build_stamp, "BUILD_INFO", str(stray))
    head = subprocess.run(["git", "rev-parse", "--short", "HEAD"], cwd=ROOT, capture_output=True, text=True).stdout.strip()
    assert (ROOT / ".git").exists() and head
    assert build_stamp.code_commit()[0] == head != "0000000"


def test_the_outputs_that_name_the_engine_read_the_build_record_of_an_installed_copy_and_git_in_a_checkout(tmp_path):
    """`installed_build()` (2026-11-23): the whole record of an installed copy, {} in a checkout and in a copy with no
    usable record, so a caller reads it first and keeps its own git code as the fallback, byte for byte."""
    record = {"commit": "abc1234", "commit_full": "abc1234" + "d" * 33, "dirty": False, "version": "1.0+gabc1234"}
    assert _installed_copy(tmp_path / "a", record).installed_build() == record
    assert _installed_copy(tmp_path / "b", None).installed_build() == {}                   # no record
    assert _installed_copy(tmp_path / "c", {"commit": "  ", "dirty": True}).installed_build() == {}   # an unusable one
    assert build_stamp.installed_build() == {} and (ROOT / ".git").exists()                # a checkout asks git itself


def test_a_checkout_ignores_a_stray_record_for_the_engine_identity_too(tmp_path, monkeypatch):
    stray = tmp_path / "build_info.json"
    stray.write_text(json.dumps({"commit": "0000000", "commit_full": "0" * 40, "dirty": False}))
    monkeypatch.setattr(build_stamp, "BUILD_INFO", str(stray))
    assert build_stamp.installed_build() == {}


#: A line that asks git for the commit of the code that is running.
_ASKS_GIT = re.compile(r'rev-parse[^\n]*HEAD')

#: Lines in other lanes' files that ask git for the commit themselves, which in an installed copy reports whatever
#: repository holds the install, or "unknown" (found 2026-11-23 by a clean-venv install: the variant watch of a gVCF run
#: named the enclosing repository's commit as its engine). Each now reads the installed copy's build record first
#: (`build-notes/lane-c-C10-provenance-cross-lane.patch`, applied at the merge, with the variant watch's half already
#: done by the C4 patch) and keeps git only as the checkout's fallback; the lines below are those fallbacks.
_PENDING_GIT_COMMIT: set[tuple[str, str]] = {
    # The three checkout-only fallbacks that stay (batch 1): each reads the build record of an installed copy first
    # (`installed_build()`; `code_commit()` in the variant watch) and asks git only when there is none, as before.
    ("econ/research/case_result.py",
     'commit = (str(built["commit"]) if built else git("rev-parse", "--short", "HEAD")) or "unknown"'),
    ("report/econ_report.py",
     'commit = (str(built.get("commit_full") or built["commit"]) if built else _git("rev-parse", "HEAD")) or "unknown"'),
    ("risk/variant_watch.py",
     'sha = subprocess.run(["git", "-C", str(root), "rev-parse", "--short=12", "HEAD"], capture_output=True, text=True,'),
}


def test_no_product_module_asks_git_for_the_commit_itself_but_the_build_stamp():
    """The outputs that name the engine read `core/build_stamp.py` (`code_commit`, `installed_build`), which asks git in a
    checkout and the build record in an installed copy. The only exceptions are the other lanes' lines the patch changes."""
    assert _ASKS_GIT.search('commit = _git("rev-parse", "HEAD") or "unknown"')
    assert _ASKS_GIT.search('["git", "-C", str(root), "rev-parse", "--short=12", "HEAD"]')
    assert not _ASKS_GIT.search('["git", "-C", d, "rev-parse", "--show-toplevel"]')
    files = [p for d in _PRODUCT for p in (ROOT / d).rglob("*.py")] + [ROOT / f for f in _ENTRY]
    found = {(str(p.relative_to(ROOT)), line.strip()) for p in files if p != ROOT / "core" / "build_stamp.py"
             for line in p.read_text(encoding="utf-8").splitlines() if _ASKS_GIT.search(line)}
    assert found <= _PENDING_GIT_COMMIT, sorted(found - _PENDING_GIT_COMMIT)


def test_the_local_web_page_reports_the_same_commit_as_the_stamp():
    from tools.run import web
    assert web._code_version() == build_stamp.code_commit()[0] == build_stamp.build_stamp()["commit"]
