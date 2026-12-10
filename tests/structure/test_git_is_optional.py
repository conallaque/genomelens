# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Product code that runs `git` copes with git being absent (E-207, found by the Linux proof on 2026-11-26).

The proof ran the app in a Debian container with no git on it, and the server died at start on `FileNotFoundError: 'git'`: `serve/runs.py` asked git whether the runs folder was inside a repository before it decided anything. Every machine
the code had run on had git, so nothing could show it. An installed copy has no repository of its own, so the program cannot assume git: each place in the product that runs it must treat a missing git as an answer ("no repository",
"unknown") and not as a crash.

The check reads the product's source (`core`, `serve`, `pipeline`, `report`, `risk`, `econ`, `pgx`, `wellness`, `interpret`, `ancestry` and the entry points; not `tools/`, which is developer tooling and may need git): every call that
starts a program named "git" must sit inside a `try` whose handler catches `OSError` (a missing program is a `FileNotFoundError`, an `OSError`; `subprocess.SubprocessError` alone does not catch it). `unguarded()` returns what is wrong, so the
check can be run on source written to break it.
"""
from __future__ import annotations

import ast
import subprocess
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
PRODUCT = ("core/", "serve/", "pipeline/", "report/", "risk/", "econ/", "pgx/", "wellness/", "interpret/", "ancestry/",
           "cli.py", "analyze.py", "genomelens.py", "setup.py")
RUNNERS = {"run", "check_output", "check_call", "call", "Popen"}
CATCHES_A_MISSING_PROGRAM = {"OSError", "FileNotFoundError", "IOError", "Exception", "BaseException"}


def _handler_names(handler: ast.ExceptHandler) -> set[str]:
    if handler.type is None:                                                       # a bare `except:` catches everything
        return {"BaseException"}
    members = handler.type.elts if isinstance(handler.type, ast.Tuple) else [handler.type]
    return {m.id if isinstance(m, ast.Name) else m.attr for m in members if isinstance(m, ast.Name | ast.Attribute)}


def _starts_git(call: ast.Call) -> bool:
    func = call.func
    name = func.attr if isinstance(func, ast.Attribute) else getattr(func, "id", "")
    if name not in RUNNERS or not call.args:
        return False
    first = call.args[0]
    return isinstance(first, ast.List | ast.Tuple) and bool(first.elts) and isinstance(first.elts[0], ast.Constant) and first.elts[0].value == "git"


def unguarded(source: str, where: str = "<source>") -> list[str]:
    """The calls in `source` that start git outside a `try` whose handler catches a missing program."""
    tree = ast.parse(source)
    for parent in ast.walk(tree):
        for child in ast.iter_child_nodes(parent):
            child._parent = parent                                                  # type: ignore[attr-defined]
    found = []
    for node in ast.walk(tree):
        if not (isinstance(node, ast.Call) and _starts_git(node)):
            continue
        cursor, safe = node, False
        while hasattr(cursor, "_parent"):
            parent = cursor._parent
            if isinstance(parent, ast.Try) and cursor in parent.body and any(_handler_names(h) & CATCHES_A_MISSING_PROGRAM for h in parent.handlers):
                safe = True
                break
            cursor = parent
        if not safe:
            found.append(f"{where}:{node.lineno}: runs git outside a try that catches OSError, so a machine without git stops here")
    return found


def _product_files() -> list[str]:
    out = subprocess.run(["git", "ls-files", "-z", "--", "*.py"], cwd=ROOT, capture_output=True, check=True).stdout
    return sorted(n for n in out.decode().split("\0") if n and n.startswith(PRODUCT))


def test_every_place_the_product_runs_git_copes_with_git_being_absent():
    problems = [p for rel in _product_files() for p in unguarded((ROOT / rel).read_text(encoding="utf-8"), rel)]
    assert not problems, "\n".join(problems)


def test_the_check_notices_a_git_call_that_a_missing_git_would_crash():
    bare = "import subprocess\ndef f(p):\n    return subprocess.run(['git', '-C', p, 'rev-parse'], capture_output=True)\n"
    assert unguarded(bare), "an unguarded call must be found"
    subprocess_error_only = ("import subprocess\ndef f(p):\n    try:\n        return subprocess.run(['git', 'status'], capture_output=True)\n"
                             "    except subprocess.SubprocessError:\n        return None\n")
    assert unguarded(subprocess_error_only), "SubprocessError does not catch a missing program: it must be found"
    in_the_handler = ("import subprocess\ndef f(p):\n    try:\n        pass\n    except OSError:\n        return subprocess.run(['git', 'status'])\n")
    assert unguarded(in_the_handler), "a call in the handler is not covered by it"
    guarded = ("import subprocess\ndef f(p):\n    try:\n        return subprocess.run(('git', 'status'), capture_output=True)\n"
               "    except (OSError, subprocess.SubprocessError):\n        return None\n")
    assert not unguarded(guarded)
    assert not unguarded("import subprocess\ndef f():\n    return subprocess.run(['ls'])\n")                          # another program is not this check's business


def test_the_check_would_have_found_the_server_that_needed_git():
    """The old `serve/runs.py::_ignored_by_git`, as it was on main at batch 2 (before E-207 was fixed)."""
    old = ('import subprocess\nfrom pathlib import Path\n\ndef _ignored_by_git(path: Path) -> bool:\n'
           '    probe_dir = next((p for p in (path, *path.parents) if p.is_dir()), Path("/"))\n'
           '    top = subprocess.run(["git", "-C", str(probe_dir), "rev-parse", "--show-toplevel"],\n'
           '                         capture_output=True, text=True, timeout=20)\n'
           '    if top.returncode != 0:\n        return True\n'
           '    done = subprocess.run(["git", "-C", top.stdout.strip(), "check-ignore", "-q", str(path)],\n'
           '                          capture_output=True, timeout=20)\n    return done.returncode == 0\n')
    assert len(unguarded(old, "serve/runs.py")) == 2
