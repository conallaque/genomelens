# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Build provenance for generated artifacts.

WHY THIS EXISTS. A report or PDF used to carry nothing that said which code
produced it. That makes a stale artifact indistinguishable from a current one by
inspection: a reviewer searching a PDF for figures that "should" have changed
cannot tell whether the fix is missing or the file is old, and neither can the
person who generated it. A passing test suite proves the code is right; it says
nothing about the bytes in a particular file.

So every generated artifact now embeds a marker naming the commit it came from,
whether the working tree was clean at the time, and when it was written. The
marker is a single machine-findable line so it can be grepped out of HTML, out
of extracted PDF text, or read from PDF metadata:

    GENOMELENS-BUILD: <short-sha>[+dirty] <iso-8601>

``+dirty`` matters as much as the hash. An artifact built from a working tree
with uncommitted edits reflects code that exists in no commit, which is exactly
how a report and its git history drift apart without either being wrong.
"""

from __future__ import annotations

import datetime as _dt
import json
import os
import subprocess

MARKER_PREFIX = "GENOMELENS-BUILD:"
# The repository root, one level above this package. `git -C` walks upward
# so pointing at core/ happened to work, but the name would be a lie and
# the next reader would trust it.
_REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))

#: The commit an INSTALLED copy was built from, written into the package when it
#: is built (`pyproject.toml`'s build step) and never present in a checkout. An
#: installed copy has no repository of its own to ask, and `git -C` from inside
#: it would walk up into whatever repository holds the install and report that
#: one's commit. A checkout (a folder with its own `.git`) never reads this
#: file: it asks git, exactly as before.
BUILD_INFO = os.path.join(os.path.dirname(os.path.abspath(__file__)), "build_info.json")


def _git(*args: str) -> str:
    try:
        out = subprocess.run(("git", "-C", _REPO, *args), capture_output=True,
                             text=True, timeout=5)
        return out.stdout.strip() if out.returncode == 0 else ""
    except (OSError, subprocess.SubprocessError, ValueError):
        return ""


def _installed_build() -> dict:
    """The build record an installed copy carries, or {} when there is none."""
    try:
        with open(BUILD_INFO, encoding="utf-8") as fh:
            info = json.load(fh)
    except (OSError, ValueError):
        return {}
    return info if isinstance(info, dict) else {}


def installed_build() -> dict:
    """The build record of an INSTALLED copy (`commit`, `commit_full`, `dirty`, `version`, `built_at`), and {} for a
    checkout (a folder with its own `.git`) or a copy that carries no record. The outputs that name the engine
    (the variant watch's `engine_commit`, the economics report's reproducibility line, a case result's identity) used to ask
    git themselves: in an installed copy that walks up into whatever repository holds the install, or finds none and says
    "unknown". They read this first and fall back to git, so a checkout behaves exactly as before. `commit_full` is absent
    from a record made before 2026-11-23."""
    if os.path.exists(os.path.join(_REPO, ".git")):
        return {}
    info = _installed_build()
    return info if str(info.get("commit") or "").strip() else {}


def code_commit() -> tuple[str, bool]:
    """(short commit, whether the tree had uncommitted changes) of the code that is running.

    A checkout asks git. An installed copy (no `.git` beside the packages) reads
    the commit it was built from, when it carries one; without one it asks git
    as before, and gives "unknown" when git has no answer."""
    built = installed_build()
    if built:
        return str(built["commit"]).strip(), bool(built.get("dirty"))
    return _git("rev-parse", "--short", "HEAD") or "unknown", bool(_git("status", "--porcelain"))


def _public_input() -> bool:
    try:
        from core.input_provenance import current, PUBLIC_BENCHMARK
        return current().kind == PUBLIC_BENCHMARK
    except ImportError:
        return False


def build_stamp() -> dict:
    """Commit, cleanliness and timestamp for the code generating this artifact.

    Degrades to ``commit="unknown"`` outside a git checkout rather than raising:
    an artifact with no provenance is worse than one with partial provenance,
    but it is not worth failing a report over. An installed copy states the
    commit it was built from (`code_commit`).
    """
    sha, dirty = code_commit()
    return {
        "commit": sha,
        "dirty": dirty,
        "generated_at": _dt.datetime.now().astimezone().isoformat(
            timespec="seconds"),
        # a public research genome's pages print the commit only: the local
        # time and UTC offset say nothing about the result (release review,
        # 2026-09-28); the commit is what the stamp is for
        "marker": (f"{MARKER_PREFIX} {sha}{'+dirty' if dirty else ''}"
                   + ("" if _public_input() else
                      " " + _dt.datetime.now().astimezone().isoformat(timespec='seconds'))),
    }


def marker_in(text: str) -> str:
    """The build marker found in an artifact's text, or "" if it carries none."""
    for line in text.splitlines():
        i = line.find(MARKER_PREFIX)
        if i >= 0:
            return line[i:].strip()
    return ""


def commit_of(text: str) -> str:
    """The short commit hash an artifact records, or "" if unmarked."""
    m = marker_in(text)
    if not m:
        return ""
    parts = m.split()
    return parts[1].split("+")[0] if len(parts) > 1 else ""


def is_dirty_build(text: str) -> bool:
    return "+dirty" in marker_in(text)
