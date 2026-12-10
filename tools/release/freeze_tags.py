#!/usr/bin/env python3
# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The two freeze tags as a shell script that is WRITTEN and NEVER RUN by this tool (freeze rehearsal kit, 2026-11-26; the procedure is `docs/routes/SNAPSHOTS.md`).

Layer: outside the product (developer tooling). The only `git` it runs is read-only (`rev-parse`, to turn the commit you name into its full hash).

    python -m tools.release.freeze_tags --commit REV --remote NAME [--snapshot-date 2027-01-02] [--release v2.0] [--repo REPO] > make_tags.sh

The script it prints (read it, then run it yourself on the day):
  1. refuses unless the commit exists, the remote's address contains "private", and neither tag exists yet;
  2. makes the two annotated tags on the commit's FULL hash: `snapshot-<date>` and the release tag;
  3. pushes each by its own full refspec, `refs/tags/X:refs/tags/X`, with `--no-follow-tags`, and never with `--tags` or `--force`: a tag the script names is the only
     thing that leaves the machine, and a stray local tag cannot ride along;
  4. prints what the remote now holds, for the record.

The remote is required and has no default, so a script cannot be written for a remote by accident. Nothing here pushes a branch.
"""
from __future__ import annotations

import argparse
import re
import shlex
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
TAG_NAME = re.compile(r"^[A-Za-z0-9][A-Za-z0-9._-]*$")
DATE = re.compile(r"^\d{4}-\d{2}-\d{2}$")
REMOTE_NAME = re.compile(r"^[A-Za-z0-9][A-Za-z0-9._-]*$")


def full_hash(repo: Path, rev: str) -> str:
    done = subprocess.run(["git", "-C", str(repo), "rev-parse", "--verify", "--quiet", f"{rev}^{{commit}}"], capture_output=True, text=True)
    if done.returncode != 0 or not done.stdout.strip():
        raise ValueError(f"{rev} is not a commit of {repo}")
    return done.stdout.strip()


def script(commit: str, remote: str, snapshot_date: str, release: str) -> str:
    """The shell script for these tags (pure text; nothing is run)."""
    if not re.fullmatch(r"[0-9a-f]{40}", commit):
        raise ValueError("the commit must be a full 40-character hash")
    if not REMOTE_NAME.match(remote):
        raise ValueError(f"{remote!r} is not a plain remote name")
    if not DATE.match(snapshot_date):
        raise ValueError(f"{snapshot_date!r} is not a date like 2027-01-02")
    snapshot = f"snapshot-{snapshot_date}"
    if not TAG_NAME.match(release) or snapshot == release:
        raise ValueError(f"{release!r} is not a usable tag name")
    tags = (snapshot, release)
    lines = [
        "#!/bin/sh",
        "# Written by tools/release/freeze_tags.py. The tool did NOT run it: read it, then run it yourself, on the day, from a clean checkout of the repository.",
        "set -eu",
        f"COMMIT={commit}",
        f"REMOTE={shlex.quote(remote)}",
        "",
        "# 1. the commit exists, the remote is the private repository, and neither tag exists yet",
        'git cat-file -e "$COMMIT^{commit}"',
        'case "$(git remote get-url --push "$REMOTE")" in *private*) ;; *) echo "refusing: $REMOTE does not look like the private repository" >&2; exit 2 ;; esac',
    ]
    for tag in tags:
        lines.append(f'if git rev-parse -q --verify "refs/tags/{tag}" > /dev/null; then echo "refusing: the tag {tag} exists already" >&2; exit 2; fi')
    lines += ["", "# 2. the two annotated tags, on the full hash"]
    lines.append(f'git tag -a {snapshot} "$COMMIT" -m "Snapshot of main on {snapshot_date}"')
    lines.append(f'git tag -a {release} "$COMMIT" -m "GenomeLens {release}"')
    lines += ["", "# 3. each pushed by its own full refspec: no option that pushes every tag, and no force"]
    for tag in tags:
        lines.append(f'git push --no-follow-tags "$REMOTE" refs/tags/{tag}:refs/tags/{tag}')
    lines += ["", "# 4. what the tags point to, here and on the remote (keep this output with the snapshot's SHA256SUMS)"]
    for tag in tags:
        lines.append(f"git rev-parse '{tag}^{{commit}}'")
    lines.append('git ls-remote "$REMOTE" ' + " ".join(f"refs/tags/{t}" for t in tags))
    return "\n".join(lines) + "\n"


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--commit", required=True, help="the commit to tag (resolved here to its full hash)")
    ap.add_argument("--remote", required=True, help="the name of the PRIVATE remote; there is no default")
    ap.add_argument("--snapshot-date", default="2027-01-02")
    ap.add_argument("--release", default="v2.0")
    ap.add_argument("--repo", type=Path, default=ROOT)
    args = ap.parse_args(argv)
    try:
        sys.stdout.write(script(full_hash(args.repo, args.commit), args.remote, args.snapshot_date, args.release))
    except ValueError as e:
        print(f"refused: {e}", file=sys.stderr)
        return 2
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
