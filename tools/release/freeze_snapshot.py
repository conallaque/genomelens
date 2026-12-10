#!/usr/bin/env python3
# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The dated snapshot of the committed tree: made, and checked by unpacking it (freeze rehearsal kit, 2026-11-26; the procedure is `docs/routes/SNAPSHOTS.md`).

Layer: outside the product (developer tooling). It runs `git` (read-only) and writes only into one new folder.

    python -m tools.release.freeze_snapshot make   --commit REV --out NEWDIR [--repo REPO] [--name genomelens]
    python -m tools.release.freeze_snapshot verify --dir DIR [--repo REPO]

`make` archives the tree of one commit (`git archive`, so tracked files only: nothing untracked, ignored or personal can enter it), writes beside the archive the commit
(`commit.txt`), the tree listing (`tree.txt`, `git ls-tree -r -l`), a manifest and a `SHA256SUMS` file that `shasum -a 256 -c` reads, and then runs `verify` on what it wrote.

`verify` needs only the folder (give `--repo` to check it against the repository too). It reads the archive and checks, and fails on any of them:
  1. every file of `SHA256SUMS` hashes as it says (the archive, the commit, the tree listing and the manifest);
  2. the archive's own header names the commit that `commit.txt` names, and every member sits under the one folder the manifest names, with no absolute path, no `..`, and
     only files, folders and symbolic links;
  3. the archive UNPACKS (into a temporary folder that is removed): every entry of the tree listing is there with the same mode, the same git blob hash (recomputed from the
     unpacked bytes, which is what `git hash-object` gives), and, for a link, the same target; and the unpacked files are exactly the listing's files, no more and no fewer
     (a file that is in the archive and not in the tree is a path outside the repository's tracked files; two tracked paths that differ only in letter case collide when unpacked
     on a case-insensitive disk, and show here as a missing file);
  4. the repository's privacy guard (`tools/dev/privacy_guard.py`) refuses none of the paths;
  5. with `--repo`: the listing equals `git ls-tree -r -l` of the commit now, and the commit is the one `commit.txt` names.

Nothing is pushed, tagged or sent. `make` refuses an output folder inside the repository, one that is not empty, and one in a cloud-synced folder (Desktop, Documents, iCloud Drive),
and refuses a commit whose `.gitattributes` has `export-ignore` or `export-subst`, because those make an archive differ from its tree.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import subprocess
import sys
import tarfile
import tempfile
import time
from dataclasses import dataclass
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from tools.dev import privacy_guard  # noqa: E402

SYMLINK, REGULAR, EXECUTABLE, SUBMODULE = "120000", "100644", "100755", "160000"
SUMS_FILES = ("{archive}", "commit.txt", "tree.txt", "MANIFEST.json")


class SnapshotError(Exception):
    """Something that stops the snapshot: the message says what."""


@dataclass(frozen=True)
class Entry:
    mode: str
    blob: str
    size: int
    path: str


def git(repo: Path, *args: str, check: bool = True) -> subprocess.CompletedProcess:
    done = subprocess.run(["git", "-c", "core.quotePath=false", "-C", str(repo), *args], capture_output=True)
    if check and done.returncode != 0:
        raise SnapshotError(f"git {' '.join(args)} failed: {done.stderr.decode(errors='replace').strip()}")
    return done


def resolve(repo: Path, rev: str) -> str:
    """The full hash of a commit, or "" when `rev` names none."""
    return git(repo, "rev-parse", "--verify", "--quiet", f"{rev}^{{commit}}", check=False).stdout.decode().strip()


def listing(repo: Path, commit: str) -> list[Entry]:
    """`git ls-tree -r -l --full-tree -z`: every tracked file of the commit with its mode, blob hash and size."""
    out = git(repo, "ls-tree", "-r", "-l", "--full-tree", "-z", commit).stdout.decode("utf-8", errors="surrogateescape")
    entries = []
    for record in filter(None, out.split("\0")):
        meta, path = record.split("\t", 1)
        mode, kind, blob, size = meta.split()
        entries.append(Entry(mode, blob, 0 if size == "-" else int(size), path))
    return entries


def parse_tree_txt(text: str) -> list[Entry]:
    """The human-readable `tree.txt` (`git ls-tree -r -l`, one line per file) back into entries."""
    entries = []
    for line in text.splitlines():
        if not line.strip():
            continue
        meta, path = line.split("\t", 1)
        mode, kind, blob, size = meta.split()
        entries.append(Entry(mode, blob, 0 if size == "-" else int(size), path))
    return entries


def tree_txt(repo: Path, commit: str) -> str:
    return git(repo, "ls-tree", "-r", "-l", "--full-tree", commit).stdout.decode("utf-8", errors="surrogateescape")


def blob_hash(data: bytes) -> str:
    """The hash git gives a file's content: SHA-1 of `blob <size>`, a NUL and the bytes."""
    return hashlib.sha1(b"blob %d\0" % len(data) + data).hexdigest()


def sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            digest.update(chunk)
    return digest.hexdigest()


def cloud_synced(path: Path) -> bool:
    try:
        from core.artifact_emission import is_cloud_synced
        return bool(is_cloud_synced(path))
    except Exception:                                                     # the product helper is a convenience; the fallback is the same idea
        text = str(path.expanduser().resolve())
        return any(part in text for part in ("/Desktop", "/Documents", "Mobile Documents", "iCloud"))


def check_out_dir(out: Path, repo: Path) -> Path:
    out = out.expanduser().resolve()
    top = Path(git(repo, "rev-parse", "--show-toplevel").stdout.decode().strip()).resolve()
    if out == top or top in out.parents:
        raise SnapshotError(f"{out} is inside the repository: a snapshot is kept outside it")
    if cloud_synced(out):
        raise SnapshotError(f"{out} is in a cloud-synced folder (Desktop, Documents, iCloud Drive): choose another")
    if out.exists() and (not out.is_dir() or any(out.iterdir())):
        raise SnapshotError(f"{out} exists and is not an empty folder: a snapshot goes into a new one")
    return out


def refuse_export_attributes(repo: Path, commit: str) -> None:
    found = git(repo, "grep", "-l", "-E", r"export-(ignore|subst)", commit, "--", "*.gitattributes", ".gitattributes", check=False).stdout.decode().split()
    if found:
        raise SnapshotError("the commit's .gitattributes uses export-ignore or export-subst, so an archive would differ from the tree: " + ", ".join(found))


def make(repo: Path, rev: str, out: Path, name: str = "genomelens") -> dict:
    repo = repo.resolve()
    commit = resolve(repo, rev)
    if not commit:
        raise SnapshotError(f"{rev} is not a commit of {repo}")
    out = check_out_dir(out, repo)
    refuse_export_attributes(repo, commit)
    short = commit[:8]
    prefix = f"{name}-{short}"
    archive_name = f"{prefix}.tar.gz"
    out.mkdir(parents=True)
    git(repo, "archive", "--format=tar.gz", f"--prefix={prefix}/", "-o", str(out / archive_name), commit)
    (out / "commit.txt").write_text(commit + "\n", encoding="utf-8")
    text = tree_txt(repo, commit)
    (out / "tree.txt").write_text(text, encoding="utf-8", errors="surrogateescape")
    entries = parse_tree_txt(text)
    manifest = {"name": name, "commit": commit, "tree": git(repo, "rev-parse", f"{commit}^{{tree}}").stdout.decode().strip(),
                "committed_at": git(repo, "show", "-s", "--format=%cI", commit).stdout.decode().strip(),
                "prefix": prefix, "archive": archive_name, "files": len(entries), "bytes": sum(e.size for e in entries),
                "made_at": time.strftime("%Y-%m-%dT%H:%M:%S%z"), "tool": "tools/release/freeze_snapshot.py",
                "working_tree_clean": not git(repo, "status", "--porcelain").stdout.strip()}
    (out / "MANIFEST.json").write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8")
    names = [n.format(archive=archive_name) for n in SUMS_FILES]
    (out / "SHA256SUMS").write_text("".join(f"{sha256_file(out / n)}  {n}\n" for n in names), encoding="utf-8")
    problems = verify(out, repo)
    if problems:
        raise SnapshotError("the snapshot just written does not verify:\n  " + "\n  ".join(problems))
    return manifest


def _read_sums(folder: Path) -> dict[str, str]:
    sums = {}
    for line in (folder / "SHA256SUMS").read_text(encoding="utf-8").splitlines():
        digest, _, name = line.partition("  ")
        if digest and name:
            sums[name] = digest
    return sums


def check_archive(tf: tarfile.TarFile, prefix: str, commit: str, expected: list[Entry]) -> list[str]:
    """Steps 2 and 3 of `verify`: the archive's header and members, then the unpacked files against the tree listing."""
    problems: list[str] = []
    header = tf.pax_headers.get("comment", "")
    if header != commit:
        problems.append(f"the archive's header names commit {header or '(none)'}, commit.txt names {commit}")
    for m in tf.getmembers():
        if m.name.startswith("/") or ".." in Path(m.name).parts or not (m.name == prefix or m.name.startswith(prefix + "/")):
            problems.append(f"a member sits outside {prefix}/: {m.name}")
        elif not (m.isfile() or m.isdir() or m.issym()):
            problems.append(f"a member that is not a file, folder or link: {m.name}")
    if problems:
        return problems
    with tempfile.TemporaryDirectory(prefix="freeze-verify-") as tmp:
        tmp_path = Path(tmp)
        tf.extractall(tmp_path, filter="data")
        root = tmp_path / prefix
        found: dict[str, Entry] = {}
        for p in sorted(root.rglob("*"), key=lambda q: q.as_posix()):
            rel = p.relative_to(root).as_posix()
            if p.is_symlink():
                found[rel] = Entry(SYMLINK, blob_hash(str(p.readlink()).encode()), 0, rel)
            elif p.is_file():
                data = p.read_bytes()
                found[rel] = Entry(EXECUTABLE if p.stat().st_mode & 0o100 else REGULAR, blob_hash(data), len(data), rel)
        want = {e.path: e for e in expected}
        for path in sorted(want.keys() - found.keys()):
            problems.append(f"in the tree and not in the unpacked archive: {path}")
        for path in sorted(found.keys() - want.keys()):
            problems.append(f"in the unpacked archive and not in the tree (a path outside the tracked files): {path}")
        for path in sorted(want.keys() & found.keys()):
            a, b = want[path], found[path]
            if a.blob != b.blob:
                problems.append(f"content differs from the tree: {path}")
            elif a.mode != b.mode and SUBMODULE not in (a.mode, b.mode):
                problems.append(f"mode differs from the tree ({a.mode} in the tree, {b.mode} unpacked): {path}")
    return problems


def verify(folder: Path, repo: Path | None = None) -> list[str]:
    """Everything wrong with the snapshot in `folder` (empty when it is what it says it is)."""
    folder = folder.expanduser().resolve()
    problems: list[str] = []
    try:
        manifest = json.loads((folder / "MANIFEST.json").read_text(encoding="utf-8"))
        archive = folder / manifest["archive"]
        prefix = manifest["prefix"]
        commit = (folder / "commit.txt").read_text(encoding="utf-8").strip()
        expected = parse_tree_txt((folder / "tree.txt").read_text(encoding="utf-8", errors="surrogateescape"))
    except (OSError, ValueError, KeyError) as e:
        return [f"the folder is not a snapshot (missing or unreadable file: {e})"]

    # 1. the hashes the SHA256SUMS file states
    try:
        sums = _read_sums(folder)
    except OSError as e:
        return [f"SHA256SUMS cannot be read: {e}"]
    for n in (m.format(archive=manifest["archive"]) for m in SUMS_FILES):
        if n not in sums:
            problems.append(f"SHA256SUMS does not list {n}")
        elif not (folder / n).is_file():
            problems.append(f"{n} is missing")
        elif sha256_file(folder / n) != sums[n]:
            problems.append(f"{n} does not hash as SHA256SUMS says")
    if problems:
        return problems

    # 2 and 3. the archive's own account of itself, and the unpacked files against the tree
    try:
        with tarfile.open(archive, "r:gz") as tf:
            problems = check_archive(tf, prefix, commit, expected)
    except (OSError, EOFError, tarfile.TarError) as e:
        return [f"the archive does not open or does not unpack: {e}"]

    # 4. the privacy guard's path rules
    for path, why in privacy_guard.check([e.path for e in expected]):
        problems.append(f"the privacy guard refuses {path}: {why}")

    # 5. the repository, when given
    if repo is not None:
        repo = repo.resolve()
        now = resolve(repo, commit)
        if now != commit:
            problems.append(f"the repository does not have commit {commit}")
        else:
            fresh = tree_txt(repo, commit)
            if fresh != (folder / "tree.txt").read_text(encoding="utf-8", errors="surrogateescape"):
                problems.append("tree.txt is not `git ls-tree -r -l` of that commit")
    return problems


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    sub = ap.add_subparsers(dest="command", required=True)
    mk = sub.add_parser("make", help="archive the tree of one commit into a new folder, write its hashes and verify it")
    mk.add_argument("--commit", required=True, help="the commit (a hash, a tag or a branch name); it is resolved to the full hash")
    mk.add_argument("--out", required=True, type=Path, help="a NEW folder outside the repository and outside any synced folder")
    mk.add_argument("--repo", type=Path, default=ROOT)
    mk.add_argument("--name", default="genomelens")
    vf = sub.add_parser("verify", help="unpack a snapshot, hash it and compare it with its tree listing")
    vf.add_argument("--dir", required=True, type=Path)
    vf.add_argument("--repo", type=Path, default=None, help="also compare with this repository")
    args = ap.parse_args(argv)
    try:
        if args.command == "make":
            manifest = make(args.repo, args.commit, args.out, args.name)
            print(f"snapshot of {manifest['commit']} ({manifest['files']} files, {manifest['bytes']:,} bytes) in {args.out.expanduser().resolve()}: verified")
            return 0
        problems = verify(args.dir, args.repo)
    except SnapshotError as e:
        print(f"refused: {e}", file=sys.stderr)
        return 2
    if problems:
        print("DOES NOT VERIFY:\n  " + "\n  ".join(problems), file=sys.stderr)
        return 1
    print(f"verified: {args.dir.expanduser().resolve()}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
