# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Where a personal run reads from, and where it is allowed to write.

TWO RULES, both of which this repository previously broke.

INPUT IS EXPLICIT, NEVER DISCOVERED. A previous revision globbed `~/Desktop`,
`~/Desktop/*` and `~` for `*.vcf.gz` and `*.bam`. That is a crawl of a home
directory looking for genome files, and `resolve_input()` cannot do it: it
takes one path, validates it, and has no search branch at all. There is no
"find the latest genome" and no fallback to a default location.

OUTPUT STAYS OUT OF THE REPOSITORY. `interpret/runstore.py` persists per-batch
`interpretations` -- an LLM's reading of a person's genomic findings -- and
`analysis_runs/` was not gitignored. Measured before the fix:
`git check-ignore analysis_runs/run-1/x.json` reported NOT ignored. A personal
run would have left private content stageable.

The input is also never COPIED anywhere. It is read where the operator put it.
A runtime checksum may be written inside the gitignored run directory for
resume and integrity; it is not committed and no tracked manifest gains a
personal identifier.
"""
from __future__ import annotations

import hashlib
import os
import time
import uuid
from dataclasses import dataclass, field
from pathlib import Path

from core.paths import home

ROOT = Path(__file__).resolve().parent.parent

#: Default private output root: `private_runs/` under `GENOMELENS_HOME` (`core/paths.py`), which is this checkout unless
#: set; resolved as it always was, so the default is the same path as before. Gitignored via `private_runs/`.
DEFAULT_RUN_ROOT = home().resolve() / "private_runs"

#: Env override, for an operator who wants outputs off this disk entirely. It wins over `GENOMELENS_HOME`.
RUN_ROOT_ENV = "GENOMELENS_PRIVATE_RUN_DIR"

#: Formats the genome reader understands. Extension is a cheap pre-check,
#: not a parse: §26 forbids opening the genome before privacy passes.
SUPPORTED_GENOME_SUFFIXES = (
    ".vcf", ".vcf.gz", ".vcf.bgz", ".txt", ".txt.gz", ".csv", ".csv.gz",
    ".tsv", ".tsv.gz", ".bam", ".cram",
)

#: Formats whose reader needs a companion index.
NEEDS_INDEX = {".vcf.gz": (".tbi", ".csi"), ".vcf.bgz": (".tbi", ".csi"),
               ".bam": (".bai",), ".cram": (".crai",)}


class InputRejected(RuntimeError):
    """The input path is unusable. Raised before any parse is attempted."""


def _suffix_of(p: Path) -> str:
    """Longest matching known suffix, so `.vcf.gz` beats `.gz`."""
    name = p.name.lower()
    for s in sorted(SUPPORTED_GENOME_SUFFIXES, key=len, reverse=True):
        if name.endswith(s):
            return s
    return p.suffix.lower()


@dataclass(frozen=True)
class InputContract:
    """A validated personal input. No content has been read."""

    path: Path
    suffix: str
    size_bytes: int
    readable: bool
    index_path: Path | None
    inside_repo: bool
    notes: tuple[str, ...] = field(default_factory=tuple)

    def as_dict(self) -> dict:
        """Metadata only. The path is the operator's own and is reported
        back to them; nothing here is committed."""
        return {"path": str(self.path), "format": self.suffix,
                "size_bytes": self.size_bytes, "readable": self.readable,
                "index": str(self.index_path) if self.index_path else None,
                "inside_repo": self.inside_repo,
                "notes": list(self.notes)}


def resolve_input(path, *, require_index: bool = True) -> InputContract:
    """Validate one explicitly-given path. NEVER searches.

    Checks existence, format, readability and index presence. Does NOT open
    or parse the file: §26 requires privacy validation to complete first, and
    a validator that parses has already defeated the ordering.
    """
    if path is None or str(path).strip() == "":
        raise InputRejected(
            "no input path given. Personal mode requires an explicit "
            "--genome path; there is no default location and no search.")
    p = Path(str(path)).expanduser()
    if any(ch in str(path) for ch in "*?[") :
        raise InputRejected(
            f"{path!r} looks like a glob. Personal mode takes one explicit "
            f"path: a pattern could match a file the operator did not mean.")
    if not p.exists():
        raise InputRejected(f"{p} does not exist")
    if p.is_dir():
        raise InputRejected(
            f"{p} is a directory. Give the file itself -- picking a file out "
            f"of a directory would be discovery by another name.")
    suffix = _suffix_of(p)
    if suffix not in SUPPORTED_GENOME_SUFFIXES:
        raise InputRejected(
            f"{p.name}: unsupported format {suffix!r}; expected one of "
            f"{list(SUPPORTED_GENOME_SUFFIXES)}")
    readable = os.access(p, os.R_OK)
    if not readable:
        raise InputRejected(f"{p} is not readable by this process")

    notes: list[str] = []
    index: Path | None = None
    for ext in NEEDS_INDEX.get(suffix, ()):
        cand = Path(str(p) + ext)
        if cand.exists():
            index = cand
            break
    if suffix in NEEDS_INDEX and index is None:
        msg = (f"{p.name} needs a companion index "
               f"({' or '.join(NEEDS_INDEX[suffix])}) and none was found "
               f"beside it")
        if require_index:
            raise InputRejected(msg)
        notes.append(msg)

    try:
        inside = p.resolve().is_relative_to(ROOT)
    except (OSError, ValueError):
        inside = False
    if inside:
        notes.append(
            "this file is INSIDE the repository. Personal input should live "
            "outside it: anything under the repo risks being staged, and "
            "the run will not copy it out for you.")

    size = p.stat().st_size
    if size == 0:
        raise InputRejected(f"{p} is empty")
    return InputContract(p, suffix, size, readable, index, inside,
                         tuple(notes))


@dataclass(frozen=True)
class PrivateRunDir:
    """A gitignored directory for one run's outputs."""

    root: Path
    run_id: str

    @property
    def path(self) -> Path:
        return self.root / self.run_id

    def create(self) -> Path:
        """Make the run's folder and its three subfolders owner-only (mode 700): what a run writes here is a person's data, so another account on a
        shared machine must not read it (E36, ledger E-324). `mkdir`'s mode is narrowed by the umask and applies to the last folder only, so each is
        also `chmod`ed, which tightens a folder an earlier version made wider. The runs ROOT is made owner-only first (`ensure_private_folder`): `mkdir(parents=True)`
        creates a missing parent with the umask's default mode, which left `private_runs/` itself mode 755 (ledger E-948)."""
        ensure_private_folder(self.root)
        self.path.mkdir(parents=True, exist_ok=True, mode=0o700)
        os.chmod(self.path, 0o700)
        for sub in ("logs", "checkpoints", "artifacts"):
            folder = self.path / sub
            folder.mkdir(exist_ok=True, mode=0o700)
            os.chmod(folder, 0o700)
        return self.path

    @property
    def is_gitignored(self) -> bool:
        """Checked by asking git, not by pattern-matching the path.

        A hand-rolled matcher would disagree with git eventually, and the
        question that matters is what `git add` would actually do.
        """
        import subprocess
        try:
            r = subprocess.run(
                ["git", "check-ignore", "-q", str(self.path / "probe.json")],
                cwd=ROOT, capture_output=True, timeout=20)
        except (OSError, subprocess.SubprocessError):
            return False
        return r.returncode == 0

    def as_dict(self) -> dict:
        return {"run_id": self.run_id, "path": str(self.path),
                "gitignored": self.is_gitignored,
                "subdirs": ["logs", "checkpoints", "artifacts"]}


def ensure_private_folder(folder) -> Path:
    """Create `folder` owner-only (mode 700) and narrow one that an earlier version made wider (ledger E-948). This is how the runs root, and a folder the
    program keeps under it, come into being: `Path.mkdir(parents=True, mode=0o700)` applies the mode to the LAST folder only and makes a missing parent with
    the umask's default (755), so the root of a person's runs was left readable to every account on the machine. A missing parent ABOVE `folder` keeps the
    umask's mode (it holds nothing of this program's); a folder that exists and is not ours, or is not a folder, is left as it is (an operator's own
    mount point, say), and only a folder we own that has group or other bits is narrowed."""
    folder = Path(folder)
    folder.parent.mkdir(parents=True, exist_ok=True)
    try:
        folder.mkdir(mode=0o700)
        made = True
    except FileExistsError:
        made = False
        if not folder.is_dir():
            raise
    try:
        info = folder.stat()
        if made or (info.st_uid == os.getuid() and info.st_mode & 0o077):
            os.chmod(folder, 0o700)
    except OSError:                     # a volume that takes no modes: the folder is as private as that volume makes it
        pass
    return folder


def run_root(override=None) -> Path:
    if override:
        return Path(str(override)).expanduser()
    env = os.environ.get(RUN_ROOT_ENV, "").strip()
    return Path(env).expanduser() if env else DEFAULT_RUN_ROOT


def new_run(*, root=None, run_id: str | None = None) -> PrivateRunDir:
    rid = run_id or (
        f"run-{time.strftime('%Y%m%dT%H%M%S')}-{uuid.uuid4().hex[:6]}")
    return PrivateRunDir(run_root(root), rid)


def runtime_checksum(contract: InputContract, *, chunk: int = 1 << 22,
                     max_bytes: int | None = None) -> str:
    """A checksum for resume/integrity, written only inside the run dir.

    This is the ONE place personal file content is read for a non-analysis
    purpose, so it is separated out and the caller has to ask. It never goes
    into a tracked manifest -- §14 -- and it is not called during preflight.
    """
    h = hashlib.sha256()
    read = 0
    with contract.path.open("rb") as fh:
        for block in iter(lambda: fh.read(chunk), b""):
            h.update(block)
            read += len(block)
            if max_bytes is not None and read >= max_bytes:
                break
    return h.hexdigest()
