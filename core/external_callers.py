# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Run a pinned, permissively licensed external caller, and refuse everything else. 2026-10-20.

WHAT THIS IS. The one place the engine starts an outside program on a person's reads (CYP2D6, SMN, mitochondria, HLA, repeats). Each such tool is wrapped by an adapter that
translates its output into a typed contract (core/repeat_calls.py is the pattern); this module is the layer under the adapters. It decides whether a tool may run at all, and
runs it the same safe way every time.

WHY IT REFUSES. A caller's license is decided by the VERSION consumed, not the repository: Cyrius, SMNCopyNumberCaller and ExpansionHunter are Apache-2.0 at their release
tags and PolyForm Strict at the default branch (core/caller_licensing.py). So a tool runs only if
  1. it is in the license registry with a pinned release tag, and that pin is PERMISSIVE (project decision 2026-10-20: only tools that keep the build sellable; a copyleft tool
     needs `allow_copyleft=True` and a written reason from the caller);
  2. it is installed at `<tools root>/<key>-<tag>/` with a PINNED.json marker naming the same key and tag, and the license file kept beside it still matches the checksum recorded
     at install, so a swapped or upgraded tree is caught. Data the tool fetched at install (HaploGrep's trees) is checksummed the same way (`data_dir`, `data_sha256`).
The default branch is never accepted: there is no code path that runs a tool whose marker does not carry the registry's tag.

WHAT A RUN MEANS. `CallerRun.usable` is True only for a clean exit. Every other state (not installed, refused, failed, timed out) must reach the report as "not assessed",
never as a negative: a tool that did not run has said nothing about the genome. Adapters read `usable` before they read a single output byte.

PROGRAMS THE PERSON INSTALLS (bwa, bcftools). They are not unpacked under the tools folder, so there is no marker to read; `resolve_system_tool` accepts one only when it
reports the version the registry pins, and a copyleft license needs `allow_copyleft=True` from a caller that says why. A package-manager upgrade therefore cannot change which
license a program runs under without someone re-reading it at that version and moving the pin.

PRIVACY. Nothing here uses the network (a test pins that; the installer is a separate tool). The tool gets an explicit minimal environment, an argument list (no shell),
and only the paths the adapter hands it. The run record keeps the tool, tag, exit code, the last 4 KB of its error stream and the first line of it that names an error; it never records the paths it was given.
"""
from __future__ import annotations

import hashlib
import json
import os
import re
import shutil
import subprocess
from dataclasses import dataclass
from enum import Enum
from pathlib import Path

from core.caller_licensing import DEPENDENCIES, LicenceBucket
from core.paths import HOME_ENV, home


def default_tools_root() -> Path:
    """The folder the external tools are installed in: `GENOMELENS_TOOLS_DIR` when set, else `tools/` under `GENOMELENS_HOME` when that is set
    (core/paths.py), else `~/.genomelens/tools`. The default is a per-user folder that belongs to no one's checkout (the checkout's own `tools/` is code, not an install folder)."""
    explicit = os.environ.get("GENOMELENS_TOOLS_DIR")
    if explicit:
        return Path(explicit)
    if os.environ.get(HOME_ENV, "").strip():
        return home() / "tools"
    return Path.home() / ".genomelens" / "tools"


#: The external tools (`default_tools_root`), read once when the module is imported, as `GENOMELENS_HOME` is read for the other data folders.
TOOLS_ROOT = default_tools_root()
MARKER = "PINNED.json"
LICENCE_NAMES = ("LICENSE", "LICENSE.txt", "LICENSE.md", "COPYING")
#: How much of a tool's error stream a run keeps. A Java tool's banner and stack frames can fill a few hundred characters, so the line that names the cause is
#: often above the last 400 (ledger E-793); `first_error_line` keeps that line even when it is above the 4 KB.
_TAIL = 4096
#: What names a cause: GATK's own "A USER ERROR has occurred" line, or a word that ends in Error or Exception (`java.lang.IllegalStateException`, `ValueError`,
#: `Exception in thread`). No prefix group, so a very long line costs a single pass.
_STRONG_ERROR = re.compile(r"A USER ERROR has occurred|(?:Error|Exception)\b")
_JAVA_CANDIDATES = ("/opt/homebrew/opt/openjdk@17/libexec/openjdk.jdk/Contents/Home", "/usr/local/opt/openjdk@17/libexec/openjdk.jdk/Contents/Home")


class ToolRefused(RuntimeError):
    """The tool may not run, and the message says which rule stopped it."""


class CallerStatus(str, Enum):
    RAN = "ran"
    FAILED = "failed"
    TIMED_OUT = "timed_out"
    NOT_INSTALLED = "not_installed"
    REFUSED = "refused"


@dataclass(frozen=True)
class PinnedTool:
    key: str
    name: str
    tag: str
    licence: str
    root: Path

    def path(self, *parts: str) -> str:
        """A path inside the installed tree, as a string for an argument list."""
        return str(self.root.joinpath(*parts))


@dataclass(frozen=True)
class CallerRun:
    tool: str
    tag: str
    status: CallerStatus
    returncode: int | None = None
    stderr_tail: str = ""
    reason: str = ""
    first_error: str = ""

    @property
    def usable(self) -> bool:
        """Only a clean exit speaks. Anything else is 'not assessed', never 'negative'."""
        return self.status is CallerStatus.RAN and self.returncode == 0

    def provenance(self) -> dict:
        """What a report may say about the run: the tool and the exact version, never a path."""
        return {"tool": self.tool, "tag": self.tag, "status": self.status.value}

    def why(self, tail: int = 200) -> str:
        """Why the run did not answer, for the "not assessed" line: the first line of its error stream that names an error, then the last `tail` characters of it.

        The tail alone was often the banner or a stack frame, not the cause (ledger E-793). When the named line is already inside the tail, or the run named none, this
        is the tail as it was before. Built from the scrubbed stream only: `reason` can carry a path (`cannot start: <file>`) and is not used here."""
        end = (self.stderr_tail or "")[-tail:]
        first = (self.first_error or "").strip()
        if not first or first in end:
            return end
        return f"{first} | {end.strip()}"


def first_error_line(text: str, limit: int = 300) -> str:
    """The first line of a tool's error stream that names what went wrong, else the first that merely says ERROR or FATAL, else "".

    A line that starts at the left margin and names an exception or error class (or is GATK's "A USER ERROR has occurred") wins over a bare ERROR line: a Java tool's
    start-up logger often prints a harmless "ERROR StatusLogger ..." long before the real failure, and a Python traceback echoes the source line it failed on
    (`    raise ValueError(...)`, indented) above the `ValueError: ...` line that is the cause. Stack frames ("at ..."), traceback frames ("File ...") and blank lines
    never count."""
    weak = ""
    for raw in (text or "").splitlines():
        line = raw.strip()
        if not line or line.startswith(("at ", "File ", "Traceback")):
            continue
        if not raw[0].isspace() and _STRONG_ERROR.search(line):
            return line[:limit]
        if not weak and ("ERROR" in line or "Error" in line or "FATAL" in line):
            weak = line[:limit]
    return weak


def _sha256(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def tree_digest(folder: Path) -> str | None:
    """One SHA-256 over every file under `folder` (relative path and bytes, in sorted order), or None when the folder does not exist."""
    folder = Path(folder)
    if not folder.is_dir():
        return None
    h = hashlib.sha256()
    for f in sorted(p for p in folder.rglob("*") if p.is_file()):
        h.update(str(f.relative_to(folder)).encode() + b"\0")
        with open(f, "rb") as fh:
            for chunk in iter(lambda: fh.read(1 << 20), b""):
                h.update(chunk)
    return h.hexdigest()


def licence_file(root: Path) -> Path | None:
    for n in LICENCE_NAMES:
        p = root / n
        if p.is_file():
            return p
    return None


def write_marker(root: Path, key: str, tag: str, commit: str = "") -> dict:
    """Written by the installer after it has put a tag's tree in place: the key, the tag, the commit if known and the license file's checksum."""
    lic = licence_file(root)
    if lic is None:
        raise ToolRefused(f"{key} {tag}: the tree has no license file, so the grant at this version cannot be evidenced")
    marker = {"key": key, "tag": tag, "commit": commit, "licence_file": lic.name, "licence_sha256": _sha256(lic)}
    (root / MARKER).write_text(json.dumps(marker, indent=1))
    return marker


def resolve_tool(key: str, *, tools_root: Path | None = None, allow_copyleft: bool = False) -> PinnedTool:
    """The installed, pinned tool for a registry key, or ToolRefused saying why not."""
    dep = DEPENDENCIES.get(key)
    if dep is None:
        raise ToolRefused(f"{key!r} is not in the license registry (core/caller_licensing.py); add it there, with its license read at a tag, before it can run")
    if not dep.pinned_version:
        raise ToolRefused(f"{dep.name} has no pinned release in the registry; a tool is never run from an unpinned or default-branch tree")
    if dep.bucket_at_pin is LicenceBucket.PERMISSIVE:
        pass
    elif dep.bucket_at_pin is LicenceBucket.COPYLEFT_WITH_OBLIGATIONS and allow_copyleft:
        pass
    else:
        raise ToolRefused(f"{dep.name} {dep.pinned_version} is {dep.bucket_at_pin.value} ({dep.licence_at_pin}); only permissive tools keep the build sellable")
    root = (tools_root or TOOLS_ROOT) / f"{key}-{dep.pinned_version}"
    marker_path = root / MARKER
    if not marker_path.is_file():
        raise ToolRefused(f"{dep.name} {dep.pinned_version} is not installed at the pinned location (no {MARKER}); install it with tools/install_pinned_tool.py")
    try:
        marker = json.loads(marker_path.read_text())
    except ValueError as e:
        raise ToolRefused(f"{dep.name}: {MARKER} is unreadable ({e})")
    if marker.get("key") != key or marker.get("tag") != dep.pinned_version:
        raise ToolRefused(f"{dep.name}: the installed tree says {marker.get('tag')!r} but the registry pins {dep.pinned_version!r}")
    lic = licence_file(root)
    if lic is None or lic.name != marker.get("licence_file") or _sha256(lic) != marker.get("licence_sha256"):
        raise ToolRefused(f"{dep.name} {dep.pinned_version}: the license file beside the tool no longer matches the one recorded at install; reinstall from the tag")
    # data the tool fetched at install (HaploGrep's phylogenetic trees): checked like the license, so a tree changed after install is caught
    if marker.get("data_dir") and tree_digest(root / marker["data_dir"]) != marker.get("data_sha256"):
        raise ToolRefused(f"{dep.name} {dep.pinned_version}: the data under {marker['data_dir']}/ no longer matches the checksum recorded at install; reinstall from the tag")
    return PinnedTool(key=key, name=dep.name, tag=dep.pinned_version, licence=dep.licence_at_pin, root=root)


def java_home() -> str | None:
    """A Java 17 home for the Java tools (mutserve, HaploGrep, Haplocheck, PharmCAT), or None. JAVA_HOME wins when it points at a real directory."""
    env = os.environ.get("JAVA_HOME")
    pinned = sorted(str(p) for p in TOOLS_ROOT.glob("temurin_jre17-*/Contents/Home")) if TOOLS_ROOT.is_dir() else []     # the pinned runtime tools/install_pinned_tool.py installs
    for cand in ([env] if env else []) + pinned + list(_JAVA_CANDIDATES):
        if cand and (Path(cand) / "bin" / "java").is_file():
            return cand
    return None


def _clean_env(java: bool, extra: dict | None = None) -> dict:
    env = {"PATH": "/usr/bin:/bin:/usr/sbin:/sbin:/opt/homebrew/bin", "HOME": str(Path.home()), "LC_ALL": "C", **(extra or {})}
    if java:
        jh = java_home()
        if jh:
            env["JAVA_HOME"] = jh
            env["PATH"] = f"{jh}/bin:{env['PATH']}"
    return env


def run_tool(tool: PinnedTool, argv: list[str], *, timeout: float = 3600.0, java: bool = False, cwd: str | None = None,
             extra_env: dict | None = None) -> CallerRun:
    """Run `argv` (no shell, minimal environment) and record only the outcome.

    `argv[0]` is the program (an absolute path, or a name found on the minimal PATH); the adapter builds the rest from `tool.path(...)` and the paths it was handed.
    `extra_env` adds named variables to the minimal environment (PharmCAT's preprocessor: a PYTHONPATH holding a stub module), never the caller's own environment."""
    if java and java_home() is None:
        return CallerRun(tool.name, tool.tag, CallerStatus.NOT_INSTALLED, reason="Java 17 is not installed")
    try:
        proc = subprocess.run(list(argv), shell=False, capture_output=True, text=True, timeout=timeout, env=_clean_env(java, extra_env), cwd=cwd or str(tool.root))
    except subprocess.TimeoutExpired:
        return CallerRun(tool.name, tool.tag, CallerStatus.TIMED_OUT, reason=f"no result within {timeout:.0f}s")
    except FileNotFoundError as e:
        return CallerRun(tool.name, tool.tag, CallerStatus.NOT_INSTALLED, reason=f"cannot start: {e.filename}")
    status = CallerStatus.RAN if proc.returncode == 0 else CallerStatus.FAILED
    tail = proc.stderr or ""
    for a in argv:                      # a tool's error text often echoes the paths it was given; the record never keeps them
        if len(a) > 3 and os.sep in a:
            tail = tail.replace(a, "<path>")
    return CallerRun(tool.name, tool.tag, status, returncode=proc.returncode, stderr_tail=tail[-_TAIL:], first_error=first_error_line(tail))


# ── programs the person installs with a package manager (bwa, bcftools) ─────────────────────────────────────────────────────────────

#: key -> (program name, arguments that make it print its version, pattern whose first group is the version). Both output streams are searched: bwa prints its usage, version
#: included, to stderr and exits non-zero when it is given no arguments.
SYSTEM_TOOLS: dict[str, tuple[str, tuple[str, ...], str]] = {
    "bcftools": ("bcftools", ("--version",), r"^bcftools (\d+(?:\.\d+)+)"),
    "bwa": ("bwa", (), r"Version: (\d+(?:\.\d+)+)"),
}
_SYSTEM_PATH = "/opt/homebrew/bin:/usr/local/bin:/usr/bin:/bin"


def resolve_system_tool(key: str, *, allow_copyleft: bool = False, search_path: str | None = None) -> PinnedTool:
    """A program installed outside the tools folder (bwa, bcftools), accepted only when the version it reports is the version the registry pins.

    The same two rules as resolve_tool: the registry must pin a release, and a copyleft license needs `allow_copyleft=True` from a caller that states why. There is no install marker
    to check, so the evidence is the program's own version string. The returned tool's `root` is the folder the program is in, so `tool.path(program)` is the executable."""
    spec, dep = SYSTEM_TOOLS.get(key), DEPENDENCIES.get(key)
    if spec is None or dep is None:
        raise ToolRefused(f"{key!r} is not a program this module knows how to find (known: {', '.join(sorted(SYSTEM_TOOLS))}); a tool unpacked under the tools folder goes through resolve_tool")
    if not dep.pinned_version:
        raise ToolRefused(f"{dep.name} has no pinned release in the registry; a program is never run on whatever version happens to be installed")
    if not (dep.bucket_at_pin is LicenceBucket.PERMISSIVE or (dep.bucket_at_pin is LicenceBucket.COPYLEFT_WITH_OBLIGATIONS and allow_copyleft)):
        raise ToolRefused(f"{dep.name} {dep.pinned_version} is {dep.bucket_at_pin.value} ({dep.licence_at_pin}); a copyleft program needs allow_copyleft=True and a written reason from the caller")
    program, args, pattern = spec
    exe = shutil.which(program, path=search_path or _SYSTEM_PATH)
    if exe is None:
        raise ToolRefused(f"{dep.name} is not installed (searched {search_path or _SYSTEM_PATH}); install {dep.pinned_version}")
    try:
        proc = subprocess.run([exe, *args], shell=False, capture_output=True, text=True, timeout=30, stdin=subprocess.DEVNULL, env=_clean_env(False))
    except (OSError, subprocess.SubprocessError) as e:
        raise ToolRefused(f"{dep.name} did not report a version ({type(e).__name__})") from e
    found = re.search(pattern, f"{proc.stdout}\n{proc.stderr}", re.MULTILINE)
    if found is None:
        raise ToolRefused(f"{dep.name} reported no version this module can read")
    if found.group(1) != dep.pinned_version:
        raise ToolRefused(f"{dep.name} {found.group(1)} is installed but the registry pins {dep.pinned_version}; read its license at the installed version and move the pin before it runs")
    return PinnedTool(key=key, name=dep.name, tag=dep.pinned_version, licence=dep.licence_at_pin, root=Path(exe).resolve().parent)


# ── the reference folder GATK reads ─────────────────────────────────────────────────────────────────────────────────────────────────

def ensure_reference_dir(fasta: Path, tools_root: Path) -> Path:
    """A folder with symlinks to the FASTA and its .fai, named by the FASTA itself, where the sequence dictionary GATK insists on is kept (the shared reference folder is never written).

    The folder is keyed by the FASTA's path and size, so a different reference never meets another one's dictionary. Its files are ref.fa, ref.fa.fai and (made by the caller) ref.dict."""
    fasta = Path(fasta)
    key = hashlib.sha1(f"{fasta.resolve()}:{fasta.stat().st_size}".encode()).hexdigest()[:10]
    d = Path(tools_root) / f"_gatk_ref_{key}"
    d.mkdir(parents=True, exist_ok=True)
    for src, dst in ((fasta, d / "ref.fa"), (Path(str(fasta) + ".fai"), d / "ref.fa.fai")):
        if not dst.exists():
            dst.symlink_to(src.resolve())
    return d
