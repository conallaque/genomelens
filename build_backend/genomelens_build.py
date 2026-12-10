# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The build backend of GenomeLens (PEP 517), kept in the source tree: a wheel and a source archive, with no build
requirements.

Layer: outside the product (packaging). `pyproject.toml` names it (`build-backend = "genomelens_build"`,
`backend-path = ["build_backend"]`), so `pip install .` builds with it and with nothing else.

WHY NOT SETUPTOOLS. The root `setup.py` is the reference-data downloader, not a setup script, and setuptools' backend
runs any `setup.py` it finds as `__main__`, which would start the downloads. This backend never imports or executes it;
it only copies the file into the package, where `genomelens setup` runs it when asked.

WHY NO BUILD REQUIREMENTS. Only the standard library is used, so a build downloads nothing (pip's isolated build
environment stays empty) and works offline, as the rest of the program does. Moving to a published backend later is a
change to `[build-system]` in `pyproject.toml`.

WHAT A WHEEL HOLDS. The program runs from the layout of its repository: top-level packages (`core`, `econ`, ...) and
data folders (`data/`, `cpic_data/`, ...) that the code reads by path from its own folder. So a wheel installs that tree
as it is, under one folder, `genomelens_tree/`, and a `genomelens_tree.pth` file puts the folder on the import path. Only
files git tracks are packaged, and only from the folders and files `[tool.genomelens.build] include` names: a file git
ignores (a run's output, a download, a person's data) never reaches a wheel, and neither do `tests/`, `reference/` (the
downloaded data and the setup manifest) or `artifacts/`. A tracked symbolic link is refused, never followed. Install
the package into a virtual environment of its own: the generic top-level names (`core`, `tools`, `report`) would shadow
other packages that share them.

THE VERSION AND THE BUILD RECORD. The version is `base-version` with the commit as a local label (`2.0.0+g<commit>`,
plus `.dirty` when the tree had uncommitted changes). The wheel carries `core/build_info.json`: the commit, whether the
tree was clean, the version and the build time. `core/build_stamp.py` reads it where there is no `.git`, so an installed
copy's reports name the commit they were built from. The commit and the clean flag come from the same git calls
`core/build_stamp.py` makes, so the two agree.

THE SOURCE ARCHIVE. It holds `pyproject.toml`, this backend, the packaged files, `PKG-INFO` and
`build_backend/BUILD_INFO.json` (the file list, the version and the build record), so a wheel built from it needs no git
and states the same commit.
"""
from __future__ import annotations

import base64
import datetime as _dt
import hashlib
import io
import json
import os
import re
import subprocess
import tarfile
import tomllib
import zipfile
from pathlib import Path

#: The source tree: this file is `<tree>/build_backend/genomelens_build.py`.
ROOT = Path(__file__).resolve().parents[1]
#: The folder a wheel installs the tree into, and the `.pth` file that puts it on the import path.
TREE = "genomelens_tree"
#: The record a source archive carries in place of git.
SDIST_RECORD = "build_backend/BUILD_INFO.json"
#: The build record inside the installed tree, read by `core/build_stamp.py`.
BUILD_INFO = "core/build_info.json"
#: Zip entries carry one fixed time, so the same tree builds the same files.
_ZIP_TIME = (2020, 1, 1, 0, 0, 0)
#: The profiles a build may be asked for through `GENOMELENS_BUILD_PROFILE`: `full` (the default: what `include` names) and `share` (the same without the
#: paths `[tool.genomelens.build] share-exclude` names).
PROFILES = ("full", "share")


class BuildError(RuntimeError):
    """The tree cannot be packaged as it is."""


# ── what is built ────────────────────────────────────────────────────────────────────────────────────────────────────────

def _config() -> dict:
    return tomllib.loads((ROOT / "pyproject.toml").read_text(encoding="utf-8"))


def _settings() -> dict:
    return _config().get("tool", {}).get("genomelens", {}).get("build", {})


def _profile() -> str:
    """The build profile the environment asks for (`full` when it asks for none); BuildError for a name that is not one."""
    profile = os.environ.get("GENOMELENS_BUILD_PROFILE", "").strip() or "full"
    if profile not in PROFILES:
        raise BuildError(f"GENOMELENS_BUILD_PROFILE is {profile!r}; the profiles are {', '.join(PROFILES)}")
    return profile


def _with_profile(record: dict) -> dict:
    """The build record, naming the profile when it is not the full one (a full build's record has no `profile` key, as before)."""
    return {**record, "profile": "share"} if _profile() == "share" else record


def _git(*args: str) -> str | None:
    """git's output in the source tree, or None when git has no answer."""
    try:
        done = subprocess.run(["git", "-C", str(ROOT), *args], capture_output=True, text=True, timeout=120)
    except (OSError, subprocess.SubprocessError):
        return None
    return done.stdout if done.returncode == 0 else None


def _in_checkout() -> bool:
    return (ROOT / ".git").exists()


def _sdist_record() -> dict | None:
    """The record of a source archive this backend made, or None in a checkout."""
    if _in_checkout():
        return None
    path = ROOT / SDIST_RECORD
    return json.loads(path.read_text(encoding="utf-8")) if path.is_file() else None


def build_record() -> dict:
    """{commit, commit_full, dirty, version}: from git in a checkout (the calls `core/build_stamp.py` makes), else from the
    source archive's record, else the base version with an unknown commit. `commit_full` is the whole hash, for the outputs
    that print more of it than the short form (`core/build_stamp.py::installed_build`); a record made before it had none."""
    record = _sdist_record()
    if record is not None:
        return dict(record["build"])
    base = str(_settings().get("base-version") or "0")
    commit = (_git("rev-parse", "--short", "HEAD") or "").strip()
    if not commit:
        return _with_profile({"commit": "unknown", "commit_full": "", "dirty": False, "version": base})
    dirty = bool((_git("status", "--porcelain") or "").strip())
    return _with_profile({"commit": commit, "commit_full": (_git("rev-parse", "HEAD") or "").strip(), "dirty": dirty,
                          "version": f"{base}+g{commit}" + (".dirty" if dirty else "")})


def packaged_files() -> list[str]:
    """The files a wheel holds, relative to the source tree: what git tracks under `include`, in a checkout; the source
    archive's own list, in one. Refuses a tracked symbolic link, a tracked file missing from the tree, and a tracked file
    at the build record's path."""
    record = _sdist_record()
    if record is not None:
        files = list(record["files"])
    else:
        include = list(_settings().get("include") or ())
        if not include:
            raise BuildError("pyproject.toml names nothing to package ([tool.genomelens.build] include)")
        out = _git("ls-files", "-z", "--", *include)
        if out is None:
            raise BuildError("a wheel is built from a git checkout, or from a source archive this backend made")
        files = sorted(f for f in out.split("\0") if f)
    if _profile() == "share":
        leave_out = tuple(_settings().get("share-exclude") or ())
        if not leave_out:
            raise BuildError("the share profile needs a list of paths to leave out ([tool.genomelens.build] share-exclude)")
        files = [f for f in files if not f.startswith(leave_out)]
    links = [f for f in files if (ROOT / f).is_symlink()]
    missing = [f for f in files if not (ROOT / f).is_file()]
    if links:
        raise BuildError(f"tracked symbolic links are not packaged: {links[:5]}")
    if missing:
        raise BuildError(f"tracked files missing from the tree: {missing[:5]}")
    if BUILD_INFO in files:
        raise BuildError(f"{BUILD_INFO} is written by the build and must not be tracked")
    return files


def _name(config: dict) -> str:
    """The project name as file names spell it (PEP 427: runs of `-`, `_` and `.` become one `_`)."""
    return re.sub(r"[-_.]+", "_", config["project"]["name"]).lower()


def _extra(name: str) -> str:
    return re.sub(r"[-_.]+", "-", name).lower()


def metadata(config: dict, version: str) -> str:
    """`METADATA` (and a source archive's `PKG-INFO`), core metadata 2.1, from `[project]`."""
    p = config["project"]
    lines = ["Metadata-Version: 2.1", f"Name: {p['name']}", f"Version: {version}"]
    if p.get("description"):
        lines.append(f"Summary: {p['description']}")
    for author in p.get("authors", ()):
        if author.get("name"):
            lines.append(f"Author: {author['name']}")
    license_text = (p.get("license") or {}).get("text") if isinstance(p.get("license"), dict) else None
    if license_text:
        lines.append(f"License: {license_text}")
    if p.get("keywords"):
        lines.append(f"Keywords: {','.join(p['keywords'])}")
    lines += [f"Classifier: {c}" for c in p.get("classifiers", ())]
    if p.get("requires-python"):
        lines.append(f"Requires-Python: {p['requires-python']}")
    lines += [f"Requires-Dist: {d}" for d in p.get("dependencies", ())]
    for extra, deps in (p.get("optional-dependencies") or {}).items():
        name = _extra(extra)
        lines.append(f"Provides-Extra: {name}")
        for d in deps:
            req, _, marker = d.partition(";")
            when = f"({marker.strip()}) and extra == \"{name}\"" if marker.strip() else f"extra == \"{name}\""
            lines.append(f"Requires-Dist: {req.strip()}; {when}")
    body = ""
    readme = p.get("readme")
    if isinstance(readme, str) and (ROOT / readme).is_file():
        lines.append("Description-Content-Type: text/markdown" if readme.endswith(".md") else
                     "Description-Content-Type: text/plain")
        body = (ROOT / readme).read_text(encoding="utf-8")
    return "\n".join(lines) + "\n\n" + body


def entry_points(config: dict) -> str:
    scripts = config["project"].get("scripts") or {}
    return "[console_scripts]\n" + "".join(f"{k} = {v}\n" for k, v in sorted(scripts.items()))


def _built_at() -> str:
    epoch = os.environ.get("SOURCE_DATE_EPOCH")
    when = _dt.datetime.fromtimestamp(int(epoch), _dt.UTC) if epoch else _dt.datetime.now(_dt.UTC)
    return when.isoformat(timespec="seconds")


# ── the hooks ────────────────────────────────────────────────────────────────────────────────────────────────────────────

def get_requires_for_build_wheel(config_settings=None) -> list[str]:
    return []


def get_requires_for_build_sdist(config_settings=None) -> list[str]:
    return []


def _hash(data: bytes) -> str:
    return "sha256=" + base64.urlsafe_b64encode(hashlib.sha256(data).digest()).rstrip(b"=").decode()


def build_wheel(wheel_directory, config_settings=None, metadata_directory=None) -> str:
    """Write `<name>-<version>-py3-none-any.whl` into `wheel_directory` and return its file name."""
    config = _config()
    record = build_record()
    version = record["version"]
    files = packaged_files()
    name = _name(config)
    dist_info = f"{name}-{version}.dist-info"
    build_info = {"commit": record["commit"], "commit_full": record.get("commit_full", ""), "dirty": record["dirty"],
                  "version": version, "built_at": _built_at()}
    if record.get("profile"):
        build_info["profile"] = record["profile"]
    entries: list[tuple[str, bytes]] = [(f"{TREE}.pth", f"{TREE}\n".encode())]
    entries += [(f"{TREE}/{f}", (ROOT / f).read_bytes()) for f in files]
    entries.append((f"{TREE}/{BUILD_INFO}", (json.dumps(build_info, indent=2) + "\n").encode()))
    entries += [
        (f"{dist_info}/METADATA", metadata(config, version).encode()),
        (f"{dist_info}/WHEEL", b"Wheel-Version: 1.0\nGenerator: genomelens_build\nRoot-Is-Purelib: true\n"
                               b"Tag: py3-none-any\n"),
        (f"{dist_info}/entry_points.txt", entry_points(config).encode()),
    ]
    record_name = f"{dist_info}/RECORD"
    record_lines = [f"{path},{_hash(data)},{len(data)}\n" for path, data in entries] + [f"{record_name},,\n"]
    entries.append((record_name, "".join(record_lines).encode()))
    wheel_name = f"{name}-{version}-py3-none-any.whl"
    target = Path(wheel_directory) / wheel_name
    # opened with `open` so the emission audit sees the write (core/artifact_emission.py, EXCLUDED_SITES)
    with open(target, "wb") as fh, zipfile.ZipFile(fh, "w", compression=zipfile.ZIP_DEFLATED) as zf:
        for path, data in entries:
            info = zipfile.ZipInfo(path, date_time=_ZIP_TIME)
            info.compress_type = zipfile.ZIP_DEFLATED
            info.external_attr = 0o644 << 16
            zf.writestr(info, data)
    return wheel_name


def build_sdist(sdist_directory, config_settings=None) -> str:
    """Write `<name>-<version>.tar.gz` into `sdist_directory` and return its file name."""
    config = _config()
    record = build_record()
    version = record["version"]
    files = packaged_files()
    base = f"{_name(config)}-{version}"
    extra = {
        "pyproject.toml": (ROOT / "pyproject.toml").read_bytes(),
        "build_backend/genomelens_build.py": Path(__file__).read_bytes(),
        "PKG-INFO": metadata(config, version).encode(),
        SDIST_RECORD: (json.dumps({"files": files, "build": record}, indent=1) + "\n").encode(),
    }
    sdist_name = f"{base}.tar.gz"
    with tarfile.open(Path(sdist_directory) / sdist_name, "w:gz", format=tarfile.PAX_FORMAT) as tf:
        def add(path: str, data: bytes) -> None:
            info = tarfile.TarInfo(f"{base}/{path}")
            info.size, info.mtime, info.mode = len(data), 0, 0o644
            tf.addfile(info, io.BytesIO(data))
        for path, data in extra.items():
            add(path, data)
        for f in files:
            if f not in extra:
                add(f, (ROOT / f).read_bytes())
    return sdist_name


__all__ = [
    "BUILD_INFO",
    "SDIST_RECORD",
    "TREE",
    "BuildError",
    "build_record",
    "build_sdist",
    "build_wheel",
    "entry_points",
    "get_requires_for_build_sdist",
    "get_requires_for_build_wheel",
    "metadata",
    "packaged_files",
]
