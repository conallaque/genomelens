# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Install a registered external caller at its PINNED release tag, from GitHub, into the tools root. 2026-10-20.

    python3 -m tools.install_pinned_tool cyrius            # prints exactly what it would fetch, changes nothing
    python3 -m tools.install_pinned_tool cyrius --yes      # fetches that one archive and installs it

The only code in the engine that downloads a tool, kept apart from core/external_callers.py (which never touches the network). It refuses a key that is not in the license
registry, that has no pinned tag, or whose pin is not permissive, and it never fetches a branch: the URL is always the registry's tag. The archive must contain a license
file; the installed tree gets a PINNED.json marker (key, tag, license checksum, archive checksum) that `resolve_tool` checks on every run. The tools root is outside any
iCloud-synced folder (GENOMELENS_TOOLS_DIR).
"""
from __future__ import annotations
# Restructure Phase 6: `tools.install_pinned_tool` (the old name) is an alias of this module; registering it before anything else
# runs keeps an import of the old name that happens while this module loads (an import cycle) working as before.
import sys as _sys  # noqa: E402
if __name__ != "__main__" and "tools" in _sys.modules:   # as a script it stays a separate copy, as before
    _sys.modules["tools.install_pinned_tool"] = _sys.modules[__name__]
    setattr(_sys.modules["tools"], "install_pinned_tool", _sys.modules[__name__])

import argparse
import hashlib
import shutil
import sys
import tarfile
import tempfile
import urllib.request
import zipfile
from pathlib import Path

from core.caller_licensing import DEPENDENCIES, LicenceBucket
from core.external_callers import TOOLS_ROOT, ToolRefused, licence_file, write_marker

# key -> (GitHub repository, release asset name or None for the tag's source archive)
SOURCES: dict[str, tuple[str, str | None]] = {
    "cyrius": ("Illumina/Cyrius", None),
    "smn_copy_number_caller": ("Illumina/SMNCopyNumberCaller", None),
    "expansion_hunter": ("Illumina/ExpansionHunter", "ExpansionHunter-{tag}-{platform}.tar.gz"),
    "mutserve": ("seppinho/mutserve", "mutserve.zip"),
    "haplogrep3": ("genepi/haplogrep3", "haplogrep3-{v}-linux.tar.gz"),   # the Java jar inside is platform independent
    "haplocheck": ("genepi/haplocheck", "haplocheck.zip"),
    "t1k": ("mourisl/T1K", None),
    "gatk": ("broadinstitute/gatk", "gatk-{v}.zip"),
    "minimap2": ("lh3/minimap2", None),
    "pharmcat": ("PharmGKB/PharmCAT", "pharmcat-pipeline-{v}.tar.gz"),
    "temurin_jre17": ("adoptium/temurin17-binaries", "OpenJDK17U-jre_aarch64_mac_hotspot_17.0.21.1_2.tar.gz"),
}

#: Copyleft tools the author approved by name AND version (12-04): (key, pinned version) pairs, so a different version of the same tool is refused, installed as separate programs that are never linked, vendored or redistributed. Anything else non-permissive is still refused.
OWNER_APPROVED_COPYLEFT = frozenset({("pharmcat", "v3.4.0"), ("temurin_jre17", "jdk-17.0.21.1+2")})

#: Keys whose license sits inside the archive at a path (relative to the unpacked folder) rather than at its root; it is copied to LICENSE.txt beside the tool.
LICENSE_IN_ARCHIVE = {"temurin_jre17": "Contents/Home/legal/java.base/LICENSE"}

#: Keys that ship only for one platform: (sys.platform, machine).
PLATFORM_ONLY = {"temurin_jre17": ("darwin", "arm64")}

#: Keys whose archive must hash to this SHA-256 before anything is unpacked (a different archive is refused). For minimap2 it is the v2.31 tag's source archive, the value Homebrew's formula pins.
ARCHIVE_SHA256: dict[str, str] = {
    "minimap2": "bff334a0e4512644e2f3e29944aeec408f49450f4f74dc39fe89e5273869255b",
    "pharmcat": "8b3f3fc559a80c00b2dc38ba1c9f617f2271060338a7ca550e4213381556e212",          # the release's own digest (GitHub), v3.4.0 pipeline archive
    "temurin_jre17": "398046289ca1acef2d3800d74c55a31f08b2fee32a17ee7c1c4e4ad7489f8311",     # the Adoptium .sha256.txt beside the tarball
}

#: Source tools compiled once, here, after unpacking: key -> argv by machine ("arm64" or "default"), run in the tool's folder with `make`.
BUILD_STEPS: dict[str, dict[str, list[str]]] = {"minimap2": {"arm64": ["make", "arm_neon=1", "aarch64=1", "-j4"], "default": ["make", "-j4"]}}


def build(key: str, dest: Path) -> None:
    """Compile a source-built tool in place; a failed build is refused, never ignored."""
    import platform
    import subprocess
    steps = BUILD_STEPS.get(key)
    if not steps:
        return
    argv = steps["arm64"] if platform.machine() in ("arm64", "aarch64") else steps["default"]
    r = subprocess.run(argv, cwd=dest, capture_output=True, text=True)
    if r.returncode:
        raise ToolRefused(f"building {key} failed: {r.stderr[-400:]}")


def check_archive(key: str, archive: Path) -> None:
    want = ARCHIVE_SHA256.get(key)
    if want and hashlib.sha256(Path(archive).read_bytes()).hexdigest() != want:
        raise ToolRefused(f"{key}: the download does not match the pinned SHA-256; nothing was unpacked")

#: Release assets named by platform (an ExpansionHunter release ships a built binary per platform, not source).
PLATFORM_NAMES = {"darwin": "macOS", "linux": "linux_x86_64"}

#: Keys whose release archive carries no license file: the license is read from the repository AT THE SAME TAG and kept beside the
#: tool, so the marker can still record its checksum. key -> file name in the repository root.
LICENSE_AT_TAG = {"pharmcat": "LICENSE", "expansion_hunter": "LICENSE.txt", "mutserve": "LICENSE", "haplocheck": "LICENSE", "gatk": "LICENSE.TXT"}


def plan(key: str) -> dict:
    dep = DEPENDENCIES.get(key)
    if dep is None or key not in SOURCES:
        raise ToolRefused(f"{key!r} has no installer entry (known: {', '.join(sorted(SOURCES))})")
    if not dep.pinned_version:
        raise ToolRefused(f"{dep.name} has no pinned release")
    if dep.bucket_at_pin is not LicenceBucket.PERMISSIVE and not ((key, dep.pinned_version) in OWNER_APPROVED_COPYLEFT and dep.bucket_at_pin is LicenceBucket.COPYLEFT_WITH_OBLIGATIONS):
        raise ToolRefused(f"{dep.name} {dep.pinned_version} is {dep.bucket_at_pin.value}; only permissive tools are installed")
    repo, asset = SOURCES[key]
    if key in PLATFORM_ONLY:
        import platform as _pf
        if (sys.platform, _pf.machine()) != PLATFORM_ONLY[key]:
            raise ToolRefused(f"{dep.name} {dep.pinned_version} is pinned for {PLATFORM_ONLY[key]} only")
    tag = dep.pinned_version
    platform = PLATFORM_NAMES.get(sys.platform)
    if asset and "{platform}" in asset and platform is None:
        raise ToolRefused(f"{dep.name} {tag} has no release binary for platform {sys.platform!r}")
    url = (f"https://github.com/{repo}/releases/download/{tag.replace('+', '%2B')}/{asset.format(v=tag.lstrip('v'), tag=tag, platform=platform)}" if asset
           else f"https://github.com/{repo}/archive/refs/tags/{tag}.tar.gz")
    out = {"key": key, "name": dep.name, "tag": tag, "licence": dep.licence_at_pin, "url": url, "dest": TOOLS_ROOT / f"{key}-{tag}"}
    if key in LICENSE_AT_TAG:
        out["license_url"] = f"https://raw.githubusercontent.com/{repo}/{tag}/{LICENSE_AT_TAG[key]}"
    return out


#: Tools that fetch their own data the first time they run, so the fetch happens HERE, deliberately, and the result is checksummed into the
#: marker (`data_dir`, `data_sha256`); a run never needs the network afterwards. key -> (data folder under the tool, argv that makes it fetch).
FIRST_RUN_DATA = {"haplogrep3": ("trees", ["java", "-jar", "haplogrep3.jar", "classify", "--help"])}


def fetch_first_run_data(key: str, dest: Path) -> dict | None:
    """Let the tool download its own data once, then record a digest of it in PINNED.json. Returns the marker, or None for a tool without any."""
    import json
    import subprocess
    if key not in FIRST_RUN_DATA:
        return None
    from core.external_callers import _clean_env, tree_digest
    folder, argv = FIRST_RUN_DATA[key]
    shutil.rmtree(dest / folder, ignore_errors=True)
    env = dict(_clean_env(java=True))
    proc = subprocess.run(argv, cwd=str(dest), env=env, capture_output=True, text=True, timeout=900)
    digest = tree_digest(dest / folder)
    if digest is None:
        raise ToolRefused(f"{key}: the tool fetched no data under {folder}/ (exit {proc.returncode})")
    marker = json.loads((dest / "PINNED.json").read_text())
    marker.update({"data_dir": folder, "data_sha256": digest})
    (dest / "PINNED.json").write_text(json.dumps(marker, indent=1))
    return marker


def _safe_extract(archive: Path, into: Path) -> None:
    into.mkdir(parents=True, exist_ok=True)
    root = into.resolve()
    if tarfile.is_tarfile(archive):
        with tarfile.open(archive) as t:
            for m in t.getmembers():
                if not (root / m.name).resolve().is_relative_to(root) or m.issym() or m.islnk():
                    raise ToolRefused(f"unsafe path in archive: {m.name}")
            try:
                t.extractall(into, filter="data")          # refuses links, devices and absolute paths (Python 3.12+)
            except TypeError:
                t.extractall(into)
    elif zipfile.is_zipfile(archive):
        with zipfile.ZipFile(archive) as z:
            for n in z.namelist():
                if not (root / n).resolve().is_relative_to(root):
                    raise ToolRefused(f"unsafe path in archive: {n}")
            z.extractall(into)
    else:
        raise ToolRefused("the download is neither a tar nor a zip archive")


def install_from_archive(archive: Path, key: str, dest: Path, tag: str, license_text: bytes | None = None) -> dict:
    """Unpack, flatten a single top-level folder, require a license file, and write the marker.

    `license_text` is the license read from the repository at the same tag, used only when the archive carries none (a release binary
    often does not); the file is written as LICENSE.txt beside the tool."""
    sha = hashlib.sha256(Path(archive).read_bytes()).hexdigest()
    if dest.exists():
        raise ToolRefused(f"{dest} already exists; remove it deliberately to reinstall")
    with tempfile.TemporaryDirectory(dir=dest.parent) as tmp:
        stage = Path(tmp) / "x"
        _safe_extract(Path(archive), stage)
        kids = [p for p in stage.iterdir()]
        src = kids[0] if len(kids) == 1 and kids[0].is_dir() else stage
        member = LICENSE_IN_ARCHIVE.get(key)
        if licence_file(src) is None and member and (src / member).is_file():
            shutil.copyfile(src / member, src / "LICENSE.txt")
        if licence_file(src) is None:
            if not license_text:
                raise ToolRefused("the archive carries no license file, so the grant at this tag cannot be evidenced")
            (src / "LICENSE.txt").write_bytes(license_text)
        shutil.move(str(src), str(dest))
    marker = write_marker(dest, key, tag)
    marker["archive_sha256"] = sha
    (dest / "PINNED.json").write_text(__import__("json").dumps(marker, indent=1))
    return marker


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("key")
    ap.add_argument("--yes", action="store_true", help="actually download and install (otherwise only print the plan)")
    a = ap.parse_args(argv)
    try:
        p = plan(a.key)
        print(f"{p['name']} {p['tag']} ({p['licence']}) <- {p['url']}\n  into {p['dest']}")
        if not a.yes:
            print("dry run: nothing fetched. Add --yes to install.")
            return 0
        TOOLS_ROOT.mkdir(parents=True, exist_ok=True)
        with tempfile.NamedTemporaryFile(dir=TOOLS_ROOT, suffix=".download", delete=False) as f:
            tmp = Path(f.name)
        try:
            urllib.request.urlretrieve(p["url"], tmp)
            text = urllib.request.urlopen(p["license_url"], timeout=60).read() if "license_url" in p else None
            check_archive(a.key, tmp)
            m = install_from_archive(tmp, a.key, p["dest"], p["tag"], text)
            build(a.key, p["dest"])
            m = fetch_first_run_data(a.key, p["dest"]) or m
        finally:
            tmp.unlink(missing_ok=True)
        print(f"installed; license file {m['licence_file']} sha256 {m['licence_sha256'][:12]}..., archive sha256 {m['archive_sha256'][:12]}...")
        return 0
    except ToolRefused as e:
        print(f"refused: {e}", file=sys.stderr)
        return 2


if __name__ == "__main__":
    raise SystemExit(main())
