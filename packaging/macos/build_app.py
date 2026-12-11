# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Build GenomeLens.app for Apple silicon, unsigned: ad-hoc signed, with a SHA-256 file (milestone C16, 2026-11-23).

Layer: outside the product (distribution tooling). Standard library only; it runs `pip`, `clang`, `codesign` and `ditto`, which are on a
Mac with the command line tools. Nothing here needs an Apple Developer account: the default signature is the identity-less ("ad-hoc")
one that Apple silicon needs in order to run a program at all, and `docs/DISTRIBUTION.md` says what a Developer ID signature and
notarization would add, which is the project's step.

    python packaging/macos/build_app.py --wheel dist/dna_analysis_tool-2.0.0rc1+gabc1234-py3-none-any.whl \\
        --wheelhouse ~/wheelhouse --python-archive ~/Downloads/cpython-3.13.18+20261110-aarch64-apple-darwin-install_only_stripped.tar.gz \\
        --out ~/genomelens-build

THE APP is a folder (`GenomeLens.app`) holding: the relocatable Python of `pins.json`; every package of `requirements.lock`, installed
from the wheels in `--wheelhouse` with `--require-hashes` (a wheel whose hash is not in the lock is refused, and nothing is built
from source); the product wheel (the code tree, `genomelens_tree`); the licenses; and `Contents/MacOS/GenomeLens`, a 70-line C
program (`launcher.c`) that starts that Python on `-m genomelens`. The packages are put in with `pip install --target` and the
wheels' own platform tags, so the Python in the app is never run to build the app. The reference data (ClinVar and the rest) is not
in it: the first run downloads what the person agrees to, into `~/Library/Application Support/GenomeLens`.

THE SAME INPUTS BUILD THE SAME ZIP (2026-11-24). Every date in the app (the plist's build number, `BUILD.json`, each file's time, each zip entry's) comes
from one time: `SOURCE_DATE_EPOCH` if it is set, else the time of the commit being built, so a second build of that commit on the same toolchain gives a zip
with the same SHA-256 (`source_date_epoch()`); the zip is written by `write_zip` (sorted entries, one date, modes from the files; `ditto` stores each file's
times and the order the disk gives), and read back by `verify_zip` (unzipped with `ditto`, compared file by file, and its seal verified). The product wheel
is installed by name, not by path, so the app does not carry the folder it was built in. Build the wheel with the same `SOURCE_DATE_EPOCH` (its record
holds a build time).

WHAT IT CHECKS: the archive's SHA-256 against `pins.json`; that the installed packages are exactly the lock's; that every Mach-O file
in the app is arm64; that every one carries a signature that verifies (`codesign --verify --strict`); and that the bundle's seal
verifies. It writes `GenomeLens-<version>-macos-arm64.zip` and `.sha256` beside the app.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import os
import plistlib
import re
import shutil
import stat
import struct
import subprocess
import sys
import tarfile
import tempfile
import time
import urllib.request
import zipfile
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
PINS = HERE / "pins.json"
LICENSES = HERE / "python-licenses"                       # the texts of the libraries inside the pinned Python (`MANIFEST.json` says which)
APP_NAME = "GenomeLens"
#: The platform tags `pip` may match a wheel against (the oldest macOS the app runs on, upward); the lock's wheels are arm64 ones.
PLATFORMS = ("macosx_14_0_arm64", "macosx_13_0_arm64", "macosx_12_0_arm64", "macosx_11_0_arm64", "macosx_10_13_universal2",
             "macosx_10_9_universal2", "macosx_11_0_universal2", "macosx_12_0_universal2", "macosx_14_0_universal2")
_MACHO = {0xFEEDFACF, 0xCFFAEDFE, 0xCAFEBABE, 0xBEBAFECA, 0xFEEDFACE, 0xCEFAEDFE}
_ARM64 = 0x0100000C                                       # CPU_TYPE_ARM64
_WHEEL = re.compile(r"^(?P<name>[A-Za-z0-9_.]+)-(?P<version>[^-]+)-py3-none-any\.whl$")


class BuildError(RuntimeError):
    """The build stopped, and why."""


def pins() -> dict:
    return json.loads(PINS.read_text())


def sha256(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def fetch_python(destination: Path) -> Path:
    """Download the pinned Python archive (the one download of this build) into `destination`; returns its path."""
    pin = pins()["python"]
    target = destination / pin["file"]
    destination.mkdir(parents=True, exist_ok=True)
    # The host refuses Python's default user agent (HTTP 403), so the request names its client.
    request = urllib.request.Request(pin["url"], headers={"User-Agent": "genomelens-build"})
    with urllib.request.urlopen(request, timeout=300) as response, target.open("wb") as out:     # a fixed https address from pins.json
        shutil.copyfileobj(response, out)
    return target


def check_archive(archive: Path) -> None:
    pin = pins()["python"]
    if not archive.is_file():
        raise BuildError(f"no Python archive at {archive}")
    found = sha256(archive)
    if found != pin["sha256"]:
        raise BuildError(f"{archive.name} is not the pinned Python (SHA-256 {found}, pinned {pin['sha256']})")


def wheel_version(wheel: Path) -> tuple[str, str]:
    """(name, version) from a pure-Python wheel's file name; BuildError for anything else."""
    m = _WHEEL.match(wheel.name)
    if not m:
        raise BuildError(f"{wheel.name} is not a pure-Python wheel file name (name-version-py3-none-any.whl)")
    return m["name"], m["version"]


def macho_arches(path: Path) -> list[int] | None:
    """The CPU types of a Mach-O file (read from its header, never run), or None when the file is not one."""
    try:
        with path.open("rb") as fh:
            head = fh.read(8)
            if len(head) < 8:
                return None
            magic = struct.unpack(">I", head[:4])[0]
            if magic not in _MACHO:
                return None
            if magic in (0xCAFEBABE, 0xBEBAFECA):                 # a fat file: a list of architectures
                count = struct.unpack(">I", head[4:8])[0]
                if count > 8:                                     # a Java class file has the same magic; it has no 8 architectures
                    return None
                return [struct.unpack(">I", fh.read(20)[:4])[0] for _ in range(count)]
            little = magic in (0xCFFAEDFE, 0xCEFAEDFE)
            return [struct.unpack("<I" if little else ">I", head[4:8])[0]]
    except OSError:
        return None


def macho_files(root: Path) -> list[Path]:
    return sorted(p for p in root.rglob("*") if p.is_file() and not p.is_symlink() and macho_arches(p) is not None)


def public_version(version: str) -> str:
    """The version without the build's `+g<commit>` label: `2.0.0rc1+gabc1234` -> `2.0.0rc1`, what the app's file name and its notes say."""
    return version.split("+")[0]


def numeric_version(version: str) -> str:
    """The leading numbers of the version, up to three: `2.0.0rc1+gabc1234` -> `2.0.0`. macOS wants `CFBundleShortVersionString` to be integers separated
    by periods, so a release candidate's `rc1` goes in the app's own `GenomeLensVersion` key instead."""
    match = re.match(r"\d+(?:\.\d+){0,2}", version)
    if not match:
        raise BuildError(f"{version!r} does not start with a release number")
    return match.group(0)


def info_plist(version: str, build: str) -> bytes:
    template = (HERE / "Info.plist.in").read_text()
    text = (template.replace("@IDENTIFIER@", pins()["bundle_identifier"]).replace("@VERSION@", numeric_version(version))
            .replace("@FULL_VERSION@", public_version(version)).replace("@BUILD@", build).replace("@MINIMUM_MACOS@", pins()["minimum_macos"]))
    plistlib.loads(text.encode())                                 # it must parse
    return text.encode()


def source_date_epoch() -> tuple[int, str]:
    """(seconds, where they came from): `SOURCE_DATE_EPOCH` (the convention of reproducible builds), else the time of the commit being built; only
    when neither exists, the clock, and then the build says it is not repeatable."""
    value = os.environ.get("SOURCE_DATE_EPOCH", "").strip()
    if value.isdigit():
        return int(value), "SOURCE_DATE_EPOCH"
    done = subprocess.run(["git", "-C", str(ROOT), "log", "-1", "--format=%ct"], capture_output=True, text=True, check=False)
    if done.returncode == 0 and done.stdout.strip().isdigit():
        return int(done.stdout.strip()), "commit"
    return int(time.time()), "clock"


def normalize_times(app: Path, epoch: int) -> None:
    """Give every file, folder and link of the app the same modification time (children before their folders). A signature does not cover
    times, so the seal still verifies."""
    for path in sorted(app.rglob("*"), key=lambda p: len(p.parts), reverse=True):
        os.utime(path, (epoch, epoch), follow_symlinks=False)
    os.utime(app, (epoch, epoch))


def write_zip(app: Path, zip_path: Path, epoch: int) -> None:
    """A zip of `app` (its own folder name first, as `ditto --keepParent` makes) that depends only on the app's files: entries in path order, one date
    (the zip format cannot hold one before 1980), permissions only as executable or not, symbolic links stored as links, no user, group or extra field."""
    stamp = time.gmtime(max(epoch, 315532800))[:6]
    base = app.parent
    paths = sorted([app, *app.rglob("*")], key=lambda p: p.relative_to(base).parts)
    with zipfile.ZipFile(zip_path, "w", compression=zipfile.ZIP_DEFLATED, compresslevel=6) as zf:
        for path in paths:
            name = path.relative_to(base).as_posix()
            mode = path.lstat().st_mode
            if stat.S_ISLNK(mode):
                info, data = zipfile.ZipInfo(name, date_time=stamp), os.fsencode(os.readlink(path))
                info.external_attr = (stat.S_IFLNK | 0o755) << 16
            elif stat.S_ISDIR(mode):
                info, data = zipfile.ZipInfo(name + "/", date_time=stamp), b""
                info.external_attr = ((stat.S_IFDIR | 0o755) << 16) | 0x10
            else:
                info, data = zipfile.ZipInfo(name, date_time=stamp), path.read_bytes()
                info.external_attr = (stat.S_IFREG | (0o755 if mode & 0o111 else 0o644)) << 16
                info.compress_type = zipfile.ZIP_DEFLATED
            info.create_system = 3                                    # Unix: the permissions above are read as such
            zf.writestr(info, data, compress_type=info.compress_type, compresslevel=6)


def tree_listing(root: Path) -> dict[str, tuple]:
    """Every path under `root` (and `root` itself), as {relative path: (kind, executable, SHA-256 or link target)}."""
    listing: dict[str, tuple] = {}
    for path in [root, *root.rglob("*")]:
        rel = path.relative_to(root.parent).as_posix()
        mode = path.lstat().st_mode
        if stat.S_ISLNK(mode):
            listing[rel] = ("link", False, os.readlink(path))
        elif stat.S_ISDIR(mode):
            listing[rel] = ("dir", False, "")
        else:
            listing[rel] = ("file", bool(mode & 0o100), sha256(path))
    return listing


def verify_zip(zip_path: Path, app: Path, *, seal: bool = True) -> int:
    """Unzip the zip the way macOS does (`ditto -x -k`) into a folder of its own, and check that what comes out is the app: the same paths, kinds, links,
    executable bits and file contents, and (with `seal`) a seal that verifies. Returns the number of paths compared; BuildError otherwise."""
    with tempfile.TemporaryDirectory(prefix="genomelens-unzip-") as folder:
        run(["ditto", "-x", "-k", str(zip_path), folder])
        copy = Path(folder) / app.name
        if not copy.is_dir():
            raise BuildError(f"{zip_path.name} does not unpack to {app.name}")
        a, b = tree_listing(app), tree_listing(copy)
        if a != b:
            diff = sorted(k for k in set(a) | set(b) if a.get(k) != b.get(k))
            raise BuildError(f"the unzipped app is not the app that was zipped: {len(diff)} differences, first {diff[:5]}")
        if seal:
            run(["codesign", "--verify", "--deep", "--strict", str(copy)])
    return len(a)


def run(command: list[str], **kwargs) -> subprocess.CompletedProcess:
    done = subprocess.run(command, capture_output=True, text=True, **kwargs)
    if done.returncode:
        raise BuildError(f"{' '.join(command[:4])} ... failed ({done.returncode}):\n{(done.stdout + done.stderr)[-2000:]}")
    return done


def unpack_python(archive: Path, resources: Path) -> None:
    resources.mkdir(parents=True, exist_ok=True)
    try:
        with tarfile.open(archive, "r:gz") as tar:
            tar.extractall(resources, filter="data")              # no link out of the folder, no special file, no absolute path
    except (tarfile.TarError, OSError) as e:
        raise BuildError(f"the Python archive cannot be unpacked safely: {e}") from e
    if not (resources / "python" / "bin" / f"python{pins()['python']['version'].rsplit('.', 1)[0]}").is_file():
        raise BuildError("the archive does not hold python/bin/python3.13")


def install_packages(site: Path, wheelhouse: Path, wheel: Path, lock: Path) -> None:
    """The locked packages and then the product wheel, into the app's own site-packages, without running the app's Python."""
    platform_args = [a for p in PLATFORMS for a in ("--platform", p)]
    base = [sys.executable, "-m", "pip", "install", "--target", str(site), "--no-index", "--no-deps", "--only-binary", ":all:",
            "--implementation", "cp", "--python-version", "3.13", "--abi", "cp313", "--disable-pip-version-check", "--no-compile", *platform_args]
    run([*base, "--find-links", str(wheelhouse), "--require-hashes", "-r", str(lock)])
    name, version = wheel_version(wheel)           # by name, not by path: a path install records where the wheel was (direct_url.json)
    run([*base, "--find-links", str(wheel.parent), f"{name}=={version}"])


def locked_names(lock: Path) -> set[str]:
    return {m.group(1).lower().replace("_", "-") for m in re.finditer(r"^([A-Za-z0-9_.-]+)==", lock.read_text(), re.M)}


def installed_names(site: Path) -> set[str]:
    return {re.sub(r"-[^-]+\.dist-info$", "", p.name).lower().replace("_", "-") for p in site.glob("*.dist-info")}


def sign_all(app: Path, identity: str) -> int:
    """Sign every Mach-O file of the app inside out, then the app; return how many files were signed."""
    files = macho_files(app)
    for path in files:
        arches = macho_arches(path) or []
        if _ARM64 not in arches:
            raise BuildError(f"{path.relative_to(app)} has no arm64 code; this build is for Apple silicon")
        path.chmod(path.stat().st_mode | 0o200)
        run(["codesign", "--force", "--sign", identity, "--timestamp=none", str(path)])
    run(["codesign", "--force", "--sign", identity, "--timestamp=none", str(app)])
    return len(files)


def verify_all(app: Path) -> None:
    for path in macho_files(app):
        run(["codesign", "--verify", "--strict", str(path)])
    run(["codesign", "--verify", "--deep", "--strict", "--verbose=2", str(app)])


def python_licenses(root: Path | None = None) -> dict:
    """The manifest of the licenses that travel with the app's Python, after checking it against the pinned archive and the texts beside it.

    It is for one archive (the pin's SHA-256: a different Python needs it derived again, `docs/DISTRIBUTION.md`, "Licenses to carry"); every text
    it names must be there and be the one whose SHA-256 it records; and no text may sit beside it unnamed. A license that is not accounted for
    stops the build, because the app is not to leave the project's machines without the texts of what it holds."""
    root = root or LICENSES
    manifest = json.loads((root / "MANIFEST.json").read_text())
    if manifest["for_python_archive_sha256"] != pins()["python"]["sha256"]:
        raise BuildError("the licenses in packaging/macos/python-licenses are for a different Python archive than the pinned one; "
                         "derive them again (docs/DISTRIBUTION.md, 'Licenses to carry')")
    entries = [manifest["python"], *manifest["libraries"]]
    for entry in entries:
        path = root / entry["file"]
        if not path.is_file():
            raise BuildError(f"license text missing: {path}")
        if sha256(path) != entry["sha256"]:
            raise BuildError(f"{entry['file']} is not the text the manifest names (its SHA-256 differs)")
    stray = sorted({p.name for p in root.glob("*.license")} - {e["file"] for e in entries})
    if stray:
        raise BuildError(f"license texts that the manifest does not name: {stray}")
    return manifest


def python_notice(manifest: dict) -> str:
    """The section of the notices (and the folder's index) that says what the app's Python holds besides Python: library, version,
    license, the modules that use it, and the file with its text."""
    derived = manifest["derived_from"]
    rows = [(manifest["python"]["name"], manifest["python"]["version"], manifest["python"]["spdx"], "the interpreter", manifest["python"]["file"])]
    rows += [(lib["name"], lib["version"] or "not reported", lib["spdx"], ", ".join(lib["used_by"]), lib["file"]) for lib in manifest["libraries"]]
    lines = ["## Inside the app's own Python", "",
             f"The Python in this app is a build of the {derived['project']} project (release {derived['release']}). Besides Python it holds the libraries "
             "below, which are part of the app. Their license texts are in `licenses/python/` (inside the app's `Resources` folder), copied unchanged from "
             "that project's license folder; `MANIFEST.json` there records each text's SHA-256 and where the list came from.", "",
             "| Library | Version | License | Used by | Text |", "|---|---|---|---|---|"]
    lines += [f"| {name} | {version} | {spdx} | {used} | `{file}` |" for name, version, spdx, used, file in rows]
    lines += ["", "What the Python links from macOS itself is not in the app: " + "; ".join(manifest["not_shipped"]) + ".", ""]
    return "\n".join(lines)


#: The one sentence the LGPL asks of the terms a program is given under (libquadmath, which numpy and scipy bundle unmodified), appended to the app's copy of
#: `LICENSE`; the repository's own `LICENSE` is unchanged. The wording is a draft that no lawyer has reviewed (`docs/DISTRIBUTION.md`, "Licenses to carry").
LGPL_SENTENCE = ("Nothing in these terms limits your right to replace or modify the LGPL-licensed libraries named in THIRD_PARTY_NOTICES.md for your own use, "
                 "or to reverse engineer this software to the extent needed to debug such modifications.")


def app_license(text: str) -> str:
    """The app's copy of `LICENSE`: the repository's text, then the LGPL sentence under a heading that says the wording is a draft."""
    return (text.rstrip("\n") + "\n\nTerms for the LGPL-licensed libraries in this app (draft wording, not yet reviewed by a lawyer)\n\n"
            + LGPL_SENTENCE + "\n")


def stage_python_licenses(resources: Path, root: Path | None = None) -> str:
    """Copy the verified license texts, their manifest and an index into `Resources/licenses/python/`; return the notice section."""
    root = root or LICENSES
    manifest = python_licenses(root)
    target = resources / "licenses" / "python"
    target.mkdir(parents=True, exist_ok=True)
    for entry in [manifest["python"], *manifest["libraries"]]:
        shutil.copyfile(root / entry["file"], target / entry["file"])
    shutil.copyfile(root / "MANIFEST.json", target / "MANIFEST.json")
    section = python_notice(manifest)
    (target / "INDEX.md").write_text(section)
    return section


def build(wheel: Path, wheelhouse: Path, archive: Path, out: Path, identity: str = "-", lock: Path | None = None,
          notices: Path | None = None) -> dict:
    started = time.monotonic()
    epoch, basis = source_date_epoch()
    lock, notices = lock or ROOT / "requirements.lock", notices or ROOT / "THIRD_PARTY_NOTICES.md"
    name, version = wheel_version(wheel)
    check_archive(archive)
    app = out / f"{APP_NAME}.app"
    shutil.rmtree(app, ignore_errors=True)
    contents = app / "Contents"
    for sub in ("MacOS", "Resources"):
        (contents / sub).mkdir(parents=True)
    resources = contents / "Resources"
    unpack_python(archive, resources)
    site = resources / "python" / "lib" / "python3.13" / "site-packages"
    install_packages(site, wheelhouse, wheel, lock)
    missing = locked_names(lock) - installed_names(site)
    if missing:
        raise BuildError(f"locked packages missing from the app: {sorted(missing)}")
    (site / "bin").exists() and shutil.rmtree(site / "bin")       # console scripts of the wheels: the launcher is the entry point
    (contents / "Info.plist").write_bytes(info_plist(version, str(epoch)))
    run(["clang", "-arch", "arm64", "-O2", "-Wall", f"-mmacosx-version-min={pins()['minimum_macos']}", str(HERE / "launcher.c"),
         "-o", str(contents / "MacOS" / APP_NAME)])
    for source, target in ((notices, "THIRD_PARTY_NOTICES.md"), (HERE / "README-FIRST.md", "README-FIRST.txt")):
        shutil.copyfile(source, resources / target)
    (resources / "LICENSE").write_text(app_license((ROOT / "LICENSE").read_text(encoding="utf-8")), encoding="utf-8")
    shutil.copyfile(resources / "python" / "lib" / "python3.13" / "LICENSE.txt", resources / "PYTHON-LICENSE.txt")
    section = stage_python_licenses(resources)                    # the texts of the libraries the Python holds, and a section for the notices
    with (resources / "THIRD_PARTY_NOTICES.md").open("a") as handle:
        handle.write("\n" + section)
    # What the app says about itself is written BEFORE it is signed: a file added afterwards breaks the seal. (The zip's own hash
    # cannot be in it, and is in `build-record.json` beside the app.)
    (resources / "BUILD.json").write_text(json.dumps({
        "wheel": wheel.name, "wheel_sha256": sha256(wheel), "python": pins()["python"]["version"],
        "python_archive_sha256": pins()["python"]["sha256"], "locked_packages": len(locked_names(lock)),
        "identity": "ad-hoc" if identity == "-" else identity, "built": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime(epoch)),
        "built_from": basis}, indent=2) + "\n")
    signed = sign_all(app, identity)
    verify_all(app)
    normalize_times(app, epoch)
    shutil.copyfile(HERE / "README-FIRST.md", out / "README-FIRST.txt")      # kept as .md in the repository (git ignores *.txt), shipped as plain text
    archive_name = f"{APP_NAME}-{public_version(version)}-macos-arm64.zip"
    zip_path = out / archive_name
    zip_path.unlink(missing_ok=True)
    write_zip(app, zip_path, epoch)
    unzipped = verify_zip(zip_path, app)                          # what a person gets by unzipping is this app, and its seal verifies
    digest = sha256(zip_path)
    (out / f"{archive_name}.sha256").write_text(f"{digest}  {archive_name}\n")
    size = sum(p.stat().st_size for p in app.rglob("*") if p.is_file())
    record = {"app": str(app), "zip": str(zip_path), "zip_sha256": digest, "zip_bytes": zip_path.stat().st_size, "app_bytes": size,
              "wheel": wheel.name, "wheel_sha256": sha256(wheel), "python": pins()["python"]["version"],
              "python_archive_sha256": pins()["python"]["sha256"], "locked_packages": len(locked_names(lock)), "mach_o_files_signed": signed,
              "identity": "ad-hoc" if identity == "-" else identity, "seconds": round(time.monotonic() - started, 1), "name": name,
              "source_date_epoch": epoch, "epoch_from": basis, "repeatable": basis != "clock", "unzipped_paths_checked": unzipped}
    (out / "build-record.json").write_text(json.dumps(record, indent=2) + "\n")
    verify_all(app)                                               # nothing written after the seal: it still verifies
    return record


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--wheel", type=Path, required=True, help="the product wheel (python -m build --wheel, or pip wheel --no-deps .)")
    ap.add_argument("--wheelhouse", type=Path, required=True, help="a folder of the wheels requirements.lock names (pip download --require-hashes)")
    ap.add_argument("--python-archive", type=Path, help="the pinned Python archive; without it the pinned address is downloaded")
    ap.add_argument("--out", type=Path, required=True)
    ap.add_argument("--identity", default="-", help="codesign identity; the default is the ad-hoc one, which needs no account")
    args = ap.parse_args(argv)
    try:
        archive = args.python_archive or fetch_python(args.out / "downloads")
        record = build(args.wheel, args.wheelhouse, archive, args.out, args.identity)
    except BuildError as e:
        print(f"build stopped: {e}", file=sys.stderr)
        return 1
    print(f"{record['app']}: {record['app_bytes'] / 1e6:.0f} MB, {record['mach_o_files_signed']} Mach-O files signed ({record['identity']})")
    print(f"{record['zip']}: {record['zip_bytes'] / 1e6:.0f} MB, SHA-256 {record['zip_sha256']}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
