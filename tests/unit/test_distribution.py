# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Distribution (milestone C16, 2026-11-23): the unsigned macOS app, the local CI gate and the workflow file.

What is pinned here, without building the app (the build is a separate, heavy step that `packaging/macos/prove_app.py` proves by running it):

* the pins: the one download of the build is an https address, with a SHA-256 and a size, and an archive that is not the pinned one is
  refused; a tarball cannot write outside its folder;
* the launcher, compiled here and run against a stand-in "Python" (a shell script of this test, not a downloaded program): it finds the
  Python beside itself even through a symbolic link, runs `-m genomelens` with the arguments given (`web` with none), sets the home and the
  bytecode cache outside the app, clears PYTHONHOME and PYTHONPATH, and says so and exits 127 when its Python is missing;
* the build: Mach-O files are recognized by their header and never run, the platform tags and the installer's flags are the ones that
  install by hash without running the app's Python, nothing in it requires an Apple account (the identity defaults to the ad-hoc one,
  and nothing notarizes), and the guide says what the author must supply for a Developer ID signature;
* the local CI gate: its steps are the workflow's, each names a script or module that exists, a failing step fails the run, a missing
  tool is `skipped` and never a pass, and the report is written;
* the workflow file parses, holds the new jobs, and uses no secret.
"""
from __future__ import annotations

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
import textwrap
import time
import zipfile
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "packaging" / "macos"))
import build_app as ba  # noqa: E402

from tools.dev import gate as ci  # noqa: E402

# ── the pins and the archive ─────────────────────────────────────────────────────────────────────────────────────────

def test_the_one_download_is_pinned_by_address_checksum_and_size():
    pin = ba.pins()["python"]
    assert pin["url"].startswith("https://") and re.fullmatch(r"[0-9a-f]{64}", pin["sha256"]) and isinstance(pin["bytes"], int)
    assert pin["file"] in pin["url"].replace("%2B", "+") and "aarch64-apple-darwin" in pin["file"] and pin["version"].startswith("3.13.")
    assert ba.pins()["minimum_macos"] == "14.0" and ba.pins()["bundle_identifier"].startswith("local.")      # claims no real domain


def test_an_archive_that_is_not_the_pinned_one_is_refused(tmp_path):
    wrong = tmp_path / "python.tar.gz"
    wrong.write_bytes(b"not the pinned python")
    with pytest.raises(ba.BuildError, match="not the pinned Python"):
        ba.check_archive(wrong)
    with pytest.raises(ba.BuildError, match="no Python archive"):
        ba.check_archive(tmp_path / "missing.tar.gz")


def test_a_python_archive_cannot_write_outside_its_folder_or_lack_the_interpreter(tmp_path):
    escape = tmp_path / "escape.tar.gz"
    with tarfile.open(escape, "w:gz") as tar:
        info = tarfile.TarInfo("../evil.txt")
        info.size = 1
        import io
        tar.addfile(info, io.BytesIO(b"x"))
    with pytest.raises(ba.BuildError, match="unpacked safely"):
        ba.unpack_python(escape, tmp_path / "res")
    assert not (tmp_path / "evil.txt").exists()
    empty = tmp_path / "empty.tar.gz"
    with tarfile.open(empty, "w:gz"):
        pass
    with pytest.raises(ba.BuildError, match="python/bin/python3.13"):
        ba.unpack_python(empty, tmp_path / "res2")


# ── the licenses of what the app's Python holds ──────────────────────────────────────────────────────────────────────

#: The licenses that are acceptable for a library inside a program that is not released under them: permissive, no copyleft.
_PERMISSIVE = {"Apache-2.0", "MIT", "BSD-2-Clause", "BSD-3-Clause", "0BSD", "bzip2-1.0.6", "TCL (the Tcl/Tk license)",
               "public domain"}


def test_the_licenses_of_the_pythons_libraries_are_for_the_pinned_archive_and_every_text_is_the_one_named():
    manifest = ba.python_licenses()                                  # raises when the archive, a text or a hash is not right
    assert manifest["for_python_archive_sha256"] == ba.pins()["python"]["sha256"]
    names = {lib["name"] for lib in manifest["libraries"]}
    assert {"OpenSSL", "SQLite", "Expat", "libffi", "libmpdec (mpdecimal)", "bzip2", "Tcl/Tk"} <= names     # what the build record names
    modules = {m for lib in manifest["libraries"] for m in lib["used_by"]}
    assert {"_ssl", "_hashlib", "_sqlite3", "pyexpat", "_ctypes", "_decimal", "_bz2", "_lzma", "_uuid", "_tkinter"} <= modules
    assert manifest["derived_from"]["archive_sha256"] != manifest["for_python_archive_sha256"]       # the full archive is the source of the list
    assert manifest["python"]["version"] == ba.pins()["python"]["version"]


def test_every_library_text_is_permissive_and_none_is_copyleft():
    manifest = ba.python_licenses()
    for lib in manifest["libraries"]:
        assert lib["spdx"] in _PERMISSIVE, lib
        text = (ba.LICENSES / lib["file"]).read_text()
        assert not re.search(r"GNU (Lesser |Library )?General Public License", text), lib["file"]
        assert len(text.strip()) > 400, lib["file"]                  # a real text, not a stub


def test_a_changed_missing_or_unnamed_license_text_or_another_python_stops_the_build(tmp_path, monkeypatch):
    def copy(name):
        folder = tmp_path / name
        shutil.copytree(ba.LICENSES, folder)
        return folder

    changed = copy("changed")
    (changed / "sqlite.license").write_text("Public domain, probably.\n")
    with pytest.raises(ba.BuildError, match="sqlite.license is not the text the manifest names"):
        ba.python_licenses(changed)
    missing = copy("missing")
    (missing / "openssl-3.license").unlink()
    with pytest.raises(ba.BuildError, match="license text missing"):
        ba.python_licenses(missing)
    stray = copy("stray")
    (stray / "readline.license").write_text("GNU General Public License\n")
    with pytest.raises(ba.BuildError, match="readline.license"):
        ba.python_licenses(stray)
    real = ba.pins()
    monkeypatch.setattr(ba, "pins", lambda: {**real, "python": {**real["python"], "sha256": "0" * 64}})
    with pytest.raises(ba.BuildError, match="different Python archive"):
        ba.python_licenses()


def test_the_texts_a_manifest_and_an_index_go_into_the_app_and_the_notices_get_the_section(tmp_path):
    section = ba.stage_python_licenses(tmp_path)
    folder = tmp_path / "licenses" / "python"
    manifest = json.loads((folder / "MANIFEST.json").read_text())
    for entry in [manifest["python"], *manifest["libraries"]]:
        assert (folder / entry["file"]).read_bytes() == (ba.LICENSES / entry["file"]).read_bytes()       # copied unchanged
    index = (folder / "INDEX.md").read_text()
    assert index == section and section.startswith("## Inside the app's own Python")
    for needed in ("OpenSSL | 3.", "SQLite | 3.", "| libffi | not reported |", "`tcl.license`", "libedit and ncurses", "SHA-256"):
        assert needed in section, needed
    assert sorted(p.name for p in folder.iterdir() if p.suffix == ".license") == sorted({e["file"] for e in [manifest["python"], *manifest["libraries"]]})


def test_the_build_writes_the_licenses_into_the_app_and_its_notices_before_it_signs():
    source = (ROOT / "packaging" / "macos" / "build_app.py").read_text()
    build = source[source.index("def build("):]
    assert 0 < build.index("stage_python_licenses(resources)") < build.index("signed = sign_all(app, identity)")
    assert build.index('(resources / "THIRD_PARTY_NOTICES.md").open("a")') < build.index("signed = sign_all(app, identity)")
    assert 0 < build.index("app_license(") < build.index("signed = sign_all(app, identity)")           # the app's LICENSE is written before the seal
    guide = (ROOT / "docs" / "DISTRIBUTION.md").read_text()
    for needed in ("python-licenses/MANIFEST.json", "licenses/python/", "PYTHON.json", "-full.tar.zst", "libquadmath"):
        assert needed in guide, needed


def test_the_apps_license_is_the_repositorys_text_and_the_lgpl_sentence_the_guide_quotes():
    """The LGPL sentence (libquadmath) goes into the app's copy of LICENSE; the repository's own LICENSE is not touched."""
    text = (ROOT / "LICENSE").read_text(encoding="utf-8")
    app = ba.app_license(text)
    assert app.startswith(text.rstrip("\n") + "\n\n") and app.endswith(ba.LGPL_SENTENCE + "\n")      # the repository's words first, the sentence last
    assert "draft wording" in app and "THIRD_PARTY_NOTICES.md" in ba.LGPL_SENTENCE
    guide = " ".join((ROOT / "docs" / "DISTRIBUTION.md").read_text().split())
    assert ba.LGPL_SENTENCE in guide                                                              # one wording, in the code and in the guide
    assert "LGPL" not in text and ba.app_license("x\n").count(ba.LGPL_SENTENCE) == 1               # the repository's LICENSE does not carry it; the app's carries it once


# ── the same inputs build the same zip ───────────────────────────────────────────────────────────────────────────────

def _fake_app(root: Path, *, backwards: bool = False, skew: int = 0) -> Path:
    """A small app-shaped folder: an executable, a data file, a symbolic link, an empty folder. `backwards` makes them in the other order and `skew`
    gives every file another modification time, which is all that two real builds of one commit differ in."""
    app = root / "Fake.app"
    things = [("file", "Contents/MacOS/run", b"#!/bin/sh\n"), ("dir", "Contents/Resources/empty", b""),
              ("file", "Contents/Resources/data.txt", b"data\n"), ("link", "Contents/Resources/link", b"data.txt")]
    for kind, rel, content in (things[::-1] if backwards else things):
        path = app / rel
        path.parent.mkdir(parents=True, exist_ok=True)
        if kind == "dir":
            path.mkdir(exist_ok=True)
        elif kind == "link":
            path.symlink_to(content.decode())
        else:
            path.write_bytes(content)
    (app / "Contents" / "MacOS" / "run").chmod(0o755)
    ba.normalize_times(app, 1_700_000_000 + skew)
    return app


def test_the_same_files_zip_to_the_same_bytes_whatever_their_times_and_the_order_they_were_made_in(tmp_path):
    a = _fake_app(tmp_path / "one")
    b = _fake_app(tmp_path / "two", backwards=True, skew=12_345)
    ba.write_zip(a, tmp_path / "a.zip", 1_700_000_000)
    ba.write_zip(b, tmp_path / "b.zip", 1_700_000_000)
    assert (tmp_path / "a.zip").read_bytes() == (tmp_path / "b.zip").read_bytes()
    with zipfile.ZipFile(tmp_path / "a.zip") as zf:
        names = zf.namelist()
        assert names == sorted(names, key=lambda n: tuple(n.rstrip("/").split("/")))             # tree order: a folder, then what is in it
        assert names[0] == "Fake.app/" and "Fake.app/Contents/Resources/link" in names
        assert {i.date_time for i in zf.infolist()} == {(2023, 11, 14, 22, 13, 20)}            # one date for every entry
        info = {i.filename: i for i in zf.infolist()}
        assert info["Fake.app/Contents/MacOS/run"].external_attr >> 16 == stat.S_IFREG | 0o755
        assert info["Fake.app/Contents/Resources/data.txt"].external_attr >> 16 == stat.S_IFREG | 0o644
        link = info["Fake.app/Contents/Resources/link"]
        assert stat.S_ISLNK(link.external_attr >> 16) and zf.read(link) == b"data.txt"          # a link stays a link
        assert all(i.create_system == 3 and not i.extra for i in zf.infolist())
    (a / "Contents" / "Resources" / "data.txt").write_text("other\n")
    ba.write_zip(a, tmp_path / "c.zip", 1_700_000_000)
    assert (tmp_path / "c.zip").read_bytes() != (tmp_path / "a.zip").read_bytes()               # a different file is a different zip
    ba.write_zip(a, tmp_path / "old.zip", 0)                                                      # the zip format cannot hold a date before 1980
    with zipfile.ZipFile(tmp_path / "old.zip") as zf:
        assert {i.date_time[0] for i in zf.infolist()} == {1980}


def test_what_ditto_unpacks_is_the_app_that_was_zipped_and_a_difference_is_caught(tmp_path):
    if not shutil.which("ditto"):
        pytest.skip("ditto is a macOS tool")
    app = _fake_app(tmp_path)
    zip_path = tmp_path / "app.zip"
    ba.write_zip(app, zip_path, 1_700_000_000)
    assert ba.verify_zip(zip_path, app, seal=False) == 8                                          # the app, Contents, MacOS, run, Resources, empty, data, link
    (app / "Contents" / "Resources" / "data.txt").write_text("changed after zipping\n")
    with pytest.raises(ba.BuildError, match="not the app that was zipped"):
        ba.verify_zip(zip_path, app, seal=False)
    (app / "Contents" / "Resources" / "data.txt").write_text("data\n")
    (app / "Contents" / "MacOS" / "run").chmod(0o644)                                              # an executable that lost its bit
    with pytest.raises(ba.BuildError, match="not the app that was zipped"):
        ba.verify_zip(zip_path, app, seal=False)


def test_every_path_of_the_app_gets_the_one_time_and_a_link_is_not_followed(tmp_path):
    app = _fake_app(tmp_path)
    outside = tmp_path / "outside.txt"
    outside.write_text("x")
    os.utime(outside, (5, 5))
    (app / "Contents" / "Resources" / "out").symlink_to(outside)
    ba.normalize_times(app, 1_600_000_000)
    for path in [app, *app.rglob("*")]:
        assert int(path.lstat().st_mtime) == 1_600_000_000, path
    assert int(outside.stat().st_mtime) == 5                                                       # what a link points at is not touched


def test_the_build_time_comes_from_the_environment_then_the_commit_and_only_then_the_clock(monkeypatch):
    monkeypatch.setenv("SOURCE_DATE_EPOCH", "1700000000")
    assert ba.source_date_epoch() == (1_700_000_000, "SOURCE_DATE_EPOCH")
    monkeypatch.setenv("SOURCE_DATE_EPOCH", "not a number")
    monkeypatch.delenv("SOURCE_DATE_EPOCH")
    real = subprocess.run
    monkeypatch.setattr(ba.subprocess, "run", lambda cmd, **k: subprocess.CompletedProcess(cmd, 0, stdout="1699999999\n", stderr=""))
    assert ba.source_date_epoch() == (1_699_999_999, "commit")
    monkeypatch.setattr(ba.subprocess, "run", lambda cmd, **k: subprocess.CompletedProcess(cmd, 128, stdout="", stderr="not a git repository"))
    epoch, basis = ba.source_date_epoch()
    assert basis == "clock" and abs(epoch - time.time()) < 5
    monkeypatch.setattr(ba.subprocess, "run", real)


def test_the_product_wheel_is_installed_by_name_so_the_app_does_not_carry_the_folder_it_was_built_in(tmp_path, monkeypatch):
    commands = []
    monkeypatch.setattr(ba, "run", lambda command, **k: commands.append(command))
    wheel = tmp_path / "some build folder" / "dna_analysis_tool-2.0.0rc1+gabc1234-py3-none-any.whl"
    ba.install_packages(tmp_path / "site", tmp_path / "wheelhouse", wheel, tmp_path / "requirements.lock")
    last = commands[-1]
    assert last[-1] == "dna_analysis_tool==2.0.0rc1+gabc1234" and not any(str(a).endswith(".whl") for a in last)
    assert last[last.index("--find-links") + 1] == str(wheel.parent) and "--no-index" in last and "--no-deps" in last
    assert "--require-hashes" in commands[0] and "--require-hashes" not in last                    # the locked packages are by hash; the product wheel is ours


def test_the_build_zips_with_write_zip_after_it_has_set_the_times_and_never_with_ditto():
    source = (ROOT / "packaging" / "macos" / "build_app.py").read_text()
    build = source[source.index("def build("):]
    assert '"ditto", "-c"' not in source and "write_zip(app, zip_path, epoch)" in build
    assert build.index("normalize_times(app, epoch)") < build.index("write_zip(app, zip_path, epoch)") < build.index("verify_zip(zip_path, app)")
    assert build.index("signed = sign_all(app, identity)") < build.index("normalize_times(app, epoch)")


# ── reading what is built, never running it ──────────────────────────────────────────────────────────────────────────

def test_mach_o_files_are_recognized_by_their_header_and_a_java_class_file_is_not(tmp_path):
    arm = tmp_path / "arm"
    arm.write_bytes(struct.pack("<II", 0xFEEDFACF, 0x0100000C) + b"\0" * 24)
    intel = tmp_path / "intel"
    intel.write_bytes(struct.pack("<II", 0xFEEDFACF, 0x01000007) + b"\0" * 24)
    fat = tmp_path / "fat"
    fat.write_bytes(struct.pack(">II", 0xCAFEBABE, 2) + struct.pack(">IIIII", 0x01000007, 3, 4096, 100, 12) + struct.pack(">IIIII", 0x0100000C, 0, 8192, 100, 14))
    java = tmp_path / "Thing.class"
    java.write_bytes(struct.pack(">IHH", 0xCAFEBABE, 0, 52) + b"\0" * 20)
    text = tmp_path / "script.sh"
    text.write_text("#!/bin/sh\necho hi\n")
    assert ba.macho_arches(arm) == [0x0100000C] and ba.macho_arches(intel) == [0x01000007]
    assert ba.macho_arches(fat) == [0x01000007, 0x0100000C] and ba.macho_arches(java) is None and ba.macho_arches(text) is None
    assert ba.macho_arches(tmp_path / "missing") is None
    assert [p.name for p in ba.macho_files(tmp_path)] == ["arm", "fat", "intel"]


def test_the_name_and_version_come_from_the_wheels_file_name_and_only_a_pure_python_wheel_is_taken(tmp_path):
    assert ba.wheel_version(Path("dna_analysis_tool-2.0.0rc1+gb7089022-py3-none-any.whl")) == ("dna_analysis_tool", "2.0.0rc1+gb7089022")
    assert ba.wheel_version(Path("dna_analysis_tool-2.0.0rc1+gabc.dirty-py3-none-any.whl"))[1] == "2.0.0rc1+gabc.dirty"
    for bad in ("numpy-2.5.5-cp313-cp313-macosx_14_0_arm64.whl", "x.tar.gz", "dna-analysis-tool-2.0.0rc1-py3-none-any.whl"):
        with pytest.raises(ba.BuildError):
            ba.wheel_version(Path(bad))


def test_the_packages_are_installed_by_hash_for_the_apps_own_python_without_running_it(tmp_path, monkeypatch):
    calls = []
    monkeypatch.setattr(ba, "run", lambda command, **k: calls.append(command))
    ba.install_packages(tmp_path / "site", tmp_path / "wheelhouse", tmp_path / "dist" / "w-1-py3-none-any.whl", ROOT / "requirements.lock")
    first, second = calls
    assert first[0] == sys.executable and first[1:4] == ["-m", "pip", "install"]            # the host's pip: the app's Python is not run
    for command in calls:
        assert {"--no-index", "--no-deps", "--target", "--platform", "--abi", "--implementation", "--python-version"} <= set(command)
        assert command[command.index("--only-binary") + 1] == ":all:" and "macosx_14_0_arm64" in command and "cp313" in command
    assert "--require-hashes" in first and ["-r", str(ROOT / "requirements.lock")] == first[-2:]
    assert str(tmp_path / "wheelhouse") in first and second[-1] == "w==1" and str(tmp_path / "dist") in second          # the product wheel by name, from its folder


def test_the_locked_package_names_match_what_an_install_leaves(tmp_path):
    names = ba.locked_names(ROOT / "requirements.lock")
    assert len(names) == 33 and {"numpy", "pandas", "scipy", "scikit-learn", "pysam", "statsmodels"} <= names
    site = tmp_path / "site"
    for n in ("numpy-2.5.5", "scikit_learn-1.9.1", "typing_extensions-4.16.0"):
        (site / f"{n}.dist-info").mkdir(parents=True)
    assert ba.installed_names(site) == {"numpy", "scikit-learn", "typing-extensions"}


def test_the_info_plist_parses_names_the_launcher_and_claims_no_real_domain():
    plist = plistlib.loads(ba.info_plist("2.0.0rc1+gabc1234", "1700000000"))
    assert plist["CFBundleExecutable"] == "GenomeLens" and plist["CFBundleShortVersionString"] == "2.0.0"      # macOS wants integers: no "rc1" here
    assert plist["GenomeLensVersion"] == "2.0.0rc1"                                                           # the release candidate's name, whole
    assert ba.info_plist("2.0.0", "1")  # a final release
    assert plistlib.loads(ba.info_plist("2.0.0", "1"))["GenomeLensVersion"] == "2.0.0"
    assert (ba.public_version("2.0.0rc1+gabc1234"), ba.numeric_version("2.0.0rc1+gabc1234"), ba.numeric_version("2.1")) == ("2.0.0rc1", "2.0.0", "2.1")
    with pytest.raises(ba.BuildError, match="release number"):
        ba.numeric_version("unknown")
    assert plist["CFBundleIdentifier"].startswith("local.") and plist["LSMinimumSystemVersion"] == "14.0"
    assert plist["LSArchitecturePriority"] == ["arm64"] and plist["CFBundleVersion"] == "1700000000"


# ── nothing here needs an Apple account ──────────────────────────────────────────────────────────────────────────────

def test_the_build_signs_ad_hoc_by_default_and_has_no_step_that_needs_an_apple_account():
    source = (ROOT / "packaging" / "macos" / "build_app.py").read_text()
    assert 'default="-"' in source and "def build(wheel: Path, wheelhouse: Path, archive: Path, out: Path, identity: str = \"-\"" in source
    for forbidden in ("notarytool", "stapler", "altool", "--options", "keychain", "APPLE_", "security find-identity"):
        assert forbidden not in source, forbidden
    workflow = (ROOT / ".github" / "workflows" / "ci.yml").read_text()
    assert "secrets." not in workflow and "APPLE_" not in workflow and "Developer ID Application" not in workflow


def test_nothing_is_written_into_the_app_after_it_is_signed():
    """The first build wrote BUILD.json after signing and the bundle's seal no longer verified ("file added"). Every write into the app
    comes before `sign_all`; after it, the build writes only beside the app (the zip, its checksum, the record) and verifies the seal."""
    source = (ROOT / "packaging" / "macos" / "build_app.py").read_text()
    build = source[source.index("def build("):]
    before, after = build.split("signed = sign_all(app, identity)")
    assert 'resources / "BUILD.json"' in before and "BUILD.json" not in after
    for line in after.splitlines():
        if any(call in line for call in ("write_text(", "write_bytes(", "copyfile(", "mkdir(")):
            assert "out /" in line or "zip_path" in line, line
    assert "verify_all(app)" in after


def test_the_guide_says_exactly_what_the_owner_must_supply_for_a_developer_id_signature():
    guide = (ROOT / "docs" / "DISTRIBUTION.md").read_text()
    for needed in ("Apple Developer Program", "D-U-N-S", "Developer ID Application", "notarytool store-credentials", "bundle identifier",
                   "team id", "stapler staple", "ad-hoc", "README-FIRST.txt", "xattr -dr com.apple.quarantine", "shasum -a 256",
                   "libquadmath", "GitHub Actions is not available", "tools.dev.gate"):
        assert needed in guide, needed
    first = (ROOT / "packaging" / "macos" / "README-FIRST.md").read_text()
    assert "right-click" in first.lower() and "xattr -dr com.apple.quarantine" in first and "SHA-256" in first
    assert "I already have this data" in first and "never writes into it" in first and "licenses/python/" in first


# ── the launcher ─────────────────────────────────────────────────────────────────────────────────────────────────────

pytestmark_clang = pytest.mark.skipif(shutil.which("clang") is None, reason="clang is not installed")


@pytest.fixture(scope="module")
def launcher(tmp_path_factory):
    if sys.platform != "darwin" or shutil.which("clang") is None:
        pytest.skip("the launcher is a macOS program; it needs clang on macOS")
    out = tmp_path_factory.mktemp("launcher")
    app = out / "Fake.app"
    (app / "Contents" / "MacOS").mkdir(parents=True)
    (app / "Contents" / "Resources" / "python" / "bin").mkdir(parents=True)
    subprocess.run(["clang", "-O2", "-Wall", "-Werror", str(ROOT / "packaging" / "macos" / "launcher.c"), "-o", str(app / "Contents" / "MacOS" / "GenomeLens")],
                   check=True, capture_output=True)
    fake = app / "Contents" / "Resources" / "python" / "bin" / "python3.13"
    fake.write_text(textwrap.dedent("""\
        #!/bin/sh
        printf 'ARGS:'; for a in "$@"; do printf ' [%s]' "$a"; done; printf '\\n'
        for v in GENOMELENS_HOME PYTHONPYCACHEPREFIX PYTHONNOUSERSITE PYTHONHOME PYTHONPATH; do printf '%s=%s\\n' "$v" "$(printenv $v)"; done
        """))
    fake.chmod(0o755)
    return app


def _run(launcher, *args, env=None, binary=None):
    base = {"PATH": "/usr/bin:/bin", "HOME": "/Users/someone"}
    done = subprocess.run([str(binary or launcher / "Contents" / "MacOS" / "GenomeLens"), *args], capture_output=True, text=True, env={**base, **(env or {})})
    return done.returncode, done.stdout, done.stderr


def test_with_no_argument_the_launcher_runs_the_local_page_and_passes_every_other_argument_on(launcher):
    code, out, _ = _run(launcher)
    assert code == 0 and "ARGS: [-m] [genomelens] [web]" in out
    code, out, _ = _run(launcher, "worker", "/a b/genome.txt", "--no-ai")
    assert "ARGS: [-m] [genomelens] [worker] [/a b/genome.txt] [--no-ai]" in out


def test_the_launcher_sets_the_home_and_the_cache_outside_the_app_and_clears_what_would_leak_in(launcher):
    _, out, _ = _run(launcher, "setup", env={"PYTHONHOME": "/elsewhere", "PYTHONPATH": "/also/elsewhere"})
    assert "GENOMELENS_HOME=/Users/someone/Library/Application Support/GenomeLens" in out
    assert "PYTHONPYCACHEPREFIX=/Users/someone/Library/Caches/GenomeLens/pycache" in out
    assert "PYTHONNOUSERSITE=1" in out and "PYTHONHOME=\n" in out and "PYTHONPATH=\n" in out
    _, out, _ = _run(launcher, env={"GENOMELENS_HOME": "/chosen/home", "PYTHONPYCACHEPREFIX": "/chosen/cache"})
    assert "GENOMELENS_HOME=/chosen/home" in out and "PYTHONPYCACHEPREFIX=/chosen/cache" in out


def test_the_launcher_finds_its_python_through_a_symbolic_link_and_says_so_when_it_is_missing(launcher, tmp_path):
    link = tmp_path / "GenomeLens-link"
    link.symlink_to(launcher / "Contents" / "MacOS" / "GenomeLens")
    code, out, _ = _run(launcher, binary=link)
    assert code == 0 and "[web]" in out
    broken = tmp_path / "Broken.app"
    shutil.copytree(launcher, broken, symlinks=True)
    (broken / "Contents" / "Resources" / "python" / "bin" / "python3.13").unlink()
    code, _, err = _run(broken)
    assert code == 127 and "the Python inside this app is missing" in err


# ── the local CI gate ────────────────────────────────────────────────────────────────────────────────────────────────

def test_the_local_gate_makes_the_workflows_checks_and_each_names_something_that_exists():
    chosen = ci.steps("core")
    names = [s.name for s in chosen]
    assert names == ["privacy", "gitignore", "lint", "types", "entry", "structure", "tests", "endtoend", "supply-chain", "docs", "wheel"]
    import importlib.util
    for s in chosen:
        for i, part in enumerate(s.command or []):
            if part == "-m" and i + 1 < len(s.command):
                assert importlib.util.find_spec(s.command[i + 1]) is not None, f"{s.name}: python -m {s.command[i + 1]}"
            if part.endswith(".py") and not part.startswith(("/", "-")):
                assert (ROOT / part).is_file(), f"{s.name}: {part}"


def test_the_repositorys_data_file_rules_hold_on_this_tree():
    ok, problems = ci.check_gitignore()
    assert ok, problems


def test_a_failing_step_fails_the_run_a_missing_tool_is_skipped_and_the_report_says_which(tmp_path, monkeypatch, capsys):
    py = sys.executable
    plan = [ci.Step("good", "passes", [py, "-c", "print('fine')"]), ci.Step("bad", "fails", [py, "-c", "import sys; print('boom'); sys.exit(3)"]),
            ci.Step("absent", "needs a tool", [py, "-c", "pass"], needs="no_such_module_anywhere")]
    monkeypatch.setattr(ci, "steps", lambda tier="core", out=ci.DEFAULT_OUT: plan)
    assert ci.main(["--out", str(tmp_path), "--tier", "smoke"]) == 1
    summary = json.loads(next(tmp_path.glob("ci-*.json")).read_text())
    by = {s["name"]: s for s in summary["steps"]}
    assert (by["good"]["status"], by["bad"]["status"], by["absent"]["status"]) == ("passed", "failed", "skipped")
    assert by["bad"]["exit_code"] == 3 and "boom" in by["bad"]["tail"][-1] and "no_such_module_anywhere" in by["absent"]["reason"]
    assert (summary["passed"], summary["failed"], summary["skipped"]) == (1, 1, 1) and summary["tier"] == "smoke"
    text = next(tmp_path.glob("ci-*.md")).read_text()
    assert "| bad | failed |" in text and "## bad: failed" in text and "boom" in text and "## good" not in text
    assert "FAILED: bad" in capsys.readouterr().out
    monkeypatch.setattr(ci, "steps", lambda tier="core", out=ci.DEFAULT_OUT: plan[:1])
    assert ci.main(["--out", str(tmp_path / "ok")]) == 0


def test_the_steps_can_be_chosen_and_an_unknown_name_is_refused(tmp_path, monkeypatch, capsys):
    assert ci.main(["--only", "nonsense", "--out", str(tmp_path)]) == 2 and "unknown step" in capsys.readouterr().err
    assert ci.main(["--skip", "nonsense", "--out", str(tmp_path)]) == 2
    assert ci.main(["--list", "--only", "lint,types"]) == 0
    listed = capsys.readouterr().out
    assert "lint" in listed and "types" in listed and "privacy" not in listed


# ── the workflow ─────────────────────────────────────────────────────────────────────────────────────────────────────

def test_the_workflow_parses_holds_the_new_jobs_and_every_script_it_runs_exists():
    yaml = pytest.importorskip("yaml")
    workflow = yaml.safe_load((ROOT / ".github" / "workflows" / "ci.yml").read_text())
    jobs = workflow["jobs"]
    assert {"tests", "lint", "dna-guard", "supply-chain", "docs", "macos-bundle"} <= set(jobs)
    assert jobs["macos-bundle"]["runs-on"] == "macos-26" and all("steps" in j for j in jobs.values())
    commands = "\n".join(str(step.get("run", "")) for job in jobs.values() for step in job["steps"])
    for path in re.findall(r"(?:python3?\s+)((?:tools|packaging)/[\w/.-]+\.py)", commands):
        assert (ROOT / path).is_file(), path
    for module in re.findall(r"python -m (tools\.[\w.]+)", commands):
        assert (ROOT / (module.replace(".", "/") + ".py")).is_file(), module
    for lock in re.findall(r"-r (requirements[\w.-]*\.lock)", commands):
        assert (ROOT / lock).is_file(), lock
    uses = [step["uses"] for job in jobs.values() for step in job["steps"] if "uses" in step]
    assert all(re.fullmatch(r"actions/[\w-]+@v\d+", u) for u in uses), uses                     # only GitHub's own actions
