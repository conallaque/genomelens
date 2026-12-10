# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The release is named v2.0 (decided by the author, 2026-11-24; not v1.12), and every place that names the current release agrees with the package version.

The package version is set in one place, `[tool.genomelens.build] base-version` in `pyproject.toml`, as a PEP 440 version: `2.0.0rc1` while v2.0 is in development, `2.0.0` at the
freeze, with the commit added as a local label when a build is made. What is pinned here: that version is a 2.0 release; the front page, `ARCHITECTURE.md` and the command's help
text say "v2.0 (in development)" while it is a pre-release and plain "v2.0" once it is final (so the freeze cannot leave "in development" behind, and a candidate cannot claim to
be final); the names the build makes from it (the app's file, its plist's two version fields) are derived from it, and the guide's examples use the same version; and the old 7.0.0 is
named nowhere that names the current version. `REPORT_VERSION` in `core/version.py` is the report's own format version and is not part of this: it is not read here.
"""
from __future__ import annotations

import re
import sys
import tomllib
from pathlib import Path

from packaging.version import Version

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "packaging" / "macos"))
import build_app as ba  # noqa: E402


def _version() -> Version:
    settings = tomllib.loads((ROOT / "pyproject.toml").read_text())["tool"]["genomelens"]["build"]
    return Version(settings["base-version"])


def _name(version: Version) -> str:
    """The name a reader sees: `v2.0 (in development)` for a candidate or development version, `v2.0` for a final release."""
    return f"v{version.major}.{version.minor}" + (" (in development)" if version.is_prerelease or version.is_devrelease else "")


def test_the_package_version_is_a_pep_440_release_of_the_release_the_owner_named():
    version = _version()
    assert (version.major, version.minor) == (2, 0), f"the owner named the release v2.0; the package says {version}"
    assert not version.local and str(version) == str(_version()), "the commit label is added by the build, not written in pyproject.toml"
    assert re.fullmatch(r"2\.0\.\d+((a|b|rc)\d+)?", str(version)), str(version)


def test_the_front_page_the_architecture_page_and_the_help_text_say_the_release_by_that_name():
    version, name = _version(), _name(_version())
    for path, where in (("README.md", 40), ("ARCHITECTURE.md", 30)):
        top = "\n".join((ROOT / path).read_text().splitlines()[:where])
        assert f"GenomeLens {name}" in top, f"{path} does not say 'GenomeLens {name}' in its first {where} lines"
        if not (version.is_prerelease or version.is_devrelease):
            assert "in development" not in top, f"{path} still says 'in development' for the final {version}"
    help_text = (ROOT / "cli.py").read_text()
    assert f"DNA analysis tool — {name}" in help_text
    assert "(in development)" not in help_text or version.is_prerelease or version.is_devrelease


def test_the_guides_examples_and_the_names_the_build_makes_use_the_same_version():
    version = _version()
    public = str(version)
    guide = (ROOT / "docs" / "DISTRIBUTION.md").read_text()
    for example in (f"GenomeLens-{public}-macos-arm64.zip", f"dna_analysis_tool-{public}+gabc1234-py3-none-any.whl", f"dna_analysis_tool-{public}+gabc1234.tar.gz"):
        assert example in guide, f"docs/DISTRIBUTION.md has no example named {example}"
    assert "decided by the owner, 2026-11-24" in guide and "not v1.12" in guide
    built = f"{public}+gabc1234"
    assert ba.public_version(built) == public and ba.numeric_version(built) == f"{version.major}.{version.minor}.{version.micro}"
    assert f"GenomeLens-{ba.public_version(built)}-macos-arm64.zip" in guide                      # the name build() gives the zip
    build = (ROOT / "packaging" / "macos" / "build_app.py").read_text()
    assert 'archive_name = f"{APP_NAME}-{public_version(version)}-macos-arm64.zip"' in build
    assert re.fullmatch(r"\d+(\.\d+){0,2}", ba.numeric_version(built))                              # what macOS accepts as CFBundleShortVersionString


def test_the_old_seven_point_zero_is_not_named_where_the_current_version_is_named():
    stale = re.compile(r"(?<![\d.])7\.0\.0(?![\d.])")
    places = ["pyproject.toml", "cli.py", "README.md", "ARCHITECTURE.md", "docs/DISTRIBUTION.md", "docs/PARTNER_API.md", "build_backend/genomelens_build.py",
              *[str(p.relative_to(ROOT)) for p in (ROOT / "packaging").rglob("*") if p.is_file() and p.suffix in {".py", ".md", ".json", ".in"}]]
    for path in places:
        assert not stale.search((ROOT / path).read_text()), f"{path} still names 7.0.0"
    # the history keeps its numbers: the changelog's old entries are what they were
    assert "## [7.0.0]" in (ROOT / "CHANGELOG.md").read_text()


def test_the_reports_cover_says_the_release_state_and_is_plain_v2_0_only_when_the_package_is_final():
    """The coordinator's decision on the project's delegation (2026-11-24): the cover says "v2.0 (release candidate)" now and "v2.0" at the January 2 freeze. The report's own format
    version (`REPORT_VERSION`) is a different thing and is not read here."""
    from core import version as release
    version = _version()
    pre = version.is_prerelease or version.is_devrelease
    assert f"{version.major}.{version.minor}" == release.RELEASE_NUMBER
    assert bool(release.RELEASE_STATE) == pre, "the cover must say 'release candidate' exactly while the package is a pre-release"
    if version.pre and version.pre[0] == "rc":
        assert release.RELEASE_STATE == "release candidate"
    assert (f"v{release.RELEASE_NUMBER} ({release.RELEASE_STATE})" if pre else f"v{release.RELEASE_NUMBER}") == release.RELEASE_LABEL
    assert f"GenomeLens {release.RELEASE_LABEL} (report format {release.REPORT_VERSION})" == release.VERSION_LABEL
    assert (f"{release.RELEASE_NUMBER}, {release.RELEASE_STATE}" if pre else release.RELEASE_NUMBER) == release.CITATION_VERSION
    assert "(Version {CITATION_VERSION})" in (ROOT / "report" / "assemble.py").read_text()                  # a citation never nests one parenthesis inside another
    assert "v1.11" not in release.VERSION_LABEL
