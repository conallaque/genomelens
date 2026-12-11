# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""A pinned source archive is refused unless it hashes to the registry's SHA-256 (minimap2, lane E T1 stage 2)."""
from pathlib import Path

import pytest

from core.external_callers import ToolRefused
from tools.builders import install_pinned_tool as I


def test_a_different_archive_is_refused_before_anything_is_unpacked(tmp_path):
    a = tmp_path / "x.tar.gz"
    a.write_bytes(b"not the pinned archive")
    with pytest.raises(ToolRefused, match="pinned SHA-256"):
        I.check_archive("minimap2", a)


def test_a_key_without_a_pinned_hash_is_not_checked(tmp_path):
    a = tmp_path / "x.tar.gz"
    a.write_bytes(b"anything")
    I.check_archive("cyrius", a)


def test_minimap2_is_registered_permissive_and_pinned():
    from core.caller_licensing import DEPENDENCIES, LicenceBucket
    d = DEPENDENCIES["minimap2"]
    assert d.pinned_version == "v2.31" and d.bucket_at_pin is LicenceBucket.PERMISSIVE and len(I.ARCHIVE_SHA256["minimap2"]) == 64


def test_pharmcat_and_the_java_runtime_are_planned_only_because_the_owner_named_them():
    from core.external_callers import ToolRefused as R
    assert {("pharmcat", "v3.4.0"), ("temurin_jre17", "jdk-17.0.21.1+2")} == set(I.OWNER_APPROVED_COPYLEFT)
    assert I.plan("pharmcat")["url"].endswith("/v3.4.0/pharmcat-pipeline-3.4.0.tar.gz")
    import platform as _pf
    import sys as _sys
    if (_sys.platform, _pf.machine()) == I.PLATFORM_ONLY["temurin_jre17"]:
        assert "%2B" in I.plan("temurin_jre17")["url"]
    else:
        with pytest.raises(R):
            I.plan("temurin_jre17")
    I.SOURCES["bwa"] = ("lh3/bwa", None)                      # a copyleft key the author did not name
    try:
        with pytest.raises(R):
            I.plan("bwa")
    finally:
        del I.SOURCES["bwa"]


def test_every_pinned_archive_hash_is_a_sha256():
    assert all(len(h) == 64 and int(h, 16) >= 0 for h in I.ARCHIVE_SHA256.values()) and set(I.ARCHIVE_SHA256) == {"minimap2", "pharmcat", "temurin_jre17"}


def test_a_different_version_of_an_owner_named_tool_is_refused(monkeypatch):
    from dataclasses import replace

    from core import caller_licensing as C
    from core.external_callers import ToolRefused as R
    for key, other in (("pharmcat", "v3.5.0"), ("temurin_jre17", "jdk-17.0.22+1")):
        monkeypatch.setitem(C.DEPENDENCIES, key, replace(C.DEPENDENCIES[key], pinned_version=other))
        with pytest.raises(R, match="permissive"):
            I.plan(key)


def test_the_notices_name_the_optional_external_programs_and_say_none_is_vendored():
    text = (Path(__file__).resolve().parents[2] / "THIRD_PARTY_NOTICES.md").read_text(encoding="utf-8")
    sec = text.split("## Optional external programs")[1].split("## License texts")[0]
    for needle in ("PharmCAT v3.4.0** (MPL-2.0)", "Eclipse Temurin JRE 17 jdk-17.0.21.1+2** (GPL-2.0-only WITH Classpath-exception-2.0)", "minimap2 v2.31** (MIT)", "never links, vendors or redistributes"):
        assert needle in sec, needle
