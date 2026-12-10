# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The pinned-tool installer for release binaries and tools that fetch data: a platform asset, a license read at the tag, and a checksummed data folder. 2026-11-07.

Offline and synthetic: tiny archives built in tmp_path, no download.
"""
from __future__ import annotations

import io
import json
import tarfile

import pytest

from core import external_callers as ec
from core.caller_licensing import DEPENDENCIES
from core.external_callers import ToolRefused, resolve_tool, tree_digest
from tools.builders import install_pinned_tool as ip


def _tar(path, files: dict[str, bytes]):
    with tarfile.open(path, "w:gz") as t:
        for name, data in files.items():
            info = tarfile.TarInfo(name)
            info.size = len(data)
            t.addfile(info, io.BytesIO(data))
    return path


def test_the_expansionhunter_plan_names_the_release_binary_for_this_platform_and_a_license_at_the_tag(monkeypatch):
    monkeypatch.setattr(ip.sys, "platform", "darwin")
    p = ip.plan("expansion_hunter")
    assert p["url"].endswith("/v5.0.0/ExpansionHunter-v5.0.0-macOS.tar.gz") and p["license_url"].endswith("/Illumina/ExpansionHunter/v5.0.0/LICENSE.txt")
    monkeypatch.setattr(ip.sys, "platform", "linux")
    assert ip.plan("expansion_hunter")["url"].endswith("ExpansionHunter-v5.0.0-linux_x86_64.tar.gz")
    monkeypatch.setattr(ip.sys, "platform", "win32")
    with pytest.raises(ToolRefused, match="no release binary"):
        ip.plan("expansion_hunter")


def test_every_installable_tool_is_registered_pinned_and_permissive():
    from core.caller_licensing import LicenceBucket
    for key in ip.SOURCES:
        d = DEPENDENCIES[key]
        assert d.pinned_version, key
        assert d.bucket_at_pin is LicenceBucket.PERMISSIVE or (key, d.pinned_version) in ip.OWNER_APPROVED_COPYLEFT, key      # the two owner-named copyleft runtimes (12-04) are the only exceptions
    assert {"expansion_hunter", "mutserve", "haplogrep3", "haplocheck", "gatk"} <= set(ip.SOURCES)


def test_an_archive_with_no_license_installs_only_with_the_license_read_at_the_tag(tmp_path):
    archive = _tar(tmp_path / "a.tar.gz", {"tool/bin/x": b"binary"})
    dest = tmp_path / "tools" / "expansion_hunter-v5.0.0"
    dest.parent.mkdir()
    with pytest.raises(ToolRefused, match="no license file"):
        ip.install_from_archive(archive, "expansion_hunter", dest, "v5.0.0")
    m = ip.install_from_archive(archive, "expansion_hunter", dest, "v5.0.0", license_text=b"Apache License 2.0 (test copy)")
    assert m["licence_file"] == "LICENSE.txt" and (dest / "LICENSE.txt").read_bytes() == b"Apache License 2.0 (test copy)"
    assert resolve_tool("expansion_hunter", tools_root=dest.parent).tag == "v5.0.0"


def test_a_data_folder_recorded_at_install_is_checked_on_every_run(tmp_path):
    root = tmp_path / "haplogrep3-v3.3.2"
    (root / "trees" / "t").mkdir(parents=True)
    (root / "trees" / "t" / "tree.json").write_text("{}")
    (root / "LICENSE").write_text("MIT (test copy)")
    marker = ec.write_marker(root, "haplogrep3", "v3.3.2")
    marker.update({"data_dir": "trees", "data_sha256": tree_digest(root / "trees")})
    (root / ec.MARKER).write_text(json.dumps(marker))
    assert resolve_tool("haplogrep3", tools_root=tmp_path).tag == "v3.3.2"
    (root / "trees" / "t" / "tree.json").write_text('{"changed": true}')
    with pytest.raises(ToolRefused, match="no longer matches the checksum"):
        resolve_tool("haplogrep3", tools_root=tmp_path)


def test_a_tree_digest_covers_names_and_bytes_and_is_none_for_a_missing_folder(tmp_path):
    a = tmp_path / "a"
    (a / "d").mkdir(parents=True)
    (a / "d" / "f").write_text("x")
    d1 = tree_digest(a)
    (a / "d" / "g").write_text("")
    assert tree_digest(a) != d1 and tree_digest(tmp_path / "nope") is None
