# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The pinned-caller runner: what may run, and what a run is allowed to say. 2026-10-20. All synthetic: a fake tool tree, no real caller is needed."""
from __future__ import annotations

import ast
import os
import stat
from pathlib import Path

import pytest

from core import external_callers as ec
from core.caller_licensing import DEPENDENCIES, LicenceBucket, hazardous_upgrades
from core.external_callers import CallerStatus, ToolRefused, resolve_tool, run_tool, write_marker


def _install(root: Path, key: str = "cyrius", tag: str | None = None, licence_text: str = "Apache License 2.0 (test copy)") -> Path:
    tag = tag or DEPENDENCIES[key].pinned_version
    d = root / f"{key}-{tag}"
    d.mkdir(parents=True)
    (d / "LICENSE.txt").write_text(licence_text)
    write_marker(d, key, tag, commit="abc123")
    return d


def test_the_four_new_tools_are_permissive_pinned_and_not_a_hazardous_upgrade():
    for k in ("mutserve", "haplogrep3", "haplocheck", "t1k"):
        d = DEPENDENCIES[k]
        assert d.pinned_version and d.bucket_at_pin is LicenceBucket.PERMISSIVE and d.licence_at_pin == "MIT"
        assert k not in hazardous_upgrades()


def test_an_unknown_unpinned_or_restricted_tool_is_refused(tmp_path):
    with pytest.raises(ToolRefused, match="not in the license registry"):
        resolve_tool("not_a_tool", tools_root=tmp_path)
    with pytest.raises(ToolRefused, match="no pinned release"):
        resolve_tool("aldy", tools_root=tmp_path)             # academic licence, never pinned
    with pytest.raises(ToolRefused, match="no pinned release"):
        resolve_tool("hla_la", tools_root=tmp_path)


def test_a_copyleft_tool_needs_an_explicit_allowance(tmp_path):
    _install(tmp_path, "pharmcat")
    with pytest.raises(ToolRefused, match="only permissive"):
        resolve_tool("pharmcat", tools_root=tmp_path)
    assert resolve_tool("pharmcat", tools_root=tmp_path, allow_copyleft=True).tag == DEPENDENCIES["pharmcat"].pinned_version


def test_not_installed_is_refused_with_the_install_hint(tmp_path):
    with pytest.raises(ToolRefused, match="not installed at the pinned location"):
        resolve_tool("cyrius", tools_root=tmp_path)


def test_a_tree_from_another_tag_is_refused(tmp_path):
    d = _install(tmp_path, "cyrius")
    marker = d / ec.MARKER
    marker.write_text(marker.read_text().replace(DEPENDENCIES["cyrius"].pinned_version, "master"))
    with pytest.raises(ToolRefused, match="registry pins"):
        resolve_tool("cyrius", tools_root=tmp_path)


def test_a_swapped_licence_file_is_caught(tmp_path):
    d = _install(tmp_path, "cyrius")
    (d / "LICENSE.txt").write_text("PolyForm Strict License 1.0.0")      # what master carries
    with pytest.raises(ToolRefused, match="no longer matches"):
        resolve_tool("cyrius", tools_root=tmp_path)


def test_a_tree_without_a_licence_file_cannot_be_marked(tmp_path):
    d = tmp_path / "cyrius-v1.1.1"
    d.mkdir()
    with pytest.raises(ToolRefused, match="no license file"):
        write_marker(d, "cyrius", "v1.1.1")


def _tool_with_script(tmp_path, body: str):
    d = _install(tmp_path, "cyrius")
    s = d / "run.sh"
    s.write_text("#!/bin/sh\n" + body)
    s.chmod(s.stat().st_mode | stat.S_IXUSR)
    return resolve_tool("cyrius", tools_root=tmp_path), str(s)


def test_a_clean_exit_is_usable_and_a_failure_is_not(tmp_path):
    tool, s = _tool_with_script(tmp_path, "exit 0\n")
    assert run_tool(tool, [s]).usable
    tool, s = _tool_with_script(tmp_path / "b", "echo boom >&2\nexit 3\n")
    r = run_tool(tool, [s])
    assert r.status is CallerStatus.FAILED and r.returncode == 3 and not r.usable and "boom" in r.stderr_tail


def test_a_timeout_and_a_missing_program_are_not_usable(tmp_path):
    tool, s = _tool_with_script(tmp_path, "sleep 5\n")
    r = run_tool(tool, [s], timeout=0.3)
    assert r.status is CallerStatus.TIMED_OUT and not r.usable
    r2 = run_tool(tool, [str(tmp_path / "nope")])
    assert r2.status is CallerStatus.NOT_INSTALLED and not r2.usable


def test_arguments_are_not_interpreted_by_a_shell(tmp_path):
    tool, s = _tool_with_script(tmp_path, 'test "$1" = "a b; touch pwned" || exit 9\n')
    assert run_tool(tool, [s, "a b; touch pwned"]).usable
    assert not (Path(tool.root) / "pwned").exists()


def test_the_tool_sees_a_minimal_environment(tmp_path, monkeypatch):
    monkeypatch.setenv("SECRET_TOKEN", "x")
    tool, s = _tool_with_script(tmp_path, '[ -z "$SECRET_TOKEN" ] || exit 7\n')
    assert run_tool(tool, [s]).usable


def test_the_record_never_keeps_the_paths_it_was_given(tmp_path):
    tool, s = _tool_with_script(tmp_path, 'echo "cannot open $1" >&2\nexit 1\n')
    secret = str(tmp_path / "private" / "sample.bam")
    r = run_tool(tool, [s, secret])
    assert secret not in r.stderr_tail and "<path>" in r.stderr_tail
    assert "sample.bam" not in str(r.provenance())


def test_java_tools_report_not_installed_when_java_is_missing(tmp_path, monkeypatch):
    monkeypatch.setattr(ec, "java_home", lambda: None)
    tool, s = _tool_with_script(tmp_path, "exit 0\n")
    r = run_tool(tool, [s], java=True)
    assert r.status is CallerStatus.NOT_INSTALLED and not r.usable


def test_the_runner_module_does_not_use_the_network():
    src = Path(ec.__file__).read_text()
    imported = {n.names[0].name.split(".")[0] for n in ast.walk(ast.parse(src)) if isinstance(n, ast.Import)}
    imported |= {n.module.split(".")[0] for n in ast.walk(ast.parse(src)) if isinstance(n, ast.ImportFrom) and n.module}
    assert not imported & {"urllib", "requests", "socket", "http", "httpx", "ftplib"}


# ── the installer (no network: archives are built here) ──────────────────────
def _tar(tmp_path: Path, files: dict, top: str = "Cyrius-1.1.1") -> Path:
    import tarfile
    src = tmp_path / "src" / top
    for n, body in files.items():
        (src / n).parent.mkdir(parents=True, exist_ok=True)
        (src / n).write_text(body)
    out = tmp_path / "a.tar.gz"
    with tarfile.open(out, "w:gz") as t:
        t.add(src, arcname=top)
    return out


def test_installer_plans_only_permissive_pinned_tags_and_never_a_branch():
    from tools.install_pinned_tool import plan
    p = plan("cyrius")
    assert p["url"].endswith("/archive/refs/tags/v1.1.1.tar.gz") and "master" not in p["url"]
    assert plan("mutserve")["url"].endswith("/releases/download/v2.0.3/mutserve.zip")
    assert plan("pharmcat")["tag"] == "v3.4.0"      # copyleft (MPL-2.0), planned only because the author named it (12-04): tools.install_pinned_tool.OWNER_APPROVED_COPYLEFT
    with pytest.raises(ToolRefused):
        plan("aldy")


def test_installer_unpacks_flattens_marks_and_the_result_resolves(tmp_path):
    from tools.install_pinned_tool import install_from_archive
    tools = tmp_path / "tools"
    tools.mkdir()
    arc = _tar(tmp_path, {"LICENSE.txt": "Apache License 2.0 (test copy)", "star_caller.py": "print(1)\n"})
    install_from_archive(arc, "cyrius", tools / "cyrius-v1.1.1", "v1.1.1")
    t = resolve_tool("cyrius", tools_root=tools)
    assert (Path(t.root) / "star_caller.py").is_file()
    assert "archive_sha256" in (Path(t.root) / ec.MARKER).read_text()


def test_installer_refuses_an_archive_without_a_licence_file_or_with_a_traversal(tmp_path):
    import tarfile
    from tools.install_pinned_tool import install_from_archive
    tools = tmp_path / "tools"
    tools.mkdir()
    with pytest.raises(ToolRefused, match="no license file"):
        install_from_archive(_tar(tmp_path, {"x.py": "1"}), "cyrius", tools / "cyrius-v1.1.1", "v1.1.1")
    evil = tmp_path / "evil.tar.gz"
    (tmp_path / "f").write_text("x")
    with tarfile.open(evil, "w:gz") as t:
        t.add(tmp_path / "f", arcname="../escape.txt")
    with pytest.raises(ToolRefused, match="unsafe path"):
        install_from_archive(evil, "cyrius", tools / "cyrius-v1.1.1", "v1.1.1")
    assert not (tmp_path / "escape.txt").exists()
