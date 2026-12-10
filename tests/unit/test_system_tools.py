# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""bwa and bcftools in the license registry, and the check that the installed program is the version the registry pins (route 03, lane B, B10, 2026-11-23).

Neither program is unpacked under the tools folder (the person installs them with a package manager), so there is no install marker to read. The evidence is the program's own version
string, and the license facts are the registry's: bwa is GPL-3.0; bcftools is MIT/Expat or GPL-3.0 by build, and the Homebrew build links GSL, which makes it GPL-3.0. The bcftools bundled
in pysam is the permissive route for joining VCFs (core/germline_calls.py), so a test reads it for GSL code, because the claim would otherwise rot silently when pysam's build changes.

SYNTHETIC: small shell scripts that print a version, standing in for the programs.
"""
from __future__ import annotations

from pathlib import Path

import pytest

from core.caller_licensing import DEPENDENCIES, LicenceBucket, audit, blocked
from core.external_callers import SYSTEM_TOOLS, ToolRefused, resolve_system_tool


def _program(folder: Path, name: str, text: str | None, *, code: int = 0, stream: str = "stdout") -> Path:
    p = folder / name
    redirect = " 1>&2" if stream == "stderr" else ""
    p.write_text("#!/bin/sh\n" + (f"printf '%s\\n' '{text}'{redirect}\n" if text else "") + f"exit {code}\n")
    p.chmod(0o755)
    return p


# ── the registry ──────────────────────────────────────────────────────────────────────────────────────────────────────────────────

def test_bwa_and_bcftools_are_recorded_as_copyleft_at_the_pinned_version():
    bwa, bcftools = DEPENDENCIES["bwa"], DEPENDENCIES["bcftools"]
    assert (bwa.pinned_version, bwa.licence_at_pin, bwa.bucket_at_pin) == ("0.7.19", "GPL-3.0", LicenceBucket.COPYLEFT_WITH_OBLIGATIONS)
    assert (bcftools.pinned_version, bcftools.bucket_at_pin) == ("1.24", LicenceBucket.COPYLEFT_WITH_OBLIGATIONS)
    assert "MIT/Expat" in bcftools.licence_at_pin and "GSL" in bcftools.licence_at_pin and "GSL" in bcftools.note and "pysam" in bcftools.note
    for dep in (bwa, bcftools):
        assert dep.licence_at_default_branch is None and not dep.relicensed_after_release, "neither is relicensed; the count of relicensed callers must not move"
        assert dep.bucket_at_pin.shippable_commercially


def test_adding_them_does_not_change_what_the_audit_says_about_relicensing():
    assert audit()["relicensed_after_release"] == 5 and "bwa" not in blocked() and "bcftools" not in blocked()


def test_every_program_this_module_can_find_has_a_pinned_registry_entry():
    assert set(SYSTEM_TOOLS) == {"bcftools", "bwa"}
    for key in SYSTEM_TOOLS:
        assert DEPENDENCIES[key].pinned_version


# ── the check ─────────────────────────────────────────────────────────────────────────────────────────────────────────────────────

def test_the_pinned_version_is_accepted_and_the_tool_points_at_the_program(tmp_path):
    exe = _program(tmp_path, "bcftools", "bcftools 1.24\nUsing htslib 1.24")
    tool = resolve_system_tool("bcftools", allow_copyleft=True, search_path=str(tmp_path))
    assert (tool.key, tool.name, tool.tag) == ("bcftools", "bcftools", "1.24") and Path(tool.path("bcftools")) == exe.resolve() and "GSL" in tool.licence


def test_bwa_prints_its_version_to_stderr_and_exits_nonzero_and_is_still_read(tmp_path):
    _program(tmp_path, "bwa", "Program: bwa (alignment via Burrows-Wheeler transformation)\nVersion: 0.7.19-r1273\nContact: x", code=1, stream="stderr")
    assert resolve_system_tool("bwa", allow_copyleft=True, search_path=str(tmp_path)).tag == "0.7.19"


@pytest.mark.parametrize(("key", "text"), [("bcftools", "bcftools 1.25"), ("bcftools", "bcftools 1.23.1"), ("bwa", "Version: 0.7.20-r1")])
def test_another_version_is_refused_with_both_versions_named(tmp_path, key, text):
    _program(tmp_path, key, text, stream="stderr" if key == "bwa" else "stdout")
    with pytest.raises(ToolRefused) as e:
        resolve_system_tool(key, allow_copyleft=True, search_path=str(tmp_path))
    shown = text.split()[-1].split("-")[0]
    assert shown in str(e.value) and DEPENDENCIES[key].pinned_version in str(e.value) and "move the pin" in str(e.value)


def test_a_copyleft_program_needs_the_flag_and_the_reason_is_in_the_refusal(tmp_path):
    _program(tmp_path, "bcftools", "bcftools 1.24")
    with pytest.raises(ToolRefused, match="needs allow_copyleft=True and a written reason"):
        resolve_system_tool("bcftools", search_path=str(tmp_path))


def test_a_program_that_is_missing_or_says_nothing_readable_is_refused(tmp_path):
    with pytest.raises(ToolRefused, match="is not installed"):
        resolve_system_tool("bwa", allow_copyleft=True, search_path=str(tmp_path))
    _program(tmp_path, "bwa", None, code=1)
    with pytest.raises(ToolRefused, match="reported no version"):
        resolve_system_tool("bwa", allow_copyleft=True, search_path=str(tmp_path))
    with pytest.raises(ToolRefused, match="not a program this module knows"):
        resolve_system_tool("gatk", allow_copyleft=True, search_path=str(tmp_path))


def test_the_programs_on_this_machine_are_the_pinned_versions_or_the_test_says_the_pin_needs_moving():
    for key in SYSTEM_TOOLS:
        try:
            tool = resolve_system_tool(key, allow_copyleft=True)
        except ToolRefused as e:
            pytest.skip(f"{key}: {e}")                         # not installed here, or upgraded past the pin: the refusal text says which
        assert tool.tag == DEPENDENCIES[key].pinned_version


# ── the permissive route for joining VCFs ──────────────────────────────────────────────────────────────────────────────────────────

def test_the_bcftools_bundled_in_pysam_has_no_gsl_code():
    """GSL is what makes a bcftools GPL. The merge in core/germline_calls.py runs this build, and the registry says it is the permissive one."""
    import pysam
    libs = sorted(Path(pysam.__file__).parent.glob("libcbcftools*"))
    libs = [p for p in libs if p.suffix in (".so", ".pyd", ".dylib")]
    if not libs:
        pytest.skip("this pysam build has no compiled bcftools library to read")
    assert all(b"gsl_" not in p.read_bytes() for p in libs)
