# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""E32 (the ranking's B5): the install-check page chains the program's own checks, and a test holds each of its statements to the code.

`docs/CHECKING_AN_INSTALL.md` lists the checks to run after an install, in the order that finds a fault cheapest, with the line that says each one passed. The pieces existed in separate places (the setup check, the
local CI gate, the golden check, the rehearsal of the personal command, the preflight, the benchmark listing) and a partner's reviewer had no single list. The page is no new tool, so its statements are facts about
those tools: each command names a module that exists, each flag is one the tool defines, each line that says a step passed is printed by the tool that prints it, the gate's steps and tiers and the golden tool's modes
are the tools' own, and the setup check is read-only. Synthetic inputs only; nothing here runs the program.
"""
from __future__ import annotations

import contextlib
import importlib.util
import inspect
import io
import re
from pathlib import Path

with contextlib.redirect_stdout(io.StringIO()):
    from tools.dev import gate, golden
    from tools.release import (
        personal_readiness,
        personal_run_preflight,
        synthetic_release_candidate,
    )

ROOT = Path(__file__).resolve().parents[2]
DOC = (ROOT / "docs" / "CHECKING_AN_INSTALL.md").read_text(encoding="utf-8")


def _flat(text: str) -> str:
    return " ".join(text.split())


def _section(heading: str) -> str:
    return re.search(rf"^## {re.escape(heading)}\n(.*?)(?=^## |\Z)", DOC, re.S | re.M).group(1)


def test_every_command_names_a_program_that_exists():
    commands = re.findall(r"`(python (?:-m [A-Za-z0-9_.]+|setup\.py)[^`]*)`", DOC)
    assert len(commands) >= 9, commands
    for command in commands:
        target = command.split()[2] if command.split()[1] == "-m" else command.split()[1]
        if command.split()[1] == "-m":
            assert importlib.util.find_spec(target) is not None, command
        else:
            assert (ROOT / target).is_file(), command


def test_the_flags_the_page_gives_are_the_tools():
    source = (inspect.getsource(gate) + inspect.getsource(golden) + inspect.getsource(personal_run_preflight)
              + (ROOT / "setup.py").read_text(encoding="utf-8") + (ROOT / "cli.py").read_text(encoding="utf-8"))
    named = set(re.findall(r"(?:^|[\s`(])(--[a-z][a-z-]*)(?=[\s=`,).])", DOC))
    missing = sorted(f for f in named if f'"{f}"' not in source)
    assert not missing, f"the page names flags no checked tool defines: {missing}"
    assert {"--only", "--tier", "--list", "--out", "--bare", "--report-mode", "--keep", "--genome", "--check", "--no-ai"} <= named


def test_each_line_that_says_a_step_passed_is_printed_by_the_tool_that_prints_it():
    assert "steps passed" in inspect.getsource(gate) and "`3 of 3 steps passed`" in DOC and "`N of N steps passed`" in DOC
    assert 'f"identical: {len(sums)} files match {record.relative_to(ROOT)}"' in inspect.getsource(golden) and "`identical: N files match validation/golden/synthetic_no_ai.sha256`" in DOC
    assert "CHANGED: " in inspect.getsource(golden) and "`CHANGED:`" in DOC
    setup = (ROOT / "setup.py").read_text(encoding="utf-8")
    assert "[{'ok' if ok else 'MISSING'}]" in setup and "`[ok]`" in DOC and "`[MISSING]`" in DOC
    assert "Check-only mode" in setup
    source = inspect.getsource(synthetic_release_candidate)
    for label in ("execution mode", "inference", "run dir gitignored"):
        assert label in source and f"`{label}`" in DOC, label
    assert personal_readiness.READY == "READY_FOR_PERSONAL_RUN" and personal_readiness.NOT_READY == "NOT_READY_FOR_PERSONAL_RUN"
    assert f"`{personal_readiness.READY}`" in DOC and f"`{personal_readiness.NOT_READY}`" in DOC
    assert "readiness.render()" in inspect.getsource(personal_run_preflight)


def test_the_gates_steps_and_tiers_are_the_ones_the_page_names():
    names = {s.name for s in gate.steps("core")}
    assert {"privacy", "gitignore", "entry"} <= names
    assert "--only privacy,gitignore,entry" in DOC and "runs three steps" in DOC
    assert "`--tier smoke`" in DOC and "`--tier full`" in DOC and "core tier" in _section("3. The tests")
    assert 'choices=("smoke", "core", "full")' in inspect.getsource(gate)


def test_the_golden_tools_modes_and_records_are_the_ones_the_page_names():
    section = _section("4. The synthetic genome, end to end, against its recorded result")
    assert {"summary", "professional"} <= set(golden.MODES) and "--report-mode summary" in section and "`professional`" in section
    assert golden.RECORD.name in section and "--bare" in section


def test_the_setup_check_is_read_only_as_the_page_says():
    setup = (ROOT / "setup.py").read_text(encoding="utf-8")
    assert "Every run except\n--check ends by writing reference/setup_manifest.json" in setup
    assert "writes nothing" in DOC and "--check" in _section("1. The environment and the reference data")


def test_the_benchmark_listing_downloads_nothing_and_searches_no_folder():
    source = (ROOT / "core" / "benchmarks.py").read_text(encoding="utf-8")
    assert "no filesystem search" in source and "downloads nothing and searches no folder" in DOC


def test_the_pages_it_links_exist_and_it_is_in_the_docs_site():
    for target in re.findall(r"\]\(([A-Z_]+\.md)\)", DOC):
        assert (ROOT / "docs" / target).is_file(), target
    pages = (ROOT / "tools" / "docs" / "pages.py").read_text(encoding="utf-8")
    assert "docs/CHECKING_AN_INSTALL.md" in pages
    assert "tests/unit/test_install_check_e32.py" in _section("Checks") and (ROOT / "tests" / "unit" / "test_offline_personal_run.py").is_file()
