# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""E34 (the ranking's B3): the pilot protocol is a template with blanks, and a test holds each of its statements to the code and to the pages it rests on.

`docs/PILOT_PROTOCOL.md` fixes, before a pilot's first run, what it will measure, what stops it and what happens when a report is wrong. It reuses what the repository already has (the install checks, the usability kit's
scorer, the error ledger's severity scale, the build marker, the change audit, the data-handling page) and adds no tool, so its statements are facts about those: each command names a program that exists and flags it
defines, the severity scale and the ledger's states are the ledger's own, the kit's five rules and its scorer's are the ones it names, the build marker is the one every report's header carries, the data kinds agree with
the intended-use page, every blank is listed once and nothing in it names a party. Synthetic inputs only; nothing here runs the program.
"""
from __future__ import annotations

import ast
import contextlib
import importlib.util
import inspect
import io
import re
from pathlib import Path

with contextlib.redirect_stdout(io.StringIO()):
    from core import build_stamp
    from report import assemble
    from tools.dev import change_audit, gate
    from tools.usability import summarize_sessions

ROOT = Path(__file__).resolve().parents[2]
DOC = (ROOT / "docs" / "PILOT_PROTOCOL.md").read_text(encoding="utf-8")
LEDGER = (ROOT / "validation" / "error_ledger.md").read_text(encoding="utf-8")
KIT = (ROOT / "docs" / "USABILITY-TEST-KIT.md").read_text(encoding="utf-8")
INSTALL = (ROOT / "docs" / "CHECKING_AN_INSTALL.md").read_text(encoding="utf-8")
INTENDED = (ROOT / "docs" / "INTENDED_USE.md").read_text(encoding="utf-8")
HANDLING = (ROOT / "docs" / "DATA_HANDLING.md").read_text(encoding="utf-8")


def _flat(text: str) -> str:
    return " ".join(text.split())


def _section(heading: str) -> str:
    return re.search(rf"^## {re.escape(heading)}\n(.*?)(?=^## |\Z)", DOC, re.S | re.M).group(1)


def _docstring(path: str) -> str:
    return _flat(ast.get_docstring(ast.parse((ROOT / path).read_text(encoding="utf-8"))) or "")


def test_the_page_is_a_template_and_says_so():
    flat = _flat(DOC)
    assert flat.startswith("# Pilot protocol (a template)")
    assert "No partner is named and no pilot has been agreed" in flat and "nothing here is a commitment" in flat
    assert "not legal, ethics, privacy or regulatory advice" in flat
    assert re.findall(r"^## (.+)$", DOC, re.M) == [
        "1. Scope", "2. Data allowed", "3. What is measured, and the rules for passing", "4. Stop rules", "5. When a report is wrong",
        "6. Roles", "7. The close", "What this template does not do", "The blanks", "Checks"]


def test_every_command_names_a_program_that_exists_and_the_flags_are_the_tools():
    commands = re.findall(r"`(python -m [A-Za-z0-9_.]+[^`]*)`", DOC)
    modules = sorted({c.split()[2] for c in commands})
    assert modules == ["core.benchmarks", "tools.dev.change_audit", "tools.dev.gate", "tools.usability.summarize_sessions"], modules
    for module in modules:
        assert importlib.util.find_spec(module) is not None, module
    source = inspect.getsource(gate) + (ROOT / "cli.py").read_text(encoding="utf-8") + (ROOT / "tools" / "dev" / "golden.py").read_text(encoding="utf-8")
    named = set(re.findall(r"(?<![A-Za-z0-9-])(--[a-z][a-z-]*)(?![A-Za-z-])", DOC))
    assert named == {"--only", "--report-mode", "--bare"}, named
    assert all(f'"{flag}"' in source for flag in named)
    assert 'sub.add_parser("compare"' in inspect.getsource(change_audit) and "`python -m tools.dev.change_audit compare`" in DOC


def test_the_severity_scale_and_the_ledgers_states_are_the_ledgers():
    ledger, doc = _flat(LEDGER), _flat(DOC)
    scale = ("**S0** a wrong number, an unsafe claim or personal data reaching a report or a repository; **S1** a misleading label, flag or boundary, or a silent drop; "
             "**S2** a defect in a test, tool, document or generated file; **S3** cosmetic")
    assert scale in ledger and scale in doc
    assert "State: open, fixed (with the commit and the test that now fails without the fix), accepted (with the reason), or recorded" in ledger
    assert "one of open, fixed, accepted or recorded" in doc
    assert "names the commit and the test that now fails without the fix" in _section("5. When a report is wrong")
    assert re.search(r"^\| ID \| Found \| By \| Sev \| What \| State \|$", LEDGER, re.M)
    assert "an ID, the date found, who found it, the severity, what is wrong, and a state" in doc


def test_the_kits_five_rules_and_the_scorer_are_the_ones_the_page_applies():
    measures = _section("3. What is measured, and the rules for passing")
    assert "The usability kit's five rules" in measures and len(summarize_sessions.RULES) == 5
    assert "## The rules for passing (fixed before any session)" in KIT
    assert "- **Dangerous misread:** says they would stop, start or change a medicine or a dose because of the report." in KIT
    assert "stop, start or change a medicine or a dose because of the report" in _flat(measures)
    source = inspect.getsource(summarize_sessions)
    assert "'PASS' if" in source and "'FAIL'" in source and "prints PASS for every rule" in measures
    assert "`python -m tools.usability.summarize_sessions`" in measures


def test_the_build_marker_is_the_one_every_report_carries():
    assert build_stamp.MARKER_PREFIX == "GENOMELENS-BUILD:" and "GENOMELENS-BUILD: <short-sha> <time>" in DOC
    assert "+dirty" in inspect.getsource(build_stamp) and "`+dirty`" in _section("1. Scope")
    header = inspect.getsource(assemble._page_header)
    assert 'class="hdr-build"' in header and 'build_stamp.build_stamp()["marker"]' in header


def test_the_install_steps_the_page_cites_are_those_steps():
    headings = re.findall(r"^## (\d)\. (.+)$", INSTALL, re.M)
    assert [n for n, _ in headings] == ["1", "2", "3", "4", "5", "6", "7"]
    names = dict(headings)
    assert names["5"] == "The rehearsal of the personal command, offline" and names["6"] == "Before the first run on a real file"
    assert "steps 1 to 5 of [Checking an install](CHECKING_AN_INSTALL.md)" in _section("3. What is measured, and the rules for passing")
    assert "and step 6 before the first run on any real file" in _flat(DOC)
    steps = {s.name for s in gate.steps("core")}
    assert {"privacy", "gitignore", "entry"} <= steps and "--only privacy,gitignore,entry" in DOC
    assert "steps passed" in inspect.getsource(gate) and "`3 of 3 steps passed`" in DOC and "`3 of 3 steps passed`" in INSTALL


def test_the_golden_step_is_fixed_per_machine_because_a_record_holds_only_where_it_was_made():
    golden = _docstring("tools/dev/golden.py")
    assert "the record is valid for one machine's reference set" in golden and "which holds for the Python environment that made it" in golden
    assert "a full record is never compared with, or overwritten by, a bare run" in golden
    measures = _flat(_section("3. What is measured, and the rules for passing"))
    assert ("a record holds only for the reference data and the Python environment it was made with, so a correct install on other reference data would fail it" in measures)
    assert "the repository's `--bare` record, for a copy with no reference data run with the Python environment that record was made with" in measures
    assert "[fill in: which golden record applies on each machine]" in measures
    assert (ROOT / "validation" / "golden" / "synthetic_no_ai_bare.sha256").is_file()


def test_the_data_kinds_agree_with_the_intended_use_and_data_handling_pages():
    assert "A pilot that handles other people's data needs its own consent, ethics and legal review; this repository cannot supply them." in _flat(INTENDED)
    data = _section("2. Data allowed")
    assert "approval that this repository cannot supply" in _flat(data) and "the pilot does not start on it until" in _flat(data)
    assert (ROOT / "data" / "test_genome.txt").is_file() and "`data/test_genome.txt`" in data
    assert "## Deleting a run" in HANDLING and 'that page\'s "Deleting a run"' in data
    assert "public benchmark inputs" in data and "`python -m core.benchmarks`" in data


def test_the_change_audit_is_what_the_fifth_step_says():
    doc = inspect.getsource(change_audit)
    assert "every difference must be explained by a named cause; a difference with no cause is an error" in _flat(doc)
    step = _flat(_section("5. When a report is wrong"))
    assert "asks for a named cause for every difference and counts a difference with no cause as an error" in step
    steps = re.findall(r"^\d\. \*\*(.+?)\*\*", _section("5. When a report is wrong"), re.M)
    assert steps == ["Log it.", "Sort it.", "Supersede it, do not edit it.", "Fix it with a test.", "Say what else moved."]


def test_the_measures_and_the_stop_rules_are_all_there():
    measures = _section("3. What is measured, and the rules for passing")
    assert re.findall(r"^\*\*(M\d)\. ", measures, re.M) == ["M1", "M2", "M3", "M4"]
    assert all("Pass:" in part for part in re.split(r"^\*\*M\d\. ", measures, flags=re.M)[1:])
    rules = re.findall(r"^\d\. (.+)$", _section("4. Stop rules"), re.M)
    assert len(rules) == 6 and "S0" in rules[0] and "dangerous misread" in rules[1] and "+dirty" in rules[3] and rules[5].startswith("[fill in:")


def test_every_blank_is_listed_once_and_nothing_names_a_party():
    body, table = DOC.split("## The blanks")
    table = table.split("## Checks")[0]
    blanks = re.findall(r"\[fill in: ([^\]]+)\]", body)
    assert len(blanks) == len(set(blanks)) == 20, blanks
    rows = re.findall(r"^\| (\d) \| ([^|]+?) \|$", table, re.M)
    assert [label for _, label in rows] == blanks, "the table lists the blanks in the order the page has them"
    for number, label in rows:
        section = re.search(rf"^## {number}\. .*?\n(.*?)(?=^## |\Z)", DOC, re.S | re.M).group(1)
        assert f"[fill in: {label}]" in section, (number, label)
    assert not re.search(r"@|https?:|www\.|\.(com|edu|org|net|io)\b|\b(Inc|LLC|Ltd|GmbH|Corp)\b", DOC), "the template names no party and carries no address"


def test_the_pages_it_links_exist_and_it_is_in_the_docs_site_and_under_the_claims_guard():
    for target in re.findall(r"\]\(([A-Z_-]+\.md)\)", DOC):
        assert (ROOT / "docs" / target).is_file(), target
    pages = (ROOT / "tools" / "docs" / "pages.py").read_text(encoding="utf-8")
    assert '"docs/PILOT_PROTOCOL.md"' in pages
    assert '"docs/PILOT_PROTOCOL.md"' in (ROOT / "tests" / "unit" / "test_claims_boundary_e11.py").read_text(encoding="utf-8")
    assert "tests/unit/test_pilot_protocol_e34.py" in _section("Checks")
