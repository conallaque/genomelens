# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Every GENOMELENS_* variable a shell script or the CI workflow sets is read by the program (error E-400, 2026-11-25).

`scripts/run_personal.sh` set `GENOMELENS_EXECUTION_MODE=personal_local` for a long time and nothing read it: the privacy mode is `personal_local` unless code sets another one
(`core/privacy_mode.py`), and the variable appeared only in the disclosure scanner's list of words a partner document must not use. The line suggested a protection that was not there, and
a reader who changed the value would have changed nothing. A variable a script sets must be a string that code outside the tests and outside that scanner reads.
"""
from __future__ import annotations

import re
import subprocess
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
SCANNER = "tools/audit/partner_disclosure_scan.py"                      # lists the name as a word to refuse; it does not read the variable
_SET = re.compile(r"(?<![A-Za-z0-9_])(GENOMELENS_[A-Z0-9_]+)\s*(?:=|:\s)")      # `NAME=value` in a script, `NAME: value` in a workflow's env block


def _tracked(*patterns: str) -> list[Path]:
    out = subprocess.run(["git", "ls-files", *patterns], cwd=ROOT, capture_output=True, text=True, check=True).stdout.split("\n")
    return [ROOT / p for p in out if p]


def variables_set_by_scripts(files: list[Path]) -> dict[str, list[str]]:
    found: dict[str, list[str]] = {}
    for path in files:
        for number, line in enumerate(path.read_text(encoding="utf-8", errors="replace").splitlines(), 1):
            code = line.split("#", 1)[0] if path.suffix == ".sh" else line
            for name in _SET.findall(code):
                where = path.relative_to(ROOT).as_posix() if path.is_relative_to(ROOT) else path.name
                found.setdefault(name, []).append(f"{where}:{number}")
    return found


def variables_read_by_code(names: set[str]) -> set[str]:
    read: set[str] = set()
    for path in _tracked("*.py"):
        rel = path.relative_to(ROOT).as_posix()
        if rel.startswith("tests/") or rel == SCANNER:
            continue
        text = path.read_text(encoding="utf-8", errors="replace")
        read |= {n for n in names if f'"{n}"' in text or f"'{n}'" in text}
    return read


def test_every_variable_a_script_sets_is_read_by_the_program():
    files = _tracked("*.sh", ".github/workflows/*.yml", ".github/workflows/*.yaml")
    assert any(f.name == "run_personal.sh" for f in files), "the scripts were not found"
    setters = variables_set_by_scripts(files)
    unread = {n: where for n, where in setters.items() if n not in variables_read_by_code(set(setters))}
    assert not unread, f"a script sets a variable no code reads, which suggests a switch that does nothing: {unread}"


def test_the_checker_finds_a_variable_that_is_set_and_never_read(tmp_path):
    script = tmp_path / "run.sh"
    script.write_text("# GENOMELENS_IN_A_COMMENT=1 does not count\nGENOMELENS_NOBODY_READS_THIS=personal_local PYTHONDONTWRITEBYTECODE=1 python3 analyze.py\n"
                      "export_line=1\nGENOMELENS_HOME=$HOME/x python3 cli.py\n")
    setters = variables_set_by_scripts([script])
    assert set(setters) == {"GENOMELENS_NOBODY_READS_THIS", "GENOMELENS_HOME"}
    assert variables_read_by_code(set(setters)) == {"GENOMELENS_HOME"}                          # the home is read by core.paths; the made-up name by nothing
