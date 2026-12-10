# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The mutation gate's table, recorded, so that a change can be checked against it row for row.

Layer: outside the product (developer tooling). `tools/dev/mutation_gate.py` breaks each critical guard in turn and
runs the test that should catch it (about 90 seconds). It edits source files in place and restores them, so it must
never run alongside a test suite or a golden run, and no test runs it. Across a behavior-preserving change its table
must stay the same: the same rows, the same verdicts and failing-test counts, and no new "ANCHOR NOT FOUND" (a guard
whose code moved while the gate's anchor still names the old place). The table is kept in
`validation/mutation_gate.json` (JSON, because the repository ignores every `.txt`: raw genome exports are text).

    python -m tools.dev.mutation_baseline --write     run the gate and record its table
    python -m tools.dev.mutation_baseline --check     run the gate; exit 1 if its table differs from the record
"""
from __future__ import annotations

import argparse
import ast
import difflib
import hashlib
import json
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
RECORD = ROOT / "validation" / "mutation_gate.json"
GATE = ROOT / "tools" / "dev" / "mutation_gate.py"


def gate_files() -> list[str]:
    """The source files the gate edits: the second field of each entry in its `CASES` list, read without running it."""
    tree = ast.parse(GATE.read_text(encoding="utf-8"))
    cases = next(n.value for n in tree.body if isinstance(n, ast.Assign)
                 and any(isinstance(t, ast.Name) and t.id == "CASES" for t in n.targets))
    return sorted({e.elts[1].value for e in cases.elts if isinstance(e, ast.Tuple) and isinstance(e.elts[1], ast.Constant)})


def _hashes(paths: list[str]) -> dict[str, str]:
    return {p: hashlib.sha256((ROOT / p).read_bytes()).hexdigest() for p in paths if (ROOT / p).exists()}


def run_gate() -> str:
    """The gate's printed table. Fails loudly if the gate left any file it edits different from before, which `git
    status` cannot show for a file that was already changed (the usual state in the middle of a split)."""
    files = gate_files()
    before = _hashes(files)
    done = subprocess.run([sys.executable, str(GATE)], cwd=ROOT, capture_output=True, text=True)
    changed = sorted(p for p, h in _hashes(files).items() if before.get(p) != h)
    if changed:
        raise SystemExit("the mutation gate left these files different from before it ran; restore them before "
                         "anything else: " + ", ".join(changed))
    if not done.stdout.strip():
        raise SystemExit(f"the mutation gate printed nothing (exit {done.returncode}):\n{done.stderr[-2000:]}")
    return done.stdout


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    mode = ap.add_mutually_exclusive_group(required=True)
    mode.add_argument("--write", action="store_true")
    mode.add_argument("--check", action="store_true")
    args = ap.parse_args(argv)
    table = run_gate()
    if args.write:
        RECORD.write_text(json.dumps({"_what_this_is": "The mutation gate's printed table (python -m "
                                                       "tools.dev.mutation_baseline); --check compares a new run with it "
                                                       "row for row.", "lines": table.splitlines()}, indent=1) + "\n")
        print(f"wrote {RECORD.relative_to(ROOT)} ({len(table.splitlines())} lines)")
        return 0
    old = json.loads(RECORD.read_text())["lines"]
    new = table.splitlines()
    if old == new:
        print("mutation gate: the same table, row for row")
        return 0
    lost = [line for line in new if "ANCHOR NOT FOUND" in line and line not in old]
    print("\n".join(difflib.unified_diff(old, new, "recorded", "now", lineterm="", n=0)))
    if lost:
        print(f"\n{len(lost)} guard(s) the gate can no longer find: their code moved; repoint the anchors in "
              "tools/dev/mutation_gate.py")
    return 1


if __name__ == "__main__":
    raise SystemExit(main())
