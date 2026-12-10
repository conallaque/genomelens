# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The ruff finding count for each rule, which may only go down.

Layer: outside the product (developer tooling). Runs ruff (with the repository's `pyproject.toml` settings) on every
tracked `.py` file and compares the count for each rule with `validation/lint_ratchet.json`. A rule the record does not
list is held at zero, so a rule that is clean stays clean. Most recorded findings are layout and style (import order,
unused `noqa` comments, the restructure's re-export modules); fixing them lowers the record. CI's lint job and
`tests/structure/test_lint_ratchet.py` fail when any count rises.

    python -m tools.dev.lint_ratchet            print the counts by rule
    python -m tools.dev.lint_ratchet --check    exit 1 if any rule's count rose above the record
    python -m tools.dev.lint_ratchet --write    record the current counts (after lowering them)
"""
from __future__ import annotations

import argparse
import json
import os
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
RECORD = ROOT / "validation" / "lint_ratchet.json"


def ruff_version() -> str:
    done = subprocess.run([sys.executable, "-m", "ruff", "--version"], cwd=ROOT, capture_output=True, text=True,
                          check=True)
    return done.stdout.split()[-1]


def findings() -> list[dict]:
    """Ruff's findings on the tracked `.py` files, so untracked scratch files in a checkout do not count."""
    listed = subprocess.run(["git", "ls-files", "-z", "--", "*.py"], cwd=ROOT, capture_output=True, check=True)
    files = [f for f in listed.stdout.decode().split("\0") if f]
    done = subprocess.run([sys.executable, "-m", "ruff", "check", "--no-cache", "--exit-zero", "--force-exclude",
                           "--output-format", "json", *files], cwd=ROOT, capture_output=True, text=True, check=True)
    return json.loads(done.stdout)


def by_rule(found: list[dict]) -> dict[str, int]:
    out: dict[str, int] = {}
    for f in found:
        code = f.get("code") or "syntax-error"
        out[code] = out.get(code, 0) + 1
    return dict(sorted(out.items(), key=lambda kv: (-kv[1], kv[0])))


def rose(current: dict[str, int], recorded: dict[str, int]) -> dict[str, tuple[int, int]]:
    """Each rule whose count is above the record, as (recorded, now); a rule missing from the record counts as 0."""
    return {code: (recorded.get(code, 0), n) for code, n in current.items() if n > recorded.get(code, 0)}


def recorded() -> dict:
    return json.loads(RECORD.read_text(encoding="utf-8"))


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--check", action="store_true")
    ap.add_argument("--write", action="store_true")
    args = ap.parse_args(argv)
    found = findings()
    counts = by_rule(found)
    if args.write:
        RECORD.write_text(json.dumps({"_what_this_is": "ruff findings per rule over every tracked .py file; each count "
                                      "may only go down, and a rule not listed is held at zero "
                                      "(`python -m tools.dev.lint_ratchet`).", "ruff": ruff_version(),
                                      "findings": len(found), "by_rule": counts}, indent=1) + "\n", encoding="utf-8")
        print(f"recorded {len(found)} ruff findings in {RECORD.relative_to(ROOT)}")
        return 0
    if args.check:
        record = recorded()
        if ruff_version() != record["ruff"]:
            print(f"the record was made with ruff {record['ruff']}, this is ruff {ruff_version()}: counts are not "
                  "comparable (install the pinned ruff, or re-record with --write)")
            return 1
        up = rose(counts, record["by_rule"])
        if up:
            for code, (was, now) in up.items():
                print(f"{code}: {was} -> {now} (the first 20 of its findings; the new ones are among them)")
                for f in [f for f in found if (f.get("code") or "syntax-error") == code][:20]:
                    loc = f.get("location") or {}
                    print(f"  {os.path.relpath(f['filename'], ROOT)}:{loc.get('row')}: {f.get('message')}")
            return 1
        print(f"{len(found)} ruff findings (record {record['findings']})"
              + ("; lower the record with --write" if len(found) < record["findings"] else ""))
        return 0
    print(f"{len(found)} ruff findings: {counts}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
