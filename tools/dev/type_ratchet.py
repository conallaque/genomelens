# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The mypy error count over the pipeline and the typed contracts, which may only go down.

Layer: outside the product (developer tooling). Runs mypy (with the repository's `pyproject.toml` settings) on
`pipeline/` and every `*/contracts.py`, and compares the number of errors with `validation/type_ratchet.json`. Most
of the recorded errors are callers annotated `dict` receiving a typed contract (mypy does not accept a `TypedDict`
where a plain `dict` is declared): annotating such a parameter with its contract, or `Mapping[str, Any]`, removes
them. `tests/structure/test_type_ratchet.py` fails when the count rises.

mypy's cache is kept in `~/.cache/genomelens/mypy` (or `MYPY_CACHE_DIR`), not in the repository. A run of the tests must not add a
folder to the repository: the tests that check a run wrote nothing there (`test_local_web`, `test_serve` and others) would see it
appear when this ran beside them under pytest-xdist (`tools/dev/fast_suite.py`); and a second run takes seconds, not minutes.

    python -m tools.dev.type_ratchet            print the count and the errors by kind
    python -m tools.dev.type_ratchet --check    exit 1 if the count rose above the record
    python -m tools.dev.type_ratchet --write    record the current count (after lowering it)
"""
from __future__ import annotations

import argparse
import json
import os
import re
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
RECORD = ROOT / "validation" / "type_ratchet.json"
CACHE = Path(os.environ.get("MYPY_CACHE_DIR") or Path.home() / ".cache" / "genomelens" / "mypy")
SCOPE = ["pipeline", "core/contracts.py", "risk/contracts.py", "pgx/contracts.py", "ancestry/contracts.py",
         "wellness/contracts.py", "econ/contracts.py"]


def errors() -> list[str]:
    done = subprocess.run([sys.executable, "-m", "mypy", "--no-error-summary", *SCOPE], cwd=ROOT,
                          capture_output=True, text=True, env={**os.environ, "MYPY_CACHE_DIR": str(CACHE)})
    return [line for line in done.stdout.splitlines() if ": error:" in line]


def by_code(lines: list[str]) -> dict[str, int]:
    out: dict[str, int] = {}
    for line in lines:
        m = re.search(r"\[([a-z-]+)\]$", line)
        out[m.group(1) if m else "other"] = out.get(m.group(1) if m else "other", 0) + 1
    return dict(sorted(out.items(), key=lambda kv: -kv[1]))


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--check", action="store_true")
    ap.add_argument("--write", action="store_true")
    args = ap.parse_args(argv)
    found = errors()
    if args.write:
        RECORD.write_text(json.dumps({"_what_this_is": "mypy errors over the scope below; may only go down "
                                      "(`python -m tools.dev.type_ratchet`).", "scope": SCOPE,
                                      "errors": len(found), "by_code": by_code(found)}, indent=1) + "\n",
                          encoding="utf-8")
        print(f"recorded {len(found)} mypy errors in {RECORD.relative_to(ROOT)}")
        return 0
    if args.check:
        recorded = json.loads(RECORD.read_text(encoding="utf-8"))["errors"]
        if len(found) > recorded:
            print(f"mypy errors rose from {recorded} to {len(found)}:")
            print("\n".join(found))
            return 1
        print(f"{len(found)} mypy errors (record {recorded})"
              + ("; lower the record with --write" if len(found) < recorded else ""))
        return 0
    print(f"{len(found)} mypy errors: {by_code(found)}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
