# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Compare two pytest JUnit XML reports test by test: the tests added, lost, and whose outcome changed.

Layer: outside the product (developer tooling). Proves a change kept the suite whole: run the suite before and after
with `--junitxml`, then compare. A lost test or a changed outcome is listed and the exit code is 1; added tests are
listed but do not fail. `tools/dev/two_way_verify.py --baseline` runs this on its fresh-clone report.

    python -m tools.dev.junit_compare BEFORE.xml AFTER.xml
"""
from __future__ import annotations

import argparse
import xml.etree.ElementTree as ET
from pathlib import Path


def outcomes(report: Path) -> dict[str, str]:
    """{classname::name: "passed" | "failed" | "skipped"} for every test case in the report."""
    out = {}
    for tc in ET.parse(report).getroot().iter("testcase"):
        kids = {c.tag for c in tc}
        out[f"{tc.get('classname')}::{tc.get('name')}"] = (
            "failed" if kids & {"failure", "error"} else "skipped" if "skipped" in kids else "passed")
    return out


def compare(old: dict[str, str], new: dict[str, str]) -> dict[str, list[str]]:
    return {"added": sorted(set(new) - set(old)), "lost": sorted(set(old) - set(new)),
            "changed": sorted(n for n in set(old) & set(new) if old[n] != new[n])}


def _counts(d: dict[str, str]) -> dict[str, int]:
    return {k: list(d.values()).count(k) for k in ("passed", "failed", "skipped")}


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("before", type=Path)
    ap.add_argument("after", type=Path)
    args = ap.parse_args(argv)
    old, new = outcomes(args.before), outcomes(args.after)
    diff = compare(old, new)
    print(f"before: {_counts(old)}  after: {_counts(new)}")
    print(f"added: {len(diff['added'])}")
    for n in diff["added"]:
        print(f"  + {n} {new[n]}")
    print(f"lost: {len(diff['lost'])}")
    for n in diff["lost"]:
        print(f"  - {n} {old[n]}")
    print(f"changed outcome: {len(diff['changed'])}")
    for n in diff["changed"]:
        print(f"  ~ {n} {old[n]} -> {new[n]}")
    return 1 if diff["lost"] or diff["changed"] else 0


if __name__ == "__main__":
    raise SystemExit(main())
