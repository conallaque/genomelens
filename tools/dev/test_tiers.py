# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Test tiers: which test files run in `pytest -m smoke` and `pytest -m core` (restructure Phase 8).

Layer: outside the product (developer tooling). Tiers are chosen by measured time, from a JUnit XML report of a full
run (`pytest --junitxml=FILE`), and written to `tests/tiers.json`; `tests/conftest.py` marks every test in a listed
file. A plain `pytest` still runs everything: the markers only let you choose less.

    smoke       files that took at most SMOKE_SECONDS in the measured run, plus tests/structure
    core        files that took at most CORE_SECONDS (everything in smoke is also core)
    full_only   measured files slower than CORE_SECONDS: they run in a plain `pytest` only
    unmeasured  test files the report does not cover (the parity test every run ignores)

Every test file is in core, full_only or unmeasured, so a new file fails `tests/structure/test_tiers.py` until it is
measured. Measuring it does not need a full run: run the new file alone with `--junitxml` and merge that report.
The tiers table in tests/README.md is written from the same measurements.

    python -m tools.dev.test_tiers REPORT.xml            rewrite tests/tiers.json and the README table from a full run
    python -m tools.dev.test_tiers NEW.xml --merge       add or re-measure the files in NEW.xml, keep the rest
    python -m tools.dev.test_tiers --merge               re-derive from the stored measurements (after a file is deleted)
    python -m tools.dev.test_tiers [REPORT.xml] --check  show what would change, write nothing (exit 1 if anything would)
"""
from __future__ import annotations

import argparse
import collections
import json
import xml.etree.ElementTree as ET
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
TIERS = ROOT / "tests" / "tiers.json"
README = ROOT / "tests" / "README.md"
SMOKE_SECONDS = 0.5
CORE_SECONDS = 10.0
README_BEGIN = "<!-- tiers table: written by `python -m tools.dev.test_tiers`; do not edit by hand -->"
README_END = "<!-- end of tiers table -->"


def measurements(report: Path) -> tuple[dict[str, dict], str | None]:
    """{test file: {"tests": count, "seconds": total}} from a JUnit XML report, and the report's date."""
    per: dict[str, dict] = collections.defaultdict(lambda: {"tests": 0, "seconds": 0.0})
    root = ET.parse(report).getroot()
    for case in root.iter("testcase"):
        parts = case.get("classname", "").split(".")
        k = next((i for i, p in enumerate(parts) if p.startswith("test_")), None)
        if k is None:
            continue
        m = per["/".join(parts[:k + 1]) + ".py"]
        m["tests"] += 1
        m["seconds"] += float(case.get("time") or 0)
    stamp = next((s.get("timestamp") for s in root.iter("testsuite") if s.get("timestamp")), "") or ""
    return {f: {"tests": m["tests"], "seconds": round(m["seconds"], 3)} for f, m in sorted(per.items())}, stamp[:10] or None


def file_times(report: Path) -> dict[str, float]:
    """Seconds per test file, from a JUnit XML report."""
    return {f: m["seconds"] for f, m in measurements(report)[0].items()}


def test_files() -> list[str]:
    """Every test file under tests/, as a path from the repository root."""
    return sorted(p.relative_to(ROOT).as_posix() for p in (ROOT / "tests").rglob("test_*.py"))


def tiers(measured: dict[str, dict], date: str | None) -> dict:
    existing = {f: m for f, m in sorted(measured.items()) if (ROOT / f).is_file()}
    structure = {p.relative_to(ROOT).as_posix() for p in (ROOT / "tests" / "structure").glob("test_*.py")}
    smoke = sorted({f for f, m in existing.items() if m["seconds"] <= SMOKE_SECONDS} | structure)
    core = sorted(set(smoke) | {f for f, m in existing.items() if m["seconds"] <= CORE_SECONDS})
    return {
        "_what_this_is": ("Test files per tier, chosen by measured time (python -m tools.dev.test_tiers REPORT.xml). "
                          "A plain `pytest` runs every test; `pytest -m smoke` or `-m core` runs less."),
        "_measured": {"date": date, "smoke_seconds_per_file": SMOKE_SECONDS, "core_seconds_per_file": CORE_SECONDS,
                      "files_measured": len(existing)},
        "smoke": smoke,
        "core": core,
        "full_only": sorted(set(existing) - set(core)),
        "unmeasured": sorted(set(test_files()) - set(existing) - set(core)),
        "measured": existing,
    }


def _duration(seconds: float) -> str:
    return f"{seconds:.0f} s" if seconds < 120 else f"{seconds / 60:.1f} minutes"


def readme_table(t: dict) -> str:
    """The tiers table for tests/README.md, between its markers."""
    m = t["measured"]

    def cell(files) -> str:
        files = [f for f in files if f in m]
        tests = sum(m[f]["tests"] for f in files)
        return f"{len(files)} files, {tests:,} tests, {_duration(sum(m[f]['seconds'] for f in files))} of test time"

    lines = [README_BEGIN,
             f"| Command | Runs | Measured on {t['_measured']['date']} |", "|---|---|---|",
             f"| `pytest -m smoke` | files that took at most {SMOKE_SECONDS:g} s in the measured run, plus every structure "
             f"check in `tests/structure/` | {cell(t['smoke'])} |",
             f"| `pytest -m core` | files that took at most {CORE_SECONDS:g} s (smoke included) | {cell(t['core'])} |",
             f"| `pytest` | everything | {cell(m)} |", "",
             f"{len(t['full_only'])} files are slower than {CORE_SECONDS:g} s, so only a plain `pytest` runs them. "
             f"Not measured: {', '.join(f'`{f}`' for f in t['unmeasured']) or 'none'}.",
             README_END]
    return "\n".join(lines)


def readme_text(t: dict) -> str:
    text = README.read_text(encoding="utf-8")
    start, end = text.index(README_BEGIN), text.index(README_END) + len(README_END)
    return text[:start] + readme_table(t) + text[end:]


def readme_is_current() -> bool:
    return readme_text(json.loads(TIERS.read_text())) == README.read_text(encoding="utf-8")


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("report", type=Path, nargs="?", help="a JUnit XML report (pytest --junitxml=FILE)")
    ap.add_argument("--merge", action="store_true", help="keep the stored measurements of files the report lacks")
    ap.add_argument("--check", action="store_true", help="show what would change and write nothing")
    args = ap.parse_args(argv)
    old = json.loads(TIERS.read_text()) if TIERS.exists() else {}
    if args.report is None and not args.merge:
        ap.error("give a report, or --merge to re-derive from the stored measurements")
    measured, date = measurements(args.report) if args.report else ({}, None)
    if args.merge:
        measured = {**old.get("measured", {}), **measured}
        date = max(filter(None, (old.get("_measured", {}).get("date"), date)), default=None)
    new = tiers(measured, date)
    changed = False
    for tier in ("smoke", "core", "full_only", "unmeasured"):
        added = sorted(set(new[tier]) - set(old.get(tier, [])))
        dropped = sorted(set(old.get(tier, [])) - set(new[tier]))
        changed |= bool(added or dropped)
        print(f"{tier}: {len(new[tier])} files (+{len(added)} -{len(dropped)})")
    readme = readme_text(new)
    changed |= readme != README.read_text(encoding="utf-8") or new.get("measured") != old.get("measured")
    if args.check:
        return 1 if changed else 0
    TIERS.write_text(json.dumps(new, indent=1) + "\n")
    README.write_text(readme, encoding="utf-8")
    print(f"wrote {TIERS.relative_to(ROOT)} and the table in {README.relative_to(ROOT)}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
