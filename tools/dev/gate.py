# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The local CI run: every check the repository's CI workflow makes, run on this machine, with a report you can keep (milestone C16, 2026-11-23).

Layer: outside the product (developer tooling), standard library only. GitHub Actions is not available to this project for now, so this is
the gate: a change is checked here before it is committed, and the report of the run is the record that it was.

    python -m tools.dev.gate                      the core tier of the tests, and every other check
    python -m tools.dev.gate --tier full         the whole suite (about 16 minutes on 8 workers; see tests/README.md)
    python -m tools.dev.gate --tier smoke        the quickest
    python -m tools.dev.gate --only lint,types   named steps only (--skip drops some)
    python -m tools.dev.gate --list              the steps and their commands

`tools/dev/ci_local.py` (older) runs ONE job of the workflow's shell steps as the workflow writes them; this runs every check, once, with a
report.

THE STEPS are those of `.github/workflows/ci.yml`, in the order a failure is cheapest to find: `privacy` (the privacy guard over every
tracked file), `gitignore` (the data-file rules of the repository), `lint` and `types` (the ratchets), `entry` (the program's modules
import), `structure` (tests/structure), `tests` (the suite, in parallel when pytest-xdist is on the path: `tools/dev/fast_suite.py`),
`endtoend` (the synthetic genome through `analyze.py`), `supply-chain` (the lock, the licenses and the scan agree), `docs` (the site
stages, and builds when MkDocs is installed) and `wheel` (the installable package builds).

THE REPORT is `ci-<commit>.json` and `ci-<commit>.md` in `--out` (default `build/ci/`, which git ignores): each step's command, exit code,
seconds and the tail of its output, and the commit, the tier and the time. The exit code is 0 only if every step ran and passed. A step
whose tool is missing is reported as `skipped` with the reason, never as a pass. On a branch that has not been merged yet the freshness
checks of generated files (the program index, the package tables, the test tiers) fail until the generators are run; the report lists
them as failures, because they are.
"""
from __future__ import annotations

import argparse
import importlib.util
import json
import os
import subprocess
import sys
import tempfile
import time
from dataclasses import asdict, dataclass, field
from datetime import datetime
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
DEFAULT_OUT = ROOT / "build" / "ci"
PYTEST_ARGS = ["--ignore=tests/unit/test_real_data_html_json_parity.py"]
TAIL_LINES = 40


@dataclass
class Step:
    name: str
    title: str
    command: list[str] | None = None            # None: the step is a function (`check`)
    needs: str = ""                             # an importable module the step cannot run without
    env: dict[str, str] = field(default_factory=dict)


@dataclass
class Result:
    name: str
    title: str
    status: str                                 # passed, failed or skipped
    seconds: float = 0.0
    exit_code: int | None = None
    command: str = ""
    reason: str = ""
    tail: list[str] = field(default_factory=list)


def _have(module: str) -> bool:
    return importlib.util.find_spec(module) is not None


def steps(tier: str = "core", out: Path = DEFAULT_OUT) -> list[Step]:
    py = sys.executable
    work = Path(tempfile.gettempdir()) / "genomelens-ci-work"
    parallel = _have("xdist") and (ROOT / "tools" / "dev" / "fast_suite.py").is_file()
    tests = ([py, "-m", "tools.dev.fast_suite", "run", "--tier", tier, "--junitxml", str(out / "junit.xml"), *PYTEST_ARGS]
             if parallel else [py, "-m", "pytest", "-q", *([] if tier == "full" else ["-m", tier]), *PYTEST_ARGS])
    return [
        Step("privacy", "the privacy guard, over every tracked file", [py, "tools/dev/privacy_guard.py", "--all"]),
        Step("gitignore", "the repository's data-file rules (.gitignore, tracked files)", None),
        Step("lint", "ruff: no rule's count may rise", [py, "-m", "tools.dev.lint_ratchet", "--check"], needs="ruff"),
        Step("types", "mypy: the error count may only go down", [py, "-m", "tools.dev.type_ratchet", "--check"], needs="mypy"),
        Step("entry", "the program's modules import",
             [py, "-c", "import pipeline, analyze; from report import renderers; import ancestry, core, econ, pgx, risk, tools, wellness, serve"]),
        Step("structure", "the structure checks (tests/structure)", [py, "-m", "pytest", "-q", "tests/structure", *PYTEST_ARGS]),
        Step("tests", f"the test suite, tier {tier}", tests),
        Step("endtoend", "the synthetic genome through analyze.py",
             [py, "analyze.py", "data/test_genome.txt", "--no-ai", "--output", str(work / "report.html")]),
        Step("supply-chain", "the lock, the licenses, the SBOM and the vulnerability scan agree", [py, "-m", "tools.dev.supply_chain", "check"]),
        Step("docs", "the documentation site stages (and builds, where MkDocs is installed)",
             [py, "-m", "tools.docs.build_site", "--out", str(work / "docs"), *([] if _have("mkdocs") else ["--stage-only"])]),
        Step("wheel", "the installable package builds",
             [py, "-m", "pip", "wheel", "--no-deps", "--no-build-isolation", "--no-index", "-q", "-w", str(work / "wheel"), "."]),
    ]


def check_gitignore() -> tuple[bool, list[str]]:
    """The data-file rules `.github/workflows/ci.yml` states in shell: the three exceptions are still named, every tracked data file is
    named in `.gitignore` (or sits in the synthetic fixture folder), and no tracked file is one that `.gitignore` ignores."""
    lines = (ROOT / ".gitignore").read_text().splitlines()
    problems = [f"missing from .gitignore: {rule}" for rule in
                ("*.csv", "!data/LifeTable_USA_Mx_2015.csv", "!data/econ/mortality/ssa_period_life_table_2023_TR2026.csv", "!data/test_genome.txt")
                if rule not in lines]
    named = {ln[1:].lstrip("/") for ln in lines if ln.startswith("!") and not any(c in ln for c in "*?[") and not ln.endswith("/")}
    tracked = subprocess.run(["git", "-c", "core.quotePath=false", "ls-files"], cwd=ROOT, capture_output=True, text=True, check=True).stdout.splitlines()
    suffixes = (".csv", ".txt", ".vcf", ".vcf.gz", ".23andme")
    problems += [f"data file tracked and not named in .gitignore: {f}" for f in tracked
                 if f.lower().endswith(suffixes) and not f.startswith("tests/fixtures/synthetic/") and f not in named]
    forced = subprocess.run(["git", "-c", "core.quotePath=false", "-c", "core.excludesFile=/dev/null", "ls-files", "-ci", "--exclude-standard"],
                            cwd=ROOT, capture_output=True, text=True, check=True).stdout.splitlines()
    problems += [f"tracked past an ignore rule: {f}" for f in forced]
    return not problems, problems


def commit() -> str:
    done = subprocess.run(["git", "rev-parse", "--short=8", "HEAD"], cwd=ROOT, capture_output=True, text=True)
    dirty = subprocess.run(["git", "status", "--porcelain", "--untracked-files=no"], cwd=ROOT, capture_output=True, text=True).stdout.strip()
    return (done.stdout.strip() or "unknown") + (".dirty" if dirty else "")


def run_step(step: Step) -> Result:
    if step.needs and not _have(step.needs):
        return Result(step.name, step.title, "skipped", reason=f"{step.needs} is not installed in this Python")
    started = time.monotonic()
    if step.command is None:
        ok, problems = check_gitignore()
        return Result(step.name, step.title, "passed" if ok else "failed", round(time.monotonic() - started, 1), 0 if ok else 1,
                      "check_gitignore()", tail=problems[:TAIL_LINES])
    env = {**os.environ, "PYTHONDONTWRITEBYTECODE": "1", **step.env}
    work = Path(tempfile.gettempdir()) / "genomelens-ci-work"
    work.mkdir(parents=True, exist_ok=True)
    try:
        done = subprocess.run(step.command, cwd=ROOT, capture_output=True, text=True, env=env)
        code, output = done.returncode, (done.stdout + done.stderr).splitlines()
    except OSError as e:
        code, output = 127, [str(e)]
    return Result(step.name, step.title, "passed" if code == 0 else "failed", round(time.monotonic() - started, 1), code,
                  " ".join(step.command), tail=output[-TAIL_LINES:])


def report(results: list[Result], tier: str, out: Path) -> tuple[Path, Path]:
    out.mkdir(parents=True, exist_ok=True)
    stamp = commit()
    summary = {"commit": stamp, "tier": tier, "when": datetime.now().isoformat(timespec="seconds"), "python": sys.version.split()[0],
               "passed": sum(r.status == "passed" for r in results), "failed": sum(r.status == "failed" for r in results),
               "skipped": sum(r.status == "skipped" for r in results), "steps": [asdict(r) for r in results]}
    json_path, md_path = out / f"ci-{stamp}.json", out / f"ci-{stamp}.md"
    json_path.write_text(json.dumps(summary, indent=2) + "\n")
    lines = [f"# Local CI run, commit {stamp}, tier {tier}", "", f"{summary['when']}; {summary['passed']} passed, {summary['failed']} failed, "
             f"{summary['skipped']} skipped.", "", "| Step | Result | Seconds | What it checks |", "|---|---|---|---|"]
    lines += [f"| {r.name} | {r.status} | {r.seconds:g} | {r.title} |" for r in results]
    for r in results:
        if r.status != "passed":
            lines += ["", f"## {r.name}: {r.status}", "", f"`{r.command}`" if r.command else "", r.reason, "", "```text", *r.tail, "```"]
    md_path.write_text("\n".join(lines) + "\n")
    return json_path, md_path


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--tier", choices=("smoke", "core", "full"), default="core")
    ap.add_argument("--only", default="", help="comma-separated step names")
    ap.add_argument("--skip", default="", help="comma-separated step names")
    ap.add_argument("--out", type=Path, default=DEFAULT_OUT)
    ap.add_argument("--list", action="store_true")
    args = ap.parse_args(argv)
    chosen = steps(args.tier, args.out)
    known = {s.name for s in chosen}
    only = {n for n in args.only.split(",") if n}
    skip = {n for n in args.skip.split(",") if n}
    if (only | skip) - known:
        print(f"unknown step(s): {sorted((only | skip) - known)}; the steps are {', '.join(sorted(known))}", file=sys.stderr)
        return 2
    chosen = [s for s in chosen if (not only or s.name in only) and s.name not in skip]
    if args.list:
        for s in chosen:
            print(f"{s.name:13s} {s.title}\n{'':13s} {' '.join(s.command) if s.command else 'check_gitignore()'}")
        return 0
    results = []
    for s in chosen:
        print(f"== {s.name}: {s.title}", flush=True)
        r = run_step(s)
        results.append(r)
        print(f"   {r.status} in {r.seconds:g} s" + (f" ({r.reason})" if r.reason else ""), flush=True)
    json_path, md_path = report(results, args.tier, args.out)
    failed = [r.name for r in results if r.status == "failed"]
    print(f"\n{len(results) - len(failed)} of {len(results)} steps passed" + (f"; FAILED: {', '.join(failed)}" if failed else "")
          + f"\nreport: {md_path}")
    return 1 if failed else 0


if __name__ == "__main__":
    sys.exit(main())
