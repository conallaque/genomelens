# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Run the whole test suite in parallel, and prove it gave the same answer as the serial run.

Layer: outside the product (developer tooling), standard library only. Milestone C13 (2026-11-23).

    python -m tools.dev.fast_suite run [-n N] [--tier smoke|core|full] [--junitxml FILE] [pytest arguments]
    python -m tools.dev.fast_suite compare SERIAL.xml PARALLEL.xml
    python -m tools.dev.fast_suite heavy REPORT.xml [REPORT.xml ...] [--min-seconds 20] [--note TEXT] [--write]
    GENOMELENS_TIMELINE=run.tsv python -m tools.dev.fast_suite run ...      then:      python -m tools.dev.fast_suite timeline run.tsv

`run` needs `pytest-xdist` (MIT) in the interpreter that runs it; put it in a virtual environment made with
`--system-site-packages`, never into the shared Python (`requirements-dev.txt` pins the version this was proved with). It runs
the tests in up to two phases and writes one JUnit report: first every test not marked `serial` on N workers (test by test, idle
workers take over the queue of the busiest, `--dist worksteal`), then, only if some test is marked `serial`, those tests on their
own, in one process. A test is marked `serial` only when it cannot share a machine with another test running at the same time
(none is today; see tests/README.md). `--tier smoke` or `--tier core` runs that tier of tests/tiers.json (the same files as `pytest -m smoke`);
the default, `full`, runs everything. Each worker is limited to one thread per math library (OMP, OpenBLAS, MKL, Accelerate),
because eight workers each starting ten threads slow every test on a ten-core machine.

HEAVY TESTS FIRST. pytest-xdist's `worksteal` sends worker 1 the first share of the collection, worker 2 the next, and so on, then lets an idle
worker take half of the busiest queue's tail. A few tests take minutes (the 187-second `test_gene_detection_validation[TTN]`, and two more of about
100 seconds), and when they sit next to each other, as the slowest files do, one worker runs them one after another while the others finish and wait: the
first parallel run took 15.9 minutes, about what those three took in a row. `tests/heavy_tests.json` lists the tests that took 20 seconds or more
(`heavy` writes it from JUnit reports), and inside a worker `tests/conftest.py` puts the first of them at the head of worker 1's share, the second at the head
of worker 2's, and so on (`heavy_to_slice_heads`): they start together, and the tail, which is the part that is stolen, is the cheap tests.

`compare` is what "the same result" means: both reports hold the same tests, and each test has the same outcome (passed, failed,
error or skipped). Timings, order and which worker ran a test are ignored. It exits 1 and lists every difference otherwise.
"""
from __future__ import annotations

import argparse
import os
import re
import subprocess
import sys
import time
import xml.etree.ElementTree as ET
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
SERIAL_MARKER = "serial"
TIERS = ("smoke", "core", "full")
#: One thread per math library and per worker; a value already set in the environment is kept.
THREAD_LIMITS = ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "NUMEXPR_NUM_THREADS")


def outcomes(report: Path) -> dict[str, str]:
    """{test id: passed | failed | error | skipped} from a JUnit report. A test that failed in its setup and again in its
    teardown is one failed id with its worst outcome (error beats failed beats skipped beats passed)."""
    rank = {"passed": 0, "skipped": 1, "failed": 2, "error": 3}
    out: dict[str, str] = {}
    for tc in ET.parse(report).getroot().iter("testcase"):
        test_id = f"{tc.get('classname', '')}::{tc.get('name', '')}"
        state = ("error" if tc.find("error") is not None else "failed" if tc.find("failure") is not None
                 else "skipped" if tc.find("skipped") is not None else "passed")
        if test_id not in out or rank[state] > rank[out[test_id]]:
            out[test_id] = state
    return out


def compare(first: Path, second: Path) -> list[str]:
    """Every difference between two reports' results, as one line each; empty when they agree."""
    a, b = outcomes(first), outcomes(second)
    lines = [f"only in {first.name}: {t}" for t in sorted(set(a) - set(b))]
    lines += [f"only in {second.name}: {t}" for t in sorted(set(b) - set(a))]
    lines += [f"{t}: {a[t]} in {first.name}, {b[t]} in {second.name}" for t in sorted(set(a) & set(b)) if a[t] != b[t]]
    return lines


def merge(reports: list[Path], out: Path) -> dict[str, int]:
    """One JUnit report holding every test case of `reports`, with its counts; returns the counts."""
    cases = [tc for r in reports for tc in ET.parse(r).getroot().iter("testcase")]
    suite = ET.Element("testsuite", name="pytest")
    suite.extend(cases)
    counts = {"tests": len(cases), "failures": sum(c.find("failure") is not None for c in cases),
              "errors": sum(c.find("error") is not None for c in cases),
              "skipped": sum(c.find("skipped") is not None for c in cases)}
    suite.attrib.update({k: str(v) for k, v in counts.items()})
    suite.attrib["time"] = f"{sum(float(c.get('time') or 0) for c in cases):.3f}"
    root = ET.Element("testsuites")
    root.append(suite)
    ET.ElementTree(root).write(out, encoding="utf-8", xml_declaration=True)
    return counts


HEAVY_FILE = ROOT / "tests" / "heavy_tests.json"


def timeline(path: Path, heavy_seconds: float = 20.0) -> dict:
    """What each worker did in a run recorded with `GENOMELENS_TIMELINE=<file>`. A line is worker, start, stop, phase and node id, tab-separated; the phases
    are `session` (a worker starting, before it collects), setup, call and teardown of each test, and `end` (a worker finishing). Older files have no phase
    column and hold only calls; a `cpu` line (a sixth column) is the CPU seconds one test used, which a busy machine does not stretch. Returns {span, cpu, workers: {name:
    {tests, busy, cpu, startup, first, last, idle_at_end}}, heavy: [{id, worker, start, seconds}]}: times
    in seconds since the first line, `busy` the sum of every phase of every test, `startup` the time from a worker's start to its first test (it collects the
    whole suite first), and a heavy test one whose setup, call and teardown took `heavy_seconds` or more together."""
    rows = []
    cpu: dict[str, float] = {}
    longest_cpu = 0.0
    for line in path.read_text().splitlines():
        parts = line.split("\t")
        try:
            if len(parts) == 4:
                rows.append((parts[0], float(parts[1]), float(parts[2]), "call", parts[3]))
            elif len(parts) == 5:
                rows.append((parts[0], float(parts[1]), float(parts[2]), parts[3], parts[4]))
            elif len(parts) == 6 and parts[3] == "cpu":
                cpu[parts[0]] = cpu.get(parts[0], 0.0) + float(parts[5])
                longest_cpu = max(longest_cpu, float(parts[5]))
        except ValueError:
            continue
    if not rows:
        return {"span": 0.0, "cpu": round(sum(cpu.values()), 1), "longest_cpu": round(longest_cpu, 1), "workers": {}, "heavy": []}
    zero, end = min(r[1] for r in rows), max(r[2] for r in rows)
    workers: dict[str, dict] = {}
    starts: dict[str, float] = {}
    per_test: dict[tuple[str, str], list[float]] = {}
    for name, start, stop, phase, node in rows:
        w = workers.setdefault(name, {"tests": 0, "busy": 0.0, "first": None, "last": stop - zero})
        w["last"] = max(w["last"], stop - zero)
        if phase == "session":
            starts[name] = start
        elif phase in ("setup", "call", "teardown"):
            w["busy"] += stop - start
            w["first"] = start - zero if w["first"] is None else min(w["first"], start - zero)
            w["tests"] += phase == "call"
            slot = per_test.setdefault((name, node), [start, stop])
            slot[0], slot[1] = min(slot[0], start), max(slot[1], stop)
    for name, w in workers.items():
        w["cpu"] = cpu.get(name, 0.0)
        w["first"] = 0.0 if w["first"] is None else w["first"]
        w["startup"] = (w["first"] + zero - starts[name]) if name in starts else 0.0
        w["idle_at_end"] = (end - zero) - w["last"]
        for key in ("busy", "cpu", "startup", "first", "last", "idle_at_end"):
            w[key] = round(w[key], 1)
    heavy = [{"id": n, "worker": w, "start": round(s - zero, 1), "seconds": round(e - s, 1)} for (w, n), (s, e) in per_test.items() if e - s >= heavy_seconds]
    return {"span": round(end - zero, 1), "cpu": round(sum(cpu.values()), 1), "longest_cpu": round(longest_cpu, 1), "workers": dict(sorted(workers.items())),
            "heavy": sorted(heavy, key=lambda h: h["start"])}


def floor_seconds(summary: dict, cores: int) -> float:
    """An ESTIMATE of the least wall time the suite takes on `cores` free cores, from the CPU seconds the run recorded: the total over the cores, or the longest single test, whichever is more.
    It is a guide and not a bound: it leaves out each worker's start-up (about a minute, to collect the suite), it takes the cores as equal (on a Mac with fast and slow cores, work that moves
    to the slow ones costs more CPU seconds, so a busy run overstates it), and a test that only waits counts for almost nothing. Measure again on a quiet machine before quoting a time."""
    return max(summary.get("cpu", 0.0) / max(cores, 1), summary.get("longest_cpu", 0.0))


def render_timeline(summary: dict) -> str:
    """The summary as text: one line per worker, then each heavy test with the worker it ran on and when it started."""
    lines = [f"run of {summary['span']:.0f} s on {len(summary['workers'])} workers (from the first worker's start to the last stop)",
             "worker   tests    busy     cpu startup  first   last  idle at the end"]
    lines += [f"{n:<8} {w['tests']:5d} {w['busy']:7.0f} {w.get('cpu', 0.0):7.0f} {w['startup']:7.0f} {w['first']:6.0f} {w['last']:6.0f} {w['idle_at_end']:8.0f} s"
              for n, w in summary["workers"].items()]
    if summary.get("cpu"):
        n = max(len(summary["workers"]), 1)
        lines += ["", f"CPU time of all tests: {summary['cpu']:.0f} s (the longest single test {summary.get('longest_cpu', 0.0):.0f} s). Estimate of the least wall time, before each worker's start-up: "
                  f"{floor_seconds(summary, n):.0f} s on {n} free cores, {floor_seconds(summary, 10):.0f} s on 10. CPU seconds rise on a busy machine, so measure again on a quiet one."]
    lines += ["", "heavy tests (worker, start, seconds):"]
    lines += [f"  {h['worker']:<6} {h['start']:7.0f} {h['seconds']:7.1f}  {h['id'][-90:]}" for h in summary["heavy"]]
    return "\n".join(lines)


def slice_starts(total: int, workers: int) -> list[int]:
    """Where each worker's share of a collection of `total` tests starts: xdist 3.8.0's `worksteal` (`check_schedule`) sends the first idle worker
    `total // workers` tests, the next `remaining // workers_left`, and so on, in collection order."""
    starts, left, at = [], total, 0
    for k in range(workers):
        starts.append(at)
        take = left // (workers - k)
        at += take
        left -= take
    return starts


def heavy_to_slice_heads(ids: list[str], heavy: list[str], workers: int) -> list[str]:
    """`ids` with the heavy tests moved to the heads of the workers' shares: the first of `heavy` (the heaviest) heads worker 1's share, the second
    worker 2's, ...; past the last worker the next round goes second in each share. Every other test keeps its place. `heavy` names that are not in
    `ids` are ignored, and nothing changes with fewer than two workers. The result depends on nothing but its arguments: every worker must
    collect the same order, or xdist stops the run."""
    present = set(ids)
    chosen = [h for h in dict.fromkeys(heavy) if h in present]
    if workers < 2 or not chosen:
        return list(ids)
    n, starts, taken = len(ids), slice_starts(len(ids), workers), set(chosen)
    placed: dict[int, str] = {}
    for j, name in enumerate(chosen):
        at = starts[j % workers] + j // workers
        while at < n and at in placed:
            at += 1
        if at >= n:                                               # a share too short for another round: the last free place
            at = next(k for k in range(n - 1, -1, -1) if k not in placed)
        placed[at] = name
    rest = iter(i for i in ids if i not in taken)
    return [placed[k] if k in placed else next(rest) for k in range(n)]


def heavy_tests(path: Path | None = None) -> list[str]:
    """The heavy test ids of `tests/heavy_tests.json`, heaviest first; an empty list when the file is not there."""
    path = path or HEAVY_FILE
    if not path.is_file():
        return []
    import json
    return [entry["id"] for entry in sorted(json.loads(path.read_text())["tests"], key=lambda e: -e["seconds"])]


def _node_id(classname: str, name: str, root: Path) -> str:
    """pytest's node id (`tests/unit/test_x.py::test_name[param]`) for a JUnit test case: the class name is the dotted module path, with a class
    name after it for a test in a class; reports from two folders may leave `tests` off the front."""
    parts = classname.split(".")
    for cut in range(len(parts), 0, -1):
        for prefix in ("", "tests/"):
            rel = prefix + "/".join(parts[:cut]) + ".py"
            if (root / rel).is_file():
                return rel + "::" + (".".join(parts[cut:]) + "::" if cut < len(parts) else "") + name
    return classname + "::" + name


def heaviest(reports: list[Path], min_seconds: float, root: Path | None = None) -> list[dict]:
    """The tests that took `min_seconds` or more, from JUnit reports: [{id, seconds}], heaviest first. A test in several reports counts with its
    SHORTEST time (a run on a busy machine inflates every test; the least of them is nearest to the test's own cost)."""
    root = root or ROOT
    seen: dict[str, float] = {}
    for report in reports:
        for tc in ET.parse(report).getroot().iter("testcase"):
            key = _node_id(tc.get("classname", ""), tc.get("name", ""), root)
            seconds = float(tc.get("time") or 0.0)
            seen[key] = min(seen.get(key, seconds), seconds)
    rows = [{"id": k, "seconds": round(s, 1)} for k, s in seen.items() if s >= min_seconds]
    return sorted(rows, key=lambda r: (-r["seconds"], r["id"]))


def _workers(requested: int | None) -> int:
    return requested or max(2, min(8, (os.cpu_count() or 4) - 2))


def _expression(tier: str, serial: bool) -> str:
    """The `-m` expression for one phase: the tier (all tests for `full`) and whether the serial tests are in it."""
    marker = SERIAL_MARKER if serial else f"not {SERIAL_MARKER}"
    return marker if tier == "full" else f"{tier} and {marker}"


def has_serial_tests() -> bool:
    """Whether any test is marked `serial` (`@pytest.mark.serial` or `pytestmark = ...`). The second phase starts pytest again, and
    collecting the suite takes about a minute, so it is skipped when nothing would run in it."""
    mark = re.compile(r"^\s*(?:@pytest\.mark\.serial\b|pytestmark\s*=.*\bmark\.serial\b)", re.MULTILINE)
    return any(mark.search(path.read_text(encoding="utf-8", errors="ignore")) for path in (ROOT / "tests").rglob("test_*.py"))


def _environment() -> dict[str, str]:
    env = dict(os.environ)
    for name in THREAD_LIMITS:
        env.setdefault(name, "1")
    return env


def run(workers: int | None, junit: Path, extra: list[str], tier: str = "full") -> int:
    try:
        import xdist  # noqa: F401
    except ImportError:
        print("pytest-xdist is not installed in this Python. Make a virtual environment that sees the shared packages and put it "
              "there:\n    python3 -m venv --system-site-packages .venv-fast && .venv-fast/bin/pip install pytest-xdist\n"
              "then run this tool with .venv-fast/bin/python.", file=sys.stderr)
        return 2
    if any(a == "-m" or (a.startswith("-m") and not a.startswith("--")) for a in extra):
        print("fast_suite chooses the tests by marker itself (the tier and `serial`); use --tier smoke|core|full instead of -m.",
              file=sys.stderr)
        return 2
    n = _workers(workers)
    base = [sys.executable, "-m", "pytest", "-p", "no:cacheprovider", *extra]
    env, parts, started = _environment(), [], time.time()
    first = junit.with_name(junit.stem + ".parallel.xml")
    code = subprocess.run([*base, "-n", str(n), "--dist", "worksteal", "-m", _expression(tier, False), f"--junitxml={first}"],
                          cwd=ROOT, env=env).returncode
    parts.append(first)
    middle = time.time()
    second = junit.with_name(junit.stem + ".serial.xml")
    again = subprocess.run([*base, "-m", _expression(tier, True), f"--junitxml={second}"], cwd=ROOT, env=env).returncode \
        if has_serial_tests() else 0
    if second.exists():
        parts.append(second)
    counts = merge([p for p in parts if p.exists()], junit)
    for part in parts:
        part.unlink(missing_ok=True)
    print(f"\nfast suite ({tier}): {counts['tests']} tests, {counts['failures']} failed, {counts['errors']} errors, "
          f"{counts['skipped']} skipped; {middle - started:.0f} s on {n} workers, then {time.time() - middle:.0f} s for the serial "
          f"tests; report: {junit}")
    # pytest's own codes: 0 all passed, 1 some test failed, 5 nothing was collected (the serial phase has nothing to run); 2 to 4 are an
    # interruption, an internal error or a usage error. A failed test is a failed run, as with pytest itself: the first version of this tool
    # returned 0 for it, and the local CI gate (tools/dev/gate.py) called a core-tier run with 13 failures "passed".
    other = [c for c in (code, again) if c not in (0, 1, 5)]
    if other:
        return other[0]
    return 1 if (code == 1 or again == 1 or counts["failures"] or counts["errors"]) else 0


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    sub = ap.add_subparsers(dest="cmd", required=True)
    r = sub.add_parser("run", help="run the suite in parallel")
    r.add_argument("-n", "--workers", type=int, default=None)
    r.add_argument("--tier", choices=TIERS, default="full", help="smoke or core: the tests/tiers.json tiers; full: everything")
    r.add_argument("--junitxml", type=Path, default=ROOT / "junit.xml")
    c = sub.add_parser("compare", help="do two JUnit reports hold the same results?")
    c.add_argument("serial", type=Path)
    c.add_argument("parallel", type=Path)
    tl = sub.add_parser("timeline", help="what each worker did in a run recorded with GENOMELENS_TIMELINE=<file>")
    tl.add_argument("file", type=Path)
    h = sub.add_parser("heavy", help="list (or write to tests/heavy_tests.json) the tests that took a long time")
    h.add_argument("reports", type=Path, nargs="+")
    h.add_argument("--min-seconds", type=float, default=20.0)
    h.add_argument("--write", action="store_true", help="write tests/heavy_tests.json instead of printing")
    h.add_argument("--note", default="", help="what the reports are, for the file's `measured` field (the file names when left out)")
    args, extra = ap.parse_known_args(argv)
    if args.cmd == "timeline":
        print(render_timeline(timeline(args.file)))
        return 0
    if args.cmd == "heavy":
        rows = heaviest(args.reports, args.min_seconds)
        if not args.write:
            print("\n".join(f"{r['seconds']:8.1f}  {r['id']}" for r in rows))
            return 0
        import json
        HEAVY_FILE.write_text(json.dumps({
            "_what_this_is": ("The tests that took 20 seconds or more in the reports named in `measured`, heaviest first, for tools/dev/fast_suite.py: "
                              "inside an xdist worker, tests/conftest.py starts them at the heads of different workers' shares of the collection "
                              "(`heavy_to_slice_heads`). Regenerate with `python -m tools.dev.fast_suite heavy REPORT.xml ... --write`; "
                              "a test that is renamed or removed here is ignored, one that is missing only runs where it falls."),
            "min_seconds": args.min_seconds, "measured": args.note or [r.name for r in args.reports], "tests": rows}, indent=2) + "\n")
        print(f"wrote {len(rows)} tests to {HEAVY_FILE.relative_to(ROOT)}")
        return 0
    if args.cmd == "compare":
        diffs = compare(args.serial, args.parallel)
        print("\n".join(diffs[:200]) if diffs else f"identical: {len(outcomes(args.serial))} tests, the same outcome for each")
        if len(diffs) > 200:
            print(f"... and {len(diffs) - 200} more")
        return 1 if diffs else 0
    return run(args.workers, args.junitxml, [a for a in extra if a != "--"], args.tier)


if __name__ == "__main__":
    sys.exit(main())
