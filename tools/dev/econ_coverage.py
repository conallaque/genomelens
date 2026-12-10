# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Line coverage of the economics package, from the golden synthetic run and from the test suite.

Layer: outside the product (developer tooling). Built on Python's own `sys.monitoring` (Python 3.12 and later), so it
needs no coverage package. It records which executable lines of each real module under `econ/` (alias files are
skipped) two sources run, each in a fresh interpreter:

- golden: the synthetic genome (`data/test_genome.txt`, not a real person) with the local model off, the input of
  `tools/dev/golden.py`, run in-process; its outputs go to a temporary folder that is deleted;
- suite: the full test suite in-process, without `tests/unit/test_real_data_html_json_parity.py` (as always).

Code that a test runs in a subprocess is not counted, nor code that moves out of `econ/`. The record,
`validation/econ_coverage.json`, keeps per-module line counts: executable, run by golden, run by the suite, run by
neither, and the Python version they were counted under (line counts depend on it). `--check` fails when the total
that neither source runs rose, or when a module whose executable count is unchanged has more unrun lines; `--write`
refuses to record a rise unless told to (`--allow-rise`), so the floor cannot drop unnoticed. The lines of the last
measurement are kept outside the repository (`~/.cache/genomelens/econ_coverage_lines.json`) for `--gaps`.

    python -m tools.dev.econ_coverage --golden-only     golden only (about a minute); print the per-module shares
    python -m tools.dev.econ_coverage --write           both sources (about 25 minutes); rewrite the record
    python -m tools.dev.econ_coverage --check           both sources; exit 1 if coverage fell
    python -m tools.dev.econ_coverage --gaps MODULE     the last measurement's unrun lines in MODULE, by function
"""
from __future__ import annotations

import argparse
import ast
import json
import os
import subprocess
import sys
import tempfile
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from tools.dev.code_metrics import MOVED_MARKER  # noqa: E402

RECORD = ROOT / "validation" / "econ_coverage.json"
CACHE = Path.home() / ".cache" / "genomelens" / "econ_coverage_lines.json"
GENOME = "data/test_genome.txt"
PARITY = "tests/unit/test_real_data_html_json_parity.py"
SOURCES = ("golden", "suite")
OPT_IN = "GENOMELENS_COVERAGE"         # the opt-in test's switch; never passed on to the measured suite
OWN_TEST = "tests/structure/test_econ_coverage.py"
PYTHON = "{}.{}".format(*sys.version_info[:2])


def modules() -> list[str]:
    """The real modules under `econ/`, as repository-relative paths, tracked or new (untracked but not ignored: a
    module a split creates must count before it is staged); alias files are skipped."""
    listed = subprocess.run(["git", "ls-files", "-co", "--exclude-standard", "--", "econ/*.py"], cwd=ROOT,
                            capture_output=True, text=True, check=True).stdout.split()
    return sorted(p for p in set(listed) if (ROOT / p).is_file()
                  and MOVED_MARKER not in (ROOT / p).read_text(encoding="utf-8", errors="ignore"))


def executable(path: str) -> set[int]:
    """The line numbers that carry bytecode in `path`, in the module and every function and class inside it."""
    return _lines(compile((ROOT / path).read_text(encoding="utf-8"), str(ROOT / path), "exec"))


def _lines(code) -> set[int]:
    out = {line for _, _, line in code.co_lines() if line}
    for const in code.co_consts:
        if hasattr(const, "co_lines"):
            out |= _lines(const)
    return out


def _measure(source: str, out: Path) -> int:
    """Run one source in this process with line events on for the econ modules; write the lines each module ran."""
    targets = {str(ROOT / p): p for p in modules()}
    hits: dict[str, set[int]] = {p: set() for p in targets.values()}
    mon = sys.monitoring
    tool = mon.COVERAGE_ID
    mon.use_tool_id(tool, "econ_coverage")

    def on_line(code, line):
        seen = hits.get(targets.get(code.co_filename, ""))
        if seen is not None:
            seen.add(line)
        return mon.DISABLE                         # one event per location is enough for coverage

    mon.register_callback(tool, mon.events.LINE, on_line)
    mon.set_events(tool, mon.events.LINE)
    os.chdir(ROOT)
    try:
        code = _run_golden() if source == "golden" else _run_suite()
    finally:
        mon.set_events(tool, 0)
        mon.free_tool_id(tool)
    out.write_text(json.dumps({p: sorted(v) for p, v in hits.items()}))
    return code


def _run_golden() -> int:
    import analyze
    with tempfile.TemporaryDirectory(prefix="genomelens-coverage-") as tmp:
        try:
            analyze.main([GENOME, "--no-ai", "--output", str(Path(tmp) / "report.html")])
        except SystemExit as stop:
            return int(stop.code or 0)
    return 0


def _run_suite() -> int:
    """The full suite, less the parity module (as always) and this record's own test, which reads the record being
    measured for."""
    import pytest
    return int(pytest.main(["-q", "-p", "no:cacheprovider", f"--ignore={PARITY}", f"--ignore={OWN_TEST}"]))


def measure(sources=SOURCES) -> dict[str, dict[str, list[int]]]:
    """Each source in a fresh interpreter (so one cannot leave state for the other) with a fixed hash seed (so a path
    that depends on set order runs the same way every time); the lines each ran, per module."""
    env = {**{k: v for k, v in os.environ.items() if k != OPT_IN}, "PYTHONHASHSEED": "0"}
    lines = {}
    with tempfile.TemporaryDirectory(prefix="genomelens-coverage-") as tmp:
        for source in sources:
            out, log = Path(tmp) / f"{source}.json", Path(tmp) / f"{source}.log"
            with open(log, "w") as stream:
                done = subprocess.run([sys.executable, "-m", "tools.dev.econ_coverage", "--measure", source, str(out)],
                                      cwd=ROOT, env=env, stdout=stream, stderr=subprocess.STDOUT)
            if done.returncode != 0:
                tail = "".join(log.read_text(errors="replace").splitlines(keepends=True)[-15:])
                raise SystemExit(f"the {source} run failed (exit {done.returncode}):\n{tail}")
            lines[source] = json.loads(out.read_text())
    return lines


def summarize(lines: dict[str, dict[str, list[int]]]) -> dict:
    """Per-module counts and their total, in the record's layout."""
    mods = {}
    for path in modules():
        ex = executable(path)
        ran = {s: set(lines.get(s, {}).get(path, ())) & ex for s in SOURCES}
        mods[path] = {"executable": len(ex), **{s: len(ran[s]) for s in SOURCES},
                      "unrun": len(ex - set().union(*ran.values()))}
    total = {k: sum(m[k] for m in mods.values()) for k in ("executable", *SOURCES, "unrun")}
    return {"_what_this_is": "Executable lines of each real econ/ module, and how many the golden synthetic run and the "
                             "test suite run (python -m tools.dev.econ_coverage). The total that neither runs may only "
                             "fall; --check enforces it.",
            "python": PYTHON, "total": total, "modules": mods}


def compare(old: dict, new: dict) -> list[str]:
    """What fell: the total that neither source runs, or one module's unrun lines when its code size is unchanged."""
    problems = []
    if new["total"]["unrun"] > old["total"]["unrun"]:
        problems.append(f"lines neither source runs: {old['total']['unrun']} -> {new['total']['unrun']}")
    for path, m in new["modules"].items():
        o = old["modules"].get(path)
        if o and o["executable"] == m["executable"] and m["unrun"] > o["unrun"]:
            problems.append(f"{path}: unrun lines {o['unrun']} -> {m['unrun']}")
    return problems


def _ranges(lines: list[int]) -> str:
    out, start, prev = [], None, None
    for n in [*lines, None]:
        if start is not None and (n is None or n != prev + 1):
            out.append(str(start) if start == prev else f"{start}-{prev}")
            start = None
        if n is not None and start is None:
            start = n
        prev = n
    return ", ".join(out)


def gaps(path: str) -> str:
    """The last measurement's unrun lines in one module, grouped by top-level function or class."""
    if not CACHE.exists():
        raise SystemExit(f"no measurement in {CACHE}; run --write or --check first")
    data = json.loads(CACHE.read_text())
    ex = executable(path)
    run = set().union(*(set(data[s].get(path, ())) for s in SOURCES))
    unrun = ex - run
    tree = ast.parse((ROOT / path).read_text(encoding="utf-8"))
    rows, inside = [], set()
    for node in tree.body:
        if isinstance(node, ast.FunctionDef | ast.AsyncFunctionDef | ast.ClassDef):
            span = set(range(node.lineno, node.end_lineno + 1))
            inside |= span
            miss = sorted(unrun & span)
            if miss:
                rows.append((len(miss), len(ex & span), node.name, miss))
    rest = sorted(unrun - inside)
    out = [f"{path}: {len(unrun)} of {len(ex)} executable lines unrun"]
    for n, total, name, miss in sorted(rows, key=lambda r: -r[0]):
        out.append(f"  {n:4d} of {total:4d}  {name}: {_ranges(miss)}")
    if rest:
        out.append(f"  {len(rest):4d} at module level: {_ranges(rest)}")
    return "\n".join(out)


def _table(rec: dict, sources=SOURCES, top: int = 15) -> str:
    """The modules with the most unrun lines, then the total, with a share column per measured source."""
    def row(label: str, m: dict) -> str:
        ex = m["executable"] or 1
        return f"{label:58s} {m['executable']:6d} " + " ".join(f"{100 * m[s] / ex:6.0f}%" for s in sources) + \
            f" {m['unrun']:6d}"
    out = [f"{'module':58s} {'exec':>6s} " + " ".join(f"{s:>7s}" for s in sources) + f" {'unrun':>6s}"]
    out += [row(path, m) for path, m in sorted(rec["modules"].items(), key=lambda kv: -kv[1]["unrun"])[:top]]
    out.append(row(f"econ/ total ({len(rec['modules'])} modules)", rec["total"]))
    return "\n".join(out)


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    mode = ap.add_mutually_exclusive_group(required=True)
    mode.add_argument("--golden-only", action="store_true")
    mode.add_argument("--write", action="store_true")
    mode.add_argument("--check", action="store_true")
    mode.add_argument("--gaps", metavar="MODULE")
    mode.add_argument("--measure", nargs=2, metavar=("SOURCE", "OUT"), help=argparse.SUPPRESS)
    ap.add_argument("--allow-rise", action="store_true", help="with --write: record even if unrun lines rose")
    args = ap.parse_args(argv)

    if args.measure:
        return _measure(args.measure[0], Path(args.measure[1]))
    if args.gaps:
        print(gaps(args.gaps))
        return 0
    old = json.loads(RECORD.read_text()) if RECORD.exists() else None
    if args.check and old and old.get("python") != PYTHON:
        raise SystemExit(f"the record was counted under Python {old.get('python')}; this is {PYTHON}, whose line "
                         "counts differ. Measure the base again under this version (--write on the base commit).")
    lines = measure(("golden",) if args.golden_only else SOURCES)
    rec = summarize(lines)
    if args.golden_only:
        print(_table(rec, ("golden",)))
        return 0
    CACHE.parent.mkdir(parents=True, exist_ok=True)
    CACHE.write_text(json.dumps(lines))
    print(_table(rec))
    if args.write:
        rose = compare(old, rec) if old and old.get("python") == PYTHON else []
        for p in rose:
            print("ROSE:", p)
        if rose and not args.allow_rise:
            print("not written: unrun lines rose (add tests, or --allow-rise to record the rise deliberately)")
            return 1
        RECORD.write_text(json.dumps(rec, indent=1, sort_keys=False) + "\n")
        print(f"wrote {RECORD.relative_to(ROOT)}")
        return 0
    problems = compare(old, rec)
    for p in problems:
        print("FELL:", p)
    print("coverage held" if not problems else f"{len(problems)} drop(s)")
    return 1 if problems else 0


if __name__ == "__main__":
    raise SystemExit(main())
