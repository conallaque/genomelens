# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Fingerprints of what the biggest economics functions return in every test that calls them, to compare across a change.

Layer: outside the product (developer tooling). The golden run compares whole outputs exactly, but only for one
synthetic genome; the test suite runs far more of the economics code but checks only what each test asserts. This
closes the gap for the functions a split would move: during a suite run, every call to a target function is
fingerprinted, its result together with its arguments after the call (an in-place change to an input is a result
too), and the calls are kept per test and target, in order. Recording uses Python's `sys.monitoring` (Python 3.12
and later) on the target functions' code objects, so it sees every call however the function was imported, and
changes nothing in the program. Fingerprints use `tools.dev.connections_trace.fingerprint`, with the checkout's
place, temporary folders and memory addresses blanked so a record does not depend on them. A target called inside
another target's call is covered by the outer call and is not recorded on its own. Calls made by a program a test
starts in another process are not seen.

Records are machine-specific (they depend on the installed reference data), so they live outside the repository, by
default in `~/.cache/genomelens/result_fingerprints/<commit>.json`. Each names the code it was made from and its
environment (Python version, `GENOMELENS_*` settings); the recording and every rerun use the same hash seed. The
method for a change, such as moving code:

    python -m tools.dev.result_fingerprints record                  at the base: the full suite (a normal run's time)
    python -m tools.dev.result_fingerprints stabilize BASE.json     at the base again: rerun; mark what differs unstable
    python -m tools.dev.result_fingerprints check BASE.json         after the change: rerun BASE's files and compare
    python -m tools.dev.result_fingerprints compare OLD.json NEW.json

Every function the change will move must be a target when the base is recorded. A function that moves keeps its
label: pass its new place as `--target LABEL=module:qualname` to `check`.
"""
from __future__ import annotations

import argparse
import hashlib
import inspect
import json
import os
import re
import subprocess
import sys
import tempfile
import threading
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

CACHE = Path.home() / ".cache" / "genomelens" / "result_fingerprints"
PARITY = "tests/unit/test_real_data_html_json_parity.py"
PYTEST_ARGS = ["-q", "-p", "no:cacheprovider", f"--ignore={PARITY}"]
HASH_SEED = "0"
MAX_UNSTABLE = (10, 0.05)      # stabilize refuses to mark more than max(10, 5% of the pairs) unstable without --force

#: label -> "module:qualname". The five functions over 300 lines that fix 4 (the giant-file split) would cut up.
TARGETS = {
    "modeled_total._build": "econ.totals.modeled_total:_build",
    "health_economics.analyze_health_economics": "econ.totals.health_economics:analyze_health_economics",
    "health_economics.analyze_personal_economics": "econ.totals.health_economics:analyze_personal_economics",
    "value_of_information.analyze_value_of_information":
        "econ.voi.value_of_information:analyze_value_of_information",
    "value_of_information._collect": "econ.voi.value_of_information:_collect",
}

_TEMP_ROOTS = sorted({tempfile.gettempdir(), os.path.realpath(tempfile.gettempdir())}, key=len, reverse=True)
_UNDER_TEMP = re.compile(r"<tmp>/[^/\s'\"]+")
_PYTEST_RUN = re.compile(r"pytest-\d+")
_ADDRESS = re.compile(r"0x[0-9a-fA-F]{6,}")


def normalize(text: str) -> str:
    """A string as a record keeps it: the checkout's place, temporary folders and memory addresses blanked."""
    text = text.replace(str(ROOT), "<root>")
    for root in _TEMP_ROOTS:
        text = text.replace(root, "<tmp>")
    text = _UNDER_TEMP.sub("<tmp>/<dir>", text)
    return _ADDRESS.sub("0x?", _PYTEST_RUN.sub("pytest-N", text))


def resolve(spec: str):
    """The function object a "module:qualname" target names; an ordinary function, not a generator or coroutine."""
    import importlib
    module, _, qualname = spec.partition(":")
    obj = importlib.import_module(module)
    for part in qualname.split("."):
        obj = getattr(obj, part)
    obj = inspect.unwrap(obj)
    if inspect.isgeneratorfunction(obj) or inspect.iscoroutinefunction(obj) or inspect.isasyncgenfunction(obj):
        raise SystemExit(f"{spec}: a generator or coroutine cannot be a target (it returns before it finishes)")
    return obj


def _arg_names(code) -> tuple[str, ...]:
    n = code.co_argcount + code.co_kwonlyargcount
    n += bool(code.co_flags & inspect.CO_VARARGS) + bool(code.co_flags & inspect.CO_VARKEYWORDS)
    return code.co_varnames[:n]


def _current_test() -> str:
    """The running test's node id (pytest sets it), or "<collection>" for calls made while tests are collected."""
    return os.environ.get("PYTEST_CURRENT_TEST", "").rsplit(" (", 1)[0] or "<collection>"


class Recorder:
    """Records the calls to the target code objects, per test and target: `{"<test>::<label>": {"count", "digest",
    "first"}}`. `digest` hashes every call's fingerprint in order; `first` keeps the first FIRST of them, to say which
    call changed. A target called while another target is running is covered by the outer call and is not recorded
    on its own: the probabilistic analysis calls `_collect` once per draw, more than a million times in a suite run.

    As a pytest plugin it starts once collection has finished, so the modules are imported in the same order as in a
    normal run (resolving a target imports its module), and stops when pytest ends. It must never change what a test
    sees: the running calls are kept per thread, and a callback that fails records the failure instead of raising it
    into the code being tested."""

    FIRST = 20

    def __init__(self, targets: dict[str, str]):
        from tools.dev.connections_trace import fingerprint
        self._fingerprint = fingerprint
        self.targets = targets
        self.labels: dict[object, str] = {}
        self.calls: dict[str, dict] = {}
        self.files: list[str] = []                                 # test files, in the order they first called
        self._open: dict[int, list[tuple[str | None, dict | None]]] = {}   # per thread: one entry per running call
        self.tool = None

    def pytest_collection_finish(self, session):
        self.labels = {resolve(spec).__code__: label for label, spec in self.targets.items()}
        self.enable()

    def pytest_unconfigure(self, config):
        self.disable()

    def start(self, code, offset):
        stack = self._open.setdefault(threading.get_ident(), [])
        if stack:                                         # inside another target call: covered by that call
            stack.append((None, None))
            return
        try:
            frame = sys._getframe(1)                      # the target function's own frame
            args = {a: frame.f_locals.get(a) for a in _arg_names(code)}
        except Exception:                                 # never raise into the tested code
            args = None
        stack.append((f"{_current_test()}::{self.labels[code]}", args))

    def finish(self, code, offset, value):
        stack = self._open.get(threading.get_ident())
        if not stack:
            return
        key, args = stack.pop()
        if key is None:
            return
        try:
            fp = self._fingerprint((value, args), normalize) if args is not None else "arguments unreadable"
        except Exception as exc:                          # never raise into the tested code
            fp = f"fingerprint-error {type(exc).__qualname__}"
        self._add(key, fp)

    def unwind(self, code, offset, exc):
        stack = self._open.get(threading.get_ident())
        if code in self.labels and stack:
            key, _ = stack.pop()
            if key is not None:
                try:
                    message = normalize(str(exc))[:300]
                except Exception:                         # never raise into the tested code
                    message = "<unprintable>"
                self._add(key, f"raised {type(exc).__qualname__}: {message}")

    def _add(self, key: str, fp: str) -> None:
        test_file = key.split("::", 1)[0]
        if test_file not in self.files:
            self.files.append(test_file)
        entry = self.calls.setdefault(key, {"count": 0, "digest": hashlib.sha256(), "first": []})
        entry["count"] += 1
        entry["digest"].update(fp.encode())
        if len(entry["first"]) < self.FIRST:
            entry["first"].append(fp)

    def record(self) -> dict[str, dict]:
        return {k: {"count": v["count"], "digest": v["digest"].hexdigest(), "first": v["first"]}
                for k, v in sorted(self.calls.items())}

    def enable(self):
        mon = sys.monitoring
        # The first free tool id from the profiler's up: a test of this recorder can run while a recording run is on.
        self.tool = next(i for i in (mon.PROFILER_ID, 3, 4) if mon.get_tool(i) is None)
        mon.use_tool_id(self.tool, "result_fingerprints")
        mon.register_callback(self.tool, mon.events.PY_START, self.start)
        mon.register_callback(self.tool, mon.events.PY_RETURN, self.finish)
        mon.register_callback(self.tool, mon.events.PY_UNWIND, self.unwind)
        for code in self.labels:
            mon.set_local_events(self.tool, code, mon.events.PY_START | mon.events.PY_RETURN)
        mon.set_events(self.tool, mon.events.PY_UNWIND)    # unwinding cannot be set per function

    def disable(self):
        if self.tool is None:
            return
        mon = sys.monitoring
        mon.set_events(self.tool, 0)
        for code in self.labels:
            mon.set_local_events(self.tool, code, 0)
        mon.free_tool_id(self.tool)
        self.tool = None


def code_state() -> str:
    """A hash of the code a record was made from: the commit, the tracked changes, and the new files' contents."""
    def git(*args) -> bytes:
        return subprocess.run(["git", *args], cwd=ROOT, capture_output=True, check=True).stdout
    h = hashlib.sha256(git("rev-parse", "HEAD") + git("diff", "HEAD", "--binary"))
    for path in sorted(git("ls-files", "-o", "--exclude-standard").decode().split()):
        h.update(path.encode() + hashlib.sha256((ROOT / path).read_bytes()).digest())
    return h.hexdigest()


def environment() -> dict:
    return {"python": "{}.{}".format(*sys.version_info[:2]),
            "genomelens_settings": {k: v for k, v in sorted(os.environ.items()) if k.startswith("GENOMELENS_")}}


def _child(out: Path, targets: dict[str, str], pytest_args: list[str]) -> int:
    """Run pytest in this process with the recorder as a plugin; write the record."""
    import pytest
    os.chdir(ROOT)
    state, env = code_state(), environment()              # before the tests run: a test may set either
    rec = Recorder(targets)
    code = int(pytest.main(pytest_args, plugins=[rec]))
    calls = rec.record()
    tests = sorted({key.rsplit("::", 1)[0] for key in calls})
    files = [f for f in rec.files if not f.startswith("<")]
    out.write_text(json.dumps({"targets": targets, "pytest_exit": code, "code_state": state, "environment": env,
                               "files": files, "tests": tests, "unstable": [], "calls": calls}, indent=0))
    return code


def run(targets: dict[str, str], pytest_args: list[str], out: Path) -> dict:
    """Record in a fresh interpreter with the fixed hash seed, so the run starts from the same state each time."""
    out.parent.mkdir(parents=True, exist_ok=True)
    out.unlink(missing_ok=True)                           # never read back an older record as this run's
    env = {**os.environ, "PYTHONHASHSEED": HASH_SEED}
    with tempfile.TemporaryDirectory(prefix="genomelens-fingerprints-") as tmp:
        spec, log = Path(tmp) / "spec.json", Path(tmp) / "pytest.log"
        spec.write_text(json.dumps({"targets": targets, "pytest_args": pytest_args}))
        with open(log, "w") as stream:
            subprocess.run([sys.executable, "-m", "tools.dev.result_fingerprints", "_child", str(spec), str(out)],
                           cwd=ROOT, env=env, stdout=stream, stderr=subprocess.STDOUT)
        if not out.exists():
            raise SystemExit("the recording run wrote nothing:\n" + log.read_text(errors="replace")[-3000:])
        rec = json.loads(out.read_text())
        summary = [line for line in log.read_text(errors="replace").splitlines() if " passed" in line or " failed" in line]
        rec["pytest_summary"] = summary[-1] if summary else ""
    out.write_text(json.dumps(rec, indent=0))
    return rec


def compare(old: dict, new: dict) -> dict[str, list[str]]:
    """Test-and-target pairs missing from `new`, new in `new`, and changed (a different number of calls, or any call
    with a different result), ignoring the pairs `old` marks unstable."""
    skip = set(old.get("unstable", ()))
    a = {k: v for k, v in old["calls"].items() if k not in skip}
    b = {k: v for k, v in new["calls"].items() if k not in skip}
    changed = [k for k in sorted(a.keys() & b.keys()) if (a[k]["count"], a[k]["digest"]) != (b[k]["count"], b[k]["digest"])]
    return {"missing": sorted(a.keys() - b.keys()), "new": sorted(b.keys() - a.keys()), "changed": changed}


def _where(old: dict, new: dict, key: str) -> str:
    x, y = old["calls"][key], new["calls"][key]
    first = next((i for i, (p, q) in enumerate(zip(x["first"], y["first"], strict=False)) if p != q), None)
    if first is not None:
        return f"call {first + 1} differs"
    if x["count"] != y["count"]:
        return f"{x['count']} calls before, {y['count']} after"
    return f"a call after the first {len(x['first'])} differs"


def _report(old: dict, new: dict, diff: dict[str, list[str]], limit: int = 20) -> str:
    out = []
    for kind, keys in diff.items():
        out.append(f"{kind}: {len(keys)}")
        out += [f"   {k}" + (f"  ({_where(old, new, k)})" if kind == "changed" else "") for k in keys[:limit]]
        if len(keys) > limit:
            out.append(f"   ... and {len(keys) - limit} more")
    return "\n".join(out)


def _default_out() -> Path:
    head = subprocess.run(["git", "rev-parse", "--short=8", "HEAD"], cwd=ROOT, capture_output=True, text=True).stdout
    dirty = subprocess.run(["git", "status", "--porcelain", "--untracked-files=no"], cwd=ROOT, capture_output=True,
                           text=True).stdout.strip()
    return CACHE / f"{head.strip()}{'-dirty' if dirty else ''}.json"


def _targets(extra: list[str]) -> dict[str, str]:
    out = dict(TARGETS)
    for item in extra:
        label, _, spec = item.partition("=")
        if not spec or ":" not in spec:
            raise SystemExit(f"--target wants LABEL=module:qualname, not {item!r}")
        out[label] = spec
    return out


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    sub = ap.add_subparsers(dest="cmd", required=True)
    r = sub.add_parser("record")
    r.add_argument("--out", type=Path)
    r.add_argument("--target", action="append", default=[])
    r.add_argument("pytest_args", nargs="*", help="instead of the full suite (after --)")
    s = sub.add_parser("stabilize")
    s.add_argument("base", type=Path)
    s.add_argument("--force", action="store_true", help="mark more than the usual handful unstable")
    c = sub.add_parser("check")
    c.add_argument("base", type=Path)
    c.add_argument("--target", action="append", default=[])
    m = sub.add_parser("compare")
    m.add_argument("old", type=Path)
    m.add_argument("new", type=Path)
    k = sub.add_parser("_child")
    k.add_argument("spec", type=Path)
    k.add_argument("out", type=Path)
    args = ap.parse_args(argv)

    if args.cmd == "_child":
        spec = json.loads(args.spec.read_text())
        return _child(args.out, spec["targets"], spec["pytest_args"])
    if args.cmd == "compare":
        old, new = json.loads(args.old.read_text()), json.loads(args.new.read_text())
        diff = compare(old, new)
        print(_report(old, new, diff))
        return 1 if any(diff.values()) else 0
    if args.cmd == "record":
        out = args.out or _default_out()
        rec = run(_targets(args.target), args.pytest_args or PYTEST_ARGS, out)
        print(f"{len(rec['calls'])} test-and-target pairs in {len(rec['tests'])} tests ({rec['pytest_summary']}); "
              f"wrote {out}")
        return 0 if rec["pytest_exit"] == 0 else 1

    base = json.loads(args.base.read_text())
    if base.get("environment") != environment():
        raise SystemExit(f"{args.base} was recorded under {base.get('environment')}; this is {environment()}")
    if args.cmd == "stabilize" and base.get("code_state") != code_state():
        raise SystemExit("stabilize compares two runs of the SAME code: this tree differs from the one recorded")
    # Whole test files, in the order they first called a target: inside each file the tests then run in their
    # original order, so a module-scoped fixture's calls are credited to the same test as in the recorded run.
    files = base.get("files") or sorted({t.split("::", 1)[0] for t in base["tests"] if not t.startswith("<")})
    targets = base["targets"] if args.cmd == "stabilize" else {**base["targets"], **_targets(args.target)}
    with tempfile.TemporaryDirectory(prefix="genomelens-fingerprints-") as tmp:
        new = run(targets, ["-q", "-p", "no:cacheprovider", *files], Path(tmp) / "rerun.json")
    if new["pytest_exit"] != 0:
        print(f"the rerun failed ({new['pytest_summary'] or 'exit ' + str(new['pytest_exit'])}); nothing compared")
        return 1
    diff = compare(base, new)
    if args.cmd == "stabilize":
        flaky = set(diff["changed"]) | set(diff["missing"]) | set(diff["new"])
        limit = max(MAX_UNSTABLE[0], int(MAX_UNSTABLE[1] * len(base["calls"])))
        print(f"rerunning the recorded files on the same code: {len(diff['changed'])} changed, "
              f"{len(diff['missing'])} missing, {len(diff['new'])} new. {new['pytest_summary']}")
        if len(flaky) > limit and not args.force:
            print(_report(base, new, diff))
            print(f"{len(flaky)} pairs would be marked unstable, more than {limit}: look at why first (--force to accept)")
            return 1
        base["unstable"] = sorted(set(base.get("unstable", ())) | flaky)
        args.base.write_text(json.dumps(base, indent=0))
        print(f"marked {len(flaky)} unstable ({len(base['unstable'])} in all, of {len(base['calls'])} pairs)")
        return 0
    skipped = len(set(base.get("unstable", ())) & set(base["calls"]))
    compared = len(set(base["calls"]) - set(base.get("unstable", ())))
    print(_report(base, new, diff))
    print(f"compared {compared} test-and-target pairs ({skipped} skipped as unstable); rerun: {new['pytest_summary']}")
    return 1 if any(diff.values()) else 0


if __name__ == "__main__":
    raise SystemExit(main())
