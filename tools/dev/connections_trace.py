# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The run-time half of the connection map: which stage changes, in place, a value an earlier stage made.

Layer: outside the product (developer tooling). Runs the CI command on the synthetic test genome
(`data/test_genome.txt`, `--no-ai`; not a real person) in this process, with every pipeline stage and every
main-report step wrapped: before and after each one, every value in its context is fingerprinted. A value that is
the same object afterwards but has a different fingerprint was changed in place, a connection the code's imports and
`Reads:`/`Writes:` lines do not show. Nothing in the product is changed; the outputs of the traced run must match the
golden record (`--keep DIR`, then `python -m tools.dev.golden normalize DIR OUT` and diff).

The record is `validation/connections_trace.json`, which `tools/dev/connections.py` reads into `CONNECTIONS.md`. It
covers only the code paths this run takes: no VCF, BAM or local-model paths.

    python -m tools.dev.connections_trace                print what the traced run changed in place
    python -m tools.dev.connections_trace --write        rewrite the record
    python -m tools.dev.connections_trace --check        exit 1 if a fresh trace differs from the record
    python -m tools.dev.connections_trace --keep DIR     also keep the traced run's output files in DIR
"""
from __future__ import annotations

import argparse
import collections
import dataclasses
import datetime
import decimal
import enum
import fractions
import functools
import hashlib
import inspect
import json
import sys
import tempfile
import types
import uuid
from pathlib import Path, PurePath
from unittest import mock

ROOT = Path(__file__).resolve().parents[2]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

RECORD = ROOT / "validation" / "connections_trace.json"
GENOME = "data/test_genome.txt"


def fingerprint(value, text=None) -> str:
    """A hash of everything reachable from `value`: containers (a dict in its insertion order, the order a reader
    iterates in), tables, arrays, numpy scalars, dates, decimals and the like by value, and object attributes
    (`__dict__` or `__slots__`). Functions, classes and modules count by name; a callable object also by its state, and
    a `functools.partial` by what it binds; a mock by its name. `text`, when given, rewrites every string and path
    before it is hashed, so a record can leave out what differs between machines (a checkout's place, a temporary
    folder)."""
    h = hashlib.sha256()
    _feed(value, h, set(), text or _same)
    return h.hexdigest()


def _same(s: str) -> str:
    return s


_BY_REPR = (bool, int, float, complex, bytes, enum.Enum, decimal.Decimal, fractions.Fraction, datetime.date,
            datetime.time, datetime.timedelta, uuid.UUID)       # a datetime is a date


def _feed(v, h, path: set[int], text) -> None:
    h.update(type(v).__qualname__.encode())
    if v is None or isinstance(v, _BY_REPR):
        h.update(repr(v).encode())
        return
    if isinstance(v, str | PurePath):
        h.update(repr(text(str(v))).encode())
        return
    if id(v) in path:                                   # a cycle: the object is already being hashed above
        h.update(b"<cycle>")
        return
    path.add(id(v))
    try:
        _feed_container(v, h, path, text)
    finally:
        path.discard(id(v))


def _feed_container(v, h, path: set[int], text) -> None:
    import numpy as np
    import pandas as pd
    if isinstance(v, dict | types.MappingProxyType):
        for k, x in v.items():
            _feed(k, h, path, text)
            _feed(x, h, path, text)
    elif isinstance(v, list | tuple | collections.deque | range):
        for x in v:
            _feed(x, h, path, text)
    elif isinstance(v, set | frozenset):                # no order of its own: sorted by each element's hash
        for x in sorted(fingerprint(x, text) for x in v):
            h.update(x.encode())
    elif isinstance(v, bytearray | memoryview):
        h.update(bytes(v))
    elif isinstance(v, np.generic):                     # numpy scalars: an int64 or bool_ is not a Python int
        h.update(repr((str(v.dtype), v.item())).encode())
    elif isinstance(v, pd.DataFrame | pd.Series):
        h.update(repr((v.shape, list(getattr(v, "columns", [])), str(getattr(v, "dtypes", "")))).encode())
        try:
            h.update(pd.util.hash_pandas_object(v, index=True).values.tobytes())
        except TypeError:                               # unhashable cells (lists, dicts)
            h.update(v.to_csv().encode())
    elif isinstance(v, np.ndarray):
        h.update(repr((v.shape, str(v.dtype))).encode())
        h.update(v.tobytes() if v.dtype != object else repr(v.tolist()).encode())
    elif dataclasses.is_dataclass(v) and not isinstance(v, type):
        for f in dataclasses.fields(v):
            _feed(f.name, h, path, text)
            _feed(getattr(v, f.name, None), h, path, text)
    elif isinstance(v, functools.partial):
        for x in (v.func, v.args, v.keywords):
            _feed(x, h, path, text)
    elif isinstance(v, mock.NonCallableMock):           # a test double: its name, not its call records
        h.update(repr(v._mock_name or "").encode())
    elif isinstance(v, type | types.ModuleType) or inspect.isroutine(v):    # classes, functions, modules: by name
        h.update(repr(getattr(v, "__qualname__", getattr(v, "__name__", type(v).__name__))).encode())
    elif isinstance(v, BaseException):
        _feed(v.args, h, path, text)
    else:
        state = dict(vars(v)) if hasattr(v, "__dict__") else {}
        for cls in type(v).__mro__:
            for name in getattr(cls, "__slots__", ()):
                if isinstance(name, str) and name not in ("__dict__", "__weakref__") and hasattr(v, name):
                    state.setdefault(name, getattr(v, name))
        if state or hasattr(v, "__dict__"):
            _feed(state, h, path, text)
        else:                                           # iterators, handles and the like: never consumed
            h.update(type(v).__name__.encode())


def _snapshot(namespace: dict) -> tuple[dict, dict[str, str]]:
    """The objects themselves (held, so none is freed and its id reused while the stage runs) and their fingerprints."""
    objects = dict(namespace)
    return objects, {name: fingerprint(value) for name, value in objects.items()}


def _changed_in_place(before: tuple[dict, dict], after: tuple[dict, dict]) -> list[str]:
    (obj0, fp0), (obj1, fp1) = before, after
    return sorted(n for n in obj0.keys() & obj1.keys() if obj1[n] is obj0[n] and fp1[n] != fp0[n])


def run_wrapped(argv: list[str], wrap_stage, wrap_step=None, keep: Path | None = None) -> None:
    """Run the program in this process (`analyze.main(argv + ["--output", .../report.html])`) with each pipeline stage
    replaced by `wrap_stage(number, stage)` and each main-report step by `wrap_step(step)`, then restore them. The
    outputs go to a temporary folder that is deleted afterwards, or to `keep`."""
    import analyze
    import pipeline
    from report import assemble

    saved_stages, saved_steps = pipeline._STAGES, assemble._BUILD_STEPS
    pipeline._STAGES = tuple(wrap_stage(k, s) for k, s in enumerate(saved_stages, 1))
    if wrap_step is not None:
        assemble._BUILD_STEPS = tuple(wrap_step(s) for s in saved_steps)
    try:
        with tempfile.TemporaryDirectory() as tmp:
            out = keep or Path(tmp)
            out.mkdir(parents=True, exist_ok=True)
            try:
                analyze.main([*argv, "--output", str(out / "report.html")])
            except SystemExit as stop:
                if stop.code not in (None, 0):
                    raise SystemExit(f"the run of {argv[0]} failed (exit {stop.code})") from None
    finally:
        pipeline._STAGES, assemble._BUILD_STEPS = saved_stages, saved_steps


def trace(keep: Path | None = None) -> dict:
    """Run the synthetic genome with every stage and report step wrapped; return what each changed in place."""
    import pipeline
    from report import assemble

    stage_names = {k: s.__module__ for k, s in enumerate(pipeline._STAGES, 1)}
    step_names = [s.__name__ for s in assemble._BUILD_STEPS]
    by_stage: dict[str, list[int]] = {}
    by_step: dict[str, list[str]] = {}
    final: dict[str, object] = {}

    def wrap_stage(k, stage):
        def run(ctx):
            before = _snapshot(vars(ctx))
            code = stage(ctx)
            after = _snapshot(vars(ctx))
            for name in _changed_in_place(before, after):
                by_stage.setdefault(name, []).append(k)
            final.clear()
            final.update(vars(ctx))
            return code
        return run

    def wrap_step(step):
        def run(ctx):
            before = _snapshot(vars(ctx))
            out = step(ctx)
            after = _snapshot(vars(ctx))
            for name in _changed_in_place(before, after):
                by_step.setdefault(name, []).append(step.__name__)
            return out
        return run

    run_wrapped([GENOME, "--no-ai"], wrap_stage, wrap_step, keep)

    changed = {name: {"stages": [{"stage": k, "module": stage_names[k]} for k in ks],
                      "report_steps": by_step.get(name, [])}
               for name, ks in sorted(by_stage.items()) if name != "args"}
    return {"_what_this_is": "Generated by `python -m tools.dev.connections_trace --write`: the values a stage (and "
                             "a main-report step) changed in place during the synthetic run. Do not edit by hand.",
            "run": f"{GENOME} --no-ai",
            "changed_in_place": changed,
            "args_changed_by_stages": by_stage.get("args", []),
            "report_steps": step_names,
            "not_made_in_this_run": sorted(n for n, v in final.items() if v is None)}


def _json(data: dict) -> str:
    return json.dumps(data, indent=1, sort_keys=True) + "\n"


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--write", action="store_true")
    ap.add_argument("--check", action="store_true")
    ap.add_argument("--keep", type=Path)
    args = ap.parse_args(argv)
    import os
    os.chdir(ROOT)                                      # the CI command's relative genome path
    data = trace(args.keep.resolve() if args.keep else None)
    if args.write:
        RECORD.write_text(_json(data), encoding="utf-8")
        n = len(data["changed_in_place"])
        print(f"wrote {RECORD.relative_to(ROOT)} ({n} value{'' if n == 1 else 's'} changed in place)")
        return 0
    if args.check:
        recorded = RECORD.read_text(encoding="utf-8") if RECORD.exists() else ""
        print("fresh" if recorded == _json(data) else "stale: rerun with --write and review the diff")
        return 0 if recorded == _json(data) else 1
    for name, row in data["changed_in_place"].items():
        stages = ", ".join(f"{s['stage']} ({s['module'].rsplit('.', 1)[-1]})" for s in row["stages"])
        steps = f"; report steps {', '.join(row['report_steps'])}" if row["report_steps"] else ""
        print(f"{name}: changed in place by stage {stages}{steps}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
