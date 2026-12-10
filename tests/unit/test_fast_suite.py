# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The parallel runner's comparison and merge (C13, 2026-11-23): `tools/dev/fast_suite.py`.

"The parallel run gave the same answer as the serial one" is only worth saying if it can be checked, so the check is pinned
here on synthetic JUnit reports: the same tests with the same outcomes are identical whatever their order, timing or worker,
and a test that is missing, extra, or in another state (passed, failed, error, skipped) is reported by name. The merge keeps
every case once with correct counts, the tier and `serial` marker expressions are the ones documented, and the workers are limited
to one math-library thread each. The suite itself is never run here.
"""
from __future__ import annotations

import xml.etree.ElementTree as ET
from pathlib import Path
from types import SimpleNamespace

import pytest

from tools.dev import fast_suite as fs


def _report(path: Path, cases: list[tuple[str, str, str, float]]) -> Path:
    """A JUnit file: (classname, name, outcome, seconds); outcome is passed, failed, error, skipped or setup-error."""
    suite = ET.Element("testsuite", name="pytest")
    for classname, name, outcome, seconds in cases:
        tc = ET.SubElement(suite, "testcase", classname=classname, name=name, time=str(seconds))
        if outcome == "failed":
            ET.SubElement(tc, "failure", message="assert 1 == 2")
        elif outcome == "error":
            ET.SubElement(tc, "error", message="failed on setup")
        elif outcome == "skipped":
            ET.SubElement(tc, "skipped", message="needs reference data")
    root = ET.Element("testsuites")
    root.append(suite)
    ET.ElementTree(root).write(path, encoding="utf-8", xml_declaration=True)
    return path


CASES = [("tests.unit.test_a", "test_one", "passed", 0.1), ("tests.unit.test_a", "test_two[x]", "failed", 0.2),
         ("tests.unit.test_b", "test_three", "skipped", 0.0), ("tests.structure.test_c", "test_four", "error", 1.5)]


def test_the_same_tests_with_the_same_outcomes_are_identical_whatever_their_order_and_timing(tmp_path):
    serial = _report(tmp_path / "serial.xml", CASES)
    shuffled = [(c, n, o, t * 7) for c, n, o, t in reversed(CASES)]
    parallel = _report(tmp_path / "parallel.xml", shuffled)
    assert fs.compare(serial, parallel) == []
    assert fs.outcomes(serial) == {"tests.unit.test_a::test_one": "passed", "tests.unit.test_a::test_two[x]": "failed",
                                   "tests.unit.test_b::test_three": "skipped", "tests.structure.test_c::test_four": "error"}


def test_a_missing_extra_or_changed_test_is_named(tmp_path):
    serial = _report(tmp_path / "serial.xml", CASES)
    changed = [c if c[1] != "test_one" else (c[0], c[1], "failed", c[3]) for c in CASES if c[1] != "test_four"]
    changed.append(("tests.unit.test_new", "test_five", "passed", 0.1))
    changed = [c if c[1] != "test_three" else (c[0], c[1], "passed", c[3]) for c in changed]
    parallel = _report(tmp_path / "parallel.xml", changed)
    assert fs.compare(serial, parallel) == [
        "only in serial.xml: tests.structure.test_c::test_four",
        "only in parallel.xml: tests.unit.test_new::test_five",
        "tests.unit.test_a::test_one: passed in serial.xml, failed in parallel.xml",
        "tests.unit.test_b::test_three: skipped in serial.xml, passed in parallel.xml"]


def test_a_test_that_failed_twice_counts_once_and_its_worst_outcome_wins(tmp_path):
    report = _report(tmp_path / "r.xml", [("tests.unit.t", "test_x", "failed", 0.1), ("tests.unit.t", "test_x", "error", 0.0),
                                          ("tests.unit.t", "test_y", "passed", 0.1), ("tests.unit.t", "test_y", "skipped", 0.0)])
    assert fs.outcomes(report) == {"tests.unit.t::test_x": "error", "tests.unit.t::test_y": "skipped"}


def test_the_merge_keeps_every_case_once_with_its_counts(tmp_path):
    first = _report(tmp_path / "one.xml", CASES[:2])
    second = _report(tmp_path / "two.xml", CASES[2:])
    counts = fs.merge([first, second], tmp_path / "all.xml")
    assert counts == {"tests": 4, "failures": 1, "errors": 1, "skipped": 1}
    assert fs.compare(_report(tmp_path / "whole.xml", CASES), tmp_path / "all.xml") == []
    suite = ET.parse(tmp_path / "all.xml").getroot().find("testsuite")
    assert suite is not None and suite.get("tests") == "4" and float(suite.get("time", "0")) == pytest.approx(1.8)


def test_the_compare_command_exits_zero_when_identical_and_one_with_the_differences(tmp_path, capsys):
    a = _report(tmp_path / "a.xml", CASES)
    b = _report(tmp_path / "b.xml", CASES[:3])
    assert fs.main(["compare", str(a), str(a)]) == 0
    assert "identical: 4 tests" in capsys.readouterr().out
    assert fs.main(["compare", str(a), str(b)]) == 1
    assert "only in a.xml: tests.structure.test_c::test_four" in capsys.readouterr().out


def test_the_runner_says_how_to_get_xdist_when_it_is_missing(monkeypatch, capsys):
    import builtins
    real = builtins.__import__

    def refuse(name, *a, **k):
        if name == "xdist":
            raise ImportError(name)
        return real(name, *a, **k)
    monkeypatch.setattr(builtins, "__import__", refuse)
    assert fs.run(None, Path("junit.xml"), []) == 2
    err = capsys.readouterr().err
    assert "pytest-xdist is not installed" in err and "--system-site-packages" in err


def test_the_default_worker_count_leaves_two_cores_and_never_goes_past_eight(monkeypatch):
    for cpus, expected in ((2, 2), (4, 2), (10, 8), (64, 8), (None, 2)):
        monkeypatch.setattr(fs.os, "cpu_count", lambda c=cpus: c)
        assert fs._workers(None) == expected
    assert fs._workers(5) == 5


def test_each_phase_selects_its_tests_by_the_tier_and_the_serial_marker():
    assert fs._expression("full", serial=False) == "not serial"
    assert fs._expression("full", serial=True) == "serial"
    assert fs._expression("smoke", serial=False) == "smoke and not serial"
    assert fs._expression("core", serial=True) == "core and serial"
    assert set(fs.TIERS) == {"smoke", "core", "full"}


def test_a_worker_gets_one_math_thread_unless_the_environment_already_says_otherwise(monkeypatch):
    for name in fs.THREAD_LIMITS:
        monkeypatch.delenv(name, raising=False)
    monkeypatch.setenv("OMP_NUM_THREADS", "3")
    env = fs._environment()
    assert env["OMP_NUM_THREADS"] == "3"
    assert all(env[name] == "1" for name in fs.THREAD_LIMITS if name != "OMP_NUM_THREADS")


def test_the_runner_refuses_a_marker_expression_of_its_own_because_the_tier_and_serial_split_use_it(monkeypatch, capsys):
    monkeypatch.setitem(__import__("sys").modules, "xdist", object())
    for extra in (["-m", "slow"], ["-mslow"]):
        assert fs.run(None, Path("junit.xml"), extra) == 2
        assert "--tier" in capsys.readouterr().err


def _conftest(request):
    """The suite's own conftest module, as pytest loaded it (re-importing it would run its fixtures' set-up twice)."""
    found = [m for m in request.config.pluginmanager.get_plugins() if str(getattr(m, "__file__", "")).endswith("tests/conftest.py")]
    assert len(found) == 1
    return found[0]


def test_inside_a_worker_the_slowest_files_come_first_and_the_rest_keep_their_order(request, monkeypatch):
    conftest = _conftest(request)
    root = Path(conftest.__file__).resolve().parent
    monkeypatch.setattr(conftest, "_TIERS", {
        "full_only": ["tests/unit/test_slow_a.py", "tests/unit/test_slow_b.py"],
        "measured": {"tests/unit/test_slow_a.py": {"tests": 3, "seconds": 20.0}, "tests/unit/test_slow_b.py": {"tests": 1, "seconds": 90.0}}})
    names = ["test_fast_1", "test_slow_a", "test_fast_2", "test_slow_b", "test_fast_3"]
    items = [SimpleNamespace(fspath=root / "unit" / f"{n}.py", name=n) for n in names]
    conftest._slowest_files_first(SimpleNamespace(workerinput={}), items)
    assert [i.name for i in items] == ["test_slow_b", "test_slow_a", "test_fast_1", "test_fast_2", "test_fast_3"]


def test_outside_a_worker_the_order_is_left_alone(request, monkeypatch):
    conftest = _conftest(request)
    root = Path(conftest.__file__).resolve().parent
    monkeypatch.setattr(conftest, "_TIERS", {"full_only": ["tests/unit/test_slow_a.py"],
                                             "measured": {"tests/unit/test_slow_a.py": {"tests": 1, "seconds": 20.0}}})
    items = [SimpleNamespace(fspath=root / "unit" / f"{n}.py", name=n) for n in ("test_fast", "test_slow_a")]
    conftest._slowest_files_first(SimpleNamespace(), items)
    assert [i.name for i in items] == ["test_fast", "test_slow_a"]


def test_the_serial_phase_runs_only_when_a_test_is_marked_serial(tmp_path, monkeypatch):
    (tmp_path / "tests" / "unit").mkdir(parents=True)
    monkeypatch.setattr(fs, "ROOT", tmp_path)
    (tmp_path / "tests" / "unit" / "test_a.py").write_text("def test_a():\n    \"\"\"Not marked @pytest.mark.serial: only a docstring says so.\"\"\"\n")
    assert fs.has_serial_tests() is False
    (tmp_path / "tests" / "unit" / "test_b.py").write_text("import pytest\n\n@pytest.mark.serial\ndef test_b():\n    pass\n")
    assert fs.has_serial_tests() is True
    (tmp_path / "tests" / "unit" / "test_b.py").write_text("import pytest\n\npytestmark = pytest.mark.serial\n")
    assert fs.has_serial_tests() is True


def test_without_a_serial_test_the_runner_starts_pytest_once(tmp_path, monkeypatch, capsys):
    calls = []

    class Done:
        returncode = 0

    def fake_run(command, **kwargs):
        calls.append(command)
        report = next(c.split("=", 1)[1] for c in command if c.startswith("--junitxml="))
        _report(Path(report), [("tests.unit.test_a", "test_one", "passed", 0.1)])
        return Done()
    monkeypatch.setitem(__import__("sys").modules, "xdist", object())
    monkeypatch.setattr(fs.subprocess, "run", fake_run)
    monkeypatch.setattr(fs, "has_serial_tests", lambda: False)
    assert fs.run(2, tmp_path / "junit.xml", [], "core") == 0
    assert len(calls) == 1 and "core and not serial" in calls[0] and "-n" in calls[0]
    assert fs.outcomes(tmp_path / "junit.xml") == {"tests.unit.test_a::test_one": "passed"}
    assert "fast suite (core): 1 tests" in capsys.readouterr().out
    monkeypatch.setattr(fs, "has_serial_tests", lambda: True)
    calls.clear()
    assert fs.run(2, tmp_path / "junit2.xml", [], "full") == 0
    last_marker = max(i for i, a in enumerate(calls[1]) if a == "-m")      # the first `-m` is python's own (`-m pytest`)
    assert len(calls) == 2 and calls[1][last_marker + 1] == "serial"


def test_the_type_ratchet_keeps_mypys_cache_outside_the_repository(monkeypatch):
    from tools.dev import type_ratchet
    seen = {}

    class Done:
        stdout = ""

    def fake_run(command, **kwargs):
        seen.update(kwargs["env"])
        return Done()
    monkeypatch.setattr(type_ratchet.subprocess, "run", fake_run)
    type_ratchet.errors()
    cache = Path(seen["MYPY_CACHE_DIR"]).resolve()
    assert type_ratchet.ROOT.resolve() not in (cache, *cache.parents)


def _fake_pytest(monkeypatch, tmp_path, phase_codes, cases):
    """`fs.run` with pytest replaced: each call writes a report holding `cases` and exits with the next code of `phase_codes`."""
    codes = iter(phase_codes)

    class Done:
        def __init__(self, returncode):
            self.returncode = returncode

    def fake_run(command, **kwargs):
        report = next(c.split("=", 1)[1] for c in command if c.startswith("--junitxml="))
        _report(Path(report), cases)
        return Done(next(codes))
    monkeypatch.setitem(__import__("sys").modules, "xdist", object())
    monkeypatch.setattr(fs.subprocess, "run", fake_run)
    monkeypatch.setattr(fs, "has_serial_tests", lambda: len(phase_codes) > 1)
    return fs.run(2, tmp_path / "junit.xml", [])


def test_a_failed_test_makes_the_run_exit_1_as_pytest_does_and_passing_tests_exit_0(monkeypatch, tmp_path):
    passed = [("tests.unit.t", "test_a", "passed", 0.1)]
    failed = [("tests.unit.t", "test_a", "passed", 0.1), ("tests.unit.t", "test_b", "failed", 0.1)]
    assert _fake_pytest(monkeypatch, tmp_path, [0], passed) == 0
    assert _fake_pytest(monkeypatch, tmp_path, [1], failed) == 1
    assert _fake_pytest(monkeypatch, tmp_path, [0, 1], failed) == 1               # a failure in the serial phase too
    assert _fake_pytest(monkeypatch, tmp_path, [0, 5], passed) == 0               # nothing to run in the serial phase is not a failure
    assert _fake_pytest(monkeypatch, tmp_path, [0], failed) == 1                  # a failure in the report is a failure whatever the code said


def test_an_interrupted_or_broken_pytest_run_passes_its_own_code_through(monkeypatch, tmp_path):
    passed = [("tests.unit.t", "test_a", "passed", 0.1)]
    assert _fake_pytest(monkeypatch, tmp_path, [2], passed) == 2                  # interrupted
    assert _fake_pytest(monkeypatch, tmp_path, [4], passed) == 4                  # a usage error
    assert _fake_pytest(monkeypatch, tmp_path, [1, 3], passed) == 3


# ── the heaviest tests start on different workers (2026-11-24) ───────────────────────────────────────────────────────

def test_a_workers_share_starts_where_xdists_worksteal_cuts_the_collection():
    assert fs.slice_starts(10, 3) == [0, 3, 6]
    assert fs.slice_starts(100, 8) == [0, 12, 24, 36, 48, 61, 74, 87]                  # the shares grow by one when the rest does not divide
    assert fs.slice_starts(5, 8) == [0, 0, 0, 0, 1, 2, 3, 4]                              # fewer tests than workers: the first workers get none
    assert fs.slice_starts(0, 4) == [0, 0, 0, 0]


def test_the_heavy_tests_head_different_workers_and_every_other_test_keeps_its_place():
    ids = [f"t{i:02d}" for i in range(40)]
    out = fs.heavy_to_slice_heads(ids, ["t05", "t06", "t07"], 4)                         # shares start at 0, 10, 20, 30
    assert [out[0], out[10], out[20]] == ["t05", "t06", "t07"]
    assert [i for i in out if i not in ("t05", "t06", "t07")] == [i for i in ids if i not in ("t05", "t06", "t07")]
    assert sorted(out) == sorted(ids)
    # past the last worker the next round goes second in each share
    out = fs.heavy_to_slice_heads(ids, ["t01", "t02", "t03", "t04", "t05", "t06"], 4)
    assert [out[0], out[10], out[20], out[30], out[1], out[11]] == ["t01", "t02", "t03", "t04", "t05", "t06"]
    assert sorted(out) == sorted(ids)


def test_a_name_that_is_not_there_one_worker_or_no_heavy_tests_change_nothing_and_a_name_listed_twice_counts_once():
    ids = [f"t{i}" for i in range(12)]
    assert fs.heavy_to_slice_heads(ids, ["gone", "also gone"], 3) == ids
    assert fs.heavy_to_slice_heads(ids, ["t5"], 1) == ids and fs.heavy_to_slice_heads(ids, [], 3) == ids
    twice = fs.heavy_to_slice_heads(ids, ["t9", "t9", "t8"], 3)
    assert twice[0] == "t9" and twice[4] == "t8" and sorted(twice) == sorted(ids)


def test_the_order_is_always_a_permutation_and_the_same_every_time_even_when_there_are_more_heavy_tests_than_room():
    for n, w, h in ((3, 8, 3), (5, 3, 5), (40, 4, 40), (101, 7, 13), (2, 2, 1)):
        ids = [f"t{i}" for i in range(n)]
        heavy = [f"t{i}" for i in range(h)][::-1]
        first = fs.heavy_to_slice_heads(ids, heavy, w)
        assert sorted(first) == sorted(ids) and first == fs.heavy_to_slice_heads(ids, heavy, w), (n, w, h)


def test_a_junit_class_name_becomes_the_pytest_node_id_with_or_without_tests_and_for_a_test_in_a_class(tmp_path):
    (tmp_path / "tests" / "unit").mkdir(parents=True)
    (tmp_path / "tests" / "unit" / "test_a.py").write_text("")
    assert fs._node_id("tests.unit.test_a", "test_x[p]", tmp_path) == "tests/unit/test_a.py::test_x[p]"
    assert fs._node_id("unit.test_a", "test_x", tmp_path) == "tests/unit/test_a.py::test_x"
    assert fs._node_id("tests.unit.test_a.TestK", "test_y", tmp_path) == "tests/unit/test_a.py::TestK::test_y"
    assert fs._node_id("elsewhere.mod", "test_z", tmp_path) == "elsewhere.mod::test_z"             # not found: kept as it is


def test_the_heavy_list_takes_each_tests_shortest_time_over_the_reports_and_the_threshold(tmp_path, monkeypatch, capsys):
    (tmp_path / "tests" / "unit").mkdir(parents=True)
    for name in ("test_a.py", "test_b.py"):
        (tmp_path / "tests" / "unit" / name).write_text("")
    quiet = _report(tmp_path / "quiet.xml", [("tests.unit.test_a", "test_slow", "passed", 190.0), ("tests.unit.test_b", "test_mid", "passed", 25.0),
                                             ("tests.unit.test_b", "test_fast", "passed", 0.3)])
    busy = _report(tmp_path / "busy.xml", [("tests.unit.test_a", "test_slow", "passed", 372.0), ("tests.unit.test_b", "test_mid", "passed", 31.0),
                                           ("tests.unit.test_b", "test_new", "passed", 21.0), ("tests.unit.test_b", "test_fast", "passed", 6.0)])
    rows = fs.heaviest([quiet, busy], 20.0, root=tmp_path)
    assert rows == [{"id": "tests/unit/test_a.py::test_slow", "seconds": 190.0}, {"id": "tests/unit/test_b.py::test_mid", "seconds": 25.0},
                    {"id": "tests/unit/test_b.py::test_new", "seconds": 21.0}]                  # the quiet run's time, and a test only the busy run has
    monkeypatch.setattr(fs, "ROOT", tmp_path)
    monkeypatch.setattr(fs, "HEAVY_FILE", tmp_path / "tests" / "heavy_tests.json")
    assert fs.heavy_tests() == []                                                               # no file: nothing is placed
    assert fs.main(["heavy", str(quiet), str(busy)]) == 0 and "190.0  tests/unit/test_a.py::test_slow" in capsys.readouterr().out
    assert fs.main(["heavy", str(quiet), str(busy), "--write"]) == 0
    assert fs.heavy_tests() == ["tests/unit/test_a.py::test_slow", "tests/unit/test_b.py::test_mid", "tests/unit/test_b.py::test_new"]


def test_the_shipped_heavy_list_is_valid():
    import json
    if not fs.HEAVY_FILE.is_file():
        pytest.skip("no tests/heavy_tests.json yet")
    data = json.loads(fs.HEAVY_FILE.read_text())
    assert data["min_seconds"] >= 1 and data["tests"] == sorted(data["tests"], key=lambda r: (-r["seconds"], r["id"]))
    for row in data["tests"]:
        assert row["seconds"] >= data["min_seconds"] and "::" in row["id"] and row["id"].startswith("tests/"), row
    assert len({r["id"] for r in data["tests"]}) == len(data["tests"])


def test_in_a_real_xdist_run_the_heavy_tests_start_on_different_workers(tmp_path):
    """The thing the whole change is for, with pytest-xdist itself and the conftest's own hook: thirty tests, the first three take a second each and sit
    together at the head of worker 1's share; placed, three different workers run them. (Unplaced, the idle workers do steal some of them from the tail
    of a queue that short, so this pins the placement and not the full effect, which the notes measure on the whole suite.)"""
    pytest.importorskip("xdist")
    import json
    import subprocess
    import sys
    import textwrap
    root = Path(fs.__file__).resolve().parents[2]
    (tmp_path / "heavy.json").write_text(json.dumps({"tests": [{"id": f"test_many.py::test_{i:02d}", "seconds": 100 - i} for i in range(3)]}))
    header = "import os\nimport time\nfrom pathlib import Path\n\nLOG = Path(os.environ['WORKER_LOG'])\n\n\n"
    body = "\n\n".join(f"def test_{i:02d}():\n    time.sleep({1.0 if i < 3 else 0.0})\n"
                       f"    LOG.open('a').write('test_{i:02d} ' + os.environ['PYTEST_XDIST_WORKER'] + '\\n')" for i in range(30))
    (tmp_path / "test_many.py").write_text(header + body + "\n")
    (tmp_path / "conftest.py").write_text(textwrap.dedent(f"""
        import importlib.util, sys
        from pathlib import Path
        sys.path.insert(0, {str(root)!r})
        spec = importlib.util.spec_from_file_location("repo_conftest", {str(root / "tests" / "conftest.py")!r})
        repo = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(repo)
        from tools.dev import fast_suite
        fast_suite.HEAVY_FILE = Path(__file__).parent / "heavy.json"

        def pytest_configure(config):
            import os
            if os.environ.get("PLACE_HEAVY") == "1":
                config.pluginmanager.register(repo._HeavyFirst(), "heavy-first")
    """))

    def workers_of_heavy(place: bool) -> set[str]:
        log = tmp_path / f"log-{place}.txt"
        log.write_text("")
        env = {**__import__("os").environ, "WORKER_LOG": str(log), "PLACE_HEAVY": "1" if place else "0"}
        done = subprocess.run([sys.executable, "-m", "pytest", "-q", "-p", "no:cacheprovider", "-n", "3", "--dist", "worksteal", str(tmp_path / "test_many.py"),
                               "--rootdir", str(tmp_path), "-c", "/dev/null"], cwd=tmp_path, env=env, capture_output=True, text=True, timeout=120)
        assert done.returncode == 0, done.stdout[-1500:] + done.stderr[-800:]
        ran = dict(line.split() for line in log.read_text().splitlines())
        assert len(ran) == 30
        return {ran["test_00"], ran["test_01"], ran["test_02"]}

    assert len(workers_of_heavy(place=True)) == 3                                               # one each


# ── where a parallel run spends its time (2026-11-24) ────────────────────────────────────────────────────────────────

def test_the_timeline_says_what_each_worker_did_with_every_phase_and_where_the_heavy_tests_ran(tmp_path):
    lines = ["gw0\t990.0\t990.0\tsession\t", "gw1\t990.0\t990.0\tsession\t",
             "gw0\t1000.0\t1001.0\tsetup\ttests/a.py::heavy_one", "gw0\t1001.0\t1030.0\tcall\ttests/a.py::heavy_one", "gw0\t1030.0\t1031.0\tteardown\ttests/a.py::heavy_one",
             "gw0\t1031.0\t1032.0\tcall\ttests/a.py::quick", "gw1\t1000.5\t1010.5\tcall\ttests/b.py::medium", "gw1\t1010.5\t1060.0\tcall\ttests/b.py::heavy_two",
             "gw0\t1000.0\t1031.0\tcpu\ttests/a.py::heavy_one\t12.5", "gw0\t1031.0\t1032.0\tcpu\ttests/a.py::quick\t0.5",
             "gw1\t1000.5\t1010.5\tcpu\ttests/b.py::medium\t9.0", "gw1\t1010.5\t1060.0\tcpu\ttests/b.py::heavy_two\t40.0",
             "gw1\t1000.0\t1001.0\tcpu\ttests/b.py::broken\tnot a number",
             "gw0\t1032.0\t1032.0\tend\t", "gw1\t1060.0\t1060.0\tend\t", "bad line without tabs", "gw1\tnot a number\t1\tcall\tx"]
    path = tmp_path / "run.tsv"
    path.write_text("\n".join(lines) + "\n")
    summary = fs.timeline(path, heavy_seconds=25)
    assert summary["span"] == 70.0 and list(summary["workers"]) == ["gw0", "gw1"]                    # from the first worker's start, not from its first test
    assert summary["workers"]["gw0"] == {"tests": 2, "busy": 32.0, "cpu": 13.0, "startup": 10.0, "first": 10.0, "last": 42.0, "idle_at_end": 28.0}
    assert summary["workers"]["gw1"] == {"tests": 2, "busy": 59.5, "cpu": 49.0, "startup": 10.5, "first": 10.5, "last": 70.0, "idle_at_end": 0.0}
    assert summary["cpu"] == 62.0 and summary["longest_cpu"] == 40.0                                # a `cpu` line adds to its worker's CPU and is not a test of its own; a bad value is skipped
    assert [(h["worker"], h["start"], h["seconds"]) for h in summary["heavy"]] == [("gw0", 10.0, 31.0), ("gw1", 20.5, 49.5)]       # setup, call and teardown together
    text = fs.render_timeline(summary)
    assert "run of 70 s on 2 workers" in text and "startup" in text and "heavy_two" in text and "idle at the end" in text
    assert "CPU time of all tests: 62 s (the longest single test 40 s)" in text and "Estimate of the least wall time" in text and "40 s on 2 free cores, 40 s on 10" in text
    old = tmp_path / "old.tsv"                                                                     # a file from before the phase column: calls only
    old.write_text("gw0\t1000.0\t1030.0\ttests/a.py::heavy_one\n")
    assert fs.timeline(old, heavy_seconds=25)["heavy"][0]["seconds"] == 30.0
    assert "CPU time" not in fs.render_timeline(fs.timeline(old, heavy_seconds=25))                # no cpu lines, no sentence about them
    empty = tmp_path / "empty.tsv"
    empty.write_text("")
    assert fs.timeline(empty) == {"span": 0.0, "cpu": 0.0, "longest_cpu": 0.0, "workers": {}, "heavy": []}


def test_the_least_wall_time_is_the_cpu_over_the_cores_or_the_longest_test_whichever_is_more():
    summary = {"cpu": 600.0, "longest_cpu": 45.0}
    assert fs.floor_seconds(summary, 1) == 600.0 and fs.floor_seconds(summary, 8) == 75.0
    assert fs.floor_seconds(summary, 20) == 45.0                                                   # more cores do not shorten the longest test
    assert fs.floor_seconds(summary, 0) == 600.0                                                   # a count under one is one core
    assert fs.floor_seconds({}, 8) == 0.0


def test_a_run_writes_the_timeline_only_when_asked_and_once_per_phase(tmp_path, capsys):
    import subprocess
    import sys
    root = Path(fs.__file__).resolve().parents[2]
    (tmp_path / "test_one.py").write_text("def test_a():\n    pass\n")
    (tmp_path / "conftest.py").write_text(f"import importlib.util\nspec = importlib.util.spec_from_file_location('repo_conftest', {str(root / 'tests' / 'conftest.py')!r})\n"
                                          "repo = importlib.util.module_from_spec(spec)\nspec.loader.exec_module(repo)\n"
                                          "for name in ('pytest_sessionstart', 'pytest_sessionfinish', 'pytest_runtest_logreport', 'pytest_runtest_protocol'):\n    globals()[name] = getattr(repo, name)\n")
    log = tmp_path / "timeline.tsv"
    run = [sys.executable, "-m", "pytest", "-q", "-p", "no:cacheprovider", "--rootdir", str(tmp_path), "-c", "/dev/null", str(tmp_path / "test_one.py")]
    import os
    done = subprocess.run(run, cwd=tmp_path, capture_output=True, text=True, env={k: v for k, v in os.environ.items() if k != "GENOMELENS_TIMELINE"})
    assert done.returncode == 0 and not log.exists()                                          # not asked: nothing written
    done = subprocess.run(run, cwd=tmp_path, capture_output=True, text=True, env={**os.environ, "GENOMELENS_TIMELINE": str(log)})
    phases = [line.split("\t")[3] for line in log.read_text().splitlines()]
    assert done.returncode == 0 and phases == ["session", "setup", "call", "teardown", "cpu", "end"] and "test_one.py::test_a" in log.read_text()
    assert fs.main(["timeline", str(log)]) == 0 and "run of" in capsys.readouterr().out


def test_under_xdist_only_the_workers_write_so_no_test_is_counted_twice(tmp_path):
    pytest.importorskip("xdist")
    import subprocess
    import sys
    root = Path(fs.__file__).resolve().parents[2]
    (tmp_path / "test_three.py").write_text("def test_a():\n    pass\n\n\ndef test_b():\n    pass\n\n\ndef test_c():\n    pass\n")
    (tmp_path / "conftest.py").write_text(f"import importlib.util\nspec = importlib.util.spec_from_file_location('repo_conftest', {str(root / 'tests' / 'conftest.py')!r})\n"
                                          "repo = importlib.util.module_from_spec(spec)\nspec.loader.exec_module(repo)\n"
                                          "for name in ('pytest_sessionstart', 'pytest_sessionfinish', 'pytest_runtest_logreport', 'pytest_runtest_protocol'):\n    globals()[name] = getattr(repo, name)\n")
    log = tmp_path / "timeline.tsv"
    import os
    done = subprocess.run([sys.executable, "-m", "pytest", "-q", "-p", "no:cacheprovider", "-n", "2", "--dist", "worksteal", "--rootdir", str(tmp_path), "-c", "/dev/null",
                           str(tmp_path / "test_three.py")], cwd=tmp_path, capture_output=True, text=True, env={**os.environ, "GENOMELENS_TIMELINE": str(log)}, timeout=120)
    assert done.returncode == 0, done.stdout[-800:] + done.stderr[-400:]
    rows = [line.split("\t") for line in log.read_text().splitlines()]
    assert {r[0] for r in rows} <= {"gw0", "gw1"}                                             # no "main": the controller does not log
    assert sorted(r[4] for r in rows if r[3] == "call") == ["test_three.py::test_a", "test_three.py::test_b", "test_three.py::test_c"]
    assert [r[3] for r in rows].count("session") == 2 and [r[3] for r in rows].count("end") == 2
    assert sorted(r[4] for r in rows if r[3] == "cpu") == ["test_three.py::test_a", "test_three.py::test_b", "test_three.py::test_c"]      # once each, from the workers


def test_the_cpu_line_counts_the_cpu_a_test_and_its_children_used_and_not_the_time_it_waited(tmp_path):
    import os
    import subprocess
    import sys
    root = Path(fs.__file__).resolve().parents[2]
    burn = "import time\nt = time.process_time()\nwhile time.process_time() - t < 0.4:\n    pass\n"
    (tmp_path / "test_cpu.py").write_text(
        "import subprocess, sys, time\n\n\n"
        "def test_burns():\n    t = time.process_time()\n    while time.process_time() - t < 0.4:\n        pass\n\n\n"
        "def test_waits():\n    time.sleep(0.4)\n\n\n"
        f"def test_child_burns():\n    subprocess.run([sys.executable, '-c', {burn!r}], check=True)\n")
    (tmp_path / "conftest.py").write_text(f"import importlib.util\nspec = importlib.util.spec_from_file_location('repo_conftest', {str(root / 'tests' / 'conftest.py')!r})\n"
                                          "repo = importlib.util.module_from_spec(spec)\nspec.loader.exec_module(repo)\n"
                                          "for name in ('pytest_runtest_protocol',):\n    globals()[name] = getattr(repo, name)\n")
    log = tmp_path / "timeline.tsv"
    done = subprocess.run([sys.executable, "-m", "pytest", "-q", "-p", "no:cacheprovider", "--rootdir", str(tmp_path), "-c", "/dev/null", str(tmp_path / "test_cpu.py")],
                          cwd=tmp_path, capture_output=True, text=True, env={**os.environ, "GENOMELENS_TIMELINE": str(log)}, timeout=120)
    assert done.returncode == 0, done.stdout[-800:] + done.stderr[-400:]
    cpu = {r[4].split("::")[-1]: float(r[5]) for r in (line.split("\t") for line in log.read_text().splitlines()) if r[3] == "cpu"}
    assert set(cpu) == {"test_burns", "test_waits", "test_child_burns"}
    assert cpu["test_burns"] >= 0.35                                                                # its own process
    assert cpu["test_waits"] < 0.15                                                                 # waiting is not work: 0.4 s of wall time, almost no CPU
    assert cpu["test_child_burns"] >= 0.35                                                          # the child it started and waited for
    summary = fs.timeline(log)
    assert summary["cpu"] >= 0.7 and 0.35 <= summary["longest_cpu"] < 0.9
