# `tests/`

> **Disclaimer.** For Research Use Only — Not for Clinical Decision-Making. Research-grade software, not clinically validated. Nothing here is medical advice: take any result to a practicing physician or a certified genetic counselor or clinical geneticist before acting on it. Provided as is and used at your own risk; the author accepts no liability for decisions made from these results (see LICENSE Sections 18–19). See [DISCLAIMER.md](../DISCLAIMER.md) and [LICENSE](../LICENSE) Sections 18–20.

Run every test with:

```text
pytest -q --ignore=tests/unit/test_real_data_html_json_parity.py
```

The parity test is excluded locally. It renders real-genome samples from a local cache (`~/.cache/genomelens/pubval`) when one exists, and local runs never read real-genome data, so it is left out; CI's plain `pytest -q` runs it against the frozen artifacts in `validation/PARITY_ARTIFACTS/` (it needs PyMuPDF). The table under Tiers gives the number of
tests and how long they took.

## Tiers

`tests/tiers.json` lists the test files in each tier. The files were chosen by measured time with
`python -m tools.dev.test_tiers REPORT.xml`, from a full run's `--junitxml` report. `tests/conftest.py` marks
every test in a listed file. A plain `pytest` still runs every test.

<!-- tiers table: written by `python -m tools.dev.test_tiers`; do not edit by hand -->
| Command | Runs | Measured on 2026-12-13 |
|---|---|---|
| `pytest -m smoke` | files that took at most 0.5 s in the measured run, plus every structure check in `tests/structure/` | 977 files, 14,706 tests, 90 s of test time |
| `pytest -m core` | files that took at most 10 s (smoke included) | 1202 files, 19,786 tests, 10.6 minutes of test time |
| `pytest` | everything | 1245 files, 21,269 tests, 39.1 minutes of test time |

43 files are slower than 10 s, so only a plain `pytest` runs them. Not measured: `tests/unit/test_cpic_level_a_doc_tool.py`, `tests/unit/test_drug_action_econ.py`, `tests/unit/test_real_data_html_json_parity.py`.
<!-- end of tiers table -->

Collecting the suite imports every test module before any test runs, so each tier takes longer than its test time.

A new test file is in no tier until it is measured, and `tests/structure/test_tiers.py` fails until then. Measure it
on its own and merge the report; no full run is needed:

```text
pytest tests/unit/test_new_file.py --junitxml=new.xml
python -m tools.dev.test_tiers new.xml --merge
```

## Running in parallel

The whole suite takes about 36 minutes in one process. `python -m tools.dev.fast_suite run` spreads it over several workers with
`pytest-xdist` (MIT) and writes the same kind of JUnit report. It runs every test not marked `serial` on N workers
(`-n N`; the default is the cores minus two, at most eight), then any test marked `serial`, alone (none is today, so pytest starts once). The files that
`tests/tiers.json` measured as slowest start first, so the longest test does not begin last; the tests that took 20 seconds or more
(`tests/heavy_tests.json`; a handful take minutes) are placed at the heads of different workers' shares of the collection, so that they run
side by side and not one after another on one worker (`heavy_to_slice_heads`; `python -m tools.dev.fast_suite heavy REPORT.xml --write` makes the file
from JUnit reports); and each worker is limited to one thread per math library, because eight workers with ten threads each are slower than eight with one. To see where a parallel run spent its time, set `GENOMELENS_TIMELINE=run.tsv` for it and read the file with `python -m tools.dev.fast_suite timeline run.tsv`: per worker, the tests, the busy seconds (every phase), the start-up before its first test (it collects the whole suite), when it finished and how long it idled at the end, and where each heavy test ran. The file also holds one CPU line per test (the CPU seconds the test and the programs it started used, which a busy machine stretches far less than wall time, though work that moves to the slower cores of a Mac costs more of it), so the report gives an ESTIMATE of the least wall time on free cores: the CPU time of all tests over the cores, or the longest single test, whichever is more, before each worker's start-up. A test that only waits counts for almost nothing, so read it as a guide and not a bound, and measure on a quiet machine before quoting a time.

pytest-xdist is not in the shared environment. Install it into a folder of its own and put the folder on `PYTHONPATH`, so the tests
run in the same Python as a serial run. (A virtual environment that sees the shared packages does not find the `ruff` program that
`tests/structure/test_lint_ratchet.py` starts, and that test fails there for that reason alone.)

```text
python -m pip install --target ~/.cache/genomelens/xdist pytest-xdist==3.8.0
PYTHONPATH=~/.cache/genomelens/xdist python -m tools.dev.fast_suite run --ignore=tests/unit/test_real_data_html_json_parity.py
PYTHONPATH=~/.cache/genomelens/xdist python -m tools.dev.fast_suite run --tier smoke
```

Its exit code is pytest's: 0 when every test passed, 1 when any failed, and pytest's own code when the run was interrupted or broken.

"The same answer" is checked, not assumed. `python -m tools.dev.fast_suite compare serial.xml parallel.xml` lists every test that is
in one report and not the other, and every test with another outcome (passed, failed, error or skipped), and exits 1 if there is
one. Order, timing and the worker that ran a test are ignored.

A test is marked `serial` (`@pytest.mark.serial`, with the reason in a comment beside the mark) only when it cannot run beside another
test. None is today. The one that was, `tests/structure/test_type_ratchet.py`, ran mypy, which wrote `.mypy_cache/` into the repository
while `test_local_web`, `test_serve` and others were checking that a run wrote nothing there; they failed in the first parallel run, and
only there. `tools/dev/type_ratchet.py` now keeps mypy's cache in `~/.cache/genomelens/mypy`, so nothing writes into the repository and
the second run of that test takes a second instead of two and a half minutes. A test that passes alone and fails in a parallel run is a
candidate: find what it shares with the others (a folder, a file, a port, a variable in the environment), and make it use its own, or
mark it `serial`.

## Layout

| Folder | Holds |
|---|---|
| `unit/` | Most tests, in one flat folder. Many are named after the defect or audit round they pin (`test_audit_regressions_2026_09_26.py`), with the date in the name. |
| `structure/` | Checks of the code's shape: layer rule, size ratchets, package README tables, the golden run (opt-in, `GENOMELENS_GOLDEN=1`), `genomelens.py`, tiers. |
| `registry/`, `lifetime/`, `survival/`, `golden/` | Tests grouped by subsystem. |
| `fixtures/`, `snapshots/` | Synthetic inputs and recorded outputs (never a real person's data). |

The tests stay where they are. Moving them would change every `parents[N]` path they compute and every test ID that
`tests/commercial_export_skips.json` (written into the commercial release tree by `tools/release/build_commercial_release.py`) and `tools/dev/mutation_gate.py` name. To find the tests for a module, use the
map:

```text
python -m tools.dev.test_map econ.totals.health_economics    test files that import the module (old names work too)
python -m tools.dev.test_map --package econ.pathways         how many test files import each module of a package
python -m tools.dev.test_map --untested                      product modules no test file imports directly
```

## Before you change a check

Some tests read source files to check what code does or does not contain. A check that reads a file which no longer
holds the code still passes, but it tests nothing. When code moves, plant a violation where the code now lives and
confirm the test fails.

## Public participant data

Some fixtures are derived from public Personal Genome Project participants (`tests/fixtures/presentation/hu*`,
`tests/fixtures/production_inputs/hu*`, `tests/fixtures/hu4AE0F2_modeled_total_*`), who released their data publicly. See
[PROVENANCE.md](../PROVENANCE.md).
