# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""A guarded import may skip a missing optional extra, but never one of this program's own modules, silently.

`pipeline/modules.py` and `pipeline/common.py` import the analysis modules inside `try`, so a missing optional library
degrades one section instead of stopping the run. The same guard once hid a broken first-party import: an unused-import
autofix removed a line, the pipeline stopped starting, and every test still passed. Each guard now records its failure
(`pipeline.modules.IMPORT_FAILURES`), stage 1 logs it, and this test fails when a module of this program is in it.
"""
from __future__ import annotations

import contextlib
import pathlib

ROOT = pathlib.Path(__file__).resolve().parents[2]
FIRST_PARTY = {p.name for p in ROOT.iterdir() if p.is_dir() and (p / "__init__.py").exists()} | {
    p.stem for p in ROOT.glob("*.py")}


def test_no_module_of_this_program_failed_a_guarded_import():
    import pipeline.common  # noqa: F401  (imports pipeline.modules and runs both files' guards)
    from pipeline.modules import IMPORT_FAILURES
    ours = {m: e for m, e in IMPORT_FAILURES.items() if m.split(".")[0] in FIRST_PARTY}
    assert not ours, ours


def test_a_failed_guard_is_recorded_with_its_error():
    from pipeline import modules
    before = dict(modules.IMPORT_FAILURES)
    try:
        try:
            import genomelens_module_that_does_not_exist  # noqa: F401
        except ImportError as exc:
            modules._failed(exc)
        assert "genomelens_module_that_does_not_exist" in modules.IMPORT_FAILURES
        assert modules.IMPORT_FAILURES["genomelens_module_that_does_not_exist"].startswith("ModuleNotFoundError")
    finally:
        modules.IMPORT_FAILURES.clear()
        modules.IMPORT_FAILURES.update(before)


def test_stage_one_logs_every_failed_guard(monkeypatch):
    from pipeline import modules
    from pipeline.stages import setup
    monkeypatch.setitem(modules.IMPORT_FAILURES, "risk.example", "ImportError: broken")
    said = []
    monkeypatch.setattr(setup, "log", said.append)
    with contextlib.suppress(Exception):       # the rest of stage 1 needs real arguments; the warning comes first
        setup.run(type("Ctx", (), {"args": None})())
    assert any("risk.example did not import (ImportError: broken)" in s for s in said)


def test_a_failing_economics_producer_is_named_in_the_error(monkeypatch):
    """One producer's failure still stops the economic sheet (a partial sheet would read as complete), and the error
    now names the producer instead of giving only the exception's text."""
    import pandas as pd

    from econ.totals import health_economics as he

    def broken(_result, ancestry=None, person=None):      # the producer's own signature: the result, the person's ancestry and the observed age and sex
        raise KeyError("allele")

    monkeypatch.setattr(he, "_hla_findings", broken)
    out = he.analyze_health_economics({}, pd.DataFrame())
    assert out["status"] == "error" and out["findings_with_economics"] == []
    assert out["error"] == "_hla_findings: KeyError: 'allele'"


def test_a_failing_interpret_run_import_is_recorded():
    """The `interpret.run` guard in `pipeline/common.py` records its failure like every other guard.

    Run in a fresh interpreter so module caching cannot hide the import: `interpret.run` is made unimportable before
    `pipeline.common` loads.
    """
    import subprocess
    import sys
    code = (
        "import sys\n"
        "sys.modules['interpret.run'] = None\n"           # an import of it raises ImportError (name 'interpret.run')
        "import pipeline.common as c\n"
        "from pipeline.modules import IMPORT_FAILURES\n"
        "assert 'interpret.run' in IMPORT_FAILURES, dict(IMPORT_FAILURES)\n"
        "assert 'Error' in IMPORT_FAILURES['interpret.run'], IMPORT_FAILURES\n"
        "assert c.run_batched_interpretation is None and c.batched_interpretation_enabled() is False\n"
    )
    done = subprocess.run([sys.executable, "-c", code], cwd=ROOT, capture_output=True, text=True)
    assert done.returncode == 0, done.stderr[-2000:]
