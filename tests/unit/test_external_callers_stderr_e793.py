# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""A caller that does not answer says why in the line its error stream names, not in the last 200 characters (ledger E-793, 2026-12-05).

THE DEFECT. `run_tool` kept 400 characters of a tool's error stream and every adapter then cut that to its last 200 for the "not assessed" reason. A Java tool's
stack frames, or a banner printed after the failure, filled that window, so the line that says what went wrong (GATK's "A USER ERROR has occurred: ...", the first
exception) was gone. A run now keeps the last 4 KB of the stream and the first line of the whole stream that names an error; `CallerRun.why()` gives that line and then
the last 200 characters, and every adapter asks it.

SYNTHETIC ONLY: stand-in scripts under a fake tool tree, as `test_external_callers.py` does.
"""
from __future__ import annotations

import re
import stat
from pathlib import Path

from core import external_callers as ec
from core.caller_licensing import DEPENDENCIES
from core.external_callers import (
    CallerRun,
    CallerStatus,
    first_error_line,
    resolve_tool,
    run_tool,
    write_marker,
)

GATK_FAILURE = """\
Using GATK jar /opt/gatk/gatk-package-4.6.0.0-local.jar
Running:
    java -Dsamjdk.compression_level=2 -jar /opt/gatk/gatk-package-4.6.0.0-local.jar HaplotypeCaller -R ref.fa -I in.bam -O out.g.vcf.gz
10:01:02.123 INFO  NativeLibraryLoader - Loading libgkl_compression.dylib from jar
***********************************************************************

A USER ERROR has occurred: Invalid argument '--bogus'

***********************************************************************
Set the system property GATK_STACKTRACE_ON_USER_EXCEPTION (--java-options '-DGATK_STACKTRACE_ON_USER_EXCEPTION=true') to print the stack trace.
"""

JAVA_TRACE = """\
ERROR StatusLogger Log4j2 could not find a logging implementation. Please add log4j-core to the classpath.
Exception in thread "main" java.lang.IllegalStateException: the reference does not match the alignment
\tat org.example.Caller.run(Caller.java:88)
\tat org.example.Main.main(Main.java:12)
Caused by: java.io.FileNotFoundException: <path> (No such file or directory)
\tat java.base/java.io.FileInputStream.open0(Native Method)
"""

PY_TRACE = """\
Traceback (most recent call last):
  File "<path>", line 12, in <module>
    main()
  File "<path>", line 7, in main
    raise ValueError("no reads in the slice")
ValueError: no reads in the slice
"""


def test_the_first_line_that_names_the_cause_is_found():
    assert first_error_line(GATK_FAILURE) == "A USER ERROR has occurred: Invalid argument '--bogus'"
    assert first_error_line(JAVA_TRACE).startswith('Exception in thread "main" java.lang.IllegalStateException: the reference does not match')
    assert first_error_line(PY_TRACE) == "ValueError: no reads in the slice"


def test_a_harmless_error_logger_line_does_not_hide_a_named_exception():
    """JAVA_TRACE opens with a start-up logger complaint that says ERROR; the named exception below it wins. With nothing better, the ERROR line is used."""
    assert "StatusLogger" not in first_error_line(JAVA_TRACE)
    assert first_error_line("ERROR StatusLogger could not find a logging implementation\nsome progress\n").startswith("ERROR StatusLogger")


def test_stack_frames_blank_lines_and_a_clean_stream_name_nothing():
    assert first_error_line("") == "" and first_error_line(None) == ""
    assert first_error_line("done\n\tat org.example.Error.run(Error.java:3)\n  File \"<path>\", line 3, in Error\n") == ""
    assert first_error_line("x" * 5000 + "\n") == ""
    assert len(first_error_line("ValueError: " + "y" * 900)) == 300


def test_a_very_long_line_costs_a_single_pass():
    import time
    t0 = time.perf_counter()
    first_error_line("a." * 500_000 + "\n" + "b" * 1_000_000)
    assert time.perf_counter() - t0 < 2.0


def test_why_gives_the_named_line_then_the_tail_and_the_old_tail_when_none_is_named():
    flood = "\n".join(f"stack frame {i} of noise" for i in range(300))
    run = CallerRun("GATK", "4.6.0.0", CallerStatus.FAILED, returncode=2, stderr_tail=flood[-4096:], first_error="A USER ERROR has occurred: Invalid argument '--bogus'")
    text = run.why()
    assert text.startswith("A USER ERROR has occurred: Invalid argument '--bogus' | ") and text.endswith(flood[-200:].strip())
    # the named line already in the last 200 characters: the tail alone, once
    inside = CallerRun("T", "1", CallerStatus.FAILED, stderr_tail="noise\nValueError: boom\n", first_error="ValueError: boom")
    assert inside.why() == "noise\nValueError: boom\n"
    # no named line (a run built without one, or a stream that names none): exactly what the adapters used to print
    old = CallerRun("T", "1", CallerStatus.FAILED, stderr_tail="x" * 500)
    assert old.why() == "x" * 200 and old.why(160) == "x" * 160
    assert CallerRun("T", "1", CallerStatus.TIMED_OUT, reason="cannot start: /secret/place").why() == ""        # `reason` can carry a path; never used here


# ── the real subprocess: what run_tool keeps ─────────────────────────────────────────────────────────────────────────────────

def _install(root: Path, key: str = "cyrius") -> Path:
    tag = DEPENDENCIES[key].pinned_version
    d = root / f"{key}-{tag}"
    d.mkdir(parents=True)
    (d / "LICENSE.txt").write_text("Apache License 2.0 (test copy)")
    write_marker(d, key, tag, commit="abc123")
    return d


def _tool_with_script(tmp_path: Path, body: str):
    d = _install(tmp_path)
    s = d / "run.sh"
    s.write_text("#!/bin/sh\n" + body)
    s.chmod(s.stat().st_mode | stat.S_IXUSR)
    return resolve_tool("cyrius", tools_root=tmp_path), str(s)


_FLOOD = 'i=0\nwhile [ $i -lt 400 ]; do echo "frame $i of a long stack trace that says nothing about the cause" >&2; i=$((i+1)); done\n'


def test_a_run_keeps_four_kilobytes_and_the_error_line_from_above_them(tmp_path):
    tool, s = _tool_with_script(tmp_path, 'echo "A USER ERROR has occurred: the reference does not match $1" >&2\n' + _FLOOD + "exit 2\n")
    secret = str(tmp_path / "private" / "sample.bam")
    r = run_tool(tool, [s, secret])
    assert r.status is CallerStatus.FAILED and r.returncode == 2
    assert 3000 < len(r.stderr_tail) <= 4096                                  # the last 4 KB of about 28 KB
    assert "A USER ERROR" not in r.stderr_tail                               # the cause is above the kept tail ...
    assert r.first_error == "A USER ERROR has occurred: the reference does not match <path>"        # ... and kept anyway, with the path scrubbed
    assert "sample.bam" not in r.first_error and secret not in r.why() and "A USER ERROR has occurred" in r.why()
    assert len(r.why()) < 600


def test_a_clean_run_and_a_silent_failure_have_no_error_line(tmp_path):
    tool, s = _tool_with_script(tmp_path, "exit 0\n")
    assert run_tool(tool, [s]).first_error == ""
    tool, s = _tool_with_script(tmp_path / "b", "exit 3\n")
    r = run_tool(tool, [s])
    assert r.status is CallerStatus.FAILED and r.first_error == "" and r.why() == ""


# ── the adapters ask the run, and none slices the tail itself ──────────────────────────────────────────────────────────────────

def test_no_adapter_cuts_the_error_tail_itself():
    root = Path(__file__).resolve().parents[2]
    offenders = [(p.name, n + 1) for p in sorted((root / "core").glob("*.py")) if p.name != "external_callers.py"
                 for n, line in enumerate(p.read_text(encoding="utf-8").splitlines()) if re.search(r"stderr_tail\s*\[", line)]
    assert not offenders, offenders


def test_the_cyp2d6_reason_names_the_error_that_the_old_cut_dropped(tmp_path, monkeypatch):
    """The whole path for one adapter: a real stand-in `star_caller.py` that prints its error first and a long trace after it."""
    from core import cyp2d6_cyrius as C
    d = _install(tmp_path / "tools")
    (d / "star_caller.py").write_text(
        "import sys\n"
        "print('Exception in thread \"main\" java.lang.IllegalStateException: no reads in the CYP2D6 slice of ' + sys.argv[sys.argv.index('--manifest') + 1], file=sys.stderr)\n"
        "for i in range(400):\n"
        "    print(f'\\tat org.example.Frame{i}.run(Frame.java:{i})', file=sys.stderr)\n"
        "sys.exit(1)\n")
    monkeypatch.setattr(C, "build_refusal", lambda *a, **k: None)                    # the stand-in "person.bam" has no header to read
    monkeypatch.setattr(C, "tool_genome", lambda bam, reference=None: ("38", "ucsc"))
    monkeypatch.setattr(C, "cyrius_regions", lambda root, genome: [("chr22", 1, 100)])
    monkeypatch.setattr(C, "extract_slice", lambda bam, regions, out, **kw: Path(out).write_bytes(b"BAM"))
    call = C.call_cyp2d6("person.bam", tmp_path / "work", tools_root=tmp_path / "tools")
    assert call.status == "not_assessed" and call.reason.startswith("Cyrius failed: ")
    assert "java.lang.IllegalStateException: no reads in the CYP2D6 slice" in call.reason
    assert "org.example.Frame399" in call.reason                                     # the end of the stream is still there
    assert str(tmp_path) not in call.reason and "<path>" in call.reason             # the scrubbed manifest path, never the real one


def test_the_mito_reason_uses_the_runs_own_first_error_line():
    from types import SimpleNamespace

    from core.mito_reads import _why
    run = SimpleNamespace(stderr_tail="at org.example.Frame9.run(Frame.java:9)\n" * 5, first_error="java.lang.IllegalStateException: boom")
    assert _why(run) == "java.lang.IllegalStateException: boom"
    assert _why(SimpleNamespace(stderr_tail="Error: from the tail\nmore")) == "Error: from the tail"       # a stand-in without the field, as before
    assert _why(SimpleNamespace(stderr_tail="")) == ""


def test_the_kept_tail_is_the_documented_four_kilobytes():
    assert ec._TAIL == 4096
