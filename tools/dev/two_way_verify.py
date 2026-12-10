# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Verify one commit two ways before a push: as a fresh clone, and with the downloaded reference data.

Layer: outside the product (developer tooling). Exports the commit's tree (`git archive`, so nothing uncommitted or
untracked comes along) into two folders under OUTDIR, each made a git repository because some checks list tracked
files. The fresh export has no reference data, like CI's checkout: it runs the smoke tier, the synthetic report, the bare
golden check and the full suite. The full export links the reference folders from `--reference` (each followed to its
real folder): it runs the full suite, the golden check and the golden-gated structure tests. The two run side by side
(about 30 minutes). `--baseline` compares the fresh suite's JUnit report with an earlier one
(`tools/dev/junit_compare.py`). Every run ignores `tests/unit/test_real_data_html_json_parity.py`, which needs real
data. The golden checks compare with this machine's record, so they can fail after a reference update (the Monday
ClinVar job) on any commit: rerun the previous commit to tell the two apart.

    python -m tools.dev.two_way_verify HEAD OUTDIR --reference RUN_FOLDER/reference
    python -m tools.dev.two_way_verify HEAD OUTDIR                    the fresh export only
    python -m tools.dev.two_way_verify HEAD OUTDIR --reference DIR --baseline OLD/fresh_full.xml
"""
from __future__ import annotations

import argparse
import os
import shutil
import subprocess
import sys
import threading
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
REFERENCE_DIRS = ("alphamissense", "clinvar", "genome", "gnomad", "pgs_scores", "revel")
IGNORE = "--ignore=tests/unit/test_real_data_html_json_parity.py"
GATED = ("tests/structure/test_golden_synthetic.py", "tests/structure/test_connections_trace.py",
         "tests/structure/test_contract_shapes_fresh.py")


def plan(out: Path, py: str = sys.executable) -> dict[str, list[tuple[str, list[str], dict]]]:
    """The checks for each export, in order: (log name, command, extra environment)."""
    pytest = [py, "-m", "pytest", "-q", "-p", "no:cacheprovider"]
    return {
        "fresh": [("fresh_smoke", [*pytest, "-m", "smoke", IGNORE, f"--junitxml={out / 'fresh_smoke.xml'}"], {}),
                  ("fresh_run", [py, "analyze.py", "data/test_genome.txt", "--no-ai",
                                 "--output", str(out / "fresh_run" / "report.html")], {}),
                  ("fresh_golden", [py, "-m", "tools.dev.golden", "check", "--bare"], {}),
                  ("fresh_full", [*pytest, IGNORE, f"--junitxml={out / 'fresh_full.xml'}"], {})],
        "full": [("full_suite", [*pytest, IGNORE, f"--junitxml={out / 'full_suite.xml'}"], {}),
                 ("full_golden", [py, "-m", "tools.dev.golden", "check"], {}),
                 ("full_golden_tests", [*pytest, *GATED, "-rs"], {"GENOMELENS_GOLDEN": "1"})],
    }


def export(rev: str, dest: Path) -> None:
    """The commit's tree in `dest`, committed once so `git ls-files` sees exactly the exported files."""
    if dest.exists():
        shutil.rmtree(dest)
    dest.mkdir(parents=True)
    archive = subprocess.run(["git", "archive", rev], cwd=ROOT, capture_output=True, check=True).stdout
    subprocess.run(["tar", "-x", "-C", str(dest)], input=archive, check=True)
    for cmd in (["init", "-q"], ["add", "-A", "-f"],
                ["-c", "commit.gpgsign=false", "-c", "user.name=export", "-c", "user.email=export@localhost",
                 "commit", "-q", "-m", f"export of {rev}"]):
        subprocess.run(["git", *cmd], cwd=dest, check=True)


def link_reference(source: Path, dest: Path) -> list[str]:
    """Link each reference folder present in `source` into `dest/reference`, followed to its real folder."""
    (dest / "reference").mkdir(exist_ok=True)
    linked = []
    for name in REFERENCE_DIRS:
        real = (source / name).resolve()
        if real.is_dir():
            (dest / "reference" / name).symlink_to(real)
            linked.append(name)
    return linked


def _run_all(where: Path, steps, out: Path, env_base: dict) -> None:
    for log, cmd, extra in steps:
        with open(out / f"{log}.log", "w", encoding="utf-8") as fh:
            done = subprocess.run(cmd, cwd=where, stdout=fh, stderr=subprocess.STDOUT, env={**env_base, **extra})
            fh.write(f"exit {done.returncode}\n")


def _last(log: Path, *words: str) -> str:
    lines = [ln for ln in log.read_text(encoding="utf-8", errors="replace").splitlines()
             if not words or any(w in ln for w in words)]
    return lines[-1].strip() if lines else "(no output)"


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("rev", help="the commit to verify (its tree is exported; uncommitted changes are not)")
    ap.add_argument("outdir", type=Path, help="where the exports, logs and JUnit reports go")
    ap.add_argument("--reference", type=Path, help="a reference/ folder holding the downloaded data")
    ap.add_argument("--baseline", type=Path, help="an earlier fresh_full.xml to compare the fresh suite with")
    args = ap.parse_args(argv)
    out = args.outdir.resolve()
    out.mkdir(parents=True, exist_ok=True)
    (out / "fresh_run").mkdir(exist_ok=True)
    steps = plan(out)
    exports = {"fresh": out / "fresh"}
    if args.reference:
        exports["full"] = out / "full"
    for where in exports.values():
        export(args.rev, where)
    if args.reference:
        linked = link_reference(args.reference, exports["full"])
        print(f"full export: linked {', '.join(linked) or 'nothing'} from {args.reference}")
    env = dict(os.environ)
    threads = [threading.Thread(target=_run_all, args=(where, steps[mode], out, env)) for mode, where in exports.items()]
    for t in threads:
        t.start()
    for t in threads:
        t.join()
    failed = False
    for mode in exports:
        for log, _, _ in steps[mode]:
            path = out / f"{log}.log"
            code = _last(path, "exit ")
            failed |= code != "exit 0"
            print(f"{log}: {code} | {_last(path, 'passed', 'failed', 'identical', 'CHANGED')}")
    if args.baseline:
        from tools.dev import junit_compare
        failed |= junit_compare.main([str(args.baseline), str(out / "fresh_full.xml")]) != 0
    return 1 if failed else 0


if __name__ == "__main__":
    if str(ROOT) not in sys.path:
        sys.path.insert(0, str(ROOT))
    raise SystemExit(main())
