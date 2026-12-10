# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Run one CI job's shell steps on this machine, exactly as `.github/workflows/ci.yml` writes them.

Layer: outside the product (developer tooling). Each `run:` step of the job runs in this checkout with `bash -e`, as on
GitHub, so a check can be confirmed before a push instead of after. Steps that only set up the runner (checkout, Python,
installs) have no `run:` of their own here, or are skipped by name; `python` resolves to the interpreter running this
tool. Needs PyYAML (installed with pre-commit from requirements-dev.txt).

    python -m tools.dev.ci_local --list                 the jobs and their steps
    python -m tools.dev.ci_local dna-guard              run every shell step of a job
    python -m tools.dev.ci_local lint --step ruff       only the steps whose name contains the text
"""
from __future__ import annotations

import argparse
import os
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
CI = ROOT / ".github" / "workflows" / "ci.yml"
SETUP = ("install", "upgrade pip")          # runner setup: never run on this machine


def jobs(ci: Path = CI) -> dict:
    import yaml
    return yaml.safe_load(ci.read_text(encoding="utf-8"))["jobs"]


def shell_steps(job: dict, only: str = "") -> list[tuple[str, str]]:
    """(name, script) for each `run:` step of `job` whose name contains `only`, setup steps left out."""
    out = []
    for s in job.get("steps", []):
        name = s.get("name") or (s.get("run") or s.get("uses") or "").split("\n")[0]
        if "run" in s and only in name and not any(w in name.lower() for w in SETUP):
            out.append((name, s["run"]))
    return out


def run(steps: list[tuple[str, str]], cwd: Path = ROOT) -> int:
    """Run each step with `bash -e`; print its name, exit code and output; 1 if any failed."""
    env = {**os.environ, "PATH": f"{Path(sys.executable).parent}{os.pathsep}{os.environ.get('PATH', '')}"}
    failed = 0
    for name, script in steps:
        done = subprocess.run(["bash", "-e", "-c", script], cwd=cwd, env=env, capture_output=True, text=True)
        print(f"== {name}: exit {done.returncode}")
        out = (done.stdout + done.stderr).strip()
        if out:
            print("   " + out.replace("\n", "\n   "))
        failed |= done.returncode != 0
    return 1 if failed else 0


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("job", nargs="?", help="the job's id in ci.yml (see --list)")
    ap.add_argument("--step", default="", help="only the steps whose name contains this text")
    ap.add_argument("--list", action="store_true", help="list the jobs and their shell steps")
    args = ap.parse_args(argv)
    found = jobs()
    if args.list or not args.job:
        for jid, job in found.items():
            print(jid)
            for name, _ in shell_steps(job):
                print(f"   {name}")
        return 0
    if args.job not in found:
        print(f"no job {args.job!r} in {CI.relative_to(ROOT)}; jobs: {', '.join(found)}")
        return 2
    steps = shell_steps(found[args.job], args.step)
    if not steps:
        print(f"job {args.job!r} has no shell step matching {args.step!r}")
        return 2
    return run(steps)


if __name__ == "__main__":
    raise SystemExit(main())
