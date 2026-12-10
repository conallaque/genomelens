# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Fill in the scheduling templates for the weekly ClinVar refresh, re-check and "what changed" pages (`python -m risk.reanalysis_service`).

    python -m tools.scheduling.render launchd --runs DIR [DIR ...] [--repo DIR] [--python PATH] [--log FILE] [--module MODULE] [--out DIR]
    python -m tools.scheduling.render systemd --runs DIR [DIR ...] ...

Prints the filled-in files, or writes them into --out. It never installs, loads or enables anything: installing a job is
the project's step (tools/scheduling/README.md). The run folders must be named: the job re-checks the runs it is told
about and nothing else, and a template never carries anyone's paths.
"""
from __future__ import annotations

import argparse
import plistlib
import sys
from pathlib import Path
from xml.sax.saxutils import escape

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
#: The job's entry point. `risk.clinvar_refresh` is the refresh and re-check alone; `risk.reanalysis_service` is the same plus the history and the page per run.
MODULES = ("risk.reanalysis_service", "risk.clinvar_refresh")
DEFAULT_MODULE = MODULES[0]
TEMPLATES = {
    "launchd": ("com.genomelens.clinvar-refresh.plist.template",),
    "systemd": ("genomelens-clinvar-refresh.service.template", "genomelens-clinvar-refresh.timer.template"),
}


def _systemd_word(s: str) -> str:
    """One command-line word for a systemd `ExecStart=` line, quoted when it holds a space, a quote or a backslash."""
    if not any(c in s for c in ' "\\'):
        return s
    return '"' + s.replace("\\", "\\\\").replace('"', '\\"') + '"'


def render(kind: str, *, runs: list[str], repo: str | Path = ROOT, python: str = sys.executable, log: str | None = None,
           home: str | None = None, path: str | None = None, module: str = DEFAULT_MODULE) -> dict[str, str]:
    """{file name: text} for `kind` ("launchd" or "systemd"). A launchd result is parsed back before it is returned, so a
    malformed plist is refused here rather than by launchctl."""
    if kind not in TEMPLATES:
        raise ValueError(f"unknown kind {kind!r}; use one of {sorted(TEMPLATES)}")
    if module not in MODULES:
        raise ValueError(f"unknown module {module!r}; use one of {list(MODULES)}")
    if not runs:
        raise ValueError("name at least one folder of runs (--runs): the job re-checks the runs it is told about")
    repo_s = str(Path(repo).expanduser().resolve())
    roots = [str(Path(r).expanduser().resolve()) for r in runs]
    log_s = str(Path(log).expanduser()) if log else str(Path(repo_s) / "clinvar_refresh.log")
    home_s = home or str(Path.home())
    path_s = path or f"{Path(python).parent}:/usr/bin:/bin:/usr/sbin:/sbin"
    out: dict[str, str] = {}
    for name in TEMPLATES[kind]:
        text = (HERE / name).read_text(encoding="utf-8")
        if kind == "launchd":
            subs = {"@PYTHON@": escape(python), "@REPO@": escape(repo_s), "@HOME@": escape(home_s), "@PATH@": escape(path_s),
                    "@LOG@": escape(log_s), "@MODULE@": module, "@RUNS@": "\n".join(f"\t\t<string>{escape(r)}</string>" for r in roots)}
        else:
            subs = {"@PYTHON@": _systemd_word(python), "@REPO@": repo_s, "@PATH@": path_s, "@LOG@": log_s,
                    "@MODULE@": module, "@RUNS@": " ".join(_systemd_word(r) for r in roots)}
        for key, value in subs.items():
            text = text.replace(key, value)
        left = [k for k in ("@PYTHON@", "@REPO@", "@HOME@", "@PATH@", "@LOG@", "@MODULE@", "@RUNS@") if k in text]
        if left:
            raise ValueError(f"{name}: placeholders left unfilled: {left}")
        if kind == "launchd":
            plistlib.loads(text.encode("utf-8"))
        out[name.removesuffix(".template")] = text
    return out


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(prog="python -m tools.scheduling.render", description=__doc__.splitlines()[0])
    ap.add_argument("kind", choices=sorted(TEMPLATES))
    ap.add_argument("--runs", nargs="+", required=True, metavar="DIR", help="folders that hold the run folders to re-check")
    ap.add_argument("--repo", default=str(ROOT), help="the checkout the job runs in (default: this one)")
    ap.add_argument("--python", default=sys.executable, help="the interpreter the job uses (default: this one)")
    ap.add_argument("--log", default=None, help="the log file (default: clinvar_refresh.log in the checkout)")
    ap.add_argument("--module", default=DEFAULT_MODULE, choices=MODULES, help="the job's entry point (default: the service that also writes the pages)")
    ap.add_argument("--out", default=None, help="write the files into this folder instead of printing them")
    a = ap.parse_args(argv)
    files = render(a.kind, runs=a.runs, repo=a.repo, python=a.python, log=a.log, module=a.module)
    for name, text in files.items():
        if a.out:
            dest = Path(a.out).expanduser() / name
            dest.parent.mkdir(parents=True, exist_ok=True)
            dest.write_text(text, encoding="utf-8")
            print(f"wrote {dest}", file=sys.stderr)
        else:
            print(f"# ── {name} ──\n{text}")
    print("Nothing was installed. tools/scheduling/README.md says how to install and how to retire the old job.",
          file=sys.stderr)
    return 0


if __name__ == "__main__":
    sys.exit(main())
