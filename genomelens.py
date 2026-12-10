#!/usr/bin/env python3
# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""GenomeLens command line: one entry point, with subcommands.

For Research Use Only — Not for Clinical Decision-Making
Research-grade software, not clinically validated. Nothing here is medical advice: take any result to a practicing
physician or a certified genetic counselor or clinical geneticist before acting on it. Provided as is and used at your
own risk; the author accepts no liability for decisions made from these results (see LICENSE Sections 18–19).

    python genomelens.py analyze <genome> [options]   the full analysis (the options of `python analyze.py`)
    python genomelens.py setup [options]              download reference data (the options of `python setup.py`)
    python genomelens.py web [options]                a local page on 127.0.0.1: drop files, set options, run, open reports
    python genomelens.py reanalyze <run folder>       re-check an earlier run's saved ClinVar matches against today's ClinVar
    python genomelens.py serve [options]              the local API (version 1) on 127.0.0.1, for programs on this machine
    python genomelens.py batch <manifest> [options]   run each genome a manifest lists, one at a time; collect partner records
    python genomelens.py worker <analyze options>     one analysis in this process: what the run store's runner starts
    python genomelens.py tools                        list the standalone tools, by group
    python genomelens.py tool <name> [args]           run one tool (the same as `python -m tools.<name>`)

Layer: L5 entry. Each subcommand hands its arguments, unchanged, to the entry point that already existed, so
`python analyze.py`, `dna-analyze`, `python setup.py` and `python -m tools.<name>` keep working exactly as before.
`reanalyze` is `python -m risk.reanalysis` (route 04): it reads the run folder's `variant_watch.json`, never the genome,
writes `reanalysis.json` and `reanalysis.html` there, and exits 2 when the folder holds no snapshot.
"""
import ast
import runpy
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent
COMMANDS = ("analyze", "setup", "web", "reanalyze", "serve", "batch", "worker", "tools", "tool")


def _first_line(path: Path) -> str:
    try:
        doc = ast.get_docstring(ast.parse(path.read_text(encoding="utf-8"))) or ""
    except (SyntaxError, UnicodeDecodeError):
        return ""
    return doc.strip().splitlines()[0] if doc.strip() else ""


def list_tools() -> int:
    """Print every tool that holds code (not an alias left by a restructure move), grouped by subpackage."""
    from core.module_source import MOVED_MODULE_MARKER
    groups: dict[str, list[tuple[str, str]]] = {}
    for p in sorted((ROOT / "tools").rglob("*.py")):
        if p.name == "__init__.py" or "__pycache__" in p.parts:
            continue
        if MOVED_MODULE_MARKER in p.read_text(encoding="utf-8", errors="ignore"):
            continue
        rel = p.relative_to(ROOT / "tools").with_suffix("")
        group = rel.parts[0] if len(rel.parts) > 1 else "(top level)"
        groups.setdefault(group, []).append((".".join(rel.parts), _first_line(p)))
    for group in sorted(groups):
        print(f"\n{group}")
        for name, line in groups[group]:
            print(f"  {name:44s} {line[:90]}")
    print("\nRun one with: python genomelens.py tool <name> [args]   (or python -m tools.<name>)")
    return 0

#: The commands an installed copy runs without GENOMELENS_HOME: they read no data and write nothing. Every other command
#: is refused there (core/paths.py, `require_home`), so a command added later is covered without being listed.
NEEDS_NO_HOME = ("tools",)


def main(argv=None) -> int:
    argv = list(sys.argv[1:] if argv is None else argv)
    if not argv or argv[0] in ("-h", "--help"):
        print(__doc__)
        return 0
    command, rest = argv[0], argv[1:]
    if command in COMMANDS and command not in NEEDS_NO_HOME and not (rest and rest[0] in ("-h", "--help")):
        # an installed copy runs a command that reads or writes data only with GENOMELENS_HOME set (core/paths.py);
        # `analyze` also checks after parsing its own options, for `dna-analyze` and `python analyze.py`
        from core.paths import require_home
        require_home()
    if command == "analyze":
        import analyze
        analyze.main(argv=rest)
        return 0
    if command == "setup":
        import setup as reference_setup
        sys.argv = ["setup.py", *rest]                 # setup.main() reads its own arguments from sys.argv
        return reference_setup.main()
    if command == "web":                               # a tool, so it is run by name: the product never imports tools
        sys.argv = ["genomelens.py web", *rest]
        runpy.run_module("tools.run.web", run_name="__main__", alter_sys=True)
        return 0
    if command == "tools":
        return list_tools()
    if command == "tool":
        if not rest or rest[0] in ("-h", "--help"):
            print("usage: python genomelens.py tool <name> [args]   (see: python genomelens.py tools)")
            return 0 if rest else 2
        name = rest[0]
        sys.argv = [name, *rest[1:]]
        runpy.run_module(f"tools.{name}", run_name="__main__", alter_sys=True)
        return 0
    if command == "serve":                             # product code: the local API (serve/api.py)
        from serve import api
        return api.main(rest)
    if command == "worker":                            # product code: the runner's entry point (serve/worker.py, C10)
        from serve import worker
        return worker.main(rest)
    if command == "batch":                             # product code: a manifest of genomes, run in turn (serve/batch.py)
        from serve import batch
        return batch.main(rest)
    if command == "reanalyze":                         # product code: the re-check of a saved snapshot (risk/reanalysis.py)
        from risk import reanalysis
        return reanalysis.main(rest)
    print(f"genomelens: unknown command {command!r} (expected one of: {', '.join(COMMANDS)})", file=sys.stderr)
    print(__doc__, file=sys.stderr)
    return 2


if __name__ == "__main__":
    raise SystemExit(main())
