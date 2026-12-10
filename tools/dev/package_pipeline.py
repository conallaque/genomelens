# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""One-off codemod (restructure Phase 3b): turn `pipeline.py` into the `pipeline/` package.

Layer: outside the product (developer tooling). Kept in the repository so the move can be audited and reproduced.
It runs on the Phase 3a file (one module holding the shared helpers, `RunContext`, the `_stage_*` functions and
`run_pipeline`) and writes:

    pipeline/__init__.py        `run_pipeline`, `_STAGES` and the names other code imports from `pipeline`
    pipeline/common.py          everything that was module level in pipeline.py: imports, optional modules, helpers
    pipeline/context.py         `RunContext`
    pipeline/stages/<name>.py   one module per stage; its function `run(ctx)` holds the stage body unchanged

Each stage module imports, by name, exactly the shared names its body uses (computed with `symtable`).

    python -m tools.dev.package_pipeline --check    show the plan
    python -m tools.dev.package_pipeline --write    write the package (run after `git mv pipeline.py pipeline/common.py`)
"""
from __future__ import annotations

import argparse
import ast
import builtins
import re
import symtable
import textwrap
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
PKG = ROOT / "pipeline"

# Names other modules or tests use from `pipeline` (found with git grep before the move).
REEXPORT = ["_biological_age_summary_line", "_build_consolidated_econ_page", "_read_smn_input", "_resolve_ancestry",
            "_stamp_html", "bloodwork_meta", "intake_drugs", "log", "parse_dna_file", "resolve_stated_sex",
            "stated_body_size"]

COMMON_DOC = '''"""Shared imports and helpers for the pipeline stages.

Layer: L4 orchestration. Everything here was module level in the single-file `pipeline.py` and is unchanged: the
imports the stages use (many come through `analyze`, the historical facade), optional modules that may be missing,
and small helpers. Each stage module in `pipeline/stages/` imports from here, by name, exactly what it uses.
"""
'''


def source_of(lines, node):
    return "".join(lines[node.lineno - 1:node.end_lineno])


def plan(path: Path):
    source = path.read_text(encoding="utf-8")
    lines = source.splitlines(keepends=True)
    tree = ast.parse(source)
    body = tree.body
    stage_nodes = [n for n in body if isinstance(n, ast.FunctionDef) and n.name.startswith("_stage_")]
    ctx_node = next(n for n in body if isinstance(n, ast.ClassDef) and n.name == "RunContext")
    order_node = next(n for n in body if isinstance(n, ast.Assign) and getattr(n.targets[0], "id", "") == "_STAGES")
    run_node = next(n for n in body if isinstance(n, ast.FunctionDef) and n.name == "run_pipeline")
    order = [e.id for e in order_node.value.elts]
    assert order == [n.name for n in stage_nodes], "stage functions are not defined in _STAGES order"
    doc_node = body[0]
    prefix_end = ctx_node.lineno - 1           # everything before RunContext (comments included) is shared code
    prefix = "".join(lines[doc_node.end_lineno:prefix_end]).rstrip() + "\n"

    table = symtable.symtable(source, str(path), "exec")
    moved = {"RunContext", "_STAGES", "run_pipeline", *order}
    module_names = {s.get_name() for s in table.get_symbols() if (s.is_assigned() or s.is_imported())} - moved
    stages = []
    for node in stage_nodes:
        fn = next(c for c in table.get_children() if c.get_name() == node.name)
        used, todo = set(), [fn]
        while todo:                       # include comprehensions and lambdas inside the stage
            t = todo.pop()
            used |= {s.get_name() for s in t.get_symbols() if (s.is_global() or s.is_free()) and s.is_referenced()}
            todo.extend(t.get_children())
        used -= {s.get_name() for s in fn.get_symbols() if s.is_local()}
        missing = sorted(u for u in used - module_names - {"RunContext"} if not hasattr(builtins, u))
        if missing:
            raise SystemExit(f"{node.name}: names neither shared nor builtin: {missing}")
        imports = sorted(used & module_names)
        doc = ast.get_docstring(node).splitlines()[0]
        text = source_of(lines, node).replace(f"def {node.name}(", "def run(", 1)
        stages.append((node.name[len("_stage_"):], doc, imports, text))
    return {"prefix": prefix, "context": source_of(lines, ctx_node), "run": source_of(lines, run_node),
            "stages": stages, "module_names": module_names}


def import_block(module: str, names: list[str]) -> str:
    if not names:
        return ""
    body = ", ".join(names)
    wrapped = textwrap.fill(body, width=110, initial_indent="    ", subsequent_indent="    ")
    return f"from {module} import (\n{wrapped},\n)\n"


def render(p) -> dict[Path, str]:
    files = {PKG / "common.py": COMMON_DOC + p["prefix"]}
    files[PKG / "context.py"] = ('"""`RunContext`: how values travel from one pipeline stage to a later one."""\n\n'
                                 + p["context"].lstrip("\n"))
    names = [n for n, *_ in p["stages"]]
    n = len(names)
    files[PKG / "stages" / "__init__.py"] = ('"""The pipeline stages, one module per stage. The run order is '
                                            '`pipeline._STAGES`."""\n')
    for k, (name, doc, imports, text) in enumerate(p["stages"], 1):
        head = (f'"""{doc}\n\nLayer: L4 orchestration. The stage body is unchanged from the single-function pipeline; '
                'see `pipeline/__init__.py` for the run order."""\n'
                "from __future__ import annotations\n\n"
                + import_block("pipeline.common", imports)
                + "from pipeline.context import RunContext\n\n\n")
        files[PKG / "stages" / f"{name}.py"] = head + text
    stage_imports = "from pipeline.stages import (\n" + textwrap.fill(
        ", ".join(names), width=110, initial_indent="    ", subsequent_indent="    ") + ",\n)\n"
    run = p["run"]
    init = ('"""GenomeLens pipeline: one run of the analysis, as an ordered list of stages.\n\n'
            "Layer: L4 orchestration. `run_pipeline(args)` is the entry point (`cli.main` -> `analyze.main` ->\n"
            "`run_pipeline`). The run is `_STAGES`: each stage is the `run(ctx)` function of a module in\n"
            "`pipeline/stages/`, its docstring states what it reads and writes, and values travel between stages\n"
            "in a `RunContext` (`pipeline/context.py`). Shared imports and helpers live in `pipeline/common.py`.\n"
            '"""\nfrom __future__ import annotations\n\nimport argparse\n\n'
            "# Names other modules and tests import from `pipeline`.\n"
            + import_block("pipeline.common", sorted(set(REEXPORT) & p["module_names"]))
            + "from pipeline.context import RunContext\n" + stage_imports + "\n"
            "# The run, in order. See ARCHITECTURE.md for what each stage does.\n"
            "_STAGES = (\n" + "".join(f"    {nm}.run,\n" for nm in names) + ")\n\n\n" + run)
    files[PKG / "__init__.py"] = init
    return files


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    g = ap.add_mutually_exclusive_group(required=True)
    g.add_argument("--check", action="store_true")
    g.add_argument("--write", action="store_true")
    args = ap.parse_args(argv)
    src = (PKG / "common.py") if (PKG / "common.py").exists() and not (ROOT / "pipeline.py").exists() else ROOT / "pipeline.py"
    p = plan(src)
    for name, doc, imports, _ in p["stages"]:
        print(f"{name:18s} imports {len(imports):>3} shared names")
    if args.write:
        files = render(p)
        for f, text in files.items():
            compile(text, str(f), "exec")
        (PKG / "stages").mkdir(parents=True, exist_ok=True)
        for f, text in files.items():
            f.write_text(text, encoding="utf-8")
        print(f"wrote {len(files)} files under pipeline/")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
