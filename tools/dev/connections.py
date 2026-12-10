# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The connection map: for each value one pipeline stage hands to a later one, where it is made and where it goes.

Layer: outside the product (developer tooling). Read from the code (nothing is imported or run): each stage's
`if "x" in ctx` load lines and `ctx.save(...)` call, the call that gives each saved value its value, the product
functions each stage passes it to, the `build_html_report` argument it arrives as and the report steps and page
builders that receive it, and the output files each stage names. Written to `CONNECTIONS.md` and
`validation/connections.json`; `--value` also lists the test files that import the value's producer
(`tools/dev/test_map.py`), computed on the spot so that adding a test does not make the map stale.

Connections the calls do not show come from three more places: the in-place changes a traced run recorded
(`validation/connections_trace.json`, from `tools/dev/connections_trace.py`), the report text edits and tool-written
data files declared in `tools/dev/connections_seams.py`, and the guarded imports in `pipeline/modules.py`. Each
value's typed contract comes from `tools/dev/contract_shapes.py`. Calls inside helpers are not followed.

    python -m tools.dev.connections                          rewrite CONNECTIONS.md and validation/connections.json
    python -m tools.dev.connections --check                  exit 1 if either is stale
    python -m tools.dev.connections --value carrier_result   one value in full
    python -m tools.dev.connections --file economics.html    the stages that name one output file
"""
from __future__ import annotations

import argparse
import ast
import functools
import json
import re
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from tools.dev import connections_seams, test_map  # noqa: E402
from tools.dev.code_metrics import (  # noqa: E402
    MOVED_MARKER,
    PRODUCT_DIRS,
    alias_targets,
    tracked_python,
)
from tools.dev.contract_shapes import CONTRACTS  # noqa: E402

DOC = ROOT / "CONNECTIONS.md"
DATA = ROOT / "validation" / "connections.json"
TRACE = ROOT / "validation" / "connections_trace.json"     # written by tools/dev/connections_trace.py
REACHABILITY = ROOT / "validation" / "production_reachability.json"
ASSEMBLE = "report/assemble.py"
OUTPUT_FILE = re.compile(r"^[\w.\-]+\.(html|json|txt|pdf)$")
NOT_A_CONSUMER = {"pipeline.common.log", "core.console.log"}
_ALIASES: dict[str, str] = {}          # old module path -> new home, filled by build()
STATUS_WORDS = {"PROD_IMPORTED": "on the production path", "TOOL_ONLY": "used by tools only",
                "TEST_ONLY": "used by tests only", "VALIDATION_ONLY": "used by validation scripts only",
                "DEAD": "imported by nothing"}


@functools.cache
def _parse(rel: str) -> ast.Module:
    return ast.parse((ROOT / rel).read_text(encoding="utf-8"))


def _module_file(module: str) -> str:
    rel = module.replace(".", "/")
    return rel + ".py" if (ROOT / (rel + ".py")).exists() else rel + "/__init__.py"


def _is_module(target: str) -> bool:
    """True for "risk.allergy_genetics", false for a name imported from a module ("report.components.shared.APOE_INFO")."""
    rel = _ALIASES.get(target, target).replace(".", "/")
    return (ROOT / (rel + ".py")).exists() or (ROOT / rel / "__init__.py").exists()


def _imports(tree: ast.AST, aliases: dict[str, str]) -> dict[str, str]:
    """Local name -> dotted target ("module.name" for a name, "module" for a module), anywhere in the tree."""
    out = {}
    for node in ast.walk(tree):
        if isinstance(node, ast.ImportFrom) and node.module and node.level == 0:
            for a in node.names:
                full = f"{node.module}.{a.name}"
                out[a.asname or a.name] = aliases.get(full, full)
        elif isinstance(node, ast.Import):
            for a in node.names:
                out[a.asname or a.name.split(".")[0]] = aliases.get(a.name, a.name) if a.asname else a.name.split(".")[0]
    return out


def _resolve(target: str, aliases: dict[str, str]) -> str:
    """Follow alias modules: "econ.health_economics.f" -> "econ.totals.health_economics.f"."""
    module, _, name = target.rpartition(".")
    return f"{aliases[module]}.{name}" if module in aliases else target


def _definition(target: str, aliases: dict[str, str], depth: int = 0) -> str:
    """Follow re-exports to where a name is defined: "report.renderers.build_html_report" ->
    "report.assemble.build_html_report"."""
    target = _resolve(target, aliases)
    module, _, name = target.rpartition(".")
    rel = _module_file(module)
    if not module or depth > 5 or not (ROOT / rel).exists():
        return target
    tree = _parse(rel)
    for node in tree.body:
        if isinstance(node, (ast.FunctionDef, ast.AsyncFunctionDef, ast.ClassDef)) and node.name == name:
            return target
        if isinstance(node, ast.Assign) and any(isinstance(t, ast.Name) and t.id == name for t in node.targets):
            return target
    source = _imports(tree, aliases).get(name)
    return _definition(source, aliases, depth + 1) if source and source != target else target


class _Names:
    """Where a name used in a stage or report module comes from, through `pipeline.common` and `pipeline.modules`."""

    def __init__(self, aliases: dict[str, str]):
        self.aliases = aliases
        hub = {}
        for rel in ("pipeline/modules.py", "pipeline/common.py"):     # common re-exports some of modules' names
            tree = _parse(rel)
            for local, target in _imports(tree, aliases).items():
                hub[local] = hub.get(target.rsplit(".", 1)[-1], target) if target.startswith("pipeline.modules.") \
                    else target
            for node in tree.body:
                if isinstance(node, (ast.FunctionDef, ast.ClassDef)):
                    hub[node.name] = f"{rel[:-3].replace('/', '.')}.{node.name}"
        self.hub = hub

    def table(self, tree: ast.AST) -> dict[str, str]:
        table = {}
        for local, target in _imports(tree, self.aliases).items():
            if target.startswith(("pipeline.common.", "pipeline.modules.")):
                target = self.hub.get(target.rsplit(".", 1)[-1], target)
            table[local] = _resolve(target, self.aliases)
        return table


def _callee(call: ast.Call, table: dict[str, str]) -> str | None:
    f = call.func
    if isinstance(f, ast.Name):
        target = table.get(f.id)
    elif isinstance(f, ast.Attribute) and isinstance(f.value, ast.Name) and f.value.id in table \
            and _is_module(table[f.value.id]):
        target = f"{table[f.value.id]}.{f.attr}"
    else:
        return None
    return _definition(target, _ALIASES) if target else None


def _is_product(target: str | None) -> bool:
    return bool(target) and target.split(".")[0] in PRODUCT_DIRS and target not in NOT_A_CONSUMER


def _loads(fn: ast.FunctionDef) -> list[str]:
    """Names a stage or report step takes from its context: its `if "x" in ctx:` lines, and any `ctx.x` it reads
    directly (the ancient-DNA stage reads `ctx.sample_identity` that way)."""
    out = []
    for node in fn.body:
        if isinstance(node, ast.If) and isinstance(node.test, ast.Compare) and isinstance(node.test.ops[0], ast.In) \
                and isinstance(node.test.left, ast.Constant) and isinstance(node.test.comparators[0], ast.Name) \
                and node.test.comparators[0].id == "ctx":
            out.append(node.test.left.value)
    for node in ast.walk(fn):
        if isinstance(node, ast.Attribute) and isinstance(node.value, ast.Name) and node.value.id == "ctx" \
                and isinstance(node.ctx, ast.Load) and node.attr not in {"args", "save"} and node.attr not in out:
            out.append(node.attr)
    return out


def _saves(fn: ast.FunctionDef) -> list[str]:
    for node in ast.walk(fn):
        if isinstance(node, ast.Call) and isinstance(node.func, ast.Attribute) and node.func.attr == "save" \
                and isinstance(node.func.value, ast.Name) and node.func.value.id == "ctx":
            for arg in node.args:
                if isinstance(arg, (ast.Tuple, ast.List)):
                    return [e.value for e in arg.elts if isinstance(e, ast.Constant)]
    return []


def _assignments(fn: ast.FunctionDef, table: dict[str, str]) -> dict[str, list]:
    """Name -> what each assignment in the function gives it, in source order: a callee, "None", "computed",
    "loop variable" or "import <target>" (a module or function imported inside the function)."""
    out: dict[str, list] = {}

    def bind(target: ast.AST, line: int, what: str) -> None:
        for x in ast.walk(target):
            if isinstance(x, ast.Name):
                out.setdefault(x.id, []).append((line, what))

    for node in ast.walk(fn):
        if isinstance(node, (ast.Import, ast.ImportFrom)):
            for local, target in _imports(node, _ALIASES).items():
                out.setdefault(local, []).append((node.lineno, f"import {_definition(target, _ALIASES)}"))
            continue
        if isinstance(node, (ast.For, ast.AsyncFor)):
            bind(node.target, node.lineno, "loop variable")
            continue
        if isinstance(node, (ast.With, ast.AsyncWith)):
            for item in node.items:
                if item.optional_vars is not None:
                    bind(item.optional_vars, node.lineno, "computed")
            continue
        if isinstance(node, ast.ExceptHandler) and node.name:
            out.setdefault(node.name, []).append((node.lineno, "computed"))
            continue
        if isinstance(node, ast.NamedExpr):
            bind(node.target, node.lineno, "computed")
            continue
        if isinstance(node, ast.Assign):
            targets, value = node.targets, node.value
        elif (isinstance(node, ast.AnnAssign) and node.value is not None) or isinstance(node, ast.AugAssign):
            targets, value = [node.target], node.value
        else:
            continue
        if isinstance(value, ast.Attribute) and isinstance(value.value, ast.Name) and value.value.id == "ctx":
            continue                                                 # `x = ctx.x`: a load, not a new value
        if isinstance(value, ast.Constant) and value.value is None:
            what = "None"
        elif isinstance(value, ast.Call):
            what = _callee(value, table) or "computed"
        else:
            what = "computed"
        for t in targets:
            if isinstance(t, ast.Name):
                out.setdefault(t.id, []).append((node.lineno, what))
            elif isinstance(t, (ast.Tuple, ast.List)):
                for e in t.elts:
                    if isinstance(e, ast.Name):
                        out.setdefault(e.id, []).append((node.lineno, what))
    return {k: [w for _, w in sorted(v)] for k, v in out.items()}


def _consumers(fn: ast.FunctionDef, table: dict[str, str], wanted: set[str]) -> dict[str, set[str]]:
    """Value -> the product functions this function passes it to (any argument expression that mentions it)."""
    out: dict[str, set[str]] = {}
    for node in ast.walk(fn):
        if not isinstance(node, ast.Call):
            continue
        target = _callee(node, table)
        if not _is_product(target):
            continue
        for arg in list(node.args) + [k.value for k in node.keywords]:
            for x in ast.walk(arg):
                if isinstance(x, ast.Name) and x.id in wanted:
                    out.setdefault(x.id, set()).add(target)
    return out


def _output_files(tree: ast.AST) -> set[str]:
    return {n.value for n in ast.walk(tree)
            if isinstance(n, ast.Constant) and isinstance(n.value, str) and OUTPUT_FILE.match(n.value)}


def _data_paths(tree: ast.AST) -> set[str]:
    """Repository data paths a module names: a string starting "data/", or a path built as `... / "data" / "x" / "y"`."""
    out = {n.value for n in ast.walk(tree) if isinstance(n, ast.Constant) and isinstance(n.value, str)
           and n.value.startswith("data/")}
    for node in ast.walk(tree):
        if not (isinstance(node, ast.BinOp) and isinstance(node.op, ast.Div)):
            continue
        parts, x = [], node
        while isinstance(x, ast.BinOp) and isinstance(x.op, ast.Div):
            parts.append(x.right)
            x = x.left
        parts.append(x)
        strings = [p.value if isinstance(p, ast.Constant) and isinstance(p.value, str) else None for p in reversed(parts)]
        if "data" in strings:
            run = []
            for s in strings[strings.index("data"):]:
                if s is None:
                    break
                run.append(s)
            out.add("/".join(run))
    return out


def _generated_data(paths: list[str], seed: dict) -> list[dict]:
    """Each declared tool-written data file, with the product modules whose code names its path."""
    named: dict[str, set[str]] = {}
    literals: dict[str, set[str]] = {}
    for p in paths:
        if p.split("/", 1)[0] not in PRODUCT_DIRS:
            continue
        text = (ROOT / p).read_text(encoding="utf-8", errors="ignore")
        if MOVED_MARKER in text[:2000]:
            continue
        try:
            tree = ast.parse(text)
        except SyntaxError:
            continue
        named[p] = _data_paths(tree)
        literals[p] = {n.value for n in ast.walk(tree) if isinstance(n, ast.Constant) and isinstance(n.value, str)}
    out = []
    for entry in connections_seams.GENERATED_DATA:
        data = entry["data"]
        folder = data.endswith("/")
        # A folder must appear in a path (`"data" / "allergy"`): its name alone is often an ordinary label. A file
        # name is distinctive, so a module that names it is reading it even through a directory constant.
        readers = sorted(p for p, found in named.items() if any(
            (s == data.rstrip("/") or s.startswith(data)) if folder else (s == data or s.endswith("/" + data))
            for s in found) or (not folder and Path(data).name in literals[p]))
        out.append({**entry, "read_by": [{"module": p, "status": seed.get(p[:-3].replace("/", "."), "unknown")}
                                         for p in readers]})
    return out


def _guarded_imports(stages: list[dict], values: dict) -> list[dict]:
    """The imports in `pipeline/modules.py` that may fail quietly, with the stages that call each name and the values
    those calls make: what silently goes missing from a run when the import fails."""
    tree = _parse("pipeline/modules.py")
    calls_by_stage = {s["number"]: {c for c in (_callee(n, s["table"]) for n in ast.walk(s["fn"])
                                                if isinstance(n, ast.Call)) if c} for s in stages}
    out = []
    for node in tree.body:
        if not (isinstance(node, ast.Try) and any(h.type is not None and ast.unparse(h.type) == "ImportError"
                                                  for h in node.handlers)):
            continue
        names = [(st.module, a.asname or a.name) for st in node.body if isinstance(st, ast.ImportFrom) and st.module
                 for a in st.names]
        fallback = "the names become `None`"
        for h in node.handlers:
            for st in h.body:
                if isinstance(st, ast.Assign) and any(isinstance(t, ast.Name) and t.id == "PROFESSIONAL_MODULES_LOADED"
                                                      for t in st.targets):
                    fallback = "`PROFESSIONAL_MODULES_LOADED` becomes False"
                elif isinstance(st, ast.FunctionDef):
                    fallback = "stand-in functions that report the feature unavailable"
        targets = {f"{m}.{n}": n for m, n in names}
        defined = {t: _definition(t, _ALIASES) for t in targets}
        stages_calling = sorted({k for k, calls in calls_by_stage.items() if calls & set(defined.values())})
        made = sorted(v for v, r in values.items() for m in r["made_by"] if set(m["by"]) & set(defined.values()))
        out.append({"line": node.lineno, "modules": sorted({m for m, _ in names}), "names": [n for _, n in names],
                    "fallback": fallback, "stages": stages_calling, "values": sorted(set(made))})
    return out


def _stages() -> list[tuple[int, str]]:
    """(number, module) for each stage in `pipeline._STAGES`, in run order."""
    tree = _parse("pipeline/__init__.py")
    for node in tree.body:
        if isinstance(node, ast.Assign) and any(isinstance(t, ast.Name) and t.id == "_STAGES" for t in node.targets):
            return [(k, f"pipeline.stages.{e.value.id}") for k, e in enumerate(node.value.elts, 1)]
    raise SystemExit("pipeline._STAGES not found")


def _run_function(tree: ast.Module, name: str) -> ast.FunctionDef:
    return next(n for n in tree.body if isinstance(n, ast.FunctionDef) and n.name == name)


def build() -> dict:
    paths = tracked_python()
    aliases = alias_targets(paths)
    _ALIASES.update(aliases)
    names = _Names(aliases)
    seed = json.loads(REACHABILITY.read_text(encoding="utf-8")).get("module_seed_class", {})

    stages, travelling = [], set()
    for k, module in _stages():
        tree = _parse(_module_file(module))
        fn = _run_function(tree, "run")
        stage = {"number": k, "module": module, "loads": _loads(fn), "saves": _saves(fn),
                 "table": names.table(tree), "fn": fn, "files": sorted(_output_files(tree))}
        stages.append(stage)
        travelling |= set(stage["loads"]) | set(stage["saves"])

    values = {v: {"made_by": [], "placeholder_in": [], "saved_unchanged_in": [], "read_by": [], "passed_to": [],
                  "report": None} for v in sorted(travelling)}
    for s in stages:
        assigned = _assignments(s["fn"], s["table"])
        for v in s["saves"]:
            given = assigned.get(v, [])
            if any(w != "None" for w in given):
                values[v]["made_by"].append({"stage": s["number"], "module": s["module"],
                                             "by": [w for w in dict.fromkeys(given) if w != "None"]})
            elif given:
                values[v]["placeholder_in"].append(s["number"])
            else:
                values[v]["saved_unchanged_in"].append(s["number"])     # loaded and saved again, not assigned
        for v in s["loads"]:
            values[v]["read_by"].append(s["number"])
        for v, targets in _consumers(s["fn"], s["table"], travelling).items():
            for t in sorted(targets):
                values[v]["passed_to"].append({"stage": s["number"], "function": t})

    # The main report: the `build_html_report` argument each value arrives as, then the steps and page builders.
    tree = _parse(ASSEMBLE)
    table = names.table(tree)
    for node in tree.body:
        if isinstance(node, ast.FunctionDef):
            table.setdefault(node.name, f"report.assemble.{node.name}")
    render = next(s for s in stages if any(c.endswith(".build_html_report") for c in
                                            (_callee(n, s["table"]) for n in ast.walk(s["fn"]) if isinstance(n, ast.Call)) if c))
    arguments = {}
    for node in ast.walk(render["fn"]):
        if isinstance(node, ast.Call) and (_callee(node, render["table"]) or "").endswith(".build_html_report"):
            for kw in node.keywords:
                for x in ast.walk(kw.value):
                    if isinstance(x, ast.Name) and x.id in travelling:
                        arguments.setdefault(x.id, set()).add(kw.arg)
    steps = [n for n in tree.body if isinstance(n, ast.FunctionDef) and n.name.startswith("_step_")]
    report_args = {a for args in arguments.values() for a in args}
    step_reads: dict[str, list[str]] = {}
    shown_by: dict[str, set[str]] = {}
    for fn in steps:
        for a in _loads(fn):
            if a in report_args:
                step_reads.setdefault(a, []).append(fn.name)
        for a, targets in _consumers(fn, table, report_args).items():
            shown_by.setdefault(a, set()).update(t for t in targets if not t.startswith("report.assemble."))
    for v, args in arguments.items():
        values[v]["report"] = {"argument": sorted(args),
                               "steps": sorted({st for a in args for st in step_reads.get(a, [])}),
                               "shown_by": sorted({t for a in args for t in shown_by.get(a, set())})}

    pages: dict[str, list[str]] = {}
    for v, row in values.items():
        for t in (row["report"] or {}).get("shown_by", []):
            pages.setdefault(t, []).append(v)

    for row in values.values():
        producers = {w.rpartition(".")[0] for m in row["made_by"] for w in m["by"] if _is_product(w)}
        row["producer_status"] = {p: seed.get(p, "unknown") for p in sorted(producers)}

    # In-place changes cannot be read from the code: they come from the traced synthetic run.
    trace = json.loads(TRACE.read_text(encoding="utf-8")) if TRACE.exists() else {}
    changed = trace.get("changed_in_place", {})
    not_made = set(trace.get("not_made_in_this_run", []))
    for v, row in values.items():
        row["changed_in_place_by"] = [s["stage"] for s in changed[v]["stages"]] if v in changed else []
        row["changed_in_place_report_steps"] = changed[v]["report_steps"] if v in changed else []
        row["not_made_in_traced_run"] = v in not_made
        row["contract"] = CONTRACTS.get(v)

    files: dict[str, list[int]] = {}
    for s in stages:
        for f in s["files"]:
            files.setdefault(f, []).append(s["number"])
    # The main report has no literal name in the stages that write it: they write to `output_path` (`--output`).
    main_report = [s["number"] for s in stages if any(
        isinstance(n, ast.Call) and n.args and isinstance(n.args[0], ast.Name) and n.args[0].id == "output_path"
        and (_callee(n, s["table"]) or "").startswith("core.artifact_emission.") for n in ast.walk(s["fn"]))]

    return {"_what_this_is": "Generated by `python -m tools.dev.connections`: how values travel between pipeline "
                             "stages and into the report, read from the code. Do not edit by hand.",
            "stages": [{"number": s["number"], "module": s["module"], "names_output_files": s["files"]}
                       for s in stages],
            "values": values, "report_pages": {p: sorted(v) for p, v in sorted(pages.items())},
            "output_files": dict(sorted(files.items())), "main_report_written_by": main_report,
            "traced_run": trace.get("run"), "args_changed_in_place_by": trace.get("args_changed_by_stages", []),
            "report_text_edits": [{**e, "stage_number": next((s["number"] for s in stages
                                                               if _module_file(s["module"]) == e["stage"]), None)}
                                  for e in connections_seams.REPORT_TEXT_EDITS],
            "generated_data": _generated_data(paths, seed),
            "guarded_imports": _guarded_imports(stages, values)}


def _short(target: str) -> str:
    """`risk.carrier.analyze_carriers` -> "`analyze_carriers` (risk/carrier.py)"."""
    module, _, name = target.rpartition(".")
    return f"`{name}` ({module.replace('.', '/')}.py)" if module else f"`{target}`"


def _stage_list(numbers) -> str:
    return ", ".join(str(n) for n in numbers) or "-"


def _contract(path: str | None) -> str:
    """`core.contracts.QcResult` -> "`QcResult` (core/contracts.py)"; "-" when the value has no contract yet."""
    if not path:
        return "-"
    module, _, name = path.rpartition(".")
    return f"`{name}` ({module.replace('.', '/')}.py)"


def _made(r: dict) -> str:
    made = _stage_list(m["stage"] for m in r["made_by"])
    return made + (f" (placeholder: {_stage_list(r['placeholder_in'])})" if r["placeholder_in"] else "")


def _what(w: str) -> str:
    if w == "computed":
        return "computed in the stage"
    if w == "loop variable":
        return "a loop variable"
    if w.startswith("import "):
        target = w[len("import "):]
        return f"an import of `{target.replace('.', '/')}.py`" if _is_module(target) else f"an import of {_short(target)}"
    return _short(w)


def _by(r: dict) -> str:
    return "; ".join(dict.fromkeys(", ".join(_what(w) for w in m["by"]) for m in r["made_by"])) or "-"


def render_doc(data: dict) -> str:
    vals = data["values"]
    named = {v: r for v, r in vals.items() if not v.startswith("_")}
    first = {v: (r["made_by"][0]["stage"] if r["made_by"] else 99) for v, r in named.items()}
    order = sorted(named, key=lambda x: (first[x], x))
    stage_name = {s["number"]: s["module"].rsplit(".", 1)[-1] for s in data["stages"]}
    out = [
        "# Connections",
        "",
        "Generated by `python -m tools.dev.connections` from the code; do not edit by hand",
        "(`tests/structure/test_connections_fresh.py` fails when it is stale).",
        "For each value one pipeline stage hands to a later one: the stage and call that give it its value, the stages",
        "that read it, the product functions they pass it to, and the main-report argument it arrives as and the page",
        "builders that receive it. The same data is in `validation/connections.json`;",
        "`python -m tools.dev.connections --value <name>` prints one value in full (with the test files that import",
        "its producer) and `--file <name>` the stages behind one output file. Stage numbers are the run order in",
        "`ARCHITECTURE.md` section 3.",
        "",
        "Limits: the calls are read from the code, and calls made inside helper functions are not followed. A value",
        "a later stage changes in place (without saving it again) cannot be read from the code: those come from one",
        f"traced run of the synthetic genome (`{data.get('traced_run') or 'not recorded'}`; `validation/connections_trace.json`,",
        "`python -m tools.dev.connections_trace`), so a change on a path that run does not take (VCF, BAM, bloodwork,",
        "medications, the local model) is not shown.",
        "",
        f"## Values passed between stages ({len(named)})",
        "",
        "In run order of the stage that makes each value; the name links to where the value goes. \"Placeholder\"",
        "stages only set it to `None` first. \"Changed in place by\": a later stage that changed the value without",
        "saving it again, in the traced run.",
        "",
        "| Value | Contract | Made in stage | By | Read by stages | Changed in place by | Main report: steps pass it to |",
        "|---|---|---|---|---|---|---|",
    ]
    for v in order:
        r = named[v]
        shown = ", ".join(_short(t) for t in r["report"]["shown_by"]) if r["report"] else ""
        report = shown or ("(through the report steps)" if r["report"] else "-")
        out.append(f"| [`{v}`](#{v}) | {_contract(r['contract'])} | {_made(r)} | {_by(r)} | {_stage_list(r['read_by'])} | "
                   f"{_stage_list(r['changed_in_place_by'])} | {report} |")

    out += ["", "## Connections the calls do not show", "",
            "Seen in the traced synthetic run:", ""]
    for v in order:
        for n in named[v]["changed_in_place_by"]:
            out.append(f"- Stage {n} (`{stage_name[n]}`) changes [`{v}`](#{v}) in place; it was made in stage "
                       f"{_stage_list(m['stage'] for m in named[v]['made_by'])}, and every stage that reads it after "
                       f"{n} sees the changed value.")
    for n in data["args_changed_in_place_by"]:
        out.append(f"- Stage {n} (`{stage_name[n]}`) changes the parsed command-line arguments (`ctx.args`) in place; "
                   "every later stage reads `ctx.args`.")
    if not any(named[v]["changed_in_place_by"] for v in order) and not data["args_changed_in_place_by"]:
        out.append("- None.")

    out += ["", "Documents edited as text after they are built (declared in `tools/dev/connections_seams.py`):", ""]
    for e in data["report_text_edits"]:
        n = e["stage_number"]
        out.append(f"- Stage {n} (`{stage_name.get(n, '?')}`) {e['what']}.")

    out += ["", "Data files a tool writes and the program reads (writers declared in "
            "`tools/dev/connections_seams.py`; readers found in the code):", "",
            "| Data | Written by | Read by | Note |", "|---|---|---|---|"]
    for d in data["generated_data"]:
        readers = ", ".join(f"`{r['module']}`" + ("" if r["status"] == "PROD_IMPORTED" else
                                                   f" ({STATUS_WORDS.get(r['status'], r['status'])})")
                            for r in d["read_by"]) or "no product module"
        writers = ", ".join(f"`{w}`" for w in d["built_by"])
        out.append(f"| `{d['data']}` | {writers} | {readers} | {d['note'] or '-'} |")

    out += ["", "Imports that may fail quietly: `pipeline/modules.py` imports each optional analysis module inside "
            "`try ... except ImportError`. When one fails, the run carries on without it and the values below are "
            "never made.", "",
            "| Module | If the import fails | Called in stage | Values that then stay unset |", "|---|---|---|---|"]
    for g in data["guarded_imports"]:
        mods = ", ".join(f"`{m}`" for m in g["modules"])
        vals_text = ", ".join(f"[`{v}`](#{v})" if v in named else f"`{v}`" for v in g["values"]) or "-"
        out.append(f"| {mods} | {g['fallback']} | {_stage_list(g['stages'])} | {vals_text} |")

    out += ["", "## Where each value goes", ""]
    for v in order:
        r = named[v]
        out += [f"### {v}", "", f"- Made in stage {_made(r)} by {_by(r)}."]
        if r["contract"]:
            out.append(f"- Contract: {_contract(r['contract'])}; checked against recorded runs by "
                       "`tests/structure/test_contracts_match_runs.py`.")
        stages_word = "stage" if len(r["read_by"]) == 1 else "stages"
        out.append(f"- Read by {stages_word} {_stage_list(r['read_by'])}." if r["read_by"] else "- Read by no later stage.")
        by_stage: dict[int, list[str]] = {}
        for p in r["passed_to"]:
            by_stage.setdefault(p["stage"], []).append(_short(p["function"]))
        for n, fns in sorted(by_stage.items()):
            out.append(f"- Stage {n} (`{stage_name[n]}`) passes it to {', '.join(fns)}.")
        for n in r["changed_in_place_by"]:
            steps = r["changed_in_place_report_steps"]
            where = f" (report steps {', '.join(f'`{s}`' for s in steps)})" if steps else ""
            out.append(f"- Changed in place by stage {n} (`{stage_name[n]}`){where} in the traced run, without being "
                       f"saved again: a later reader sees the changed value.")
        if r["not_made_in_traced_run"]:
            out.append("- Left `None` in the traced synthetic run (it needs an input that run does not have).")
        if r["report"]:
            steps = ", ".join(f"`{s}`" for s in r["report"]["steps"]) or "no step loads it directly"
            shown = ", ".join(_short(t) for t in r["report"]["shown_by"]) or "no page builder directly"
            out.append(f"- Main report: argument `{', '.join(r['report']['argument'])}`; steps {steps}; "
                       f"builders {shown}.")
        for p, status in r["producer_status"].items():
            out.append(f"- `{p}` is {STATUS_WORDS.get(status, status)}; its tests: "
                       f"`python -m tools.dev.test_map {p}`.")
        out.append("")

    temps = {v: r for v, r in vals.items() if v.startswith("_")}
    out += ["", f"## Unnamed temporaries passed between stages ({len(temps)})", "",
            "Underscore names one stage saves and a later stage loads. Each is either a real dependency that needs a",
            "name, or a leftover that should stay inside its stage. An import saved this way means the later stage",
            "relies on the earlier stage having run that import."]
    out += ["", "| Name | Saved by stage | What it is there | Loaded by stage |", "|---|---|---|---|"] if temps \
        else ["", "None."]
    for v, r in sorted(temps.items()):
        saved = sorted({m["stage"] for m in r["made_by"]} | set(r["placeholder_in"]) | set(r["saved_unchanged_in"]))
        out.append(f"| `{v}` | {_stage_list(saved)} | {_by(r)} | {_stage_list(r['read_by'])} |")

    out += ["", f"## Functions the main-report steps pass stage values to ({len(data['report_pages'])})", "",
            "Mostly the page builders in `report/pages/`, called by the steps in `report/assemble.py`.", "",
            "| Builder | Values it receives |", "|---|---|"]
    for page, vs in data["report_pages"].items():
        out.append(f"| {_short(page)} | {', '.join(f'`{v}`' for v in vs)} |")

    def stages_text(ns) -> str:
        return ", ".join(f"{n} (`{stage_name[n]}`)" for n in ns)

    writers = data["main_report_written_by"]
    out += ["", f"## Output files ({len(data['output_files'])})", "",
            "The stages whose code names each output file. The main report is written to the `--output` path",
            f"(`report.html` by default) by {'stages' if len(writers) > 1 else 'stage'} {stages_text(writers)}.", "",
            "| File | Named in stage |", "|---|---|"]
    for f, ns in data["output_files"].items():
        if f == "report.html":
            out.append(f"| `{f}` (the `--output` path) | written by {stages_text(writers)}; "
                       f"default name set in {stages_text(ns)} |")
        else:
            out.append(f"| `{f}` | {stages_text(ns)} |")
    return "\n".join(out) + "\n"


def _json(data: dict) -> str:
    return json.dumps(data, indent=1, sort_keys=True) + "\n"


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--check", action="store_true")
    ap.add_argument("--value")
    ap.add_argument("--file")
    args = ap.parse_args(argv)
    data = build()
    if args.value:
        if args.value not in data["values"]:
            print(f"{args.value}: not a value passed between stages")
            return 1
        row = dict(data["values"][args.value])
        tests = test_map.build()                    # computed here, not stored: a new test file would make the map stale
        row["tests"] = sorted({t for p in row["producer_status"] for t in tests.get(p, set())})
        print(json.dumps(row, indent=2))
        return 0
    if args.file:
        stages = data["output_files"].get(args.file)
        if args.file == "report.html":
            stages = data["main_report_written_by"]
        if not stages:
            print(f"{args.file}: no stage names this file")
            return 1
        for s in data["stages"]:
            if s["number"] in stages:
                reads = sorted(v for v, r in data["values"].items() if s["number"] in r["read_by"])
                print(f"stage {s['number']} {s['module']}: reads {', '.join(reads) or 'nothing'}")
        return 0
    from core import release_notice as _rn
    doc, js = _rn.apply(DOC, render_doc(data)), _json(data)
    if args.check:
        stale = [p.name for p, text in ((DOC, doc), (DATA, js))
                 if not p.exists() or p.read_text(encoding="utf-8") != text]
        print(f"stale: {', '.join(stale)}" if stale else "fresh")
        return 1 if stale else 0
    DOC.write_text(doc, encoding="utf-8")
    DATA.write_text(js, encoding="utf-8")
    print(f"wrote {DOC.relative_to(ROOT)} and {DATA.relative_to(ROOT)} ({len(data['values'])} values)")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
