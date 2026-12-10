# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Structural metrics for the restructure ratchets: layers, import cycles, sizes, module headers, duplicated constants.

Layer: outside the product (developer tooling). Reads source files only; imports nothing from the product.

    python -m tools.dev.code_metrics            print a summary
    python -m tools.dev.code_metrics --write    rewrite validation/structure_ratchets.json from the current code

`tests/structure/test_structure_ratchets.py` recomputes these metrics and fails if any recorded list gains an entry,
so the code may get better but not worse. When a list shrinks, run `--write` to lower the record.

Import cycles are counted over module-level imports only (the ones that run when a module is loaded; imports inside
functions and under `if TYPE_CHECKING:` are left out) between product modules. Each cycle is recorded as the import edges
inside it ("a -> b"), so a cycle that shrinks lowers the record and a new or larger cycle adds an entry.
"""
from __future__ import annotations

import argparse
import ast
import json
import re
import subprocess
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
RECORD = ROOT / "validation" / "structure_ratchets.json"

# Top-level module or package -> layer. Imports may point to the same layer or lower.
LAYERS = {
    "core": 0,
    "risk": 1, "pgx": 1, "wellness": 1, "ancestry": 1,
    "econ": 2,
    "report": 3, "interpret": 3,
    "pipeline": 4,
    "analyze": 5, "cli": 5, "genomelens": 5, "serve": 5,
}
OUTSIDE = {"tools", "tests", "scripts", "validation", "setup", "docs", "benchmarks"}
PRODUCT_DIRS = ("core", "risk", "pgx", "wellness", "ancestry", "econ", "report", "interpret", "pipeline", "serve")
PRODUCT_FILES = ("analyze.py", "cli.py", "genomelens.py")

FUNCTION_LIMIT = 300      # lines; functions above this are listed
MODULE_LIMIT = 1500       # lines; modules above this are listed
CONSTANT_NAMES = re.compile(r"^(DISCOUNT(_RATE)?|DEFAULT_DISCOUNT_RATE|R|RATE|WTP(_PER_QALY)?|LAMBDA|VALUE_PER_QALY|THRESHOLD_PER_QALY|"
                            r"PRICE_YEAR|COST_YEAR|TARGET_YEAR|CPI(_U)?(_MEDICAL)?(_TABLE)?)$")


def tracked_python() -> list[str]:
    out = subprocess.run(["git", "ls-files", "*.py"], cwd=ROOT, capture_output=True, text=True, check=True).stdout
    return sorted(p for p in out.split() if (ROOT / p).is_file())


def is_product(path: str) -> bool:
    return path in PRODUCT_FILES or path.split("/", 1)[0] in PRODUCT_DIRS


def top_of(path: str) -> str:
    first = path.split("/", 1)[0]
    return first[:-3] if first.endswith(".py") else first


def module_name(path: str) -> str:
    return ".".join(Path(path).with_suffix("").parts)


MOVED_MARKER = "GENOMELENS-MOVED-MODULE-SHIM"     # core.module_source.MOVED_MODULE_MARKER (not imported: no product)


def alias_targets(paths: list[str]) -> dict[str, str]:
    """Old dotted name -> new dotted name, for every alias file a restructure move left behind."""
    out = {}
    for path in paths:
        text = (ROOT / path).read_text(encoding="utf-8", errors="ignore")
        if MOVED_MARKER not in text:
            continue
        for node in ast.walk(ast.parse(text)):
            if isinstance(node, ast.ImportFrom) and node.module and any(a.asname == "_moved" for a in node.names):
                out[module_name(path)] = node.module + "." + next(a.name for a in node.names if a.asname == "_moved")
    return out


def imported_tops(tree: ast.AST, path: str, aliases: dict[str, str] | None = None) -> set[str]:
    """Top-level names a module imports, including imports inside functions. Relative imports stay in the package.

    An import of an alias (an old module path a restructure move left behind) counts as an import of the module it
    points to, so a lower-layer module cannot reach a higher layer through an alias unnoticed.
    """
    aliases = aliases or {}

    def top(dotted: str) -> str:
        return aliases.get(dotted, dotted).split(".", 1)[0]
    tops = set()
    for node in ast.walk(tree):
        if isinstance(node, ast.Import):
            tops.update(top(a.name) for a in node.names)
        elif isinstance(node, ast.ImportFrom) and node.level == 0 and node.module:
            tops.add(top(node.module))
            tops.update(top(f"{node.module}.{a.name}") for a in node.names
                        if f"{node.module}.{a.name}" in aliases)
    return tops


def _is_type_checking(test: ast.expr) -> bool:
    return (isinstance(test, ast.Name) and test.id == "TYPE_CHECKING") or (
        isinstance(test, ast.Attribute) and test.attr == "TYPE_CHECKING")


def module_level_imports(tree: ast.Module) -> list[ast.Import | ast.ImportFrom]:
    """The imports that run when the module is loaded: the module body and the blocks in it (if, try, with, class),
    not function bodies and not `if TYPE_CHECKING:` (its `else` does run)."""
    out: list[ast.Import | ast.ImportFrom] = []

    def walk(nodes: list) -> None:
        for node in nodes:
            if isinstance(node, ast.FunctionDef | ast.AsyncFunctionDef | ast.Lambda):
                continue
            if isinstance(node, ast.Import | ast.ImportFrom):
                out.append(node)
                continue
            if isinstance(node, ast.If) and _is_type_checking(node.test):
                walk(node.orelse)
                continue
            for field in ("body", "orelse", "finalbody", "handlers"):
                walk(getattr(node, field, None) or [])
    walk(tree.body)
    return out


def import_cycles(paths: list[str], aliases: dict[str, str]) -> list[str]:
    """Module-level import edges ("a -> b") that lie on a cycle between product modules (in PRODUCT_DIRS).

    An import names the deepest product module it reaches (`from econ.x import f` -> `econ.x`; `from econ import x`
    -> `econ.x` when x is a module, else the package `econ`); an alias counts as the module it points to; relative
    imports resolve inside their package. The cycles are the strongly connected components of that graph.
    """
    modules = {}
    for path in paths:
        if path.split("/", 1)[0] in PRODUCT_DIRS:
            name = module_name(path)
            modules[name[:-len(".__init__")] if name.endswith(".__init__") else name] = path

    def resolve(dotted: str) -> str | None:
        dotted = aliases.get(dotted, dotted)
        while dotted and dotted not in modules:
            dotted = dotted.rpartition(".")[0]
        return dotted or None

    graph: dict[str, set[str]] = {}
    for mod, path in modules.items():
        try:
            source = (ROOT / path).read_text(encoding="utf-8")
            tree = ast.parse(source)
        except (SyntaxError, UnicodeDecodeError):
            continue
        if MOVED_MARKER in source:
            continue
        package = mod if path.endswith("__init__.py") else mod.rpartition(".")[0]
        edges = set()
        for node in module_level_imports(tree):
            if isinstance(node, ast.Import):
                names = [a.name for a in node.names]
            else:
                if node.level:
                    parts = package.split(".")
                    base = ".".join(parts[:len(parts) - (node.level - 1)])
                    base = f"{base}.{node.module}" if node.module else base
                else:
                    base = node.module or ""
                names = [base] + [f"{base}.{a.name}" for a in node.names]
            for name in names:
                target = resolve(name)
                if target and target != mod:
                    edges.add(target)
        graph[mod] = edges

    # Tarjan's strongly connected components, iterative (the graph is deep enough to hit the recursion limit).
    index: dict[str, int] = {}
    low: dict[str, int] = {}
    stack: list[str] = []
    on_stack: set[str] = set()
    component_of: dict[str, int] = {}
    counter = 0
    for start in sorted(graph):
        if start in index:
            continue
        work = [(start, iter(sorted(graph[start])))]
        index[start] = low[start] = counter
        counter += 1
        stack.append(start)
        on_stack.add(start)
        while work:
            node, children = work[-1]
            advanced = False
            for child in children:
                if child not in graph:
                    continue
                if child not in index:
                    index[child] = low[child] = counter
                    counter += 1
                    stack.append(child)
                    on_stack.add(child)
                    work.append((child, iter(sorted(graph[child]))))
                    advanced = True
                    break
                if child in on_stack:
                    low[node] = min(low[node], index[child])
            if advanced:
                continue
            work.pop()
            if work:
                low[work[-1][0]] = min(low[work[-1][0]], low[node])
            if low[node] == index[node]:
                while True:
                    member = stack.pop()
                    on_stack.discard(member)
                    component_of[member] = index[node]
                    if member == node:
                        break
    return sorted(f"{a} -> {b}" for a, targets in graph.items() for b in targets
                  if b in component_of and component_of[a] == component_of[b])


def compute() -> dict:
    layer_violations, product_imports_outside, tools_import_tests = set(), set(), set()
    long_functions, long_modules, missing_headers, constant_defs = set(), set(), set(), set()
    over_100 = 0
    paths = tracked_python()
    aliases = alias_targets(paths)
    for path in paths:
        try:
            source = (ROOT / path).read_text(encoding="utf-8")
            tree = ast.parse(source)
        except (SyntaxError, UnicodeDecodeError):
            continue
        if MOVED_MARKER in source:
            continue                  # an alias holds no code; imports OF it are resolved to its target below
        mod, top = module_name(path), top_of(path)
        lines = source.count("\n") + 1 - sum(1 for line in source.split("\n", 6)[:6]
                                              if line.startswith(("# SPDX-", "# Research use only;")))   # the license header does not count
        for imp in imported_tops(tree, path, aliases):
            if top in LAYERS and imp in LAYERS and LAYERS[imp] > LAYERS[top]:
                layer_violations.add(f"{mod} -> {imp}")
            if is_product(path) and imp in {"tools", "tests"}:
                product_imports_outside.add(f"{mod} -> {imp}")
            if top == "tools" and imp == "tests":
                tools_import_tests.add(f"{mod} -> tests")
        if not is_product(path):
            continue
        if lines > MODULE_LIMIT:
            long_modules.add(mod)
        if Path(path).name != "__init__.py" and not ast.get_docstring(tree):
            missing_headers.add(mod)
        for node in ast.walk(tree):
            if isinstance(node, (ast.FunctionDef, ast.AsyncFunctionDef)):
                n = node.end_lineno - node.lineno + 1
                over_100 += n > 100
                if n > FUNCTION_LIMIT:
                    long_functions.add(f"{mod}.{node.name}")
        for node in tree.body:
            targets = node.targets if isinstance(node, ast.Assign) else [node.target] if isinstance(node, ast.AnnAssign) else []
            for t in targets:
                if isinstance(t, ast.Name) and CONSTANT_NAMES.match(t.id):
                    constant_defs.add(f"{mod}.{t.id}")
    return {
        "layer_violations": sorted(layer_violations),
        "import_cycles": import_cycles(paths, aliases),
        "product_imports_tools_or_tests": sorted(product_imports_outside),
        "tools_import_tests": sorted(tools_import_tests),
        "functions_over_300_lines": sorted(long_functions),
        "modules_over_1500_lines": sorted(long_modules),
        "product_modules_without_docstring": sorted(missing_headers),
        "model_constant_definitions": sorted(constant_defs),
        "functions_over_100_lines_count": over_100,
    }


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--write", action="store_true", help="rewrite the ratchet record from the current code")
    args = ap.parse_args()
    metrics = compute()
    for key, value in metrics.items():
        print(f"{key}: {value if isinstance(value, int) else len(value)}")
    if args.write:
        record = {"_what_this_is": "Structural ratchets for the restructure. Lists may only shrink; "
                                   "regenerate with `python -m tools.dev.code_metrics --write` after an improvement.",
                  **metrics}
        RECORD.write_text(json.dumps(record, indent=1) + "\n")
        print(f"wrote {RECORD.relative_to(ROOT)}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
