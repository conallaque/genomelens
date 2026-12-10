# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Import surface of a module: every name other code reads from it, and every place that patches it.

Layer: outside the product (developer tooling). Used before and after a move: a module that becomes a re-export shim
must still provide every name callers use, and a test that patches a name on the shim no longer reaches code that moved
(a patch applies only where the name is looked up).

    python -m tools.dev.import_surface report.renderers            list the names used and the patch sites
    python -m tools.dev.import_surface report.renderers --check    import the module; exit 1 if a used name is missing
"""
from __future__ import annotations

import argparse
import ast
import importlib
import re
import subprocess
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]


def tracked_python() -> list[str]:
    out = subprocess.run(["git", "ls-files", "*.py"], cwd=ROOT, capture_output=True, text=True, check=True).stdout
    return [p for p in out.split() if (ROOT / p).is_file()]


def _dotted(node) -> str | None:
    parts = []
    while isinstance(node, ast.Attribute):
        parts.append(node.attr)
        node = node.value
    if isinstance(node, ast.Name):
        return ".".join([node.id, *reversed(parts)])
    return None


def _binds_target(node, module, parent, leaf) -> set[str]:
    """Names this import statement binds to `module` itself."""
    if isinstance(node, ast.ImportFrom) and node.level == 0 and node.module == parent:
        return {a.asname or a.name for a in node.names if a.name == leaf}
    if isinstance(node, ast.Import):
        return {a.asname or module for a in node.names if a.name == module}
    return set()


def _alias_scopes(tree, module, parent, leaf, used, path):
    """(scope, alias names) pairs. An alias imported inside a function counts only in that function, so the same
    short name bound to another module elsewhere in the file is not mistaken for this one."""
    for node in ast.walk(tree):
        if isinstance(node, ast.ImportFrom) and node.level == 0 and node.module == module:
            for a in node.names:
                used.setdefault(a.name, set()).add(path)
    top = set()
    for node in tree.body:
        top |= _binds_target(node, module, parent, leaf)
    if top:
        yield tree, top
    for fn in ast.walk(tree):
        if isinstance(fn, (ast.FunctionDef, ast.AsyncFunctionDef)):
            local = set()
            for node in ast.walk(fn):
                local |= _binds_target(node, module, parent, leaf)
            if local - top:
                yield fn, local - top


def surface(module: str) -> tuple[dict[str, set[str]], list[str]]:
    """Names read from `module` (name -> files) and patch sites ("file:line: text")."""
    parent, _, leaf = module.rpartition(".")
    used: dict[str, set[str]] = {}
    patches: list[str] = []
    string_rx = re.compile(re.escape(module) + r"\.([A-Za-z_]\w*)")
    for path in tracked_python():
        if path == module.replace(".", "/") + ".py":
            continue
        try:
            tree = ast.parse((ROOT / path).read_text(encoding="utf-8"))
        except (SyntaxError, UnicodeDecodeError):
            continue
        for scope, aliases in _alias_scopes(tree, module, parent, leaf, used, path):
            for node in ast.walk(scope):
                if isinstance(node, ast.Attribute):
                    if _dotted(node.value) in aliases:
                        used.setdefault(node.attr, set()).add(path)
                elif isinstance(node, ast.Call):
                    fn = _dotted(node.func) or ""
                    first = node.args[0] if node.args else None
                    if fn.endswith(("setattr", "patch.object")) and first is not None and _dotted(first) in aliases:
                        patches.append(f"{path}:{node.lineno}: {ast.unparse(node)[:120]}")
        for node in ast.walk(tree):
            if isinstance(node, ast.Call) and (_dotted(node.func) or "").endswith(("patch", "setattr")) and node.args:
                first = node.args[0]
                if isinstance(first, ast.Constant) and isinstance(first.value, str) and string_rx.match(first.value):
                    used.setdefault(string_rx.match(first.value).group(1), set()).add(path)
                    patches.append(f"{path}:{node.lineno}: {ast.unparse(node)[:120]}")
    return used, patches


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("module")
    ap.add_argument("--check", action="store_true")
    args = ap.parse_args(argv)
    used, patches = surface(args.module)
    print(f"{len(used)} names read from {args.module} by other files")
    print(f"{len(patches)} patch sites or dotted strings:")
    for p in patches:
        print("  " + p)
    if args.check:
        mod = importlib.import_module(args.module)
        missing = sorted(n for n in used if not hasattr(mod, n))
        if missing:
            print("MISSING: " + ", ".join(f"{n} (used in {sorted(used[n])[0]})" for n in missing))
            return 1
        print(f"ok: {args.module} provides all {len(used)} names")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
