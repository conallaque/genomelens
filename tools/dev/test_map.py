# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Which tests exercise which module (restructure Phase 8).

Layer: outside the product (developer tooling). Tests stay where they are (`tests/unit/` is flat); this map is how to
find the ones for a module. A test file counts for a module when it imports it, directly or through an alias left at
an old path by the restructure (`econ.health_economics` counts for `econ.totals.health_economics`).

    python -m tools.dev.test_map econ.totals.health_economics    the test files that import one module
    python -m tools.dev.test_map --package econ                  per module of a package: how many test files
    python -m tools.dev.test_map --untested                      product modules no test file imports
"""
from __future__ import annotations

import argparse
import ast
from pathlib import Path

from tools.dev.code_metrics import PRODUCT_DIRS, PRODUCT_FILES, alias_targets, module_name, tracked_python

ROOT = Path(__file__).resolve().parents[2]


def imported_modules(tree: ast.AST) -> set[str]:
    out = set()
    for node in ast.walk(tree):
        if isinstance(node, ast.Import):
            out.update(a.name for a in node.names)
        elif isinstance(node, ast.ImportFrom) and node.level == 0 and node.module:
            out.add(node.module)
            out.update(f"{node.module}.{a.name}" for a in node.names)
    return out


def build() -> dict[str, set[str]]:
    """Product module -> test files that import it."""
    paths = tracked_python()
    aliases = alias_targets(paths)
    modules = {module_name(p) for p in paths
               if (p in PRODUCT_FILES or p.split("/", 1)[0] in PRODUCT_DIRS) and module_name(p) not in aliases
               and not p.endswith("__init__.py")}           # packages: their modules are listed instead
    out: dict[str, set[str]] = {m: set() for m in modules}
    for p in paths:
        if not p.startswith("tests/"):
            continue
        try:
            tree = ast.parse((ROOT / p).read_text(encoding="utf-8"))
        except (SyntaxError, UnicodeDecodeError):
            continue
        for name in imported_modules(tree):
            name = aliases.get(name, name)
            if name in out:
                out[name].add(p)
    return out


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("module", nargs="?")
    ap.add_argument("--package")
    ap.add_argument("--untested", action="store_true")
    args = ap.parse_args(argv)
    mapping = build()
    if args.module:
        name = alias_targets(tracked_python()).get(args.module, args.module)
        if name not in mapping:
            print(f"{args.module}: not a product module")
            return 1
        if name != args.module:
            print(f"({args.module} is an alias of {name})")
        for f in sorted(mapping[name]):
            print(f)
        print(f"{len(mapping[name])} test files import {name}")
        return 0
    if args.package:
        for m in sorted(k for k in mapping if k == args.package or k.startswith(args.package + ".")):
            print(f"{len(mapping[m]):4d}  {m}")
        return 0
    if args.untested:
        for m in sorted(k for k, v in mapping.items() if not v):
            print(m)
        print(f"{sum(1 for v in mapping.values() if not v)} of {len(mapping)} product modules are imported by no test file "
              "(some are exercised only through the modules that import them)")
        return 0
    ap.print_help()
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
