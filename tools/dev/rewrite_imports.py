# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Restructure Phase 9: point import statements at the modules' real homes instead of the aliases at old paths.

Layer: outside the product (developer tooling). Rewrites IMPORT STATEMENTS ONLY, in product code and `tools/` (tests
keep the old names, which the aliases serve). String literals are never touched: some are output (producer paths in
the payload, `"delegated_to": "econ.gateway"`, gate names), and a check that matches module names in strings is
updated by hand in the same commit. The same module object is imported either way, so behavior cannot change; what
changes is that a reader sees where the code lives.

    from econ.health_economics import X       ->  from econ.totals.health_economics import X
    from econ import health_economics as he   ->  from econ.totals import health_economics as he
    import econ.health_economics as he        ->  import econ.totals.health_economics as he
    from econ import a, b    (a, b in different subpackages)  ->  one statement per subpackage

    python -m tools.dev.rewrite_imports            show what would change
    python -m tools.dev.rewrite_imports --write    rewrite
"""
from __future__ import annotations

import argparse
import ast
import re
from pathlib import Path

from tools.dev.code_metrics import MOVED_MARKER, PRODUCT_DIRS, PRODUCT_FILES, alias_targets, tracked_python

ROOT = Path(__file__).resolve().parents[2]


def in_scope(path: str) -> bool:
    return path in PRODUCT_FILES or path.split("/", 1)[0] in (*PRODUCT_DIRS, "tools")


def rewrite(source: str, aliases: dict[str, str]) -> tuple[str, int, list[str]]:
    """(new source, statements rewritten, statements left for a hand edit)."""
    tree = ast.parse(source)
    lines = source.splitlines(keepends=True)
    edits = []                                   # (lineno, end_lineno, col, new_text) for whole statements
    token_edits = []                             # (lineno, old_text, new_text) within one line
    skipped = []
    for node in ast.walk(tree):
        if isinstance(node, ast.ImportFrom) and node.level == 0 and node.module:
            if node.module in aliases:
                token_edits.append((node.lineno, node.col_offset, f"from {node.module} ", f"from {aliases[node.module]} "))
                continue
            moved = {a.name: aliases[f"{node.module}.{a.name}"] for a in node.names
                     if f"{node.module}.{a.name}" in aliases}
            if not moved:
                continue
            parents = {target.rsplit(".", 1)[0] for target in moved.values()}
            leaves_same = all(target.rsplit(".", 1)[1] == name for name, target in moved.items())
            if len(moved) == len(node.names) and len(parents) == 1 and leaves_same:
                token_edits.append((node.lineno, node.col_offset, f"from {node.module} ", f"from {parents.pop()} "))
                continue
            segment = "".join(lines[node.lineno - 1:node.end_lineno])
            if "#" in segment or not leaves_same:
                skipped.append(f"line {node.lineno}: {ast.unparse(node)}")
                continue
            indent = lines[node.lineno - 1][:node.col_offset]
            groups: dict[str, list[ast.alias]] = {}
            for a in node.names:
                target = moved.get(a.name)
                groups.setdefault(target.rsplit(".", 1)[0] if target else node.module, []).append(a)
            text = "".join(f"{indent}from {pkg} import "
                           + ", ".join(a.name + (f" as {a.asname}" if a.asname else "") for a in names) + "\n"
                           for pkg, names in groups.items())
            edits.append((node.lineno, node.end_lineno, text))
        elif isinstance(node, ast.Import):
            for a in node.names:
                if a.name in aliases:
                    if not a.asname:
                        skipped.append(f"line {node.lineno}: import {a.name} (without `as`: attribute uses would move)")
                        continue
                    token_edits.append((node.lineno, node.col_offset, f"import {a.name} as ", f"import {aliases[a.name]} as "))
    count = len(edits) + len(token_edits)
    for lineno, col, old, new in sorted(token_edits, reverse=True):
        line = lines[lineno - 1]
        at = line.find(old, col)
        if at < 0:                               # `from x  import` with odd spacing: fall back to a regex
            rx = re.compile(re.escape(old.strip()).replace(r"\ ", r"\s+") + r"\s")
            m = rx.search(line, col)
            assert m, (lineno, old, line)
            lines[lineno - 1] = line[:m.start()] + new + line[m.end():]
        else:
            lines[lineno - 1] = line[:at] + new + line[at + len(old):]
    for lineno, end, text in sorted(edits, reverse=True):
        lines[lineno - 1:end] = [text]
    return "".join(lines), count, skipped


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--write", action="store_true")
    args = ap.parse_args(argv)
    paths = tracked_python()
    aliases = alias_targets(paths)
    total, files, skipped_all = 0, 0, []
    for path in paths:
        if not in_scope(path):
            continue
        source = (ROOT / path).read_text(encoding="utf-8")
        if MOVED_MARKER in source:
            continue
        new, count, skipped = rewrite(source, aliases)
        skipped_all += [f"{path} {s}" for s in skipped]
        if count:
            compile(new, path, "exec")
            total += count
            files += 1
            if args.write:
                (ROOT / path).write_text(new, encoding="utf-8")
    print(f"{total} import statements in {files} files {'rewritten' if args.write else 'would be rewritten'}")
    for s in skipped_all:
        print("  left for a hand edit:", s)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
