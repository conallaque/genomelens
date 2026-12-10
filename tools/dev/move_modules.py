# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Move modules to a new home, leaving an alias at each old path (restructure Phases 5 and 6).

Layer: outside the product (developer tooling). Phase 5 moved `econ` modules into subpackages, in batches
(`tools/dev/econ_moves.py`); Phase 6 moves single modules to the layer they belong to (`--module OLD NEW`). For each:

1. `git mv econ/<name>.py econ/<subpackage>/<name>.py` (history follows the file);
2. relative imports in the moved file become absolute, resolved against the module's OLD package, so they name the same
   module as before (a relative import inside a function only fails when that function runs, so all are rewritten);
3. paths computed from `__file__` gain one `.parent` (or `dirname`, or `parents[k+1]`) per level the file moved down, so
   they point where they pointed before. Every `__file__` use must match a known pattern, or the move stops;
4. a shim at the old path makes `econ.<name>` the SAME module object as the new one (`sys.modules` alias), so every
   import, attribute, private name and `mock.patch("econ.<name>.x")` keeps working. The shim imports the new module
   statically, so import-graph tools (`tools/production_reachability.py`, `econ.portfolio_closure`) follow it. A module
   with a `__main__` block keeps working as `python -m econ.<name>`.

    python -m tools.dev.move_modules <batch>            show the plan
    python -m tools.dev.move_modules <batch> --write    move the batch
    python -m tools.dev.move_modules --module OLD NEW --write    move one module (dotted names)

A move to the same directory depth rewrites no path; `tools/dev/path_snapshot.py` must then show the module's
module-level paths are unchanged, because `.parent` now names a different directory.
"""
from __future__ import annotations

import argparse
import ast
import re
import subprocess
from pathlib import Path

from tools.dev.econ_moves import DESCRIPTION, MOVES, ORDER

ROOT = Path(__file__).resolve().parents[2]
from core.module_source import MOVED_MODULE_MARKER as SHIM_MARKER

SHIM = '''"""Moved to `{new_path}` (restructure Phase 5).

This alias keeps `{old}` working: it is the same module object as `{new}`, so imports, attributes and
`mock.patch("{old}.<name>")` all reach the moved code. New code should import `{new}`.
"""
# {marker}
import sys

from {new_pkg} import {name} as _moved

sys.modules[__name__] = _moved
'''

SHIM_MAIN = '''"""Moved to `{new_path}` (restructure Phase 5).

This alias keeps `{old}` working: it is the same module object as `{new}`, so imports, attributes and
`mock.patch("{old}.<name>")` all reach the moved code. New code should import `{new}`.
`python -m {old}` still runs the module's command-line entry point.
"""
# {marker}
import sys

if __name__ == "__main__":
    import runpy
    runpy.run_module("{new}", run_name="__main__", alter_sys=True)
else:
    from {new_pkg} import {name} as _moved

    sys.modules[__name__] = _moved
'''

TOOL_SHIM = '''"""Moved to `{new_path}` (restructure Phase 7).

This alias keeps `{old}` working: it is the same module object as `{new}`, so imports, attributes and
`mock.patch("{old}.<name>")` all reach the moved code. `python -m {old}` and `python {old_file}` still run it.
New code should use `{new}`.
"""
# {marker}
import sys

if __name__ == "__main__":
    import os
    import runpy
    _root = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))   # run by file path: put the repo on the path
    if _root not in sys.path:
        sys.path.insert(0, _root)
    runpy.run_module("{new}", run_name="__main__", alter_sys=True)
else:
    from {new_pkg} import {name} as _moved

    sys.modules[__name__] = _moved
'''


def file_expressions(source: str) -> list[ast.expr]:
    """The outermost expressions that compute something from `__file__`, in source order."""
    out = []
    for node in ast.walk(ast.parse(source)):
        if isinstance(node, (ast.Assign, ast.AnnAssign, ast.Return, ast.Expr, ast.AugAssign)) and node.value is not None:
            if any(isinstance(x, ast.Name) and x.id == "__file__" for x in ast.walk(node.value)):
                out.append(node.value)
    return sorted(out, key=lambda e: (e.lineno, e.col_offset))


def evaluate_paths(source: str, file_path: Path) -> list[str]:
    """Each `__file__` expression evaluated with `__file__` = `file_path` (no module code runs). Where a statement
    needs other names (`sys.path.insert(0, ...)`), its largest sub-expressions that do not are evaluated instead."""
    import os
    import pathlib as _pathlib
    names = {"__file__": str(file_path), "Path": _pathlib.Path, "pathlib": _pathlib, "os": os, "_os": os, "str": str}

    def uses_file(node):
        return any(isinstance(x, ast.Name) and x.id == "__file__" for x in ast.walk(node))

    def values(expr):
        free = {x.id for x in ast.walk(expr) if isinstance(x, ast.Name)} - set(names)
        if not free:
            try:
                return [str(eval(compile(ast.Expression(expr), "<path>", "eval"), dict(names)))]
            except Exception as exc:                           # pragma: no cover - reported, not hidden
                return [f"<error {exc!r}: {ast.unparse(expr)[:80]}>"]
        children = [c.value if isinstance(c, ast.keyword) else c for c in ast.iter_child_nodes(expr)]
        parts = [v for child in children if isinstance(child, ast.expr) and uses_file(child)
                 for v in values(child)]
        return parts or [f"<needs {sorted(free)}: {ast.unparse(expr)[:80]}>"]
    return [v for expr in file_expressions(source) for v in values(expr)]


# `Path(__file__).resolve()` followed by `.parent` (one or more) or `.parents[k]`: one pass, so a rewritten path is never
# matched again. Each gains `depth` levels and is written as `.parents[k]`.
FILE_PATH = re.compile(r"(Path\(__file__\)\.resolve\(\))(?:((?:\.parent(?!s))+)|\.parents\[(\d+)\])")


def old_path(old: str) -> Path:
    return ROOT.joinpath(*old.split(".")).with_suffix(".py")


def new_name(old: str) -> str:
    return f"econ.{MOVES[old]}.{old.rsplit('.', 1)[1]}"


def new_path(old: str) -> Path:
    return ROOT.joinpath(*new_name(old).split(".")).with_suffix(".py")


def absolute_imports(source: str, old: str) -> tuple[str, int]:
    """Rewrite every relative import, resolved against the module's old package."""
    tree = ast.parse(source)
    package = old.rsplit(".", 1)[0]
    lines = source.splitlines(keepends=True)
    nodes = sorted((n for n in ast.walk(tree) if isinstance(n, ast.ImportFrom) and n.level), key=lambda n: -n.lineno)
    for node in nodes:
        base = package.split(".")
        if node.level > 1:
            base = base[:-(node.level - 1)]
        target = ".".join(base + ([node.module] if node.module else []))
        line = lines[node.lineno - 1]
        head = re.compile(r"from\s+\.+([\w.]*)\s+import\b")
        m = head.search(line, node.col_offset)
        assert m and m.start() == node.col_offset, (old, node.lineno, line)
        lines[node.lineno - 1] = line[:m.start()] + f"from {target} import" + line[m.end():]
    out = "".join(lines)
    assert not [n for n in ast.walk(ast.parse(out)) if isinstance(n, ast.ImportFrom) and n.level], old
    return out, len(nodes)


#: `Path(__file__)` followed directly by `.parent` (no `.resolve()`).
FILE_PATH_UNRESOLVED = re.compile(r"(Path\(__file__\))((?:\.parent(?!s))+)")
#: `__file__.rsplit("/tools/", 1)[0]` is the repository root from anywhere under tools/: unchanged by a move within it.
TOOLS_ROOT_SPLIT = re.compile(r"""__file__\.rsplit\(["']/tools/["'], 1\)\[0\]""")


def deeper_paths(source: str, old: str, depth: int, within_tools: bool = False) -> tuple[str, int]:
    """Every path computed from `__file__` gains `depth` levels."""
    total = source.count("__file__")

    def parents(m):
        levels = m.group(2).count(".parent") if m.group(2) else int(m.group(3)) + 1
        return f"{m.group(1)}.parents[{levels + depth - 1}]"
    source, done = FILE_PATH.subn(parents, source)

    def parents_unresolved(m):
        return f"{m.group(1)}.parents[{m.group(2).count('.parent') + depth - 1}]"
    source, n = FILE_PATH_UNRESOLVED.subn(parents_unresolved, source)
    done += n
    if within_tools:
        done += len(TOOLS_ROOT_SPLIT.findall(source))

    def dirnames(m):
        text = m.group(0)
        prefix = "_os" if text.startswith("_os") else "os"
        return f"{prefix}.path.dirname(" * depth + text + ")" * depth
    source, n = re.subn(r"(?:_?os\.path\.dirname\()+(?:_?os\.path\.abspath\()?__file__\)+", dirnames, source)
    done += n
    if done != total:
        raise SystemExit(f"{old}: {total} uses of __file__, {done} matched a known pattern; fix by hand")
    return source, done


# Phase 6 moves cross packages: the old package may not be loaded yet, and registering a dotted name whose parent
# package is not loaded would leave the parent without the attribute. Register only when it is.
ALIAS_HEADER_CROSS = (
    "# Restructure Phase 6: `{old}` (the old name) is an alias of this module; registering it before anything else\n"
    "# runs keeps an import of the old name that happens while this module loads (an import cycle) working as before.\n"
    "import sys as _sys  # noqa: E402\n"
    "if __name__ != \"__main__\" and \"{pkg}\" in _sys.modules:   # as a script it stays a separate copy, as before\n"
    "    _sys.modules[\"{old}\"] = _sys.modules[__name__]\n"
    "    setattr(_sys.modules[\"{pkg}\"], \"{leaf}\", _sys.modules[__name__])\n"
)

ALIAS_HEADER = (
    "# Restructure Phase 5: `{old}` (the old name) is an alias of this module; registering it before anything else\n"
    "# runs keeps an import of the old name that happens while this module loads (an import cycle) working as before.\n"
    "import sys as _sys  # noqa: E402\n"
    "if __name__ != \"__main__\":   # run as a script, it stays a separate copy, as before\n"
    "    _sys.modules[\"{old}\"] = _sys.modules[__name__]\n"
    "    setattr(_sys.modules[\"{pkg}\"], \"{leaf}\", _sys.modules[__name__])\n"
)


def add_alias_header(source: str, old: str, template: str = ALIAS_HEADER) -> str:
    """Insert the alias header after the module docstring and any `from __future__` imports."""
    if template.splitlines()[0].format(old=old) in source:
        return source
    tree = ast.parse(source)
    after = 0
    for node in tree.body:
        is_doc = isinstance(node, ast.Expr) and isinstance(node.value, ast.Constant) and isinstance(node.value.value, str)
        is_future = isinstance(node, ast.ImportFrom) and node.module == "__future__"
        if (is_doc and node is tree.body[0]) or is_future:
            after = node.end_lineno
        else:
            break
    lines = source.splitlines(keepends=True)
    header = template.format(old=old, pkg=old.rsplit(".", 1)[0], leaf=old.rsplit(".", 1)[1])
    return "".join(lines[:after]) + header + "".join(lines[after:])


def plan(batch: str):
    mods = [m for m, pkg in MOVES.items() if pkg == batch]
    assert mods, f"no modules in batch {batch!r}; batches: {', '.join(ORDER)}"
    for m in mods:
        assert old_path(m).is_file(), f"{m}: {old_path(m)} is not a file"
    todo = [m for m in mods if SHIM_MARKER not in old_path(m).read_text()]
    assert todo, f"batch {batch!r} is already moved"
    return todo


def write(batch: str, mods: list[str]) -> None:
    depth = len(batch.split("."))
    parts = batch.split(".")
    for k in range(1, len(parts) + 1):               # package __init__ files, outermost first
        sub = ".".join(parts[:k])
        init = ROOT.joinpath("econ", *parts[:k], "__init__.py")
        if not init.exists():
            init.parent.mkdir(parents=True, exist_ok=True)
            init.write_text(f'"""{DESCRIPTION[sub]}"""\n', encoding="utf-8")
            subprocess.run(["git", "add", str(init)], cwd=ROOT, check=True)
    for m in mods:
        src, dst = old_path(m), new_path(m)
        subprocess.run(["git", "mv", str(src), str(dst)], cwd=ROOT, check=True)
        text = dst.read_text(encoding="utf-8")
        text, n_rel = absolute_imports(text, m)
        text, n_path = deeper_paths(text, m, depth)
        text = add_alias_header(text, m)
        dst.write_text(text, encoding="utf-8")
        has_main = bool(re.search(r"^if __name__ == [\"']__main__[\"']", text, re.M))
        new = new_name(m)
        shim = (SHIM_MAIN if has_main else SHIM).format(
            old=m, new=new, new_pkg=new.rsplit(".", 1)[0], name=new.rsplit(".", 1)[1],
            new_path=dst.relative_to(ROOT).as_posix(), marker=SHIM_MARKER)
        src.write_text(shim, encoding="utf-8")
        subprocess.run(["git", "add", str(src), str(dst)], cwd=ROOT, check=True)
        print(f"  {m} -> {new}  (relative imports {n_rel}, __file__ paths {n_path}{', main' if has_main else ''})")
        repoint_path_literals(src.relative_to(ROOT).as_posix(), dst.relative_to(ROOT).as_posix())


def move_one(old: str, new: str, package_doc: str = "", tool: bool = False) -> None:
    """Move one module from dotted name `old` to dotted name `new` (Phase 6: across packages; Phase 7: tools)."""
    src = old_path(old)
    dst = ROOT.joinpath(*new.split(".")).with_suffix(".py")
    assert src.is_file() and SHIM_MARKER not in src.read_text(), f"{old} is not a module to move"
    assert not dst.exists(), f"{dst} exists"
    depth = len(new.split(".")) - len(old.split("."))
    assert depth >= 0, "moving a module up the directory tree is not supported"
    init = dst.parent / "__init__.py"
    if not init.exists():
        assert package_doc, f"{dst.parent} is a new package: give it a docstring"
        init.parent.mkdir(parents=True, exist_ok=True)
        init.write_text(f'"""{package_doc}"""\n', encoding="utf-8")
        subprocess.run(["git", "add", str(init)], cwd=ROOT, check=True)
    original = src.read_text(encoding="utf-8")
    text, n_rel = absolute_imports(original, old)
    n_path = 0
    if depth:
        text, n_path = deeper_paths(text, old, depth, within_tools=tool)
    before, after = evaluate_paths(original, src), evaluate_paths(text, dst)
    if before != after:
        raise SystemExit(f"{old}: a path computed from __file__ would change: {before} -> {after}")
    subprocess.run(["git", "mv", str(src), str(dst)], cwd=ROOT, check=True)
    text = add_alias_header(text, old, ALIAS_HEADER_CROSS).replace(
        "Restructure Phase 5", "Restructure Phase 7" if tool else "Restructure Phase 6", 1)
    dst.write_text(text, encoding="utf-8")
    has_main = bool(re.search(r"^if __name__ == [\"']__main__[\"']", text, re.M))
    template = TOOL_SHIM if tool else (SHIM_MAIN if has_main else SHIM)
    shim = template.format(
        old=old, new=new, new_pkg=new.rsplit(".", 1)[0], name=new.rsplit(".", 1)[1],
        new_path=dst.relative_to(ROOT).as_posix(), old_file=src.relative_to(ROOT).as_posix(),
        marker=SHIM_MARKER).replace("(restructure Phase 5)", "(restructure Phase 6)", 1)
    src.write_text(shim, encoding="utf-8")
    subprocess.run(["git", "add", str(src), str(dst)], cwd=ROOT, check=True)
    uses = text.count("__file__") - ALIAS_HEADER_CROSS.count("__file__")
    print(f"  {old} -> {new}  (relative imports {n_rel}, __file__ paths rewritten {n_path}, "
          f"__file__ uses {uses}{', main' if has_main else ''}; paths checked: {len(after)})")
    for value in after:
        if value.startswith("<"):
            print(f"      CHECK BY HAND: {value}")
    repoint_path_literals(src.relative_to(ROOT).as_posix(), dst.relative_to(ROOT).as_posix())


def repoint_path_literals(old_rel: str, new_rel: str) -> None:
    """Tests and tools that name the module's FILE (to read or mutate its text) must name the real file, not the alias.

    Two spellings change in `tests/` and `tools/`: the literal `"econ/<name>.py"` (optionally followed by `::` or `:`)
    and the joined `"econ" / "<name>.py"`. Other spellings are found by running the suite with the shim-read watcher.
    """
    rx = re.compile(r"""(["'])""" + re.escape(old_rel) + r"""(?=(?:::|:|\1))""")
    leaf = old_rel.rsplit("/", 1)[1]
    old_top = old_rel.split("/")[0]
    joined = re.compile('"' + re.escape(old_top) + r'"(\s*/\s*)"' + re.escape(leaf) + '"')
    new_parts = new_rel.split("/")

    def join_new(m):
        return f'"{new_parts[0]}"' + "".join(m.group(1) + f'"{part}"' for part in new_parts[1:])
    files = subprocess.run(["git", "grep", "-l", "-e", old_rel, "-e", f'"{leaf}"', "--", "tests", "tools"], cwd=ROOT,
                           capture_output=True, text=True).stdout.split()
    for rel in files:
        if rel.startswith("tools/dev/") or not rel.endswith(".py"):
            continue
        p = ROOT / rel
        text = p.read_text(encoding="utf-8")
        # A literal on an `assert` line is usually EXPECTED TEXT (a product string naming the file), not a path to
        # read; rewriting it could also turn an absence check (`not in`) vacuous. Those lines are left alone.
        lines = text.splitlines(keepends=True)
        n = 0
        for i, line in enumerate(lines):
            if "assert" not in line:
                lines[i], k = rx.subn(lambda m: m.group(1) + new_rel, line)
                lines[i], k2 = joined.subn(join_new, lines[i])
                n += k + k2
        new = "".join(lines)
        if n:
            p.write_text(new, encoding="utf-8")
            subprocess.run(["git", "add", rel], cwd=ROOT, check=True)
            print(f"      {rel}: {n} path literal(s) -> {new_rel}")


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("batch", nargs="?", choices=ORDER)
    ap.add_argument("--module", nargs=2, metavar=("OLD", "NEW"))
    ap.add_argument("--tools-group", help="move one group of tools/dev/tool_groups.py into tools/<group>/")
    ap.add_argument("--package-doc", default="", help="docstring for a new destination package")
    ap.add_argument("--write", action="store_true")
    args = ap.parse_args(argv)
    if args.tools_group:
        from tools.dev.tool_groups import DESCRIPTION as TOOL_DOC, GROUPS as TOOL_GROUPS
        for name in TOOL_GROUPS[args.tools_group]:
            old = f"tools.{name}"
            if SHIM_MARKER in old_path(old).read_text(encoding="utf-8"):
                continue                                   # already moved
            if args.tools_group == "dev" and name in ("code_metrics",):
                continue
            print(f"{old} -> tools.{args.tools_group}.{name}")
            if args.write:
                move_one(old, f"tools.{args.tools_group}.{name}", TOOL_DOC[args.tools_group], tool=True)
        return 0
    if args.module:
        old, new = args.module
        print(f"{old} -> {new}")
        if args.write:
            move_one(old, new, args.package_doc)
        return 0
    mods = plan(args.batch)
    for m in mods:
        print(f"{m} -> {new_name(m)}")
    if args.write:
        write(args.batch, mods)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
