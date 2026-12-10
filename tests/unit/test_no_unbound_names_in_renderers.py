# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Catch NameError-at-render before a user's report loses a section.

`_render_genetic_longevity` read a free variable `advanced` that no enclosing
scope provided. It raised NameError, the whole bloodwork page was swallowed by
a try/except, and because biological age is read out of that same `advanced`
block the summary reported "the supplied labs did not cover the nine markers
PhenoAge requires" -- a data problem, for what was a one-line scope bug.

A unit test per renderer would not have caught it; the call is inside an f-string
in one branch. Static scope analysis does, for every function at once.
"""
import ast
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parent.parent.parent
MODULES = sorted(
    p for p in list((ROOT / "wellness").glob("*.py"))
             + list((ROOT / "report").rglob("*.py"))
             + [ROOT / "core" / "format.py"]            # was report/format.py (restructure Phase 6)
    if p.name != "__init__.py"
    and "GENOMELENS-MOVED-MODULE-SHIM" not in p.read_text(errors="ignore"))   # an alias holds no code

#: Names that are legitimately global in these modules.
_ALLOWED_GLOBALS = None      # resolved per-module from module-level bindings


def _module_level_names(tree: ast.Module) -> set[str]:
    out = set()
    for n in tree.body:
        if isinstance(n, (ast.FunctionDef, ast.AsyncFunctionDef, ast.ClassDef)):
            out.add(n.name)
        elif isinstance(n, (ast.Import, ast.ImportFrom)):
            for a in n.names:
                out.add((a.asname or a.name).split(".")[0])
        elif isinstance(n, ast.Assign):
            for t in n.targets:
                out.update(x.id for x in ast.walk(t)
                           if isinstance(x, ast.Name))
        elif isinstance(n, (ast.AnnAssign, ast.AugAssign)):
            out.update(x.id for x in ast.walk(n.target)
                       if isinstance(x, ast.Name))
        elif isinstance(n, (ast.If, ast.Try)):
            for sub in ast.walk(n):
                if isinstance(sub, (ast.Import, ast.ImportFrom)):
                    for a in sub.names:
                        out.add((a.asname or a.name).split(".")[0])
                elif isinstance(sub, (ast.FunctionDef, ast.ClassDef)):
                    out.add(sub.name)
                elif isinstance(sub, ast.Assign):
                    for t in sub.targets:
                        out.update(x.id for x in ast.walk(t)
                                   if isinstance(x, ast.Name))
    return out


def _bound_in(fn) -> set[str]:
    bound = {a.arg for a in fn.args.args} | {a.arg for a in fn.args.kwonlyargs}
    bound |= {a.arg for a in fn.args.posonlyargs}
    if fn.args.vararg:
        bound.add(fn.args.vararg.arg)
    if fn.args.kwarg:
        bound.add(fn.args.kwarg.arg)
    for n in ast.walk(fn):
        if isinstance(n, ast.Name) and isinstance(n.ctx, ast.Store):
            bound.add(n.id)
        elif isinstance(n, (ast.FunctionDef, ast.AsyncFunctionDef,
                            ast.ClassDef)) and n is not fn:
            bound.add(n.name)
            if isinstance(n, (ast.FunctionDef, ast.AsyncFunctionDef)):
                bound |= {a.arg for a in n.args.args}
        elif isinstance(n, (ast.Import, ast.ImportFrom)):
            for a in n.names:
                bound.add((a.asname or a.name).split(".")[0])
        elif isinstance(n, ast.ExceptHandler) and n.name:
            bound.add(n.name)
        elif isinstance(n, (ast.comprehension,)):
            bound.update(x.id for x in ast.walk(n.target)
                         if isinstance(x, ast.Name))
        elif isinstance(n, ast.Global):
            bound.update(n.names)
    return bound


def _scope_bindings(node) -> set[str]:
    """Names bound directly in this function's own scope."""
    bound = set()
    a = node.args
    for grp in (a.posonlyargs, a.args, a.kwonlyargs):
        bound |= {x.arg for x in grp}
    if a.vararg:
        bound.add(a.vararg.arg)
    if a.kwarg:
        bound.add(a.kwarg.arg)

    def walk_own(n):
        """Walk without descending into nested function/class scopes."""
        for child in ast.iter_child_nodes(n):
            if isinstance(child, (ast.FunctionDef, ast.AsyncFunctionDef,
                                  ast.ClassDef)):
                bound.add(child.name)
                continue                      # its interior is its own scope
            if isinstance(child, ast.Lambda):
                continue
            if isinstance(child, ast.Name) and isinstance(child.ctx, ast.Store):
                bound.add(child.id)
            elif isinstance(child, (ast.Import, ast.ImportFrom)):
                for al in child.names:
                    bound.add((al.asname or al.name).split(".")[0])
            elif isinstance(child, ast.ExceptHandler) and child.name:
                bound.add(child.name)
            elif isinstance(child, ast.Global):
                bound.update(child.names)
            elif isinstance(child, ast.Nonlocal):
                bound.update(child.names)
            walk_own(child)
    walk_own(node)
    return bound


def _check(node, enclosing: set[str], problems: list, fname: str):
    """Recurse with the LEXICAL scope chain, which is the whole point.

    The first version of this scanner flagged 19 modules. Every one was a
    closure reading a local of its enclosing function -- ordinary Python, and
    the scanner's fault, not the code's. The defect it was written for lived
    in a TOP-LEVEL function, where there is no enclosing scope to supply the
    name.
    """
    own = _scope_bindings(node) | enclosing

    def walk_loads(n):
        for child in ast.iter_child_nodes(n):
            if isinstance(child, (ast.FunctionDef, ast.AsyncFunctionDef)):
                _check(child, own, problems, fname)
                continue
            if isinstance(child, ast.Lambda):
                lam = set()
                for grp in (child.args.posonlyargs, child.args.args,
                            child.args.kwonlyargs):
                    lam |= {x.arg for x in grp}
                _check_lambda(child, own | lam, problems, fname)
                continue
            if isinstance(child, ast.ClassDef):
                continue
            if isinstance(child, (ast.ListComp, ast.SetComp, ast.DictComp,
                                  ast.GeneratorExp)):
                comp = set()
                for gen in child.generators:
                    comp |= {x.id for x in ast.walk(gen.target)
                             if isinstance(x, ast.Name)}
                _check_lambda(child, own | comp, problems, fname)
                continue
            if isinstance(child, ast.Name) and isinstance(child.ctx, ast.Load):
                if child.id not in own:
                    problems.append(f"{fname}:{child.lineno} "
                                    f"{node.name}() reads unbound "
                                    f"{child.id!r}")
            walk_loads(child)
    walk_loads(node)


def _check_lambda(node, scope: set[str], problems: list, fname: str):
    """Flat check over a lambda or comprehension body.

    Nested binders inside it -- `sorted(..., key=lambda kv: -kv[1])` written
    inside a comprehension -- contribute their own parameters, so collect
    every binder in the subtree before checking loads. Without this the inner
    lambda's `kv` reads as unbound, which is how the second draft of this
    scanner flagged three innocent sort keys.
    """
    scope = set(scope)
    for child in ast.walk(node):
        if isinstance(child, ast.Lambda):
            for grp in (child.args.posonlyargs, child.args.args,
                        child.args.kwonlyargs):
                scope |= {x.arg for x in grp}
        elif isinstance(child, (ast.ListComp, ast.SetComp, ast.DictComp,
                                ast.GeneratorExp)):
            for gen in child.generators:
                scope |= {x.id for x in ast.walk(gen.target)
                          if isinstance(x, ast.Name)}
        elif isinstance(child, ast.Name) and isinstance(child.ctx, ast.Store):
            scope.add(child.id)
    for child in ast.walk(node):
        if isinstance(child, ast.Name) and isinstance(child.ctx, ast.Load):
            if child.id not in scope:
                problems.append(f"{fname}:{child.lineno} lambda/comprehension "
                                f"reads unbound {child.id!r}")


@pytest.mark.parametrize("path", MODULES, ids=lambda p: p.name)
def test_no_function_reads_an_unbound_name(path):
    """Every name a function reads must be a parameter, a local, a name from
    an ENCLOSING function scope, or a module-level binding. Anything else is a
    NameError waiting for the branch that reaches it."""
    import builtins
    tree = ast.parse(path.read_text())
    globals_ = (_module_level_names(tree) | set(dir(builtins))
                | {"__file__", "__name__", "__doc__", "__package__"})
    problems: list[str] = []
    for fn in tree.body:
        if isinstance(fn, (ast.FunctionDef, ast.AsyncFunctionDef)):
            _check(fn, globals_, problems, path.name)
        elif isinstance(fn, ast.ClassDef):
            for m in fn.body:
                if isinstance(m, (ast.FunctionDef, ast.AsyncFunctionDef)):
                    _check(m, globals_, problems, path.name)
    assert not problems, "\n  ".join([""] + problems)


def test_the_scanner_catches_the_bug_it_was_written_for():
    """Vacuity guard: reconstruct the exact defect and confirm it is flagged.

    `_render_genetic_longevity(gl)` read a free name `advanced` supplied by no
    scope. If the scanner stops catching that, it is decoration.
    """
    import builtins
    src = ("def _render_genetic_longevity(gl):\n"
           "    return f'{_phenotype_clause(advanced)}'\n")
    tree = ast.parse(src)
    problems: list[str] = []
    _check(tree.body[0], set(dir(builtins)) | {"_phenotype_clause"},
           problems, "synthetic.py")
    assert problems and "advanced" in problems[0], problems


def test_the_scanner_does_not_flag_an_ordinary_closure():
    """The first version flagged 19 modules on exactly this pattern."""
    import builtins
    src = ("def outer(items):\n"
           "    total = 0\n"
           "    def inner(x):\n"
           "        return x + total\n"
           "    return [inner(i) for i in items]\n")
    tree = ast.parse(src)
    problems: list[str] = []
    _check(tree.body[0], set(dir(builtins)), problems, "synthetic.py")
    assert not problems, problems
