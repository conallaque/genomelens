# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""No product handler may catch everything and throw the error away.

A broad handler (bare `except:`, `except Exception` or `except BaseException`) whose body only discards the error
(`pass`, `continue`, `break`, or returning or assigning a constant, a plain name or an empty container) turns every
failure under it, including programming errors, into a silent default. Phase 7 (2026-11-15) removed all 195 of them
from the product: each was narrowed to the exceptions its `try` body can raise, or kept broad and made to log the
failure. This test keeps the count at zero. A new broad handler must log, record or re-raise what it caught; a
handler for an expected failure should name that failure's type instead.

Alias shim files (`GENOMELENS-MOVED-MODULE-SHIM`) are skipped; they contain no handlers.
"""
import ast
import subprocess
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
PRODUCT = ("core/", "risk/", "pgx/", "wellness/", "ancestry/", "econ/", "report/", "interpret/", "pipeline/")
PRODUCT_FILES = ("analyze.py", "cli.py", "genomelens.py")
RECORD = 0


def _broad(node: ast.expr | None) -> bool:
    if node is None:
        return True
    names = list(node.elts) if isinstance(node, ast.Tuple) else [node]
    return any(isinstance(n, ast.Name) and n.id in ("Exception", "BaseException") for n in names)


def _plain(value: ast.expr | None) -> bool:
    """A value that carries no information about the failure."""
    if value is None or isinstance(value, ast.Constant | ast.Name):
        return True
    if isinstance(value, ast.Attribute) and isinstance(value.value, ast.Name):
        return True
    if isinstance(value, ast.List | ast.Set) and not value.elts:
        return True
    if isinstance(value, ast.Dict) and not value.keys:
        return True
    return isinstance(value, ast.Tuple) and all(_plain(e) for e in value.elts)


def _discards(stmt: ast.stmt) -> bool:
    if isinstance(stmt, ast.Pass | ast.Continue | ast.Break):
        return True
    if isinstance(stmt, ast.Return):
        return _plain(stmt.value)
    if isinstance(stmt, ast.Assign):
        return all(isinstance(t, ast.Name | ast.Tuple) for t in stmt.targets) and _plain(stmt.value)
    if isinstance(stmt, ast.AnnAssign):
        return _plain(stmt.value)
    return isinstance(stmt, ast.Expr) and isinstance(stmt.value, ast.Constant)


def silent_broad_handlers() -> list[str]:
    files = subprocess.run(["git", "ls-files", "-z", "--", "*.py"], cwd=ROOT, capture_output=True,
                           check=True).stdout.decode().split("\0")
    out = []
    for f in files:
        if not (f.startswith(PRODUCT) or f in PRODUCT_FILES):
            continue
        text = (ROOT / f).read_text(encoding="utf-8", errors="ignore")
        if "GENOMELENS-MOVED-MODULE-SHIM" in text[:600]:
            continue
        out += [f"{f}:{n.lineno}" for n in ast.walk(ast.parse(text))
                if isinstance(n, ast.ExceptHandler) and _broad(n.type) and all(_discards(s) for s in n.body)]
    return sorted(out)


def test_no_silent_broad_handlers():
    found = silent_broad_handlers()
    assert len(found) <= RECORD, (
        f"{len(found)} broad handler(s) that discard the error (record {RECORD}); narrow each to the exceptions its "
        "try body can raise, or log what it caught:\n  " + "\n  ".join(found))


def test_the_scan_still_sees_a_silent_handler():
    """Guard against a scan that silently finds nothing: a known-silent snippet must be detected."""
    tree = ast.parse("try:\n    x = 1\nexcept Exception:\n    pass\n")
    handlers = [n for n in ast.walk(tree) if isinstance(n, ast.ExceptHandler)]
    assert handlers and _broad(handlers[0].type) and all(_discards(s) for s in handlers[0].body)
