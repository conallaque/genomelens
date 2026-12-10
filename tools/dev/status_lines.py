# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The "Status:" line in each product module that does not run in production.

Layer: outside the product (developer tooling). A module that only tests, tools or validation scripts import says so
in its own docstring, so a reader who opens the file directly cannot mistake it for production code. The status
comes from `validation/production_reachability.json` (regenerate that first after a move): a module that becomes
production loses the line, one that drops out gains it. The line goes after the docstring's first paragraph.
`tests/structure/test_status_lines.py` keeps the lines current.

    python -m tools.dev.status_lines            write or update the lines
    python -m tools.dev.status_lines --check    exit 1 if any is missing, wrong or left on a production module
"""
from __future__ import annotations

import argparse
import ast
import json
import re
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from tools.dev.code_metrics import MOVED_MARKER, PRODUCT_DIRS  # noqa: E402

REACHABILITY = ROOT / "validation" / "production_reachability.json"
SOURCE = "(`validation/production_reachability.json`)."
WORDS = {"TOOL_ONLY": "used by tools only", "TEST_ONLY": "used by tests only",
         "VALIDATION_ONLY": "used by validation scripts only", "DEAD": "imported by nothing"}
LINE = re.compile(r"^Status: .*; not on the production path \(`validation/production_reachability\.json`\)\.\n",
                  re.M)


def expected() -> dict[str, str | None]:
    """Module file -> the status line it should carry, or None for a production module."""
    classes = json.loads(REACHABILITY.read_text(encoding="utf-8"))["module_seed_class"]
    out = {}
    for module, cls in classes.items():
        rel = module.replace(".", "/") + ".py"
        if module.split(".")[0] not in PRODUCT_DIRS or not (ROOT / rel).exists():
            continue                                    # packages (`__init__.py`) and entry scripts are not listed
        if MOVED_MARKER in (ROOT / rel).read_text(encoding="utf-8")[:2000]:
            continue                                    # alias files left at old paths
        out[rel] = f"Status: {WORDS[cls]}; not on the production path {SOURCE}\n" if cls in WORDS else None
    return out


def _docstring_span(text: str) -> tuple[int, int] | None:
    """Character offsets of the module docstring's contents (between the quotes)."""
    tree = ast.parse(text)
    if not (tree.body and isinstance(tree.body[0], ast.Expr) and isinstance(tree.body[0].value, ast.Constant)
            and isinstance(tree.body[0].value.value, str)):
        return None
    node = tree.body[0].value
    lines = text.splitlines(keepends=True)
    start = sum(len(x) for x in lines[:node.lineno - 1]) + node.col_offset
    end = sum(len(x) for x in lines[:node.end_lineno - 1]) + node.end_col_offset
    segment = text[start:end]
    quote = segment.lstrip("rRbBuU")[:3]
    opening = len(segment) - len(segment.lstrip("rRbBuU")) + 3
    return start + opening, end - len(quote)


def rewrite(text: str, line: str | None) -> str | None:
    """The module text with its status line set to `line` (None removes it); None when it has no docstring."""
    span = _docstring_span(text)
    if span is None:
        return None
    a, b = span
    body = LINE.sub("", text[a:b]).replace("\n\n\n", "\n\n")
    if line:
        if "\n\n" in body:
            i = body.index("\n\n") + 2
            body = body[:i] + line + "\n" + body[i:]
        else:
            body = body.rstrip("\n") + "\n\n" + line.rstrip("\n") + ("\n" if body.endswith("\n") else "")
    return text[:a] + body + text[b:]


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--check", action="store_true")
    args = ap.parse_args(argv)
    stale, written, no_doc = [], 0, []
    for rel, line in sorted(expected().items()):
        path = ROOT / rel
        text = path.read_text(encoding="utf-8")
        new = rewrite(text, line)
        if new is None:
            if line:
                no_doc.append(rel)
            continue
        if new != text:
            stale.append(rel)
            if not args.check:
                path.write_text(new, encoding="utf-8")
                written += 1
    if args.check:
        for rel in stale + no_doc:
            print(f"status line missing or wrong: {rel}")
        return 1 if stale or no_doc else 0
    print(f"updated {written} modules" + (f"; no docstring to carry a line: {', '.join(no_doc)}" if no_doc else ""))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
