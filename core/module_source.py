# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Where a module's code lives when its old file is an alias (restructure Phase 5).

Layer: L0 foundation. Imports nothing from the product. Some checks read a module's source by file path (for example
the producer registry in `econ.attribution.producer_attribution`, which confirms each declared producer function still
exists). After a module moved into a subpackage, its old file is a short alias that makes the old dotted name point at
the moved module; reading that file would find none of the code. `real_source_file` follows the alias.
"""
from __future__ import annotations

import ast
from pathlib import Path

#: The line every alias file carries (written by `tools/dev/move_modules.py`).
MOVED_MODULE_MARKER = "GENOMELENS-MOVED-MODULE-SHIM"


def real_source_file(path: Path | str, root: Path | str) -> Path:
    """The file holding the code for `path`: `path` itself, or, if it is an alias, the module it points to."""
    path, root = Path(path), Path(root)
    try:
        text = path.read_text(encoding="utf-8")
    except (OSError, UnicodeDecodeError):
        return path
    if MOVED_MODULE_MARKER not in text:
        return path
    for node in ast.walk(ast.parse(text)):
        if isinstance(node, ast.ImportFrom) and node.module and any(a.asname == "_moved" for a in node.names):
            name = next(a.name for a in node.names if a.asname == "_moved")
            target = root.joinpath(*node.module.split("."), name)
            return target.with_suffix(".py") if target.with_suffix(".py").exists() else target / "__init__.py"
    return path
