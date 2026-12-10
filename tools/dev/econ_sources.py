# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The real `econ` module files, for tests that scan the package's source (restructure Phase 5).

Layer: outside the product (developer tooling). After Phase 5 most `econ/<name>.py` files are aliases (a few lines that
make the old name point at the moved module), and the code lives in subpackages. A scan of `econ/*.py` would read the
aliases and check nothing; these helpers return the files that hold code, recursively, aliases excluded.
"""
from __future__ import annotations

from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
from core.module_source import MOVED_MODULE_MARKER as SHIM_MARKER


def is_alias(path: Path) -> bool:
    return SHIM_MARKER in path.read_text(encoding="utf-8", errors="ignore")


def econ_module_files(include_init: bool = True) -> list[Path]:
    """Every `econ` source file that holds code (not an alias), sorted."""
    out = []
    for p in sorted((ROOT / "econ").rglob("*.py")):
        if "__pycache__" in p.parts or is_alias(p) or (not include_init and p.name == "__init__.py"):
            continue
        out.append(p)
    return out


def module_name(path: Path) -> str:
    name = ".".join(path.resolve().relative_to(ROOT).with_suffix("").parts)
    return name[:-len(".__init__")] if name.endswith(".__init__") else name
