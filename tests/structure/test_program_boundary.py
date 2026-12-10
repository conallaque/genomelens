# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""`econ/program/` imports `econ/` and is never imported by it, and production reaches it only through the report's payer-view section (A6, 2026-11-23; D3, 2026-11-28).

The engine prices one genome. The program package holds what a screening program is worth to a population or a payer,
from published figures. An import from the engine into the package would let a population figure reach a person's
total, headline or report, so the rule is checked on the code rather than trusted:

  - no module of `econ/` outside `econ/program/` imports it, in any form (`import`, `from ... import`, a relative
    import, `importlib.import_module` or `__import__` with a literal name);
  - the package imports nothing above its layer (`report/`, `interpret/`, `pipeline/`, `tools/`);
  - production reaches it only through the payer-view section. Until 2026-11-28 no production entry point reached it
    (the sheet was a separate file a tool writes, decided by the coordinator on the project's delegation, 2026-11-23,
    after D-044's precedent for partner files). The project's decision D3 of 2026-11-28 put the payer view into the
    comprehensive and the professional report as a section of its own, labeled "Hypothetical, based on assumptions",
    never summed into a personal total or headline: so the one allowed way in is `report/program_view.py` (and
    `report/program_sheet.py`, whose stylesheet it shares), and `report/assemble.py` is the only production module that
    imports `report/program_view.py`. `tests/unit/test_program_view_in_reports_d3.py` holds the other half: the
    document without the section is the document with it, minus the section and its contents link.

The scanner is checked on planted imports first, so a scanner that sees nothing cannot pass the rule.
"""
from __future__ import annotations

import ast
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[2]
PACKAGE = "econ.program"
#: the package's modules that must exist (a tree without them fails the check)
REQUIRED = ("econ/program/__init__.py", "econ/program/tier1_panel.py", "econ/program/payer_budget.py")
#: EVERY module of the package, read from the tree, so a module added later cannot skip the layer check (A12 added one)
MODULES = tuple(sorted(p.relative_to(ROOT).as_posix() for p in (ROOT / "econ" / "program").glob("*.py")))
ABOVE = ("report", "interpret", "pipeline", "tools", "analyze", "cli", "genomelens", "setup")


def _module_name(path: Path) -> str:
    rel = path.relative_to(ROOT).with_suffix("")
    parts = rel.parts[:-1] if rel.name == "__init__" else rel.parts
    return ".".join(parts)


def imported_names(source: str, module: str, *, is_package: bool = False) -> set[str]:
    """Every module name `source` imports, as dotted names. `from a import b` yields `a` and `a.b` (b may be a module);
    a relative import is resolved against `module`; `importlib.import_module("x")` and `__import__("x")` yield `x`."""
    pkg = module.split(".") if is_package else module.split(".")[:-1]
    out: set[str] = set()
    for node in ast.walk(ast.parse(source)):
        if isinstance(node, ast.Import):
            out |= {a.name for a in node.names}
        elif isinstance(node, ast.ImportFrom):
            if node.level:
                base = pkg[:len(pkg) - (node.level - 1)] if node.level > 1 else pkg
                mod = ".".join([*base, node.module] if node.module else base)
            else:
                mod = node.module or ""
            out.add(mod)
            out |= {f"{mod}.{a.name}" for a in node.names}
        elif isinstance(node, ast.Call) and node.args and isinstance(node.args[0], ast.Constant) \
                and isinstance(node.args[0].value, str):
            f = node.func
            name = f.attr if isinstance(f, ast.Attribute) else f.id if isinstance(f, ast.Name) else ""
            if name in ("import_module", "__import__"):
                out.add(node.args[0].value)
    return out


def names_the_package(names: set[str]) -> bool:
    return any(n == PACKAGE or n.startswith(PACKAGE + ".") for n in names)


@pytest.mark.parametrize("source", [
    "from econ.program import tier1_panel\n",
    "from econ import program\n",
    "import econ.program.tier1_panel as t\n",
    "import importlib\nimportlib.import_module('econ.program.tier1_panel')\n",
    "__import__('econ.program')\n",
    "def f():\n    from econ.program.tier1_panel import figures\n    return figures\n",
])
def test_the_scanner_sees_each_form_of_import(source):
    assert names_the_package(imported_names(source, "econ.totals.modeled_total")), source


def test_the_scanner_resolves_a_relative_import_and_ignores_a_lookalike():
    assert names_the_package(imported_names("from .program import tier1_panel\n", "econ", is_package=True))
    assert names_the_package(imported_names("from ..program import tier1_panel\n", "econ.totals.modeled_total"))
    assert not names_the_package(imported_names("from econ.programs import x\nimport econ.program_y\n", "econ.a"))


def test_the_package_exists():
    missing = [m for m in REQUIRED if not (ROOT / m).is_file()]
    assert not missing, missing
    assert set(REQUIRED) <= set(MODULES)


def test_no_econ_module_outside_the_package_imports_it():
    offenders = []
    for p in sorted((ROOT / "econ").rglob("*.py")):
        if "__pycache__" in p.parts or p.is_relative_to(ROOT / "econ" / "program"):
            continue
        names = imported_names(p.read_text(encoding="utf-8"), _module_name(p), is_package=p.name == "__init__.py")
        if names_the_package(names):
            offenders.append(str(p.relative_to(ROOT)))
    assert not offenders, f"econ/ must never import econ/program/: {offenders}"


def test_the_package_imports_nothing_above_its_layer():
    for m in MODULES:
        p = ROOT / m
        names = imported_names(p.read_text(encoding="utf-8"), _module_name(p), is_package=p.name == "__init__.py")
        above = sorted(n for n in names if n.split(".")[0] in ABOVE)
        assert not above, f"{m} imports {above}"


#: the production modules that may import the package (D3): the payer-view section and the sheet stylesheet it shares
REPORT_IMPORTERS = ("report.program_sheet", "report.program_view")
SECTION_MODULE = "report.program_view"
#: and the one production module that may import the section
SECTION_IMPORTER = "report.assemble"


def _production() -> set[str]:
    from tools.dev import production_reachability as pr
    return pr.closure([e[:-3] for e in pr.PROD_ENTRY] + [m for m in pr.UNIVERSE if m.split(".", 1)[0] in pr.PROD_PACKAGES])


def test_in_production_only_the_report_section_reaches_the_package():
    from tools.dev import production_reachability as pr
    importers = sorted(m for m in _production() if not names_the_package({m}) and any(names_the_package({n}) for n in pr.imports_of(m)))
    assert importers == sorted(REPORT_IMPORTERS), (
        f"production modules that import econ.program: {importers}; the owner's decision D3 allows {list(REPORT_IMPORTERS)} (the payer-view section), and no other")


def test_the_report_assembler_is_the_only_production_module_that_imports_the_section():
    from tools.dev import production_reachability as pr
    importers = sorted(m for m in _production() if SECTION_MODULE in pr.imports_of(m))
    assert importers == [SECTION_IMPORTER], f"production modules that import {SECTION_MODULE}: {importers}"
