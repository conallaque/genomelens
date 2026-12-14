# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Every econ module that never ran in a report is named by a Phase 9 adapter (project, Phase 9: each must reach the reports).

The real modules of `econ/research/`, `econ/audit/`, `econ/lifecourse/`, `econ/lifetime/` and `econ/partner/` (alias files and
packages left out) are the 85 modules outside production (the 82 the Phase 9 inventory found, `econ.research.drug_action_econ` (the drug-action rows, 2026-12-13), `econ.partner.decisions`, which the partner adapter
imports inside its builder: C15, 2026-11-23, and `econ.audit.fh_screening_printed`, which the model-audit appendix names: A45, E-378, 2026-11-29), plus the seven production already imports through another route
(`ALREADY_PRODUCTION`). Each of the 85 must be in some adapter's `modules` (`econ/adapters/`), the partner adapter's
`MODULES` or the framework's own libraries (`registry.FRAMEWORK_MODULES`); every module an adapter names must exist; a new module
in these packages must be named by an adapter or listed here as production. A pre-registered stub imports none of its modules, so
it reaches no report until its batch wires it (its rows say "not yet wired" and count as reaching nothing).
"""
from __future__ import annotations

import ast
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
PACKAGES = ("econ/research", "econ/audit", "econ/lifecourse", "econ/lifetime", "econ/partner")
#: modules of those packages production reached before Phase 9, through code outside `econ/adapters/`
ALREADY_PRODUCTION = frozenset({"econ.research.mortality_semantics", "econ.lifetime.dataset_registry", "econ.lifetime.integration",
                                "econ.lifetime.mortality", "econ.lifetime.survival",
                                # the outcome-targets ledger (A5, 2026-11-23): read by econ.qualification.validation_record.build,
                                # which every report's payload carries (external_checks)
                                "econ.audit.outcome_targets",
                                # the published models rebuilt through the cohort solver (A16, 2026-11-23): imported by the
                                # recomputers of the outcome-targets ledger above, which a ledger test runs; no report runs them,
                                # and what they check reaches every report as the validation record's counts and statement
                                "econ.audit.published_models"})


def _real_modules() -> set[str]:
    out = set()
    for pkg in PACKAGES:
        for p in (ROOT / pkg).rglob("*.py"):
            if p.name == "__init__.py" or "__pycache__" in p.parts:
                continue
            if "GENOMELENS-MOVED-MODULE-SHIM" in p.read_text(encoding="utf-8", errors="ignore")[:2000]:
                continue
            out.add(".".join(p.relative_to(ROOT).with_suffix("").parts))
    return out


def _named() -> dict[str, set[str]]:
    from econ.adapters import partner, registry
    out: dict[str, set[str]] = {}
    for a in registry.all_adapters():
        for m in a.modules:
            out.setdefault(m, set()).add(a.key)
    for m in partner.MODULES:
        out.setdefault(m, set()).add("partner")
    for m in registry.FRAMEWORK_MODULES:
        out.setdefault(m, set()).add("framework")
    return out


def test_every_module_outside_production_is_named_by_an_adapter():
    real = _real_modules()
    assert real >= ALREADY_PRODUCTION, sorted(ALREADY_PRODUCTION - real)
    todo = real - ALREADY_PRODUCTION
    assert len(todo) == 85, len(todo)
    missing = sorted(todo - set(_named()))
    assert not missing, f"name these modules in an adapter's `modules` (econ/adapters/): {missing}"


def test_every_module_an_adapter_names_exists():
    absent = sorted(m for m in _named() if not (ROOT / (m.replace(".", "/") + ".py")).exists())
    assert not absent, absent


def test_a_pre_registered_stub_imports_none_of_its_modules():
    from econ.adapters import registry
    for name in (*registry.ADAPTER_FILES, registry.PARTNER_FILE):
        path = ROOT / "econ" / "adapters" / f"{name}.py"
        tree = ast.parse(path.read_text(encoding="utf-8"))
        uses_stub = any(isinstance(n, ast.Call) and getattr(n.func, "id", "") == "stub" for n in ast.walk(tree))
        if name == registry.PARTNER_FILE:       # no `stub(...)` there: it is a stub while its `build` returns NOT_YET_WIRED
            uses_stub = any(isinstance(n, ast.Name) and n.id == "NOT_YET_WIRED" for n in ast.walk(tree))
        if not uses_stub:
            continue
        imported = {n.module for n in ast.walk(tree) if isinstance(n, ast.ImportFrom) and n.module}
        imported |= {a.name for n in ast.walk(tree) if isinstance(n, ast.Import) for a in n.names}
        targets = {m for m in imported if m.startswith(PACKAGES_DOTTED)}
        assert not targets, f"{name}.py is a stub and must not import {sorted(targets)}"


PACKAGES_DOTTED = tuple(p.replace("/", ".") for p in PACKAGES)
