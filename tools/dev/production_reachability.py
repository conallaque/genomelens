# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Compute production reachability and check the declared map against it.

TWO QUESTIONS, AND THE SECOND IS THE ONE THAT MATTERS.

  1. Can a production entrypoint IMPORT this module?  (static closure)
  2. Does a production run CALL it, with real data, into a result that is
     used and rendered?                                (dynamic trace)

`econ/result_qualification.py` was once imported by production and had zero
production consumers: the exact check its own docstring described returned
`[]` on a live run. So an import proves nothing, and neither does a passing
unit test -- this module exists because both were mistaken for proof.

The declared statuses in `validation/production_reachability.json` are a
JUDGMENT (which module implements which capability, what counts as
rendered) and are hand-authored. This script recomputes the mechanical part
-- the seed-class closure -- and fails when a declaration contradicts it.

    python3 -m tools.production_reachability            # check
    python3 -m tools.production_reachability --write    # refresh closure
"""
from __future__ import annotations
# Restructure Phase 6: `tools.production_reachability` (the old name) is an alias of this module; registering it before anything else
# runs keeps an import of the old name that happens while this module loads (an import cycle) working as before.
import sys as _sys  # noqa: E402
if __name__ != "__main__" and "tools" in _sys.modules:   # as a script it stays a separate copy, as before
    _sys.modules["tools.production_reachability"] = _sys.modules[__name__]
    setattr(_sys.modules["tools"], "production_reachability", _sys.modules[__name__])

import ast
import json
import pathlib
import sys

ROOT = pathlib.Path(__file__).resolve().parents[2]
ARTIFACT = ROOT / "validation" / "production_reachability.json"

PROD_ENTRY = ("analyze.py", "cli.py", "setup.py", "genomelens.py")
PROD_PACKAGES = ("pipeline",)   # every module in these packages is an entry point
DROP = {"__pycache__", ".mypy_cache", ".git", ".claude", "node_modules",
        ".pytest_cache", ".ruff_cache"}
NON_PROD_DIRS = {"tests", "tools", "validation", "benchmarks", "scripts"}


def _universe() -> dict[str, pathlib.Path]:
    out: dict[str, pathlib.Path] = {}
    for path in ROOT.rglob("*.py"):
        rel = path.relative_to(ROOT)
        if DROP & set(rel.parts):
            continue
        parts = list(rel.with_suffix("").parts)
        if parts[-1] == "__init__":
            parts.pop()
            if not parts:
                continue
        out[".".join(parts)] = path
    return out


UNIVERSE = _universe()


def _resolve(name: str, pkg: str) -> str | None:
    if name in UNIVERSE:
        return name
    if (parent := name.rsplit(".", 1)[0]) in UNIVERSE:
        return parent
    if pkg:
        if (q := f"{pkg}.{name}") in UNIVERSE:
            return q
        if (qp := q.rsplit(".", 1)[0]) in UNIVERSE:
            return qp
    return None


_CACHE: dict[str, set[str]] = {}


def imports_of(dotted: str) -> set[str]:
    """Including FUNCTION-LOCAL imports.

    Not an edge case in this repository: deferred imports are used
    throughout to break cycles, and a scanner reading only module-level
    imports would report most of `econ/` unreachable.
    """
    if dotted in _CACHE:
        return _CACHE[dotted]
    path = UNIVERSE[dotted]
    pkg = dotted.rsplit(".", 1)[0] if "." in dotted else ""
    if path.name == "__init__.py":
        pkg = dotted
    try:
        tree = ast.parse(path.read_text(encoding="utf-8", errors="ignore"))
    except SyntaxError:
        _CACHE[dotted] = set()
        return _CACHE[dotted]
    found: set[str] = set()
    for node in ast.walk(tree):
        if isinstance(node, ast.Import):
            for a in node.names:
                if (r := _resolve(a.name, pkg)):
                    found.add(r)
        elif isinstance(node, ast.ImportFrom):
            if node.level:
                base = pkg.split(".") if pkg else []
                climb = node.level - 1
                base = base[:len(base) - climb] if climb else base
                prefix = ".".join(base)
                mod = f"{prefix}.{node.module}" if node.module else prefix
            else:
                mod = node.module or ""
            if not mod:
                continue
            if mod in UNIVERSE:
                found.add(mod)
                for a in node.names:
                    if (c := f"{mod}.{a.name}") in UNIVERSE:
                        found.add(c)
            elif (r := _resolve(mod, pkg)):
                found.add(r)
    _CACHE[dotted] = found
    return found


def closure(seeds) -> set[str]:
    seen: set[str] = set()
    stack = [s for s in seeds if s in UNIVERSE]
    while stack:
        m = stack.pop()
        if m in seen:
            continue
        seen.add(m)
        stack.extend(imports_of(m))
        # Importing a.b.c imports the packages a and a.b first.
        parts = m.split(".")
        stack.extend(".".join(parts[:k]) for k in range(1, len(parts)) if ".".join(parts[:k]) in UNIVERSE)
    return seen


def _seeds(top: str) -> list[str]:
    return [m for m in UNIVERSE if m.split(".")[0] == top]


def seed_classes() -> dict[str, str]:
    prod = closure([e[:-3] for e in PROD_ENTRY]
                   + [m for m in UNIVERSE if m.split(".", 1)[0] in PROD_PACKAGES])
    tools = closure(_seeds("tools"))
    valid = closure(_seeds("validation")) | closure(_seeds("benchmarks"))
    tests = closure(_seeds("tests"))
    out = {}
    for m in UNIVERSE:
        if NON_PROD_DIRS & set(m.split(".")):
            continue
        out[m] = ("PROD_IMPORTED" if m in prod
                  else "TOOL_ONLY" if m in tools
                  else "VALIDATION_ONLY" if m in valid
                  else "TEST_ONLY" if m in tests
                  else "DEAD")
    return dict(sorted(out.items()))


#: Facts a human verified by reading the source. The tool refuses to report
#: if it gets one wrong, because an earlier version of this audit called
#: `core.locus_resolution` unreachable while `analyze.py` imports it -- and
#: a reachability tool that errs permissively retires a live safeguard.
SELF_CHECKS = {
    "core.locus_resolution": "PROD_IMPORTED",
    "econ.pathways.pathway": "PROD_IMPORTED",
    "econ.totals.health_economics": "PROD_IMPORTED",
    "interpret.reconcile": "PROD_IMPORTED",
    "interpret.truth_envelope": "PROD_IMPORTED",
    "core.allele_calls": "PROD_IMPORTED",
    "econ.research.dual_run": "PROD_IMPORTED",     # Phase 9: reached through econ/adapters/research_lifetime_timing.py
    "report.hormone_html": "VALIDATION_ONLY",
    "report.cohort_report": "TOOL_ONLY",      # only tools/demo/run_pilot.py imports it
}


def check_self(classes: dict[str, str]) -> list[str]:
    bad = []
    for mod, want in SELF_CHECKS.items():
        got = classes.get(mod, "NOT A MODULE")
        if got != want:
            bad.append(f"{mod}: expected {want}, computed {got}")
    return bad


#: Capability statuses that ASSERT production reaches the code.
PRODUCTION_STATUSES = frozenset({"ACTIVE", "ACTIVE_UNDECLARED",
                                 "CONDITIONAL", "REFUSED"})

#: Modules measured as non-production. A capability claiming production
#: whose producer names one of these is asserting something the closure
#: contradicts. Hormone-specific because that subsystem is the one with a
#: whole cluster of non-production modules and a name that invites the
#: claim; a general rule would need a general producer->module parser.
NON_PRODUCTION_MODULES = (
    "core.health_record_labs", "core.marker_provenance",
    "core.pdf_lab_tables", "report.hormone_html",
    "wellness.hormone_genetics", "wellness.hormone_markers",
    "wellness.hormone_payload", "wellness.hormone_reconciliation",
    "wellness.phenoage_provenance", "wellness.endocrine_context",
)


def capability_honesty_violations(capability: dict) -> list[str]:
    """Why this capability declaration is not supportable, or [].

    LIVES HERE, NOT IN A TEST. It was written inside the test module
    first, and the mutation harness could not touch it meaningfully: the
    mutated code and the test checking it were the same file, so loosening
    the rule simply made its own test vacuous. A rule worth gating has to
    sit somewhere a test can watch from outside.
    """
    bad: list[str] = []
    name = capability.get("capability", "?")
    if capability.get("status") not in PRODUCTION_STATUSES:
        return bad
    if not capability.get("entrypoint"):
        bad.append(f"{name}: production status with no entrypoint")
    if not capability.get("producer"):
        bad.append(f"{name}: production status with no producer")
    if not capability.get("evidence"):
        bad.append(f"{name}: production status with no evidence")
    producer = capability.get("producer") or ""
    for mod in NON_PRODUCTION_MODULES:
        if mod in producer:
            bad.append(f"{name}: claims production but its producer "
                       f"includes the non-production module {mod}")
    return bad


def main(argv: list[str]) -> int:
    classes = seed_classes()
    if (bad := check_self(classes)):
        print("SELF-CHECKS FAILED -- refusing to report:")
        for b in bad:
            print("  " + b)
        return 2

    if not ARTIFACT.exists():
        print(f"missing {ARTIFACT.relative_to(ROOT)}")
        return 2
    doc = json.loads(ARTIFACT.read_text())

    if "--write" in argv:
        doc["module_seed_class"] = classes
        ARTIFACT.write_text(json.dumps(doc, indent=1, sort_keys=False) + "\n")
        print(f"refreshed closure for {len(classes)} modules")
        return 0

    problems = []
    declared = doc.get("module_seed_class", {})
    for mod, want in declared.items():
        got = classes.get(mod)
        if got is None:
            problems.append(f"{mod}: declared {want}, no longer exists")
        elif got != want:
            problems.append(f"{mod}: declared {want}, computed {got}")
    for mod in classes:
        if mod not in declared:
            problems.append(f"{mod}: new module, not in the declared map")

    print(f"self-checks    : {len(SELF_CHECKS)} passed")
    print(f"modules        : {len(classes)}")
    print(f"drift          : {len(problems)}")
    for p in problems[:40]:
        print("  " + p)
    return 1 if problems else 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
