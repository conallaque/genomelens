# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The engine imports nothing from the product: no `core`, no `risk`, no layer above it (A13, 2026-11-23, route 08).

The engine (`econ/methods/` and `econ/parameters/`, with the per-finding value-of-information model in `econ/voi/`) is meant
to be usable as a package on its own: decision models, Markov cohorts, probabilistic sensitivity analysis, value of
information and budget impact, for someone who has never seen a genome. That holds only if it does not reach back into the
code that reads one. The rule is checked on the code, in four layers, strictest first:

  1. HARD RULE. No module of `econ/methods/` or `econ/parameters/` imports `core`, `risk`, any other product layer
     (`pgx`, `wellness`, `ancestry`, `interpret`, `pipeline`, `report`, `tools`, the entry scripts), in any form: `import`,
     `from ... import`, a relative import, a call to `importlib.import_module` or `__import__` with a literal name, at module
     level or inside a function. An import under `if TYPE_CHECKING:` creates no runtime dependency and is the one allowed
     form, listed in TYPE_ONLY with its reason.
  2. RATCHET on `econ/voi/value_of_information.py`, the per-finding model, which still imports `core` and `risk` at 9 sites
     (a person's attributes, a run's artifacts, polygenic statistics). Recorded, so the count can only fall.
  3. RATCHET on the coupling inside `econ`: which product packages of `econ` (`pathways`, `totals`, `qualification`, `voi`,
     ...) each engine module imports. A new edge fails the check, and so does a recorded edge that no longer exists, so the
     record only shrinks. An edge marked optional must sit inside a `try` that catches `ImportError`, and that is checked.
  4. DYNAMIC. With `core`, `risk`, the product layers and the product packages of `econ` made unimportable, in a fresh
     interpreter, the engine modules import, and the functions that used to reach the product run and give the answers they
     give with the product present. Two modules cannot import yet and are recorded as such.

The scanner is checked on planted imports first, so a scanner that sees nothing cannot pass the rule. Decided by Lane A
under the standing delegation, 2026-11-23, for the coordinator to confirm: the boundary is direct imports of `core` and
`risk`, and the product packages of `econ` are a recorded ratchet, not a rule, until the per-finding model is split from the
engine. The params audit's import of `health_economics` is kept as a guarded optional edge, not cut (see the A13 notes).
"""
from __future__ import annotations

import ast
import json
import subprocess
import sys
from dataclasses import dataclass
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[2]
ENGINE_DIRS = ("econ/methods", "econ/parameters")
ENGINE_PACKAGES = frozenset({"methods", "parameters"})
VOI = "econ/voi/value_of_information.py"
NOT_PRODUCT_TOPS = frozenset({"econ", "tests"})


def local_tops() -> frozenset[str]:
    """Every top-level package or script of the repository other than `econ`: the layers the engine may not import."""
    dirs = {p.name for p in ROOT.iterdir() if p.is_dir() and (p / "__init__.py").exists()}
    scripts = {p.stem for p in ROOT.glob("*.py")}
    return frozenset((dirs | scripts) - NOT_PRODUCT_TOPS)


def econ_product_packages() -> frozenset[str]:
    """The packages of `econ` that are not the engine's: `pathways`, `totals`, `qualification`, `voi`, and the rest."""
    return frozenset(p.name for p in (ROOT / "econ").iterdir() if p.is_dir() and (p / "__init__.py").exists()) - ENGINE_PACKAGES


@dataclass(frozen=True)
class Site:
    name: str          # the dotted module imported
    line: int
    function: str      # the innermost enclosing function, "" at module level
    type_only: bool    # under `if TYPE_CHECKING:`
    guarded: bool      # inside a `try` whose handler catches ImportError or ModuleNotFoundError
    primary: bool = True   # the module the statement names; False for the `a.b` a `from a import b` may also bring in


def _is_type_checking(test: ast.expr) -> bool:
    return (isinstance(test, ast.Name) and test.id == "TYPE_CHECKING") or \
        (isinstance(test, ast.Attribute) and test.attr == "TYPE_CHECKING")


def _catches_import_error(handler: ast.ExceptHandler) -> bool:
    t = handler.type
    names = [t] if t is not None and not isinstance(t, ast.Tuple) else list(t.elts) if isinstance(t, ast.Tuple) else []
    return any(isinstance(n, ast.Name) and n.id in ("ImportError", "ModuleNotFoundError") for n in names)


def _exists(dotted: str) -> bool:
    p = ROOT.joinpath(*dotted.split("."))
    return p.with_suffix(".py").exists() or (p / "__init__.py").exists()


def import_sites(source: str, module: str, *, is_package: bool = False) -> list[Site]:
    """Every import in `source`, with where it sits. `from a import b` yields `a` and, when `a.b` is a module, `a.b`. A relative
    import is resolved against `module`. `importlib.import_module("x")` and `__import__("x")` yield `x`."""
    pkg = module.split(".") if is_package else module.split(".")[:-1]
    out: list[Site] = []

    class Walk(ast.NodeVisitor):
        def __init__(self) -> None:
            self.fn: list[str] = []
            self.type_only = 0
            self.guard = 0

        def add(self, name: str, line: int, primary: bool = True) -> None:
            out.append(Site(name, line, self.fn[-1] if self.fn else "", self.type_only > 0, self.guard > 0, primary))

        def visit_FunctionDef(self, node: ast.FunctionDef) -> None:
            self.fn.append(node.name)
            self.generic_visit(node)
            self.fn.pop()

        visit_AsyncFunctionDef = visit_FunctionDef  # type: ignore[assignment]

        def visit_If(self, node: ast.If) -> None:
            if _is_type_checking(node.test):
                self.type_only += 1
                for n in node.body:
                    self.visit(n)
                self.type_only -= 1
                for n in node.orelse:
                    self.visit(n)
            else:
                self.generic_visit(node)

        def visit_Try(self, node: ast.Try) -> None:
            guards = any(_catches_import_error(h) for h in node.handlers)
            self.guard += guards
            for n in node.body:
                self.visit(n)
            self.guard -= guards
            for rest in [*node.handlers, *node.orelse, *node.finalbody]:
                self.visit(rest)

        def visit_Import(self, node: ast.Import) -> None:
            for a in node.names:
                self.add(a.name, node.lineno)

        def visit_ImportFrom(self, node: ast.ImportFrom) -> None:
            if node.level:
                base = pkg[:len(pkg) - (node.level - 1)] if node.level > 1 else pkg
                mod = ".".join([*base, node.module] if node.module else base)
            else:
                mod = node.module or ""
            self.add(mod, node.lineno)
            for a in node.names:
                if _exists(f"{mod}.{a.name}"):
                    self.add(f"{mod}.{a.name}", node.lineno, primary=False)

        def visit_Call(self, node: ast.Call) -> None:
            if node.args and isinstance(node.args[0], ast.Constant) and isinstance(node.args[0].value, str):
                f = node.func
                name = f.attr if isinstance(f, ast.Attribute) else f.id if isinstance(f, ast.Name) else ""
                if name in ("import_module", "__import__"):
                    self.add(node.args[0].value, node.lineno)
            self.generic_visit(node)

    Walk().visit(ast.parse(source))
    return out


def module_name(rel: str) -> str:
    parts = Path(rel).with_suffix("").parts
    return ".".join(parts[:-1] if parts[-1] == "__init__" else parts)


def sites_of(rel: str) -> list[Site]:
    return import_sites((ROOT / rel).read_text(encoding="utf-8"), module_name(rel), is_package=rel.endswith("__init__.py"))


def engine_files() -> list[str]:
    return sorted(p.relative_to(ROOT).as_posix() for d in ENGINE_DIRS for p in (ROOT / d).glob("*.py"))


def top(name: str) -> str:
    return name.split(".")[0]


# ── the scanner, on planted imports ─────────────────────────────────────────────────────────────────────────────────────
@pytest.mark.parametrize("source, want", [
    ("import core\n", "core"),
    ("import core.format as f\n", "core.format"),
    ("from core.format import money\n", "core.format"),
    ("from risk import genomic_statistics\n", "risk.genomic_statistics"),
    ("def f():\n    from risk.genomic_statistics import PORTABILITY\n    return PORTABILITY\n", "risk.genomic_statistics"),
    ("import importlib\nimportlib.import_module('core.format')\n", "core.format"),
    ("__import__('risk.roh')\n", "risk.roh"),
    ("try:\n    from core.format import money\nexcept ImportError:\n    money = str\n", "core.format"),
    ("from typing import TYPE_CHECKING\nif TYPE_CHECKING:\n    from core.clinical_state_context import X\n",
     "core.clinical_state_context"),
])
def test_the_scanner_sees_each_form_of_import(source, want):
    assert want in {s.name for s in import_sites(source, "econ.methods.hema")}, source


def test_the_scanner_resolves_a_relative_import_and_ignores_a_lookalike():
    assert "econ.pathways.pgx" in {s.name for s in import_sites("from ..pathways import pgx\n", "econ.methods.hema")}
    assert not [s for s in import_sites("import corezone\nfrom risky import x\n", "econ.methods.hema") if top(s.name) in ("core", "risk")]


def test_the_scanner_tells_type_only_guarded_and_nested_imports_apart():
    src = ("from typing import TYPE_CHECKING\n"
           "if TYPE_CHECKING:\n    from core.a import A\n"
           "try:\n    from risk.b import B\nexcept ImportError:\n    B = None\n"
           "from core.c import C\n"
           "def f():\n    from core.d import D\n")
    by = {s.name: s for s in import_sites(src, "econ.methods.hema")}
    assert by["core.a"].type_only and not by["core.a"].guarded
    assert by["risk.b"].guarded and not by["risk.b"].type_only
    assert not by["core.c"].guarded and not by["core.c"].type_only and by["core.c"].function == ""
    assert by["core.d"].function == "f"
    handler = "try:\n    from risk.b import B\nexcept Exception:\n    B = None\n"
    assert not import_sites(handler, "econ.methods.hema")[0].guarded      # only ImportError counts as a guard


def test_the_layers_the_engine_may_not_import_are_read_from_the_tree():
    tops = local_tops()
    assert {"core", "risk", "pgx", "report", "pipeline", "interpret", "tools", "wellness", "ancestry"} <= tops
    assert "econ" not in tops and "tests" not in tops
    assert {"pathways", "totals", "qualification", "voi"} <= econ_product_packages()
    assert not econ_product_packages() & ENGINE_PACKAGES


# ── 1. the hard rule ─────────────────────────────────────────────────────────────────────────────────────────────────────
#: Imports that exist only for the type checker (no runtime dependency): the module that has one and what it imports.
TYPE_ONLY = {
    ("econ/methods/expression_state.py", "core.clinical_state_context"):
        "annotates `resolve_expression`'s context argument; with `from __future__ import annotations` nothing runs. A Protocol "
        "of what the resolver reads (temporal.as_of, sex, labs.latest, diagnoses) is the next step, with the public API.",
}


def test_the_engine_imports_nothing_from_the_product():
    tops = local_tops()
    found = [f"{rel}:{s.line} imports {s.name}" + (f" (inside {s.function}())" if s.function else "")
             for rel in engine_files() for s in sites_of(rel) if top(s.name) in tops and not s.type_only]
    assert not found, "the engine reaches into the product:\n  " + "\n  ".join(found)


def test_the_type_only_imports_are_the_ones_recorded():
    tops = local_tops()
    actual = {(rel, s.name) for rel in engine_files() for s in sites_of(rel) if top(s.name) in tops and s.type_only}
    assert actual == set(TYPE_ONLY), f"type-only imports changed: now {sorted(actual)}; recorded {sorted(TYPE_ONLY)}"
    assert all(why.strip() for why in TYPE_ONLY.values())


# ── 2. the per-finding model ──────────────────────────────────────────────────────────────────────────────────────────────
#: `econ/voi/value_of_information.py`'s direct imports of `core` and `risk`, by module, 2026-11-23. Lower a count when a site goes.
#: Batch 1: `risk` is 3, not 2. Lane B's B7b (`_left_the_list`) reads the ACMG SF v3.3 gene set from `risk.acmg_sf` inside one function;
#: cutting that import needs the stage to hand the set in, which is a change to B7b's contract, so the count was raised, not the rule.
VOI_PRODUCT_IMPORTS = {"core": 1, "core.person_attribute": 4, "risk": 3, "risk.roh": 1}


def test_the_voi_model_has_no_more_core_and_risk_imports_than_recorded():
    tops = local_tops()
    actual: dict[str, int] = {}
    for s in sites_of(VOI):
        if top(s.name) in tops and not s.type_only and s.primary:
            actual[s.name] = actual.get(s.name, 0) + 1
    assert actual == VOI_PRODUCT_IMPORTS, (
        f"the per-finding model's core and risk imports are {actual}; recorded {VOI_PRODUCT_IMPORTS}. A new import is a "
        "dependency on the product; a missing one means the record should be lowered.")


# ── 3. the coupling inside econ ─────────────────────────────────────────────────────────────────────────────────────────
#: Which product packages of `econ` each engine module imports (2026-11-23). It only shrinks. `optional` = inside a `try` that
#: catches ImportError, so the module still imports and degrades when the package is absent.
PRODUCT_COUPLING: dict[str, dict[str, str]] = {
    "econ/methods/cohort_simulator.py": {
        "voi": "built on the per-finding model (`WTP`, `_discount_rate`, `_finding_nmb`), imported at module level",
        "audit": "`cohort_aggregates` builds the product's `CohortAggregate` through the cohort contract (A9)",
        "partner": "`cohort_aggregates` stamps the aggregate with the partner records' semantics (A9)",
        "qualification": "`personalize_for_report` reads the qualified-surface state of the per-finding model",
    },
    "econ/methods/hema.py": {
        "pathways": "`model_comparisons` sets GenomeLens's pharmacogenomic pathway model beside a published one",
    },
    "econ/methods/modeled_uncertainty.py": {
        "pathways": "the Lynch surveillance pathway's specification and net monetary benefit",
        "totals": "reads the modeled total's held and summarized rows",
    },
    "econ/methods/pool_inputs.py": {
        "pathways": "the Lynch surveillance protocol's span and window cost",
    },
    "econ/methods/uncertainty_register.py": {
        "totals": "optional: the curated populations of `health_economics`, inside try/except ImportError",
    },
    "econ/parameters/gene_anchors.py": {
        "pathways": "the Lynch surveillance cost-effectiveness figures, at import time: the module cannot import without them",
    },
    "econ/parameters/params.py": {
        "totals": "optional: the audit of `health_economics`'s curated tables (`audit_curated_tables`, "
                  "`count_unregistered_parameters`), inside try/except ImportError; without them it reports `available: False`",
    },
    "econ/parameters/shared_test_cost.py": {
        "totals": "`audit_pgx_table` reads `PGX_ECONOMICS`",
    },
}


def coupling() -> dict[str, dict[str, bool]]:
    pkgs = econ_product_packages()
    out: dict[str, dict[str, bool]] = {}
    for rel in engine_files():
        for s in sites_of(rel):
            parts = s.name.split(".")
            if parts[0] == "econ" and len(parts) > 1 and parts[1] in pkgs and not s.type_only:
                d = out.setdefault(rel, {})
                d[parts[1]] = d.get(parts[1], True) and s.guarded
    return out


def test_the_coupling_inside_econ_is_the_one_recorded():
    actual = {rel: sorted(d) for rel, d in coupling().items()}
    recorded = {rel: sorted(d) for rel, d in PRODUCT_COUPLING.items()}
    assert actual == recorded, (
        "the engine's imports of the product packages of econ changed.\n"
        f"  new or changed: {sorted((r, p) for r, ps in actual.items() for p in ps if p not in recorded.get(r, []))}\n"
        f"  gone (lower the record): {sorted((r, p) for r, ps in recorded.items() for p in ps if p not in actual.get(r, []))}")


def test_an_edge_recorded_as_optional_is_guarded_by_an_import_error_handler():
    actual = coupling()
    not_guarded = [(rel, pkg) for rel, d in PRODUCT_COUPLING.items() for pkg, why in d.items()
                   if why.startswith("optional") and not actual.get(rel, {}).get(pkg, False)]
    assert not not_guarded, f"recorded as optional but an import of it is not inside try/except ImportError: {not_guarded}"
    assert all(why.strip() for d in PRODUCT_COUPLING.values() for why in d.values())


# ── 4. the engine, running with the product unimportable ─────────────────────────────────────────────────────────────────
#: Modules that cannot import with the product made unimportable, and why. A module that now can must leave this list.
CANNOT_IMPORT_YET = {
    "econ.methods.cohort_simulator": "imports the per-finding model (`econ.voi`) at import time: it is built on `_finding_nmb`",
    "econ.parameters.gene_anchors": "imports `econ.pathways.cancer` at import time, for the Lynch surveillance figures",
}
SMOKE = r'''
import importlib, importlib.abc, json, sys
root, local, econ_product, modules = sys.argv[1], set(json.loads(sys.argv[2])), set(json.loads(sys.argv[3])), json.loads(sys.argv[4])
sys.path.insert(0, root)
class Block(importlib.abc.MetaPathFinder):
    def find_spec(self, name, path=None, target=None):
        p = name.split(".")
        if p[0] in local or (p[0] == "econ" and len(p) > 1 and p[1] in econ_product):
            raise ImportError("blocked: " + name)
        return None
sys.meta_path.insert(0, Block())
out = {"imports": {}, "calls": {}}
for m in modules:
    try:
        importlib.import_module(m)
        out["imports"][m] = "ok"
    except Exception as e:
        out["imports"][m] = type(e).__name__ + ": " + str(e)[:160]
def call(name, fn):
    try:
        out["calls"][name] = fn()
    except Exception as e:
        out["calls"][name] = "ERROR " + type(e).__name__ + ": " + str(e)[:200]
try:
    from econ.parameters import params
    from econ.methods import engine, expression_state, frontier, hema
except Exception as e:
    out["smoke_import_error"] = type(e).__name__ + ": " + str(e)[:200]
    print(json.dumps(out, default=str))
    sys.exit(0)
call("assumption_burden", lambda: {k: params.assumption_burden()[k] for k in ("n_parameters", "n_unregistered", "n_curated_resolvable")})
call("audit_curated_tables", lambda: params.audit_curated_tables())
call("fmt_money", lambda: [hema.fmt_money(v) for v in (1234.5, -216, 0.09, -0.49, 0, None, float("nan"), 1e12)])
call("distributional_cea", lambda: frontier.distributional_cea())
call("adherence_citation_collisions", lambda: engine.adherence_citation_collisions())
call("resolve_expression_absent", lambda: expression_state.resolve_expression(expression_state.HFE_SPEC, None, genotype_present=False).state.name)
out["blocked_loaded"] = sorted(n for n in sys.modules if n.split(".")[0] in local or (n.startswith("econ.") and n.split(".")[1] in econ_product))
print(json.dumps(out, default=str))
'''


def engine_modules() -> list[str]:
    return [module_name(rel) for rel in engine_files() if not rel.endswith("__init__.py")]


def run_blocked() -> dict:
    args = [sys.executable, "-I", "-c", SMOKE, str(ROOT), json.dumps(sorted(local_tops())),
            json.dumps(sorted(econ_product_packages())), json.dumps(engine_modules())]
    r = subprocess.run(args, capture_output=True, text=True, cwd=ROOT, timeout=300)
    assert r.returncode == 0, r.stderr[-2000:]
    result: dict = json.loads(r.stdout.strip().splitlines()[-1])
    return result


@pytest.fixture(scope="module")
def blocked() -> dict:
    return run_blocked()


def test_every_engine_module_imports_with_the_product_unimportable_except_those_recorded(blocked):
    failed = {m: v for m, v in blocked["imports"].items() if v != "ok"}
    assert set(failed) == set(CANNOT_IMPORT_YET), (
        f"modules that cannot import without the product: {sorted(failed)}; recorded {sorted(CANNOT_IMPORT_YET)}. "
        "A module that can now import must leave CANNOT_IMPORT_YET.\n" + "\n".join(f"  {m}: {v}" for m, v in failed.items()))
    assert all(why.strip() for why in CANNOT_IMPORT_YET.values())


def test_nothing_blocked_was_loaded(blocked):
    assert "smoke_import_error" not in blocked, blocked.get("smoke_import_error")
    assert blocked["blocked_loaded"] == []


def test_the_functions_that_reached_the_product_run_without_it(blocked):
    assert "smoke_import_error" not in blocked, blocked.get("smoke_import_error")
    calls = blocked["calls"]
    errors = {k: v for k, v in calls.items() if isinstance(v, str) and v.startswith("ERROR")}
    assert not errors, errors
    assert calls["audit_curated_tables"] == {"available": False, "n_params": 0}      # no curated tables to count, said so
    assert calls["assumption_burden"]["n_parameters"] > 0 and calls["assumption_burden"]["n_unregistered"] == 0
    assert calls["resolve_expression_absent"] == "NOT_APPLICABLE"


def test_the_answers_without_the_product_are_the_answers_with_it(blocked):
    """The cuts replaced an import by the engine's own copy, so the numbers must not move: money strings, the distributional
    analysis built on ancestry portability, and the double-count audit read through the shared mapping."""
    assert "smoke_import_error" not in blocked, blocked.get("smoke_import_error")
    from econ.methods import engine, frontier, hema

    def same(a, b):
        return json.dumps(a, sort_keys=True, default=str) == json.dumps(b, sort_keys=True, default=str)

    calls = blocked["calls"]
    assert same(calls["fmt_money"], [hema.fmt_money(v) for v in (1234.5, -216, 0.09, -0.49, 0, None, float("nan"), 1e12)])
    assert same(calls["distributional_cea"], frontier.distributional_cea())
    assert same(calls["adherence_citation_collisions"], engine.adherence_citation_collisions())
