# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""One-off codemod (restructure Phase 6): move what `analyze.py` defines to the layer each piece belongs to.

Layer: outside the product (developer tooling). Kept in the repository so the move can be audited and reproduced.
`analyze.py` was the original single-file program. It still defined the console logger, the tier-1 SNP lookup, the
Ollama client, the legacy per-category AI and the guarded import of every analysis module, so `pipeline`, `report` and
`interpret` imported upward through it. Every definition moves verbatim (with the comments directly above it):

    core/console.py                  log
    core/paths.py                    SCRIPT_DIR (the repository root)
    core/version.py                  REPORT_VERSION
    core/categories.py               CATEGORY_ORDER, build_category_map
    core/tier1.py                    the deterministic SNP lookup: tier1_lookup, parse_dna_file, APOE ...
    core/ollama.py                   the local-model client: call_ollama, strip_reasoning, AI_NUM_CTX ...
    interpret/legacy/categories.py   the legacy per-category AI: tier2_analysis, cross-category synthesis, retries
    interpret/legacy/module_ai.py    the legacy per-module AI: ai_interpret_modules, _build_module_context ...
    pipeline/modules.py              the guarded import of every analysis module (L4: it imports L1-L3)

`analyze.py` keeps `main`, the lazy renderer `__getattr__`, and re-exports every name it bound before, so
`analyze.X` keeps working. A name bound only when its guarded import succeeded is re-exported only in that case.

    python -m tools.dev.split_analyze --check    show the plan
    python -m tools.dev.split_analyze --write    write the modules and the new analyze.py
"""
import argparse
import ast
import builtins
import symtable
import textwrap
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
SOURCE = ROOT / "analyze.py"
GUARDED = "pipeline.modules"

GROUPS = {
    "core.console": ("The console logger every stage writes progress lines through.",
                     ["log"]),
    "core.paths": ("The repository root, as `SCRIPT_DIR` (historically the directory of `analyze.py`).",
                   ["SCRIPT_DIR"]),
    "core.version": ("The report version printed on every report.",
                     ["REPORT_VERSION"]),
    "core.categories": ("The report's variant categories, in display order, and the category map of tier-1 results.",
                        ["CATEGORY_ORDER", "build_category_map"]),
    "core.tier1": ("Tier 1: the deterministic lookup of curated SNPs in a parsed genome (no model involved).",
                   ["DB_PATH", "APOE_INFO", "load_snp_database", "parse_dna_file", "determine_apoe",
                    "REF_ORIENTATION_CRITICAL_CATEGORIES", "curated_row_is_orientable", "tier1_lookup"]),
    "core.ollama": ("The local-model client: one call to the Ollama daemon, under the transport policy.",
                    ["OLLAMA_URL", "OLLAMA_MODEL", "AI_NUM_CTX", "strip_reasoning", "call_ollama"]),
    "interpret.legacy.categories": (
        "The legacy per-category AI interpretation (tier 2), cross-category synthesis and failed-category retries.",
        ["CATEGORY_PROMPTS", "AI_BATCH_MAX", "AI_BATCH_MIN", "_split_evenly", "_split_into_batches",
         "_build_category_prompt", "_run_category_ai_with_batching", "tier2_analysis", "cross_category_synthesis",
         "FAILED_CATEGORIES_PATH", "write_failed_categories", "retry_failed_categories"]),
    "interpret.legacy.module_ai": (
        "The legacy per-module AI interpretation: one grounded note under each module's heading.",
        ["_build_module_context", "_MODULE_AI_SPECS", "_AI_GUARDRAILS", "_SAFE_NUMS", "_extract_numbers",
         "_ground_ai_output", "ai_interpret_modules"]),
}
LAYER_NOTE = {"core": "L0 foundation", "interpret": "L3 presentation", "pipeline": "L4 orchestration"}
PACKAGE_DOCS = {"interpret/legacy": '"""The legacy (non-batched) AI interpretation path, moved out of `analyze.py`.\n\n'
                                    "Kept apart from the batched engine in `interpret/`: its placeholder prose\n"
                                    '(`*AI analysis unavailable*`) must never come from the batched modules."""\n'}
STDLIB = {"datetime", "json", "re", "os", "sys", "time", "defaultdict", "Path"}


def bound(node) -> set[str]:
    if isinstance(node, (ast.FunctionDef, ast.ClassDef)):
        return {node.name}
    if isinstance(node, ast.Assign):
        return {t.id for t in node.targets if isinstance(t, ast.Name)}
    if isinstance(node, ast.AnnAssign) and isinstance(node.target, ast.Name):
        return {node.target.id}
    if isinstance(node, (ast.Import, ast.ImportFrom)):
        return {(a.asname or a.name).split(".", 1)[0] for a in node.names}
    return set()


def try_bindings(node: ast.Try) -> tuple[set[str], set[str]]:
    """(names always bound, names bound only on one branch)."""
    body = set().union(*(bound(b) for b in node.body))
    handlers = [set().union(*(bound(b) for b in h.body)) for h in node.handlers]
    every = body.intersection(*handlers) if handlers else body
    some = body.union(*handlers) - every
    return every, some


def plan():
    source = SOURCE.read_text(encoding="utf-8")
    lines = source.splitlines(keepends=True)
    tree = ast.parse(source)
    table = symtable.symtable(source, str(SOURCE), "exec")
    children = {c.get_name(): c for c in table.get_children()}
    owner = {n: m for m, (_, names) in GROUPS.items() for n in names}

    doc = tree.body[0]
    guarded_nodes, items, stdlib_nodes, artifact_node = [], [], [], None
    prev_end = doc.end_lineno
    guard_start = guard_end = None
    for node in tree.body[1:]:
        text = "".join(lines[prev_end:node.end_lineno])
        prev_end = node.end_lineno
        is_guard = isinstance(node, ast.Try) or (isinstance(node, ast.ImportFrom) and node.module and
                                                 node.module.split(".")[0] not in ("core", "collections", "pathlib"))
        if isinstance(node, (ast.Import, ast.ImportFrom)) and not is_guard:
            if isinstance(node, ast.ImportFrom) and node.module == "core.artifact_emission":
                artifact_node = (node, text)
            else:
                stdlib_nodes.append((node, text))
        elif is_guard:
            guarded_nodes.append((node, text))
            guard_start = guard_start or node.lineno
            guard_end = node.end_lineno
        else:
            items.append((node, text))

    always, sometimes = set(), set()
    for node, _ in guarded_nodes:
        if isinstance(node, ast.Try):
            a, s = try_bindings(node)
            always |= a
            sometimes |= s
        else:
            always |= bound(node)
    always -= sometimes
    defined = {n for node, _ in items for n in bound(node)}
    artifact_names = bound(artifact_node[0])

    modules = {m: {"texts": [], "uses": set()} for m in GROUPS}
    kept = []
    for node, text in items:
        names = bound(node)
        mod = next((owner[n] for n in names if n in owner), None)
        if mod is None:
            kept.append((node, text))
            continue
        uses = set()
        name = next(iter(names))
        if name in children:
            todo = [children[name]]
            while todo:
                t = todo.pop()
                uses |= {s.get_name() for s in t.get_symbols() if s.is_global() and s.is_referenced()}
                todo.extend(t.get_children())
        else:
            comp_vars = {t.id for c in ast.walk(node) if isinstance(c, ast.comprehension)
                         for t in ast.walk(c.target) if isinstance(t, ast.Name)}
            uses = {x.id for x in ast.walk(node) if isinstance(x, ast.Name)} - names - comp_vars
        if isinstance(node, (ast.FunctionDef, ast.ClassDef)):
            for part in node.decorator_list + node.args.defaults + [d for d in node.args.kw_defaults if d]:
                uses |= {x.id for x in ast.walk(part) if isinstance(x, ast.Name)}
        if "__file__" in uses and name != "SCRIPT_DIR":
            raise SystemExit(f"{name}: computes a path from __file__; moving it would change the path")
        unknown = sorted(u for u in uses - defined - STDLIB - artifact_names - {"__file__"}
                         if not hasattr(builtins, u))
        if unknown:
            raise SystemExit(f"{name}: uses names the plan cannot place: {unknown}")
        guarded_used = sorted(uses & (always | sometimes))
        if guarded_used:
            raise SystemExit(f"{name}: uses guarded-import names {guarded_used}; it cannot move below L4")
        if name == "SCRIPT_DIR":                       # one level deeper than analyze.py: same directory
            old = "SCRIPT_DIR = Path(__file__).parent\n"
            assert old in text, text
            text = text.replace(old, "# The repository root. Named SCRIPT_DIR because it was the directory of analyze.py.\n"
                                     "SCRIPT_DIR = Path(__file__).parents[1]\n")
        modules[mod]["texts"].append(text)
        modules[mod]["uses"] |= uses - names - {"__file__"}
    return {"lines": lines, "doc": doc, "stdlib": stdlib_nodes, "artifact": artifact_node, "guarded": guarded_nodes,
            "always": always, "sometimes": sometimes, "modules": modules, "kept": kept, "owner": owner,
            "defined": defined, "artifact_names": artifact_names}


def import_block(module: str, names) -> str:
    names = sorted(names)
    if not names:
        return ""
    if len(", ".join(names)) < 80:
        return f"from {module} import {', '.join(names)}\n"
    wrapped = textwrap.fill(", ".join(names), width=110, initial_indent="    ", subsequent_indent="    ")
    return f"from {module} import (\n{wrapped},\n)\n"


def stdlib_imports(p, uses) -> str:
    out = ""
    for node, _ in p["stdlib"]:
        names = [a for a in node.names if (a.asname or a.name).split(".", 1)[0] in uses]
        if not names:
            continue
        if isinstance(node, ast.Import):
            out += "".join(f"import {a.name}\n" for a in names)
        else:
            out += f"from {node.module} import {', '.join(a.name for a in names)}\n"
    return out


def path_of(module: str) -> Path:
    return ROOT.joinpath(*module.split(".")).with_suffix(".py")


def render(p) -> dict[Path, str]:
    files = {}
    owner = p["owner"]
    for mod, (desc, _) in GROUPS.items():
        info = p["modules"][mod]
        layer = LAYER_NOTE[mod.split(".")[0]]
        how = ("Moved from `analyze.py` (restructure Phase 6); one level deeper, so `parents[1]`."
               if mod == "core.paths" else "Moved verbatim from `analyze.py` (restructure Phase 6).")
        head = f'"""{desc}\n\nLayer: {layer}. {how}\n"""\n'
        imports = stdlib_imports(p, info["uses"])
        if info["uses"] & p["artifact_names"]:
            imports += import_block("core.artifact_emission", info["uses"] & p["artifact_names"])
        by_mod = {}
        for u in info["uses"]:
            if u in owner and owner[u] != mod:
                by_mod.setdefault(owner[u], set()).add(u)
        for other in sorted(by_mod):
            imports += import_block(other, by_mod[other])
        body = "".join(info["texts"]).lstrip("\n")
        files[path_of(mod)] = head + (imports + "\n\n" if imports else "\n") + body
    guarded_text = "".join(t for _, t in p["guarded"]).strip("\n") + "\n"
    files[path_of(GUARDED)] = (
        '"""The guarded import of every analysis module the pipeline calls (moved verbatim from `analyze.py`).\n\n'
        "Layer: L4 orchestration (it imports the analysis, economics and report layers). An optional module that\n"
        "cannot be imported leaves its names as `None`, so a missing optional dependency degrades one section\n"
        "instead of stopping the run. `PROFESSIONAL_MODULES_LOADED` says whether the core analysis modules loaded;\n"
        "`_MODULE_LOAD_ERROR` exists only when they did not.\n"
        '"""\n# ruff: noqa: F401  (every import here is used by the pipeline through this module)\n\n' + guarded_text)
    files[ROOT / "interpret" / "legacy" / "__init__.py"] = PACKAGE_DOCS["interpret/legacy"]

    # the new analyze.py
    lines = p["lines"]
    kept_uses = set()
    for node, _ in p["kept"]:
        kept_uses |= {x.id for x in ast.walk(node) if isinstance(x, ast.Name)}
    shebang = lines[0] if lines[0].startswith("#!") else ""
    doc = "".join(lines[p["doc"].lineno - 1:p["doc"].end_lineno])
    note = ("\n# The entry point. Everything this file used to define now lives in the layer it belongs to (see\n"
            "# ARCHITECTURE.md); it is re-exported here so `analyze.X` keeps working for tools and tests.\n")
    out = shebang + doc + "\n" + "".join(t.lstrip("\n") if i == 0 else t for i, (_, t) in enumerate(p["stdlib"]))
    out += note
    out += import_block(GUARDED, p["always"])
    if p["sometimes"]:
        out += ("import pipeline.modules as _modules\n\n"
                "# Bound only when its guarded import succeeded (or, for _MODULE_LOAD_ERROR, failed), as before.\n"
                "for _name in (\n" + textwrap.fill(", ".join(f'"{n}"' for n in sorted(p["sometimes"])) + ",", width=110,
                                                    initial_indent="        ", subsequent_indent="        ") + "\n):\n"
                "    if hasattr(_modules, _name):\n"
                "        globals()[_name] = getattr(_modules, _name)\n")
    out += import_block("core.artifact_emission", p["artifact_names"])
    for mod, (_, names) in GROUPS.items():
        out += import_block(mod, names)
    out += "".join(t for _, t in p["kept"])
    files[SOURCE] = out
    return files


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    g = ap.add_mutually_exclusive_group(required=True)
    g.add_argument("--check", action="store_true")
    g.add_argument("--write", action="store_true")
    args = ap.parse_args(argv)
    p = plan()
    for mod, info in p["modules"].items():
        n = sum(t.count("\n") for t in info["texts"])
        print(f"{mod:30s} {n:5d} lines")
    print(f"guarded imports: {len(p['always'])} names always bound, {len(p['sometimes'])} conditional: "
          f"{sorted(p['sometimes'])}")
    print("kept in analyze.py:", [next(iter(bound(n)), "?") for n, _ in p["kept"]])
    if args.write:
        files = render(p)
        for f, text in files.items():
            compile(text, str(f), "exec")
        for f, text in files.items():
            f.parent.mkdir(parents=True, exist_ok=True)
            f.write_text(text, encoding="utf-8")
        print(f"wrote {len(files)} files")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
