# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""One-off codemod (restructure Phase 4a): split `report/renderers.py` into report pages and components.

Layer: outside the product (developer tooling). Kept in the repository so the move can be audited and reproduced.
Every function and constant moves verbatim (with the comments directly above it) into one module:

    report/components/shared.py    the imports the pages share (what was module level in renderers.py)
    report/components/html.py      small HTML helpers used by many pages (escaping, badges, table headers)
    report/pages/<topic>.py        the section builders for one area of the report
    report/pages/economics/*.py    the economics sections
    report/assemble.py             `build_html_report`, which puts the sections together (unchanged)
    report/renderers.py            becomes a re-export shim, so `from report.renderers import X` keeps working

Each new module imports, by name, exactly the names its code uses (computed with `symtable`, plus names used in
decorators and default argument values, which `symtable` places in the module scope).

    python -m tools.dev.split_renderers --check    show the plan
    python -m tools.dev.split_renderers --write    write the modules and the shim
"""
from __future__ import annotations

import argparse
import ast
import builtins
import symtable
import textwrap
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
SOURCE = ROOT / "report" / "renderers.py"
SHARED = "report.components.shared"

# module -> (one-line description, names it holds, in source order)
GROUPS = {
    "report.components.html": (
        "Small HTML helpers the report sections share: escaping, badges, table headers, Markdown, notes.",
        "_esc _th _allele _bar md_to_html _cat_id significance_badge risk_indicator _CONF_LABELS _confidence_badge "
        "_confidence_words _never_false_zero _draw_band _patch_ai_section_in_html _local_inference_sentence "
        "_completeness _privacy_statement _prepend_ai_interpretation _fmt_money _fmt_qaly"),
    "report.pages.haplogroups": (
        "Report sections for Y-DNA and mtDNA haplogroups.",
        "Y_ANCIENT_DNA_REFS build_ydna_ancient_block build_ydna_html build_mtdna_html"),
    "report.pages.qc": (
        "Report section for genome quality control: call rate, sex check, panel callability.",
        "_sex_provenance _panel_callability_html build_qc_html"),
    "report.pages.polygenic": (
        "Report sections for polygenic scores, traits, biological and genetic age, PheWAS and Mendelian randomization.",
        "build_prs_html build_expanded_pgs_html _absolute_risk_html build_polygenic_traits_html build_traits_html "
        "build_genetic_age_html build_biological_age_html BIOAGE_MODEL_ID build_phewas_html build_mr_html"),
    "report.pages.pgx": (
        "Report sections for pharmacogenomics: drug-gene calls, interactions, medications, PharmGKB, top drugs.",
        "_build_novelty_panels_html build_pgx_html _drug_list_caveat_html _build_drug_database_html "
        "build_interactions_html build_pgx_sim_html build_medications_html build_pharmgkb_html build_top_drugs_html"),
    "report.pages.carrier": (
        "Report sections for carrier screening and genetic counseling.",
        "_EVIDENCE_LABEL _evidence_phrase _evidence_cell _negative_basis build_carrier_html build_counseling_html"),
    "report.pages.clinical": (
        "Report sections for clinical variants, the variant watchlist, novel variants, keratoconus, imputation and "
        "references.",
        "build_clinical_variants_html _GENE_STATE_LABEL _gene_status_html _literature_dossier_html _WATCH_SHOWN "
        "_watch_stars _watchlist_html build_novel_variants_html build_keratoconus_html build_imputation_html "
        "build_references_html"),
    "report.pages.ancestry": (
        "Report sections for ancestry, deep ancestry, the ancestral story, local ancestry and blood type.",
        "_build_crosscheck_html build_ancestry_html build_deep_ancestry_html build_ancestral_story_html "
        "build_local_ancestry_html build_blood_type_html"),
    "report.pages.roh": (
        "Report section for runs of homozygosity.",
        "_roh_empty_row _roh_stats_html build_roh_html _roh_table_caption _roh_params_html"),
    "report.pages.wellness": (
        "Report sections for wellness: holistic synthesis, life-stage playbook, environment, panels, HLA, urologic, "
        "detoxification and metals.",
        "build_holistic_synthesis_html build_life_stage_playbook_html build_environmental_optimization_html "
        "build_wellness_html build_addiction_genetics_html build_neurochemistry_html build_immunogenetics_html "
        "build_hla_html build_urologic_html _DETOX_IMPACT_STYLE build_detox_html build_metal_oxidative_html"),
    "report.pages.family": (
        "Report sections for family planning, reproductive risk and the separate (non-personal) value arms.",
        "_ancestry_basis _fp_cost_line build_family_planning_html _repro_headline _repro_gene_cell _repro_basis_prose "
        "build_separate_arms_html _reproductive_cost_html build_reproductive_html"),
    "report.pages.economics.pooled": (
        "The pooled (payer) value-of-information economics: WGS decision, plain summary, decision layer, CEAC.",
        "_render_wgs_decision _render_plain_summary _render_decision_layer _ceac_svg _assumption_dominance_note "
        "_render_pooled_economics"),
    "report.pages.economics.voi": (
        "The value-of-information page: personalized and pooled sections.",
        "_build_personalized_voi_html build_voi_html"),
    "report.pages.economics.categories": (
        "Economic categories and headline parts: how each finding's economic result is labeled and grouped.",
        "CANONICAL_ECON_SLOT qualified_headline_parts _cat_get economic_category_badge render_economic_categories "
        "PERSON_VALUE_TEXT PERSON_NMB_NOTE person_perspective_sum_note has_payer_cost person_cost_terms "
        "strict_test_label _plain_status _null_evidence _null_health _pooled_horizon_note economic_category_parts"),
    "report.pages.economics.summary": (
        "The canonical economic summary and the modeled-total section.",
        "render_modeled_total_section render_canonical_economic_summary"),
    "report.pages.economics.tables": (
        "The economics tables: finding routing, qualified economics and the per-finding economics section.",
        "_qualification_cell build_finding_routing_html build_qualified_economics_html _econ_disposition_cell "
        "economic_entity_key _pgx_qualification_html build_economics_html"),
    "report.assemble": (
        "`build_html_report`: assembles the main HTML report from the section builders.",
        "build_html_report"),
}

SHIM_DOC = '''"""Re-export shim: the report section builders now live in `report/pages/`, `report/components/` and
`report/assemble.py`.

Layer: L3 presentation. Restructure Phase 4a moved every function and constant that was defined here, verbatim, into
those modules. This module keeps `from report.renderers import X` and `report.renderers.X` working for every name it
used to provide. New code should import from the module that defines the name (see `report/README.md`).
"""
'''


SHIM_SOURCE = '''

# The modules that were `report/renderers.py`, in order. Checks that read the renderer's source text (tests, and
# `core.personal_readiness`) read these: this shim's own text would let an absence check pass without looking.
SOURCE_MODULES = (
{modules})


def source_files():
    """The files that were `report/renderers.py`, in `SOURCE_MODULES` order."""
    import importlib
    return [Path(importlib.import_module(m).__file__) for m in SOURCE_MODULES]


def source_text() -> str:
    """The source of every module that was `report/renderers.py`, joined in `SOURCE_MODULES` order."""
    return "".join(p.read_text(encoding="utf-8") for p in source_files())
'''


def bound_names(node) -> set[str]:
    if isinstance(node, (ast.FunctionDef, ast.AsyncFunctionDef, ast.ClassDef)):
        return {node.name}
    if isinstance(node, ast.Assign):
        return {t.id for t in node.targets if isinstance(t, ast.Name)}
    if isinstance(node, ast.AnnAssign) and isinstance(node.target, ast.Name):
        return {node.target.id}
    if isinstance(node, (ast.Import, ast.ImportFrom)):
        return {(a.asname or a.name).split(".", 1)[0] for a in node.names}
    if isinstance(node, ast.Try):
        out = set()
        for part in node.body + [s for h in node.handlers for s in h.body]:
            out |= bound_names(part)
        return out
    return set()


def module_scope_reads(node) -> set[str]:
    """Names a definition reads at module load: decorators, defaults, annotations are strings (future import)."""
    if isinstance(node, (ast.FunctionDef, ast.AsyncFunctionDef)):
        parts = node.decorator_list + node.args.defaults + [d for d in node.args.kw_defaults if d is not None]
    elif isinstance(node, ast.ClassDef):
        parts = node.decorator_list + node.bases
    elif isinstance(node, (ast.Assign, ast.AnnAssign)):
        parts = [node.value] if node.value is not None else []
    else:
        parts = []
    return {n.id for p in parts for n in ast.walk(p) if isinstance(n, ast.Name)}


def plan():
    source = SOURCE.read_text(encoding="utf-8")
    lines = source.splitlines(keepends=True)
    tree = ast.parse(source)
    table = symtable.symtable(source, str(SOURCE), "exec")
    children = {c.get_name(): c for c in table.get_children()}

    # Split the module body into shared (imports) and owned items (a definition plus the text since the last item).
    body = tree.body[1:]                       # skip the module docstring
    shared, items = [], []                     # shared: (text, names); items: [names, text, node]
    prev_end = tree.body[0].end_lineno
    for node in body:
        text = "".join(lines[prev_end:node.end_lineno])
        prev_end = node.end_lineno
        if isinstance(node, (ast.Import, ast.ImportFrom, ast.Try)):
            shared.append((text, bound_names(node)))
        elif isinstance(node, ast.Expr) and isinstance(node.value, ast.Constant):
            items[-1][1] += text               # an attribute docstring belongs to the assignment above it
        else:
            items.append([bound_names(node), text, node])

    owner = {}
    for mod, (_, names) in GROUPS.items():
        for n in names.split():
            owner[n] = mod
    defined = {n for names, _, _ in items for n in names}
    assert defined == set(owner), (sorted(defined - set(owner)), sorted(set(owner) - defined))
    shared_names = set().union(*(n for _, n in shared)) - {"annotations"}

    modules = {mod: {"items": [], "uses": set()} for mod in GROUPS}
    for names, text, node in items:
        (name,) = names
        mod = owner[name]
        uses = module_scope_reads(node)
        if name in children:                   # the function body, including nested scopes
            todo = [children[name]]
            while todo:
                t = todo.pop()
                uses |= {s.get_name() for s in t.get_symbols() if s.is_global() and s.is_referenced()}
                todo.extend(t.get_children())
        unknown = sorted(u for u in uses - defined - shared_names if not hasattr(builtins, u) and u != name)
        if unknown:
            raise SystemExit(f"{name}: names neither defined nor imported in renderers.py: {unknown}")
        modules[mod]["items"].append(text)
        modules[mod]["uses"] |= uses - {name}

    # Module-level dependency graph must be acyclic.
    deps = {m: {owner[u] for u in v["uses"] if u in owner} - {m} for m, v in modules.items()}
    seen, order = set(), []

    def visit(m, stack):
        if m in stack:
            raise SystemExit("import cycle between pages: " + " -> ".join([*stack, m]))
        if m in seen:
            return
        for d in sorted(deps[m]):
            visit(d, [*stack, m])
        seen.add(m)
        order.append(m)
    for m in GROUPS:
        visit(m, [])
    return {"shared": shared, "shared_names": shared_names, "owner": owner, "modules": modules, "deps": deps,
            "order": order, "doc": ast.get_docstring(tree)}


def import_block(module: str, names) -> str:
    names = sorted(names)
    if not names:
        return ""
    wrapped = textwrap.fill(", ".join(names), width=110, initial_indent="    ", subsequent_indent="    ")
    return f"from {module} import (\n{wrapped},\n)\n"


def path_of(module: str) -> Path:
    return ROOT.joinpath(*module.split(".")).with_suffix(".py")


def render(p) -> dict[Path, str]:
    files: dict[Path, str] = {}
    shared_text = "".join(t for t, _ in p["shared"]).strip("\n") + "\n"
    files[path_of(SHARED)] = (
        '"""Imports the report sections share (moved verbatim from the top of `report/renderers.py`).\n\n'
        "Layer: L3 presentation. Several of these come through `analyze`, the historical facade (an upward import\n"
        "recorded in `validation/structure_ratchets.json`); keeping them in one module keeps the import order the\n"
        "single-file renderer relied on. Each section module imports from here, by name, exactly what it uses.\n"
        '"""\n\n# ruff: noqa: F401  (the section modules import these names from here)\nfrom __future__ import annotations\n\n'
        + shared_text)
    for mod, (desc, _) in GROUPS.items():
        info = p["modules"][mod]
        head = (f'"""{desc}\n\nLayer: L3 presentation. Moved verbatim from `report/renderers.py` (restructure Phase 4a).\n'
                '"""\n\nfrom __future__ import annotations\n\n')
        imports = import_block(SHARED, info["uses"] & p["shared_names"])
        by_mod: dict[str, set[str]] = {}
        for u in info["uses"]:
            if u in p["owner"] and p["owner"][u] != mod:
                by_mod.setdefault(p["owner"][u], set()).add(u)
        for other in sorted(by_mod):
            imports += import_block(other, by_mod[other])
        body = "".join(info["items"]).lstrip("\n")
        files[path_of(mod)] = head + imports + "\n\n" + body
    for pkg in ("report/components", "report/pages", "report/pages/economics"):
        files[ROOT / pkg / "__init__.py"] = {
            "report/components": '"""Shared building blocks for the report sections."""\n',
            "report/pages": '"""Report section builders, one module per area of the report."""\n',
            "report/pages/economics": '"""The economics sections of the main report."""\n',
        }[pkg]
    shim = SHIM_DOC + "\n# ruff: noqa: F401  (every import here is a re-export)\nfrom __future__ import annotations\n\n"
    shim += import_block(SHARED, p["shared_names"])
    for mod in GROUPS:
        names = [n for n in GROUPS[mod][1].split()]
        shim += import_block(mod, names)
    shim += SHIM_SOURCE.format(modules="".join(f'    "{m}",\n' for m in (SHARED, *GROUPS)))
    files[SOURCE] = shim
    return files


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    g = ap.add_mutually_exclusive_group(required=True)
    g.add_argument("--check", action="store_true")
    g.add_argument("--write", action="store_true")
    args = ap.parse_args(argv)
    p = plan()
    for mod in p["order"]:
        info = p["modules"][mod]
        n = sum(t.count("\n") for t in info["items"])
        print(f"{mod:36s} {n:6d} lines  imports from: {', '.join(sorted(p['deps'][mod])) or '-'}")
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
