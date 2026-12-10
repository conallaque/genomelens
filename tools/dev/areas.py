# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Where each clinical topic's economics lives: a generated index of the economics package by clinical area.

Layer: outside the product (developer tooling). For each clinical topic it lists the topic's home modules (under
`econ/pathways/<area>/`, or the pediatric research models) and every top-level table, function or class elsewhere in
`econ/` whose code names the topic's genes or terms, with the evidence, and each module's status in production
(`validation/production_reachability.json`). Names, attributes and string values are read from the syntax tree, so
docstrings and comments do not count. A definition that names three or more topics is listed once, under "Shared
across topics": those assemble many areas and are the last things a split by area takes apart. When such a
definition is a table, each of its string-keyed rows (`TABLE["key"]`) is also listed under the topics that row
names, so a topic's own decision or price in a shared table is found under the topic. Written to
`econ/AREAS.md` without sizes, so an edit that leaves a topic's code where it was does not make it stale;
`tests/structure/test_areas_fresh.py` fails when it is stale.

Topics come from the repository's own tables where it has them (`econ/pathways/gene_to_pathway.py`; every gene there
and in the gene anchors must land in a topic) and are declared here otherwise, each with its source. Areas are the
existing `econ/pathways/` folders and the pediatric research models: no new area is invented here.

    python -m tools.dev.areas                            rewrite econ/AREAS.md
    python -m tools.dev.areas --check                    exit 1 if it is stale
    python -m tools.dev.areas --topic lynch_syndrome     one topic, with each definition's size
"""
from __future__ import annotations

import argparse
import ast
import json
import re
import sys
from collections import defaultdict
from collections.abc import Callable
from dataclasses import dataclass, field
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from tools.dev.econ_coverage import modules  # noqa: E402

OUT = ROOT / "econ" / "AREAS.md"
SHARED_AT = 3                                   # topics a definition must name to be listed as shared

#: gene_to_pathway's pathways, by the econ/pathways/ folder they belong to, and the terms that name them in code
PATHWAY_TOPICS = {
    "lynch_syndrome": ("cancer", ("lynch",)),
    "hereditary_breast_ovarian": ("cancer", ("brca", "mastectom", "salpingo")),
    "familial_hypercholesterolemia": ("cardio", ("hypercholesterol",)),
    "clopidogrel": ("pgx", ("clopidogrel",)),
    "warfarin_dosing": ("pgx", ("warfarin",)),
    "simvastatin_myopathy_avoidance": ("pgx", ("simvastatin", "myopathy")),
    "tacrolimus_dosing": ("pgx", ("tacrolimus",)),
    "thiopurines_azathioprine_6_mercaptopurine": ("pgx", ("thiopurine", "azathioprine", "mercaptopurine")),
    "abacavir": ("pgx", ("abacavir",)),
    "irinotecan_dosing": ("pgx", ("irinotecan",)),
    "codeine_antidepressant_metabolism": ("pgx", ("codeine",)),
}
#: topics the repository has no gene table for: (area, genes, terms, terms matched in upper case only, source)
DECLARED_TOPICS = {
    "hemochromatosis": ("iron", ("HFE",), ("hemochromat", "phlebotom"), (), "declared in `tools/dev/areas.py`"),
    "alport": ("kidney", ("COL4A3", "COL4A4", "COL4A5"), ("alport",), (), "declared in `tools/dev/areas.py`"),
    "keratoconus": ("eye", ("VSX1", "ZNF469", "PRDM5", "MIR184"), ("keratoconus", "ectasia"), (),
                    "the keratoconus-specific genes of `econ/pathways/eye/keratoconus_wgs.py` RARE_GENES"),
    "fluoropyrimidines": ("pgx", ("DPYD",), ("fluoropyrimidine", "capecitabine", "fluorouracil"), (),
                          "declared in `tools/dev/areas.py`"),
    "cardiovascular_risk": ("cardio", (), ("ascvd", "lipid"), ("PREVENT",), "no gene table fits"),
    "reproductive": ("reproductive", (), ("reproductive", "prenatal", "preconception"), (), "no gene table fits"),
    # Runs of homozygosity have no gene table either: the topic is the carrier-panel decision they inform (D-036, D-037).
    "runs_of_homozygosity": ("reproductive", (), ("homozygosity", "consanguin", "carrier_panel", "roh_panel",
                                                  "roh_founder"), (), "no gene table fits"),
    # The registry's genes span adult conditions too (HFE, LDLR, TP53), so the pediatric topic is its modules and terms.
    "pediatric": ("pediatric", (), ("pediatric", "newborn"), (), "the registry's genes span adult conditions"),
}
#: digitless gene symbols safe to match inside lower-case names (`_hfe`, `hfe_iron_pathways`); short symbols such as
#: RET or APC are matched in upper case only, so ordinary words and names do not count
NAME_SAFE = {"HFE"}
STATUS = {"PROD_IMPORTED": "production", "TEST_ONLY": "tests only", "TOOL_ONLY": "tools only",
          "VALIDATION_ONLY": "validation only", "DEAD": "unused"}


@dataclass
class Topic:
    name: str
    area: str
    genes: tuple[str, ...]
    terms: tuple[str, ...]
    exact_terms: tuple[str, ...]
    source: str
    patterns: list = field(default_factory=list)


def topics() -> dict[str, Topic]:
    from econ.pathways import gene_to_pathway as g2p
    out = {name: Topic(name, area, g2p.genes_sharing_pathway(name), terms, (), "`econ/pathways/gene_to_pathway.py`")
           for name, (area, terms) in PATHWAY_TOPICS.items()}
    out.update({name: Topic(name, area, genes, terms, exact, source)
                for name, (area, genes, terms, exact, source) in DECLARED_TOPICS.items()})
    for t in out.values():
        t.patterns = [(g, gene_pattern(g)) for g in t.genes]
        t.patterns += [(k, re.compile(rf"(?<![A-Za-z]){re.escape(k)}", re.I)) for k in t.terms]
        t.patterns += [(k, re.compile(rf"(?<![A-Za-z]){re.escape(k)}(?![a-z])")) for k in t.exact_terms]
    return out


def gene_pattern(gene: str) -> re.Pattern:
    """A gene symbol as a whole token. One with a digit, of four letters or more, or in NAME_SAFE also matches inside
    lower-case names; a short one (RET, APC) only in upper case, so ordinary words and names do not count."""
    safe = any(ch.isdigit() for ch in gene) or len(gene) >= 4 or gene in NAME_SAFE
    return re.compile(rf"(?<![A-Za-z0-9]){re.escape(gene)}(?![A-Za-z0-9])", re.I if safe else 0)


def gene_tables() -> set[str]:
    """Every gene the repository's own gene tables name: each must land in a topic."""
    from econ.parameters import gene_anchors
    from econ.pathways import gene_to_pathway as g2p
    return set(g2p._GENE_TO_PATHWAY) | set(gene_anchors.GENE_ANCHORS)


def _docstrings(node) -> set[int]:
    out = set()
    for n in ast.walk(node):
        if isinstance(n, ast.FunctionDef | ast.AsyncFunctionDef | ast.ClassDef | ast.Module) and n.body:
            first = n.body[0]
            if isinstance(first, ast.Expr) and isinstance(first.value, ast.Constant) and isinstance(first.value.value, str):
                out.add(id(first.value))
    return out


def tokens(node) -> str:
    """The names, attributes and string values in a definition, without its docstrings."""
    skip = _docstrings(node)
    out = []
    for n in ast.walk(node):
        if isinstance(n, ast.Name):
            out.append(n.id)
        elif isinstance(n, ast.Attribute):
            out.append(n.attr)
        elif isinstance(n, ast.FunctionDef | ast.AsyncFunctionDef | ast.ClassDef):
            out.append(n.name)
        elif isinstance(n, ast.alias):
            out += [n.name, n.asname or ""]
        elif isinstance(n, ast.ImportFrom) and n.module:
            out.append(n.module)
        elif isinstance(n, ast.arg):
            out.append(n.arg)
        elif isinstance(n, ast.Constant) and isinstance(n.value, str) and id(n) not in skip:
            out.append(n.value)
    return "\n".join(out)


def home(path: str, tps: dict[str, Topic]) -> str | None:
    """The topic a module is the home of, `area:<folder>` for a pathways module tied to no one topic, else None."""
    stem, parts = Path(path).stem, Path(path).parts
    if "pediatric" in stem:
        return "pediatric"
    if len(parts) >= 4 and parts[:2] == ("econ", "pathways"):
        for t in tps.values():
            if t.area == parts[2] and (any(re.search(rf"(?<![a-z0-9]){re.escape(g.lower())}", stem) for g in t.genes)
                                      or any(k.lower() in stem for k in t.terms + t.exact_terms)):
                return t.name
        return f"area:{parts[2]}"
    return None


def _hits(text: str, tps: dict[str, Topic]) -> dict[str, list[str]]:
    """{topic: the labels of its patterns the text matches}, for the topics it names."""
    hits = {t.name: sorted({label for label, rx in t.patterns if rx.search(text)}) for t in tps.values()}
    return {k: v for k, v in hits.items() if v}


def _add(found: dict, key: tuple[str, str], hits: dict[str, list[str]], lines: int) -> None:
    entry = found.setdefault(key, {"topics": {}, "lines": 0})
    for k, v in hits.items():
        entry["topics"][k] = sorted(set(entry["topics"].get(k, [])) | set(v))
    entry["lines"] += lines                                # a name assigned several times adds up


def with_sole_user_helpers(nodes: list[ast.stmt], tokens_of: Callable[[ast.stmt], list[str]]) -> dict[int, list[str]]:
    """{id(definition): its tokens plus those of the module's private functions that only it uses, transitively}.

    A long function split into private helpers (Phase 7, 2026-11-15) moved its topic words into them, and the indexes
    then lost that function's topics, callers and pipeline values. A private function that one definition alone uses
    is part of that definition, so the definition names what the helper names. A helper used by two or more
    definitions is shared code and passes nothing on."""
    funcs = {n.name: n for n in nodes if isinstance(n, ast.FunctionDef | ast.AsyncFunctionDef)}
    private = {name for name in funcs if name.startswith("_")}
    own_tokens = {id(n): list(tokens_of(n)) for n in nodes}
    users: dict[str, list[ast.stmt]] = defaultdict(list)
    for n in nodes:
        for name in set(own_tokens[id(n)]) & private:
            if name != getattr(n, "name", None):
                users[name].append(n)
    parts: dict[int, list[str]] = defaultdict(list)
    for name, by in users.items():
        if len(by) == 1:
            parts[id(by[0])].append(name)
    out: dict[int, list[str]] = {}

    def collect(n: ast.stmt, seen: frozenset[int]) -> list[str]:
        if id(n) not in out:
            got = list(own_tokens[id(n)])
            for name in sorted(parts.get(id(n), [])):
                if id(funcs[name]) not in seen:
                    got += collect(funcs[name], seen | {id(funcs[name])})
            out[id(n)] = got
        return out[id(n)]

    for n in nodes:
        collect(n, frozenset({id(n)}))
    return out


def scan() -> dict:
    """Every top-level definition in econ/ that names a topic: {(path, name): {"topics": {topic: evidence}, "lines"}}.
    A shared table's string-keyed entries are definitions of their own, named `TABLE["key"]`. A definition also names
    what the private helpers only it uses name (`with_sole_user_helpers`)."""
    tps = topics()
    found: dict[tuple[str, str], dict] = {}
    for path in modules():
        body = ast.parse((ROOT / path).read_text(encoding="utf-8")).body
        text_of = with_sole_user_helpers(body, lambda n: tokens(n).split("\n"))
        for node in body:
            if isinstance(node, ast.FunctionDef | ast.AsyncFunctionDef | ast.ClassDef):
                name = node.name
            elif isinstance(node, ast.Assign | ast.AnnAssign):
                target = node.targets[0] if isinstance(node, ast.Assign) else node.target
                if not isinstance(target, ast.Name):
                    continue
                name = target.id
            else:
                continue
            hits = _hits("\n".join(text_of[id(node)]), tps)
            if hits:
                _add(found, (path, name), hits, node.end_lineno - node.lineno + 1)
            # A table that names SHARED_AT or more topics is also indexed entry by entry, so a topic's own row in a
            # shared table (a decision, a price) is listed under that topic and not only under "Shared across topics".
            value = getattr(node, "value", None)
            if len(hits) >= SHARED_AT and isinstance(value, ast.Dict):
                for key, item in zip(value.keys, value.values):
                    if isinstance(key, ast.Constant) and isinstance(key.value, str):
                        sub = _hits(tokens(key) + "\n" + tokens(item), tps)
                        if sub:
                            _add(found, (path, f'{name}["{key.value}"]'), sub, item.end_lineno - key.lineno + 1)
    return {"topics": tps, "found": found, "homes": {p: home(p, tps) for p in modules()}}


def _status() -> dict[str, str]:
    seeds = json.loads((ROOT / "validation" / "production_reachability.json").read_text()).get("module_seed_class", {})
    return {m: STATUS.get(c, c.lower()) for m, c in seeds.items()}


def _module(path: str) -> str:
    return ".".join(Path(path).with_suffix("").parts).removesuffix(".__init__")


def index(data: dict | None = None) -> dict:
    """Per topic: home modules, area-folder definitions, definitions elsewhere; plus the shared definitions."""
    data = data or scan()
    tps, found, homes = data["topics"], data["found"], data["homes"]
    per = {t: {"home": sorted(p for p, h in homes.items() if h == t), "folder": defaultdict(list),
               "elsewhere": defaultdict(list)} for t in tps}
    shared = []
    for (path, name), entry in sorted(found.items()):
        if len(entry["topics"]) >= SHARED_AT:
            shared.append((path, name, sorted(entry["topics"])))
            continue
        for t, evidence in entry["topics"].items():
            h = homes.get(path)
            if h == t:
                continue
            where = "folder" if h and h.startswith("area:") and h[5:] == tps[t].area else "elsewhere"
            per[t][where][path].append((name, evidence, entry["lines"]))
    area_modules = defaultdict(list)
    for path, h in sorted(homes.items()):
        if h and h.startswith("area:") and not path.endswith("__init__.py"):
            area_modules[h[5:]].append(path)
    return {"topics": tps, "per": per, "shared": shared, "area_modules": area_modules}


def _render_body(idx: dict | None = None) -> str:
    idx = idx or index()
    tps, per, status = idx["topics"], idx["per"], _status()

    def st(path: str) -> str:
        return status.get(_module(path), "status unknown")

    out = ["# Clinical areas in the economics code", "",
           "Generated by `python -m tools.dev.areas` from the code; do not edit by hand. For each clinical topic: its "
           "home modules, and every top-level table, function or class elsewhere in `econ/` whose code names the "
           "topic's genes or terms, with that evidence in brackets. Docstrings and comments do not count. A definition "
           f"that names {SHARED_AT} or more topics is listed once, under [Shared across topics](#shared-across-topics); "
           "when it is a table, each of its rows (`TABLE[\"key\"]`) is also listed under the topics that row names. "
           "Status is the module's reach in production (`validation/production_reachability.json`). "
           "`python -m tools.dev.areas --topic NAME` prints one topic with each definition's size.", "",
           "| Area | Topic | Genes, and where they come from | Home | Defined elsewhere |", "|---|---|---|---|---|"]
    order = sorted(tps, key=lambda t: (tps[t].area, t))
    for t in order:
        p = per[t]
        n = sum(len(v) for v in p["elsewhere"].values()) + sum(len(v) for v in p["folder"].values())
        files = len(set(p["elsewhere"]) | set(p["folder"]))
        genes = (f"{', '.join(tps[t].genes)} ({tps[t].source})" if tps[t].genes
                 else f"none, terms only ({tps[t].source})")
        homes = ", ".join(f"`{Path(h).name}`" for h in p["home"]) or "none"
        out.append(f"| {tps[t].area} | [{t}](#{t}) | {genes} | {homes} | {n} in {files} files |")
    for area in sorted({tps[t].area for t in tps}):
        folder = "the pediatric research models" if area == "pediatric" else f"`econ/pathways/{area}/`"
        out += ["", f"## {area} ({folder})"]
        if idx["area_modules"].get(area):
            out += ["", "Modules in the folder tied to no one topic: "
                    + ", ".join(f"`{Path(p).name}` ({st(p)})" for p in idx["area_modules"][area]) + "."]
        for t in [t for t in order if tps[t].area == area]:
            p = per[t]
            out += ["", f"### {t}", ""]
            out.append("Home: " + (", ".join(f"`{h}` ({st(h)})" for h in p["home"]) or "none") + ".")
            for label, key in (("In the area folder", "folder"), ("Elsewhere", "elsewhere")):
                if not p[key]:
                    continue
                out += ["", f"{label}:", ""]
                for path in sorted(p[key]):
                    defs = ", ".join(f"`{name}` [{', '.join(ev)}]" for name, ev, _ in sorted(p[key][path]))
                    out.append(f"- `{path}` ({st(path)}): {defs}")
    out += ["", "## Shared across topics", "",
            f"{len(idx['shared'])} definitions name {SHARED_AT} or more topics. They assemble many areas, so a split "
            "by area takes them apart last.", ""]
    by_path = defaultdict(list)
    for path, name, names in idx["shared"]:
        by_path[path].append((name, names))
    for path in sorted(by_path):
        out.append(f"- `{path}` ({st(path)}): " + "; ".join(f"`{n}` ({', '.join(ts)})" for n, ts in by_path[path]))
    return "\n".join(out) + "\n"


def topic_report(name: str) -> str:
    idx = index()
    if name not in idx["topics"]:
        raise SystemExit(f"no topic {name!r}; topics: {', '.join(sorted(idx['topics']))}")
    t, p = idx["topics"][name], idx["per"][name]
    out = [f"{name} ({t.area}): genes {', '.join(t.genes) or 'none'}; terms {', '.join(t.terms + t.exact_terms)}",
           "home: " + (", ".join(p["home"]) or "none")]
    for label, key in (("in the area folder", "folder"), ("elsewhere", "elsewhere")):
        for path in sorted(p[key]):
            for def_name, ev, lines in sorted(p[key][path]):
                out.append(f"  {label:18s} {path:52s} {def_name:40s} {lines:5d} lines  [{', '.join(ev)}]")
    shared = [(path, n) for path, n, names in idx["shared"] if name in names]
    out.append(f"also named in {len(shared)} shared definitions: " + ", ".join(f"{Path(a).name}::{b}" for a, b in shared[:12]))
    return "\n".join(out)


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    mode = ap.add_mutually_exclusive_group()
    mode.add_argument("--check", action="store_true")
    mode.add_argument("--topic")
    args = ap.parse_args(argv)
    if args.topic:
        print(topic_report(args.topic))
        return 0
    text = render()
    if args.check:
        fresh = OUT.exists() and OUT.read_text() == text
        print("fresh" if fresh else f"stale: rerun `python -m tools.dev.areas` to rewrite {OUT.relative_to(ROOT)}")
        return 0 if fresh else 1
    OUT.write_text(text)
    print(f"wrote {OUT.relative_to(ROOT)} ({len(topics())} topics)")
    return 0


def render(idx: dict | None = None) -> str:
    """The index page, with the repository's disclaimer under its title."""
    from core import release_notice as _rn
    return _rn.apply(OUT, _render_body(idx))


if __name__ == "__main__":
    raise SystemExit(main())
