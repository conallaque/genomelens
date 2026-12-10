# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The program index: where every part of the program lives and what connects to it, generated from the code.

Layer: outside the product (developer tooling). Owner, 2026-11-06: "keep going after with indexing the program", after
the topic indexes that list "every file, function, test, decision and source" and the reference sheets for sources
(`docs/reference/SOURCES.md`) and equations (`docs/reference/ECONOMIC_MODELS.md`). This brings those together for the
whole program, written under `docs/reference/`:

- `PROGRAM_INDEX.md`: the front page, with the packages, every analysis a run makes (the stage, the function that
  computes it and the report page that shows it, from `validation/connections.json`), the clinical topics and how to
  look anything up;
- `program/features/<topic>.md`: each clinical topic of `econ/AREAS.md` followed through every package, not only the
  economics: the definitions whose code names it (detection, economics, pipeline stages, report pages, tools), the
  code that calls them, the pipeline values and report pages it reaches (`validation/connections.json`), and its
  tests, decisions, sources and equations;
- `program/<package>.md`: every module of the product and the tools, with its functions, classes, methods and
  constants (first docstring sentence and parameters), what uses it, the tests that import it, the pipeline values it
  makes, receives or shows, and the decisions, sources and equation sections that name it;
- `program/names-*.md`: every public function, class and constant, alphabetically, linked to its module;
- `program/decisions.md`, `program/tests.md` and `program/data.md`: each logged decision and where the code names it;
  each test file with what it imports and the topics it names; each data file with the code that names it;
- `program/aliases.md`: every old module path a restructure move left as an alias, linked to the module holding its
  code now.

"Used by" follows a name through a module that only passes it on (a package `__init__.py`, or a hub such as
`pipeline/common.py` that imports what the stages use), so a stage that takes `analyze_ancestry` from the hub is listed
as a user of `ancestry/pca.py`. A topic's citations from other code count only within `NEAR_LINES` of where that code
names the topic.

What is read: every tracked `.py` file (its syntax tree and text; nothing is imported or run except the topic tables
`tools/dev/areas.py` reads), `docs/decisions/DECISION_LOG.md`, the section anchors of `docs/reference/models/*.md`,
`validation/connections.json`, `validation/production_reachability.json`, `tests/tiers.json` and the PubMed cache of
the sources sheet. Data files are listed by name from `git ls-files` and never opened, so no genotype export or lab
file is read. Code modules whose names contain "personal" are listed like any other code: they are program code (the
package READMEs list them too) and only their syntax tree and text are read. Alias files left at old paths by the
restructure are not listed (each names its new home), nor are package `__init__.py` files that define nothing (their
docstrings describe the package pages). Topics follow `tools/dev/areas.py`: a definition names a topic when its code
(names, attributes and string values, not docstrings or comments) names the topic's genes or terms; the developer
tools in `tools/dev/` are not scanned for topics, since they name every topic to index it. No line numbers are
written, so an edit that leaves names, docstrings, imports and citations alone does not make the index stale;
`tests/structure/test_program_index_fresh.py` fails when it is.

    python -m tools.dev.program_index                      rewrite docs/reference/PROGRAM_INDEX.md and program/
    python -m tools.dev.program_index --check              exit 1 if any page is stale
    python -m tools.dev.program_index --module econ.voi.value_of_information     one module's entry
"""
from __future__ import annotations

import argparse
import ast
import json
import re
import subprocess
import sys
from collections import defaultdict, deque
from dataclasses import dataclass, field
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from tools.dev import areas, sources_index  # noqa: E402
from tools.dev.code_metrics import (  # noqa: E402
    LAYERS,
    PRODUCT_DIRS,
    PRODUCT_FILES,
    alias_targets,
    module_name,
    tracked_python,
)
from tools.dev.package_tables import CLS, LABEL  # noqa: E402

OUT_DIR = ROOT / "docs" / "reference"
FRONT = OUT_DIR / "PROGRAM_INDEX.md"
PAGES = OUT_DIR / "program"
DECISION_LOG = ROOT / "docs" / "decisions" / "DECISION_LOG.md"
MODELS = OUT_DIR / "models"
CONNECTIONS = ROOT / "validation" / "connections.json"
TIERS = ROOT / "tests" / "tiers.json"
GENERATED = "Generated by `python -m tools.dev.program_index` from the code; do not edit by hand."
#: the folders whose files the data page lists, by name only (never opened)
DATA_DIRS = ("data", "cpic_data")
#: tools that name every topic in order to index the code by topic, so they are not scanned for topics
TOPIC_SCAN_SKIP = ("tools/dev/",)
#: the order packages are shown in: the layers bottom up, then the entry points and everything outside the product
PACKAGE_ORDER = ("core", "risk", "pgx", "wellness", "ancestry", "econ", "report", "interpret", "pipeline", "serve",
                 "entry-points", "tools", "other-code")
PACKAGE_TITLES = {
    "core": "Foundation: input, QC, loci, identity, provenance, privacy",
    "risk": "Analysis: ClinVar variants, carrier status, polygenic scores, gene detection",
    "pgx": "Analysis: pharmacogenomics",
    "wellness": "Analysis: nutrition, exercise, supplements, bloodwork and other panels",
    "ancestry": "Analysis: haplogroups, admixture, local and deep ancestry",
    "econ": "Economics",
    "report": "Presentation: the HTML report",
    "interpret": "Presentation: local-model interpretation",
    "pipeline": "Orchestration: one run as ordered stages",
    "serve": "Local service: the run store, the runner and the local API",
    "entry-points": "Entry points at the top of the repository",
    "tools": "Standalone tools",
    "other-code": "Other code: scripts, validation helpers, code kept with the docs",
}
NAME_PAGES = (("a-c", "abc"), ("d-f", "def"), ("g-l", "ghijkl"), ("m-o", "mno"), ("p-r", "pqr"), ("s", "s"),
              ("t-z", "tuvwxyz_"))
_CONST = re.compile(r"^_?[A-Z][A-Z0-9_]*$")
_DECISION_ID = re.compile(r"\bD-(\d{3})\b")
_PY_PATH = re.compile(r"`((?:[\w-]+/)*[\w-]+\.py)")
_ABBREVIATIONS = ("e.g.", "i.e.", "vs.", "et al.", "cf.", "approx.", "Fig.", "No.")


# ── reading the code ────────────────────────────────────────────────────────────────────────────────────────────────

@dataclass
class Definition:
    name: str              # "f", "Cls", "Cls.method" or "CONST"
    kind: str              # "function", "class", "method" or "constant"
    params: str
    doc: str

    @property
    def public(self) -> bool:
        return not self.name.rsplit(".", 1)[-1].startswith("_")


@dataclass
class Module:
    path: str
    dotted: str
    doc: str
    defs: list[Definition] = field(default_factory=list)
    decisions: set[str] = field(default_factory=set)       # D-ids its text names


@dataclass
class FileScan:
    """One pass over a file's syntax tree."""
    imports: list = field(default_factory=list)              # Import and ImportFrom nodes, inside functions too
    attrs: list = field(default_factory=list)                # outermost attribute chains (`a.b.c`, not `a.b`)
    strings: set[str] = field(default_factory=set)           # string values, docstrings left out
    tokens: dict[int, list[str]] = field(default_factory=lambda: defaultdict(list))   # id(statement) -> tokens
    all_tokens: list[str] = field(default_factory=list)


def dotted_of(path: str) -> str:
    return module_name(path).removesuffix(".__init__")


def first_sentence(text: str, limit: int = 300) -> str:
    """The first sentence of a text, its whitespace collapsed, cut at a word if it runs past `limit` characters."""
    text = " ".join(text.split())
    for abbr in _ABBREVIATIONS:
        text = text.replace(abbr + " ", abbr + "\0")
    head = re.split(r"(?<=[a-z0-9)\]\"'`][.!?])\s+(?=[A-Z(\"'`])", text, maxsplit=1)[0].replace("\0", " ")
    if len(head) <= limit:
        return head
    return head[:limit].rsplit(" ", 1)[0].rstrip(",;:") + " ..."


def summary(doc: str | None) -> str:
    """The first sentence of a docstring's first paragraph, without the rule lines (`-----`) under a title."""
    if not doc or not doc.strip():
        return ""
    lines = [ln for ln in doc.strip().split("\n\n", 1)[0].splitlines() if not re.fullmatch(r"\s*[-=~^*#_]{3,}\s*", ln)]
    return first_sentence(" ".join(lines))


def _params(args: ast.arguments, method: bool) -> str:
    names = [a.arg for a in args.posonlyargs + args.args]
    if method and names and names[0] in ("self", "cls"):
        names = names[1:]
    if args.vararg:
        names.append("*" + args.vararg.arg)
    elif args.kwonlyargs:
        names.append("*")
    names += [a.arg for a in args.kwonlyargs]
    if args.kwarg:
        names.append("**" + args.kwarg.arg)
    return ", ".join(names)


def _class_takes(node: ast.ClassDef) -> str:
    """What a class is built from: its `__init__` parameters, else its annotated fields (dataclasses, TypedDicts)."""
    for item in node.body:
        if isinstance(item, ast.FunctionDef) and item.name == "__init__":
            return _params(item.args, method=True)
    return ", ".join(item.target.id for item in node.body
                     if isinstance(item, ast.AnnAssign) and isinstance(item.target, ast.Name))


def top_statements(tree: ast.Module) -> list[ast.stmt]:
    """The module's top-level statements, with the bodies of top-level `if` and `try` blocks opened one level, where
    modules define fallbacks."""
    out: list[ast.stmt] = []
    for node in tree.body:
        if isinstance(node, ast.If):
            out += node.body + node.orelse
        elif isinstance(node, ast.Try):
            out += node.body + [s for h in node.handlers for s in h.body] + node.orelse + node.finalbody
        else:
            out.append(node)
    return out


def _target_names(target: ast.expr) -> list[str]:
    if isinstance(target, ast.Name):
        return [target.id]
    if isinstance(target, ast.Tuple | ast.List):
        return [n for elt in target.elts for n in _target_names(elt)]
    return []


def _comment_above(lines: list[str], lineno: int) -> str:
    """The `#:` comment block right above a line, joined."""
    block, i = [], lineno - 2
    while i >= 0 and lines[i].strip().startswith("#:"):
        block.append(lines[i].strip()[2:].strip())
        i -= 1
    return first_sentence(" ".join(reversed(block))) if block else ""


def definitions(tree: ast.Module, lines: list[str]) -> list[Definition]:
    """Every top-level function, class (with its public methods) and UPPER_CASE constant. A constant's description is
    the `#:` comment above it, when it has one."""
    out: list[Definition] = []
    seen: set[str] = set()

    def add(d: Definition) -> None:
        if d.name not in seen:
            seen.add(d.name)
            out.append(d)
    for node in top_statements(tree):
        if isinstance(node, ast.FunctionDef | ast.AsyncFunctionDef):
            add(Definition(node.name, "function", _params(node.args, False), summary(ast.get_docstring(node))))
        elif isinstance(node, ast.ClassDef):
            add(Definition(node.name, "class", _class_takes(node), summary(ast.get_docstring(node))))
            for item in node.body:
                if isinstance(item, ast.FunctionDef | ast.AsyncFunctionDef) and not item.name.startswith("_"):
                    add(Definition(f"{node.name}.{item.name}", "method", _params(item.args, True),
                                   summary(ast.get_docstring(item))))
        elif isinstance(node, ast.Assign | ast.AnnAssign):
            targets = node.targets if isinstance(node, ast.Assign) else [node.target]
            doc = _comment_above(lines, node.lineno)
            for t in targets:
                for name in _target_names(t):
                    if _CONST.match(name):
                        add(Definition(name, "constant", "", doc))
    return out


def scan_file(tree: ast.Module) -> FileScan:
    """Imports, attribute chains, string values and the tokens of each top-level statement, in one walk. The tokens
    follow `tools/dev/areas.py` `tokens`: names, attributes, definition and argument names, imported names and string
    values, with docstrings left out."""
    owners = {id(s) for s in top_statements(tree)}
    fs = FileScan()
    skip: set[int] = set()
    inner: set[int] = set()
    queue: deque = deque([(tree, None)])
    while queue:
        node, owner = queue.popleft()
        if id(node) in owners:
            owner = id(node)
        if isinstance(node, ast.FunctionDef | ast.AsyncFunctionDef | ast.ClassDef | ast.Module) and node.body:
            first = node.body[0]
            if isinstance(first, ast.Expr) and isinstance(first.value, ast.Constant) and isinstance(first.value.value, str):
                skip.add(id(first.value))
        tok: list[str] = []
        if isinstance(node, ast.Name):
            tok = [node.id]
        elif isinstance(node, ast.Attribute):
            tok = [node.attr]
            if isinstance(node.value, ast.Attribute):
                inner.add(id(node.value))
            if id(node) not in inner:
                fs.attrs.append(node)
        elif isinstance(node, ast.FunctionDef | ast.AsyncFunctionDef | ast.ClassDef):
            tok = [node.name]
        elif isinstance(node, ast.alias):
            tok = [node.name, node.asname or ""]
        elif isinstance(node, ast.ImportFrom):
            fs.imports.append(node)
            tok = [node.module] if node.module else []
        elif isinstance(node, ast.Import):
            fs.imports.append(node)
        elif isinstance(node, ast.arg):
            tok = [node.arg]
        elif isinstance(node, ast.Constant) and isinstance(node.value, str) and id(node) not in skip:
            tok = [node.value]
            fs.strings.add(node.value)
        if tok:
            fs.all_tokens += tok
            if owner is not None:
                fs.tokens[owner] += tok
        queue.extend((child, owner) for child in ast.iter_child_nodes(node))
    return fs


def _resolve_from(path: str, node: ast.ImportFrom) -> str | None:
    """The absolute module a `from ... import` names, relative imports resolved against the file's package."""
    if node.level == 0:
        return node.module
    dotted = module_name(path)
    package = dotted.removesuffix(".__init__") if path.endswith("__init__.py") else dotted.rpartition(".")[0]
    parts = package.split(".") if package else []
    if node.level > 1:
        parts = parts[: len(parts) - (node.level - 1)]
    base = ".".join(parts)
    if node.module:
        return f"{base}.{node.module}" if base else node.module
    return base or None


def _chain(node: ast.expr) -> list[str] | None:
    """`a.b.c` as ["a", "b", "c"], or None when the expression is not a plain dotted name."""
    parts: list[str] = []
    while isinstance(node, ast.Attribute):
        parts.append(node.attr)
        node = node.value
    if not isinstance(node, ast.Name):
        return None
    return [node.id, *reversed(parts)]


def _module_level(body: list[ast.stmt]):
    """Every statement that runs at import time: the top level and the bodies of `try`, `if` and `with` there, never
    the inside of a function or class."""
    for node in body:
        yield node
        if isinstance(node, ast.Try):
            for part in (node.body, *[h.body for h in node.handlers], node.orelse, node.finalbody):
                yield from _module_level(part)
        elif isinstance(node, ast.If):
            yield from _module_level(node.body)
            yield from _module_level(node.orelse)
        elif isinstance(node, ast.With):
            yield from _module_level(node.body)


def reexports_of(path: str, tree: ast.Module) -> dict[str, tuple[str, str]]:
    """{name: (module, name)} for the names a module imports from elsewhere at import time and so offers as its own.

    A package `__init__.py` that only passes names on, and a hub such as `pipeline/modules.py` or `pipeline/common.py`
    that imports what the stages use (often inside `try`, with a `None` fallback), both count: a stage that takes
    `analyze_ancestry` from `pipeline.common` uses `ancestry.pca`. A name the module defines itself with `def` or
    `class` is its own, not a re-export."""
    own = {n.name for n in tree.body if isinstance(n, ast.FunctionDef | ast.AsyncFunctionDef | ast.ClassDef)}
    out = {}
    for node in _module_level(tree.body):
        if isinstance(node, ast.ImportFrom):
            base = _resolve_from(path, node)
            for a in node.names:
                name = a.asname or a.name
                if base and a.name != "*" and name not in own:
                    out[name] = (base, a.name)
    return out


def uses(path: str, fs: FileScan, known: set[str], aliases: dict[str, str],
         reexports: dict[str, dict[str, tuple[str, str]]]) -> dict[str, set[str]]:
    """{repository module: the names this file reads from it}, for every repository module it imports, inside
    functions too (an empty set: the module is imported and no name of it is read). An import of an alias left at an
    old path counts for the module it points to, and a name taken from a package that only passes it on counts for
    the module that defines it."""
    def canon(mod: str) -> str:
        return aliases.get(mod, mod)
    out: dict[str, set[str]] = defaultdict(set)
    bound: dict[str, str] = {}                              # local name -> the module it holds
    for node in fs.imports:
        if isinstance(node, ast.Import):
            for a in node.names:
                mod = canon(a.name)
                if mod in known:
                    out.setdefault(mod, set())
                if a.asname:
                    bound[a.asname] = mod
                else:
                    bound[a.name.split(".")[0]] = a.name.split(".")[0]
            continue
        base = _resolve_from(path, node)
        if not base:
            continue
        base = canon(base)
        for a in node.names:
            sub = canon(f"{base}.{a.name}")
            if a.name != "*" and sub in known:
                out.setdefault(sub, set())
                bound[a.asname or a.name] = sub
            elif base in known:
                if a.name != "*":
                    out[base].add(a.name)
                else:
                    out.setdefault(base, set())
    for node in fs.attrs:
        chain = _chain(node)
        if not chain or chain[0] not in bound:
            continue
        mod = bound[chain[0]]
        for part in chain[1:]:
            nxt = canon(f"{mod}.{part}")
            if nxt in known:
                mod = nxt
                out.setdefault(mod, set())
                continue
            if mod in known:
                out[mod].add(part)
            break
    for base in [b for b in out if b in reexports]:
        for name in sorted(out[base] & set(reexports[base])):
            target, real = canon(reexports[base][name][0]), reexports[base][name][1]
            for _hop in range(5):                       # a hub may take the name from another hub (common -> analyze)
                nxt = reexports.get(target, {}).get(real)
                if not nxt or canon(nxt[0]) not in known:
                    break
                target, real = canon(nxt[0]), nxt[1]
            if target in known:
                out[target].add(real)
                out[base].discard(name)
    return out


# ── what the rest of the repository says about the code ─────────────────────────────────────────────────────────────

def _split_row(line: str) -> list[str]:
    return [c.strip() for c in re.split(r"(?<!\\)\|", line.strip().strip("|"))]


def logged_decisions() -> dict[str, dict]:
    """The decision log's logged rows: {"D-038": {"date", "decision", "affects", "enforced"}}."""
    text = DECISION_LOG.read_text(encoding="utf-8")
    section = text.split("## Logged decisions", 1)[1].split("\n## ", 1)[0]
    out = {}
    for line in section.splitlines():
        if not re.match(r"\|\s*D-\d{3}\s*\|", line):
            continue
        cells = _split_row(line) + [""] * 6
        out[cells[0]] = {"date": cells[1], "decision": cells[2], "affects": cells[3], "enforced": cells[4]}
    return out


def dated_decisions() -> tuple[str, list[dict]]:
    """The heading and rows of the decision log's "Dated project decisions recorded in the code" table."""
    text = DECISION_LOG.read_text(encoding="utf-8")
    m = re.search(r"(?m)^## (Dated owner decisions recorded in the code.*)$", text)
    if not m:
        return "", []
    rows = []
    for line in text[m.end():].split("\n## ", 1)[0].splitlines():
        cells = _split_row(line)
        if len(cells) >= 4 and cells[0].isdigit():
            rows.append({"date": cells[1], "path": cells[2].strip("`"), "where": cells[3].strip("`")})
    return m.group(1), rows


def github_anchor(heading: str) -> str:
    """The anchor GitHub gives a heading."""
    return re.sub(r"[^\w\- ]", "", heading.strip().lower()).replace(" ", "-")


def equation_sections() -> list[dict]:
    """Every anchored section of the economic-models pages, with its title and the `.py` files it names."""
    out = []
    for page in sorted(MODELS.glob("*.md")):
        parts = re.split(r'<a id="([abc]\d{3})"></a>', page.read_text(encoding="utf-8"))
        for aid, chunk in zip(parts[1::2], parts[2::2], strict=False):
            m = re.search(r"(?m)^#{1,6}\s+(.*)$", chunk)
            out.append({"id": aid, "page": page.name, "title": m.group(1).strip() if m else aid,
                        "paths": set(_PY_PATH.findall(chunk))})
    return out


def sources_anchors() -> set[str]:
    """The PMIDs the sources sheet has an anchor for."""
    return set(re.findall(r'<a id="pmid-(\d+)"></a>', (OUT_DIR / "SOURCES.md").read_text(encoding="utf-8")))


def tracked(dirs: tuple[str, ...]) -> list[str]:
    out = subprocess.run(["git", "ls-files", "-z", "--", *dirs], cwd=ROOT, capture_output=True,
                         check=True).stdout.decode().split("\0")
    return sorted(p for p in out if p)


def data_readers(data_files: list[str], strings: dict[str, set[str]]) -> tuple[dict, dict]:
    """{data file: code that names it} and {data folder: code that names it}. A file is named by its path, or by its
    file name with its folder's name; a folder by its path, or by its name with the name of the folder above it."""
    files: dict[str, set[str]] = defaultdict(set)
    folders: dict[str, set[str]] = defaultdict(set)
    by_name: dict[str, list[str]] = defaultdict(list)
    for f in data_files:
        by_name[Path(f).name].append(f)
    all_folders = sorted({str(Path(f).parent) for f in data_files})
    for code, s in strings.items():
        paths = [x for x in s if "data/" in x or x.startswith(DATA_DIRS)]
        parts = {piece for x in s for piece in x.split("/") if piece}
        for f in data_files:
            if any(f in x for x in paths):
                files[f].add(code)
        for name in parts & set(by_name):
            for f in by_name[name]:
                parent = Path(f).parent
                if parent.name in parts or any(str(parent) in x for x in paths):
                    files[f].add(code)
        for folder in all_folders:
            p = Path(folder)
            if any(folder in x for x in paths) or (len(p.parts) > 1 and p.name in parts and p.parent.name in parts):
                folders[folder].add(code)
    return files, folders


# ── the index ───────────────────────────────────────────────────────────────────────────────────────────────────────

def page_of(path: str) -> str:
    """The page a module is listed on: one per package, the economics and the tools split by subfolder."""
    parts = path.split("/")
    if len(parts) == 1:
        return "entry-points"
    if parts[0] in ("econ", "tools"):
        return parts[0] if len(parts) == 2 else f"{parts[0]}-{parts[1]}"
    return parts[0] if parts[0] in PRODUCT_DIRS else "other-code"


def package_of(path: str) -> str:
    page = page_of(path)
    return page.split("-", 1)[0] if page.startswith(("econ", "tools")) else page


def anchor(dotted: str) -> str:
    return dotted.replace(".", "-")


@dataclass
class Index:
    modules: dict[str, Module]                                  # path -> module (product, tools, other code)
    tests: dict[str, dict]                                      # test path -> {"doc", "uses", "decisions"}
    users: dict[str, dict[str, set[str]]]                       # dotted -> {user path: names}
    test_users: dict[str, set[str]]                             # dotted -> test paths
    cites: dict[str, dict[str, set[str]]]                       # path -> {kind: keys}
    topics: dict                                                # areas.Topic by name
    found: dict                                                 # (path, name) -> {"topics": {topic: evidence}}
    homes: dict[str, str | None]
    test_topics: dict[str, dict[str, list[str]]]                # test path -> {topic: evidence}
    segments: dict[tuple[str, str], str]                        # (path, name) -> source text of the definition
    decisions: dict[str, dict]
    dated_heading: str
    dated: list[dict]
    sections: list[dict]
    connections: dict
    pmid_anchors: set[str]
    pubmed: dict
    data_files: list[str]
    data_readers: dict[str, set[str]]
    folder_readers: dict[str, set[str]]
    tiers: dict[str, str]
    aliases: dict[str, str]
    package_docs: dict[str, str]                                # page -> its package's docstring sentence
    by_dotted: dict[str, str] = field(default_factory=dict)     # dotted -> path

    def link(self, path: str, frm: str = "") -> str:
        """A Markdown link to a module's entry, from a page at depth `frm` ("" for program/, "../" below it)."""
        return f"[`{path}`]({frm}{page_of(path)}.md#{anchor(dotted_of(path))})"


class TopicMatcher:
    """`tools/dev/areas.py` `_hits`, with a cheap first look: every topic pattern holds its gene symbol or term
    literally, so a pattern whose label is not in the text, in any case, cannot match it."""
    def __init__(self, tps: dict) -> None:
        self.patterns = [(t.name, label.lower(), label, rx) for t in tps.values() for label, rx in t.patterns]

    def hits(self, text: str) -> dict[str, list[str]]:
        low = text.lower()
        out: dict[str, set[str]] = defaultdict(set)
        for topic, key, label, rx in self.patterns:
            if key in low and rx.search(text):
                out[topic].add(label)
        return {t: sorted(v) for t, v in out.items()}


def _scan_definitions(path: str, tree: ast.Module, fs: FileScan, match: TopicMatcher, found: dict, segments: dict,
                      lines: list[str]) -> None:
    """`tools/dev/areas.py` `scan` for one module of any package: every top-level definition that names a topic, and
    each row of a table that names SHARED_AT or more topics. A definition also names what the private helpers only
    it uses name (`areas.with_sole_user_helpers`)."""
    nodes = top_statements(tree)
    tokens = areas.with_sole_user_helpers(nodes, lambda n: fs.tokens.get(id(n), []))
    for node in nodes:
        if isinstance(node, ast.FunctionDef | ast.AsyncFunctionDef | ast.ClassDef):
            name = node.name
        elif isinstance(node, ast.Assign | ast.AnnAssign):
            target = node.targets[0] if isinstance(node, ast.Assign) else node.target
            if not isinstance(target, ast.Name):
                continue
            name = target.id
        else:
            continue
        hits = match.hits("\n".join(tokens[id(node)]))
        if not hits:
            continue
        areas._add(found, (path, name), hits, 0)
        segments[(path, name)] = segments.get((path, name), "") + "\n".join(lines[node.lineno - 1:node.end_lineno])
        value = getattr(node, "value", None)
        if len(hits) >= areas.SHARED_AT and isinstance(value, ast.Dict):
            for key, item in zip(value.keys, value.values, strict=False):
                if isinstance(key, ast.Constant) and isinstance(key.value, str):
                    sub = match.hits(areas.tokens(key) + "\n" + areas.tokens(item))
                    if sub:
                        row = f'{name}["{key.value}"]'
                        areas._add(found, (path, row), sub, 0)
                        segments[(path, row)] = "\n".join(lines[key.lineno - 1:item.end_lineno])


def _defines_nothing(path: str, tree: ast.Module) -> bool:
    """A package `__init__.py` with no function, class or assignment of its own (`__all__` aside)."""
    def defines(n: ast.stmt) -> bool:
        if isinstance(n, ast.FunctionDef | ast.AsyncFunctionDef | ast.ClassDef):
            return True
        if isinstance(n, ast.Assign | ast.AnnAssign):
            targets = n.targets if isinstance(n, ast.Assign) else [n.target]
            return not any(isinstance(t, ast.Name) and t.id == "__all__" for t in targets)
        return False
    return path.endswith("__init__.py") and not any(defines(n) for n in tree.body)


def build() -> Index:
    paths = tracked_python()
    aliases = alias_targets(paths)
    known = {dotted_of(p) for p in paths} | set(aliases)
    tps = areas.topics()
    match = TopicMatcher(tps)
    parsed: dict[str, tuple[str, ast.Module]] = {}
    package_docs: dict[str, str] = {}
    reexports: dict[str, dict[str, tuple[str, str]]] = {}
    for path in paths:
        if module_name(path) in aliases:
            continue
        text = (ROOT / path).read_text(encoding="utf-8", errors="replace")
        try:
            tree = ast.parse(text)
        except SyntaxError:
            continue
        if _defines_nothing(path, tree):
            parts = path.split("/")
            if len(parts) == 2 or (len(parts) == 3 and parts[0] in ("econ", "tools")):   # the folder a page lists
                package_docs[page_of(path.replace("/__init__.py", "/x.py"))] = summary(ast.get_docstring(tree))
        rx = reexports_of(path, tree)
        if rx:
            reexports[dotted_of(path)] = rx
        parsed[path] = (text, tree)
    modules: dict[str, Module] = {}
    tests: dict[str, dict] = {}
    users: dict[str, dict[str, set[str]]] = defaultdict(dict)
    test_users: dict[str, set[str]] = defaultdict(set)
    found: dict = {}
    segments: dict = {}
    test_topics: dict = {}
    strings: dict[str, set[str]] = {}
    cites: dict[str, dict[str, set[str]]] = {}
    for path, (text, tree) in parsed.items():
        fs = scan_file(tree)
        named = {f"D-{n}" for n in _DECISION_ID.findall(text)}
        used = uses(path, fs, known, aliases, reexports)
        if path.startswith("tests/"):
            tests[path] = {"doc": summary(ast.get_docstring(tree)), "uses": used, "decisions": named}
            for mod in used:
                test_users[mod].add(path)
            hits = match.hits("\n".join(fs.all_tokens))
            if hits:
                test_topics[path] = hits
            continue
        if _defines_nothing(path, tree):
            continue
        lines = text.splitlines()
        modules[path] = Module(path, dotted_of(path), summary(ast.get_docstring(tree)), definitions(tree, lines), named)
        for mod, names in used.items():
            if mod != dotted_of(path):
                users[mod].setdefault(path, set()).update(names)
        if (path.split("/", 1)[0] in (*PRODUCT_DIRS, "tools") or path in PRODUCT_FILES) \
                and not path.startswith(TOPIC_SCAN_SKIP):
            _scan_definitions(path, tree, fs, match, found, segments, lines)
        strings[path] = fs.strings
        kinds: dict[str, set[str]] = defaultdict(set)
        for kind, key, _s, _e in sources_index._from_text(text):
            kinds[kind].add(key)
        cites[path] = kinds
    homes = {p: areas.home(p, tps) for p in modules if p.startswith("econ/")}
    data_files = tracked(DATA_DIRS)
    files_named, folders_named = data_readers(data_files, strings)
    tiers_json = json.loads(TIERS.read_text(encoding="utf-8"))
    tiers = {}
    for tier in ("full_only", "core", "smoke", "unmeasured"):          # the narrowest tier a file is in wins
        for p in tiers_json.get(tier, []):
            tiers[p] = tier.replace("_", " ")
    heading, dated = dated_decisions()
    idx = Index(modules, tests, users, test_users, cites, tps, found, homes, test_topics, segments,
                logged_decisions(), heading, dated, equation_sections(),
                json.loads(CONNECTIONS.read_text(encoding="utf-8")), sources_anchors(),
                sources_index.load_cache().get("records", {}), data_files, files_named, folders_named, tiers, aliases,
                package_docs)
    idx.by_dotted = {dotted_of(p): p for p in modules}
    return idx


# ── topic views ─────────────────────────────────────────────────────────────────────────────────────────────────────

def topic_entries(idx: Index, topic: str) -> tuple[dict[str, list], list]:
    """{path: [(name, evidence)]} for the definitions naming the topic (shared ones apart), and the shared ones."""
    own: dict[str, list] = defaultdict(list)
    shared = []
    for (path, name), entry in sorted(idx.found.items()):
        if topic not in entry["topics"]:
            continue
        if len(entry["topics"]) >= areas.SHARED_AT:
            shared.append((path, name, sorted(entry["topics"])))
        else:
            own[path].append((name, entry["topics"][topic]))
    return own, shared


def topic_homes(idx: Index, topic: str) -> list[str]:
    return sorted(p for p, h in idx.homes.items() if h == topic)


def topic_modules(idx: Index, topic: str) -> list[str]:
    own, _shared = topic_entries(idx, topic)
    return sorted(set(own) | set(topic_homes(idx, topic)))


def topic_functions(idx: Index, topic: str) -> set[tuple[str, str]]:
    """(dotted module, name) of the topic's own functions and classes, and of every definition in its home modules."""
    own, _shared = topic_entries(idx, topic)
    out = {(dotted_of(p), n) for p, defs in own.items() for n, _ev in defs if "[" not in n}
    for p in topic_homes(idx, topic):
        out |= {(dotted_of(p), d.name) for d in idx.modules[p].defs if d.kind in ("function", "class")}
    return out


def topic_values(idx: Index, topic: str) -> list[tuple[str, dict, list[str], list[str]]]:
    """The pipeline values the topic's own code makes or receives: (value, its record, makers, receivers)."""
    fns = {f"{m}.{n}" for m, n in topic_functions(idx, topic)}
    out = []
    for value, rec in sorted(idx.connections.get("values", {}).items()):
        makers = sorted({f for mb in rec.get("made_by", []) for f in mb.get("by", []) if f in fns})
        receivers = sorted({pt["function"] for pt in rec.get("passed_to", []) if pt.get("function") in fns})
        if makers or receivers:
            out.append((value, rec, makers, receivers))
    return out


def topic_tests(idx: Index, topic: str) -> tuple[list[str], list[str]]:
    """Test files about the topic (they name it among at most two topics, or import a home module), and test files
    that name it among SHARED_AT or more topics."""
    about, among = set(), set()
    for path, hits in idx.test_topics.items():
        if topic in hits:
            (among if len(hits) >= areas.SHARED_AT else about).add(path)
    for p in topic_homes(idx, topic):
        about |= idx.test_users.get(dotted_of(p), set())
    return sorted(about), sorted(among - about)


def topic_decisions(idx: Index, topic: str) -> tuple[list[str], list[dict]]:
    t = idx.topics[topic]
    homes = set(topic_homes(idx, topic))
    logged = [did for did, rec in idx.decisions.items()
              if any(rx.search(rec["decision"] + "\n" + rec["affects"]) for _label, rx in t.patterns)
              or homes & set(_PY_PATH.findall(rec["affects"]))]
    own, _shared = topic_entries(idx, topic)
    own_names = {(p, n) for p, defs in own.items() for n, _ev in defs}
    dated = [r for r in idx.dated if r["path"] in homes or (r["path"], r["where"].split(".")[0]) in own_names]
    return sorted(logged), dated


#: A citation in another definition counts for a topic only within this many lines of a line that names the topic.
#: Without it, one 489-line pediatric function that names the familial-hypercholesterolemia genes on two lines gave that
#: topic 161 of its 178 "other code" PMIDs.
NEAR_LINES = 12


def _near_topic(segment: str, patterns, start: int) -> bool:
    """Whether the character offset `start` of `segment` is within NEAR_LINES of a line naming the topic."""
    lines = segment.splitlines()
    at = segment.count("\n", 0, start)
    lo, hi = max(0, at - NEAR_LINES), min(len(lines), at + NEAR_LINES + 1)
    return any(rx.search(line) for line in lines[lo:hi] for _label, rx in patterns)


def topic_sources(idx: Index, topic: str) -> tuple[dict[str, set[str]], dict[str, dict[str, set[tuple[str, str]]]]]:
    """The sources cited anywhere in the topic's home modules ({kind: keys}), and those cited only inside its other
    definitions ({kind: {key: {(path, definition)}}}), kept apart so each is read with where it comes from. In another
    definition only a citation near where it names the topic counts (`NEAR_LINES`)."""
    homes = topic_homes(idx, topic)
    home: dict[str, set[str]] = defaultdict(set)
    for p in homes:
        for kind, keys in idx.cites.get(p, {}).items():
            home[kind] |= keys
    other: dict[str, dict[str, set[tuple[str, str]]]] = defaultdict(lambda: defaultdict(set))
    own, _shared = topic_entries(idx, topic)
    for path, defs in own.items():
        if path in homes:
            continue
        for name, _ev in defs:
            segment = idx.segments.get((path, name), "")
            for kind, key, start, _e in sources_index._from_text(segment):
                if key not in home.get(kind, ()) and _near_topic(segment, idx.topics[topic].patterns, start):
                    other[kind][key].add((path, name))
    return home, other


def topic_sections(idx: Index, topic: str) -> list[dict]:
    t = idx.topics[topic]
    homes = set(topic_homes(idx, topic))
    return [s for s in idx.sections if homes & s["paths"] or any(rx.search(s["title"]) for _label, rx in t.patterns)]


# ── rendering helpers ───────────────────────────────────────────────────────────────────────────────────────────────

def md(text: str) -> str:
    """Text safe in a Markdown table cell or list item: pipes escaped, angle brackets outside code spans escaped."""
    parts = text.split("`")
    for i in range(0, len(parts), 2):
        parts[i] = parts[i].replace("<", "&lt;").replace(">", "&gt;")
    return "`".join(parts).replace("|", "\\|")


def code_list(names) -> str:
    return ", ".join(f"`{n}`" for n in names)


def plural(n: int, word: str) -> str:
    return f"{n} {word}" if n == 1 else f"{n} {word}s"


def pmid_label(idx: Index, pmid: str) -> str:
    rec = idx.pubmed.get(pmid) or {}
    authors = rec.get("authors") or []
    who = authors[0].rsplit(" ", 1)[0] if authors and " " in authors[0] else (authors[0] if authors else "")
    bits = " ".join(b for b in (who, rec.get("year", "")) if b)
    journal = rec.get("journal", "")
    return md(f"{bits}, {journal}" if bits and journal else bits or journal)


def pmid_item(idx: Index, pmid: str, frm: str) -> str:
    """A PMID linked to its entry in the sources sheet, with its first author, year and journal."""
    link = f"[PMID {pmid}]({frm}../SOURCES.md#pmid-{pmid})" if pmid in idx.pmid_anchors else f"PMID {pmid}"
    label = pmid_label(idx, pmid)
    return f"{link} ({label})" if label else link


def pmid_links(idx: Index, pmids, frm: str) -> str:
    return ", ".join(f"[{p}]({frm}../SOURCES.md#pmid-{p})" if p in idx.pmid_anchors else p
                     for p in sorted(pmids, key=int))


def other_sources(found: dict[str, set[str]]) -> str:
    bits = []
    for kind, label in (("doi", "DOI"), ("pmc", "PMC article"), ("cpt", "CPT/HCPCS"), ("drg", "MS-DRG"),
                        ("dataset", "datasets:"), ("url", "web site")):
        keys = sorted(found.get(kind, ()))
        if not keys:
            continue
        if kind in ("cpt", "drg", "dataset"):
            bits.append(f"{label} {', '.join(keys)}")
        else:
            bits.append(plural(len(keys), label))
    return "; ".join(bits)


def status_of(path: str) -> str:
    if path.startswith("tools/"):
        return "tools"
    if package_of(path) == "other-code":
        return "outside the product"
    return LABEL.get(CLS.get(dotted_of(path), ""), "not classified")


def section_link(s: dict, frm: str) -> str:
    """A link to an equation section, from a page at depth `frm` under program/."""
    return f"[{s['id']}: {md(s['title'])}]({frm}../models/{s['page']}#{s['id']})"


def decision_link(did: str, frm: str) -> str:
    return f"[{did}]({frm}decisions.md#{did.lower()})"


def log_link(idx: Index, frm: str) -> str:
    return f"[log]({frm}../../decisions/DECISION_LOG.md#{github_anchor(idx.dated_heading)})"


# ── module pages ────────────────────────────────────────────────────────────────────────────────────────────────────

def module_values(idx: Index, dotted: str) -> list[str]:
    """What the module does in a run, from the connection map: its stage, and the values it makes, receives and
    shows."""
    made: dict[int, set[str]] = defaultdict(set)
    received, shown = set(), set()
    for value, rec in idx.connections.get("values", {}).items():
        for mb in rec.get("made_by", []):
            if mb.get("module") == dotted or any(f.rpartition(".")[0] == dotted for f in mb.get("by", [])):
                made[mb.get("stage") or 0].add(f"`{value}`")
        if any(pt.get("function", "").rpartition(".")[0] == dotted for pt in rec.get("passed_to", [])):
            received.add(f"`{value}`")
        if any(b.rpartition(".")[0] == dotted for b in (rec.get("report") or {}).get("shown_by", [])):
            shown.add(f"`{value}`")
    for builder, values in idx.connections.get("report_pages", {}).items():
        if builder.rpartition(".")[0] == dotted:
            shown |= {f"`{v}`" for v in values}
    stage = [s["number"] for s in idx.connections.get("stages", []) if s.get("module") == dotted]
    bits = [f"pipeline stage {stage[0]}"] if stage else []
    if made:
        bits.append("makes " + "; ".join(f"{', '.join(sorted(v))} (stage {s})" for s, v in sorted(made.items())))
    for label, items in (("receives", received), ("shows", shown)):
        if items:
            bits.append(f"{label} {', '.join(sorted(items))}")
    return bits


def render_module(idx: Index, m: Module, frm: str = "") -> list[str]:
    out = [f'<a id="{anchor(m.dotted)}"></a>', "", f"### `{m.path}`", ""]
    head = [md(m.doc) if m.doc else "(no module docstring)", f"Runs in: {status_of(m.path)}."]
    topics = sorted({t for (p, _n), e in idx.found.items() if p == m.path for t in e["topics"]}
                    | ({idx.homes[m.path]} if idx.homes.get(m.path) in idx.topics else set()))
    if topics:
        head.append("Topics: " + ", ".join(f"[{t}]({frm}features/{t}.md)" for t in topics) + ".")
    out += [" ".join(head), ""]
    rows = [d for d in m.defs if d.public and (d.kind != "constant" or d.doc)]
    if rows:
        out += ["| Name | Kind | Takes | What it does (first docstring sentence) |", "|---|---|---|---|"]
        for d in rows:
            tag = f'<a id="{anchor(m.dotted)}--{d.name}"></a>' if d.kind != "method" else ""
            takes = f"`{md(d.params)}`" if d.params else ""
            out.append(f"| {tag}`{d.name}` | {d.kind} | {takes} | {md(d.doc)} |")
        out.append("")
    consts = [d.name for d in m.defs if d.public and d.kind == "constant" and not d.doc]
    private = [d.name for d in m.defs if not d.public and d.kind in ("function", "class", "constant")]
    tail = []
    if consts:
        tail.append("Constants: " + ", ".join(f'<a id="{anchor(m.dotted)}--{c}"></a>`{c}`' for c in consts) + ".")
    if private:
        tail.append(f"Private: {code_list(private)}.")
    if tail:
        out += [" ".join(tail), ""]
    facts = []
    used_by = idx.users.get(m.dotted, {})
    if used_by:
        items = [idx.link(p, frm) + (f" ({code_list(sorted(used_by[p]))})" if used_by[p] else "")
                 for p in sorted(used_by)]
        facts.append(f"**Used by** ({len(items)}): " + "; ".join(items))
    tests = sorted(idx.test_users.get(m.dotted, ()))
    if tests:
        facts.append(f"**Tests that import it** ({len(tests)}): " + ", ".join(f"`{t}`" for t in tests))
    run = module_values(idx, m.dotted)
    if run:
        facts.append("**In a run:** " + "; ".join(run))
    logged = sorted(d for d in idx.decisions if m.path in idx.decisions[d]["affects"])
    named = sorted(m.decisions - set(logged))
    dated = sorted({f"{r['date']} (`{r['where']}`)" for r in idx.dated if r["path"] == m.path})
    if logged or named or dated:
        bits = []
        if logged:
            bits.append("logged for it: " + ", ".join(decision_link(d, frm) for d in logged))
        if named:
            bits.append("named in its code: " + ", ".join(decision_link(d, frm) if d in idx.decisions else d
                                                         for d in named))
        if dated:
            bits.append(f"dated owner decisions in its comments ({log_link(idx, frm)}): " + ", ".join(dated))
        facts.append("**Decisions:** " + "; ".join(bits))
    found = idx.cites.get(m.path, {})
    if found:
        bits = []
        if found.get("pmid"):
            bits.append(f"{plural(len(found['pmid']), 'PMID')}: " + pmid_links(idx, found["pmid"], frm))
        rest = other_sources(found)
        if rest:
            bits.append(rest)
        facts.append("**Sources:** " + "; ".join(bits))
    secs = [s for s in idx.sections if m.path in s["paths"]]
    if secs:
        facts.append("**Equations:** " + ", ".join(section_link(s, frm) for s in secs))
    out += [f"- {f}" for f in facts]
    if facts:
        out.append("")
    return out


def page_title(page: str) -> str:
    if page == "entry-points":
        return "Entry points"
    if page == "other-code":
        return "Other code"
    head, _, sub = page.partition("-")
    return f"`{head}/{sub}/`" if sub else f"`{page}/`"


def page_summary(idx: Index, page: str) -> str:
    """What a page holds: its package's description, or for a subfolder its `__init__.py` docstring."""
    if page in PACKAGE_TITLES:
        return PACKAGE_TITLES[page]
    return idx.package_docs.get(page, "").rstrip(".")


def render_package_page(idx: Index, page: str, paths: list[str]) -> str:
    out = [f"# {page_title(page)}", "", f"{GENERATED} [Program index](../PROGRAM_INDEX.md).", ""]
    pkg = package_of(paths[0])
    layer = f" (layer L{LAYERS[pkg]})" if pkg in LAYERS else ""
    what = page_summary(idx, page)
    out += [f"{what}{layer}. {plural(len(paths), 'module')}." if what else f"{plural(len(paths), 'module')}.", ""]
    out += ["| Module | What it does (first docstring sentence) |", "|---|---|"]
    for p in paths:
        m = idx.modules[p]
        out.append(f"| [`{p}`](#{anchor(m.dotted)}) | {md(m.doc)} |")
    out.append("")
    for p in paths:
        out += render_module(idx, idx.modules[p])
    return "\n".join(out).rstrip() + "\n"


# ── feature pages ───────────────────────────────────────────────────────────────────────────────────────────────────

def _feature_where(idx: Index, topic: str) -> list[str]:
    own, shared = topic_entries(idx, topic)
    homes = topic_homes(idx, topic)
    out = ["## Where it lives", "",
           "Home: " + (", ".join(idx.link(h, "../") for h in homes) or "none (no module is named for it)") + ".", ""]
    by_pkg: dict[str, list[str]] = defaultdict(list)
    for p in sorted(set(own) | set(homes)):
        by_pkg[package_of(p)].append(p)
    for pkg in PACKAGE_ORDER:
        if pkg not in by_pkg:
            continue
        out += [f"**{PACKAGE_TITLES[pkg]}**", ""]
        for p in by_pkg[pkg]:
            listed = "; ".join(f"`{n}` [{', '.join(ev)}]" for n, ev in sorted(own.get(p, [])))
            bits = [b for b in ("home module" if p in homes else "", listed) if b]
            out.append(f"- {idx.link(p, '../')} ({status_of(p)}): {'; '.join(bits)}")
        out.append("")
    if shared:
        out += [f"Shared definitions that also name it ({len(shared)}; each names {areas.SHARED_AT} or more topics): "
                + "; ".join(f"{idx.link(p, '../')} `{n}`" for p, n, _ts in shared), ""]
    return out


def _feature_wiring(idx: Index, topic: str) -> list[str]:
    out = []
    callers: dict[str, set[str]] = defaultdict(set)
    listed = set(topic_modules(idx, topic))
    for mod, name in sorted(topic_functions(idx, topic)):
        for user, names in idx.users.get(mod, {}).items():
            if name in names and user not in listed:
                callers[user].add(name)
    if callers:
        out += ["## Called from", "", "Modules outside the list above that use the topic's own functions and classes:",
                ""]
        out += [f"- {idx.link(u, '../')} ({status_of(u)}): {code_list(sorted(callers[u]))}" for u in sorted(callers)]
        out.append("")
    values = topic_values(idx, topic)
    if values:
        out += ["## In a run", "", "Pipeline values the topic's own code makes or receives (from "
                "[`CONNECTIONS.md`](../../../../CONNECTIONS.md)):", ""]
        for value, rec, makers, receivers in values:
            where = "; ".join(f"stage {mb.get('stage')} (`{mb.get('module')}`)" for mb in rec.get("made_by", []))
            producers = sorted({f for mb in rec.get("made_by", []) for f in mb.get("by", [])})
            bits = [f"made in {where} by {code_list(producers)}" if where else "not made in the traced run"]
            if receivers:
                bits.append(f"received by the topic's {code_list(receivers)}")
            pages = (rec.get("report") or {}).get("shown_by", [])
            if pages:
                bits.append(f"shown by {code_list(pages)}")
            out.append(f"- `{value}`{' (the topic makes it)' if makers else ''}: " + "; ".join(bits))
        out.append("")
    return out


def _feature_evidence(idx: Index, topic: str) -> list[str]:
    about, among = topic_tests(idx, topic)
    out = [f"## Tests ({len(about) + len(among)})", ""]
    if about:
        out += ["About it: " + ", ".join(f"`{p}`" for p in about) + ".", ""]
    if among:
        out += [f"Naming it among {areas.SHARED_AT} or more topics: " + ", ".join(f"`{p}`" for p in among) + ".", ""]
    if not about and not among:
        out += ["None found.", ""]
    logged, dated = topic_decisions(idx, topic)
    out += ["## Decisions", ""]
    out += [f"- {decision_link(d, '../')} ({idx.decisions[d]['date'] or 'undated'}): "
            f"{md(first_sentence(idx.decisions[d]['decision']))}" for d in logged]
    if dated:
        out.append(f"- Dated owner decisions in its code ({log_link(idx, '../')}): "
                   + "; ".join(f"{r['date']} `{r['path']}` (`{r['where']}`)" for r in dated))
    if not logged and not dated:
        out.append("None found.")
    out.append("")
    home, other = topic_sources(idx, topic)
    out += ["## Sources", ""]
    if home:
        out += ["Cited in the home modules:", ""]
        out += [f"- {pmid_item(idx, p, '../')}" for p in sorted(home.get("pmid", ()), key=int)]
        rest = other_sources(home)
        out += [f"- Also: {rest}"] if rest else []
        out.append("")
    if other:
        out += ["Cited only inside the other definitions that name the topic, each with the definition it is in (a "
                "definition that names the topic through a broad term brings its citations with it, so read these "
                "with that definition's evidence above):", ""]
        for p in sorted(other.get("pmid", {}), key=int):
            where = "; ".join(f"`{n}` in {idx.link(path, '../')}" for path, n in sorted(other["pmid"][p]))
            out.append(f"- {pmid_item(idx, p, '../')}: {where}")
        rest = other_sources({kind: set(keys) for kind, keys in other.items() if kind != "pmid"})
        out += [f"- Also: {rest}"] if rest else []
        out.append("")
    if not home and not other:
        out += ["None found.", ""]
    out += ["## Equations", ""]
    out += [f"- {section_link(s, '../')}" for s in topic_sections(idx, topic)] or ["None found."]
    return out


def render_feature(idx: Index, topic: str) -> str:
    t = idx.topics[topic]
    match = []
    if t.genes:
        match.append(f"genes {', '.join(t.genes)} ({t.source})")
    if t.terms or t.exact_terms:
        match.append(f"terms {', '.join(t.terms + t.exact_terms)}")
    out = [f"# {topic.replace('_', ' ').capitalize()}", "",
           f"{GENERATED} [Program index](../../PROGRAM_INDEX.md). Area: {t.area}. A definition belongs here when its "
           f"code (names, attributes and string values, not docstrings or comments) names the topic's "
           f"{'; '.join(match)}. The economics alone are in [`econ/AREAS.md`](../../../../econ/AREAS.md#{topic}).", ""]
    out += _feature_where(idx, topic) + _feature_wiring(idx, topic) + _feature_evidence(idx, topic)
    return "\n".join(out).rstrip() + "\n"


# ── the other pages ─────────────────────────────────────────────────────────────────────────────────────────────────

def render_names(idx: Index) -> dict[str, str]:
    entries = sorted((d.name.lower(), d.name, d.kind, p) for p, m in idx.modules.items() for d in m.defs
                     if d.public and d.kind != "method")
    pages = {}
    for suffix, letters in NAME_PAGES:
        out = [f"# Names {suffix.upper()}", "",
               f"{GENERATED} [Program index](../PROGRAM_INDEX.md). Every public function, class and constant of the "
               "product and the tools whose name starts with these letters, linked to its module's entry. Methods are "
               "listed under their class.", "",
               "Other letters: " + " · ".join(f"[{s.upper()}](names-{s}.md)" for s, _l in NAME_PAGES if s != suffix), ""]
        out += [f"- [`{name}`]({page_of(p)}.md#{anchor(dotted_of(p))}--{name}) ({kind}), `{p}`"
                for key, name, kind, p in entries if key[:1] in letters]
        pages[f"names-{suffix}.md"] = "\n".join(out).rstrip() + "\n"
    return pages


def render_decisions(idx: Index) -> str:
    named: dict[str, set[str]] = defaultdict(set)
    for p, m in idx.modules.items():
        for d in m.decisions:
            named[d].add(p)
    for p, t in idx.tests.items():
        for d in t["decisions"]:
            named[d].add(p)
    out = ["# Decisions", "", f"{GENERATED} [Program index](../PROGRAM_INDEX.md). Each logged decision of "
           "[`DECISION_LOG.md`](../../decisions/DECISION_LOG.md), with its first sentence, the code it says it affects, "
           "the tests it says enforce it, and every tracked code file whose text names its ID.", ""]
    for did in sorted(idx.decisions):
        rec = idx.decisions[did]
        out += [f'<a id="{did.lower()}"></a>', "", f"### {did} ({rec['date'] or 'undated'})", "",
                md(first_sentence(rec["decision"])), ""]
        affects = sorted(set(_PY_PATH.findall(rec["affects"])))
        enforced = sorted(set(_PY_PATH.findall(rec["enforced"])))
        if affects:
            out.append("- **Affects:** " + ", ".join(idx.link(p) if p in idx.modules else f"`{p}`" for p in affects))
        if enforced:
            out.append("- **Enforced by:** " + ", ".join(f"`{p}`" for p in enforced))
        files = sorted(named.get(did, ()))
        if files:
            out.append(f"- **Named in** ({len(files)}): " + ", ".join(
                idx.link(p) if p in idx.modules else f"`{p}`" for p in files))
        out.append("")
    stray = sorted(d for d in named if d not in idx.decisions)
    if stray:
        out += ["IDs named in code with no logged row: " + ", ".join(
            f"{d} (in {', '.join(f'`{p}`' for p in sorted(named[d]))})" for d in stray), ""]
    if idx.dated_heading:
        out += [f"The owner decisions the code records with a date are listed in the log under [{idx.dated_heading}]"
                f"(../../decisions/DECISION_LOG.md#{github_anchor(idx.dated_heading)}); each module's entry names the "
                "ones in its comments.", ""]
    return "\n".join(out).rstrip() + "\n"


def render_tests(idx: Index) -> str:
    out = ["# Tests", "", f"{GENERATED} [Program index](../PROGRAM_INDEX.md). Every test file: its tier "
           "(`tests/tiers.json`: smoke, core or full only; the narrowest one it is in), its first docstring sentence, "
           "the repository modules it imports and the clinical topics its code names (docstrings and comments do not "
           "count). `python -m tools.dev.test_map MODULE` lists the test files for one module.", ""]
    groups: dict[str, list[str]] = defaultdict(list)
    for p in idx.tests:
        groups[str(Path(p).parent)].append(p)
    for folder in sorted(groups):
        out += [f"## `{folder}/` ({plural(len(groups[folder]), 'file')})", "",
                "| Test file | Tier | What it checks | Imports | Topics |", "|---|---|---|---|---|"]
        for p in sorted(groups[folder]):
            t = idx.tests[p]
            mods = sorted(m for m in t["uses"] if m in idx.by_dotted)
            imports = ", ".join(f"[`{m}`]({page_of(idx.by_dotted[m])}.md#{anchor(m)})" for m in mods)
            topics = ", ".join(f"[{tp}](features/{tp}.md)" for tp in sorted(idx.test_topics.get(p, {})))
            out.append(f"| `{Path(p).name}` | {idx.tiers.get(p, 'none')} | {md(t['doc'])} | {imports} | {topics} |")
        out.append("")
    return "\n".join(out).rstrip() + "\n"


def render_data(idx: Index) -> str:
    out = ["# Data files", "", f"{GENERATED} [Program index](../PROGRAM_INDEX.md). Every tracked file under "
           + " and ".join(f"`{d}/`" for d in DATA_DIRS) + ", by folder, with the code that names it. The files are "
           "listed by name and never opened. A file counts as named by a module whose string values hold its path, or "
           "its file name together with its folder's name; a folder counts as named by a module whose string values "
           "hold its path, or its name with the name of the folder above it. Code that builds a file name at run time "
           "(a pattern, a loop over a folder) is found only through the folder.", ""]
    groups: dict[str, list[str]] = defaultdict(list)
    for f in idx.data_files:
        groups[str(Path(f).parent)].append(f)
    for folder in sorted(groups):
        out += [f"## `{folder}/` ({plural(len(groups[folder]), 'file')})", ""]
        readers = sorted(p for p in idx.folder_readers.get(folder, ()) if p in idx.modules)
        if readers:
            out += ["Folder named by: " + ", ".join(idx.link(p) for p in readers) + ".", ""]
        without = []
        for f in groups[folder]:
            r = sorted(p for p in idx.data_readers.get(f, ()) if p in idx.modules)
            if r:
                out.append(f"- `{Path(f).name}`: " + ", ".join(idx.link(p) for p in r))
            else:
                without.append(f)
        if without:
            out.append(f"- Not named by file name ({len(without)}): " + ", ".join(f"`{Path(f).name}`" for f in without))
        out.append("")
    return "\n".join(out).rstrip() + "\n"


def render_aliases(idx: Index) -> str:
    """Every old module path a restructure move left as an alias, and where its code lives now."""
    out = ["# Old module paths", "", f"{GENERATED} [Program index](../PROGRAM_INDEX.md).", "",
           "A restructure move leaves a few-line alias at the old path, so `import OLD` and `mock.patch(\"OLD.name\")` "
           "keep working: the old name is the same module object as the new one. Open the new path to read the code. "
           f"{len(idx.aliases)} aliases; `tools/dev/move_modules.py` moves a module and writes its alias.", "",
           "| Old path | Code now in |", "|---|---|"]
    for old, new in sorted(idx.aliases.items(), key=lambda kv: kv[0]):
        for _hop in range(5):                           # an alias of an alias (moved twice)
            new = idx.aliases.get(new, new)
        target = idx.by_dotted.get(new)
        where = idx.link(target) if target else f"`{new}`"
        out.append(f"| `{old.replace('.', '/')}.py` (`{old}`) | {where} |")
    return "\n".join(out).rstrip() + "\n"


def _producer_in_stage(stage_module: str, value: str) -> str | None:
    """The dotted function a stage calls to make `value` (`value = f(...)`, imports inside the stage resolved), for the
    values the connection map records only as "computed"."""
    path = ROOT / (stage_module.replace(".", "/") + ".py")
    if not path.exists():
        return None
    tree = ast.parse(path.read_text(encoding="utf-8"))
    imported: dict[str, str] = {}
    for node in ast.walk(tree):
        if isinstance(node, ast.ImportFrom) and node.module and node.level == 0:
            for a in node.names:
                imported[a.asname or a.name] = f"{node.module}.{a.name}"
    local = {n.name: n for n in tree.body if isinstance(n, ast.FunctionDef)}

    def resolved(call: ast.Call) -> str | None:
        chain = _chain(call.func)
        if not chain:
            return None
        if chain[0] in imported:
            return ".".join([imported[chain[0]], *chain[1:]])
        if len(chain) == 1 and chain[0] in local:       # a helper in the stage: the one analysis it calls, if one
            inner = {r for c in ast.walk(local[chain[0]]) if isinstance(c, ast.Call)
                     for r in [resolved_outer(c)] if r and not r.startswith(("pipeline.", "core.reads."))}
            if len(inner) > 1:                          # several: the analysis entry point, by its name
                inner = {r for r in inner if r.rpartition(".")[2].startswith("analyze_")} or inner
            return inner.pop() if len(inner) == 1 else f"{stage_module}.{chain[0]}"
        return None

    def resolved_outer(call: ast.Call) -> str | None:
        chain = _chain(call.func)
        return ".".join([imported[chain[0]], *chain[1:]]) if chain and chain[0] in imported else None

    for node in ast.walk(tree):
        if isinstance(node, ast.Assign) and any(isinstance(t, ast.Name) and t.id == value for t in node.targets) \
                and isinstance(node.value, ast.Call):
            found = resolved(node.value)
            if found:
                return found
    return None


def _function_link(idx: Index, dotted: str, frm: str = "program/") -> str:
    """`module.function` linked to its module's entry (old module names followed to the new ones)."""
    mod, _, name = dotted.rpartition(".")
    for _hop in range(5):
        mod = idx.aliases.get(mod, mod)
    path = idx.by_dotted.get(mod)
    if path is None:                                    # a package that passes the name on: the module defining it
        inside = [p for p, m in idx.modules.items() if m.dotted.startswith(mod + ".")
                  and any(d.name == name for d in m.defs)]
        if len(inside) == 1:
            path, mod = inside[0], idx.modules[inside[0]].dotted
    return f"[`{mod}.{name}`]({frm}{page_of(path)}.md#{anchor(mod)})" if path else f"`{dotted}`"


def render_analyses(idx: Index) -> list[str]:
    """The front page's Analyses table: every result a run makes, where, by what, and the page that shows it."""
    values = idx.connections.get("values", {})
    rows = []
    for name, v in values.items():
        if not name.endswith("_result") or not v.get("made_by"):
            continue
        first = min(v["made_by"], key=lambda m: m.get("stage", 99))
        makers = [b for m in v["made_by"] for b in m.get("by", []) if b != "computed"]
        if not makers:
            found = _producer_in_stage(first["module"], name)
            makers = [found] if found else []
        shown = (v.get("report") or {}).get("shown_by") or []
        rows.append((first.get("stage", 99), name, first["module"], makers, shown))
    out = ["## Analyses", "",
           "Every result a run makes, in stage order: the value the stage saves, the function that computes it and the "
           "report page that shows it ([`CONNECTIONS.md`](../../CONNECTIONS.md) has every reader). The economic topics "
           "are followed in more depth under [Features](#features).", "",
           "| Stage | Result | Computed by | Shown by |", "|---:|---|---|---|"]
    for stage, name, module, makers, shown in sorted(rows):
        stage_path = idx.by_dotted.get(module)
        stage_cell = f"[{stage}](program/{page_of(stage_path)}.md#{anchor(module)})" if stage_path else str(stage)
        made = ", ".join(_function_link(idx, m) for m in sorted(set(makers))) or "the stage itself"
        pages = ", ".join(_function_link(idx, s) for s in sorted(set(shown))) or "no report page"
        out.append(f"| {stage_cell} | `{name}` | {made} | {pages} |")
    return [*out, ""]


def render_front(idx: Index, pages: dict[str, list[str]]) -> str:
    out = ["# Program index", "",
           f"{GENERATED} Where every part of GenomeLens lives, what it does, what uses it, and the tests, decisions, "
           "sources and equations that go with it. Line numbers are not given: find the name in its file. For the "
           "layout of the repository read [`INDEX.md`](../../INDEX.md), and for how a run flows "
           "[`ARCHITECTURE.md`](../../ARCHITECTURE.md).", "",
           "## Ways in", "",
           "| Start from | Go to | What it lists |", "|---|---|---|",
           "| An analysis or report section | [Analyses](#analyses) | Every result a run makes: the stage, the "
           "function that computes it and the report page that shows it |",
           "| A clinical topic | [Features](#features) | Every package's code that names the topic, the code that calls "
           "it, the pipeline values and report pages it reaches, its tests, decisions, sources and equations |",
           "| A package or module | [Packages](#packages) | Each module's functions, classes and constants, what uses "
           "it, its tests, what it makes or shows in a run, its decisions, sources and equations |",
           "| A function, class or constant | " + " · ".join(f"[{s.upper()}](program/names-{s}.md)"
                                                          for s, _l in NAME_PAGES) + " | Every public name, A to Z |",
           "| A decision | [Decisions](program/decisions.md) | Each logged decision and every code file that names it |",
           "| A test file | [Tests](program/tests.md) | Each test file's tier, what it checks, what it imports and the "
           "topics it names |",
           "| A data file | [Data files](program/data.md) | Each file under `data/` and `cpic_data/` and the code that "
           "names it |",
           "| An old module path | [Old module paths](program/aliases.md) | Each alias a move left behind, and the "
           "module that holds its code now |", "",
           "## Packages", "",
           "| Package | Modules | Public functions and classes | What it holds |", "|---|---:|---:|---|"]
    for page in sorted(pages, key=lambda pg: (PACKAGE_ORDER.index(package_of(pages[pg][0])), pg)):
        paths = pages[page]
        n = sum(1 for p in paths for d in idx.modules[p].defs if d.public and d.kind in ("function", "class"))
        name = page_title(page) if page not in ("entry-points", "other-code") else page_title(page).lower()
        out.append(f"| [{name}](program/{page}.md) | {len(paths)} | {n} | {md(page_summary(idx, page))} |")
    out += ["", *render_analyses(idx)]
    out += ["## Features", "",
            "The clinical topics of [`econ/AREAS.md`](../../econ/AREAS.md), each followed through every package. "
            "Modules: those whose code names the topic. PMIDs: cited in the topic's home modules, and cited inside "
            f"other definitions within {NEAR_LINES} lines of where they name the topic (the topic page lists each of "
            "those with the definition it is in).", "",
            "| Area | Topic | Modules | Tests | Logged decisions | PMIDs, home modules | PMIDs, other code | "
            "Equation sections |",
            "|---|---|---:|---:|---:|---:|---:|---:|"]
    for topic in sorted(idx.topics, key=lambda tp: (idx.topics[tp].area, tp)):
        about, among = topic_tests(idx, topic)
        logged, _dated = topic_decisions(idx, topic)
        home, other = topic_sources(idx, topic)
        out.append(f"| {idx.topics[topic].area} | [{topic}](program/features/{topic}.md) | "
                   f"{len(topic_modules(idx, topic))} | {len(about) + len(among)} | {len(logged)} | "
                   f"{len(home.get('pmid', ()))} | {len(other.get('pmid', {}))} | {len(topic_sections(idx, topic))} |")
    out += ["", "## Other references", "",
            "- [`CONNECTIONS.md`](../../CONNECTIONS.md): each value passed between pipeline stages, where it is made "
            "and which report page shows it.",
            "- [`econ/AREAS.md`](../../econ/AREAS.md): the economics by clinical topic, with sizes "
            "(`python -m tools.dev.areas --topic NAME`).",
            "- [`SOURCES.md`](SOURCES.md): every source the program cites, where it is cited, and an audit.",
            "- [`ECONOMIC_MODELS.md`](ECONOMIC_MODELS.md): how each economic model is calculated, with equations.",
            "- [`DECISION_LOG.md`](../decisions/DECISION_LOG.md): every owner decision.",
            "- The package READMEs (`core/README.md` and the others): each module's size and whether it runs in "
            "production."]
    return "\n".join(out).rstrip() + "\n"


def render_all(idx: Index | None = None) -> dict[Path, str]:
    idx = idx or build()
    pages: dict[str, list[str]] = defaultdict(list)
    for p in sorted(idx.modules):
        pages[page_of(p)].append(p)
    out: dict[Path, str] = {FRONT: render_front(idx, pages)}
    for page, paths in pages.items():
        out[PAGES / f"{page}.md"] = render_package_page(idx, page, paths)
    for topic in idx.topics:
        out[PAGES / "features" / f"{topic}.md"] = render_feature(idx, topic)
    for name, text in render_names(idx).items():
        out[PAGES / name] = text
    out[PAGES / "decisions.md"] = render_decisions(idx)
    out[PAGES / "tests.md"] = render_tests(idx)
    out[PAGES / "data.md"] = render_data(idx)
    out[PAGES / "aliases.md"] = render_aliases(idx)
    return out


def stale(rendered: dict[Path, str]) -> list[str]:
    """The pages that differ from what is on disk, and pages on disk this would not write."""
    out = [str(p.relative_to(ROOT)) for p, text in rendered.items()
           if not p.exists() or p.read_text(encoding="utf-8") != text]
    on_disk = set(PAGES.rglob("*.md")) if PAGES.exists() else set()
    out += [str(p.relative_to(ROOT)) + " (not written by this tool)" for p in sorted(on_disk - set(rendered))]
    return sorted(out)


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    mode = ap.add_mutually_exclusive_group()
    mode.add_argument("--check", action="store_true")
    mode.add_argument("--module")
    args = ap.parse_args(argv)
    if args.module:
        idx = build()
        path = idx.by_dotted.get(idx.aliases.get(args.module, args.module))
        if not path:
            print(f"{args.module}: not a listed module")
            return 1
        print("\n".join(render_module(idx, idx.modules[path])))
        return 0
    from core import release_notice as _rn
    rendered = _rn.apply_all(render_all())
    if args.check:
        bad = stale(rendered)
        print("fresh" if not bad else "stale: rerun `python -m tools.dev.program_index`:\n  " + "\n  ".join(bad))
        return 0 if not bad else 1
    for p in (set(PAGES.rglob("*.md")) if PAGES.exists() else set()) - set(rendered):
        p.unlink()
    for p, text in rendered.items():
        p.parent.mkdir(parents=True, exist_ok=True)
        p.write_text(text, encoding="utf-8")
    print(f"wrote {FRONT.relative_to(ROOT)} and {len(rendered) - 1} pages in {PAGES.relative_to(ROOT)}/")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
