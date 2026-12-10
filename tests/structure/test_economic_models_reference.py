# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The economic-models reference (`docs/reference/ECONOMIC_MODELS.md` and `docs/reference/models/`) still points at real code.

It documents how each model is calculated, and each entry names where the code lives. This checks, offline, that every
file named exists, that every function, class or constant named beside a Python file is defined in it, that every link
resolves (a PMID link must land on an entry of the sources reference), and that the front page lists every section. It
does not check the mathematics: each entry carries a worked example that was recomputed from the equation and the code.
"""
import ast
import re
import subprocess
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[2]
REF = ROOT / "docs" / "reference"
FRONT = REF / "ECONOMIC_MODELS.md"
PARTS = sorted((REF / "models").glob("*.md"))
TRACKED = set(subprocess.run(["git", "ls-files", "-z"], cwd=ROOT, capture_output=True, check=True)
                .stdout.decode().split("\0"))
ROOTS = ("econ/", "wellness/", "pgx/", "risk/", "core/", "report/", "pipeline/", "tools/", "data/", "docs/", "validation/",
         "tests/", "ancestry/", "pgs/", "reference/")
EXTENSIONS = (".py", ".json", ".md", ".yml")
_CODE = re.compile(r"`([^`\n]+)`")
_PAIR = re.compile(r"`((?:" + "|".join(re.escape(r) for r in ROOTS) + r")[\w./-]+\.py)`\s*\(((?:`[^`\n]+`(?:,\s*|\s+and\s+)?)+)\)")


def _defined(path: str) -> set[str]:
    """Every name a Python file defines: functions, classes, assigned names and attributes, parameters, and the
    identifier-like string constants (a carrier value's key, `carrier_hh_male`, is data, not a Python name)."""
    tree = ast.parse((ROOT / path).read_text(encoding="utf-8"))
    names: set[str] = set()
    for node in ast.walk(tree):
        if isinstance(node, ast.FunctionDef | ast.AsyncFunctionDef | ast.ClassDef):
            names.add(node.name)
            if not isinstance(node, ast.ClassDef):
                names |= {a.arg for a in node.args.args + node.args.kwonlyargs}
        elif isinstance(node, ast.Name) and isinstance(node.ctx, ast.Store):
            names.add(node.id)
        elif isinstance(node, ast.Attribute) and isinstance(node.ctx, ast.Store):
            names.add(node.attr)
        elif isinstance(node, ast.AnnAssign) and isinstance(node.target, ast.Name):
            names.add(node.target.id)
        elif isinstance(node, ast.alias):
            names.add((node.asname or node.name).split(".")[0])
        elif isinstance(node, ast.Constant) and isinstance(node.value, str) and re.fullmatch(r"[A-Za-z_]\w*", node.value):
            names.add(node.value)
    return names


def _symbol_parts(token: str) -> list[str]:
    """The identifiers to look for in `Finding.efficacy_rrr`, `RANGES["x"]`, `pool_findings(...)`, `a.b.c`."""
    token = re.split(r"[\[(=]", token)[0].strip()
    return [p for p in token.split(".") if re.fullmatch(r"[A-Za-z_]\w*", p)]


def _text(path: Path) -> str:
    return path.read_text(encoding="utf-8")


def test_the_reference_exists_and_has_its_parts():
    assert FRONT.exists() and len(PARTS) >= 4, "run the assembly: the front page and the part files are missing"


@pytest.mark.parametrize("part", PARTS, ids=lambda p: p.name)
def test_every_file_a_part_names_exists(part):
    missing = []
    for token in _CODE.findall(_text(part)):
        t = token.strip()
        if (t.startswith(ROOTS) and t.endswith(EXTENSIONS) and not re.search(r"[*<>{}\s]", t) and t not in TRACKED):
            missing.append(t)
    assert not sorted(set(missing)), f"{part.name} names files that are not tracked: {sorted(set(missing))}"


@pytest.mark.parametrize("part", PARTS, ids=lambda p: p.name)
def test_every_symbol_named_beside_a_python_file_is_defined_in_it(part):
    missing = []
    for m in _PAIR.finditer(_text(part)):
        path = m.group(1)
        if path not in TRACKED:
            continue                                    # reported by the file test
        defined = _defined(path)
        for token in re.findall(r"`([^`\n]+)`", m.group(2)):
            parts = _symbol_parts(token)
            if parts and not all(p in defined for p in parts):
                missing.append(f"{path}: {token}")
    assert not sorted(set(missing)), f"{part.name}: symbols not defined where the entry says: {sorted(set(missing))[:40]}"


def test_every_link_resolves_and_a_pmid_link_lands_on_a_sources_entry():
    sources = _text(REF / "SOURCES.md")
    have = set(re.findall(r'id="pmid-(\d+)"', sources))
    bad = []
    for doc in [FRONT, *PARTS]:
        text = _text(doc)
        anchors = set(re.findall(r'<a id="([^"]+)"', text))
        for target in re.findall(r"\]\(([^)\s]+)\)", text):
            if target.startswith(("http://", "https://", "mailto:")) or not (".md" in target or target.startswith("#")):
                continue                                # not a link: a math expression such as ](1+r)
            path, _, frag = target.partition("#")
            dest = (doc.parent / path).resolve() if path else doc
            if not dest.exists():
                bad.append(f"{doc.name}: {target} (no such file)")
            elif frag.startswith("pmid-") and frag[5:] not in have:
                bad.append(f"{doc.name}: {target} (not in the sources reference)")
            elif frag and not frag.startswith("pmid-") and dest.suffix == ".md":
                found = anchors if dest == doc else set(re.findall(r'<a id="([^"]+)"', _text(dest)))
                if frag not in found:
                    bad.append(f"{doc.name}: {target} (no such anchor)")
    assert not bad, bad[:30]


def test_the_front_page_lists_every_section_of_every_part():
    front = _text(FRONT)
    missing = []
    for part in PARTS:
        if part.name == "coverage.md":
            continue
        for ident in re.findall(r'<a id="([a-z]\d{3})"></a>\n#{2,3} ', _text(part)):
            if f"models/{part.name}#{ident})" not in front:
                missing.append(f"{part.name}#{ident}")
    assert not missing, missing[:20]
