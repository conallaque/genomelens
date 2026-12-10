# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Counts quoted in the docs, generated from the files that hold them, so a doc cannot drift from the code.

Layer: outside the product (developer tooling). Each block sits between markers in its doc and is rewritten from its
source. Today that is the production-reachability counts in ARCHITECTURE.md section 6, from
`validation/production_reachability.json` (regenerate that first after a move), and the module and test-file counts in
INDEX.md's package tables, from the tracked files (a table row cannot hold markers, so those cells are rewritten in
place). The test-tier table in
tests/README.md has its own generator (`tools/dev/test_tiers.py`). `tests/structure/test_doc_facts_fresh.py` keeps the
blocks current.

    python -m tools.dev.doc_counts            rewrite the blocks
    python -m tools.dev.doc_counts --check    exit 1 if any is stale
"""
from __future__ import annotations

import argparse
import collections
import json
import re
import subprocess
import sys
import textwrap
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from tools.dev.code_metrics import MOVED_MARKER  # noqa: E402

REACHABILITY = ROOT / "validation" / "production_reachability.json"
ARCHITECTURE = ROOT / "ARCHITECTURE.md"
INDEX = ROOT / "INDEX.md"
#: The packages whose module count INDEX.md's product table states.
PRODUCT_PACKAGES = ("core", "risk", "pgx", "wellness", "ancestry", "econ", "report", "interpret", "pipeline")
BEGIN, END = "<!-- BEGIN GENERATED: reachability counts -->", "<!-- END GENERATED: reachability counts -->"
WORDS = (("PROD_IMPORTED", "are imported by production code"), ("TOOL_ONLY", "only by tools"),
         ("TEST_ONLY", "only by tests"), ("VALIDATION_ONLY", "only by validation scripts"), ("DEAD", "by nothing"))


def _real(module: str) -> bool:
    """A module file that holds code: not a package, not an alias left at an old path."""
    path = ROOT / (module.replace(".", "/") + ".py")
    return path.is_file() and MOVED_MARKER not in path.read_text(encoding="utf-8")[:2000]


def reachability_block() -> str:
    seeds = json.loads(REACHABILITY.read_text(encoding="utf-8"))["module_seed_class"]
    classes = {m: c for m, c in seeds.items() if _real(m)}
    counts = collections.Counter(classes.values())
    econ = [m for m in classes if m.split(".")[0] == "econ"]
    off = [m for m in econ if classes[m] != "PROD_IMPORTED"]
    homes = collections.Counter("/".join(m.split(".")[:2]) + "/" for m in off).most_common()
    parts = [f"{counts[c]} {words}" for c, words in WORDS]
    text = (f"Counting real modules (not packages, not alias files), {', '.join(parts[:-1])}, and {parts[-1]}. "
            f"In `econ/`, **{len(off)} of {len(econ)} modules never run in a report**; they are in "
            + ", ".join(f"`{home}` ({n})" for home, n in homes) + ".")
    wrapped = textwrap.fill(text, 120, break_long_words=False, break_on_hyphens=False)
    return f"{BEGIN}\n{wrapped}\n{END}"


def rewritten(text: str) -> str:
    start, end = text.index(BEGIN), text.index(END) + len(END)
    return text[:start] + reachability_block() + text[end:]


def _tracked_py() -> list[str]:
    out = subprocess.run(["git", "ls-files", "-z", "--", "*.py"], cwd=ROOT, capture_output=True, check=True)
    return [p for p in out.stdout.decode().split("\0") if p]


def module_counts() -> dict[str, int]:
    """Modules that hold code, per top-level package: not `__init__.py` files, not alias files left at old paths."""
    counts: collections.Counter[str] = collections.Counter()
    for rel in _tracked_py():
        top = rel.split("/")[0]
        if "/" not in rel or rel.endswith("__init__.py") or rel.startswith("tests/"):
            continue
        if MOVED_MARKER not in (ROOT / rel).read_text(encoding="utf-8")[:2000]:
            counts[top] += 1
    return dict(counts)


def test_file_counts() -> tuple[int, int]:
    """Test files (`test_*.py`) under tests/, and those directly in tests/unit/."""
    tests = [p for p in _tracked_py() if p.startswith("tests/") and p.rsplit("/", 1)[-1].startswith("test_")]
    return len(tests), sum(1 for p in tests if p.count("/") == 2 and p.startswith("tests/unit/"))


def index_rewritten(text: str) -> str:
    """INDEX.md with its count cells restated from the tracked files."""
    counts = module_counts()
    for pkg in PRODUCT_PACKAGES:
        text, n = re.subn(rf"^(\| `{pkg}/` \| [^|]+\| )\d+( \|)", rf"\g<1>{counts.get(pkg, 0)}\g<2>", text, flags=re.M)
        if n != 1:
            raise ValueError(f"INDEX.md: expected one product-table row for {pkg}/, found {n}")
    tests, unit = test_file_counts()
    replacements = (
        (r"^(\| `tools/` \| )\d+ (modules|standalone tools)", rf"\g<1>{counts.get('tools', 0)} modules"),
        (r"^(\| `tests/` \| )[^:|]+:( `unit/` \()\d+ files",
         rf"\g<1>{tests} test files (`tests/README.md` gives the test count and measured time):\g<2>{unit} files"),
    )
    for pattern, repl in replacements:
        text, n = re.subn(pattern, repl, text, flags=re.M)
        if n != 1:
            raise ValueError(f"INDEX.md: expected one row matching {pattern!r}, found {n}")
    return text


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--check", action="store_true", help="exit 1 if a block is stale; write nothing")
    args = ap.parse_args(argv)
    stale = 0
    for path, rewrite in ((ARCHITECTURE, rewritten), (INDEX, index_rewritten)):
        old = path.read_text(encoding="utf-8")
        new = rewrite(old)
        if new == old:
            continue
        if args.check:
            print(f"stale: {path.relative_to(ROOT)} (python -m tools.dev.doc_counts)")
            stale = 1
        else:
            path.write_text(new, encoding="utf-8")
            print(f"wrote {path.relative_to(ROOT)}")
    return stale


if __name__ == "__main__":
    raise SystemExit(main())
