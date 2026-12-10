# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Regenerate the decision log's harvested sections from the code (restructure Phase 9).

Layer: outside the product (developer tooling). Project decisions are recorded in code comments and docstrings across
the product. This finds them and writes two generated sections of `docs/decisions/DECISION_LOG.md`:

- **Dated project decisions**: lines that name a project decision or approval AND carry a date. Their wording is the
  comment's, which is not always the user's own; each names the file and the function or class that holds it (not
  a line number, which every edit above it would move).
- **Candidates**: every other line that mentions a decision, ruling or approval, for a human to confirm or discard.

The code keeps its comments: tests assert on some of that text, so nothing is removed from the code. A
`# decision D-0xx` tag in the code must name a row of the log's own table (`unresolved_tags`);
`tests/structure/test_decision_log_fresh.py` checks that and that the generated sections are current.

    python -m tools.dev.decision_log            rewrite the generated sections
    python -m tools.dev.decision_log --check    exit 1 if they are stale
"""
from __future__ import annotations

import argparse
import ast
import re
from pathlib import Path

from tools.dev.code_metrics import MOVED_MARKER, PRODUCT_DIRS, PRODUCT_FILES, tracked_python

ROOT = Path(__file__).resolve().parents[2]
LOG = ROOT / "docs" / "decisions" / "DECISION_LOG.md"
BEGIN, END = "<!-- BEGIN GENERATED: harvested decisions -->", "<!-- END GENERATED: harvested decisions -->"

OWNER = re.compile(r"owner[- ](?:decision|approved|approval|ruling|rule|attested|confirmed|accepted|chose|asked)|"
                   r"owner['’]s (?:word|decision|rule|ruling|call|choice|approval)|\(owner,? 20\d\d-\d\d-\d\d|"
                   r"OWNER DECISION|OWNER-ATTESTED|his decision|his rule|his call|he (?:approved|decided|asked|ruled)",
                   re.I)
DECISION = re.compile(r"\b(?:decision|ruling|approved|sign-off)\b", re.I)
DATE = re.compile(r"\b(20\d\d-\d\d-\d\d)\b")
TAG = re.compile(r"#\s*decision (D-\d{3})\b")
LOGGED_ID = re.compile(r"^\| (D-\d{3}) \|", re.M)


def product_files() -> list[str]:
    out = []
    for p in tracked_python():
        if p in PRODUCT_FILES or p.split("/", 1)[0] in PRODUCT_DIRS:
            text = (ROOT / p).read_text(encoding="utf-8", errors="ignore")
            if MOVED_MARKER not in text:
                out.append(p)
    return out


def enclosing(source: str) -> dict[int, str]:
    """Line number -> the qualified name of the innermost function or class that holds it (module level: absent)."""
    out: dict[int, str] = {}

    def visit(node, prefix: str) -> None:
        for child in ast.iter_child_nodes(node):
            if isinstance(child, ast.FunctionDef | ast.AsyncFunctionDef | ast.ClassDef):
                name = prefix + child.name
                for n in range(child.lineno, child.end_lineno + 1):
                    out[n] = name                              # inner definitions overwrite outer ones below
                visit(child, name + ".")
            else:
                visit(child, prefix)

    visit(ast.parse(source), "")
    return out


def harvest():
    dated, candidates = [], []
    for path in product_files():
        source = (ROOT / path).read_text(encoding="utf-8", errors="ignore")
        where = enclosing(source)
        for n, line in enumerate(source.splitlines(), 1):
            text = " ".join(line.strip().split())
            if OWNER.search(text):
                m = DATE.search(text)
                (dated if m else candidates).append((path, n, where.get(n, ""), m.group(1) if m else "", text))
            elif DECISION.search(text) and DATE.search(text):
                candidates.append((path, n, where.get(n, ""), DATE.search(text).group(1), text))
    dated.sort(key=lambda r: (r[3], r[0], r[1]))
    return dated, candidates


def logged_ids() -> set[str]:
    """The IDs in the log's own table (above the generated sections)."""
    return set(LOGGED_ID.findall(LOG.read_text(encoding="utf-8").split(BEGIN)[0]))


def unresolved_tags() -> list[str]:
    """Each `# decision D-0xx` tag in product code whose ID has no row in the log's table, as `path: D-0xx`."""
    ids = logged_ids()
    return [f"{path}: {tag}" for path in product_files()
            for tag in TAG.findall((ROOT / path).read_text(encoding="utf-8", errors="ignore")) if tag not in ids]


def cell(text: str, width: int = 170) -> str:
    text = text.replace("|", "/")
    return text if len(text) <= width else text[:width - 1] + "…"


def _in(where: str) -> str:
    return f"`{where}`" if where else "module level"


def render(dated, candidates) -> str:
    rows = ["| # | Date | File | In | Recorded as |", "|---:|---|---|---|---|"]
    rows += [f"| {i} | {d} | `{p}` | {_in(w)} | {cell(t)} |" for i, (p, _n, w, d, t) in enumerate(dated, 1)]
    cand = ["| File | In | Date in line | Text |", "|---|---|---|---|"]
    cand += [f"| `{p}` | {_in(w)} | {d} | {cell(t)} |" for p, _n, w, d, t in candidates]
    return "\n".join([
        BEGIN, "",
        "Generated by `python -m tools.dev.decision_log` from the code as it is; regenerate after editing comments.", "",
        f"## Dated owner decisions recorded in the code ({len(dated)})", "",
        "Lines that name an owner decision or approval and carry a date, oldest first. The wording is the code "
        "comment's, which is not always the owner's own words; the file and the function or class that holds the "
        "line give the context.", "",
        *rows, "",
        f"## Other candidates ({len(candidates)})", "",
        "Lines that mention a decision, ruling or approval without both an owner and a date. Each needs a human to "
        "confirm it is a decision rather than a description.", "",
        *cand, "", END])


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--check", action="store_true")
    args = ap.parse_args(argv)
    dated, candidates = harvest()
    text = LOG.read_text(encoding="utf-8")
    block = render(dated, candidates)
    if BEGIN in text:
        new = text.split(BEGIN)[0] + block + text.split(END, 1)[1]
    else:
        head = text.split("## Candidates harvested from production code", 1)[0].rstrip()
        new = head + "\n\n" + block + "\n"
    if args.check:
        print("stale" if new != text else "fresh")
        return 1 if new != text else 0
    LOG.write_text(new, encoding="utf-8")
    print(f"{len(dated)} dated owner decisions, {len(candidates)} other candidates -> {LOG.relative_to(ROOT)}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
