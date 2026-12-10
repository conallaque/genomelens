# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The disclaimer every Markdown document in the repository carries under its title.

Layer: product (`core`), so product code that writes a document (`econ.pathways.pgx.cpic_level_a.markdown`) can use it
too. The page generators (`program_index`, `sources_index`, `connections`, `areas`) pass each page through `apply`, so a
regenerated page keeps the notice and their `--check` compares like with like. `missing` lists any tracked Markdown file
without it.
"""
from __future__ import annotations

import re
import subprocess
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]

FULL = ("For Research Use Only — Not for Clinical Decision-Making. Research-grade software, not clinically validated. "
        "Nothing here is medical advice: take any result to a practicing physician or a certified genetic counselor or clinical "
        "geneticist before acting on it. Provided as is and used at your own risk; the author accepts no liability for decisions "
        "made from these results (see LICENSE Sections 18–19).")
LONG = FULL.split(". ", 1)[1]           # the statement without its research-use opening line
_H1 = re.compile(r"^# .*\n", re.M)


def block(rel: str) -> str:
    """The notice for the document at repository path `rel`, with its links made relative to that document."""
    up = "../" * rel.count("/")
    return f"> **Disclaimer.** {FULL} See [DISCLAIMER.md]({up}DISCLAIMER.md) and [LICENSE]({up}LICENSE) Sections 18–20.\n"


def apply(path: Path | str, text: str) -> str:
    """`text` with the notice under its first title (or at the top when it has none). Idempotent."""
    if LONG in text:
        return text
    rel = Path(path).resolve().relative_to(ROOT).as_posix() if Path(path).is_absolute() else str(path)
    note = block(rel)
    m = _H1.search(text)
    return text[:m.end()] + "\n" + note + text[m.end():] if m else note + "\n" + text


def apply_all(pages: dict) -> dict:
    return {p: apply(p, t) for p, t in pages.items()}


def missing() -> list[str]:
    """Tracked Markdown files that do not carry the notice."""
    try:
        names = [n for n in subprocess.run(["git", "ls-files", "-z", "*.md"], cwd=ROOT, capture_output=True, text=True,
                                           check=True).stdout.split("\0") if n]
    except (OSError, subprocess.CalledProcessError):    # no git, or not a checkout: every Markdown file on disk
        names = [p.relative_to(ROOT).as_posix() for p in ROOT.rglob("*.md") if ".git" not in p.parts]
    return [n for n in names if LONG not in (ROOT / n).read_text(encoding="utf-8", errors="ignore")]


if __name__ == "__main__":
    bad = missing()
    print("\n".join(bad) or "every tracked Markdown file carries the notice")
    raise SystemExit(1 if bad else 0)
