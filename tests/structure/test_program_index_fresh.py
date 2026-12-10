# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The program index (`docs/reference/PROGRAM_INDEX.md` and `docs/reference/program/`) is current, and every link in
it reaches a file and an anchor that exist.

The index is generated from the code (`python -m tools.dev.program_index`), so a new function, docstring, import,
citation or decision ID makes it stale until it is regenerated. The link check reads the committed pages, so a moved
heading in a document the index points into (the decision log, the economic-models pages, the sources sheet,
`econ/AREAS.md`) fails here too.
"""
import re
from pathlib import Path

from tools.dev import program_index

ROOT = Path(__file__).resolve().parents[2]
LINK = re.compile(r"\]\(([^)\s]+)\)")


def _anchors(path: Path, cache: dict) -> set[str]:
    """The explicit `<a id>` anchors of a Markdown file and the anchors GitHub gives its headings."""
    if path not in cache:
        text = path.read_text(encoding="utf-8")
        found = set(re.findall(r'<a id="([^"]+)"></a>', text))
        seen: dict[str, int] = {}
        for heading in re.findall(r"(?m)^#{1,6}\s+(.*?)\s*$", text):
            slug = program_index.github_anchor(heading)
            found.add(slug if slug not in seen else f"{slug}-{seen[slug]}")
            seen[slug] = seen.get(slug, 0) + 1
        cache[path] = found
    return cache[path]


def test_the_program_index_is_current():
    assert program_index.main(["--check"]) == 0, "run `python -m tools.dev.program_index` and commit the result"


def test_every_link_in_the_program_index_resolves():
    pages = [program_index.FRONT, *sorted(program_index.PAGES.rglob("*.md"))]
    cache: dict = {}
    broken = []
    for page in pages:
        for target in LINK.findall(page.read_text(encoding="utf-8")):
            if target.startswith(("http://", "https://", "mailto:")):
                continue
            file_part, _, fragment = target.partition("#")
            dest = (page.parent / file_part).resolve() if file_part else page
            if not dest.exists():
                broken.append(f"{page.relative_to(ROOT)}: {target} (no such file)")
            elif fragment and dest.suffix == ".md" and fragment not in _anchors(dest, cache):
                broken.append(f"{page.relative_to(ROOT)}: {target} (no such anchor)")
    assert not broken, f"{len(broken)} broken links, first ones:\n" + "\n".join(broken[:20])
