# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Make one repository document ready for the documentation site: its links, its lists and its images.

Layer: outside the product (developer tooling), standard library only. Milestone C14 (2026-11-23).

The documents are written for GitHub and read in an editor. The site renders them with Python-Markdown, which differs in
four ways that matter here, and this module fixes exactly those. It changes no wording, heading, table or code block.

* LINKS. A relative link such as `[Usage](docs/USAGE.md)` points at a file of the repository. When the target is a page of the
  site it becomes a link to that page (the path is recomputed from the new place of both pages, the `#anchor` kept). When the
  target is anything else (a source file, a data file, a document the site does not carry) there is nowhere on the site to go, so
  the link text stays and the repository path is added beside it in code style. Links to the web are left as they are.
* IMAGES. A picture inside the repository is copied beside the site (up to 2 MB) and its reference rewritten; a picture on the
  web is replaced by its description, because the site loads nothing from the web.
* ANCHORS. A line holding only `<a id="x"></a>` (the generated reference pages use them as link targets) is made visible to MkDocs,
  which checks links against the anchors it can see: when a heading follows, the heading takes the id (`### Title {#x}`); otherwise
  the line becomes an empty block of its own. (MkDocs reads raw HTML with a parser that loses its place at a `<` in a formula such
  as `t<a+H`, and then sees none of the anchors after it; a heading's id does not depend on that parser.)
* LISTS. GitHub starts a list on the line after a paragraph and accepts a nested item indented by two spaces; Python-Markdown
  needs a blank line before the list and four spaces for the nested item, and otherwise runs the items into the paragraph.

Fenced code blocks, inline code and formulas (`$...$`, `$$...$$`) are never touched.
"""
from __future__ import annotations

import posixpath
import re
from collections.abc import Callable
from dataclasses import dataclass, field
from urllib.parse import unquote

#: `[text](target "title")` and `![alt](target)`; the text may hold one level of brackets, the target no spaces or parentheses.
_LINK = re.compile(r"(?P<bang>!?)\[(?P<text>(?:[^\[\]]|\[[^\[\]]*\])*)\]\((?P<target>[^()\s]*)(?P<title>\s+\"[^\"]*\")?\)")
_CODE_SPAN = re.compile(r"(`+[^`]*`+)")
#: A formula on one line: `$$ ... $$`, or `$ ... $` (not `\$`, and not a dollar amount such as "$100 and $200"). Nothing inside is a link.
_MATH_SPAN = re.compile(r"(?<!\\)\$\$.+?(?<!\\)\$\$|(?<![\\$])\$(?![\s$])[^$\n]+?(?<![\\\s])\$(?!\d)")
_DISPLAY_MATH = re.compile(r"^\s*\$\$\s*$")
_FENCE = re.compile(r"^\s*(```|~~~)")
_ITEM = re.compile(r"^(?P<indent>\s*)(?P<marker>[-*+]|\d+[.)])\s+\S")
_WEB = ("http://", "https://", "mailto:", "tel:", "data:", "ftp://")

MAX_IMAGE_BYTES = 2_000_000
IMAGE_SUFFIXES = (".png", ".jpg", ".jpeg", ".gif", ".svg", ".webp")


@dataclass
class Report:
    """What the preparation did to one page, for the build record."""
    to_pages: int = 0              # links now pointing at another page of the site
    to_repository: int = 0         # links to repository files the site does not carry (kept as text and path)
    missing: list[str] = field(default_factory=list)   # repository paths that no longer exist (a historical document's stale link)
    images_copied: int = 0
    images_dropped: int = 0        # pictures on the web, or too large, replaced by their description
    list_fixes: int = 0
    anchors: int = 0               # `<a id="x"></a>` lines made visible to MkDocs


_ANCHOR_LINE = re.compile(r'^\s*<a (?:id|name)="([^"]+)"></a>\s*$')
_HEADING = re.compile(r"^#{1,6}\s+\S")


def prepare(text: str, *, source: str, page: str, pages: dict[str, str], exists: Callable[[str], bool],
            image: Callable[[str], str | None]) -> tuple[str, Report]:
    """The document `source` (a path from the repository root) prepared to be the site page `page` (a path from the site's root).

    `pages` maps the repository path of every document the site carries to its page; `exists(path)` says whether a repository
    path exists; `image(path)` copies a repository image into the site and returns its place there (None: not carried).
    """
    report = Report()
    here = posixpath.dirname(source)
    page_dir = posixpath.dirname(page)

    def rewrite(m: re.Match[str]) -> str:
        if any(a <= m.start() < b for a, b in code_spans):
            return m.group(0)
        return place(m)

    def place(m: re.Match[str]) -> str:
        target, text = m["target"], m["text"]
        picture = None if m["bang"] else _LINK.fullmatch(text)
        if picture is not None and picture["bang"]:     # a linked picture, such as a badge: the picture is placed as any other is
            text = place(picture)
        if not target or target.startswith("#") or target.lower().startswith(_WEB):
            if m["bang"] and target.lower().startswith(("http://", "https://")):
                report.images_dropped += 1
                return f"*{text}*" if text else ""
            if text == m["text"]:
                return m.group(0)
            return f"[{text}]({target}{m['title'] or ''})" if text else ""
        path, _, frag = target.partition("#")
        resolved = posixpath.normpath(posixpath.join(here, unquote(path)))
        if m["bang"]:
            placed = image(resolved) if resolved.lower().endswith(IMAGE_SUFFIXES) else None
            if placed is None:
                report.images_dropped += 1
                return f"*{text}*" if text else ""
            report.images_copied += 1
            return f"![{text}]({posixpath.relpath(placed, page_dir or '.')})"
        if resolved in pages:
            report.to_pages += 1
            link = posixpath.relpath(pages[resolved], page_dir or ".") + (f"#{frag}" if frag else "")
            return f"[{text}]({link}{m['title'] or ''})"
        report.to_repository += 1
        if not exists(resolved):
            report.missing.append(resolved)
        shown = resolved + ("/" if path.endswith("/") else "")
        if resolved in m["text"] or posixpath.basename(resolved) in m["text"]:
            return text
        return f"{text} (`{shown}`)"

    out: list[str] = []
    in_fence = False
    in_math = False                 # between a line holding only `$$` and the next one
    code_spans: list[tuple[int, int]] = []   # the stretches of the line no link starts in: code and formulas
    pending: str | None = None      # the id of an anchor line that sits right above a heading: the heading takes it
    lines = text.split("\n")
    for number, line in enumerate(lines):
        if _FENCE.match(line):
            in_fence = not in_fence
            out.append(line)
        elif in_fence:
            out.append(line)
        elif _DISPLAY_MATH.match(line):
            in_math = not in_math
            out.append(line)
        elif in_math:
            out.append(line)
        elif (anchor := _ANCHOR_LINE.match(line)):
            report.anchors += 1
            following = lines[number + 1] if number + 1 < len(lines) else ""
            if pending is None and _HEADING.match(following) and "{" not in following:
                pending = anchor[1]
            else:                   # not above a heading: a block of its own, which MkDocs can see (an inline one it cannot)
                out += [f'<div id="{anchor[1]}"></div>', ""]
        else:
            code_spans = [m.span() for m in _CODE_SPAN.finditer(line)] + [m.span() for m in _MATH_SPAN.finditer(line)]
            line = _LINK.sub(rewrite, line)
            if pending is not None and _HEADING.match(line):
                line = f"{line.rstrip()} {{#{pending}}}"
                pending = None
            out.append(line)
    fixed, report.list_fixes = _fix_lists(out)
    return "\n".join(fixed), report


def _fix_lists(lines: list[str]) -> tuple[list[str], int]:
    """A blank line before a list that follows a paragraph, and four spaces for an item nested by two or three."""
    out: list[str] = []
    fixes = 0
    in_fence = False
    previous_item_indent: int | None = None
    for line in lines:
        if _FENCE.match(line):
            in_fence = not in_fence
            out.append(line)
            previous_item_indent = None
            continue
        if in_fence:
            out.append(line)
            continue
        item = _ITEM.match(line)
        if not item:
            if not line.strip():
                previous_item_indent = previous_item_indent   # a blank line keeps the list going
            elif not line.startswith((" ", "\t")):
                previous_item_indent = None
            out.append(line)
            continue
        indent = len(item["indent"].replace("\t", "    "))
        before = out[-1] if out else ""
        if indent in (2, 3) and previous_item_indent == 0:
            line = "    " + line.lstrip()
            fixes += 1
            indent = 4
        elif (before.strip() and previous_item_indent is None and not _ITEM.match(before) and not before.startswith((" ", "\t", "|", ">", "#"))
              and not before.lstrip().startswith(("<!--", "-->", "---", "***"))
              and (item["marker"] in "-*+" or item["marker"][:-1] == "1")):    # as in CommonMark, only a bullet or "1." interrupts a paragraph
            out.append("")
            fixes += 1
        previous_item_indent = indent if indent < 4 else previous_item_indent
        out.append(line)
    return out, fixes
