# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Build the documentation site from the repository's documents (milestone C14, 2026-11-23).

Layer: outside the product (developer tooling). Run from the repository root:

    python -m tools.docs.build_site [--out build/docs-site] [--audience internal|partner|public] [--stage-only]

It writes `OUT/src/` (the pages, prepared by `tools/docs/markdown_prep.py`, plus the two generated reference pages), `OUT/mkdocs.yml`
and, unless `--stage-only`, `OUT/site/`: plain HTML, CSS and JavaScript that opens from the disk (`site/index.html`, no server, no
network, search included). MkDocs (BSD-2) and its Material theme (MIT) are the only tools, in a virtual environment of their own
(`requirements-docs.lock`, hashes included); nothing here is part of the program. `docs/DOCS_SITE.md` says how to set that up.

WHAT THE BUILD PROMISES, each checked on every run and by tests/unit/test_docs_site.py:
1. Only pages the audience may read (`tools/docs/pages.py`); for `partner` and `public`, each page is also scanned by
   `tools/audit/partner_disclosure_scan.py` and the build stops on any finding.
2. The site loads nothing from the web: no external script, stylesheet, image or font in a page or in the stylesheets.
3. Two npm packages ship inside the site: KaTeX (MIT), which typesets the formulas, and iframe-worker (MIT), which lets the search
   run in a page opened from the disk. `python -m tools.docs.fetch_vendor` fetches them once, checked against the integrity value
   in `tools/docs/vendored.json`; the build checks each file it copies against the SHA-256 there. Without them (`--vendor` unset)
   the site is still built, and works when served over http, but does not search from the disk and leaves a formula as TeX.
4. MkDocs's strict mode: a missing file or a link it cannot place stops the build. (An anchor that does not exist is listed in
   `site-build.json`, not fatal: some documents are historical records with stale links.)
5. `site-build.json` in the site records the commit, the date, the audience, and each page with the document it came from and
   that document's SHA-256, so the site says what it was made from.
"""
from __future__ import annotations

import argparse
import hashlib
import html.parser
import json
import re
import shutil
import subprocess
import sys
from dataclasses import dataclass, field
from datetime import date
from pathlib import Path
from typing import Any

from tools.docs import generated, markdown_prep
from tools.docs import pages as manifest

ROOT = Path(__file__).resolve().parents[2]
DEFAULT_OUT = ROOT / "build" / "docs-site"
VENDOR_DIR = ROOT / "build" / "docs-vendor"
#: Typesets what the arithmatex extension marks as math (`\\( ... \\)` inline, `\\[ ... \\]` display) when a page is opened.
KATEX_INIT = """document$.subscribe(({ body }) => {
  renderMathInElement(body, {
    delimiters: [
      { left: "\\\\[", right: "\\\\]", display: true },
      { left: "\\\\(", right: "\\\\)", display: false },
    ],
  })
})
"""
CONTRACT_SCHEMAS = "econ/partner"
SCHEMA_GLOB = "genomelens_partner_v*.schema.json"


class BuildError(RuntimeError):
    """The build stopped: a page the audience may not read, a link the site cannot keep, or a page that loads from the web."""


@dataclass
class Record:
    audience: str
    commit: str
    built: str
    pages: list[dict[str, Any]] = field(default_factory=list)
    totals: dict[str, int] = field(default_factory=dict)
    missing_links: dict[str, list[str]] = field(default_factory=dict)
    tools: dict[str, str] = field(default_factory=dict)
    math: str = ""
    unresolved_anchors: list[str] = field(default_factory=list)


def _commit() -> str:
    """The commit of the repository this tool sits in; "unknown" outside one (a copy of the tree has no commit of its own)."""
    try:
        top = subprocess.run(["git", "rev-parse", "--show-toplevel"], cwd=ROOT, capture_output=True, text=True, check=True).stdout.strip()
        if Path(top).resolve() != ROOT.resolve():
            return "unknown"
        return subprocess.run(["git", "rev-parse", "HEAD"], cwd=ROOT, capture_output=True, text=True, check=True).stdout.strip()
    except (OSError, subprocess.CalledProcessError):
        return "unknown"


def _scalar(value: Any) -> str:
    if isinstance(value, bool):
        return "true" if value else "false"
    if value is None:
        return "null"
    if value == []:
        return "[]"
    if value == {}:
        return "{}"
    return json.dumps(value) if isinstance(value, str) else str(value)


def _key(name: str) -> str:
    """A mapping key: bare when it is a plain word, otherwise quoted (a title such as "Models: engine" holds a colon)."""
    return name if re.fullmatch(r"[A-Za-z0-9_.]+", name) else json.dumps(name)


def _yaml(value: Any, indent: int = 0) -> list[str]:
    """YAML for the small config this build writes: dicts, lists, strings (JSON-quoted, which YAML reads), numbers, booleans."""
    pad = "  " * indent
    lines: list[str] = []
    if isinstance(value, dict):
        for key, item in value.items():
            if isinstance(item, dict | list) and item:
                lines += [f"{pad}{_key(key)}:", *_yaml(item, indent + 1)]
            else:
                lines.append(f"{pad}{_key(key)}: {_scalar(item)}")
        return lines
    for item in value:
        if isinstance(item, dict):
            sub = _yaml(item, indent + 1)
            lines += [f"{pad}- {sub[0].lstrip()}", *sub[1:]]
        elif isinstance(item, list):
            raise ValueError("a list inside a list is not used by this config")
        else:
            lines.append(f"{pad}- {_scalar(item)}")
    return lines


def _nav(sections: list[tuple[str, list[manifest.Page]]]) -> list[Any]:
    nav: list[Any] = []
    for name, pages in sections:
        nav.append({"Home": pages[0].path} if name == "Home" else {name: [{p.title: p.path} for p in pages]})
    return nav


def mkdocs_config(sections: list[tuple[str, list[manifest.Page]]], audience: str, commit: str, built: str,
                  vendored: bool = False) -> dict[str, Any]:
    """The MkDocs configuration: Material, no web fonts, pages that open from the disk, search that works from the disk."""
    config = {
        "site_name": "GenomeLens documentation",
        "docs_dir": "src",
        "site_dir": "site",
        "use_directory_urls": False,
        "copyright": f"{audience.capitalize()} documentation, built {built} from commit {commit[:8]}."
                     + (" Not for publication." if audience == "internal" else ""),
        "theme": {
            "name": "material", "language": "en", "font": False,
            "features": ["navigation.sections", "navigation.top", "content.code.copy", "search.highlight", "toc.follow"],
            "palette": [
                {"media": "(prefers-color-scheme: light)", "scheme": "default", "primary": "indigo",
                 "toggle": {"icon": "material/brightness-7", "name": "Switch to dark mode"}},
                {"media": "(prefers-color-scheme: dark)", "scheme": "slate", "primary": "indigo",
                 "toggle": {"icon": "material/brightness-4", "name": "Switch to light mode"}}],
        },
        "plugins": ["search"],
        "markdown_extensions": ["tables", "fenced_code", "admonition", "attr_list", "sane_lists", "pymdownx.details",
                                "pymdownx.superfences", {"pymdownx.arithmatex": {"generic": True}}, {"toc": {"permalink": True}}],
        "validation": {"omitted_files": "warn", "absolute_links": "warn", "unrecognized_links": "warn", "anchors": "info"},
        "extra": {"generator": False},
        "nav": _nav(sections),
    }
    if vendored:   # the shim stands in for the one the offline plugin would load from the web (it adds its own unless one is listed)
        config["plugins"] = ["search", "offline"]
        config["extra"]["polyfills"] = ["assets/iframe-worker/shim.js"]
        config["extra_css"] = ["assets/katex/katex.min.css"]
        config["extra_javascript"] = ["assets/katex/katex.min.js", "assets/katex/auto-render.min.js", "assets/katex/init.js"]
    return config


_BLURBS = {"User guide": "Running the program, what it reads and what it writes, and the words it uses.",
           "Partner guide": "What a partner receives: the contract, the local interface and how a release is built and checked.",
           "Validation guide": "How the numbers are made and checked: methods, governance, validation results and the models' equations."}


def _home(sections: list[tuple[str, list[manifest.Page]]], audience: str, commit: str, built: str) -> str:
    lines = ["# GenomeLens documentation", "",
             "GenomeLens connects genetic evidence to decisions, their uncertainty and their health-economic consequences, on the "
             "reader's own machine. These pages are built from the documents the repository already holds, in three guides.", ""]
    for name, pages in sections:
        if name != "Home":
            lines += [f"## {name}", "", _BLURBS.get(name, ""), "", *(f"* [{p.title}]({p.path})" for p in pages), ""]
    if audience == "internal":
        about = ("This is the **internal** edition, built on {built} from commit `{commit}`. It carries documents that name the "
                 "program's own modules and data files, so it is for the people who work on the program and is not for publication. ")
    else:
        about = f"This is the **{audience}** edition, built on {{built}} from commit `{{commit}}`. "
    about += ("It is plain files: open `index.html` from the disk. It loads nothing from the web, and its search runs in the page. "
              "`site-build.json` names every page's source document and that document's SHA-256.")
    return "\n".join([*lines, "## About this site", "", about.format(built=built, commit=commit[:8]), ""])


def _schemas() -> dict[str, Path]:
    """{contract version title: its schema file} for every version the repository holds a JSON Schema of."""
    out = {}
    for path in sorted((ROOT / CONTRACT_SCHEMAS).glob(SCHEMA_GLOB)):
        out[json.loads(path.read_text())["title"]] = path
    return out


def _write(path: Path, text: str) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(text.rstrip("\n") + "\n", encoding="utf-8")


def _install_vendor(src: Path, vendor: Path) -> str:
    """Copy the two pinned npm packages (`tools/docs/fetch_vendor.py` unpacks them under `vendor`) into the site's assets, after
    checking each file against `tools/docs/vendored.json`. Returns the version of KaTeX. Raises BuildError."""
    from tools.docs import fetch_vendor
    pins = fetch_vendor.packages()
    for name, pin in pins.items():
        folder = vendor / name / "package"
        if not fetch_vendor.files_match(folder, pin):
            raise BuildError(f"{folder} does not hold {name} {pin['version']} as pinned; run `python -m tools.docs.fetch_vendor` "
                             f"(it fetches from {pin['tarball']} and checks {pin['tarball_integrity'][:24]}...)")
    katex = vendor / "katex" / "package"
    assets = src / "assets" / "katex"
    (assets / "fonts").mkdir(parents=True)
    shutil.copyfile(katex / "dist" / "katex.min.js", assets / "katex.min.js")
    shutil.copyfile(katex / "dist" / "katex.min.css", assets / "katex.min.css")
    shutil.copyfile(katex / "dist" / "contrib" / "auto-render.min.js", assets / "auto-render.min.js")
    shutil.copyfile(katex / "LICENSE", assets / "LICENSE.txt")
    for font in sorted((katex / "dist" / "fonts").glob("*.woff2")):   # the stylesheet lists woff2 first; every browser that runs the page reads it
        shutil.copyfile(font, assets / "fonts" / font.name)
    (assets / "init.js").write_text(KATEX_INIT, encoding="utf-8")
    shim = src / "assets" / "iframe-worker"
    shim.mkdir(parents=True)
    shutil.copyfile(vendor / "iframe-worker" / "package" / "shim" / "index.js", shim / "shim.js")
    shutil.copyfile(vendor / "iframe-worker" / "package" / "LICENSE", shim / "LICENSE.txt")
    return pins["katex"]["version"]


def stage(out: Path, audience: str = "internal", built: str | None = None, vendor: Path | None = None) -> Record:
    """Write `OUT/src/` and `OUT/mkdocs.yml`; return the record of what is in them. Raises BuildError."""
    sections = manifest.for_audience(audience)
    built = built or date.today().isoformat()
    record = Record(audience, _commit(), built)
    src = out / "src"
    shutil.rmtree(src, ignore_errors=True)
    src.mkdir(parents=True)
    katex_version = _install_vendor(src, vendor) if vendor else None
    carried = {p.source: p.path for _, ps in sections for p in ps if p.source}
    assets: dict[str, str] = {}

    def image(path: str) -> str | None:
        file = ROOT / path
        if not file.is_file() or file.stat().st_size > markdown_prep.MAX_IMAGE_BYTES:
            return None
        if path not in assets:
            assets[path] = f"assets/img/{hashlib.sha256(path.encode()).hexdigest()[:8]}-{file.name}"
            (src / assets[path]).parent.mkdir(parents=True, exist_ok=True)
            shutil.copyfile(file, src / assets[path])
        return assets[path]

    schema_files = _schemas()
    schemas = {title: json.loads(path.read_text()) for title, path in schema_files.items()}
    served = {title: f"files/{path.name}" for title, path in schema_files.items()}
    texts: dict[str, str] = {}
    totals = {"to_pages": 0, "to_repository": 0, "images_copied": 0, "images_dropped": 0, "list_fixes": 0, "anchors": 0}
    for _, ps in sections:
        for page in ps:
            if page.generator == "home":
                texts[page.path] = _home(sections, audience, record.commit, built)
            elif page.generator == "api":
                from serve import api
                spec = api.openapi()
                _write(src / "files" / "openapi.json", json.dumps(spec, indent=2))
                texts[page.path] = generated.api_page(spec, "../files/openapi.json")
            elif page.generator == "contract":
                for title, path in schema_files.items():
                    _write(src / served[title], path.read_text())
                texts[page.path] = generated.contract_page(schemas, {t: "../" + f for t, f in served.items()})
            else:
                assert page.source
                document = (ROOT / page.source).read_text(encoding="utf-8")
                texts[page.path], report = markdown_prep.prepare(
                    document, source=page.source, page=page.path, pages=carried, exists=lambda p: (ROOT / p).exists(), image=image)
                for key in totals:
                    totals[key] += getattr(report, key)
                if report.missing:
                    record.missing_links[page.source] = sorted(set(report.missing))
            digest = hashlib.sha256((ROOT / page.source).read_bytes()).hexdigest() if page.source else ""
            record.pages.append({"path": page.path, "title": page.title, "source": page.source, "source_sha256": digest,
                                 "audience": page.audience})
    if audience != "internal":
        _scan_for_disclosure(texts)
    for path, text in texts.items():
        _write(src / path, text)
    record.totals = totals
    record.math = f"typeset by KaTeX {katex_version}" if katex_version else "left as TeX (no vendored packages given)"
    _write(out / "mkdocs.yml", "\n".join(_yaml(mkdocs_config(sections, audience, record.commit, built, vendored=bool(vendor)))))
    return record


def _scan_for_disclosure(texts: dict[str, str]) -> None:
    """A partner or public build stops on any finding of the partner disclosure scan in any page it carries."""
    from tools.audit import partner_disclosure_scan as scan
    problems = [f"{path}: {finding}" for path, text in texts.items() for finding in scan.scan(text)]
    if problems:
        raise BuildError(f"{len(problems)} disclosure finding(s) in pages this audience would be handed:\n" + "\n".join(problems[:20]))


class _Loads(html.parser.HTMLParser):
    """Collect what a page makes the browser fetch: the address of each script, stylesheet, picture, font, frame or media file."""
    _FETCHES = {"script": "src", "img": "src", "source": "src", "iframe": "src", "video": "src", "audio": "src", "embed": "src",
                "object": "data", "track": "src"}
    _NOT_FETCHED_RELS = {"canonical", "alternate", "author", "license", "help", "next", "prev", "search", "me", "shortlink"}

    def __init__(self) -> None:
        super().__init__()
        self.urls: list[str] = []

    def handle_starttag(self, tag: str, attrs: list[tuple[str, str | None]]) -> None:
        a = dict(attrs)
        url = None
        if tag == "link" and not (set((a.get("rel") or "").lower().split()) & self._NOT_FETCHED_RELS):
            url = a.get("href")
        elif tag in self._FETCHES:
            url = a.get(self._FETCHES[tag])
        for address in ([url] if url else []) + [u.split()[0] for u in (a.get("srcset") or "").split(",") if u.strip()]:
            if address.startswith(("http://", "https://", "//")):
                self.urls.append(address)


def external_loads(site: Path) -> list[str]:
    """Every file of the built site that makes the browser go to the web, as `file: address`. Empty means the site is self-contained."""
    found = []
    for page in sorted(site.rglob("*.html")):
        parser = _Loads()
        parser.feed(page.read_text(encoding="utf-8", errors="replace"))
        found += [f"{page.relative_to(site)}: {u}" for u in parser.urls]
    for sheet in sorted(site.rglob("*.css")):
        css = sheet.read_text(encoding="utf-8", errors="replace")
        addresses = set(re.findall(r"url\(\s*['\"]?((?:https?:)?//[^)'\"]+)", css)) | \
            set(re.findall(r"@import\s+['\"]((?:https?:)?//[^'\"]+)", css))
        found += [f"{sheet.relative_to(site)}: {address}" for address in sorted(addresses)]
    return found


def build(out: Path = DEFAULT_OUT, audience: str = "internal", stage_only: bool = False, built: str | None = None,
          vendor: Path | None = None) -> Record:
    record = stage(out, audience, built, vendor)
    if stage_only:
        return record
    try:
        import material  # noqa: F401
        import mkdocs
    except ImportError as e:
        raise BuildError("MkDocs and its Material theme are not installed in this Python (docs/DOCS_SITE.md says how to make the "
                         f"virtual environment from requirements-docs.lock): {e}") from e
    shutil.rmtree(out / "site", ignore_errors=True)
    done = subprocess.run([sys.executable, "-m", "mkdocs", "build", "--strict", "-f", str(out / "mkdocs.yml")], cwd=ROOT,
                          capture_output=True, text=True)
    if done.returncode:
        raise BuildError("mkdocs stopped the build (strict mode):\n" + (done.stdout + done.stderr)[-3000:])
    record.unresolved_anchors = sorted(set(re.findall(r"Doc file '([^']+)' contains a link '([^']+)', but the doc '[^']+' does not contain an anchor",
                                                      done.stdout + done.stderr)))
    loads = external_loads(out / "site")
    if loads:
        raise BuildError(f"{len(loads)} thing(s) in the built site load from the web:\n" + "\n".join(loads[:20]))
    missing = [p["path"] for p in record.pages if not (out / "site" / p["path"].replace(".md", ".html")).is_file()]
    if missing:
        raise BuildError("pages missing from the built site: " + ", ".join(missing))
    record.tools = {"mkdocs": getattr(mkdocs, "__version__", ""), "mkdocs-material": getattr(sys.modules["material"], "__version__", "")}
    _write(out / "site" / "site-build.json", json.dumps(record.__dict__, indent=2))
    return record


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--out", type=Path, default=DEFAULT_OUT, help="where to build (default build/docs-site, which git ignores)")
    ap.add_argument("--audience", choices=manifest.AUDIENCES, default="internal")
    ap.add_argument("--stage-only", action="store_true", help="write the prepared pages and mkdocs.yml, and do not run MkDocs")
    ap.add_argument("--date", default=None, help="the build date to print (default today)")
    ap.add_argument("--vendor", type=Path, default=VENDOR_DIR if VENDOR_DIR.is_dir() else None,
                    help="where `python -m tools.docs.fetch_vendor` unpacked the two pinned packages (default build/docs-vendor "
                         "when it exists); without them the site cannot search from the disk and leaves formulas as TeX")
    args = ap.parse_args(argv)
    try:
        record = build(args.out, args.audience, args.stage_only, args.date, args.vendor)
    except BuildError as e:
        print(f"build stopped: {e}", file=sys.stderr)
        return 1
    where = args.out / ("src" if args.stage_only else "site/index.html")
    print(f"{len(record.pages)} pages for the {record.audience} audience, from commit {record.commit[:8]}: {where}")
    print("links:", ", ".join(f"{v} {k.replace('_', ' ')}" for k, v in record.totals.items()), f"; math: {record.math}")
    if record.unresolved_anchors:
        print(f"  {len(record.unresolved_anchors)} link(s) to a heading that is not on the page they point at (listed in site-build.json)")
    for source, missing in sorted(record.missing_links.items()):
        print(f"  {source}: {len(missing)} link(s) to repository files that no longer exist")
    return 0


if __name__ == "__main__":
    sys.exit(main())
