# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Run axe-core over rendered report pages in Chromium, light and dark, and say what it found (E28, the ranking's B7).

    python -m tools.dev.a11y_axe [--axe PATH/axe.min.js] [--out result.json] [--fail-on serious] [--allow color-contrast] PAGE.html|DIR [...]

axe-core (Deque Systems, MPL-2.0) is not vendored: pass the copy from your own install (npm `axe-core`, a Quarto or RStudio install) with `--axe`, or name it in GENOMELENS_AXE_JS. Each page is loaded from disk with the color scheme set to light and then to
dark, axe runs on the loaded page, and the result is grouped by rule: its impact, the pages it fires on and its nodes in each scheme. The exit code is 1 when a rule at or above `--fail-on` (default `serious`) fires
and is not named by `--allow`, so a release script can run it on the three report modes (`docs/ACCESSIBILITY.md` says how and what is left).

What it does not do: axe finds the barriers a program can recognize. It cannot judge a heading's wording, a table's reading order or whether a chart has a text equivalent that says the same thing, and it
says nothing about how the page sounds in a screen reader. Nothing here replaces testing with people.
"""
from __future__ import annotations

import argparse
import collections
import json
import os
import sys
from pathlib import Path

#: the environment variable that names the copy of axe-core when `--axe` is not given (the test of the main report reads it too)
AXE_ENV = "GENOMELENS_AXE_JS"
IMPACT_ORDER = ("minor", "moderate", "serious", "critical")
SCHEMES = ("light", "dark")

_RUN_AXE = """async () => {
    const r = await axe.run(document, {resultTypes: ['violations']});
    return r.violations.map(v => ({id: v.id, impact: v.impact, help: v.help, nodes: v.nodes.length,
        sample: v.nodes.slice(0, 3).map(n => ({target: n.target.join(' '), html: n.html.slice(0, 160)}))}));
}"""


def collect_pages(paths: list[str]) -> list[Path]:
    """The `.html` files named, and those directly inside each directory named, in name order."""
    pages: list[Path] = []
    for raw in paths:
        p = Path(raw).resolve()
        pages += sorted(p.glob("*.html")) if p.is_dir() else [p]
    return pages


def run_axe(axe_js: str, pages: list[Path], schemes: tuple[str, ...] = SCHEMES) -> dict:
    """Load each page in Chromium under each color scheme and run axe: `{"runs": [{"page", "scheme", "violations" | "error"}]}`."""
    from playwright.sync_api import sync_playwright
    runs: list[dict] = []
    with sync_playwright() as pw:
        browser = pw.chromium.launch()
        for scheme in schemes:
            context = browser.new_context(color_scheme=scheme, viewport={"width": 1280, "height": 900})
            for path in pages:
                page = context.new_page()
                try:
                    page.goto(path.as_uri(), wait_until="load", timeout=60000)
                    page.add_script_tag(content=axe_js)
                    runs.append({"page": path.name, "folder": path.parent.name, "scheme": scheme, "violations": page.evaluate(_RUN_AXE)})
                except Exception as e:      # a page that cannot be loaded is a result, not a crash
                    runs.append({"page": path.name, "folder": path.parent.name, "scheme": scheme, "error": f"{type(e).__name__}: {e}"})
                finally:
                    page.close()
            context.close()
        browser.close()
    return {"runs": runs}


def summarize(result: dict) -> list[dict]:
    """One row for each rule that fired, worst impact first: `{"id", "impact", "help", "pages", "nodes": {scheme: n}}`."""
    rules: dict[str, dict] = {}
    for run in result["runs"]:
        for v in run.get("violations", []):
            row = rules.setdefault(v["id"], {"id": v["id"], "impact": v["impact"], "help": v["help"], "pages": set(), "nodes": collections.Counter()})
            row["pages"].add(f'{run["folder"]}/{run["page"]}')
            row["nodes"][run["scheme"]] += v["nodes"]
    rows = [{**r, "pages": sorted(r["pages"]), "nodes": dict(r["nodes"])} for r in rules.values()]
    return sorted(rows, key=lambda r: (-IMPACT_ORDER.index(r["impact"] or "minor"), -sum(r["nodes"].values()), r["id"]))


def failing(rows: list[dict], fail_on: str = "serious", allow: frozenset[str] | set[str] = frozenset()) -> list[dict]:
    """The rows at or above the impact `fail_on` whose rule is not allowed."""
    floor = IMPACT_ORDER.index(fail_on)
    return [r for r in rows if r["id"] not in allow and IMPACT_ORDER.index(r["impact"] or "minor") >= floor]


def render(rows: list[dict], errors: list[dict]) -> str:
    lines = [f'{r["impact"]:9s} {r["id"]:30s} pages {len(r["pages"]):3d}   nodes light {r["nodes"].get("light", 0):5d}  dark {r["nodes"].get("dark", 0):5d}   {r["help"]}' for r in rows]
    lines += [f'ERROR {e["folder"]}/{e["page"]} ({e["scheme"]}): {e["error"][:100]}' for e in errors]
    return "\n".join(lines) if lines else "axe found nothing on any page"


def build_parser() -> argparse.ArgumentParser:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("pages", nargs="+", help="HTML files, or folders holding them")
    ap.add_argument("--axe", type=Path, default=None, help=f"path to axe.min.js (axe-core); default: the file named by ${AXE_ENV}")
    ap.add_argument("--out", type=Path, help="write the raw result as JSON")
    ap.add_argument("--fail-on", default="serious", choices=IMPACT_ORDER)
    ap.add_argument("--allow", action="append", default=[], help="a rule id to leave out of the exit code (repeatable)")
    return ap


def main(argv: list[str] | None = None) -> int:
    args = build_parser().parse_args(argv)
    axe = args.axe or (Path(os.environ[AXE_ENV]) if os.environ.get(AXE_ENV) else None)
    if axe is None or not axe.is_file():
        print(f"give --axe PATH/axe.min.js or set {AXE_ENV} to it: axe-core is not vendored" + (f" ({axe} is not a file)" if axe else ""), file=sys.stderr)
        return 2
    pages = collect_pages(args.pages)
    if not pages:
        print("no HTML pages found", file=sys.stderr)
        return 2
    result = run_axe(axe.read_text(encoding="utf-8"), pages)
    if args.out:
        args.out.write_text(json.dumps(result, indent=1), encoding="utf-8")
    rows = summarize(result)
    print(render(rows, [r for r in result["runs"] if "error" in r]))
    bad = failing(rows, args.fail_on, set(args.allow))
    errors = any("error" in r for r in result["runs"])
    return 1 if bad or errors else 0


if __name__ == "__main__":
    raise SystemExit(main())
