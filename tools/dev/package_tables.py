# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Generate the module table in each package README.

Layer: outside the product (developer tooling).
Columns: module, lines, production status (from validation/production_reachability.json), first docstring line.
Writes the table between <!-- BEGIN GENERATED --> / <!-- END GENERATED --> markers in <pkg>/README.md.
    python -m tools.dev.package_tables           rewrite the tables
    python -m tools.dev.package_tables --check   exit 1 if any table is stale (used by tests/structure)
"""
import ast, json, pathlib, sys
ROOT = pathlib.Path(__file__).resolve().parents[2]
PKGS = ["core", "econ", "risk", "wellness", "pgx", "report", "interpret", "ancestry", "pipeline", "tools"]
CLS = json.loads((ROOT / "validation/production_reachability.json").read_text())["module_seed_class"]
LABEL = {"PROD_IMPORTED": "production", "TOOL_ONLY": "tools only", "TEST_ONLY": "tests only",
         "VALIDATION_ONLY": "validation only", "DEAD": "no importer", "ENTRY_POINT": "entry point"}
BEGIN, END = "<!-- BEGIN GENERATED: module table -->", "<!-- END GENERATED: module table -->"

def first_line(path):
    try:
        d = ast.get_docstring(ast.parse(path.read_text()))
    except SyntaxError:
        return "(unparseable)"
    if not d:
        return "(no docstring)"
    return d.strip().splitlines()[0].replace("|", "/")[:140]

MOVED_MARKER = "GENOMELENS-MOVED-MODULE-SHIM"


def table(pkg):
    rows, aliases = [], 0
    for p in sorted((ROOT / pkg).rglob("*.py")):
        if "__pycache__" in p.parts or p.name == "__init__.py":
            continue
        if MOVED_MARKER in p.read_text(errors="ignore"):
            aliases += 1              # an old path a restructure move left behind: it names the new home
            continue
        mod = ".".join(p.relative_to(ROOT).with_suffix("").parts)
        status = LABEL.get(CLS.get(mod, ""), "script (run directly)" if pkg == "tools" else "not classified")
        lines = sum(1 for _ in p.open(errors="replace"))
        rows.append(f"| `{p.relative_to(ROOT / pkg)}` | {lines:,} | {status} | {first_line(p)} |")
    note = (f" {aliases} more files are aliases left at old paths by the restructure (each names the module's new home"
            f" in its first line) and are not listed." if aliases else "")
    return "\n".join([BEGIN, "", f"{len(rows)} modules. Status comes from `validation/production_reachability.json`; regenerate after any move.{note}", "",
                      "| Module | Lines | Runs in | What it does (first docstring line) |", "|---|---:|---|---|", *rows, "", END])

def main(argv=None):
    argv = sys.argv[1:] if argv is None else argv
    check = "--check" in argv

    stale = []
    for pkg in PKGS:
        readme = ROOT / pkg / "README.md"
        text = readme.read_text() if readme.exists() else ""
        new_block = table(pkg)
        if BEGIN in text and END in text:
            new = text.split(BEGIN)[0] + new_block + text.split(END, 1)[1]
        else:
            new = text.rstrip() + "\n\n" + new_block + "\n"
        if new != text:
            stale.append(pkg)
            if not check:
                readme.write_text(new)
    print(("stale: " if check else "written: ") + (", ".join(stale) or "none"))
    return 1 if (check and stale) else 0


if __name__ == "__main__":
    raise SystemExit(main())
