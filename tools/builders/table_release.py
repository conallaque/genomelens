# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Which release of its source each identifier table reflects, and how a builder records it (E-426).

Layer: outside the product (developer tooling), standard library only.

A table of rsIDs, alleles, genes or ClinVar classifications is a copy of a database as it was on some day. When the table does not say which release it copied, nothing can check it against the
right one or refresh it on purpose, and a classification that moved since (it has: VCV 4288) looks like an error in the table. `data/identifier_table_releases.json` names, for every identifier
table in `data/`, how it was made and which release of its source it reflects, and `data/PROVENANCE.md` carries the same words (a block between two markers, written from the JSON by
`write_provenance`). A release is written only when it can be established: for a table a builder makes from NCBI, the build and the last-update time NCBI's own `einfo` reports for the
database, read when the table is written (`ncbi_release`); for every other table the words are exactly `unknown, rebuild needed`. A guess would read as a fact.

    python -m tools.builders.table_release --check     exit 1 when the PROVENANCE block is not what the JSON says
    python -m tools.builders.table_release --write     rewrite the block

A builder calls `record(...)` after it writes its table. The record does not touch the table: the tables are read by their own code in `core/`, `ancestry/`, `tools/` and the tests, several of
which parse a file line by line, so a header line added to a table would be read as its header or as a row by any that does not skip `#`. This pass changes no row.

Kinds: `built` (a committed builder makes it), `hand-edited` (no builder; rows are edited by hand), `derived` (made from other identifier tables, which carry the release; `derived_from` names them)
and `self-describing` (the table, or its JSON, carries its own source and version: `columns` or `json_keys` name where).
"""
from __future__ import annotations

import argparse
import datetime
import json
import os
import re
import sys
import tempfile
import urllib.request
from collections.abc import Callable
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
MANIFEST = ROOT / "data" / "identifier_table_releases.json"
PROVENANCE = ROOT / "data" / "PROVENANCE.md"
SCHEMA = "identifier_table_releases/1"
#: What a release is when it cannot be established.
UNKNOWN = "unknown, rebuild needed"
EINFO = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/einfo.fcgi?retmode=json&db="
KINDS = ("built", "hand-edited", "derived", "self-describing")
#: A release a builder established from NCBI: the database, the build NCBI names, when NCBI says it was last updated, and the day it was read.
ESTABLISHED = re.compile(r"NCBI (snp|clinvar) Build\d{6}-\d{4}\.\d+, updated \d{4}/\d{2}/\d{2} \d{2}:\d{2}, retrieved \d{4}-\d{2}-\d{2}")
BEGIN = "<!-- BEGIN identifier-table-releases: written by tools/builders/table_release.py from data/identifier_table_releases.json; do not edit by hand -->"
END = "<!-- END identifier-table-releases -->"
HEADING = "## Identifier tables and the source release each reflects"
INTRO = ("A table of rsIDs, alleles, genes or classifications copies a database as it was on some day. This section says which release each one copied, so that it can be checked against the right one. "
         "A release is written only when it can be established (a builder reads NCBI's own build and update time when it writes the table); otherwise the words are `unknown, rebuild needed`. "
         "The same facts are in `data/identifier_table_releases.json`, and `tests/unit/test_identifier_table_releases.py` fails when a table has none.")


def _fetch(url: str) -> bytes:
    with urllib.request.urlopen(url, timeout=30) as response:      # public database information; nothing about a person is sent
        return response.read()


def today() -> str:
    return datetime.date.today().isoformat()


def ncbi_release(db: str, *, fetch: Callable[[str], bytes] | None = None, day: str | None = None) -> tuple[str, str]:
    """(release, basis) for an NCBI Entrez database (`snp` or `clinvar`), from the build and the last-update time NCBI's `einfo` reports; (UNKNOWN, why) when NCBI cannot be asked, does not
    answer, or words its answer in a way this does not read."""
    day = day or today()
    try:
        info = json.loads((fetch or _fetch)(EINFO + db))["einforesult"]["dbinfo"][0]
        build, updated = str(info["dbbuild"]).strip(), str(info["lastupdate"]).strip()
    except (OSError, ValueError, KeyError, IndexError, TypeError) as exc:
        return UNKNOWN, f"NCBI's einfo was not read when the table was written ({type(exc).__name__}), so the release it reflects is not known; the table was written on {day}."
    release = f"NCBI {db} {build}, updated {updated}, retrieved {day}"
    if not ESTABLISHED.fullmatch(release):
        return UNKNOWN, f"NCBI's einfo answered in words this does not read (build {build!r}, last update {updated!r}); the table was written on {day}."
    return release, f"NCBI E-utilities einfo for db={db}, read when the table was written: build {build}, last update {updated}."


def load(path: Path | None = None) -> dict:
    return json.loads(Path(path or MANIFEST).read_text(encoding="utf-8"))


def _write_json(path: Path, data: dict) -> None:
    path = Path(path)
    handle, temporary = tempfile.mkstemp(dir=path.parent, suffix=".tmp")
    try:
        with os.fdopen(handle, "w", encoding="utf-8") as out:
            out.write(json.dumps(data, indent=2, ensure_ascii=False) + "\n")
        os.replace(temporary, path)
    finally:
        Path(temporary).unlink(missing_ok=True)


def provenance_text(manifest: dict) -> str:
    """The block of `data/PROVENANCE.md`, written from the manifest (markers included)."""
    tables = manifest["tables"]
    lines = [BEGIN, "", HEADING, "", INTRO, "", "| Table | How it was made | Source release |", "|---|---|---|"]
    for name in sorted(tables):
        entry = tables[name]
        made = {"built": f"built by `{entry.get('builder', '')}`", "hand-edited": "edited by hand (no builder is committed)",
                "derived": f"derived from {', '.join('`' + t + '`' for t in entry.get('derived_from', []))} by `{entry.get('builder', '')}`",
                "self-describing": "carries its own source and version"}[entry["kind"]]
        lines.append(f"| `{name}` | {made} | {entry['release']} |")
    lines.append("")
    for name in sorted(tables):
        entry = tables[name]
        lines.append(f"- `{name}`: {entry.get('source', '')} {entry.get('basis', '')}".rstrip())
    lines += ["", END]
    return "\n".join(lines)


def write_provenance(manifest_path: Path | None = None, provenance_path: Path | None = None) -> bool:
    """Put the block in the provenance file (replacing the one there, or at the end); True when the file changed."""
    block = provenance_text(load(manifest_path))
    path = Path(provenance_path or PROVENANCE)
    text = path.read_text(encoding="utf-8") if path.exists() else ""
    if BEGIN in text and END in text:
        head, rest = text.split(BEGIN, 1)
        tail = rest.split(END, 1)[1]
        new = head + block + tail
    else:
        new = text.rstrip("\n") + ("\n\n" if text else "") + block + "\n"
    if new == text:
        return False
    path.write_text(new, encoding="utf-8")
    return True


def provenance_is_current(manifest_path: Path | None = None, provenance_path: Path | None = None) -> bool:
    text = Path(provenance_path or PROVENANCE).read_text(encoding="utf-8")
    return BEGIN in text and END in text and provenance_text(load(manifest_path)) in text


def record(table: str, release: str, basis: str, *, builder: str | None = None, source: str | None = None, manifest_path: Path | None = None,
           provenance_path: Path | None = None) -> None:
    """A builder's record of the table it just wrote: the release it reflects (`ncbi_release` gives one) and how that is known. The table's other facts in the manifest (what made it, what its
    source is, unless the builder passes them) stay as they were, every other table's entry is untouched, and the block in `data/PROVENANCE.md` is written again from the result."""
    if release != UNKNOWN and not ESTABLISHED.fullmatch(release):
        raise ValueError(f"{release!r} is neither an established NCBI release nor {UNKNOWN!r}")
    path = Path(manifest_path or MANIFEST)
    manifest = load(path) if path.exists() else {"schema": SCHEMA, "tables": {}}
    entry = manifest["tables"].get(table, {"kind": "built"})
    entry = {**entry, "kind": "built", "release": release, "basis": basis}
    if builder is not None:
        entry["builder"] = builder
    if source is not None:
        entry["source"] = source
    manifest["tables"][table] = {k: entry[k] for k in ("kind", "builder", "derived_from", "columns", "json_keys", "source", "release", "basis") if k in entry}
    manifest["tables"] = dict(sorted(manifest["tables"].items()))
    _write_json(path, manifest)
    write_provenance(path, provenance_path)


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    group = ap.add_mutually_exclusive_group(required=True)
    group.add_argument("--check", action="store_true", help="exit 1 when the block in data/PROVENANCE.md is not what the manifest says")
    group.add_argument("--write", action="store_true", help="write the block from the manifest")
    args = ap.parse_args(argv)
    if args.write:
        print("data/PROVENANCE.md written" if write_provenance() else "data/PROVENANCE.md already current")
        return 0
    if provenance_is_current():
        return 0
    print("stale: data/PROVENANCE.md (python -m tools.builders.table_release --write)")
    return 1


if __name__ == "__main__":
    sys.exit(main())
