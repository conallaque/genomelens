# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Row-level price-year scan of a run's economics payloads (E-102, 2026-11-25).

A row that carries an input named in a past year's dollars ("cost saved per in-band adult, 2019 USD") must also carry the input that restates that year
("medical-care price index 2019 to 2026"). A row that names a year and does not was netted, unrestated, against the 2026 threshold.

This is NOT a ratio screen. A screen over the rows the change audit's broad bands explain missed the CAD in-band row (E-102: it moved x1.162 where x1.189 is right, and the bands that
explain the stroke row and the composite nets absorbed it). A check of each row's OWN inputs finds it, and the BRCA men rows of E-100, and on the 50 saved release-candidate payloads
(294 rows with inputs) found nothing else. It cannot see a cost whose year is in no input name, which is why `tests/unit/test_dated_costs_restated_a27.py` also walks the decision objects.

    python -m tools.audit.price_year_scan RUN_ROOT          # RUN_ROOT/<group>/<sample>/economics-payload.json
    python -m tools.audit.price_year_scan --file PAYLOAD

Exit status 1 while any row is found. Reads payloads as data; writes nothing.
"""
from __future__ import annotations

import argparse
import collections
import glob
import json
import re
import sys
from pathlib import Path

#: a year's dollars as an input names them ('2019 USD', '2019 US$', '2019 dollars')
NAMED = re.compile(r"\b((?:19|20)\d\d) (?:USD|US\$|dollars)(?!\w)")
#: the input that restates one year to another
RESTATES = re.compile(r"medical-care price index ((?:19|20)\d\d) to ((?:19|20)\d\d)")


def scan_payload(payload: object, price_year: int = 2026) -> list[tuple[str, str, int]]:
    """(path of the row, its label, the year it names) for every row with an input named in a year other than `price_year` and no input that restates that year."""
    found: list[tuple[str, str, int]] = []

    def walk(node: object, path: str) -> None:
        if isinstance(node, dict):
            ins = node.get("inputs")
            if isinstance(ins, list) and ins and all(isinstance(i, dict) and "name" in i for i in ins):
                named = {int(m.group(1)) for i in ins for m in [NAMED.search(str(i["name"]))] if m}
                restated = {int(m.group(1)) for i in ins for m in [RESTATES.search(str(i["name"]))] if m}
                label = str(node.get("decision") or node.get("key") or node.get("label") or path)[:60]
                found.extend((path, label, y) for y in sorted(named - restated - {price_year}))
            for k, v in node.items():
                walk(v, f"{path}.{k}" if path else str(k))
        elif isinstance(node, list):
            for i, v in enumerate(node):
                walk(v, f"{path}[{i}]")
    walk(payload, "")
    return found


def scan_files(files: list[str], price_year: int = 2026) -> dict[tuple[str, str, int], list[str]]:
    """{(row path with items as [*], label, year): the samples that have it}."""
    out: dict[tuple[str, str, int], list[str]] = collections.defaultdict(list)
    for f in files:
        sample = "/".join(Path(f).parts[-3:-1])
        for path, label, year in scan_payload(json.loads(Path(f).read_text(encoding="utf-8")), price_year):
            out[(re.sub(r"\[\d+\]", "[*]", path), label, year)].append(sample)
    return out


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=(__doc__ or "").splitlines()[0])
    ap.add_argument("root", nargs="?", help="a run root: RUN_ROOT/<group>/<sample>/economics-payload.json")
    ap.add_argument("--file", help="one payload")
    ap.add_argument("--price-year", type=int, default=2026)
    args = ap.parse_args(argv)
    files = [args.file] if args.file else sorted(glob.glob(str(Path(args.root or ".").expanduser()) + "/*/*/economics-payload.json"))
    found = scan_files(files, args.price_year)
    print(f"{len(files)} payloads; {len(found)} (row, year) groups with a dated input and no restatement")
    for (path, label, year), samples in sorted(found.items(), key=lambda x: (-len(x[1]), x[0])):
        print(f"  {len(samples):3} genomes  {label:58} {year}  {path}")
    return 1 if found else 0


if __name__ == "__main__":
    sys.exit(main())
