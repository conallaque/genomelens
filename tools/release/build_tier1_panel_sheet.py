# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Write the Tier 1 panel program sheet: the page and the CSV of every figure on it (A6, route 07).

Layer: outside the product (developer tooling). The sheet holds a published model's figures and nothing from a genome,
so no run writes it; this tool does (decided by the coordinator on the project's delegation, 2026-11-23: a separate file,
after D-044's precedent for partner files). It writes two files into the folder `--out` names, and nothing else.

    python -m tools.release.build_tier1_panel_sheet --out DIR [--test-price USD ...]

`--test-price` adds age-30 rows at that assay price, in the source's 2020 USD; repeat it for more than one.
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from econ.program import tier1_panel as tp  # noqa: E402
from report.program_sheet import render_program_sheet  # noqa: E402

HTML_NAME, CSV_NAME = "tier1_panel_program.html", "tier1_panel_program.csv"


def write(out: Path, test_prices=()) -> tuple[Path, Path]:
    """Write the page and the CSV into `out`; return their paths."""
    out.mkdir(parents=True, exist_ok=True)
    page, table = out / HTML_NAME, out / CSV_NAME
    page.write_text(render_program_sheet(test_prices), encoding="utf-8")
    table.write_text(tp.csv_text(test_prices), encoding="utf-8")
    return page, table


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description="Write the Tier 1 panel program sheet and its CSV.")
    ap.add_argument("--out", required=True, type=Path, help="the folder to write the page and the CSV into")
    ap.add_argument("--test-price", type=float, action="append", default=[],
                    help="an assay price in the source's 2020 USD; repeat for more than one")
    a = ap.parse_args(argv)
    for p in a.test_price:
        try:
            tp.at_test_price(p)          # refuses a negative or non-finite price before anything is written
        except ValueError as exc:
            ap.error(str(exc))
    page, table = write(a.out, tuple(a.test_price))
    print(f"wrote {page} and {table}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
