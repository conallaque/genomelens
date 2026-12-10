# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Write the Tier 1 panel budget-impact page and its CSV for a plan's own inputs (A12, route 07).

Layer: outside the product (developer tooling). The analysis holds a published model's figures and the plan's own inputs and nothing
from a genome, so no run writes it; this tool does (decided by the coordinator on the project's delegation, 2026-11-23: a separate
file, after D-044's precedent for partner files, beside the program sheet). It writes two files into the folder `--out` names, and
nothing else. Every input has a default (`python -m tools.release.build_tier1_panel_budget --list`); a plan replaces any of them.

    python -m tools.release.build_tier1_panel_budget --out DIR [--set KEY=VALUE ...]

`--set uptake_coverage_by_year=0.1,0.2,0.3,0.4,0.5` takes five shares; every other key takes one number. Money is in current dollars.
An unknown key or a value out of range is refused, and nothing is written.
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from econ.program import payer_budget as pb  # noqa: E402
from report.program_budget import render_program_budget  # noqa: E402

HTML_NAME, CSV_NAME = "tier1_panel_budget.html", "tier1_panel_budget.csv"


def parse_overrides(pairs: list[str]) -> dict[str, object]:
    """`KEY=VALUE` strings as the overrides `payer_budget.run` takes."""
    out: dict[str, object] = {}
    for item in pairs:
        key, sep, raw = item.partition("=")
        if not sep or not key:
            raise pb.BudgetInputError(f"{item!r} is not KEY=VALUE")
        try:
            out[key] = tuple(float(x) for x in raw.split(",")) if "," in raw else float(raw)
        except ValueError:
            raise pb.BudgetInputError(f"{key}: {raw!r} is not a number") from None
    return out


def write(out: Path, overrides: dict[str, object] | None = None) -> tuple[Path, Path]:
    """Write the page and the CSV into `out`. The inputs are checked first, so a refused value writes nothing."""
    pb.run(overrides)
    out.mkdir(parents=True, exist_ok=True)
    page, table = out / HTML_NAME, out / CSV_NAME
    page.write_text(render_program_budget(overrides), encoding="utf-8")
    table.write_text(pb.csv_text(overrides), encoding="utf-8")
    return page, table


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description="Write the Tier 1 panel budget-impact page and its CSV.")
    ap.add_argument("--out", type=Path, help="the folder to write the page and the CSV into")
    ap.add_argument("--set", dest="sets", action="append", default=[], metavar="KEY=VALUE", help="replace one input; repeat")
    ap.add_argument("--list", action="store_true", help="list every input with its default, tier and source, and stop")
    a = ap.parse_args(argv)
    if a.list:
        for i in pb.defaults():
            print(f"{i.key:34} {pb.shown(i.value, i.unit):>24}  {i.tier:10} {i.label}")
        return 0
    if a.out is None:
        ap.error("--out is required")
    try:
        page, table = write(a.out, parse_overrides(a.sets))
    except pb.BudgetInputError as exc:
        ap.error(str(exc))
    print(f"wrote {page} and {table}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
