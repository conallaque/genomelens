# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Write the program view's page and its CSV for a plan's own inputs (A43, 2026-11-28).

Layer: outside the product (developer tooling). The view holds a published model's figures and the plan's own inputs and, optionally, the aggregate-only cohort report; it reads no genome and no run, so no run
writes it: this tool does, beside `build_tier1_panel_budget` (A12). It writes two files into the folder `--out` names, and nothing else.

    python -m tools.release.build_program_view --out DIR [--set KEY=VALUE ...] [--cohort-aggregate PATH]

`--set` takes the keys of the budget analysis (`python -m tools.release.build_tier1_panel_budget --list`). `--cohort-aggregate` is the `cohort_aggregate.json` of `tools/research/cohort_aggregate.py`; a file that is not that
report, or whose small-cell rule is weaker than 5, is refused. An unknown key or a value out of range is refused, and nothing is written.
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from econ.program import program_view as pv  # noqa: E402
from report.program_view import render_program_view  # noqa: E402
from tools.release.build_tier1_panel_budget import parse_overrides  # noqa: E402

HTML_NAME, CSV_NAME = "program_view.html", "program_view.csv"


def write(out: Path, overrides: dict[str, object] | None = None, cohort_aggregate: Path | None = None) -> tuple[Path, Path]:
    """Write the page and the CSV into `out`. Everything is read and checked first, so a refusal writes nothing."""
    v = pv.view(overrides, cohort_aggregate)
    html = render_program_view(overrides, cohort_aggregate)
    out.mkdir(parents=True, exist_ok=True)
    page, table = out / HTML_NAME, out / CSV_NAME
    page.write_text(html, encoding="utf-8")
    table.write_text(pv.csv_text(v), encoding="utf-8")
    return page, table


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--out", type=Path, required=True)
    ap.add_argument("--set", action="append", default=[], metavar="KEY=VALUE")
    ap.add_argument("--cohort-aggregate", type=Path, default=None)
    args = ap.parse_args(argv)
    try:
        page, table = write(args.out, parse_overrides(args.set) or None, args.cohort_aggregate)
    except (ValueError, OSError) as e:                       # BudgetInputError and CohortAggregateError are ValueErrors
        print(f"refused: {e}", file=sys.stderr)
        return 2
    print(f"wrote {page} and {table}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
