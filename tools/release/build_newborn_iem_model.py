# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Write the newborn-screening model's page and its CSV (D1, 2026-11-28).

Layer: outside the product (developer tooling). The model holds published figures, labeled proxies and named gaps and reads no genome and no run, so no run writes it: this tool does, beside
`build_program_view` (A43). It writes two files into the folder `--out` names, and nothing else.

    python -m tools.release.build_newborn_iem_model --out DIR
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from econ.program import newborn_iem as nm  # noqa: E402
from report.newborn_iem_page import render_newborn_iem_page  # noqa: E402

HTML_NAME, CSV_NAME = "newborn_iem_model.html", "newborn_iem_model.csv"


def write(out: Path) -> tuple[Path, Path]:
    """Write the page and the CSV into `out`. Both are built first, so a failure writes nothing."""
    html, csv = render_newborn_iem_page(), nm.csv_text(nm.run())
    out.mkdir(parents=True, exist_ok=True)
    page, table = out / HTML_NAME, out / CSV_NAME
    page.write_text(html, encoding="utf-8")
    table.write_text(csv, encoding="utf-8")
    return page, table


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--out", type=Path, required=True)
    args = ap.parse_args(argv)
    try:
        page, table = write(args.out)
    except (ValueError, OSError) as e:
        print(f"refused: {e}", file=sys.stderr)
        return 2
    print(f"wrote {page} and {table}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
