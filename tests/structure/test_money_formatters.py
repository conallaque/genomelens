# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""New code formats money with `core.format.money` (or `signed_money`), not a local copy.

Copies drift: `core/format.py` records five formatters that disagreed, one printing `$-216` for `-$216`, and on
2026-11-12 the index audit still found about two dozen local helpers, two of them byte-identical and both printing
`$-216` (fixed 2026-11-14). This ratchet counts the local definitions by name; it may only go down. Replace a copy with
`core.format.money` and lower `RECORD`.
"""
import ast
import subprocess
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
PRODUCT = ("core/", "risk/", "pgx/", "wellness/", "ancestry/", "econ/", "report/", "interpret/", "pipeline/")
NAMES = {"money", "_money", "fmt_money", "_fmt_money", "_usd", "usd", "_usd0", "plain_money"}
HOME = "core/format.py"
#: The engine's own copy (A13, 2026-11-23). The engine must not import `core`, so `econ/methods/display.py` carries `money`, and
#: `tests/unit/test_engine_boundary_a13.py` pins it equal to `core.format.money` over a grid. It is the one sanctioned second home.
ENGINE_COPY = "econ/methods/display.py"
#: Functions that share a formatter's name but format nothing. `currency.usd` restates a dollar amount into the price
#: year and returns a float (decision D-038); counting it would make the ratchet measure a name, not a copy.
NOT_FORMATTERS = {"econ/parameters/currency.py::usd"}
#: 2026-11-15 (Phase 7e): 21 -> 8. Thirteen copies became `core.format.money` or were deleted as unused. The ones left
#: print a deliberately different style: step rounding by uncertainty (`lifecourse.status`), plain-language prose
#: (`output.plain`), a typographic minus and plus (`case_result_html`), source-quoted "N USD" (`economic_charts`), the
#: standard-library payload renderer (`report.formatting`), cents on small per-person VOI values (`voi`), "zero" in words
#: (`read_scans`) and retail prices with cents (`supplement_dashboard`). Then `pooled` too: 9 -> 8.
RECORD = 8


def local_formatters() -> list[str]:
    files = subprocess.run(["git", "ls-files", "-z", "--", "*.py"], cwd=ROOT, capture_output=True,
                           check=True).stdout.decode().split("\0")
    out = []
    for f in files:
        if not f.startswith(PRODUCT) or f in (HOME, ENGINE_COPY):
            continue
        text = (ROOT / f).read_text(encoding="utf-8", errors="ignore")
        if "GENOMELENS-MOVED-MODULE-SHIM" in text[:600]:
            continue
        out += [f"{f}::{n.name}" for n in ast.walk(ast.parse(text))
                if isinstance(n, ast.FunctionDef | ast.AsyncFunctionDef) and n.name in NAMES
                and f"{f}::{n.name}" not in NOT_FORMATTERS]
    return sorted(out)


def test_no_new_local_money_formatter():
    found = local_formatters()
    assert len(found) <= RECORD, f"{len(found)} local money formatters (record {RECORD}); use core.format.money:\n" \
        + "\n".join(found)
