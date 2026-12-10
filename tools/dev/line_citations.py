# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Line citations in product code (`file.py:123`) that no longer point at anything.

Layer: outside the product (developer tooling). A citation is stale when it names `pipeline.py`, `analyze.py` or
`renderers.py` (that code moved to `pipeline/stages/`, `core/` and `report/pages/` in the restructure, and the files
left behind are facades), or when no file with that name has that many lines (most of these cite an old `econ/` path
that is now a few-line alias). Name the function instead of the line: functions survive moves, line numbers do not.

The citations that were stale when this check was added are recorded in `validation/stale_citations.json`; the
record may only shrink. `tests/structure/test_line_citations.py` fails on a new stale citation and on a record that
lists one already fixed.

    python -m tools.dev.line_citations            list the stale citations
    python -m tools.dev.line_citations --check    exit 1 if they differ from the record
    python -m tools.dev.line_citations --write    rewrite the record (only after fixing some)
"""
from __future__ import annotations

import argparse
import json
import re
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from tools.dev.code_metrics import PRODUCT_DIRS, tracked_python  # noqa: E402

RECORD = ROOT / "validation" / "stale_citations.json"
CITATION = re.compile(r"(?<![\w/.])((?:\w+/)*\w+\.py):(\d+)")
MOVED = {"pipeline.py", "analyze.py", "renderers.py"}


def stale() -> list[list[str]]:
    """[citing file, citation] for each stale citation, sorted; a citation repeated in one file is listed once."""
    paths = tracked_python()
    by_name: dict[str, list[str]] = {}
    for p in paths:
        by_name.setdefault(Path(p).name, []).append(p)
    lengths: dict[str, int] = {}

    def length(p: str) -> int:
        if p not in lengths:
            lengths[p] = len((ROOT / p).read_text(encoding="utf-8", errors="ignore").splitlines())
        return lengths[p]

    out = set()
    for p in paths:
        if p.split("/", 1)[0] not in PRODUCT_DIRS:
            continue
        for m in CITATION.finditer((ROOT / p).read_text(encoding="utf-8", errors="ignore")):
            cited, line = m.group(1), int(m.group(2))
            if Path(cited).name in MOVED:
                out.add((p, m.group(0)))
                continue
            candidates = [cited] if "/" in cited and cited in paths else \
                ([] if "/" in cited else by_name.get(cited, []))
            if not candidates or all(length(c) < line for c in candidates):
                out.add((p, m.group(0)))
    return [list(x) for x in sorted(out)]


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--check", action="store_true")
    ap.add_argument("--write", action="store_true")
    args = ap.parse_args(argv)
    current = stale()
    if args.write:
        RECORD.write_text(json.dumps({"_what_this_is": "Stale line citations in product code when "
                                      "`tools/dev/line_citations.py` was added; may only shrink.",
                                      "stale": current}, indent=1) + "\n", encoding="utf-8")
        print(f"recorded {len(current)} stale citations in {RECORD.relative_to(ROOT)}")
        return 0
    if args.check:
        recorded = {tuple(x) for x in json.loads(RECORD.read_text(encoding="utf-8"))["stale"]}
        now = {tuple(x) for x in current}
        new, fixed = sorted(now - recorded), sorted(recorded - now)
        for f, c in new:
            print(f"new stale citation: {f}: {c} (name the function instead)")
        for f, c in fixed:
            print(f"fixed, still recorded: {f}: {c} (run `python -m tools.dev.line_citations --write`)")
        return 1 if new or fixed else 0
    for f, c in current:
        print(f"{f}: {c}")
    print(f"{len(current)} stale citations")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
