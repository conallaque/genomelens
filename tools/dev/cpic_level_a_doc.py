# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Write `docs/CPIC_LEVEL_A_COVERAGE.md` from the CPIC level A list and the engine's registries (lane B, B17; moved out of the product module 2026-11-25).

Layer: outside the product (developer tooling). The document's text is `econ.pathways.pgx.cpic_level_a.markdown()`. The writer lives here and not in that module because a production
module that writes a file is a raw writer outside the artifact emission policy (`tests/unit/test_artifact_emission_boundary.py` finds it), and a developer tool is not production.

    python -m tools.dev.cpic_level_a_doc            rewrite the document
    python -m tools.dev.cpic_level_a_doc --check    exit 1 if it is stale
"""
from __future__ import annotations

import argparse
from pathlib import Path

from econ.pathways.pgx import cpic_level_a

ROOT = Path(__file__).resolve().parents[2]
DOC = ROOT / "docs" / "CPIC_LEVEL_A_COVERAGE.md"


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--check", action="store_true", help="exit 1 if the document is stale; write nothing")
    ap.add_argument("--out", default=str(DOC), help="the file to check or write (default: the committed document)")
    args = ap.parse_args(argv)
    text = cpic_level_a.markdown()
    out = Path(args.out)
    if args.check:
        fresh = out.exists() and out.read_text(encoding="utf-8") == text
        print("fresh" if fresh else "stale")
        return 0 if fresh else 1
    out.write_text(text, encoding="utf-8")
    print(f"wrote {out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
