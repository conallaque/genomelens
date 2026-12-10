#!/usr/bin/env python3
# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Regenerate data/pgx_definitions/extra_genes_allele_definitions.json: CPIC's allele definitions for the drug genes the card does not score from a typed panel
(lane A, 2026-12-04, ledger E-842 onward; the PharmCAT-coverage brief). Same method, source and license as `build_pgx_allele_definitions.py` (CPIC database API, CC0);
only the gene list and the output file differ, so Lane B (2)'s file is never touched.

    python3 -m tools.builders.build_pgx_extra_definitions        # network: api.cpicpgx.org; the GRCh38 FASTA from setup
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

from tools.builders import build_pgx_allele_definitions as base

GENES = ("CYP4F2", "CFTR", "IFNL3")
OUT = Path(__file__).resolve().parents[2] / "data" / "pgx_definitions" / "extra_genes_allele_definitions.json"


def build() -> dict:
    base.GENES = GENES
    out = base.build()
    out["provenance"]["builder"] = "tools/builders/build_pgx_extra_definitions.py"
    return out


if __name__ == "__main__":
    res = build()
    OUT.write_text(json.dumps(res, indent=1, sort_keys=True) + "\n")
    print(f"wrote {OUT}: " + ", ".join(f"{g} {len(v['alleles'])} alleles" for g, v in res["genes"].items()), file=sys.stderr)
