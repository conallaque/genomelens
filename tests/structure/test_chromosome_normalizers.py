# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""New code normalizes chromosome names with `core.variant_norm.bare_chrom`, not a local copy.

The copies behaved four different ways, and one of the differences was a real defect: a copy that turned `chrM` into
`M` while the ClinVar table is keyed `MT` matched none of its 189 mitochondrial rows. On 2026-11-14 seven copies
became `bare_chrom`; the ones left have a different contract (uppercasing, or keeping the `chr` prefix). This ratchet
counts the local definitions by name and may only go down.
"""
import ast
import subprocess
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
PRODUCT = ("core/", "risk/", "pgx/", "wellness/", "ancestry/", "econ/", "report/", "interpret/", "pipeline/")
NAMES = {"_norm_chrom", "_bare", "_norm_chrom_name", "norm_chrom", "_normalize_chrom", "normalize_chrom"}
RECORD = 3


def local_normalizers() -> list[str]:
    files = subprocess.run(["git", "ls-files", "-z", "--", "*.py"], cwd=ROOT, capture_output=True,
                           check=True).stdout.decode().split("\0")
    out = []
    for f in files:
        if not f.startswith(PRODUCT):
            continue
        text = (ROOT / f).read_text(encoding="utf-8", errors="ignore")
        if "GENOMELENS-MOVED-MODULE-SHIM" in text[:600]:
            continue
        out += [f"{f}::{n.name}" for n in ast.walk(ast.parse(text))
                if isinstance(n, ast.FunctionDef | ast.AsyncFunctionDef) and n.name in NAMES]
    return sorted(out)


def test_no_new_local_chromosome_normalizer():
    found = local_normalizers()
    assert len(found) <= RECORD, (f"{len(found)} local chromosome normalizers (record {RECORD}); use "
                                  "core.variant_norm.bare_chrom:\n" + "\n".join(found))
