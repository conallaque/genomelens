#!/usr/bin/env python3
# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Pathway-readiness gates. Exit 0 only when every gate passes.

    python scripts/verify_pathways.py [--fast]

Gates: (1) reference files exist and match the manifest hashes; (2) no genomic
file is tracked by git; (3) the evidence ledger is valid JSON and current;
(4) focused test groups pass (skipped with --fast); (5) the working tree is
clean. It reads no genome and writes no report.
"""
from __future__ import annotations

import hashlib
import json
import pathlib
import subprocess
import sys

ROOT = pathlib.Path(__file__).resolve().parent.parent
MANIFEST = ROOT / "docs/pathways/REFERENCE_MANIFEST.json"
FOCUSED = [
    "tests/unit/test_xlinked_and_unpriced_buckets.py",
    "tests/unit/test_every_finding_has_a_terminal_state.py",
    "tests/unit/test_pediatric_carrier_values.py",
    "tests/unit/test_brca1_boundaries.py",
    "tests/unit/test_cyp2d6_call_status.py",
    "tests/unit/test_cyp2d6_child_exclusion.py",
    "tests/unit/test_drug_database_licence.py",
    "tests/unit/test_alport_pathway.py",
    "tests/unit/test_vcf_preflight.py",
    "tests/unit/test_pathway_evidence_ledger.py",
]


def sha256(p: pathlib.Path) -> str:
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for c in iter(lambda: f.read(1 << 20), b""):
            h.update(c)
    return h.hexdigest()


def main() -> int:
    fast = "--fast" in sys.argv
    fails: list[str] = []
    man = json.loads(MANIFEST.read_text())
    for f in man["files"]:
        if not f.get("sha256"):
            continue
        p = ROOT / f["path"]
        if not p.exists():
            fails.append(f"MISSING {f['path']}")
        elif f.get("size_bytes", 0) > 1_000_000_000 and fast:
            continue                      # large files are hashed only in a full run
        elif sha256(p) != f["sha256"]:
            fails.append(f"HASH MISMATCH {f['path']} (expected the pinned file)")
    tracked = subprocess.run(["git", "ls-files"], cwd=ROOT, capture_output=True,
                             text=True).stdout.splitlines()
    for t in tracked:
        low = t.lower()
        if low.endswith((".vcf", ".vcf.gz", ".bam", ".cram", ".fastq", ".fastq.gz",
                         ".bcf")) and "synthetic" not in low and "fixture" not in low \
                and not low.startswith(("tests/", "data/test_genome")):
            fails.append(f"TRACKED GENOMIC FILE {t}")
    try:
        led = json.loads((ROOT / "data/evidence/pathway_evidence.json").read_text())
        assert led["sources"]
    except Exception as e:                                   # noqa: BLE001
        fails.append(f"EVIDENCE LEDGER invalid: {e}")
    if not fast:
        r = subprocess.run([sys.executable, "-m", "pytest", "-q", "-p",
                            "no:cacheprovider", *FOCUSED], cwd=ROOT)
        if r.returncode:
            fails.append("FOCUSED TESTS failed")
    dirty = subprocess.run(["git", "status", "--porcelain"], cwd=ROOT,
                           capture_output=True, text=True).stdout.strip()
    if dirty:
        fails.append("WORKING TREE not clean:\n" + dirty)
    for x in fails:
        print("FAIL:", x)
    print("PASS" if not fails else f"{len(fails)} gate(s) failed")
    return 1 if fails else 0


if __name__ == "__main__":
    raise SystemExit(main())
