# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Final audit (2026-10-21): a multi-sample VCF is analyzed through a one-sample copy, and the report, the QC hash and the payload
must still name the file the person supplied, not the temporary copy."""
from __future__ import annotations

import hashlib
import json
import pathlib
import subprocess
import sys


def test_the_report_names_the_original_file_and_hashes_it(tmp_path):
    root = pathlib.Path(__file__).resolve().parents[2]
    vcf = tmp_path / "two_callers.vcf"
    vcf.write_text("\n".join([
        "##fileformat=VCFv4.2", "##contig=<ID=chr1,length=248956422,assembly=GRCh38>",
        "##contig=<ID=chr6,length=170805979,assembly=GRCh38>",
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tcallerA\tcallerB",
        "chr6\t100\t.\tA\tG\t50\tPASS\t.\tGT\t0/1\t1/1"]) + "\n")
    out = tmp_path / "out"
    r = subprocess.run([sys.executable, str(root / "analyze.py"), str(vcf), "--sample", "callerA", "--no-ai",
                        "--output", str(out / "report.html")], capture_output=True, text=True, timeout=900, cwd=str(root))
    assert r.returncode == 0, r.stdout[-800:] + r.stderr[-800:]
    want = hashlib.sha256(vcf.read_bytes()).hexdigest()
    t1 = json.loads((out / "tier1_results.json").read_text())
    assert t1["file_hash"] == want[:16]                                     # the person's file, not the one-sample copy
    payload = json.loads((out / "economics-payload.json").read_text())
    assert payload["metadata"]["input_label"] == "two_callers.vcf"
    html = (out / "report.html").read_text()
    assert "two_callers.vcf" in html and "single_sample.vcf" not in html
