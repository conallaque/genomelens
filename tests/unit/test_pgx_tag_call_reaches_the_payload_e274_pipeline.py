# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""E-274 on the smoke's own path: analyze.py, end to end, on a synthetic genome carrying the UGT1A1 *80 tag.

The seam test beside this one (`test_pgx_tag_call_reaches_the_payload_e274.py`) drives the pipeline's projection and the
economics entry points directly. This one runs the whole pipeline the way `tools/dev/golden.py` does -- `analyze.py` on
the synthetic genome `data/test_genome.txt`, local model off -- with one row added, so nothing between the parser and
the written payload can drop the row unseen. It is slow (one full run), so the tier tool places it in the full suite.

The synthetic genome is a 23andMe-format GRCh37 file that does not type rs887829. The added row uses that file's own
build: GRCh37 chr2:234668570, which is the repository's GRCh38 233759924 (`data/clinvar_named_variants.tsv`) moved by
the same 908,646 bp as the neighboring rs4148323. PGx resolves the locus by rsID from the explicit genotype, so the
position does not decide the call -- and the first assertion checks the call itself, so an ignored row fails loudly.
No real person's data is read: the input is the synthetic fixture plus one line.
"""
from __future__ import annotations

import json
import subprocess
import sys
from pathlib import Path

import pytest

from econ.totals.modeled_total import EXCL_UGT1A1_TAG_ONLY

ROOT = Path(__file__).resolve().parents[2]
GENOME = ROOT / "data" / "test_genome.txt"
TAG_ROW = "rs887829\t2\t234668570\tCT\n"


@pytest.fixture(scope="module")
def run(tmp_path_factory):
    out = tmp_path_factory.mktemp("e274_pipeline")
    genome = out / "synthetic_with_ugt1a1_tag.txt"
    text = GENOME.read_text()
    # The fixture does not end in a newline, so the first version of this test glued the row onto its last line
    # ("...AArs887829\t2...") and analyze.py exited 1 on the malformed record.
    genome.write_text(text + ("" if text.endswith("\n") else "\n") + TAG_ROW)
    cmd = [sys.executable, "analyze.py", str(genome), "--no-ai", "--output", str(out / "report.html")]
    with open(out / "console.log", "w") as log:
        done = subprocess.run(cmd, cwd=ROOT, stdout=log, stderr=subprocess.STDOUT)
    assert done.returncode == 0, f"the synthetic run failed (exit {done.returncode}); see {out / 'console.log'}"
    return out


def test_the_tag_is_called_and_its_estimate_crosses_the_projection(run):
    ugt = json.loads((run / "tier1_results.json").read_text())["pgx_summary"]["UGT1A1"]
    assert ugt.get("phenotype_code") == "IND", f"the added row did not produce the tag-only call: {ugt}"
    assert ugt.get("estimated_phenotype_code") == "IM", ugt


def test_the_payload_states_why_ugt1a1_is_not_priced(run):
    payload = json.loads((run / "economics-payload.json").read_text())
    excluded = (payload.get("modeled_total") or {}).get("excluded") or []
    reasons = [e.get("reason") for e in excluded if "UGT1A1" in str(e.get("genes") or e.get("gene") or e.get("label"))]
    assert reasons and set(reasons) == {EXCL_UGT1A1_TAG_ONLY}, (
        f"the written payload does not say why UGT1A1 is not priced: {reasons}")
