# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""No gene ships without having been compared with ClinVar's own names, and none drifts from that comparison afterwards.

`data/gene_detection/validation.json` records, per gene, how this module's c. names, p. names and consequences compare with ClinVar's for every
record in the vendored snapshot (risk/gene_detection/validate.py, run by tools/build_gene_detection_data.py). These tests recompute it and require
the same answer, so a change to the annotator, the transcript model or the snapshot that moves a single record must be re-recorded on purpose.
The bars below are the minimum for a gene to ship at all.
"""
import json

import pytest

from risk.gene_detection.clinvar_snapshot import DATA_DIR
from risk.gene_detection.validate import compare_gene, rates

PINNED = json.loads((DATA_DIR / "validation.json").read_text())["genes"]
SHIPPED = sorted(json.loads((DATA_DIR / "transcripts.json").read_text())["genes"])

#: the least a gene may agree with ClinVar and still be shipped
#: single-base c. names are the ones that carry a named-variant reading and must agree completely; indel c. names differ where ClinVar writes a repeat count
#: (`c.809-58TG[24]`) or places a repeat deletion at its 5' end, so that bar is lower for a gene with few indels and 0.90 from 300 indels up
BARS = {"snv_c": 0.995, "snv_p": 0.94, "indel_c": 0.75, "cons": 0.98}
BIG_INDEL_SET = (300, 0.90)


def test_every_shipped_gene_has_a_recorded_validation():
    assert SHIPPED == sorted(PINNED), "a gene was added or removed without re-running the validation (tools/build_gene_detection_data.py)"


@pytest.mark.parametrize("gene", SHIPPED)
def test_the_recorded_validation_is_what_the_code_produces_now(gene):
    now = compare_gene(gene)
    assert now == PINNED[gene], f"{gene}: the comparison with ClinVar changed; if that is intended, re-record data/gene_detection/validation.json"


@pytest.mark.parametrize("gene", SHIPPED)
def test_a_shipped_gene_clears_the_minimum_bars_and_has_no_reference_mismatch(gene):
    m = PINNED[gene]
    r = rates(m)
    for k, bar in BARS.items():
        assert r[k] >= bar, f"{gene}: {k} agreement is {r[k]:.4f}, below the bar of {bar}"
    if m["indel_n"] >= BIG_INDEL_SET[0]:
        assert r["indel_c"] >= BIG_INDEL_SET[1], f"{gene}: indel c. agreement is {r['indel_c']:.4f} over {m['indel_n']} indels"
    assert m["ref_mismatch"] == 0, f"{gene}: ClinVar records whose reference base is not in the vendored GRCh38 sequence"
    assert m["snv_n"] > 0 and m["cons_n"] > 0, f"{gene}: nothing was compared"
