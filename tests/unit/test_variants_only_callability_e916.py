# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The callability sections name a locus with no record in a qualifying variants-only whole-genome VCF as "not in file", most likely reference (ledger E-916, 2026-12-06). SYNTHETIC.

Arrays, exomes, panels, excerpts and gVCFs keep "Not covered". The same file-level check (`core/variants_only.py`) decides the PGx estimate, so the page and the card cannot disagree.
"""
from __future__ import annotations

import pytest

from core import assay, panel_callability, variants_only
from report.pages import qc as Q

pysam = pytest.importorskip("pysam")
HEAD = "Not in file: variants-only VCF, likely reference (not confirmed)"


def _summary(likely: bool) -> dict:
    p = {"panel": "PGx", "requested": 10, "called": 4, "callable_pct": 40.0, "explicit": 4, "block_resolved": 0, "sequencing_gaps": 6, "not_in_file": 6 if likely else 0, "our_gaps": 0, "unsupported_class": 0}
    return {"panels": [p], "total_requested": 10, "total_called": 4, "answered_pct": 40.0, "source_type": "wgs", "likely_reference": likely}


def _full(qc: dict, avg: float) -> dict:
    import collections
    return collections.defaultdict(int, {**qc, "grade": "Good", "grade_class": "qc-grade-good", "grade_note": "", "callability_pct": 100.0, "total_snps": 10, "no_call_count": 0, "autosomal_count": 10, "x_count": 0,
            "y_count": 0, "mt_count": 0, "inferred_sex": "unknown", "file_format": "vcf", "average_domain_callability": avg, "callable_genome": None, "unplaced": []})


def test_a_qualifying_file_gets_the_not_in_file_column_and_the_gvcf_sentence():
    html = Q._panel_callability_html(_summary(True))
    assert HEAD in html and "a gVCF would confirm them" in html and "<th>Not covered</th>" not in html
    assert "<td>6</td><td>0</td>" in html          # the six loci sit under the new column


def test_any_other_input_keeps_not_covered():
    html = Q._panel_callability_html(_summary(False))
    assert "<th>Not covered</th>" in html and HEAD not in html and "gVCF" not in html


def test_the_per_domain_chips_are_neutral_not_red_and_say_how_many_are_not_in_file():
    qc = {"domain_coverage": {"Warfarin": {"called": 1, "total": 3, "pct": 33.3, "not_in_file": 2,
                                           "variants": [{"rsid": "rs1", "gene": "A", "called": True, "basis": "rsid"},
                                                        {"rsid": "rs2", "gene": "B", "called": False, "basis": "not_in_file"},
                                                        {"rsid": "rs3", "gene": "C", "called": False, "basis": "not_in_file"}]}},
          "panel_callability": _summary(True)}
    html = Q.build_qc_html(_full(qc, 33.3))
    assert html.count("qc-var-nif") >= 3 and "2 not in file" in html and "qc-var-off" not in html.split("Per-Domain")[1].split("</table>")[0]


def test_an_unrecorded_domain_variant_stays_red_without_the_variants_only_finding():
    qc = {"domain_coverage": {"D": {"called": 0, "total": 1, "pct": 0.0, "variants": [{"rsid": "rs2", "gene": "B", "called": False, "basis": "absent"}]}}, "panel_callability": _summary(False)}
    html = Q.build_qc_html(_full(qc, 0.0))
    assert 'class="qc-var-off"' in html and "qc-var-nif" not in html


def test_the_summary_moves_the_gaps_to_not_in_file_only_when_told_to():
    import pandas as pd
    df = pd.DataFrame({"genotype": []}, index=pd.Index([], name="rsid"))
    assay.stamp(df, assay.WGS)
    yes, no = panel_callability.summarize(df, likely_reference=True), panel_callability.summarize(df)
    assert yes["likely_reference"] and not no["likely_reference"]
    assert all(p["not_in_file"] == p["sequencing_gaps"] for p in yes["panels"]) and all(p["not_in_file"] == 0 for p in no["panels"])
    assert sum(p["not_in_file"] for p in yes["panels"]) > 0


def test_the_file_check_is_shared_with_the_pgx_estimate(tmp_path):
    from tests.unit.test_pgx_reference_estimate_e912 import _frame, _reader
    reader = _reader(tmp_path)
    assert variants_only.blocker(reader, _frame()) is None
    assert "not stamped" in variants_only.blocker(reader, _frame(assay.UNKNOWN, ""))
    assert "not whole-genome" in variants_only.blocker(reader, _frame(assay.WGS, "declared WES (--assay-scope)"))
    assert "reference blocks" in variants_only.blocker(_reader(tmp_path, block=True), _frame())


def test_the_qc_card_asks_the_same_question_of_the_file(tmp_path):
    from core import qc
    from tests.unit.test_pgx_reference_estimate_e912 import _frame, _reader
    path = _reader(tmp_path).path
    assert qc._likely_reference(_frame(), path) is True
    assert qc._likely_reference(_frame(assay.ARRAY, "declared ARRAY (--assay-scope)"), path) is False
    assert qc._likely_reference(_frame(), _reader(tmp_path, block=True).path) is False
    assert qc._likely_reference(_frame(), "") is False
