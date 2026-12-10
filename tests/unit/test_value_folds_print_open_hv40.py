# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""HV-06, HV-27, HV-37, HV-38, HV-39, HV-40, HV-51, HV-54, HV-56: folds that hold computed values print open, and the ROH table lists
every run (the project's rule of 2026-11-29: every calculated value is visible). A closed <details> prints only its summary line in the PDF."""
from __future__ import annotations

import re
from pathlib import Path

from report.components.report_layout_css import LAYOUT_CSS

ROOT = Path(__file__).resolve().parents[2]


def _print_rule():
    block = LAYOUT_CSS[LAYOUT_CSS.rindex("@media print{"):]
    return block


def test_the_print_rule_opens_every_value_fold_class():
    rule = _print_rule()
    for cls in ("print-open", "pk-lowtail", "td-fold", "prs-variants", "ph-detail", "pgx-fold", "la-fold"):
        assert re.search(rf"\.{cls}::details-content[^{{]*{{content-visibility:visible;display:block}}", rule) or \
            re.search(rf"\.{cls}::details-content,", rule), cls


def test_each_named_fold_carries_the_class():
    want = {"report/pages/clinical.py": 2, "report/urologic_detection_html.py": 2, "report/pages/roh.py": 1, "report/pages/economics/summary.py": 1,
            "report/pages/economics/pooled.py": 8, "report/pages/read_scans.py": 1, "report/gene_detection_html.py": 1}
    for path, n in want.items():
        src = (ROOT / path).read_text()
        assert src.count("print-open") >= n, path
    assert '<details open class="print-open"><summary>Not in the total, and why</summary>' in (ROOT / "report/pages/economics/summary.py").read_text()


def test_the_roh_table_lists_every_run():
    from report.pages.roh import build_roh_html
    runs = [{"chrom": "1", "start_bp": i * 10_000_000, "end_bp": i * 10_000_000 + 1_000_000 + i * 100_000, "length_mb": 1.0 + i / 10, "n_snps": 100} for i in range(40)]
    html = build_roh_html({"available": True, "runs": runs, "n_runs": 40, "total_roh_mb": sum(r["length_mb"] for r in runs), "f_roh": 0.01,
                           "n_short": 40, "n_medium": 0, "n_long": 0})
    assert "All 40 ROH regions, longest first" in html
    assert "not listed" not in html
