# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""R-09 / L10: the run log's reproductive-arm line reports the componentized scenarios when they exist, and the legacy figure only when they do not."""
from pipeline.stages.separate_arms import _legacy_arm_line


def test_the_log_line_reports_the_componentized_range_when_there_is_one():
    econ = {"total_nmb": 0.0, "n_valued": 0, "scenario_range": {"low": 1200.0, "high": 98000.0, "genes": ["CFTR", "HBB"]}}
    line = _legacy_arm_line(econ, "EUR", 2)
    assert "componentized scenarios $1,200 to $98,000 across 2 of 2 carrier genes" in line and "superseded" in line
    assert "legacy single-figure path, not componentized" not in line


def test_the_legacy_line_stays_for_a_genome_with_no_componentized_scenario():
    line = _legacy_arm_line({"total_nmb": 500.0, "n_valued": 1}, "EUR", 2)
    assert "$500 across 1 priced of 2 carrier genes" in line and "legacy single-figure path, not componentized" in line
