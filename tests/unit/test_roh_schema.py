# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Regression: the ROH empty/degenerate result must be schema-consistent with the
full result, or the pipeline log line and build_roh_html crash the whole report.

This locks in the fix for a real crash: a near-empty genome made detect_roh take an
early return that omitted context_tier / n_short / n_medium / n_long, which then
raised KeyError in pipeline.py and renderers.build_roh_html.
"""
from __future__ import annotations

import pandas as pd
import pytest

from risk import roh

_FULL_KEYS = {"runs", "n_runs", "total_roh_mb", "f_roh", "short", "medium", "long",
              "n_short", "n_medium", "n_long", "population_context", "context_tier"}


def test_empty_input_result_has_full_schema():
    r = roh.detect_roh(pd.DataFrame())
    assert set(r.keys()) >= _FULL_KEYS, f"missing: {_FULL_KEYS - set(r.keys())}"
    # the keys the downstream log line and renderer index directly
    assert r["context_tier"] == "unavailable"
    assert r["n_short"] == 0 and r["n_medium"] == 0 and r["n_long"] == 0


def test_no_chrom_column_result_has_full_schema():
    r = roh.detect_roh(pd.DataFrame({"genotype": ["AA", "GG"]}))
    assert set(r.keys()) >= _FULL_KEYS


def test_build_roh_html_survives_empty_result():
    renderers = pytest.importorskip("report.renderers")
    # must not raise, even on the degenerate result
    html = renderers.build_roh_html(roh.detect_roh(pd.DataFrame()))
    assert isinstance(html, str)


def test_build_roh_html_skips_partial_result_without_crashing():
    renderers = pytest.importorskip("report.renderers")
    # A malformed partial dict (missing core stats) must degrade, not crash.
    html = renderers.build_roh_html({"runs": [], "f_roh": 0.0})
    assert html == ""


# ── a refusal must not render as a measurement ───────────────────────────
def test_an_unassessed_roh_scan_does_not_render_a_measured_zero():
    """F_ROH 0.0000 and "not assessed" are different claims.

    `risk/roh.py` refuses a sequence callset outright, then returns
    `f_roh: 0.0, n_runs: 0, ...` because every consumer reads those keys
    and a missing one is a KeyError. The renderer printed them literally,
    so a run where ROH was never computed showed four confident tiles --
    0, 0.0 Mb, 0.0000, 0/0/0 -- above prose saying it had not been
    assessed. A reader scanning tiles reads that as "no consanguinity",
    in the section that feeds reproductive counseling.

    Structural, not string-matched: the refusal is keyed off
    `context_tier == "unavailable"`, which the producer sets.
    """
    import numpy as np
    import pandas as pd

    import report.renderers as R
    from risk.roh import detect_roh

    n = 600
    pos = np.arange(1, n + 1) * 20_000

    def _frame(source, genotype):
        return pd.DataFrame({
            "rsid": [f"r{i}" for i in range(n)], "chrom": ["1"] * n,
            "pos": pos, "genotype": [genotype] * n,
            "alt_dosage": [0] * n, "source": [source] * n,
        }).set_index("rsid")

    seq = detect_roh(_frame("wgs_refblock", None))
    assert seq["context_tier"] == "unavailable"          # non-vacuity
    html = R.build_roh_html(seq)
    assert "Not assessed" in html
    assert "0.0000" not in html, "F_ROH rendered as a measured zero"
    assert "not a measurement of zero" in html
    # the table body makes the same claim in its own words
    assert "No ROH detected at default thresholds" not in html, (
        "empty table attributed to thresholds rather than to the refusal")
    assert "not a statement that no runs exist" in html

    # the array path must still show the real numbers
    arr = R.build_roh_html(detect_roh(_frame("array", "AA")))
    assert "F_ROH coefficient" in arr
    assert "Not assessed" not in arr
