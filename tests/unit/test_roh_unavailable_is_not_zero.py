# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""A refusal to scan for ROH must never reach a reader as a measured zero.

WHAT WAS OBSERVED. A 30x WGS run logged:

    ROH: 0 runs, total 0.0 Mb, F_ROH = 0.0 (unavailable)

Three numbers that were never computed, with the word negating them in
parentheses at the end. The detector had refused the input correctly -- a
variant-only sequence callset does not represent the homozygous-reference
positions a sliding-window scan is made of -- and returned
`context_tier: "unavailable"`. But the refusal path still has to carry
`n_runs`, `total_roh_mb` and `f_roh`, because every consumer indexes them and
a missing key is a KeyError. So a refusal and a real zero are byte-identical
in those three fields.

Both report renderers already gated on this. The pipeline log line did not,
and that is the line a person actually reads. Same policy, one surface short
-- which is why the check now lives in `risk.roh.was_assessed` and every
surface calls it instead of repeating it.

THE SECOND DEFECT, found while testing the first. A frame with too few markers
to open a single window returned `context_tier: "none_detected"` -- a measured
negative produced by measuring nothing. F_ROH divides by the whole autosomal
length, so that denominator is only valid if the autosome was actually
scanned.
"""
from __future__ import annotations

import pathlib

import numpy as np
import pandas as pd
import pytest

from core import assay
from risk import roh
from tools.dev.pipeline_source import run_source

CHIP_N = 6000
SPAN_MB = 60.0


def _chip(hom_span_mb: float | None = None, seed: int = 0) -> pd.DataFrame:
    """Consumer-array marker density over one chromosome."""
    rng = np.random.default_rng(seed)
    pos = np.linspace(1, SPAN_MB * 1e6, CHIP_N).astype(int)
    gt = []
    for p in pos:
        if hom_span_mb and 10e6 <= p <= (10e6 + hom_span_mb * 1e6):
            gt.append("AA")
        else:
            gt.append(rng.choice(["AA", "AG", "GG"], p=[0.25, 0.5, 0.25]))
    return pd.DataFrame({"chrom": ["1"] * CHIP_N, "pos": pos, "genotype": gt})


# ── the detector still works where it is valid ──────────────────────────
def test_a_true_roh_segment_is_detected_at_array_density():
    r = roh.detect_roh(_chip(hom_span_mb=20))
    assert roh.was_assessed(r)
    assert r["n_runs"] == 1
    assert r["total_roh_mb"] == pytest.approx(20.0, abs=0.5)
    assert r["f_roh"] > 0


def test_a_genuine_absence_is_reported_as_a_measured_zero():
    """TRUE_ZERO must remain reportable. The fix must not make every zero
    unavailable -- that would destroy the finding it exists to protect."""
    r = roh.detect_roh(_chip(hom_span_mb=None))
    assert roh.was_assessed(r)
    assert r["n_runs"] == 0
    assert r["f_roh"] == 0.0
    assert r["context_tier"] == "none_detected"


# ── a refusal cannot masquerade as that zero ────────────────────────────
def test_a_sequence_callset_carrying_real_roh_is_refused_not_zeroed():
    """THE CASE THAT MATTERS. The same genotypes that yield a 20 Mb run at
    array density must NOT come back as a biological zero once the frame is
    stamped as a sequence callset. Either the run is recovered or the scan is
    declared unavailable -- never silently absent."""
    df = _chip(hom_span_mb=20)
    df.attrs[assay.ATTR] = assay.WGS
    r = roh.detect_roh(df)
    assert not roh.was_assessed(r)
    assert r["context_tier"] == "unavailable"
    assert r["parameters"]["reason"] == "sequence_input_unsupported"


def test_too_few_markers_to_open_a_window_is_unavailable_not_none_detected():
    r = roh.detect_roh(pd.DataFrame(
        {"chrom": ["1"] * 10, "pos": range(1, 11), "genotype": ["AA"] * 10}))
    assert not roh.was_assessed(r)
    assert r["context_tier"] == "unavailable"
    assert r["parameters"]["reason"] == "insufficient_marker_density"
    assert r["denominator_complete"] is False


# ── every surface agrees, because they share one predicate ──────────────
def test_the_pipeline_log_line_does_not_print_an_unmeasured_zero():
    """Reproduces the reported line and asserts it can no longer occur.

    Structural rather than string-matched: the guard is the producer's own
    state, so this fails if a future edit reverts the log line to printing
    the schema placeholders unconditionally.
    """
    import inspect

    import pipeline
    src = run_source()
    i = src.index("Runs of Homozygosity scan")
    block = src[i:i + 1400]
    assert "was_assessed" in block, (
        "the ROH log line must consult the shared predicate")
    fmt = block.index("F_ROH = {roh_result['f_roh']}")
    assert block.index("was_assessed") < fmt, (
        "the numeric line must sit behind the guard, not before it")


#: Every production module that reads an ROH result. DISCOVERED, NOT LISTED:
#: an earlier version of this test named `report.renderers` and the pipeline,
#: and passed for weeks while `report/narrative.py` printed
#: "ROH burden: F_ROH = 0.0000 (unavailable)" into the prompt handed to the
#: narrative model -- the exact defect the predicate exists to prevent, in the
#: one surface whose output a reader can least audit. Naming surfaces is how
#: a guard goes stale; enumerating them is what makes this a ratchet.
_ROH_CONSUMERS = ("pipeline", "report.narrative", "report.renderers",
                  "risk.reproductive", "econ.voi.value_of_information",
                  "report.roh_context", "econ.pathways.reproductive.roh_relatedness_value")


def _consumer_of(rel):
    """The consumer name a production file is listed under."""
    from report import renderers
    if rel.parts[0] == "pipeline":
        return "pipeline"
    root = pathlib.Path(__file__).resolve().parents[2]
    if rel.as_posix() in {p.relative_to(root).as_posix() for p in renderers.source_files()}:
        return "report.renderers"
    return rel.as_posix()[:-3].replace("/", ".")


def _consumer_source(name):
    """The pipeline package counts as one consumer: a stage may pass an ROH result on to code that checks it. So do
    the modules that were `report/renderers.py`."""
    import importlib
    import inspect
    if name == "pipeline":
        return run_source()
    if name == "report.renderers":
        return importlib.import_module(name).source_text()
    return inspect.getsource(importlib.import_module(name))


def test_every_production_consumer_of_roh_consults_the_predicate():
    import importlib
    import inspect

    unguarded = []
    for name in _ROH_CONSUMERS:
        src = _consumer_source(name)
        if "f_roh" not in src and "roh_result" not in src:
            continue
        if "was_assessed" not in src:
            unguarded.append(name)
    assert not unguarded, (
        f"these read an ROH result without consulting risk.roh.was_assessed, "
        f"so a refusal reaches them as a measured zero: {unguarded}")


def test_no_consumer_reimplements_the_check():
    import importlib
    import inspect

    for name in _ROH_CONSUMERS:
        src = _consumer_source(name)
        assert 'get("context_tier") == "unavailable"' not in src, (
            f"{name} re-implements the check instead of sharing it")


def test_the_consumer_list_is_complete():
    """Anti-staleness: a new production module reading f_roh must be added
    here, or this fails. The list cannot silently fall behind the code."""
    import pathlib
    root = pathlib.Path(__file__).resolve().parents[2]
    found = set()
    for f in root.rglob("*.py"):
        rel = f.relative_to(root)
        parts = rel.parts
        if parts[0] in ("tests", ".claude", "benchmarks", "tools", "validation"):
            continue
        if rel.as_posix() in ("risk/roh.py", "risk/roh_hmm.py"):     # the two producers of the ROH result, not consumers of it
            continue
        txt = f.read_text(errors="ignore")
        if "roh_result" in txt or "f_roh" in txt:
            found.add(_consumer_of(rel))
    assert found <= set(_ROH_CONSUMERS), (
        f"ROH consumers not covered by this guard: {found - set(_ROH_CONSUMERS)}")


def test_an_unavailable_scan_renders_no_numeric_f_roh():
    from report.renderers import build_roh_html
    df = _chip(hom_span_mb=20)
    df.attrs[assay.ATTR] = assay.WGS
    html = build_roh_html(roh.detect_roh(df))
    assert "0.0000" not in html
    assert "not assessed" in html.lower()


def test_a_real_scan_still_renders_its_numbers():
    """Anti-vacuity in the other direction."""
    from report.renderers import build_roh_html
    html = build_roh_html(roh.detect_roh(_chip(hom_span_mb=20)))
    assert html
    assert "0.00" in html or "Mb" in html


# ── downstream consumers refuse an unavailable scan ─────────────────────
def test_the_economic_consumer_refuses_an_unavailable_scan():
    from econ.value_of_information import assess_carrier_panel_prior
    df = _chip(hom_span_mb=20)
    df.attrs[assay.ATTR] = assay.WGS
    out = assess_carrier_panel_prior(roh.detect_roh(df))
    assert out["available"] is False
    assert "tier" not in out and "f_roh" not in out     # no reading is printed for an unassessed scan
    assert out["valuation"]["assessed"] is False         # only the population-expected value (decision D-036)


def test_the_economic_consumer_still_reads_a_real_scan():
    from econ.value_of_information import assess_carrier_panel_prior
    out = assess_carrier_panel_prior(roh.detect_roh(_chip(hom_span_mb=20)))
    assert out["available"] is True, "vacuous: no scan reaches the consumer"


def test_no_roh_pathway_books_money_into_a_total_either_way():
    """Since decision D-036 the ROH finding carries a labeled hypothetical value, on both branches. This pins that the
    money stays inside that valuation and out of every total, so the refusal of an unassessed scan cannot move one."""
    from econ.value_of_information import assess_carrier_panel_prior
    for df in (_chip(hom_span_mb=20), _chip(hom_span_mb=None)):
        out = assess_carrier_panel_prior(roh.detect_roh(df))
        assert out["monetized"] is True and out["valuation"]["in_totals"] is False
        assert not any(k in out for k in ("value", "cost", "qaly", "dollars"))
