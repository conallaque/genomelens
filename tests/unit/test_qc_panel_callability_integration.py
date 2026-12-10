# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Panel callability reaches the report, and never merges with the QC grade.

THE BUG. A 30x run printed "QC: Excellent, callability 100%" on the same page
as "not tested on this chip". Both numbers were about the FILE -- rows found
over rows found -- while the thing a reader cares about, how much of what
GenomeLens asked could be answered, was never computed. `core/panel_coverage.py`
was written to fix that and had no production caller at all.
"""
from __future__ import annotations

import pandas as pd
import pytest

from core import assay, panel_callability as PC
from core.panel_coverage import Resolution
from core.rsid_coordinates import lookup
from report.renderers import _panel_callability_html

ALL_LOCI = sorted({r for loci in PC._panels().values() for r in loci})


def _frame(kind: str, drop: tuple[str, ...] = ()) -> pd.DataFrame:
    rows = []
    for rs in ALL_LOCI:
        if rs in drop:
            continue
        c = lookup(rs)
        if c is None:
            continue
        if kind == assay.WGS:
            rows.append({"rsid": rs, "chrom": c.chrom, "pos": c.pos,
                         "genotype": None, "alt_dosage": 0,
                         "source": "wgs_refblock", "depth": 30})
        else:
            if not c.ref or len(c.ref) != 1:
                continue
            rows.append({"rsid": rs, "chrom": c.chrom, "pos": c.pos,
                         "genotype": c.ref.upper() * 2, "alt_dosage": 0,
                         "source": "array", "depth": 30})
    return assay.stamp(pd.DataFrame(rows).set_index("rsid"), kind)


def test_the_library_now_has_a_production_caller() -> None:
    """`panel_coverage` existed with zero callers. This is the bridge."""
    summary = PC.summarize(_frame(assay.WGS))
    assert summary["panels"], "no panels measured"
    assert summary["total_requested"] > 200


def test_qc_reports_panel_callability_separately_from_the_file_grade() -> None:
    from core.qc import run_qc

    qc = run_qc(_frame(assay.WGS), filepath="")
    assert "panel_callability" in qc
    assert qc["panel_callability"]["panels"]
    # The two numbers must remain distinct fields, never merged. The file
    # grade lives at qc["callability_pct"]; how much GenomeLens could answer
    # lives under panel_callability, and neither may overwrite the other.
    assert "callability_pct" in qc
    assert isinstance(qc["panel_callability"]["answered_pct"], float)
    assert qc["panel_callability"]["answered_pct"] is not qc["callability_pct"]
    dropped = PC.summarize(_frame(assay.WGS, drop=tuple(ALL_LOCI[:40])))
    assert dropped["answered_pct"] < qc["panel_callability"]["answered_pct"], (
        "panel callability did not move when loci were removed, so it is "
        "echoing the file grade rather than measuring the panels"
    )


def test_the_denominator_is_the_requested_panel_not_the_rows_found() -> None:
    """THE ARITHMETIC MISTAKE. Dropping loci from the file must lower the
    percentage, not leave it at 100% because the survivors all resolved."""
    full = PC.summarize(_frame(assay.WGS))
    dropped = tuple(ALL_LOCI[:40])
    partial = PC.summarize(_frame(assay.WGS, drop=dropped))
    assert full["total_requested"] == partial["total_requested"], (
        "the denominator moved with the file contents"
    )
    assert partial["total_called"] < full["total_called"]
    assert partial["answered_pct"] < full["answered_pct"]


def test_a_sequencing_gap_is_not_reported_as_a_tool_gap() -> None:
    """Loci absent from the callset are the input's gap; loci with no
    validated coordinate are ours. Conflating them blames the wrong party."""
    dropped = tuple(ALL_LOCI[:40])
    summary = PC.summarize(_frame(assay.WGS, drop=dropped))
    assert sum(p["sequencing_gaps"] for p in summary["panels"]) >= 30
    total_our = sum(p["our_gaps"] for p in summary["panels"])
    assert total_our < 30, "dropped loci were misfiled as GenomeLens gaps"


def test_array_and_wgs_answer_the_same_panels() -> None:
    w = PC.summarize(_frame(assay.WGS))
    a = PC.summarize(_frame(assay.ARRAY))
    assert w["answered_pct"] == a["answered_pct"]
    assert sum(p["block_resolved"] for p in w["panels"]) > 200
    assert sum(p["explicit"] for p in a["panels"]) > 200
    assert sum(p["block_resolved"] for p in a["panels"]) == 0


def test_the_rendered_block_never_blames_a_chip_on_a_whole_genome() -> None:
    html = _panel_callability_html(PC.summarize(_frame(assay.WGS)))
    assert html, "nothing rendered"
    low = html.lower()
    for phrase in ("chip gap", "not tested on this chip", "not on your chip"):
        assert phrase not in low
    assert "not of your sequencing" in low


def test_the_rendered_block_keeps_chip_wording_for_an_array() -> None:
    html = _panel_callability_html(PC.summarize(_frame(assay.ARRAY))).lower()
    assert "not of your chip" in html


def test_an_empty_summary_renders_nothing_rather_than_a_false_zero() -> None:
    assert _panel_callability_html(None) == ""
    assert _panel_callability_html({"panels": []}) == ""


def test_an_unorientable_block_is_our_gap_not_a_coverage_gap() -> None:
    """A hom-reference block we cannot orient was sequenced. Reporting it as
    "not covered" blames the genome for a missing coordinate table."""
    frame = assay.stamp(pd.DataFrame([{
        "rsid": "rs_NO_SUCH_COORDINATE", "chrom": "1", "pos": 1,
        "genotype": None, "alt_dosage": 0, "source": "wgs_refblock",
        "depth": 30}]).set_index("rsid"), assay.WGS)
    outcome = PC._resolve_one(frame, "rs_NO_SUCH_COORDINATE")
    assert outcome.resolution is Resolution.NO_COORDINATE
    assert not outcome.resolution.is_sequencing_gap
