# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The research rows pass the parity and purity gates (`tools/audit/econ_parity`) on every surface that shows them.

Real research rows (a synthetic RPE65 child and a synthetic DPYD intermediate metabolizer, run through the production engine) and
the sentinel rows are rendered in the main report's block (a report.html artifact: dollars scanned everywhere, ratios inside
economic scopes) and in the research section of the complete model record (a whole-scope artifact: everything scanned). No figure
is UNMATCHED and nothing is UNSCOPED: every dollar, percentage and ratio sits in a research container with its badge. The six-page
report's detail-sheet purity still holds with the research payload, and the section's figure trace and wording lint are clean.
"""
from __future__ import annotations

import pytest
from _phase9_genomes import dpyd_mt, pediatric_mt, sentinel_result

from econ.adapters.facts import facts_from_run
from econ.adapters.registry import run_all
from econ.adapters.rows import Budget
from tools.audit import econ_parity as ep


@pytest.fixture(scope="module")
def result():
    mt = pediatric_mt("carrier_ped_ped069")
    mt["decisions"] = list(mt.get("decisions") or ()) + list(dpyd_mt().get("decisions") or ())
    res = run_all(facts_from_run(modeled_total=mt), budget=Budget(), log=lambda s: None)
    extra = sentinel_result()
    res["rows"] = res["rows"] + extra["rows"]
    assert {r["adapter"] for r in res["rows"]} >= {"pediatric", "lifetime.dpyd_composed_mortality", "sentinel"}
    return res


def _audit(name, html, whole):
    art = ep._Artifact(name, html, whole_scope=whole)
    return ep._audit_artifact(art, {}, {}, detail=False, ratio_scan=True)


def test_the_main_report_block_has_no_unmatched_or_unscoped_figure(result):
    from report.pages.economics.research_models import render_other_modeled_values_main
    html = f"<html><body>{render_other_modeled_values_main(result)}</body></html>"
    got = _audit("report.html", html, whole=False)
    bad = [r for r in got["rows"] if r["kind"] == "UNMATCHED"]
    assert not bad and not got["failures"], (bad[:3], got["failures"][:3])
    assert sum(1 for r in got["rows"] if r["kind"] == "ILLUSTRATIVE") >= 4            # the figures were scanned


def test_the_research_section_passes_a_whole_scope_scan(result):
    from report.pages.economics.research_models import render_research_models_section
    from report.payload import research_models_section
    html = f"<html><body>{render_research_models_section(research_models_section(result))}</body></html>"
    got = _audit("economic_analysis.html", html, whole=True)
    bad = [r for r in got["rows"] if r["kind"] == "UNMATCHED"]
    assert not bad and not got["failures"], (bad[:3], got["failures"][:3])
    assert any(r["ratio"] and r["kind"] == "ILLUSTRATIVE" for r in got["rows"])        # the percentages and ratios too


def test_every_figure_the_section_prints_is_a_rows_figure_and_its_own_words_pass_the_lint(result):
    from report.pages.economics.research_models import (
        render_research_models_section,
        section_problems,
    )
    from report.payload import research_models_section
    rm = research_models_section(result)
    html = render_research_models_section(rm)
    rows = [r for k in ("rows", "not_applicable", "not_computed", "model_notes") for r in rm[k]]
    assert section_problems(html, rows) == []
    assert section_problems(html + "<p>This proves it will save $5.</p>", rows)        # the gate does fire


def test_the_six_page_report_stays_pure_with_the_research_payload(result):
    import contextlib
    import dataclasses
    import gzip
    import io
    import json
    from pathlib import Path

    from report import economic_report as er
    from report.payload import model_audit_section, payload_to_json, research_models_section
    from report.public_export import payload_from_json
    fx = Path(__file__).resolve().parents[1] / "fixtures" / "presentation" / "NA12878.json.gz"
    with gzip.open(fx) as f:
        base = payload_from_json(json.load(f))
    p = dataclasses.replace(base, research_models=research_models_section(result), model_audit=model_audit_section(result))
    with contextlib.redirect_stdout(io.StringIO()):
        html, before = er.render_economic_report(p, "NA12878.vcf.gz"), er.render_economic_report(base, "NA12878.vcf.gz")
    pur, was = ep.purity(json.loads(payload_to_json(p)), html), ep.purity(json.loads(payload_to_json(base)), before)
    # the fixture payload is partial (no threshold in its metadata), so the sheets' purity is compared with and without research: research may
    # only ADD payload numbers (the model audit now carries the willingness to pay as a figure, which the partial fixture lacked), never a
    # figure the payload lacks
    assert {f["value"] for f in pur["not_in_payload"]} <= {f["value"] for f in was["not_in_payload"]}
    assert pur["figures"] == was["figures"]
    assert pur["pages"] == pur["pages_stating_state"] == was["pages"]
    assert "research-model result" in html and "987,654" not in html
