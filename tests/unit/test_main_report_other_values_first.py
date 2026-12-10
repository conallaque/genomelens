# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Decision D-042 on the MAIN report: "Other modeled values" comes before "no headline value" on every run (project, 2026-11-08).

Phase 9 created the block in `report.html` (`report/assemble.py::_step_research_blocks`). Without a qualified headline it goes
before the qualified-economics section, so it leads every statement that no result qualifies; with one (a true zero counts, as
HG003's measured nulls do) it goes right after the canonical-economics slot, so the headline leads. It always renders, with a line
saying so when no research value applies.

The main report is built from synthetic inputs (no qualified headline: an empty genome; a qualified headline: a synthetic CYP2C19
poor metabolizer, whose measured result qualifies), and its canonical slot is then filled from a PUBLIC fixture payload with the
same headline state, exactly as stage 23 fills it: HG003 (qualified true zero) with the headline build, huFE0257 and NA12878 (no
qualified headline) with the other.
"""
from __future__ import annotations

import contextlib
import gzip
import io
import json
import re
from pathlib import Path

import pytest
from _phase9_genomes import sentinel_result

from report.public_export import payload_from_json

FX = Path(__file__).resolve().parents[1] / "fixtures" / "presentation"
BLOCK = 'id="other-modeled-values"'
SLOT = "<!--GENOMELENS:CANONICAL-ECON-SLOT-->"
NO_HEAD = re.compile(r"no result qualifies|no quantity qualifies|no headline value", re.I)


def _payload(name):
    with gzip.open(FX / f"{name}.json.gz") as f:
        return payload_from_json(json.load(f))


@pytest.fixture(scope="module")
def inputs():
    import econ.health_economics as he
    import econ.value_of_information as voi
    person = {"sex": "female", "age": 45.0}
    with contextlib.redirect_stdout(io.StringIO()):
        econ = he.analyze_health_economics({"pgx_summary": {"CYP2C19": {"phenotype": "Poor Metabolizer"}}}, None, person=person)
        r = voi.analyze_value_of_information(econ, None, None, input_type="wgs", n_mc=40, seed=1, person=person)
    return {"headline": (econ, r), "none": ({}, None)}


def _report(econ, voi_result, research):
    from report.assemble import build_html_report
    with contextlib.redirect_stdout(io.StringIO()):
        return build_html_report(tier1_results=[], apoe_genotype=None, ai_results={}, exec_summary=None,
                                 dna_filepath="/synthetic/t.vcf.gz", no_ai=True, model="none", economics_result=econ,
                                 voi_result=voi_result, research_econ_result=research)


def _filled(html, payload):
    """Stage 23's fill of the canonical slot from a payload."""
    from report.pages.economics.summary import render_canonical_economic_summary
    with contextlib.redirect_stdout(io.StringIO()):
        return html.replace(SLOT, render_canonical_economic_summary(payload), 1)


def _qualified_total(econ, voi_result):
    from econ.qualification.qualified_surface import collect
    return collect(economics_result=econ, voi_result=voi_result).total()


@pytest.mark.parametrize("name", ["huFE0257", "NA12878"])
def test_without_a_qualified_headline_the_block_leads_every_no_headline_statement(inputs, name):
    econ, voi_result = inputs["none"]
    assert _qualified_total(econ, voi_result) is None
    p = _payload(name)
    assert ((p.qualified_economics or {}).get("reconciliation") or {}).get("headline_value") is None
    for research in (sentinel_result(), dict(sentinel_result(), rows=[])):
        html = _filled(_report(econ, voi_result, research), p)
        body = html[html.index("</nav>"):]
        at = body.index(BLOCK)
        hits = [m.start() for m in NO_HEAD.finditer(body)]
        assert hits, name                                          # anti-vacuity: the report does say no result qualifies
        assert all(at < h for h in hits), (name, at, hits[:3])
        assert at < body.index('id="economic-categories"')


def test_with_a_qualified_headline_including_a_true_zero_the_headline_leads(inputs):
    econ, voi_result = inputs["headline"]
    assert _qualified_total(econ, voi_result) is not None
    p = _payload("HG003")
    assert ((p.qualified_economics or {}).get("reconciliation") or {}).get("headline_value") == 0.0
    html = _filled(_report(econ, voi_result, sentinel_result()), p)
    body = html[html.index("</nav>"):]
    at = body.index(BLOCK)
    assert body.index("Qualified personal medical value") < at            # section A, the qualified headline
    assert body.index('id="economic-categories"') < at < body.index('id="health-economics"')
    assert not [m.start() for m in NO_HEAD.finditer(body[:at])], "a no-headline statement before the block"


def test_the_block_always_renders_and_says_so_when_nothing_applies(inputs):
    econ, voi_result = inputs["none"]
    empty = dict(sentinel_result(), rows=[])
    html = _report(econ, voi_result, empty)
    from report.pages.economics.research_models import MAIN_EMPTY
    i = html.index(BLOCK)
    assert MAIN_EMPTY in html[i:i + 4000] and "complete model record (economic_analysis.html)" in html[i:i + 6000]
    assert "href='#other-modeled-values'" in html                                   # its table-of-contents link


def test_the_audit_appendix_is_the_last_section_after_methodology(inputs):
    from econ.adapters.facts import facts_from_run
    from econ.adapters.registry import run_all
    from econ.adapters.rows import Budget
    econ, voi_result = inputs["none"]
    html = _report(econ, voi_result, run_all(facts_from_run(), budget=Budget(), log=lambda s: None))
    meth, app, foot = html.index('id="methodology"'), html.index('id="model-audit-appendix"'), html.index('<footer class="ftr">')
    assert meth < app < foot and html.rindex("</div>", 0, foot) > app                  # inside the page body, before its end
    assert "Appendix: model audit (describes GenomeLens's models, not you)" in html.replace("&#x27;", "'")
    assert "href='#model-audit-appendix'" in html
    t = re.sub(r"<[^>]+>", " ", html[app:foot])
    assert "40 of 40" in t and "MODEL AUDIT:" in html[app:foot]          # its dollars are shown, labeled model level (project, 2026-12-02)


def test_a_true_zero_headline_leads_and_nothing_before_the_block_says_no_result_qualifies():
    """hu9B70F8, a PUBLIC genome (its captured modeled-total inputs, tests/fixtures/production_inputs): its qualified total is a true
    zero (measured nulls), so the block goes after the slot, and nothing before it may say that no result qualifies."""
    from core import input_provenance as ip
    from econ.parameters import params
    from econ.totals import modeled_total as MT
    from econ.totals.health_economics import PGX_ECONOMICS
    from econ.voi.value_of_information import _evidence_haircut
    kw = json.loads((FX.parent / "production_inputs" / "hu9B70F8.mt_inputs.json").read_text())
    assert kw.pop("labs_supplied") is False
    kw["labs"] = dict.fromkeys(("total_cholesterol", "hdl", "ldl", "triglycerides", "systolic_bp", "hba1c", "fasting_glucose",
                                "ferritin", "transferrin_sat", "iron", "tibc", "apob", "lp_a", "alt", "fib4"))
    kw["wtp"] = params.value("wtp_per_qaly")
    ip.record(ip.InputProvenance(kind=ip.PUBLIC_BENCHMARK))
    try:
        with contextlib.redirect_stdout(io.StringIO()):
            voi_result = {"modeled_total": MT.build(pgx_table=PGX_ECONOMICS, evidence_haircut=_evidence_haircut, **kw)}
        assert _qualified_total({}, voi_result) == 0.0
        html = _filled(_report({}, voi_result, sentinel_result()), _payload("hu9B70F8"))
    finally:
        ip.record(ip.InputProvenance())
    body = html[html.index("</nav>"):]
    at = body.index(BLOCK)
    assert body.index('id="economic-categories"') < at
    assert not NO_HEAD.search(body[:at]), NO_HEAD.search(body[:at])
