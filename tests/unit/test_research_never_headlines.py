# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""A research value never reaches a headline, a total or a surface that may not show it (project, Phase 9).

A sentinel research row ($987,654 in 2026 dollars, marked for the main report) is put on the PUBLIC presentation fixtures' payloads
and every surface is rendered. It may appear only inside a research container (`data-econ-illustrative="research"`, with the
research badge) on the surfaces that show research rows (the main report's block, the complete model record and the public
demonstration report), never inside an element with `role="headline"`, and nowhere on the six-page report, the audience
editions, the economic page or the private findings-first sheets. Building the payload with the research result changes no byte of
the qualified economics, the modeled total or the projected values. A row the engine never headlines is never first, and an
alternative re-pricing or a population figure never reaches the main report.
"""
from __future__ import annotations

import contextlib
import dataclasses
import gzip
import io
import json
from html.parser import HTMLParser
from pathlib import Path

import pytest
from _phase9_genomes import sentinel_result

from report.payload import model_audit_section, research_models_section
from report.public_export import payload_from_json

FX = Path(__file__).resolve().parents[1] / "fixtures" / "presentation"
NAMES = ("HG003", "huFE0257", "NA12878")
SENTINEL_TEXT = "987,654"


class _Where(HTMLParser):
    """Each text chunk holding the sentinel, with whether a research container and a headline role enclose it."""

    def __init__(self):
        super().__init__(convert_charrefs=True)
        self.stack: list[dict] = []
        self.hits: list[tuple[bool, bool]] = []

    def handle_starttag(self, tag, attrs):
        if tag not in ("br", "meta", "img", "hr", "input", "link"):
            self.stack.append(dict(attrs))

    def handle_endtag(self, tag):
        if self.stack and tag not in ("br", "meta", "img", "hr", "input", "link"):
            self.stack.pop()

    def handle_data(self, data):
        if SENTINEL_TEXT in data:
            self.hits.append((any(a.get("data-econ-illustrative") == "research" for a in self.stack),
                              any(a.get("role") == "headline" or a.get("data-econ-role") == "headline" for a in self.stack)))


def _hits(html: str) -> list[tuple[bool, bool]]:
    w = _Where()
    w.feed(html)
    return w.hits


def _payload(name):
    with gzip.open(FX / f"{name}.json.gz") as f:
        p = payload_from_json(json.load(f))
    r = sentinel_result()
    return dataclasses.replace(p, research_models=research_models_section(r), model_audit=model_audit_section(r))


def _surfaces(p, name):
    from report import economic_editions as ED
    from report import economic_opportunity as eo
    from report import economic_report as er
    from report.findings_first import render_findings_first
    from report.pages.economics.personal_sheet import render_economic_analysis_html
    from report.pages.economics.research_models import render_other_modeled_values_main
    label = f"{name}.vcf.gz"
    with contextlib.redirect_stdout(io.StringIO()):
        return {
            "main report block": (render_other_modeled_values_main(sentinel_result()), True),
            "complete model record": (render_economic_analysis_html({}, file_label=label, payload=p), True),
            "public demonstration report": (render_findings_first(p, public=True), True),
            "private findings-first": (render_findings_first(p), False),
            "six-page report": (er.render_economic_report(p, label), False),
            "payer brief": (ED.render_payer_brief(p, label), False),
            "HEOR dossier": (ED.render_heor_dossier(p, label), False),
            "genomics summary": (ED.render_genomics_summary(p, label), False),
            "economic page": (eo.render_economic_opportunity(p), False),
        }


@pytest.mark.parametrize("name", NAMES)
def test_the_sentinel_appears_only_in_research_containers_and_never_as_a_headline(name):
    p = _payload(name)
    for surface, (html, shows) in _surfaces(p, name).items():
        hits = _hits(html)
        if shows:
            assert hits, (surface, name)                                          # anti-vacuity
            assert all(inside and not head for inside, head in hits), (surface, name, hits)
        else:
            assert not hits, (surface, name)


def test_the_payload_totals_are_unchanged_by_the_research_result():
    from report.payload import build_report_payload, payload_to_json
    from tools.econ_reference_scenario import build
    b = build()
    kw = dict(substitution_econ=b["substitution_econ"], reproductive_econ=b["reproductive_econ"],
              reproductive_risk_costs=b["reproductive_risk_costs"], metadata={"is_synthetic": True, "generated_at": "x"})
    with contextlib.redirect_stdout(io.StringIO()):
        a = json.loads(payload_to_json(build_report_payload(b["economics_result"], b["voi_result"], b["personal_econ"], {}, **kw)))
        r = json.loads(payload_to_json(build_report_payload(b["economics_result"], b["voi_result"], b["personal_econ"], {},
                                                            research_econ=sentinel_result(), **kw)))
    for key in ("qualified_economics", "modeled_total", "projected_values", "findings", "reference_case", "personal_view"):
        assert json.dumps(a[key], sort_keys=True) == json.dumps(r[key], sort_keys=True), key
    assert r["research_models"]["in_any_total"] is False and a["research_models"] == {}
    assert not {"timings", "elapsed_seconds", "budget_seconds", "audits"} & set(r["research_models"])


def test_a_never_headlined_row_is_never_first_and_an_alternative_or_population_row_is_shown_labeled_not_as_the_main_value():
    """The adapters' policy (`main_rows`) still says which rows may stand as the person's value; the main report shows every row (E-27, owner
    2026-12-02), the alternative and population ones under their own caption, in no total."""
    from report.pages.economics.research_models import main_rows, render_other_modeled_values_main
    res = sentinel_result()
    res["rows"] = list(reversed(res["rows"]))                                    # the never-headlined row arrives first
    rows = main_rows(res)
    assert [r["model_key"] for r in rows] == ["research:sentinel", "research:refused"]
    forced = dict(res, rows=[dict(r, main_report=True) for r in res["rows"]])     # even when marked for it
    for given in (res, forced):
        html = render_other_modeled_values_main(given)
        assert "Alternative re-pricing" in html and "Per person tested" in html
        assert html.index("Sentinel research value") < html.index("Never-headlined sentinel")
        assert html.count("RESEARCH MODEL, NOT CLINICALLY SUPPORTED:") >= len(res["rows"]) and "None is added to any total" in html
        assert "listed in the complete model record" not in html.split("</h2>")[1].split("do not apply")[0]       # no research result is sent to the side file
