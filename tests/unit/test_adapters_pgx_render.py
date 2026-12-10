# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The pharmacogenomic research rows (Phase 9, batch B1) on the surfaces that show them, from synthetic inputs only.

The rows of a synthetic CYP2C19 intermediate metabolizer (with the engine's own clopidogrel decisions) and of a synthetic DPYD
intermediate metabolizer are rendered in the complete model record's research section and in the main report's block. Every figure
the section prints is a row's figure and its own words pass the claim lint; the parity audit finds no unmatched or unscoped figure;
the public form names no module or file and the disclosure scan finds nothing; no B1 row reaches the main report's block.
"""
from __future__ import annotations

import pytest
from _phase9_genomes import dpyd_mt
from test_adapters_pgx import _golden_like, _rich

from econ.adapters.facts import facts_from_run
from econ.adapters.registry import run_all
from econ.adapters.rows import Budget
from tools.audit import econ_parity as ep


def _result(*facts):
    out = None
    for f in facts:
        res = run_all(f, budget=Budget(), log=lambda s: None)
        if out is None:
            out = res
        else:
            for k in ("rows", "not_applicable", "not_computed", "model_notes"):
                out[k] = out[k] + [r for r in res[k] if str(r["adapter"]).startswith("pgx.")]
    return out


@pytest.fixture(scope="module")
def result():
    res = _result(_golden_like(), _rich(), facts_from_run(modeled_total=dpyd_mt()))
    assert sum(1 for r in res["rows"] if str(r["adapter"]).startswith("pgx.")) >= 10
    return res


def test_every_figure_the_section_prints_is_a_rows_figure_and_its_words_pass_the_lint(result):
    from report.pages.economics.research_models import (
        render_research_models_section,
        section_problems,
    )
    from report.payload import research_models_section
    rm = research_models_section(result)
    html = render_research_models_section(rm)
    rows = [r for k in ("rows", "not_applicable", "not_computed", "model_notes") for r in rm[k]]
    assert section_problems(html, rows) == []
    assert "POPULATION TESTING STRATEGY:" in html and "POPULATION AVERAGE:" in html and "License NOT VERIFIED" in html


def test_the_research_section_and_the_main_block_pass_the_parity_audit(result):
    from report.pages.economics.research_models import (
        render_other_modeled_values_main,
        render_research_models_section,
    )
    from report.payload import research_models_section
    for name, html, whole in (
            ("economic_analysis.html", render_research_models_section(research_models_section(result)), True),
            ("report.html", render_other_modeled_values_main(result), False)):
        got = ep._audit_artifact(ep._Artifact(name, f"<html><body>{html}</body></html>", whole_scope=whole), {}, {}, detail=False,
                                 ratio_scan=True)
        bad = [r for r in got["rows"] if r["kind"] in ("UNMATCHED", "UNSCOPED")]
        assert not bad and not got["failures"], (name, bad[:3], got["failures"][:3])


def test_the_main_block_shows_every_pgx_research_row_labeled_and_in_no_total(result):
    """E-27 (project, 2026-12-02: nothing hidden): the main block used to leave the pharmacogenomic research rows to the complete model record. It
    shows them, each under the research badge, beside its reason, in no total."""
    from report.pages.economics.research_models import render_other_modeled_values_main
    html = render_other_modeled_values_main(result)
    keys = [r for r in (result.get("rows") or ()) if str(r.get("model_key") or "").startswith("pgx:")]
    assert keys and 'data-research-key="pgx:' in html
    assert html.count("RESEARCH MODEL, NOT CLINICALLY SUPPORTED:") >= len(keys) and "None is added to any total" in html


def test_the_public_form_names_no_module_or_file_and_discloses_nothing(result):
    import re

    from report.pages.economics.research_models import render_research_models_section
    from report.payload import research_models_section
    from tools.audit import partner_disclosure_scan as scan
    pub = render_research_models_section(research_models_section(result), public=True)
    text = re.sub(r"<[^>]+>", " ", re.sub(r"<style.*?</style>", " ", pub, flags=re.S))
    assert not re.search(r"econ\.(research|audit|lifetime|lifecourse|adapters)\.", pub)
    assert not re.search(r"\b[\w/-]+\.(py|json)\b", text) and "break-even" not in pub and "data-research-key" not in pub
    assert scan.scan_trade_secrets(pub) == []
