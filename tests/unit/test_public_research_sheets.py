# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The public demonstration report carries the research rows and the model-audit appendix (project, Phase 9, decision 5).

`economics-public.html` is `report/findings_first.py::render_findings_first(payload, public=True)`. It now ends with the research
section and the audit appendix, rendered by the same renderers as the private reports in their public form: no module or file
names (the public report names no file) and citations only through `public_sources`. The private findings-first sheets are
unchanged, so their page count and numbering stay as they were; a payload without research rows renders as before. Every dollar
figure on the public research sheets is one the private complete model record prints.
"""
from __future__ import annotations

import contextlib
import dataclasses
import gzip
import io
import json
import re
from pathlib import Path

import pytest
from _phase9_genomes import dpyd_mt, pediatric_mt, sentinel_result

from econ.adapters.facts import facts_from_run
from econ.adapters.registry import run_all
from econ.adapters.rows import Budget
from report.findings_first import render_findings_first
from report.payload import model_audit_section, research_models_section
from report.public_export import payload_from_json

FX = Path(__file__).resolve().parents[1] / "fixtures" / "presentation" / "HG003.json.gz"


@pytest.fixture(scope="module")
def payloads():
    mt = pediatric_mt("carrier_ped_ped069")
    mt["decisions"] = list(mt.get("decisions") or ()) + list(dpyd_mt().get("decisions") or ())
    res = run_all(facts_from_run(modeled_total=mt), budget=Budget(), log=lambda s: None)
    res["rows"] = res["rows"] + sentinel_result()["rows"]
    with gzip.open(FX) as f:
        base = payload_from_json(json.load(f))
    return base, dataclasses.replace(base, research_models=research_models_section(res), model_audit=model_audit_section(res))


def _render(p, public):
    with contextlib.redirect_stdout(io.StringIO()):
        return render_findings_first(p, public=public)


def _money(t):
    return set(re.findall(r"-?\$[\d,]+(?:\.\d+)?", t))


def _text(h):
    return re.sub(r"\s+", " ", re.sub(r"<[^>]+>", " ", re.sub(r"<style.*?</style>", " ", h, flags=re.S)))


def test_the_public_report_ends_with_the_research_and_audit_sheets(payloads):
    base, p = payloads
    pub = _render(p, True)
    i, j = pub.index("Research models (not clinically supported)"), pub.index("Appendix: model audit")
    assert pub.rindex("Methods", 0, i) and i < j                                      # after the public methods sheet
    sheets = re.findall(r'<section class="sheet[^"]*"', pub)
    n = len(sheets)
    assert pub.count('<section class="sheet flow"') >= 2 and f"<div>{n} / {n}</div>" in pub   # numbered with the rest
    # the audit's title "Validation ledger" reads "Validation record" in the public form (no engine "ledger" wording, 2026-11-17)
    assert "RESEARCH MODEL, NOT CLINICALLY SUPPORTED:" in pub and "Validation record" in pub
    assert len(re.findall(r'<section class="sheet[^"]*"', _render(base, True))) < n


def test_the_public_sheets_name_no_module_or_file(payloads):
    _, p = payloads
    pub = _render(p, True)
    tail = pub[pub.index("Research models (not clinically supported)"):]
    assert not re.search(r"econ\.(research|audit|lifetime|lifecourse|adapters)\.", tail)
    assert not re.search(r"\b[\w/-]+\.(py|json)\b", _text(tail)), re.findall(r"\b[\w/-]+\.(?:py|json)\b", _text(tail))[:5]
    assert "economics-payload.json" not in pub and "display:none" not in pub
    assert "data-research-key" not in tail and "<b>Driver:</b>" not in tail and "break-even" not in tail


#: what the public release scan refuses in a public page's visible text (the full public run of 2026-11-17 found each of these on
#: the public research and audit sheets of the 50 public genomes): an engine identifier, result key or constant, the engine's
#: "ledger", the personal report's "bloodwork", and the engine's routing wording
_ENGINE_NAMES = {
    "identifier": re.compile(r"(?<![\w/.:=-])[a-z][a-z0-9]*(?:_[a-z0-9]+)+(?![\w/.-])"),
    "result key": re.compile(r"\b(?:benefit|modeled|legacy|pgx|monogenic|reproductive):[a-z0-9_:]+"),
    "constant": re.compile(r"\b[A-Z][A-Z0-9]*(?:_[A-Z0-9]+)+\b"),
    "ledger": re.compile(r"\bledgers?\b", re.I),
    "bloodwork": re.compile(r"blood-?work|blood[- ]tests?", re.I),
    "routing": re.compile(r"does not route"),
}


def _engine_names(text):
    return {k: sorted(set(rx.findall(text)))[:5] for k, rx in _ENGINE_NAMES.items() if rx.search(text)}


def test_the_public_sheets_hold_no_engine_names(payloads):
    import html as _html
    _, p = payloads
    pub = _render(p, True)
    tail = _html.unescape(_text(pub[pub.index("Research models (not clinically supported)"):]))
    assert _engine_names(tail) == {}
    # and no pointer to a page the public form does not carry (2026-11-17)
    assert not any(x in tail for x in ("section B of the economics", "bloodwork page", "lab results page"))
    # the private record keeps the engine's own words; the public form is the one that puts them in reader words
    from report.pages.economics.personal_sheet import render_economic_analysis_html
    with contextlib.redirect_stdout(io.StringIO()):
        record = _html.unescape(_text(render_economic_analysis_html({}, file_label="HG003.vcf.gz", payload=p)))
    assert "ledger" in record.lower()


def test_public_text_puts_engine_names_in_words():
    from report.pages.economics.research_models import public_text
    # a key or identifier in words keeps its acronyms and gene symbols in capitals
    assert (public_text("Basis: benefit benefit:reproductive:cftr_partner_screening; beneficiary prospective_child")
            == "Basis: benefit CFTR partner screening; beneficiary prospective child")
    assert public_text("long_qt, neonatal_diabetes, risk_model, price_year") == "long QT, neonatal diabetes, risk model, price year"
    assert public_text("an UNSOURCED_PROBABILITY, PRICED_DIRECT_CEA") == "an unsourced probability, priced direct CEA"
    # a published analysis's short name is its citation
    assert public_text("abacavir_schackman differs in risk_model") == "Schackman BR et al., AIDS 2008 (PMID 18784465) differs in risk model"
    # a pointer to the private economics report's section B leads to this report's findings pages, which carry the engine's rows;
    # a pointer to the private lab-results page, which the public form lacks, goes
    assert (public_text("A second model of the engine's own clopidogrel decision (its row is in section B of the economics), shown")
            == "A second model of the engine's own clopidogrel decision (its row is on this report's findings pages), shown")
    assert (public_text("its value, is in section B of the economics ('What the findings are worth, by category'); this row")
            == "its value, is on this report's findings pages; this row")
    assert public_text("The engine's own value (section B) lies inside") == "The engine's own value (on this report's findings pages) lies inside"
    assert public_text("reported in the clinical-variants section BCHE") == "reported in the clinical-variants section BCHE"   # a gene
    assert (public_text("no equation: the PREVENT equation is shown on the bloodwork page and is not registered here")
            == "no equation: the PREVENT equation is not registered here")
    assert (public_text("no source publishes it; a verified NOT_FOUND rather than an unexamined gap")
            == "no source publishes it; searched for and not found, rather than left unexamined")
    assert public_text("Pharmacogenomic value ledger: two ledgers. Ledger") == "Pharmacogenomic value record: two records. Record"
    assert public_text("HFE bloodwork ladder") == "HFE lab-test ladder"
    assert public_text("Bloodwork is on the bloodwork page; two blood tests") == "Lab results is on the lab results page; two lab tests"
    # a citation, a link and a figure are left as they are; a project file is named only as one
    assert public_text("PMID 35656996; https://doi.org/10.1000/abc_def") == "PMID 35656996; https://doi.org/10.1000/abc_def"
    assert public_text("read from econ/research/value_ledger.py") == "read from a project file"
    assert public_text("CYP2C19 *2/*2, 1.4% to 42%") == "CYP2C19 *2/*2, 1.4% to 42%"


def test_every_comparison_arm_reads_as_its_citation():
    """Each arm the comparison audit checks is named in the public form by the citation its registry entry holds, PMID
    included, never by the engine's short name (a new arm without a registry entry would print in words and fail here)."""
    from econ.audit import comparator_admissibility as ca
    from econ.parameters.external_cea import EXTERNAL_CEAS
    from report.pages.economics.research_models import public_text
    for arm in ca.CHECKS:
        label = public_text(arm)
        assert arm in EXTERNAL_CEAS and f"(PMID {EXTERNAL_CEAS[arm].pmid})" in label and "_" not in label, (arm, label)


def test_the_private_record_keeps_what_the_public_form_withholds(payloads):
    from report.pages.economics.personal_sheet import render_economic_analysis_html
    _, p = payloads
    with contextlib.redirect_stdout(io.StringIO()):
        record = render_economic_analysis_html({}, file_label="HG003.vcf.gz", payload=p)
    assert "data-research-key" in record and "<b>Driver:</b>" in record and "Basis:" in record


def test_the_disclosure_scan_finds_nothing_new_on_the_public_research_sheets(payloads):
    from tools.audit import partner_disclosure_scan as scan
    base, p = payloads
    before = {(f.kind, f.token) for f in scan.scan_trade_secrets(_render(base, True))}
    after = {(f.kind, f.token) for f in scan.scan_trade_secrets(_render(p, True))}
    assert after <= before, sorted(after - before)


def test_the_private_findings_first_sheets_are_unchanged(payloads):
    base, p = payloads
    assert _render(p, False) == _render(base, False)
    assert "Research models (not clinically supported)" not in _render(base, True)


def test_every_public_research_dollar_is_one_the_private_record_prints(payloads):
    from report.pages.economics.personal_sheet import render_economic_analysis_html
    _, p = payloads
    pub = _text(_render(p, True))
    pub = pub[pub.index("Research models (not clinically supported)"):]
    with contextlib.redirect_stdout(io.StringIO()):
        record = _text(render_economic_analysis_html({}, file_label="HG003.vcf.gz", payload=p))
    assert _money(pub) and _money(pub) <= _money(record), _money(pub) - _money(record)
