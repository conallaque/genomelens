# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The six-page economic report (project, 2026-10-22: "a six-page presentation-ready report, with the complete model record retained
separately"; the reviewer's priorities: reconcile the headline with the strict test, make the counterfactual explicit, add the
sensitivity view, label clinical validity, keep exploratory scenario figures out).

Fixtures: the economic sections of seven PUBLIC research genomes (tests/fixtures/presentation; see test_economic_presentation.py).
The report is presentation only: these tests check what it shows, never that it computes."""
from __future__ import annotations

import gzip
import html
import json
import re
from pathlib import Path

import pytest

from econ import params as ep
from report import economic_opportunity as eo
from report import economic_report as er
from report.public_export import payload_from_json

FX = Path(__file__).resolve().parents[1] / "fixtures" / "presentation"
NAMES = ("hu4AE0F2", "hu9B70F8", "huB74692", "HG003", "huFE0257", "huC8266A", "NA12878")


def _payload(name: str):
    with gzip.open(FX / f"{name}.json.gz") as f:
        return payload_from_json(json.load(f))


def _text(h: str) -> str:
    h = re.sub(r"<style.*?</style>", " ", h, flags=re.S)
    return re.sub(r"\s+", " ", html.unescape(re.sub(r"<[^>]+>", " ", h))).strip()


def _sheets(h: str) -> list:
    return re.findall(r'<section class="sheet".*?</section>', h, re.S)


def _label(sheet: str) -> str:
    m = re.search(r'class="seclabel">([^<]*)<', sheet)
    return m.group(1) if m else ""


@pytest.fixture(scope="module")
def rep():
    return {n: er.render_economic_report(_payload(n), f"{n}.vcf.gz") for n in NAMES}


# ── structure ─────────────────────────────────────────────────────────────────────────────────────────────────────────────────
def test_the_six_sections_in_order(rep):
    for n, h in rep.items():
        labels = [l for l in map(_label, _sheets(h)) if not l.endswith("(continued)")]
        assert labels == list(er.SECTIONS), (n, labels)


def test_six_pages_for_a_typical_genome_and_a_continued_table_only_when_needed(rep):
    assert len(_sheets(rep["hu4AE0F2"])) == 6
    for n, h in rep.items():
        extra = [l for l in map(_label, _sheets(h)) if l.endswith("(continued)")]
        assert all(l.startswith(er.SECTIONS[1]) for l in extra), (n, extra)   # only the findings table may continue
        assert len(_sheets(h)) <= 8, n


def test_every_sheet_states_the_state_of_its_figures_and_its_number(rep):
    for n, h in rep.items():
        sh = _sheets(h)
        for k, s in enumerate(sh, 1):
            assert "State: the figures on this page are model outputs" in _text(s), (n, k)
            assert f"<div>{k} / {len(sh)}</div>" in s, (n, k)


# ── page 1: the calculated value leads, qualified ────────────────────────────────────────────────────────────────────────────────
def test_hu4ae0f2_leads_with_its_primary_value_and_shows_the_others_apart(rep):
    p1 = _sheets(rep["hu4AE0F2"])[0]
    big = re.search(r'<div class="er-big[^"]*">(.*?)</div>', p1, re.S)
    assert big and _text(big.group(1)) == "$40,160"
    t = _text(p1)
    assert "Primary modeled net monetary benefit" in t and "under the standardized age-45 scenario" in t
    assert "Colonoscopy surveillance after identification versus family history-based testing alone" in t   # the counterfactual
    assert re.search(r"Alternative model\s*:.{0,300}\$90,492", t) and re.search(r"Cascade testing \(relatives\)\s*:.{0,160}\$7,205", t)
    assert "Values are not additive" in t and "not recalculated for 45" in t
    assert "Research-genome calls, not clinically confirmed" in t


@pytest.mark.parametrize("total", ["$130,652", "$47,365", "$97,697", "$137,857"])
def test_the_report_never_adds_the_primary_alternative_or_cascade(rep, total):
    assert total not in _text(rep["hu4AE0F2"])


def test_the_strict_test_is_named_as_one_and_reconciled_with_the_headline(rep):
    t = _text(_sheets(rep["hu4AE0F2"])[0])
    assert "Supported calculation at assumed age 45" in t
    assert "Modeled net monetary benefit at assumed age" not in t        # the engine label that read as a second NMB
    assert "stricter test than the modeled value above" in t and "never added" in t
    t = _text(_sheets(rep["huC8266A"])[0])
    assert "The fully sourced calculation: $0" in t and "measured null" in t


def test_page_one_states_the_negatives_and_the_unquantified_even_when_none(rep):
    for n, h in rep.items():
        t = _text(_sheets(h)[0])
        assert re.search(r"\d+ negative", t) and re.search(r"\d+ unquantified", t) and re.search(r"\d+ technically unresolved", t), n


def test_no_headline_is_said_in_words_and_no_number_fills_a_page(rep):
    sh = _sheets(rep["huFE0257"])
    assert "No headline value" in _text(sh[0])
    assert 'class="er-big"' not in sh[0]
    for s in sh[2:4]:                               # the calculation and sensitivity pages: nothing to calculate, nothing invented
        # a population testing average the payload stores is shown in its labeled container, never as this genome's value
        s = re.sub(r'<div[^>]*data-econ-illustrative="method"[^>]*>.*?</div>', " ", s, flags=re.S)
        assert "$" not in _text(s).replace("$100,000", "")


def test_a_negative_is_shown_with_its_sign_never_headlined(rep):
    t = _text(rep["huB74692"])
    assert "-$73,145" in t
    assert 'class="er-big"' not in _sheets(rep["huB74692"])[0]
    g = _text(_sheets(rep["hu9B70F8"])[1])
    assert re.search(r"14 alternative strategies for one decision -\$\d[\d,]* to -\$\d[\d,]*", g)   # grouped, lowest to highest


# ── page 3: the counterfactual and the identity ──────────────────────────────────────────────────────────────────────────────────
def test_the_counterfactual_is_explicit_and_the_identity_reproduces_the_value(rep):
    t = _text(_sheets(rep["hu4AE0F2"])[2])
    assert "Without the genomic finding Family history-based testing alone (the status quo)" in t
    assert "With the genomic finding Colonoscopy surveillance after identification" in t
    # The saved payloads are 2019-dollar runs (the threshold was $100,000): there, 0.50914 x 100,000 - 10,754 = 40,160 and the identity
    # printed. In 2026 dollars (D-038) the page multiplies by the registered threshold, the saved terms no longer reproduce the saved
    # value, and the page says so instead of printing a wrong identity. Regenerating the fixtures from new runs restores the identity.
    assert 0.50914 * 100_000 - 10_754 == pytest.approx(40_160, abs=0.5)
    assert "QALYs gained × $" not in t and "so no identity is printed" in t


def test_the_identity_prints_where_its_terms_reproduce_the_value():
    """The positive case of the check above: under the saved runs' own threshold ($100,000, 2019 dollars) the saved terms reproduce the
    saved value, so the identity prints. The page reads the live registry for both the threshold and the check."""
    from econ.parameters import params as ep
    with ep.overridden({"wtp_per_qaly": 100_000.0}):
        h = er.render_economic_report(_payload("hu4AE0F2"), "hu4AE0F2.vcf.gz")
    t = _text(_sheets(h)[2])
    assert "+0.50914 QALYs gained × $100,000 per QALY − $10,754 incremental cost = $40,160 net monetary benefit" in t


def test_the_identity_is_printed_only_where_its_terms_reproduce_the_value():
    # the value is built from the registry threshold (one price year, 2026), so the identity holds at whatever it is
    wtp = float(ep.value("wtp_per_qaly"))
    ok = {"dq": 0.509138, "dc": 10753.74, "value": round(0.509138 * wtp - 10753.74, 1), "dc_counted": True, "ent": None, "pc": None}
    assert er._identity(ok) == "+0.50914"
    assert er._identity(dict(ok, value=ok["value"] + 1000.0)) is None             # terms that do not reproduce: no identity
    assert er._identity(dict(ok, dc_counted=False)) is None
    assert er._identity(dict(ok, dc=None)) is None


# ── page 4: stored sensitivity only ───────────────────────────────────────────────────────────────────────────────────────────────
def test_the_sensitivity_page_shows_only_stored_quantities(rep):
    t = _text(_sheets(rep["hu4AE0F2"])[3])
    assert "Primary modeled NMB distribution" in t and "$25,045" in t and "$56,294" in t
    assert "not necessarily a confidence interval for real-world effectiveness" in t
    assert "source-printed ranges, triangular, independent; parameter uncertainty only" in t
    assert "Guzauskas 2022" in t and "Bennette 2015" in t and "$90,492" in t                # model choice
    assert "$65,617" in t and "research value at the higher threshold" in t                 # stored at $150,000 per QALY
    assert "carried unchanged to 45; assumed, not recalculated" in t                         # the age transfer, stated
    # where the stored higher-threshold total is not the headline alone, no threshold figure is shown
    t = _text(_sheets(rep["NA12878"])[-3])
    assert "no threshold sensitivity is shown for the headline" in t


# ── pages 5 and 6: clinical validity, provenance, and what stays in the record ──────────────────────────────────────────────────
def test_clinical_validity_and_the_exploratory_scenarios_kept_out(rep):
    h = rep["hu4AE0F2"]
    t5 = _text(_sheets(h)[4])
    assert "Research-genome calls" in t5 and "would need confirmation by a clinical laboratory" in t5
    assert "penetrance: family-based, ascertainment-corrected" in t5
    assert re.search(r"\d+ exploratory assumption scenarios? (?:are|is) kept, labeled, in the complete model record, not in this report", t5)
    for placeholder in ("$3,187", "$1,985", "$9,642"):                  # the record's curated placeholders, contradicted
        assert placeholder not in _text(h)


def test_the_provenance_page_cites_every_shown_value_and_points_to_the_record(rep):
    t = _text(_sheets(rep["hu4AE0F2"])[5])
    assert "PMID 35227606" in t and "PMID 25394171" in t
    assert "The complete model record" in t and "Retained separately, unabridged" in t


def test_a_genome_without_economic_results_has_no_report():
    from report.payload import EconomicsReportPayload, ReportMetadata
    p = EconomicsReportPayload(metadata=ReportMetadata(is_synthetic=True, willingness_to_pay=100_000.0, input_label="x.vcf"))
    assert er.render_economic_report(p) == ""


def test_a_primary_value_without_conditions_still_gets_its_assumptions_page(monkeypatch):
    # The synthetic genome's primary value carries no conditions; "()" + list once dropped the whole report.
    real = eo.opportunity_items

    def no_conditions(p):
        m = real(p)
        if m and m.get("headline"):
            m["headline"] = {**m["headline"], "conditions": ()}
        return m
    monkeypatch.setattr(eo, "opportunity_items", no_conditions)
    h = er.render_economic_report(_payload("hu4AE0F2"), "hu4AE0F2.vcf.gz")
    assert "What the value rests on" in _text(h)
