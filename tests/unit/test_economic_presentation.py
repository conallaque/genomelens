# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The economic reporting presentation (brief 2026-10-22, "Economic Reporting Presentation Fix").

The reports lead with the eligible primary modeled estimate, clearly qualified, instead of with "$0", "None supported" or "Not
available"; every other estimate is shown in its own evidence class and never added; the supported calculation at the assumed age keeps its
own labeled box; unknown, unquantified and unresolved are never $0. `qualified_economics.results` is authoritative: a zero is a true
zero only when its ledger row says so, and a valued row without an aggregation role is listed but never headlined.

The fixtures are the economic sections of seven PUBLIC research genomes from the v1.11 cohort (PGP-HMS, GIAB / Platinum), cut to the
keys the economic pages read (tools: presentation_fix/minimize.py, outside the repo; each cut renders the lead byte-identically to the
full payload). Presentation only: nothing here recomputes a figure.
"""
from __future__ import annotations

import gzip
import html
import json
import re
from pathlib import Path

import pytest

from report import economic_opportunity as eo
from report.findings_first import render_economic_lead, render_findings_first
from report.public_export import payload_from_json

FX = Path(__file__).resolve().parents[1] / "fixtures" / "presentation"


def _payload(name: str):
    with gzip.open(FX / f"{name}.json.gz") as f:
        return payload_from_json(json.load(f))


def _text(h: str) -> str:
    h = re.sub(r"<style.*?</style>", " ", h, flags=re.S)
    return re.sub(r"\s+", " ", html.unescape(re.sub(r"<[^>]+>", " ", h))).strip()


def _sheets(h: str) -> list:
    return re.findall(r'<section class="sheet[^"]*".*?</section>', h, re.S)


def _sheet(h: str, label: str) -> str:
    for s in _sheets(h):
        if f'class="seclabel">{label}<' in s:
            return s
    raise AssertionError(f"no sheet {label!r}")


def _labels(h: str) -> list:
    """The section label of each sheet after the cover, a continuation sheet folded into the sheet it continues."""
    return [m.group(1) for s in _sheets(h) for m in [re.search(r'class="seclabel">([^<]*)<', s)]
            if m and not m.group(1).endswith("(continued)")]


def _table_rows(h: str) -> list:
    """(class cell text, NMB cell text, limitation text, finding text) for every row of the lead table."""
    out = []
    for s in _sheets(h):
        if "All economically relevant findings" not in s:
            continue
        for tr in re.findall(r"<tr[^>]*>(.*?)</tr>", s, re.S):
            td = re.findall(r"<td[^>]*>(.*?)</td>", tr, re.S)
            if len(td) == 5:
                out.append((_text(td[3]), _text(td[2]), _text(td[4]), _text(td[0])))
    return out


@pytest.fixture(scope="module")
def ff():
    """name -> (private findings-first, public findings-first, economic analysis opening)"""
    out = {}
    for n in ("hu4AE0F2", "hu9B70F8", "huB74692", "HG003", "huFE0257", "huC8266A", "NA12878"):
        p = _payload(n)
        out[n] = (render_findings_first(p), render_findings_first(p, public=True), eo.render_economic_opportunity(p, n))
    return out


# --- structure: page 1 overview, page 2 the table of every finding, page 3 the methodology, then the detail sheets -------------

def test_the_economic_results_lead_the_report(ff):
    h = ff["hu4AE0F2"][0]
    assert 'class="seclabel"' not in _sheets(h)[0], "the cover comes first"
    labels = _labels(h)              # the sheets after the cover
    assert labels[:3] == ["Economic impact overview", "All economically relevant findings", "Economic methodology"]
    assert all(not x.startswith(("Economic impact", "All economically", "Economic methodology")) for x in labels[3:])


def test_the_glance_page_is_replaced_not_duplicated(ff):
    h = ff["hu4AE0F2"][0]
    assert h.count('class="seclabel">Economic impact overview<') == 1
    assert "All economically relevant findings" in h


def test_the_public_report_carries_the_same_lead(ff):
    labels = _labels(ff["hu4AE0F2"][1])
    assert labels[:3] == ["Economic impact overview", "All economically relevant findings", "Economic methodology"]


# --- 1. positive primary modeled value with limited evidence (hu4AE0F2) -----------------------------------------------------

def test_hu4ae0f2_headlines_the_40160_primary_modeled_value(ff):
    ov = _sheet(ff["hu4AE0F2"][0], "Economic impact overview")
    big = re.search(r'<div class="gl-big">(.*?)</div>', ov, re.S)
    assert big and _text(big.group(1)) == "$40,160"
    t = _text(ov)
    assert "PRIMARY MODELED net monetary benefit under the standardized age-45 scenario" in t
    assert "Model evidence Limited" in t
    assert t.index("$40,160") < t.index("Supported calculation at the assumed age")


def test_hu4ae0f2_alternative_and_cascade_are_separate_and_labelled(ff):
    t = _text(_sheet(ff["hu4AE0F2"][0], "Economic impact overview"))
    assert re.search(r"Alternative modeled scenario .{0,40}\$90,492 .{0,200}Not included in the primary value", t)
    assert re.search(r"Family / cascade-testing value .{0,60}\$7,205 .{0,200}not additive to the individual value", t)
    rows = {r[1]: r[0] for r in _table_rows(ff["hu4AE0F2"][0])}
    assert rows["$40,160"].startswith("PRIMARY MODELED")
    assert rows["$90,492"].startswith("ALTERNATIVE MODELED")
    assert rows["$7,205"].startswith("FAMILY / CASCADE-TESTING VALUE")


@pytest.mark.parametrize("total", ["$130,652", "$47,365", "$97,697", "$137,857"])
def test_no_surface_adds_primary_alternative_or_cascade(ff, total):
    # 40,160.10 + 90,492.25 / + 7,204.56 / 90,492.25 + 7,204.56 / all three: never printed anywhere
    for h in ff["hu4AE0F2"]:
        assert total not in _text(h)


def test_the_economic_analysis_opens_with_the_same_primary_value(ff):
    t = _text(ff["hu4AE0F2"][2])
    assert t.index("$40,160") < t.index("$90,492") < t.index("All economically relevant findings")


# --- 2. zero evidence-supported value beside a positive assumption-driven value (huC8266A) ----------------------------------

def test_a_supported_zero_is_stated_beside_the_modeled_value_not_instead_of_it(ff):
    ov = _sheet(ff["huC8266A"][0], "Economic impact overview")
    big = re.search(r'<div class="gl-big">(.*?)</div>', ov, re.S)
    assert big and _text(big.group(1)) == "$1,290"
    strict = re.search(r'<div class="gl-strict".*?</div>', ov, re.S)
    assert strict, "the supported calculation at the assumed age has its own box"
    st = _text(strict.group(0))
    assert "$0" in st and "measured null" in st and "not a total of the values above" in st
    assert _text(ov).index("$1,290") < _text(ov).index("Supported calculation at the assumed age")


# --- 3 and 10. no supported estimate; no eligible monetized finding (huFE0257) ------------------------------------------------

def test_no_supported_estimate_is_said_in_words_never_as_a_zero_headline(ff):
    ov = _sheet(ff["huFE0257"][0], "Economic impact overview")
    t = _text(ov)
    assert "No headline value in this genome" in t
    assert 'class="gl-big"' not in ov
    assert "None supported" in t and "not a measured zero" in t
    assert not re.search(r"\$0(?![\d,.])", t)


def test_unknown_unquantified_and_unresolved_are_never_zero_dollars(ff):
    for n in ff:
        for cls, nmb, _, _ in _table_rows(ff[n][0]):
            if cls.startswith(("UNQUANTIFIED", "TECHNICALLY UNRESOLVED", "TESTING-STRATEGY")):
                assert not re.fullmatch(r"-?\$0(\.0+)?", nmb), (n, cls, nmb)


# --- 4. a genuine evidence-supported zero, and a modeled zero that is not one --------------------------------------------------

def test_a_true_zero_is_shown_as_zero_with_its_class(ff):
    rows = _table_rows(ff["huC8266A"][0])
    assert any(nmb == "$0" and cls.startswith("TRUE ZERO") for cls, nmb, _, _ in rows)


def test_a_zero_resting_on_assumptions_is_not_called_a_true_zero(ff):
    # hu9B70F8 BRCA2 (man), pancreatic surveillance vs no screening: $0, ledger state UNRESOLVED, assumption-driven
    rows = [r for r in _table_rows(ff["hu9B70F8"][0]) if r[3].startswith("BRCA2 carrier identified (man)") and r[1] == "$0"]
    assert rows
    for cls, _, why, _ in rows:
        assert not cls.startswith("TRUE ZERO")
        assert "modeled zero" in why and "not a measured null" in why


def test_the_ledger_decides_what_a_zero_is():
    assert eo._zero_cls({"economic_state": "TRUE_ZERO"}, eo.PRIMARY) == eo.TRUE_ZERO
    assert eo._zero_cls({"economic_state": "UNRESOLVED", "qualification": "evidence_qualified"}, eo.PRIMARY) == eo.TRUE_ZERO
    assert eo._zero_cls({"economic_state": "UNRESOLVED", "qualification": "assumption_driven"}, eo.PRIMARY) == eo.PRIMARY
    assert eo._zero_cls(None, eo.STANDARDIZED) == eo.STANDARDIZED


# --- 5. negative modeled NMB ----------------------------------------------------------------------------------------------------

def test_a_negative_value_is_shown_with_its_sign_and_never_headlined(ff):
    ov = _sheet(ff["huB74692"][0], "Economic impact overview")
    assert "-$73,145" in _text(ov)
    assert 'class="gl-big"' not in ov
    assert any(nmb == "-$73,145" for _, nmb, _, _ in _table_rows(ff["huB74692"][0]))


def test_negative_alternatives_stay_in_the_table(ff):
    neg = [nmb for _, nmb, _, _ in _table_rows(ff["hu9B70F8"][0]) if nmb.startswith("-$")]
    assert neg, "the negative PSA strategies are listed, not dropped"


# --- 6 and 7. alternative and family / cascade values (also hu4AE0F2 above) -----------------------------------------------------

def test_a_cascade_value_names_its_beneficiary(ff):
    t = _text(_sheet(ff["hu9B70F8"][0], "Economic impact overview"))
    assert re.search(r"Family / cascade-testing value .{0,60}\$3,434 .{0,240}Different beneficiary \(relatives\)", t)


# --- 8. technically unresolved genomic interpretation, and a valued row without an aggregation role (HG003) ---------------------

def test_an_unresolved_call_is_listed_without_a_figure(ff):
    rows = [r for r in _table_rows(ff["HG003"][0]) if r[0].startswith("TECHNICALLY UNRESOLVED")]
    assert rows and all("$" not in nmb for _, nmb, _, _ in rows)


def test_a_row_without_an_aggregation_role_is_listed_never_headlined(ff):
    rows = [r for r in _table_rows(ff["HG003"][0]) if eo.ROLE_ABSENT_NOTE in r[0]]
    assert rows
    for _, _, why, _ in rows:
        assert not why.startswith("Counted") and "not headlined" in why
        assert "included in the modeled value with further limitations" in why    # the engine's total does include it
    ov = _sheet(ff["HG003"][0], "Economic impact overview")
    assert 'class="gl-big"' not in ov
    assert "their role in a total is not recorded" in _text(ov)


# --- 9. standardized assumed age without an observed age (NA12878) --------------------------------------------------------------

def test_an_assumed_age_value_is_a_standardized_scenario_not_the_donors_value(ff):
    t = _text(_sheet(ff["NA12878"][0], "Economic impact overview"))
    assert "under the standardized age-45 scenario" in t
    assert "Assumed age 45" in t
    assert "Donor applicability Not established with available context" in t
    m = _text(_sheet(ff["NA12878"][0], "Economic methodology"))
    assert "standardized age-45 scenario, a standardized calculation" in m and "not a clinical prediction" in m


def test_model_evidence_and_donor_applicability_are_separate_dimensions(ff):
    for n in ("hu4AE0F2", "huC8266A", "NA12878"):
        ov = _sheet(ff[n][0], "Economic impact overview")
        assert ov.count('class="gl-dim"') >= 2 or ("Model evidence" in _text(ov) and "Donor applicability" in _text(ov))


# --- the evidence hierarchy, and what public reports never carry ---------------------------------------------------------------

def test_the_hierarchy_names_every_class_of_the_brief():
    names = " | ".join(k for k, _ in eo.HIERARCHY).lower()
    for c in ("evidence-supported", "primary modeled", "alternative modeled", "conditional", "family / cascade",
              "population / testing strategy", "hypothetical", "true zero", "unquantified", "technically unresolved",
              "not applicable"):
        assert c in names, c


def test_a_public_report_names_no_engine_module(ff):
    for n in ff:
        assert not re.search(r"\((?:[a-z_]+/)+[a-z_]+(?:\.py)?\)", _text(ff[n][1])), n


def test_a_genome_without_economic_results_has_no_lead():
    from report.payload import EconomicsReportPayload, ReportMetadata
    p = EconomicsReportPayload(metadata=ReportMetadata(is_synthetic=True, willingness_to_pay=100_000.0, input_label="x.vcf"))
    assert render_economic_lead(p) == ""
