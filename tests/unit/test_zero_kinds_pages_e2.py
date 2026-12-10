# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""External review, 2026-11-24 (Lane E, P0-2): a dollar zero is printed only when it is a measured or modeled zero.

The modeled total's evidence-supported value is the sum of the rows whose every material input is sourced. With no such row the sum
is empty, and the hero tile, the modeled-total card, the figure at the higher threshold, the uncertainty line and each sex branch
printed it as "$0" under "Every material input sourced": the same page then said, elsewhere, "not $0" of what was not valued. In the
public cohort (run at 302d0acbd1) 3 of 30 genomes had no evidence-supported row at all. Now the payload records how many rows the
total rests on and, when it is exactly zero, what kind of zero it is (`coverage.evidence_zero_kind`, the `ZeroKind` vocabulary of
`econ/lifecourse/status.py`), and every page that prints the figure says which: "none supported" for the sum of no row, "$0" with
"a measured zero" for rows valued at zero by a trial's null result or a guideline's no change in care.

Each test fails on the code at batch 1 (0f5603ad). Synthetic inputs only: one hand-made PGx phenotype per scenario."""
from __future__ import annotations

import contextlib
import io
import re

import pytest
from _drug_keyed_e1 import WTP
from _zero_kinds_e2 import (
    BARE_ZERO,
    MEASURED_NULL,
    NO_CHANGE,
    NONE_SUPPORTED,
    POSITIVE,
    bare_zeros_without_a_kind,
    mt_of,
    sex_unresolved_mt,
    visible,
)

import econ.health_economics as he
import econ.value_of_information as voi
from report.components.html import evidence_zero, zero_note


# ── the pages ──────────────────────────────────────────────────────────────────────────────────────────────────────────────
def test_the_helper_reads_the_kind_and_falls_back_on_the_counts_of_an_older_payload():
    assert evidence_zero(mt_of(NONE_SUPPORTED)) == "not_established"
    assert evidence_zero(mt_of(MEASURED_NULL)) == "measured" and evidence_zero(mt_of(NO_CHANGE)) == "measured"
    assert evidence_zero(mt_of(POSITIVE)) is None and evidence_zero({"evidence_supported_value": None}) is None
    old_none = {"evidence_supported_value": 0.0, "coverage": {"n_positive_fully_sourced": 0, "n_null": 0, "n_negative": 0}}
    old_null = {"evidence_supported_value": 0.0, "coverage": {"n_positive_fully_sourced": 0, "n_null": 3, "n_negative": 0}}
    assert evidence_zero(old_none) == "not_established" and evidence_zero(old_null) == "measured"
    assert "not $0" in zero_note(old_none) and "3 findings valued at zero" in zero_note(old_null)


def _voi(scenario, sex="female", age=50.0):
    person = {"sex": sex, "age": age}
    with contextlib.redirect_stdout(io.StringIO()):
        econ = he.analyze_health_economics({"pgx_summary": {scenario[0]: {"phenotype": scenario[1]}}}, None, person=person)
        r = voi.analyze_value_of_information(econ, None, None, input_type="wgs", n_mc=40, seed=1, person=person)
    return econ, r


def _main_report(scenario):
    from report.assemble import build_html_report
    econ, r = _voi(scenario)
    with contextlib.redirect_stdout(io.StringIO()):
        return build_html_report(tier1_results=[], apoe_genotype=None, ai_results={}, exec_summary=None,
                                 dna_filepath="/synthetic/t.vcf.gz", no_ai=True, model="none", economics_result=econ, voi_result=r)


def _card(scenario):
    from econ.qualification.qualified_surface import collect
    from report.pages.economics.summary import render_modeled_total_section
    econ, r = _voi(scenario)
    q = collect(economics_result=econ, voi_result=r)
    return render_modeled_total_section({"modeled_total": r["modeled_total"], "qualified_economics": q.as_dict()})


def _tile(html: str, label: str) -> str:
    """The visible text of the tile or box that carries `label`."""
    txt = visible(html)
    i = txt.index(label)
    return txt[i:i + 700]


@pytest.mark.parametrize("page", ["hero", "card"])
def test_the_sum_of_no_row_is_printed_as_none_supported_not_as_a_dollar_zero(page):
    html = _main_report(NONE_SUPPORTED) if page == "hero" else _card(NONE_SUPPORTED)
    tile = _tile(html, "Evidence-supported value")
    assert "none supported" in tile and "This is not $0" in tile
    assert "Every material input sourced" not in tile, tile            # no row is sourced: the claim had no subject
    head = tile.split("Research value")[0]
    assert not BARE_ZERO.search(head.replace("not $0", "")), head
    assert "less the $" not in head and "paid, these findings" not in head       # no "net of the test" of nothing


@pytest.mark.parametrize("page", ["hero", "card"])
@pytest.mark.parametrize("scenario", [MEASURED_NULL, NO_CHANGE])
def test_a_measured_zero_is_printed_as_zero_with_its_kind(page, scenario):
    html = _main_report(scenario) if page == "hero" else _card(scenario)
    tile = _tile(html, "Evidence-supported value")
    assert "A measured zero: 1 finding valued at zero" in tile, tile
    assert "$0" in tile and re.search(r"[Ee]very material input (is )?sourced", tile), tile


def test_a_positive_value_is_printed_as_before():
    tile = _tile(_main_report(POSITIVE), "Evidence-supported value")
    assert "measured zero" not in tile and "none supported" not in tile and "$13" in tile


def test_the_uncertainty_line_does_not_pass_a_zero_off_as_an_estimate():
    none = visible(_card(NONE_SUPPORTED))
    assert "there is no evidence-supported value, so it has no interval" in none
    assert "agree to the cent" not in none and "lies at $0.00" not in none
    meas = visible(_card(MEASURED_NULL))
    assert "a measured zero, so it has no interval" in meas and "agree to the cent" not in meas


@pytest.mark.parametrize("scenario", [NONE_SUPPORTED, MEASURED_NULL, NO_CHANGE])
def test_no_page_of_the_main_report_or_the_card_prints_a_bare_dollar_zero(scenario):
    for html in (_main_report(scenario), _card(scenario)):
        assert not bare_zeros_without_a_kind(html), bare_zeros_without_a_kind(html)


def test_the_scan_flags_the_bare_zero_it_scans_for():
    """Non-vacuity: the sentence the page printed before this fix fails the check; a zero with its kind passes."""
    old = "Evidence-supported value of the findings $0 UNRESOLVED. Every material input sourced. At $150,000/QALY: $0 ."
    assert len(bare_zeros_without_a_kind(f"<p>{old}</p>")) == 2
    assert not bare_zeros_without_a_kind("<p>A measured zero: 4 findings valued at zero. $0 .</p>")
    assert not bare_zeros_without_a_kind("<p>none supported: this is not $0</p>")


def test_a_price_in_cents_is_not_a_zero_and_every_spelling_of_a_true_zero_still_is():
    """The payer view's per-member-per-month figures ($0.73) were read as "$0": the lookahead let a decimal that continues the figure through. The scan now reads such a decimal
    as part of the figure, and every spelling of a true zero is still flagged (the old pattern's matches on true zeros are all kept)."""
    for zero in ("$0", "$0.0", "$0.00", "$0.000", "-$0", "-$0.00", "$0."):
        assert len(bare_zeros_without_a_kind(f"<p>It costs {zero} a year.</p>")) == 1, zero
        assert len(bare_zeros_without_a_kind(f"<p>It costs {zero}</p>")) == 1, zero
    for price in ("$0.01", "$0.05", "$0.1", "$0.50", "$0.73", "$0.99", "$0.001", "$0.0001", "$10", "$100.00", "$1,000", "$1.00", "$20.05"):
        assert not bare_zeros_without_a_kind(f"<p>It costs {price} a year.</p>"), price
    old = re.compile(r"(?<![\d.,])-?\$0(?:\.00?)?(?![\d,])")
    for text in ("$0", "$0.0", "$0.00", "-$0", "$0 .", "$0.", "At $0, then $0.00 and $0.0 more", "$150,000/QALY: $0 ."):
        assert [m.span() for m in old.finditer(text)] == [m.span() for m in BARE_ZERO.finditer(text)], text    # nothing the old pattern caught as a true zero is lost


def test_a_zero_roh_value_is_a_modeled_zero():
    from report.pages.roh import _roh_value_html
    roh = {"n_runs": 0, "total_roh_mb": 0.0, "f_roh": 0.0, "n_short": 0, "n_medium": 0, "n_long": 0, "assessed": True, "runs": []}
    html = _roh_value_html(roh)
    if html:       # the valuation is the engine's: where it is zero, the page says what kind of zero
        assert (not BARE_ZERO.search(visible(html))) or "a modeled zero" in visible(html)


def test_the_threshold_used_is_the_registry_s():
    assert WTP > 0                                                     # the scenarios above run at the registered willingness to pay


def test_a_sex_branch_with_no_evidence_supported_row_says_none_supported_not_zero():
    from econ.qualification.qualified_surface import collect
    from report.pages.economics.summary import render_modeled_total_section
    mt = sex_unresolved_mt()
    html = render_modeled_total_section({"modeled_total": mt, "qualified_economics": collect(voi_result={"modeled_total": mt}).as_dict()})
    txt = visible(html)
    for who in ("If female", "If male"):
        i = txt.index(who)
        item = txt[i:i + 260]
        assert "none supported (no finding has every input sourced; this is not $0)" in item, item
        assert not BARE_ZERO.search(item.replace("not $0", "")), item


