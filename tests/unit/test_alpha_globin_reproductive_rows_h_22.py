# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""G3 H-22 / D-A-112, the reproductive half: the alpha-globin copy number from the reads speaks to a couple's risk (2026-12-03; coordinator's ruling).

The reproductive table listed HBA2 only as "not measurable from SNV-level data". A read copy number of the alpha-globin gene unit (`core.hba_reads`: four is the usual) is the measurement. What each count means, and nothing beyond it:

  4 copies  no alpha-globin deletion is suggested (alpha alpha / alpha alpha).
  3 copies  a single-gene deletion carrier (-alpha / alpha alpha), silent. A child has Hb H disease only if the partner carries a two-gene deletion on one chromosome (--/alpha alpha, cis):
            one chance in four, times the chance the partner is a cis carrier.
  2 copies  two genes missing, in cis (--/alpha alpha, alpha-thalassemia trait) or in trans (-alpha/-alpha); short reads cannot phase them, so BOTH are shown with their weights. A cis person with a cis partner
            has a one in four chance of Hb Bart's hydrops fetalis; the trans person's children are at Hb H risk with a cis partner.
  5+ copies a triplication (the existing model prices it); no reproductive risk row.

Frequencies are the studied populations' own, cited, never ancestry-guessed: the partner's cis (--SEA) carrier frequency is 4.32% in Vietnam (254 of 5,880 pregnant women; PMID 35993587) and 0.95% in Chongqing (10 of
1,057 preschool children; PMID 24857212), a range for East and Southeast Asian ancestry; for any other ancestry no frequency is cited here and nothing is priced. The Hb H disease cost is the excess annual cost of
non-transfusion-dependent alpha- or beta-thalassemia in US claims, $29,107 against $9,042 for matched controls a year (PMID 41632448): an excess of $20,065 a year, adults, 2013-2021 claims; Hb Bart's has no cost
sourced. Every value is labeled Estimated and none enters any total.
"""
from __future__ import annotations

import pytest

from econ.pathways.reproductive.alpha_globin import alpha_globin_reproductive

EAS = "East Asian"


def test_four_copies_suggest_no_deletion():
    r = alpha_globin_reproductive(4, EAS)
    assert r["state"] == "no_deletion_suggested" and r["label"] == "Estimated" and not r["scenarios"]


def test_three_copies_is_a_silent_single_gene_deletion_carrier_and_the_child_risk_is_priced_by_ancestry():
    r = alpha_globin_reproductive(3, EAS)
    assert r["state"] == "single_gene_deletion_carrier" and "silent" in r["statement"]
    s = r["scenarios"][0]
    assert s["child_condition"] == "Hb H disease" and s["transmission"] == 0.25
    lo, hi = s["partner_cis_frequency_range"]
    assert lo == pytest.approx(10 / 1057, abs=1e-6) and hi == pytest.approx(254 / 5880, abs=1e-6)
    assert s["expected_cost_per_pregnancy_range"][0] == pytest.approx(lo * 0.25 * 20_065, rel=1e-3)
    assert s["expected_cost_per_pregnancy_range"][1] == pytest.approx(hi * 0.25 * 20_065, rel=1e-3)
    assert "PMID 35993587" in r["sources_text"] and "PMID 24857212" in r["sources_text"] and "PMID 41632448" in r["sources_text"]


def test_two_copies_shows_cis_and_trans_with_their_weights_and_flags_that_reads_cannot_phase_them():
    r = alpha_globin_reproductive(2, EAS)
    assert r["state"] == "two_genes_missing_phase_unknown" and r["flag"] and "cannot" in r["flag"]
    kinds = {s["arrangement"]: s for s in r["scenarios"]}
    assert set(kinds) == {"cis (--/alpha alpha)", "trans (-alpha/-alpha)"}
    cis, trans = kinds["cis (--/alpha alpha)"], kinds["trans (-alpha/-alpha)"]
    assert cis["child_condition"] == "Hb Bart's hydrops fetalis" and cis["transmission"] == 0.25 and cis["expected_cost_per_pregnancy_range"] is None
    assert trans["child_condition"] == "Hb H disease" and trans["transmission"] == 0.5
    assert 0.9 < cis["weight"] < 1.0 and cis["weight"] + trans["weight"] == pytest.approx(1.0)


def test_every_ancestry_is_priced_cited_where_a_source_exists_and_a_labeled_default_where_none_does():
    eas = alpha_globin_reproductive(3, "East Asian")
    assert eas["ancestry_used"] == "East Asian" and eas["scenarios"][0]["frequency_kind"] == "cited"
    for who in ("European", "African", "Hispanic", "South Asian", "Something unrecognized"):
        r = alpha_globin_reproductive(3, who)
        s0 = r["scenarios"][0]
        assert s0["frequency_kind"] == "default" and s0["partner_cis_frequency_range"] is not None and s0["expected_cost_per_pregnancy_range"] is not None, who
        assert "placeholder" in s0["frequency_basis"] and "not a measured frequency" in s0["frequency_basis"], who
    eur, eas_lo = alpha_globin_reproductive(3, "European")["scenarios"][0], eas["scenarios"][0]
    assert eur["partner_cis_frequency_range"][1] < eas_lo["partner_cis_frequency_range"][0], "European cis deletions are very rare: below the lowest cited Asian figure"


def test_the_other_groups_are_shown_as_context_with_their_kind():
    r = alpha_globin_reproductive(3, "European")
    names = {c["group"]: c for c in r["ancestry_context"]}
    assert r["ancestry_used"] == "European" and "European" not in names
    assert {"East Asian", "African", "Mediterranean / Middle Eastern", "South Asian", "Hispanic"} <= set(names)
    assert names["East Asian"]["kind"] == "cited" and names["Mediterranean / Middle Eastern"]["kind"] == "default"
    assert alpha_globin_reproductive(3, "Mediterranean / Middle Eastern")["ancestry_used"] == "Mediterranean / Middle Eastern"


def test_two_copies_in_african_ancestry_are_mostly_trans_because_the_single_gene_deletion_is_common_there_and_the_cis_one_rare():
    r = alpha_globin_reproductive(2, "African")
    kinds = {s["arrangement"]: s for s in r["scenarios"]}
    assert kinds["trans (-alpha/-alpha)"]["weight"] > 0.9 > kinds["cis (--/alpha alpha)"]["weight"]
    assert "PMID 25915902" in r["sources_text"]
    east = {s["arrangement"]: s for s in alpha_globin_reproductive(2, "East Asian")["scenarios"]}
    assert east["cis (--/alpha alpha)"]["weight"] > 0.9


def test_five_or_more_copies_and_no_count_say_nothing_new():
    assert alpha_globin_reproductive(5, EAS) is None and alpha_globin_reproductive(None, EAS) is None
    assert alpha_globin_reproductive(1, EAS)["state"] == "three_or_more_genes_missing"


# ── how it reaches the carrier result and the page ────────────────────────────────────────────────────────────────────────────────────────────────

from econ.pathways.reproductive.alpha_globin import attach_to_carrier_result  # noqa: E402
from report.pages.carrier import _alpha_globin_html  # noqa: E402
from risk.hard_gene_readings import interpret_one  # noqa: E402


def _reading(total, status="called"):
    return {"status": status, "reason": "", "caller": "c", "statements": [], "screen_note": "", "pooled": {"total_cn": total, "gene_cn": 2, "paralog_cn": 1, "sites_used": 20, "sites_total": 22}}


def test_the_hard_gene_entry_carries_the_total_copy_number_when_called():
    assert interpret_one("HBA", _reading(3))["total_cn"] == 3
    assert interpret_one("HBA", _reading(None, "no_call")).get("total_cn") is None


def test_attach_puts_the_record_on_the_carrier_result_only_for_a_called_hba_reading():
    carr = {"carriers": []}
    findings = {"hard_genes": {"genes": [{"key": "GBA", "status": "called", "total_cn": None}, {"key": "HBA", "status": "called", "total_cn": 3}]}}
    assert attach_to_carrier_result(carr, findings, "East Asian") is True
    assert carr["alpha_globin_reproductive"]["state"] == "single_gene_deletion_carrier"
    for bad in ({}, {"hard_genes": {"genes": [{"key": "HBA", "status": "no_call", "total_cn": None}]}}, None):
        c2 = {}
        assert attach_to_carrier_result(c2, bad, "East Asian") is False and "alpha_globin_reproductive" not in c2


def test_the_carrier_page_prints_the_block_with_its_label_and_never_a_total():
    carr = {"alpha_globin_reproductive": alpha_globin_reproductive(3, EAS)}
    html = _alpha_globin_html(carr)
    assert "Estimated" in html and "single-gene deletion carrier" in html and "Hb H disease" in html and "PMID 35993587" in html and "not added to any total" in html
    assert "cited" in html and "Other groups, for context" in html and "default" in html
    assert _alpha_globin_html({}) == "" and _alpha_globin_html({"alpha_globin_reproductive": None}) == ""
