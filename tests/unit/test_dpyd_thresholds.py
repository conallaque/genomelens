# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The rest of DPYD: the threshold stated, the switch harm sourced, HapB3's value basis (route 05, lane B, B9, 2026-11-23).

Source: Brooks GA et al., Clin Colorectal Cancer 2022;21(3):e189-e195, PMID 35668003, open access (PMC10496767), read in full text. According to
PubMed it reports an ICER of $20,506 per QALY, an ICER above $50,000 per QALY once the assay costs more than $286, genotyping dominant below
$96, and a modeled fee of $174.42. SYNTHETIC inputs only.
"""
from __future__ import annotations

import pytest

from econ.parameters.currency import inflate_usd
from econ.parameters.params import value as param
from econ.pathways.pgx import pgx_pathways as P

DPYD = next(p for p in P.DRUG_GENE_PATHWAYS if p.gene == "DPYD")


# ── the threshold, stated ───────────────────────────────────────────────────────────────────────────────────────────────────────
def test_brookss_published_thresholds_are_recorded_as_published():
    b = P.DPYD_BROOKS_2020
    assert (b["icer_per_qaly"], b["incremental_cost"], b["incremental_qaly"]) == (20_506.0, 78.0, 0.0038)
    assert b["assay_cost_icer_exceeds_wtp_above"] == 286.0 and b["wtp_per_qaly"] == 50_000.0
    assert b["assay_cost_dominant_below"] == 96.0 and b["hospitalization_cost_dominant_above"] == 27_778.0
    assert b["modeled_assay_fee"] == P.DPYD_TEST_FEE_2020 == 174.42
    assert (b["prevalence_of_the_four_variants"], b["sensitivity"]) == (0.063, 0.99)


def test_the_two_published_thresholds_fall_on_one_line_so_the_derived_break_even_can_be_trusted():
    t = P.dpyd_cost_thresholds()
    assert t["derived"]["line_reproduces_the_published_thresholds"]
    saving = t["derived"]["everything_but_the_assay_saves_2020_usd"]
    assert saving == pytest.approx(174.42 - 78.0)
    assert saving + 0.0038 * 50_000 == pytest.approx(286.0, abs=1.0) and saving == pytest.approx(96.0, abs=1.0)
    wtp = param("wtp_per_qaly")
    assert t["derived"]["breakeven_assay_cost_at_the_engines_wtp_price_year_usd"] == pytest.approx(
        inflate_usd(saving, 2020) + 0.0038 * wtp, abs=0.01)


def test_the_thresholds_are_restated_to_the_price_year_with_the_engines_own_index():
    t = P.dpyd_cost_thresholds()
    for k, v in t["published_2020_usd"].items():
        assert t["price_year_usd"][k] == pytest.approx(inflate_usd(v, 2020), abs=0.01)


def test_the_engines_cost_is_a_cost_of_acting_per_carrier_not_an_assay_and_is_stated_as_such():
    t = P.dpyd_cost_thresholds()
    assert DPYD.act_cost == param("intervention_cost_pgx") == t["engine"]["act_cost_per_carrier"] == 100.0, "a drift in either is noticed"
    assert t["engine"]["is_an_assay_price"] is False
    text = t["statement"]
    for needed in ("$286", "$96", "$174.42", "$100 per carrier", "different cost", "6.3% of patients", "per detected carrier", "BUY the assay"):
        assert needed in text, needed
    per_carrier = t["derived"]["published_thresholds_per_detected_carrier_2020_usd"]
    assert per_carrier["assay_cost_icer_exceeds_wtp_above"] == pytest.approx(286.0 / (0.063 * 0.99), abs=0.01)
    assert per_carrier["assay_cost_icer_exceeds_wtp_above"] > DPYD.act_cost


def test_the_pathway_note_says_where_the_threshold_is_and_carries_no_stale_claim():
    n = DPYD.note
    assert "THE THRESHOLD, STATED" in n and "$286" in n and "dpyd_cost_thresholds" in n
    for stale in ("STILL NOT PRICED", "HapB3 remains unidentifiable", "its identity is refused below", "three of the four EMA variants"):
        assert stale not in n, stale
    assert "WIRED AND PRICED SINCE 2026-10-15" in n and "all four EMA variants" in n


# ── the switch harm, sourced ────────────────────────────────────────────────────────────────────────────────────────────────────
def test_the_switch_harm_is_zero_and_says_why_with_the_sources_figures():
    assert DPYD.switch_harm_cost == 0.0 and DPYD.switch_harm_qaly == 0.0
    b = DPYD.switch_harm_basis
    for needed in ("ASSUMPTION", "FALSE POSITIVE", "1%", "specificity 99%", "1.32", "1.00 to 1.50", "$97,064.91", "INSIDE", "double count", "PMC10496767"):
        assert needed in b, needed


def test_the_per_event_qaly_loss_is_the_figure_that_nets_the_false_positive_harm():
    """0.0038 QALY per person screened is net of the false-positive harm; the per-event loss is derived from it (0.0038 / (0.063 x 0.99) /
    0.340), which is why the explicit switch harm stays zero and counting it would be a double count."""
    assert DPYD.qaly_loss_per_event == pytest.approx(0.0038 / (0.063 * 0.99) / (0.73 * 0.466), abs=0.002)


# ── HapB3 books nothing on its own ─────────────────────────────────────────────────────────────────────────────────────────────
def test_a_genotype_resting_on_hapb3_alone_books_nothing_and_every_other_genotype_books_as_before():
    books, why = P.dpyd_value_basis(["rs56038477"])
    assert not books and "HapB3 alone" in why and "1.69" in why and "1.72" in why and "The clinical recommendation stands" in why
    for rsids in (["rs3918290"], ["rs55886062"], ["rs67376798"], ["rs56038477", "rs67376798"], ["rs56038477", "rs3918290"], [], None):
        assert P.dpyd_value_basis(rsids) == (True, ""), rsids


def test_hapb3_is_in_the_variant_table_as_read_and_as_the_weakest_evidence():
    t = P.DPYD_VARIANT_EFFECTS["c.1236G>A / HapB3"]
    assert t["read_here"] and t["rrr"] == pytest.approx(1 - 1.69 / 1.72)
    assert t["rrr"] < 0.05
    assert "weakest evidence" in t["note"] and "since 2026-11-23" in t["note"]
    assert P.dpyd_variant_payoffs()["c.1236G>A / HapB3"] < 100
