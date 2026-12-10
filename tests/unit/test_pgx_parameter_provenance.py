# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Every retained PGx parameter traces to the source its row cites.

THIS IS THE SECOND HALF OF THE QUALIFICATION WORK. The first half asked
whether a pathway may book at all; it said yes for six and withheld two. It
did NOT ask whether the six book the right amount, and three of them did not:

  HLA-B*57:01  qaly_gain 0.50 with no source, 4.1x the 0.123 derivable from
               the paper the row already cites (0.116 since 2026-10-14,
               derived per event from the same paper's Table 1)
  CYP2C19      rrr 0.50, which is the reduction TAILOR-PCI was POWERED to
               detect and did not find, used as though observed
  every gene   its own test charge, summing to $1,250 of testing for
               information that arrived in one sequencing run

The first two reduce value and the third increases it, which is the point:
the target is the maximum DEFENSIBLE value, reached by correcting parameters
in whichever direction the source points.
"""
from __future__ import annotations

import pandas as pd
import pytest

from econ import health_economics as he
from econ.health_economics import PGX_ECONOMICS
from econ.pgx_value_qualification import QUALIFICATION
from econ.shared_test_cost import (CONFIRMATORY_REQUIRED, AcquisitionContext,
                                   allocate, pgx_booking)

PM = "Poor Metabolizer (PM)"


def _run() -> dict:
    s = {g: {"phenotype": ("HLA-B*57:01 Positive" if g.startswith("HLA")
                           else PM), "confidence": "high"}
         for g in QUALIFICATION}
    return he.analyze_health_economics({"pgx_summary": s}, pd.DataFrame())


def _live(res) -> list[dict]:
    """The rows that survive, by the predicate the allocation itself uses: a row refused on any ground (withheld, or reported unvalued) books nothing."""
    from econ.pathways.pathway import economic_refusal
    return [f for f in res["findings_with_economics"]
            if f.get("cea_review_status")
            and f.get("registry_basis") != "cea-refuted"
            and not economic_refusal(f)]


def _row(res, gene) -> dict:
    return next(f for f in res["findings_with_economics"]
                if f["finding"].split()[0] == gene)


# ── HLA-B*57:01: the utility is the source's, not an invention ──────────
def test_the_hla_utility_is_derived_from_its_cited_paper():
    """Per AVERTED REACTION, from Schackman PMID 18784465's Table 1.

    The severity mix and its decrements: 58.5% mild (0.01 for a month), 40.8%
    severe non-fatal (0.04 for a month), 0.7% fatal (0.18 for a month plus the
    16.23 discounted QALYs the cohort is projected to have) -- the per-event
    quantity this row needs, and the figure econ/pgx_pathways.py carries.
    WAS 0.123, by another route from the same paper: 0.04 quality-adjusted
    months per person TESTED / 12 / PREDICT-1's 2.7% averted confirmed
    reactions, which credits every QALY the strategy gains to the confirmed
    reactions. That route and the paper's ICER bound the figure at 0.111-0.124.
    """
    derived = (0.585 * 0.01 / 12 + 0.408 * 0.04 / 12
               + 0.007 * (0.18 / 12 + 16.23))
    assert PGX_ECONOMICS["HLA-B*57:01"]["qaly_gain"] == pytest.approx(
        derived, abs=0.001)
    assert PGX_ECONOMICS["HLA-B*57:01"]["qaly_gain"] == 0.116
    per_tested = (0.04 / 12) / 0.027
    assert 0.111 <= PGX_ECONOMICS["HLA-B*57:01"]["qaly_gain"] <= per_tested


def test_the_hla_utility_is_not_the_unsourced_half_qaly():
    """0.5 QALY is six months of perfect health for a reaction that resolves
    on withdrawal, and nothing in the repository sourced it."""
    assert PGX_ECONOMICS["HLA-B*57:01"]["qaly_gain"] != 0.50
    row = _row(_run(), "HLA-B*57:01")
    # 0.02 x 0.479 x 1.0 x 0.116 (was 0.02 x 0.55 x 0.95 x 0.123 = 0.0013)
    assert row["qaly_gain"] == pytest.approx(0.0011, abs=0.0001)


def test_the_hla_row_is_carrier_conditional_not_per_person_tested():
    """The estimand the old note got wrong.

    `_pgx_findings` emits only when `_is_actionable_pgx` passes, so the row
    exists only for a carrier. A note claiming the product is "per person
    tested" understated the overstatement by the carrier frequency.
    """
    s = {"HLA-B*57:01": {"phenotype": "Normal Metabolizer (NM)",
                         "confidence": "high"}}
    res = he.analyze_health_economics({"pgx_summary": s}, pd.DataFrame())
    assert not [f for f in res["findings_with_economics"]
                if f["finding"].startswith("HLA")], (
        "a non-carrier booked a row, so the figures are not carrier-conditional")


# ── CYP2C19: observed, not powered-for ──────────────────────────────────
def test_cyp2c19_uses_the_observed_effect_not_the_design_assumption():
    """TAILOR-PCI: "85% power to detect a minimum hazard ratio of 0.50".
    Observed HR 0.66, so RRR 0.34."""
    assert PGX_ECONOMICS["CYP2C19"]["rrr"] == 0.34
    assert PGX_ECONOMICS["CYP2C19"]["rrr"] != 0.50, (
        "0.50 is the powered-for effect the trial did not find")


def test_the_cyp2c19_value_follows_mechanically_from_the_new_effect():
    e = PGX_ECONOMICS["CYP2C19"]
    expected = round(e["p_rx"] * e["p_adr"] * e["rrr"] * e["adr_cost"])
    row = _row(_run(), "CYP2C19")
    # 0.10 x 0.059 x 0.34 x 27,840. WAS 204 on an unsourced p_adr 0.20 and
    # $30,000, before TAILOR-PCI's rate and Limdi's cost were read (2026-10-14)
    # 2026 dollars (D-038): 0.10 x 0.059 x 0.34 x 25,062.25 = 50.27; WAS 48 on the same $23,847 event cost in 2024 dollars (x1.05095)
    assert row["outcome_value"] == expected == 50   # WAS 56: the lifetime event's $23,847 replaced Limdi's one-year $27,840 (2026-10-15)
    assert row["qaly_gain"] == pytest.approx(
        round(e["p_rx"] * e["p_adr"] * e["rrr"] * e["qaly_gain"], 4))


def test_the_cyp2c19_source_names_the_trial_not_the_cea():
    """A cost-effectiveness analysis CONSUMES an effect, so citing one as the
    effect's source is circular."""
    src = PGX_ECONOMICS["CYP2C19"]["src"]
    assert "32840598" in src and "TAILOR-PCI" in src


# ── the shared genome is charged once ───────────────────────────────────
def test_the_shared_genome_reading_is_not_charged_per_gene():
    res = _run()
    live = _live(res)
    shared = [f for f in live if f["gene"] not in CONFIRMATORY_REQUIRED]
    assert len(shared) > 1, "vacuous: need several pathways to share a cost"
    booked = sum(f["intervention_cost"] for f in shared)
    alloc = allocate({f["gene"]: f["standalone_intervention_cost"]
                      for f in shared},
                     AcquisitionContext.GENOME_ALREADY_AVAILABLE)
    assert booked == pytest.approx(alloc.portfolio_cost), (
        "the shared cost must total the portfolio figure exactly, however "
        "it is split across rows")
    assert booked == pytest.approx(200.0)


def test_a_confirmatory_test_is_still_charged_to_its_own_pathway():
    """HLA-B*57:01 is called from proxy SNPs and production requires direct
    HLA typing before prescribing, so that assay is bought for this pathway
    alone and is not shared."""
    row = _row(_run(), "HLA-B*57:01")
    # the confirmatory typing is bought only when the drug is prescribed, so its expected cost is price x p_rx (review F3, 2026-10-15)
    assert row["intervention_cost"] == pytest.approx(PGX_ECONOMICS["HLA-B*57:01"]["cost"] * PGX_ECONOMICS["HLA-B*57:01"]["p_rx"], abs=0.01)
    assert "confirmatory" in row["intervention_cost_basis"]


def test_the_naive_per_gene_total_is_recorded_so_the_fix_is_auditable():
    a = _run()["pgx_shared_cost_allocation"]
    assert a["naive_per_pathway_total"] > a["booked_total"]
    assert a["double_counting_removed"] == pytest.approx(
        a["naive_per_pathway_total"] - a["booked_total"])
    assert a["context"] == "GENOME_ALREADY_AVAILABLE"
    assert a["counterfactual"]


def test_the_allocation_runs_after_withholding_and_dedup():
    """Under-booking a shared cost is the same class of error as
    double-booking it. Rows that do not survive must not absorb a share."""
    res = _run()
    withheld = [f for f in res["findings_with_economics"]
                if f.get("registry_basis") == "cea-refuted"]
    assert withheld, "vacuous: nothing withheld in this fixture"
    for f in withheld:
        assert f["intervention_cost"] == 0
    assert sum(f["intervention_cost"] for f in _live(res)) == pytest.approx(
        200.0 + PGX_ECONOMICS["HLA-B*57:01"]["cost"] * PGX_ECONOMICS["HLA-B*57:01"]["p_rx"], abs=0.01)


def test_every_retained_pathway_still_reconciles():
    """WAS $904 and 0.0131 QALY. The 2026-10-14 correction read CYP2C19's,
    HLA-B*57:01's and TPMT's probabilities, event costs and utilities from
    their sources: $204, $209 and $184 became $56, $17 and NOT ESTABLISHED,
    giving $380. WAS $380: on 2026-10-15 (the project's rule: everything has a
    cost) TPMT's event cost became a labeled default of $117.53 (a $1 row)
    and UGT1A1's unsourced $14,000 became the 2024 Medicare MS-DRG 809
    payment, $13,282.31 ($67 became $64). The health gains did not move."""
    res = _run()
    live = _live(res)
    # 2026 dollars (D-038): 189 -> 197, every priced row moved by its event cost restated 2024 -> 2026 (x1.05095), each rounded to the dollar:
    # DPYD 55 -> 58, CYP2C19 48 -> 50, UGT1A1 47 -> 49, HLA-B*57:01 28 -> 29; CYP2C9 6, TPMT 1 and SLCO1B1 4 round to the same dollar
    assert sum(f["outcome_value"] or 0 for f in live) == 197   # 189 in 2024 dollars; 174 before the 2024 restatement of the 2006/2020-dollar inputs (review F10: HLA $17 -> $28, DPYD $51 -> $55); 199 before the review fixes of 2026-10-15 (CYP2C19 $56 -> $48 on the lifetime event, UGT1A1 $64 -> $47 on Hulshof's inputs); WAS 378: CYP2C9 $180 -> $6 and SLCO1B1 $60 -> $4, event-matched 2026-10-15 (148), then + DPYD's $51 (a production row, same day)
    assert round(sum(f["qaly_gain"] for f in live), 4) == 0.0085   # 0.0064 before the lifetime event (CYP2C19 0.0002 -> 0.0040) and the muscle-symptom utility (SLCO1B1 0.0015 -> 0.0001); WAS 0.0080: CYP2C9 event-matched 2026-10-15 (0.0046), then + DPYD 0.0018
    for f in live:
        e = PGX_ECONOMICS[f["gene"]]
        if not e.get("adr_cost_established", True):
            assert f["outcome_value"] is None and f["qaly_gain"] > 0
            assert f["cost_offset_state"] == "NOT_ESTABLISHED"
            continue
        if e.get("adr_cost_label"):
            assert f["cost_offset_state"] == "LABELLED_DEFAULT"
            assert e["adr_cost_label"] in f["cost_offset_reason"]
        assert f["outcome_value"] == round(
            e["p_rx"] * e["p_adr"] * e["rrr"] * e["adr_cost"])


def test_dedup_still_suppresses_the_same_two_genes():
    """The corrected values must not reorder which sibling wins dedup."""
    booked = {f["finding"].split()[0] for f in _run()["findings_with_economics"]}
    assert "VKORC1" not in booked and "NUDT15" not in booked
    assert {"CYP2C9", "TPMT"} <= booked
