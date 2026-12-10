# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The person-level warfarin value by VKORC1 x CYP2C9 genotype, CYP4F2 as a modifier (E-885). SYNTHETIC GENOTYPES ONLY.

Economics only: the value is an allocation of the published average (Meckley 2010) by the pooled GIFT/COAG time-in-range gain of the genotype's dose-gap stratum; the population average is context only."""
from __future__ import annotations

import pytest

from core import provenance_labels as pl
from econ.totals import projected_value as pv
from econ.totals import row_estimates as re_
from econ.totals import warfarin_genotype as W
from tests.unit.test_modeled_total import _build, _pgx_row

WTP = 118_891.36
P_RX = 0.015


def _v(vk, c9, **kw):
    return W.person_value(vkorc1=vk, cyp2c9=c9, wtp=WTP, p_rx=P_RX, **kw)


def test_the_dose_measure_reproduces_an_independent_calculation():
    # CPIC's IWPC equation for a reference white adult (65 y, 175 cm, 85 kg), VKORC1 A/G and CYP2C9 *1/*1: 4.56 mg/day
    assert W.predicted_dose("GA", "*1/*1") == pytest.approx(4.56, abs=0.01)
    assert W.predicted_dose("AA", "*1/*1") < W.predicted_dose("GA", "*1/*1") < W.predicted_dose("GG", "*1/*1")


def test_the_pooled_gains_come_from_the_printed_intervals():
    hi, lo = W.pooled_tau("high"), W.pooled_tau("low")
    assert 4.0 < hi[0] < 4.6 and hi[1] < hi[0] < hi[2]              # GIFT +7.0 and COAG -1.1, inverse-variance
    assert 0.5 < lo[0] < 1.0


def test_the_average_over_the_population_genotypes_is_the_published_average():
    q2, q3, qa = W._FREQ["european"]
    c9, vk = W._c9_dist(q2, q3), W._vk_dist(qa)
    assert sum(c9.values()) == pytest.approx(1.0) and sum(vk.values()) == pytest.approx(1.0)
    mean = sum(vk[v] * c9[c] * _v(v, c)["value_usd"] for v in vk for c in c9)
    start, _ = W.start_value_usd(WTP)
    assert mean == pytest.approx(start * P_RX, abs=0.02 * len(vk))     # allocated, so the genotypes average to Meckley's figure (rounding to cents)


def test_a_far_from_usual_dose_genotype_is_worth_more_than_a_usual_one():
    high_sens = _v("AA", "*1/*1")                                      # the highly sensitive VKORC1 genotype with a normal CYP2C9
    usual = _v("GA", "*1/*1")
    assert high_sens["value_usd"] > usual["value_usd"] > 0
    assert high_sens["label"] == pl.ESTIMATED and high_sens["called"] is True
    assert "context only" in high_sens["flag"] and "Not in any total" in high_sens["basis"]
    for pmid in ("20014877", "28973620", "24251361", "19228618"):
        assert pmid in high_sens["basis"]


def test_a_cyp4f2_carrier_can_move_the_genotype_across_the_gap():
    base, carrier = _v("GG", "*1/*2"), _v("GG", "*1/*2", cyp4f2="*1/*3")
    assert carrier["value_usd"] > base["value_usd"] and carrier["genotype"]["CYP4F2_star3_carrier"] is True
    assert _v("GG", "*1/*2", cyp4f2="*1/*1")["value_usd"] == base["value_usd"]


def test_a_missing_gene_is_averaged_over_its_distribution_and_flagged():
    half = _v("AA", None)
    assert half["called"] is False and "CYP2C9 is not called" in half["flag"] and half["value_usd"] > 0
    assert "VKORC1 is not called" in _v(None, "*1/*1")["flag"]
    assert W.person_value(vkorc1=None, cyp2c9=None, wtp=WTP) is None


def test_what_the_table_does_not_cover_gets_no_estimate():
    assert _v("AA", "*1/*5") is None                                    # CYP2C9 *5/*6/*8/*11: no cell in the label or the IWPC algorithm's CYP2C9 terms
    assert _v("AA", "*1/*1", ancestry="African American") is None       # CPIC: dose clinically without the African alleles; COAG's gain was negative in Black patients
    assert "ancestry is not stated" in _v("AA", "*1/*1")["flag"] and "not stated" not in _v("AA", "*1/*1", ancestry="european")["flag"]


def test_east_asian_ancestry_changes_the_distribution_not_the_rules():
    eu, ea = _v("AA", "*1/*1", ancestry="european"), _v("AA", "*1/*1", ancestry="East Asian")
    assert ea["value_usd"] > 0 and ea["relative_weight"] != eu["relative_weight"]      # East Asian frequencies change the population the average is taken over


ROWS = [_pgx_row("CYP2C9", "warfarin"), _pgx_row("VKORC1", "warfarin", phenotype="High Warfarin Sensitivity")]


def test_row_estimates_carry_the_person_value_in_place_of_the_population_average():
    out = _build([], ROWS)
    assert not out["row_estimates"]                                     # no genotypes: nothing changes (the population average stays a testing-strategy value)
    est = re_.build(pgx_unresolved=[], wtp=WTP, rows=ROWS, warfarin_genotypes={"VKORC1": "AA", "CYP2C9": ("*1/*1",)})
    assert [e["kind"] for e in est] == ["warfarin_person"] and est[0]["called"] is True
    half = re_.build(pgx_unresolved=[{"reason": "warfarin dosing needs both CYP2C9 and VKORC1 called: VKORC1 is not called"}], wtp=WTP, rows=ROWS,
                     warfarin_genotypes={"CYP2C9": "*1/*1"})
    assert [e["kind"] for e in half] == ["warfarin_person"]             # ONE figure: the person-level one replaces the partial-call population average
    none = re_.build(pgx_unresolved=[{"reason": "warfarin dosing needs both CYP2C9 and VKORC1 called: VKORC1 is not called"}], wtp=WTP, rows=ROWS)
    assert [e["kind"] for e in none] == ["warfarin_partial_call"]       # no genotype carried: the earlier flagged figure stands


def test_both_rows_of_the_finding_show_the_same_figure_and_the_population_average_is_not_the_figure():
    est = re_.build(pgx_unresolved=[], wtp=WTP, rows=ROWS, warfarin_genotypes={"VKORC1": "AA", "CYP2C9": ("*1/*1",)})
    mt = {"row_estimates": est, "decisions": [], "testing_strategy": [{"genes": ["CYP2C9", "VKORC1"], "decision": "warfarin", "nmb_per_patient_tested": 83.22, "label": "Meckley"}]}
    vals = []
    for finding, gene in (("VKORC1 High Warfarin Sensitivity (warfarin)", "VKORC1"), ("CYP2C9 prescribing guidance applies (warfarin)", "CYP2C9")):
        row = {"finding": finding, "gene": gene, "category": "Pharmacogenomics",
               "not_valued_reason": "actionable finding, person-level value not quantified: ... no result by genotype ... (a testing-strategy value)"}
        e = pv.entry_for(row, mt)
        assert e["state"] == pv.PERSON_ESTIMATE and e["projected_value"] == est[0]["value_usd"] and pv.PERSON_ESTIMATE in pv.STATES
        assert pv.INPUT_QUALITY[pv.PERSON_ESTIMATE][0].startswith("Estimated")
        vals.append(e["projected_value"])
    assert len(set(vals)) == 1 and vals[0] != pytest.approx(83.22 * P_RX, abs=0.5)   # not the Meckley average x chance
    # an unrelated gene's row is untouched
    other = pv.entry_for({"finding": "TPMT Intermediate Metabolizer (thiopurines)", "gene": "TPMT", "not_valued_reason": "x"}, mt)
    assert other["state"] != pv.PERSON_ESTIMATE


def test_a_person_estimate_is_never_summed():
    from report import calculated_total as ct
    assert "person_estimate" not in ct._SUMMED and ct._MARK["person_estimate"] == pl.ESTIMATED


def test_the_called_genotypes_are_read_from_the_economics_own_gene_summary():
    # `findings["pgx_summary"]`, the projection the economics already receives: no pipeline stage is involved
    summ = {"VKORC1": {"phenotype": "High Warfarin Sensitivity", "callable_variants": 1, "indeterminate": False},
            "CYP2C9": {"phenotype": "Normal Metabolizer", "activity_score": 2.0, "callable_variants": 2, "indeterminate": False}}
    assert W.genotypes_from_summary(summ) == {"VKORC1": "AA", "CYP2C9": ("*1/*1",)}
    assert W.genotypes_from_summary({**summ, "CYP2C9": {"activity_score": 1.0, "callable_variants": 2}})["CYP2C9"] == ("*1/*3", "*2/*2")
    assert W.genotypes_from_summary({"VKORC1": {"phenotype": "Intermediate Warfarin Sensitivity", "callable_variants": 1}}) == {"VKORC1": "GA"}
    assert W.genotypes_from_summary({"VKORC1": {"phenotype": "High Warfarin Sensitivity", "callable_variants": 0}}) == {}      # not called
    assert W.genotypes_from_summary({"VKORC1": {"phenotype": "Indeterminate", "callable_variants": 1, "indeterminate": True}}) == {}
    assert W.genotypes_from_summary({"CYP2C9": {"activity_score": 0.25, "callable_variants": 2}}) == {}                        # no covered diplotype
    assert W.genotypes_from_summary(None) == {}


def test_an_activity_score_that_fits_two_diplotypes_is_weighted_and_flagged():
    two = _v("AA", ("*1/*3", "*2/*2"))
    assert two["called"] is True and "fits *1/*3 or *2/*2" in two["flag"] and two["value_usd"] > 0
    assert _v("AA", ("*1/*1",))["value_usd"] == _v("AA", "*1/*1")["value_usd"]


def test_no_dose_wording_or_figure_is_printed():
    import re
    for r in (_v("AA", "*1/*1"), _v("GA", ("*1/*3", "*2/*2"), cyp4f2="*1/*3"), _v(None, "*1/*1")):
        text = " ".join(str(r[k]) for k in ("text", "basis", "flag"))
        assert "mg/day" not in text and "mg/week" not in text and not re.search(r"\bdos(e|es|ing)\b", text, re.I) and "mean_dose_mg_day" not in r
    assert "larger-gap" in _v("AA", "*1/*1")["basis"] and "smaller-gap" in _v("GA", "*1/*1")["basis"]       # only the stratum is named
    assert "CYP4F2 *3 carrier adjustment applied" in _v("GG", "*1/*2", cyp4f2="*1/*3")["basis"]
    e = pv.entry_for({"finding": "VKORC1 High Warfarin Sensitivity (warfarin)", "gene": "VKORC1", "category": "Pharmacogenomics", "not_valued_reason": "no result by genotype testing-strategy value"},
                     {"row_estimates": re_.build(pgx_unresolved=[], wtp=WTP, rows=[{"gene": "VKORC1", "finding": "VKORC1 (warfarin)", "drug": "warfarin"}], warfarin_genotypes={"VKORC1": "AA", "CYP2C9": ("*1/*1",)}),
                      "decisions": [], "testing_strategy": []})
    assert "mg/day" not in " ".join(e["assumptions"]) and "dose" not in " ".join(e["assumptions"]).lower()


def test_the_modeled_total_carries_the_person_estimate_end_to_end():
    from econ.totals import modeled_total as MT
    from tests.unit.test_modeled_total import PGX_TABLE, _evidence_haircut
    from tests.unit.test_modeled_total import WTP as MT_WTP
    out = MT.build(disease_rows=[], fwe_rows=list(ROWS), pgx_table=PGX_TABLE, evidence_haircut=_evidence_haircut, wtp=MT_WTP, test_cost=599.0,
                   pgx_genotypes={"VKORC1": "AA", "CYP2C9": ("*1/*1",)})
    (e,) = [x for x in out["row_estimates"] if x["kind"] == "warfarin_person"]
    assert e["value_usd"] > 0 and e["label"] == pl.ESTIMATED
    base = MT.build(disease_rows=[], fwe_rows=list(ROWS), pgx_table=PGX_TABLE, evidence_haircut=_evidence_haircut, wtp=MT_WTP, test_cost=599.0)
    strip = lambda o: {k: v for k, v in o.items() if k != "row_estimates"}      # noqa: E731
    assert strip(out) == strip(base)                                            # an estimate moves no verdict, count or total
