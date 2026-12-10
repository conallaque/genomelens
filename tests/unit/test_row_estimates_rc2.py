# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""RC2: a labeled, cited estimate for each report row that would otherwise carry no figure (econ/totals/row_estimates.py).

THE INVARIANT FIRST: an estimate is shown beside a row's verdict and never moves a verdict, a count or a total, so the modeled total and
the projected total are identical with and without the estimates (only `row_estimates` and the rows' `shown_values` differ)."""
from __future__ import annotations

import json
import re

import pytest

from core import provenance_labels as pl
from econ.totals import modeled_total as MT
from econ.totals import projected_value as pv
from econ.totals import row_estimates as re_
from tests.unit.test_modeled_total import _build, _pgx_row


def _without_estimates(monkeypatch, rows):
    monkeypatch.setattr(re_, "build", lambda **_kw: [])
    return _build([], rows)


def _strip(out: dict) -> str:
    return json.dumps({k: v for k, v in out.items() if k != "row_estimates"}, sort_keys=True, default=str)


HALF_WARFARIN = [_pgx_row("CYP2C9", "warfarin")]


def test_the_estimates_move_no_verdict_and_no_total(monkeypatch):
    with_est = _build([], HALF_WARFARIN)
    without = _without_estimates(monkeypatch, HALF_WARFARIN)
    assert with_est["row_estimates"] and without["row_estimates"] == []
    assert _strip(with_est) == _strip(without)


def test_a_half_called_warfarin_genotype_carries_the_decisions_own_value_flagged():
    out = _build([], HALF_WARFARIN)
    assert "warfarin" not in {d["decision"] for d in out["decisions"]}          # the verdict stands: not priced
    (w,) = [e for e in out["row_estimates"] if e["kind"] == "warfarin_partial_call"]
    assert w["label"] == pl.CALCULATED_FROM_PUBLISHED and w["value_usd"] > 0 and w["flag"] == "VKORC1 not called"
    assert "PMID 20014877" in w["basis"] and "Not in any total" in w["basis"]
    # the figure a genotype with both genes called shows (a population average, never a personal decision value)
    both = _build([], [_pgx_row("CYP2C9", "warfarin"), _pgx_row("VKORC1", "warfarin")])
    (t,) = [x for x in both["testing_strategy"] if x["decision"] == "warfarin"]
    assert w["per_patient_tested_usd"] == pytest.approx(t["nmb_per_patient_tested"])
    assert w["value_usd"] == pytest.approx(t["nmb_per_patient_tested"] * w["p_prescription_10y"], abs=0.01)
    assert not [e for e in both["row_estimates"] if e["kind"] == "warfarin_partial_call"]           # both called: no partial-call figure (the single-gene rows point at the joint value, E-893)


def test_the_estimate_is_shown_on_its_row_and_not_summed(monkeypatch):
    row = dict(HALF_WARFARIN[0], not_valued_reason="not assessable from this input: warfarin dosing needs both CYP2C9 and VKORC1 called")
    mt = _build([], HALF_WARFARIN)
    proj = pv.projected_values({"findings_with_economics": [row]}, mt)
    (e,) = [x for x in proj["entries"] if "CYP2C9" in x["finding"]]
    (s,) = e["shown_values"]
    assert s["estimate"] == "warfarin_partial_call" and s["label"] == pl.CALCULATED_FROM_PUBLISHED and e["projected_value"] is None
    base = pv.projected_values({"findings_with_economics": [row]}, _without_estimates(monkeypatch, HALF_WARFARIN))
    assert proj["total"] == base["total"]


def test_an_estimate_only_lands_on_its_own_genes_rows():
    est = [{"kind": "warfarin_partial_call", "genes": ["VKORC1", "CYP2C9"], "label": pl.CALCULATED_FROM_PUBLISHED, "text": "t", "basis": "b", "value_usd": 1.0}]
    assert re_.shown_for({"gene": "VKORC1", "finding": "VKORC1 High Warfarin Sensitivity (warfarin)"}, est)
    assert not re_.shown_for({"gene": "TPMT", "finding": "TPMT Intermediate Metabolizer (thiopurines)"}, est)
    assert not re_.shown_for({"gene": "CYP2C9", "finding": "CYP2C9 Intermediate Metabolizer (NSAIDs)"}, est)


def test_the_modeled_total_names_the_field():
    assert "row_estimates" in MT.build.__code__.co_names or "row_estimates" in json.dumps(_build([], []), default=str)


def _rows(gene, drug, finding=None):
    return [{"gene": gene, "drug": drug, "finding": finding or f"{gene} ({drug})"}]


def test_each_pgx_estimate_is_built_only_when_the_genome_has_its_row():
    kw = dict(pgx_unresolved=[], wtp=118_891.36, sex="m")
    assert not re_.build(**kw)
    assert [e["kind"] for e in re_.build(**kw, rows=_rows("HLA-A*31:01", "carbamazepine"))] == ["hla_a3101_carbamazepine"]
    assert [e["kind"] for e in re_.build(**kw, rows=_rows("CYP2C19", "amitriptyline"))] == ["tricyclic_genotype_informed"]
    assert not re_.build(**kw, rows=_rows("CYP2C19", "clopidogrel"))           # a different CYP2C19 drug carries no amitriptyline value
    assert [e["kind"] for e in re_.build(**kw, rows=_rows("CYP3A5", "tacrolimus"))] == ["cyp3a5_tacrolimus"]


def test_the_pgx_estimates_are_labeled_flagged_and_cited():
    for e in (re_.hla_a3101_estimate(wtp=118_891.36), re_.amitriptyline_estimate(wtp=118_891.36), re_.tacrolimus_estimate(wtp=118_891.36)):
        assert e["label"] == pl.CALCULATED_FROM_PUBLISHED and "PMID" in e["basis"] and "FLAG" in e["basis"] and "Not in any total" in e["basis"] and e["flag"]


def test_the_hla_estimate_is_the_avoid_the_drug_value_in_2026_dollars():
    e = re_.hla_a3101_estimate(wtp=118_891.36)
    # excess SJS/TEN risk 2.30 points x the US admission as printed (its price year is not stated, so it is not restated), less the alternative
    # drug's year (E = 1), plus the QALYs at the willingness to pay: the month in the SJS/TEN state (0.00121) and, since D-A-104, the discounted
    # remaining life of each death avoided (about 0.089 QALY per carrier)
    assert 10_000 < e["value_usd"] < 13_000 and 0.07 < e["qaly"] < 0.11 and 200 < 1 / e["deaths_avoided_per_carrier"] < 250
    assert "E = 1" in e["basis"] and "mixed" in e["basis"] and "not restated" in e["basis"]


def test_a_tacrolimus_estimate_names_its_comparator_and_forms_no_ratio_product():
    e = re_.tacrolimus_estimate(wtp=118_891.36)
    assert e["value_usd"] == 0.0 and "standard weight-based tacrolimus dosing (usual care)" in e["basis"] and "not a per-patient cost" in e["basis"]


def test_an_estimate_with_a_drug_lands_only_on_that_drugs_row():
    est = [re_.amitriptyline_estimate(wtp=118_891.36)]
    assert re_.shown_for({"gene": "CYP2C19", "finding": "CYP2C19 Rapid Metabolizer (amitriptyline)"}, est)
    assert not re_.shown_for({"gene": "CYP2C19", "finding": "CYP2C19 Intermediate Metabolizer (clopidogrel)"}, est)


def test_the_ccr5_row_carries_sourced_terms_in_place_of_the_placeholder_and_keeps_its_zero_verdict():
    """RC2: the $100 / $30,000 x 0.1 / 0.5 QALY placeholder is replaced by the homozygote's sourced terms; the row's guideline no-change
    verdict (`not_valued_reason`) is untouched, so nothing prices the row into a total."""
    from econ.totals import health_economics as he
    t = he.IMMUNOGENETICS_ECONOMICS["CCR5"]
    assert (t["outcome_value"], t["prevalence"], t["qaly_gain"], t["cost"]) != (30_000, 0.10, 0.50, 100)
    assert t["qaly_gain"] == 6.20 and t["cost"] == 0 and 0.002 < t["prevalence"] < 0.004 and t["outcome_value"] > 229_800
    assert "PMID 25710311" in t["value_src"] and t["src"] == "Samson et al. (1996) Nature — CCR5-Δ32"
    (r,) = he._immunogenetics_findings({"available": True, "findings": [{"gene": "CCR5", "genotype": "32/32", "verdict": "x", "confidence": "high"}]})
    assert r["not_valued_reason"] and "PMID 25710311" in r["evidence"]


@pytest.mark.parametrize("gene", ["HFE", "PALB2", "MEFV", "GP9", "PRSS1"])
def test_each_no_model_gene_gets_a_labeled_cited_estimate_that_is_not_summed(gene):
    (e,) = re_.disease_estimates(gene, wtp=118_891.36, sex="m")
    assert e["genes"] == [gene] and e["label"] in (pl.CALCULATED_FROM_PUBLISHED, pl.CALCULATED_FROM_PUBLISHED) and e["value_usd"] == 0.0
    assert "PMID" in e["basis"] or "Swiss" in e["basis"] or "colchicine" in e["basis"]
    assert e["basis"].endswith("Not in any total") and e["flag"]


def test_the_hfe_estimate_makes_no_claim_the_sources_do_not_make():
    (e,) = re_.disease_estimates("HFE", wtp=118_891.36, sex=None)
    assert "PMID 19554541" in e["basis"] and "recommended for no one" not in e["basis"] and e["label"] == pl.CALCULATED_FROM_PUBLISHED


def test_a_hba2_estimate_needs_a_copy_number_row():
    assert not re_.disease_estimates("HBA2 CARRIER", wtp=118_891.36, sex=None)
    assert re_.disease_estimates("HBA2 TRIPLICATION", wtp=118_891.36, sex=None)


# ── an estimate reaches only the row it is about (the genome's other rows never lend their words) ─────────────────────────────────────────

def _one(kind_text: str, genes_text: str) -> list[dict]:
    (e,) = [x for x in re_.disease_estimates(genes_text, wtp=118_891.36, sex="m") if x["kind"] == kind_text]
    return [e]


def test_palb2_is_estimated_for_a_man_and_never_for_a_woman():
    kw = dict(pgx_unresolved=[], wtp=118_891.36)
    assert [e["kind"] for e in re_.build(**kw, sex="m", rows=[{"gene": "PALB2", "finding": "PALB2 pathogenic"}])] == ["palb2_male"]
    assert not re_.build(**kw, sex="f", rows=[{"gene": "PALB2", "finding": "PALB2 pathogenic"}])
    assert not re_.build(**kw, sex=None, rows=[{"gene": "PALB2", "finding": "PALB2 pathogenic"}])


def test_the_hfe_estimate_does_not_reach_a_reproductive_carrier_row():
    est = _one("hfe_modifier", "HFE")
    assert re_.shown_for({"gene": "HFE", "finding": "Hereditary Hemochromatosis (mild variant) carrier -- modifier_allele"}, est)
    assert re_.shown_for({"gene": "", "finding": "HFE carrier — heterozygote health"}, est)
    assert not re_.shown_for({"gene": "HFE", "finding": "HFE C282Y carrier — reproductive awareness"}, est)
    assert not re_.shown_for({"gene": "CFTR", "finding": "CFTR carrier — heterozygote health"}, est)


def test_the_hba2_triplication_estimate_does_not_reach_a_deletion_carrier():
    est = _one("hba2_triplication", "HBA2 TRIPLICATION")
    assert not re_.shown_for({"gene": "", "finding": "HBA2 carrier — heterozygote health"}, est)
    assert re_.shown_for({"gene": "HBA2", "finding": "HBA2 triplication (3 copies)"}, est)
    # a copy-number word in ANOTHER gene's row never makes the genome's HBA2 row a triplication
    built = re_.build(pgx_unresolved=[], wtp=118_891.36, sex="m",
                      rows=[{"gene": "HBA2", "finding": "HBA2 carrier"}, {"gene": "CYP2D6", "finding": "CYP2D6 copy number not assessed"}])
    assert not [e for e in built if e["kind"] == "hba2_triplication"]            # RC9: the alpha-thalassemia registry row (ped030) is shown for HBA2 now


def test_an_estimate_is_attached_only_to_a_row_with_no_other_figure_and_never_a_pointer_row(monkeypatch):
    """A valued-by-decision, reproductive or counted-elsewhere entry carries its one figure elsewhere: a second one would double count."""
    est = [{"kind": "prss1", "genes": ["PRSS1"], "label": pl.CALCULATED_FROM_PUBLISHED, "value_usd": 0.0, "text": "t", "basis": "b"}]
    mt = {"row_estimates": est}
    for state in (pv.VALUED_BY_DECISION, pv.REPRODUCTIVE, pv.COUNTED_ELSEWHERE, pv.ASSUMPTION_BASED):
        monkeypatch.setattr(pv, "entry_for", lambda r, m, model=None, state=state: {"finding": r["finding"], "state": state, "projected_value": None,
                                                                                    "shown_values": None})
        out = pv.projected_values({"findings_with_economics": [{"finding": "PRSS1 pathogenic", "gene": "PRSS1"}]}, mt)
        assert not out["entries"][0].get("shown_values"), state
    monkeypatch.setattr(pv, "entry_for", lambda r, m, model=None: {"finding": r["finding"], "state": pv.NO_MODEL_YET, "projected_value": None,
                                                                    "shown_values": None})
    out = pv.projected_values({"findings_with_economics": [{"finding": "PRSS1 pathogenic", "gene": "PRSS1"}]}, mt)
    assert out["entries"][0]["shown_values"][0]["estimate"] == "prss1"


def test_a_multiple_sclerosis_row_moves_only_the_labeled_projected_layer():
    """Measured: the MS cost row turns an MS MR row into a kept finding (scenario value, labeled, hypothetical); the row stays refused for the
    evidence total (its `not_valued_reason`), so only the projected layer gains its burden."""
    from econ.totals import health_economics as he
    ms = {"findings": [{"status": "ok", "exposure": "Vitamin D", "outcome": "Multiple Sclerosis", "outcome_relative_risk": 1.30, "exposure_z": -1.0,
                        "exposure_percentile": 20, "n_used": 6, "explanation": "e", "reference": "r", "mr_beta": 0.1, "mr_unit": "u",
                        "outcome_shift_log_or": 0.3}]}
    (row,) = he._mr_findings(ms)
    assert row["not_valued_reason"] and row["outcome_value"] == he.mr_attributable_burdens(ms)[0]["burden"] > 100


def _life_factor(age, rate=0.03):
    u, d = re_._remaining_life_discount(age, rate)
    return d / u


def test_phenoage_gets_a_labeled_association_value_from_the_acceleration_its_row_states():
    import math
    (younger,) = re_.phenoage_shown({"finding": re_.phenoage_label(-9.5, 52, 4.1, younger=True)}, 118_891.36)
    years = 9.5 * math.log(1.09) / 0.090165
    # D-A-110: discounted at the report's 3% over the remaining life table, like every other figure, and the line says so
    assert younger["label"] == pl.CALCULATED_FROM_PUBLISHED and 8.5 < years < 9.5
    assert younger["value_usd"] == pytest.approx(years * 118_891.36 * _life_factor(52), abs=0.01) and younger["value_usd"] < years * 118_891.36
    assert "discounted at 3%" in younger["text"] and "discounted at 3%" in younger["basis"] and "UNDISCOUNTED" not in younger["basis"]
    assert "association" in younger["flag"] and "no action is attached" in younger["basis"] and "Not in any total" in younger["basis"]
    (older,) = re_.phenoage_shown({"finding": re_.phenoage_label(3.2, 50, 2.0, younger=False)}, 118_891.36)
    assert older["value_usd"] < 0 and "fewer years" in older["text"] and abs(older["value_usd"]) < 3.2 * math.log(1.09) / 0.090165 * 118_891.36
    assert not re_.phenoage_shown({"finding": "Telomere length"}, 118_891.36)


def test_a_phenoage_row_with_no_age_says_undiscounted_on_its_line():
    (e,) = re_.phenoage_shown({"finding": "Biological age -9.5 yr — lower risk"}, 118_891.36)
    assert "UNDISCOUNTED" in e["basis"] and "discounted at" not in e["text"]


def test_a_phenoage_row_has_one_state_in_its_label_reason_and_estimate():
    """E-21: "value already banked" in the label, "not measured" in the reason and a printed lab-based value in the estimate were three states
    for one row. The producer writes one state phrase, the estimate reads it back, and the label says nothing about state."""
    from econ.totals import health_economics as he
    for state, phrase in (("PHENOAGE_UNAVAILABLE", re_.PHENOAGE_NOT_MEASURED), ("PHENOAGE_MEASURED", re_.PHENOAGE_INFORMATION_ONLY)):
        nm: list = []
        he._personal_aging_item({"accel": -9.5, "mortality_10yr_pct": 2.0, "chronological": 52.0, "provenance_status": state},
                                lambda *a, **k: None, nm)
        (row,) = nm
        assert "banked" not in row["finding"] and "measured" not in row["finding"].lower() and row["finding"].startswith("Biological age -9.5 yr at 52")
        assert row["reason"].startswith(phrase) and row["decision"] in ("Reported, not valued.", "No action indicated.")
        (est,) = re_.phenoage_shown({"finding": row["finding"], "not_valued_reason": row["reason"]}, 118_891.36)
        assert ("not a measurement" in est["text"]) is (state == "PHENOAGE_UNAVAILABLE")
        assert ("were not measured" in est["basis"]) is (state == "PHENOAGE_UNAVAILABLE")


def test_phenoage_is_attached_only_beside_a_row_with_no_model(monkeypatch):
    for state, expect in ((pv.NO_MODEL_YET, True), (pv.VALUED_BY_DECISION, False)):
        monkeypatch.setattr(pv, "entry_for", lambda r, m, model=None, state=state: {"finding": r["finding"], "state": state, "projected_value": None,
                                                                                   "shown_values": None})
        out = pv.projected_values({"findings_with_economics": [{"finding": "Biological age -9.5 yr at 52 — lower risk"}]}, {"wtp": 118_891.36})
        assert bool(out["entries"][0].get("shown_values")) is expect


def test_nudt15_is_priced_through_the_curated_thiopurine_tree_and_says_the_effect_is_borrowed():
    from econ.totals.health_economics import PGX_ECONOMICS
    t = PGX_ECONOMICS["NUDT15"]
    e = re_.nudt15_estimate(wtp=118_891.36)
    assert e["label"] == pl.CALCULATED_FROM_PUBLISHED and e["value_usd"] == pytest.approx(t["p_rx"] * t["p_adr"] * t["rrr"] * t["adr_cost"], abs=0.01)
    assert "borrowed" in e["basis"] and "PMID 26072396" in e["basis"] and e["flag"] == "effect borrowed from TPMT"
    row = {"gene": "NUDT15", "finding": "NUDT15 Intermediate Metabolizer (IM) (thiopurines (azathioprine / 6-MP))"}
    assert [x["estimate"] for x in re_.shown_for(row, [e])] == ["nudt15_thiopurine"]
    assert not re_.shown_for({"gene": "TPMT", "finding": "TPMT Intermediate Metabolizer (thiopurines)"}, [e])
    kw = dict(pgx_unresolved=[], wtp=118_891.36, sex="m")
    assert [x["kind"] for x in re_.build(**kw, rows=[row])] == ["nudt15_thiopurine"]


def test_a_filaggrin_carrier_gets_a_cited_burden_range_and_no_second_generic_figure():
    e = re_.flg_estimate(wtp=118_891.36)
    assert e["label"] == pl.CALCULATED_FROM_PUBLISHED and "PMID 19501237" in e["basis"] and "weak cost input" in e["flag"] and "range from" in e["text"]
    low, high = (float(x.replace(",", "")) for x in re.findall(r"\$([\d,]+)", e["text"])[1:3])
    assert low < e["value_usd"] < high
    for name in ("Atopic Dermatitis / Ichthyosis Vulgaris (filaggrin deficiency) carrier -- dominant_risk_het", "FLG pathogenic (ClinVar, uncertain inheritance)"):
        got = re_.shown_for({"gene": "FLG", "finding": name}, [e], 118_891.36)
        assert [x["estimate"] for x in got] == ["flg_carrier"], name          # one figure per finding: no generic class estimate beside it
    assert not re_.shown_for({"gene": "FLG2", "finding": "FLG2 carrier"}, [e])


def test_a_gene_specific_published_estimate_is_shown_before_the_generic_default_d_a_102(monkeypatch):
    """D-A-102: the generic unanchored-variant default (`_excluded_shown`) won the `or`, so the PRSS1 and GP9 published estimates were computed
    and never attached. The gene's own estimate now comes first and the generic default stays beside it as context."""
    generic = {"label": pl.CALCULATED_FROM_PUBLISHED, "estimate": "unanchored_variant", "value_usd": 90.0, "text": "generic default", "basis": "b"}
    est = [{"kind": "prss1", "genes": ["PRSS1"], "label": pl.CALCULATED_FROM_PUBLISHED, "value_usd": 0.0, "text": "published penetrance", "basis": "b"}]
    mt = {"row_estimates": est, "excluded": [{"label": "PRSS1 pathogenic (ClinVar, uncertain inheritance)", "shown_values": [generic]}]}
    monkeypatch.setattr(pv, "entry_for", lambda r, m, model=None: {"finding": r["finding"], "state": pv.NO_MODEL_YET, "projected_value": None,
                                                                    "shown_values": None})
    out = pv.projected_values({"findings_with_economics": [{"finding": "PRSS1 pathogenic (ClinVar, uncertain inheritance)", "gene": "PRSS1"}]}, mt)
    assert [v.get("estimate") for v in out["entries"][0]["shown_values"]] == ["prss1", "unanchored_variant"]
    mt["excluded"] = []                                                                  # no generic default: the gene's own estimate alone
    out = pv.projected_values({"findings_with_economics": [{"finding": "PRSS1 pathogenic", "gene": "PRSS1"}]}, mt)
    assert [v.get("estimate") for v in out["entries"][0]["shown_values"]] == ["prss1"]


def test_the_hla_estimate_counts_the_life_years_of_the_deaths_it_avoids_and_values_the_qalys_d_a_104():
    """D-A-104: the row printed one death avoided per N carriers beside a QALY that counted only one month in the SJS/TEN state; the deaths' life-years
    were left out and the QALY gain was not monetized. Now: q >= deaths x 1 QALY, the deaths carry their discounted remaining life, and the figure is
    the admission avoided, less the alternative drug, plus q at the willingness to pay."""
    wtp = 118_891.36
    e = re_.hla_a3101_estimate(wtp=wtp)
    month_only = e["deaths_avoided_per_carrier"] / 0.194 * (0.94 - 0.31) / 12.0
    assert e["qaly"] >= e["deaths_avoided_per_carrier"] * 1.0 and e["qaly"] > month_only
    assert e["qaly_from_deaths_avoided"] == pytest.approx(e["qaly"] - month_only, abs=2e-5)
    d_risk = 0.0007 * 33.9 - 0.0007
    assert e["value_usd"] == pytest.approx(d_risk * 58_954.0 - (37.8 - 7.03) * 12.0 + e["qaly"] * wtp, abs=1.0)
    assert "plus" in e["text"] and "willingness to pay" in e["text"] and "assumption" in e["basis"] and e["flag"] == "value if carbamazepine is started"


def test_the_tacrolimus_chance_counts_every_solid_organ_transplant_d_a_105():
    """D-A-105: the ten-year chance of facing the decision counted kidney transplants only (28,142), though tacrolimus is the maintenance drug after
    liver, heart, lung and pancreas transplants too. It now uses the OPTN/SRTR 2023 total (over 45,000)."""
    e = re_.tacrolimus_estimate(wtp=118_891.36)
    p10 = 1.0 - (1.0 - 45_000 / 267_010_990) ** 10
    assert f"{p10:.2%}" in e["text"] and "solid-organ transplant" in e["text"] and "kidney transplant (" not in e["text"]
    assert "any solid organ" in e["basis"] and "28,142" in e["basis"] and "OPTN/SRTR 2023" in e["basis"] and e["value_usd"] == 0.0


def test_no_disease_model_of_its_own_is_a_missing_model_not_insufficient_evidence_d_a_114():
    from econ.qualification.monetization_state import ZERO_REASON, State, classify_exclusion
    st = classify_exclusion({"reason": "no disease model of its own yet (a labeled calculated value is shown beside this row)"})
    assert st is State.HYPOTHETICAL_NO_MODEL and ZERO_REASON[st] == "MODEL_NOT_IMPLEMENTED"


def test_the_hfe_row_prices_the_iron_panel_and_reads_the_labs_supplied_d_a_122():
    """D-A-122: the HFE row said "the panel's price was not found" (iron, binding capacity and ferritin are on the CMS fee schedule) and that a
    compound heterozygote with high ferritin "is not priced" although labs were supplied and not read."""
    assert round(re_.IRON_PANEL_USD, 2) == 28.84
    (none,) = re_.disease_estimates("HFE", wtp=118_891.36, sex="m")
    assert "$28.84" in none["basis"] and "83540" in none["basis"] and "price was not found" not in none["basis"] and "no ferritin was supplied" in none["basis"]
    (hi,) = re_.disease_estimates("HFE", wtp=118_891.36, sex="m", labs={"ferritin": 450, "transferrin_sat": 60})
    assert "ferritin 450 ng/mL and transferrin saturation 60%" in hi["basis"] and "is not excluded and is not priced" in hi["basis"]
    (lo,) = re_.disease_estimates("HFE", wtp=118_891.36, sex="f", labs={"ferritin": 90})
    assert "ferritin 90 ng/mL" in lo["basis"] and "no iron-overload case is indicated" in lo["basis"]
    (wm,) = re_.disease_estimates("HFE", wtp=118_891.36, sex="f", labs={"ferritin": 250, "transferrin_sat": 50})
    assert "over 200" in wm["basis"] and "is not excluded" in wm["basis"]                 # the threshold is the woman's


def test_the_partner_panel_is_priced_from_the_us_fee_schedule_not_a_converted_foreign_cost_d_a_122():
    """The project's rule (2026-10-15): a US price first. A recessive condition with no gene-specific partner test takes CMS CPT 81443 (2026), not the
    converted Australian panel cost."""
    from econ.pathways.reproductive import reproductive_risk_costs as rc
    price, what, basis, assumed = rc._test_cost("MEFV", "recessive")
    assert price == 2448.56 and "expanded panel" in what and "CPT 81443" in basis and "2026" in basis and assumed is False
    assert "Schofield" not in basis and "AUD" not in basis


def test_a_scenario_figure_is_reproduced_from_its_printed_inputs_line_d_a_123():
    """D-A-123: the Inputs line printed the outcome, QALY, chance and cost of acting, but the figure also applies the marginal-cost share, the midpoint
    discount and the category adherence, so the printed inputs reproduced none of the scenario figures. Now the line prints them and the figure is
    recomputed from the line, within rounding."""
    import re as _re

    from econ.totals.health_economics import curated_projection
    from report import economic_opportunity as EO
    row = {"finding": "Opioid response", "curated_outcome_value": 25_000.0, "curated_qaly_gain": 0.6, "prevalence": 0.12,
           "intervention_cost": 200.0, "category": "Neurochemistry"}
    terms = curated_projection(row)
    entry = {"finding": "Opioid response", "state": pv.ASSUMPTION_BASED, "projected_value": float(terms["net"]), "projected_terms": terms,
             "assumptions": [], "why": "", "pointer": "", "source": "src", "sound_value": None, "sound_text": "", "gene": "OPRM1", "category": "Neurochemistry"}
    rows = EO.appraisal_parts([], None, {"entries": [entry], "total": {"value": 0.0}})["findings_rows"]
    text = _re.sub(r"<[^>]+>", " ", " ".join(rows))
    line = _re.search(r"Inputs: ([^|]*?)(?:Source:|$)", text, _re.S).group(1)
    num = lambda pat: float(_re.search(pat + r" ([\d.]+)", line).group(1))        # noqa: E731
    chance, outcome, qaly, cost = (num(r"chance it arises \(curated prevalence\)"), num(r"outcome if it occurs \(USD\)"),
                                   num(r"QALY gain if it occurs"), num(r"cost of acting \(USD\)"))
    share, disc, adh = num("marginal-cost share"), num("midpoint discount"), num("adherence")
    per_qaly = float(_re.search(r"\$([\d,]+) per QALY", line).group(1).replace(",", ""))
    net = (outcome * chance * share * disc * adh) + (qaly * chance * per_qaly * disc * adh) - cost * adh
    assert abs(net - terms["net"]) <= 2.0 and abs(net - entry["projected_value"]) <= 2.0
