# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Hereditary hemochromatosis (HFE C282Y/C282Y), the pediatric registry's 111th condition (2026-10-13), and the carrier-couple value."""
from __future__ import annotations

import contextlib
import io
import json
import pathlib

import pytest

from econ import hfe_degraaff2017 as DG
from econ import pediatric_models as PM
from econ import pediatric_models_hh as HH
from econ import reproductive_value as RV
from risk import pediatric_registry as pr

ROOT = pathlib.Path(__file__).resolve().parents[2]
REG = pr.load()
ROW = next(c for c in REG["conditions"] if c["id"] == "ped111")
C282Y = ("6", 26092913, "G", "A")


def _decisions(variants, sex, age):
    from econ import health_economics as he, value_of_information as voi
    from risk.clinical_variants import _classify
    with contextlib.redirect_stdout(io.StringIO()):
        cvr = _classify(variants, 1000, sex)
        econ = he.analyze_health_economics({}, None, clinical_variants_result=cvr, person={"sex": sex, "age": age})
        mt = voi.analyze_value_of_information(econ, cvr, None, input_type="wgs", n_mc=40, seed=1, person={"sex": sex, "age": age})["modeled_total"]
    return ({d["decision"]: d for d in mt.get("decisions") or ()}, [(e.get("label"), e.get("reason")) for e in mt.get("excluded") or ()])


def _v(pos_ref_alt, zyg="homozygous", cond="Hereditary_hemochromatosis"):
    ch, pos, ref, alt = pos_ref_alt
    return {"chrom": ch, "pos": pos, "ref": ref, "alt": alt, "gene": "HFE", "condition": cond, "significance": "Pathogenic", "stars": 3, "vc": "SNV",
            "is_vus": False, "zygosity": zyg, "mc": "missense_variant"}


def test_the_registry_row_is_a_priced_boys_only_recessive_row_gated_on_c282y():
    k = ROW["calculation"]
    assert ROW["original_rank"] == 111 and ROW["genes"] == ["HFE"] and k["status"] == "modeled" and k["inheritance"] == "AR"
    assert k["sex"] == "male" and "girl" in k["other_sex_reason"]
    assert k["allele_include"] == [HH.C282Y] and set(k["allele_exclude"]) == {HH.H63D, HH.S65C}
    assert k["claims_pending"] is True and k["decision_key"] == "hfe_venesection"
    assert pr.problems(REG) == []


def test_every_parameter_of_the_row_carries_a_source_or_says_what_was_searched():
    for name, a in PM.MODELS["hfe"][1].items():
        assert a["tier"] in ("published", "derived", "proxy_published", "assumption"), name
        assert a["basis"], name
        if a["tier"] != "assumption":
            assert "PMID" in a["basis"] or "[web:" in a["basis"], name
    assumed = {n for n, a in PM.MODELS["hfe"][1].items() if a["tier"] == "assumption"}
    assert assumed == {"disc", "calib", "visits_yr", "horizon", "c_c3_year"}   # p_child_retain left it 2026-10-30: a published proxy
    # the retention figure is a proxy, and its basis says no study follows these children
    assert PM.MODELS["hfe"][1]["p_child_retain"]["tier"] == "proxy_published"
    assert "no study follows children" in PM.MODELS["hfe"][1]["p_child_retain"]["basis"]


def test_the_value_is_the_replication_at_3_percent_discounted_to_birth():
    p = PM.restate(PM.MODELS["hfe"][1])
    assert DG.per_identified_qaly("male", 30) == pytest.approx(1.5721, abs=1e-4)             # the replication's own default is untouched
    assert DG.per_identified_qaly("male", 30, "yearly", 0.03, 30) == pytest.approx(1.0872, abs=1e-4)
    gain, sy = HH._gain(p)
    assert gain == pytest.approx(1.0872, abs=1e-4)
    q, c = HH.hh(p)
    assert q == pytest.approx(0.688 * 0.38 * gain, rel=1e-6)                                   # retained: labs 68.8% x childhood retention 0.38 (0.5 before 2026-10-30)
    assert ROW["calculation"]["outputs"]["incremental_qaly"] == pytest.approx(q, abs=1e-4)
    assert ROW["calculation"]["outputs"]["payer_cost"] == pytest.approx(c, abs=0.01)
    assert sum(sy["treated"]) > 0 and sy["untreated"][3] > sy["treated"][3]                    # less organ damage when identified


def test_the_scenarios_order_as_the_evidence_does():
    s = PM.run()["hfe"]["scenarios"]
    base = PM.run()["hfe"]["qaly_per_carrier"]
    cal_h = s["penetrance-calibrated to HealthIron (28.4% over the model's 84.8%)"]["qaly"]
    cal_u = s["penetrance-calibrated to UK Biobank (38.3% over the model's 84.8%)"]["qaly"]
    flat = s["survival gain only (utilities equal)"]["qaly"]
    assert flat < cal_h < cal_u < base and s["dropouts never resume"]["qaly"] < base and s["monitoring starts at 40"]["qaly"] < base
    assert PM.MODELS["hfe"][1]["calib"]["tier"] == "assumption" and HH.CALIBRATION == pytest.approx(0.335)


def test_a_boy_with_two_c282y_alleles_is_priced_by_the_new_row_and_a_girl_is_refused():
    boy, _ = _decisions([_v(C282Y)], "male", 0.0)
    assert "carrier_ped_ped111" in boy and "carrier_hh_male" not in boy
    # the decision prices the registry's QALY rounded to 4 places, which alone moves QALY x 100,000 by up to $5
    assert boy["carrier_ped_ped111"]["nmb"] == pytest.approx(ROW["calculation"]["outputs"]["net_monetary_benefit"], abs=6)
    assert "carrier_ped_ped111" in _decisions([_v(C282Y)], "male", 5.0)[0]
    girl, excluded = _decisions([_v(C282Y)], "female", 0.0)
    assert not girl and any("girl" in (r or "") for _l, r in excluded)


def test_an_adult_man_keeps_the_adult_value_and_is_not_booked_twice():
    adult, _ = _decisions([_v(C282Y)], "male", 35.0)
    assert set(adult) == {"carrier_hh_male"} and adult["carrier_hh_male"]["nmb"] > 100_000
    assert not _decisions([_v(C282Y)], "female", 35.0)[0]


def test_other_hfe_genotypes_are_not_priced():
    h63d = ("6", 26090951, "C", "G")
    assert not _decisions([_v(C282Y, "heterozygous")], "male", 0.0)[0]                        # a carrier
    assert not _decisions([_v(h63d)], "male", 0.0)[0]                                          # H63D homozygote
    assert not _decisions([_v(C282Y, "heterozygous"), _v(h63d, "heterozygous")], "male", 0.0)[0]   # C282Y/H63D compound heterozygote


def test_the_carrier_couple_value_replaces_the_averted_birth_placeholder():
    r = RV.value_carrier_findings(["HFE"], ancestry="European")
    f = r["findings"][0]
    row = ROW["calculation"]["outputs"]
    assert f["pathway"] == "monitor" and f["avert_cost_blocker"] == "" and f["avert_cost"] is None and f["p_avert_given_screened"] is None
    assert f["p_partner_carrier"] == 0.11 and f["p_affected_child"] == pytest.approx(0.11 * 0.25 * 0.5)
    assert f["expected_qaly"] == pytest.approx(f["p_affected_child"] * row["incremental_qaly"], abs=1e-5)
    assert f["expected_cost_averted"] == pytest.approx(-f["p_affected_child"] * row["payer_cost"], abs=0.01)
    assert f["partner_screen_cost"] == 65.36 and f["nmb"] == pytest.approx(f["gross_benefit"] - 65.36, abs=0.01)
    assert r["total_nmb"] == pytest.approx(f["nmb"]) and r["why_no_total"] == ""        # a monitored finding has no averting cost, so a net figure exists
    assert "ped111" in f["outcome_basis"] and f["src"] and "boys only" in f["p_valued_sex_basis"]


def test_the_couple_value_follows_the_ancestry_of_the_carrier_frequency():
    nmb = {a: RV.value_carrier_findings(["HFE"], ancestry=a)["findings"][0]["nmb"] for a in ("European", "African American", "East Asian")}
    assert nmb["European"] > nmb["African American"] > 0 > nmb["East Asian"]                 # a partner test does not pay where the carrier frequency is 0.1%


def test_a_mixed_arm_totals_its_findings_and_has_no_total_when_any_has_no_figure(monkeypatch):
    """A monitored finding and an averted-birth finding sum to a total now that the averting price is registered; with no price registered the averted-birth finding has no net figure, so the
    arm has no total, because a sum cannot be partial and still be called a total."""
    r = RV.value_carrier_findings(["HFE", "CFTR"])
    by = {f["gene"]: f for f in r["findings"]}
    assert by["HFE"]["nmb"] is not None and by["CFTR"]["nmb"] is not None
    assert r["total_nmb"] == pytest.approx(by["HFE"]["nmb"] + by["CFTR"]["nmb"], abs=0.02)
    assert by["CFTR"]["pathway"] == "avert_birth" and by["CFTR"]["avert_cost_blocker"] == ""
    monkeypatch.setattr(RV, "AVERT_COST_USD", None)
    r = RV.value_carrier_findings(["HFE", "CFTR"])
    by = {f["gene"]: f for f in r["findings"]}
    assert by["HFE"]["nmb"] is not None and by["CFTR"]["nmb"] is None and r["total_nmb"] is None
    assert by["CFTR"]["avert_cost_blocker"]


def test_the_report_cell_shows_the_monitored_value_per_pregnancy():
    from report.renderers import _repro_gene_cell
    r = RV.value_carrier_findings(["HFE"])
    cell = _repro_gene_cell(r, r["findings"][0])
    assert "per pregnancy" in cell and cell.startswith("$")


def test_the_inputs_file_is_vendored_with_its_verification():
    d = json.loads((ROOT / "docs" / "research" / "pediatric" / "hh" / "hh_inputs.json").read_text(encoding="utf-8"))
    assert d["meta"]["created"] == "2026-10-13" and len(d["pmid_verification"]) >= 60
    ids = {x["id"] for g in d["parameters"].values() for x in g}
    assert {"UPT-05", "PEN-14", "CST-10", "MGT-06", "TRT-02", "UPT-09"} <= ids
