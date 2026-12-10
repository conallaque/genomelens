# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""PMS2 / MSH6 colonoscopy surveillance, lifetime per carrier identified
(2026-09-26 adjudication: docs/public_demo/LYNCH_PMS2_MSH6_ADJUDICATION_2026-09-26.md).

The ten-year pool is replaced for these genes by a model whose no-surveillance
risk and surveillance effect come from one source's joint fit (Kang 2022),
valued per case with the US model's case fatality (Kastrinos 2021) and the
same source's stage shift. Checked here against an independent computation,
not against its own output.
"""
import math

import pytest

from econ import lynch_surveillance as LS
from econ import modeled_total as MT
from econ.parameters import params as ep

WTP = float(ep.value("wtp_per_qaly"))   # 2026 dollars (D-038); was a literal 100,000


def _row(gene):
    return {"kind": "coi", "gene": gene, "label": f"{gene} Lynch syndrome variant",
            "coi_key": "Colorectal", "condition": "Colorectal", "econ_inert": False,
            "clinical_state": "", "penetrance_basis": "gene_specific",
            "rrr_basis": "gene_specific", "p_event": 0.2, "rrr": 0.413,
            "intervention": 3000.0, "qaly_loss": 2.5}


def _independent_cases(gene, sex, age, hr, steps_per_year=12):
    """Cases of first CRC to 80, none vs surveilled, by MONTHLY steps and
    exact piecewise-constant hazard between the printed points: a second
    implementation of the same definition."""
    pts = [(20.0, 0.0)] + [(float(a), -math.log(1 - f)) for a, f in LS.KANG_NONE[(gene, sex)]]

    def H(x):
        for (a0, h0), (a1, h1) in zip(pts, pts[1:]):
            if a0 <= x <= a1:
                return h0 + (h1 - h0) * (x - a0) / (a1 - a0)
        return pts[-1][1]
    o = LS.OPTIMAL[gene]
    first = max(age, o.start_age)
    last = first + o.interval_years * math.floor((75 - first) / o.interval_years)
    cov = (first, min(80.0, last + o.interval_years))
    lx = LS.LX_US2024
    alive = lambda t: (lx[int(t)] + (t - int(t)) * (lx[min(int(t) + 1, 85)] - lx[int(t)])) / lx[age]
    s0 = s1 = 1.0
    c0 = c1 = 0.0
    n = int((80 - age) * steps_per_year)
    for k in range(n):
        t, t1 = age + k / steps_per_year, age + (k + 1) / steps_per_year
        h = H(t1) - H(t)
        h1 = h * (hr if cov[0] <= t < cov[1] else 1.0)
        a = alive(t + 0.5 / steps_per_year)
        c0 += s0 * (1 - math.exp(-h)) * a
        c1 += s1 * (1 - math.exp(-h1)) * a
        s0 *= math.exp(-h)
        s1 *= math.exp(-h1)
    return c0, c1


@pytest.mark.parametrize("gene,sex", [("PMS2", "male"), ("PMS2", "female"),
                                      ("MSH6", "male"), ("MSH6", "female")])
def test_cases_agree_with_an_independent_monthly_computation(gene, sex):
    r = LS.lifetime_value(gene, sex, 45.0, qale=MT.qale_at, cost_per_case=120_000.0,
                          marginal_cost_fraction=0.6, adherence=0.65)
    c0, c1 = _independent_cases(gene, sex, 45.0, r["hr"])
    assert r["cases_none"] == pytest.approx(c0, rel=0.02)
    assert r["cases_surveilled"] == pytest.approx(c1, rel=0.02)
    assert r["cases_averted_adherent"] == pytest.approx(c0 - c1, rel=0.04)


def test_the_remaining_risk_is_the_printed_curve_conditional_on_age():
    # no background mortality: 1 - (1 - F(80)) / (1 - F(45)), F(45) from the
    # constant-hazard band between the printed 1% at 40 and 3% at 50
    h45 = 0.5 * (-math.log(0.99) - math.log(0.97))
    want = 1 - (1 - 0.13) / math.exp(-h45)
    got = 1 - math.exp(-(LS._cum_hazard(LS.KANG_NONE[("PMS2", "male")], 80)
                         - LS._cum_hazard(LS.KANG_NONE[("PMS2", "male")], 45)))
    assert got == pytest.approx(want, rel=1e-9)
    assert 0.11 < want < 0.115


def test_hazard_ratios_follow_the_source_rule():
    assert LS.hazard_ratio("PMS2", 3) == 0.587
    assert LS.hazard_ratio("MSH2", 2) == 0.535
    assert LS.hazard_ratio("MLH1", 1) == 0.487
    # the pool anchors carry the same effect, cited; PMS2's is the source's
    # own assumption and says so
    from econ.gene_anchors import GENE_ANCHORS
    for g, want in (("MLH1", 0.513), ("MSH2", 0.465), ("MSH6", 0.413), ("PMS2", 0.413)):
        assert GENE_ANCHORS[g]["rrr"] == pytest.approx(want)
    assert MT.VERIFIED_ANCHOR_FIELDS[("MSH6", "rrr")][0] == MT.TIER_DERIVED
    assert MT.VERIFIED_ANCHOR_FIELDS[("PMS2", "rrr")][0] == MT.TIER_ASSUMPTION
    assert "35809086" in MT.VERIFIED_ANCHOR_FIELDS[("PMS2", "rrr")][1]


def test_stage_shift_uses_the_printed_mixes_net_of_background_survival():
    os_none = sum(m * o for m, o in zip(LS.STAGE_MIX_NONE, LS.OS5_LYNCH))
    os_surv = sum(m * o for m, o in zip(LS.STAGE_MIX_SURVEILLED, LS.OS5_LYNCH))
    assert os_none == pytest.approx(0.6207, abs=1e-4)
    assert os_surv == pytest.approx(0.7854, abs=1e-4)
    bg = LS.LX_US2024[50] / LS.LX_US2024[45]
    assert LS.crc_death_risk(45, False) == pytest.approx(1 - os_none / bg, rel=1e-9)
    assert LS.crc_death_risk(45, True) < LS.crc_death_risk(45, False)


# every lifetime row is modeled since 2026-09-28: surveillance is valued
# against NO surveillance, not the average-risk screening an identified
# carrier would otherwise receive (lynch_surveillance.UNRESOLVED["comparator"]).
# No published model of identification against no identification exists for MSH6 or PMS2 (Guzauskas 2022 and Bennette 2015 are applied to
# MLH1 and MSH2 only), so this model is the primary, labeled hypothetical; Kastrinos 2021 compares schedules among known carriers and is
# carried beside it, never as its value (final correction round, 2026-10-23).
# DEFAULT / ASSUMPTION since decision D-045 (was EXPECTED / MODELED): the averted treatment cost is scaled by the marginal-cost
# fraction, retiered to `assumption` because its cited chapter prints no ratio; the row's sign rests on it. Same row, same value.
@pytest.mark.parametrize("gene,sex,status", [
    ("PMS2", "male", MT.STATUS_DEFAULT), ("PMS2", "female", MT.STATUS_DEFAULT),
    ("MSH6", "male", MT.STATUS_DEFAULT), ("MSH6", "female", MT.STATUS_DEFAULT)])
def test_the_colorectal_finding_is_priced_once_by_its_lifetime_row(gene, sex, status):
    out = MT.build(disease_rows=[_row(gene)], fwe_rows=[], pgx_table={},
                   evidence_haircut=lambda c: 1.0, wtp=WTP, test_cost=599.0,
                   sex=sex, age=45)
    (d,) = [x for x in out["decisions"] if x["decision_key"] == "colorectal_surveillance"]
    assert d["decision"] == f"carrier_lynch_{gene.lower()}_{sex}"
    assert not out["conditions"], "the ten-year pool no longer prices it"
    assert d["status"] == status
    assert d["model_basis"] == "HYPOTHETICAL" and d["age_basis"]["class"] == "RECOMPUTED"
    assert "comparator: no surveillance" in {i["name"] for i in d["inputs"]}
    # the row names every input it rests on
    names = {i["name"] for i in d["inputs"]}
    assert {"first-CRC risk to 80 without surveillance", "case fatality without surveillance",
            "colonoscopy with polypectomy, 2019 Medicare",
            "adherence to the protocol, identified Lynch carriers"} <= names
    # the value is the model's, at the person's age
    inc, mort = LS.KASTRINOS_NONE[gene]
    r = LS.lifetime_value(gene, sex, 45.0, qale=MT.qale_at, case_fatality=round(mort / inc, 4),
                          # D-039: the averted treatment cost is restated from its source's 2019 price year (Mariotto 2020)
                          cost_per_case=120_000.0 * MT.price_factor(2019), marginal_cost_fraction=0.6,
                          adherence=LS.lynch_adherence(gene),
                          # D-038: the 2019 Medicare scope price is restated to the price year
                          scope_cost_factor=MT.price_factor(2019))
    assert LS.lynch_adherence(gene) == pytest.approx(0.906 * 0.903, abs=1e-4)  # Kang Table S8
    disclosure = 345.0 * MT.price_factor(2013)
    assert d["nmb"] == pytest.approx(WTP * r["dqaly"] - r["dcost"] - disclosure, abs=0.02)
    # the high scenario: shown on the decision, never in a total, and (final correction, audit F5) never in the "defensible" uplift:
    # its effect estimate carries five biases toward a larger effect, so it is an upper bound and not a defensible alternative
    assert d["scenario_value"] > d["nmb"] and "five biases" in d["scenario_not_defensible"]
    sh = out["scenario_high"]
    assert not [c for c in sh["components"] if "colorectal_surveillance" in c["decision"] and c["kind"] == MT.ROLE_SCENARIO]
    rec = next(r for r in out["selection"] if r["decision_key"] == "colorectal_surveillance")
    assert any(c["role"] == MT.ROLE_SCENARIO and c.get("not_defensible") for c in rec["considered"])
    # Kastrinos 2021 is carried beside the decision as the secondary published-strategy comparison, never as its value or in a total
    cmp_ = d["published_strategy_comparison"]
    assert cmp_["label"] == "Secondary published-strategy comparison" and cmp_["in_totals"] is False and cmp_["gene"] == gene
    assert cmp_["comparisons"][1]["nmb_at_wtp"] != pytest.approx(d["nmb"], abs=1.0)


def test_a_sex_paired_row_does_not_list_the_finding_as_unpriced():
    out, excluded, routed, _ = MT.carrier_rows([_row("PMS2")], wtp=WTP, sex="female", age=45)
    assert "carrier_lynch_pms2_female" in {x["decision"] for x in out}
    assert not excluded


def test_no_surveillance_value_after_75():
    out = MT.build(disease_rows=[_row("PMS2")], fwe_rows=[], pgx_table={},
                   evidence_haircut=lambda c: 1.0, wtp=WTP, test_cost=599.0,
                   sex="male", age=78)
    assert not [x for x in out["decisions"] if x["decision_key"] == "colorectal_surveillance"]


def test_the_ten_year_check_is_the_same_model_on_a_shorter_window():
    kw = dict(qale=MT.qale_at, case_fatality=0.18, cost_per_case=120_000.0,
              marginal_cost_fraction=0.6, adherence=0.65)
    full = LS.lifetime_value("PMS2", "male", 45.0, **kw)
    ten = LS.lifetime_value("PMS2", "male", 45.0, end_age=55.0, **kw)
    assert ten["n_scopes"] == 4 and full["n_scopes"] == 11   # 45,48,51,54 / to 75
    assert ten["cases_none"] < full["cases_none"]


def test_gynecologic_and_colorectal_rows_are_separate_scenario_families():
    out = MT.build(disease_rows=[_row("PMS2")], fwe_rows=[], pgx_table={},
                   evidence_haircut=lambda c: 1.0, wtp=WTP, test_cost=599.0,
                   sex="female", age=45)
    # two decisions, two records: the colorectal row's scenario never absorbs
    # the gynecologic row (and the gynecologic row has no alternative)
    recs = {r["decision_key"]: r for r in out["selection"]}
    assert {"colorectal_surveillance", "gynecologic_risk_reduction"} <= set(recs)
    fams = {c["decision"] for c in out["scenario_high"]["components"]}
    assert fams == {"colorectal_surveillance"}

