# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""X-linked Alport (COL4A5) research-tier pathway.

SYNTHETIC TEST FIXTURE -- NOT A REAL PERSON. Hand-written candidate rows; no
genome is involved. Test ages are a generic grid.
"""
from __future__ import annotations

import math

import pytest

from econ import alport_pathway as ap
from econ import modeled_total as MT
from econ import value_of_information as voi
from risk import clinical_variants as cv

WTP = 1e5
TS = ap.PARAMS["age_usual_care_start"].value


def _finding(gene="COL4A5", zyg="hemizygous"):
    return {"chrom": "X", "pos": 100, "ref": "C", "alt": "T", "gene": gene,
            "condition": "Alport syndrome", "sig": "Pathogenic",
            "significance": "Pathogenic", "stars": 2, "vc": "snv", "is_vus": 0,
            "zygosity": zyg, "allele_fraction": None, "depth": None}


def _mt(sex, age, zyg="hemizygous", gene="COL4A5", current=()):
    r = cv._classify([_finding(gene, zyg)], 1, sex)
    r["available"] = True
    return MT.build(disease_rows=[], fwe_rows=[], pgx_table={},
                    evidence_haircut=lambda c: 1.0, wtp=WTP, test_cost=599.0,
                    alt_wtp=None, sex=sex, age=age,
                    carrier_candidates=voi._xlinked_candidates(r),
                    current_drugs=list(current))


def _alport(out):
    return [d for d in out["decisions"] if d["decision"] == "carrier_xl_alport_early_raas"]


# ── hand recomputation: the same specification, coded independently ─────────

def _independent(age0, *, hr=1.0, early=False, structure="progression", shift=None):
    """Annual cycles written from the specification in the module docstring,
    with plain lists; no call into econ.alport_pathway's cycle function.

    Usual care: the Weibull hazard (treated from the proteinuria stage already).
    Early, progression: the boy reaches proteinuria later by
    (ts - a0) * (hr ** (-1/kp) - 1) and kidney failure is delayed by the same
    amount. Early, window: the hazard x hr only until ts."""
    P = {k: v.value for k, v in ap.PARAMS.items()}
    k, kp, med = P["weibull_shape"], P["weibull_shape_progression"], \
        P["median_age_kidney_failure_usual_care"]
    w, r, ts = P["share_transplanted"], P["discount_rate"], P["age_usual_care_start"]
    lam = med / math.log(2) ** (1 / k)
    H = lambda x: (max(x, 0.0) / lam) ** k                       # noqa: E731
    delay = 0.0
    if early and shift is not None:
        delay = shift
    elif early and structure == "progression" and age0 < ts:
        delay = (ts - age0) * (hr ** (-1 / kp) - 1)
    if not early:
        Hc = H
    elif shift is None and structure == "window":
        Hc = lambda x: hr * H(x) if x <= ts else hr * H(ts) + H(x) - H(ts)  # noqa: E731
    else:
        Hc = lambda x: H(x - delay)                              # noqa: E731
    mx = ap.mx_male()
    u_f = w * P["utility_transplant"] + (1 - w) * P["utility_dialysis"]
    c_f = w * P["cost_transplant_year"] + (1 - w) * P["cost_dialysis_year"]
    m_f = w * P["mortality_transplant_year"] + (1 - w) * P["mortality_dialysis_year"]
    c_pre = P["cost_pre_failure_year"] * ap.RESTATE_TO_2022["cost_pre_failure_year"]
    pre, post = [1.0], [0.0]
    q = cost = 0.0
    for i, a in enumerate(range(int(age0), 100)):
        pf = 1 - math.exp(-max(Hc(a + 1) - Hc(a), 0.0))
        mpre = 1 - math.exp(-mx[a])
        mpost = 1 - math.exp(-max(m_f, mx[a]))
        npre = pre[-1] * (1 - mpre) * (1 - pf)
        npost = post[-1] * (1 - mpost) + pre[-1] * (1 - mpre) * pf
        d = (1 + r) ** -(i + 0.5)
        o1, o2 = (pre[-1] + npre) / 2, (post[-1] + npost) / 2
        on = early or a >= ts
        q += d * (o1 * P["utility_pre_failure"] + o2 * u_f)
        cost += d * (o1 * (c_pre + (P["cost_ramipril_year"] if on else 0.0))
                     + o2 * c_f)
        pre.append(npre)
        post.append(npost)
    return q, cost


@pytest.mark.parametrize("age", [1, 3, 9, 13])
@pytest.mark.parametrize("hr", [0.51, 0.32, 1.39])
@pytest.mark.parametrize("structure", ["progression", "window"])
def test_both_readings_match_an_independent_recomputation(age, hr, structure):
    q1, c1 = _independent(age, hr=hr, early=True, structure=structure)
    q0, c0 = _independent(age, early=False)
    dq, dc = ap.value_per_identified(age, hr=hr, structure=structure)
    assert dq == pytest.approx(q1 - q0, rel=1e-9, abs=1e-9)
    assert dc == pytest.approx(c1 - c0, rel=1e-9, abs=1e-6)


def test_the_documentation_only_time_shift_matches_an_independent_recomputation():
    q1, c1 = _independent(5, early=True, shift=13.0)
    q0, c0 = _independent(5, early=False)
    dq, dc = ap.value_per_identified(5, shift=13.0)
    assert dq == pytest.approx(q1 - q0, rel=1e-9, abs=1e-9)
    assert dc == pytest.approx(c1 - c0, rel=1e-9, abs=1e-6)


# ── the estimand: what the hazard ratio is, and what it is not ──────────────

def test_the_delay_is_the_time_left_stretched_by_the_hazard_ratio():
    d = ap.progression_delay(5, 0.51)
    assert d == pytest.approx((TS - 5) * (0.51 ** (-1 / 3) - 1), rel=1e-12)
    assert 1.0 < d < 3.0                          # ~2.5 years, not 13, not 0.3
    assert ap.progression_delay(5, 1.0) == pytest.approx(0.0, abs=1e-12)
    assert ap.progression_delay(5, 2.20) < 0      # a hazard ratio above 1 hastens it
    assert ap.progression_delay(TS, 0.51) == 0.0  # none once usual care has started


@pytest.mark.parametrize("age", [1, 5, 9, 13, 14])
def test_the_progression_reading_never_falls_below_the_no_carry_over_lower_bound(age):
    for hr in (0.12, 0.32, 0.51, 0.9):
        assert ap.nmb(age, hr=hr) >= ap.nmb(age, hr=hr, structure="window") - 1e-6


def test_the_window_reading_is_structurally_capped_whatever_the_drug_does():
    """The reason it is a lower bound and not 'the benefit of the extra treated
    years': the usual-care hazard puts only a few percent of boys into kidney
    failure before the usual-care start age, so even an almost perfect drug in
    that window cannot be worth much."""
    for age in (1, 4, 7, 10, 13):
        assert ap.nmb(age, hr=1e-4, structure="window") < 30_000
    # while the progression reading is not capped by that window
    assert ap.nmb(5, hr=0.12) > 3 * ap.nmb(5, hr=1e-4, structure="window")


def test_nothing_is_valued_at_or_after_the_age_usual_care_starts_treatment():
    for hr in (0.12, 0.51):
        for structure in ("progression", "window"):
            for age in (TS, TS + 1, 17):
                assert ap.value_per_identified(age, hr=hr, structure=structure) == (0.0, 0.0)
    assert ap.value_per_identified(TS + 1, shift=13.0) == (0.0, 0.0)


def test_value_falls_toward_zero_as_the_time_to_usual_care_shrinks():
    vals = [ap.nmb(a) for a in (1, 5, 9, 13, 14)]
    assert all(x > y for x, y in zip(vals, vals[1:])), vals
    assert ap.nmb(14.999) < 0.01 * ap.nmb(1)


# ── signs, ranges and the break-even ───────────────────────────────────────

def test_the_result_changes_sign_across_the_trials_own_interval():
    lo, pt, hi = ap.RCT_HR[1], ap.RCT_HR[0], ap.RCT_HR[2]
    assert ap.nmb(6, hr=lo) > ap.nmb(6, hr=pt) > 0 > ap.nmb(6, hr=hi)
    assert ap.nmb(6, hr=ap.BAYES_HR[2]) < 0          # the paper's own synthesis too
    assert ap.nmb(6, hr=1.0) < 0                     # no effect: only the drug is paid for


def test_the_base_is_one_cell_of_a_grid_not_an_estimate():
    grid = ap.grid_hr_by_shape(6)
    flat = [x for row in grid for x in row]
    assert min(flat) < 0 < max(flat)
    assert max(flat) > 10 * ap.nmb(6)                # the range dwarfs the point


def test_the_break_even_hazard_ratio_is_below_one_and_not_a_floor():
    b = ap.threshold_hr(6)
    assert 0.95 < b < 1.0
    assert ap.nmb(6, hr=b) == pytest.approx(0.0, abs=5.0)


def test_the_break_even_delay_is_a_root_not_the_search_floor():
    d = ap.threshold_delay(6)
    assert d is not None and 1e-5 < d < 0.1          # days, not the 0.05-year floor
    assert ap.nmb(6, shift=d) == pytest.approx(0.0, abs=1.0)
    assert ap.nmb(6, shift=d * 2) > 0 > ap.nmb(6, shift=d / 2)


def test_the_expectation_over_the_trials_uncertainty_is_reported_with_its_probability():
    p = ap.prob_benefit(ap.RCT_HR, 1.0)
    assert 0.80 < p < 0.84                            # the trial leaves ~18% on harm
    assert 0.86 < ap.prob_benefit(ap.BAYES_HR, 1.0) < 0.92
    e = ap.expected_nmb(6)
    assert math.isfinite(e) and e != ap.nmb(6)


# ── the scenario and the envelope ──────────────────────────────────────────

def test_the_engine_scenario_stays_inside_the_published_interval():
    """GUARD: no scenario row may imply a larger delay than the lower end of
    the paper's own interval produces under the same structure and comparator
    (the earlier 13-year time shift did, because its comparator included
    untreated patients)."""
    for age, q, c in ap.scenario_rows():
        assert q * WTP - c <= ap.nmb(age, hr=ap.BAYES_HR[1]) + 1e-6, age
    # and it is the published meta-analysis ratio, same structure, same comparator
    assert ap.scenario_rows() == ap.carrier_rows(hr=ap.PARAMS["hazard_ratio_high_benefit"].value)


def test_the_sibling_delay_is_scenario_only_and_names_its_comparator():
    p = ap.PARAMS["time_shift_years"]
    assert p.level == ap.E
    assert "NO therapy" in p.detail and "Documentation only" in p.detail
    sens = {r["case"]: r for r in ap.sensitivity(6)}
    assert any("comparator includes no-therapy siblings" in k for k in sens)


def test_a_scenario_at_a_fractional_age_does_not_jump():
    """The nearest-row rule showed a $7k scenario beside a $1.7k base at 14.5."""
    base = _alport(_mt("male", 14.5))[0]
    prev = _alport(_mt("male", 14))[0]
    # strictly below the whole-year row beside it (the nearest-row rule returned
    # the age-14 value unchanged), and in proportion to the base
    assert base["scenario_value"] < 0.8 * prev["scenario_value"]
    assert base["scenario_value"] / base["nmb"] < 3.5


# ── person applicability through the modeled total ─────────────────────────

@pytest.mark.parametrize("age", [0, 1, 3, 5, 9, 11, 13, 14, 14.5])
def test_a_hemizygous_male_child_is_valued_as_research(age):
    out = _mt("male", age)
    rows = _alport(out)
    assert len(rows) == 1
    assert rows[0]["status"] in MT.RESEARCH               # never evidence-supported
    assert rows[0]["status"] == MT.STATUS_DEFAULT         # assumptions stand in for parameters
    assert rows[0]["nmb"] > 0


@pytest.mark.parametrize("age", [15, 16, 21, 30, 50])
def test_a_person_at_or_past_the_usual_care_start_age_is_excluded(age):
    out = _mt("male", age)
    assert not _alport(out)
    ex = [e for e in out["excluded"] if e.get("code") == "EXCL_AGE_MODEL_RANGE"]
    assert ex and "clinically important" in ex[0]["reason"]


def test_unobserved_age_is_not_valued():
    out = _mt("male", None)
    assert not _alport(out)
    assert any(e.get("code") == "EXCL_AGE_REQUIRED" for e in out["excluded"])


@pytest.mark.parametrize("drug", ["lisinopril", "Ramipril 5 mg", "losartan", "Zestril"])
def test_a_boy_already_on_an_ace_inhibitor_or_arb_is_refused(drug):
    out = _mt("male", 5, current=(drug.lower(),))
    assert not _alport(out)
    assert any(e.get("code") == "EXCL_ALREADY_TREATED" for e in out["excluded"])


def test_an_unrelated_current_medicine_does_not_refuse_it():
    assert _alport(_mt("male", 5, current=("metformin", "albuterol")))


def test_a_heterozygous_woman_gets_no_male_natural_history():
    out = _mt("female", 6, "heterozygous")
    assert not _alport(out)
    assert any("heterozygous woman" in e["reason"] for e in out["excluded"])


def test_unresolved_sex_is_not_priced():
    assert not _alport(_mt(None, 6, "hemizygous"))


def test_the_research_value_never_enters_the_evidence_total():
    out = _mt("male", 6)
    assert (out["evidence_supported_value"] or 0) == 0
    assert out["research_value"] > 0


def test_the_row_carries_the_counselling_charge_and_a_derived_cost():
    row = _alport(_mt("male", 6))[0]
    names = {i["name"]: i for i in row["inputs"]}
    assert any("counseling" in n for n in names)
    cost = [i for n, i in names.items() if n.startswith("incremental cost per carrier")][0]
    assert cost["tier"] == "derived"                      # not "published"


def test_the_row_lists_the_drivers_that_move_it():
    row = _alport(_mt("male", 6))[0]
    text = " ".join(i["name"] for i in row["inputs"])
    for needle in ("pre-failure CKD cost", "ramipril", "all-cause mortality",
                   "Weibull shape of the time to proteinuria",
                   "age at which usual care starts"):
        assert needle in text, needle
    assert "USRDS 2025" in row["sources"][0] and "NADAC" in row["sources"][0]


# ── negative controls ──────────────────────────────────────────────────────

def test_btk_does_not_activate_the_alport_model():
    r = cv._classify([_finding("BTK", "hemizygous")], 1, "male")
    r["available"] = True
    assert voi._xlinked_candidates(r) == []
    assert not _alport(_mt("male", 6, gene="BTK"))


def test_an_autosomal_alport_gene_does_not_activate_it():
    r = cv._classify([_finding("COL4A3", "heterozygous")], 1, "male")
    # RC7 D-A-204: ClinGen curates COL4A3 Alport syndrome as semidominant (Definitive), so one copy reads as a dominant-gene risk, no longer
    # "inheritance not determined"; it still never activates the X-linked Alport model
    assert r["findings"][0]["category"] == "dominant_risk"
    assert not _alport(_mt("male", 6, "heterozygous", gene="COL4A3"))


def test_a_discordant_male_heterozygote_is_not_valued():
    assert not _alport(_mt("male", 6, "heterozygous"))


# ── provenance ledger ──────────────────────────────────────────────────────

def test_every_parameter_states_a_level_and_a_source():
    for p in ap.PARAMS.values():
        assert p.level and p.source and p.detail, p.name
        assert p.units


def test_the_surrogate_transfer_and_its_structure_are_labelled_assumptions():
    assert ap.PARAMS["hazard_ratio_base"].level == ap.D
    detail = ap.PARAMS["hazard_ratio_base"].detail
    assert "ALBUMINURIA" in detail and "surrogate" in detail.lower()
    for nm in ("weibull_shape", "weibull_shape_progression", "age_usual_care_start",
               "share_transplanted"):
        assert ap.PARAMS[nm].level == ap.D, nm
    assert ap.PARAMS["hazard_ratio_high_benefit"].level == ap.B


def test_the_utility_interval_is_the_sources():
    p = ap.PARAMS["utility_pre_failure"]
    assert (p.low, p.high) == (0.70, 0.89)                # Wyld 2012 Table 2


def test_the_methods_document_is_current_with_the_model():
    """docs/pathways/ALPORT_METHODS.md is generated from the model in the
    engine's own dollars; a changed parameter or structure must regenerate it."""
    import pathlib
    import subprocess
    import sys
    root = pathlib.Path(__file__).resolve().parent.parent.parent
    doc = root / "docs/pathways/ALPORT_METHODS.md"
    before = doc.read_text()
    subprocess.run([sys.executable, "scripts/render_alport_methods.py"],
                   cwd=root, check=True)
    assert doc.read_text() == before


def test_the_fractional_age_model_agrees_with_the_engine_rows():
    """The model reads a fractional age between whole-year cohorts, as the
    engine reads its printed rows (no disagreement at 14.5)."""
    lo, hi = ap.value_per_identified(14), ap.value_per_identified(15)
    mid = ap.value_per_identified(14.5)
    assert mid[0] == pytest.approx((lo[0] + hi[0]) / 2, rel=1e-9)
    assert mid[1] == pytest.approx((lo[1] + hi[1]) / 2, rel=1e-9)
