# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The four gaps the 2026-10-16 research turned up, closed on the project's "work on all" (2026-10-18), and the CHI result-day correction."""
from __future__ import annotations

import pytest

from econ import pediatric_models as PM
from econ import pediatric_models_wave1 as W1


def _b(m):
    return PM.MODELS[m][1]


def _split(m, **kw):
    return PM.split(m, PM.with_(_b(m), **kw))


# ── CHI: the onset share is read at the result day the model actually uses ─────────────────────────────────────────────────────────
def test_chi_onset_share_is_matched_to_the_live_34_day_result():
    """The 2026-10-16 value (6/63, 'after day 14') was matched to CHI's own 13-day figure, which `_revise_round2` replaces with the
    registry-wide 34 days; at 34 days Kapoor's count is 5 of 63 presenting after day 30, and the full-cost sign did not move then. The
    2026-10-30 research (rd_ndi 0.333, delay saturation 11 days, mild decrement 0.06) turned it positive at the causal weight 0.4; the model
    stays held, because that weight is unmeasured and the result crosses zero near 0.185."""
    assert _b("chi")["result_return_day"]["value"] == PM.RESULT_DAY_US == 34.0
    assert _b("chi")["p_onset_after_return"]["value"] == round(5 / 63, 4)
    rapid = PM.SCENARIOS["chi"]["rapid result (13 days)"]
    assert rapid == {"result_return_day": 13.0, "p_onset_after_return": round(6 / 63, 4)}
    q, c, *_ = PM.split("chi")
    assert PM.nmb(q, c) > 0
    q0, c0, *_ = PM.split("chi", PM.with_(_b("chi"), w_causal=0.15))
    assert PM.nmb(q0, c0) < 0


# ── NF1 ──────────────────────────────────────────────────────────────────────────────────────────────────────────────────────────
def test_nf1_clinical_expression_scales_benefit_and_not_cost():
    q1, c1, *_ = _split("nf1", p_clinical=1.0)
    q2, c2, *_ = _split("nf1")
    assert _b("nf1")["p_clinical"]["value"] == 0.55 and _b("nf1")["ppv"]["value"] == 0.97
    assert c1 == pytest.approx(c2) and q2 < q1


def test_nf1_one_eye_loss_is_the_cross_source_proxy():
    p = _b("nf1")["u_loss_unilateral"]
    assert p["value"] == 0.037 and p["tier"] == "proxy_published" and "CROSS-SOURCE" in p["basis"] and "20697731" in p["basis"]


# ── Gaucher ──────────────────────────────────────────────────────────────────────────────────────────────────────────────────────
def test_gaucher_over_treatment_now_includes_the_childhood_years():
    # the base share is 0 since decision D-011, so the childhood years are checked at the biomarker-trigger scenario (0.5)
    _q, c_adult_only, *_ = _split("gaucher", p_overtreat=0.5, a_over_start=18.0)
    _q, c_now, *_ = _split("gaucher", p_overtreat=0.5)
    assert _b("gaucher")["a_over_start"]["value"] == 2.4 and c_now > c_adult_only
    # and with no over-treatment the start age is irrelevant
    assert _split("gaucher", p_overtreat=0.0)[1] == pytest.approx(_split("gaucher", p_overtreat=0.0, a_over_start=18.0)[1])


def test_gaucher_type_3_is_priced_at_its_own_weight_and_dose():
    assert _b("gaucher")["wt_t3"]["value"] == 9.76 and _b("gaucher")["dose_t3"]["value"] == 60.0
    a = _split("gaucher", wt_t3=_b("gaucher")["wt_child"]["value"], dose_t3=_b("gaucher")["dose_child"]["value"])[1]
    assert a != pytest.approx(_split("gaucher")[1])


# ── HFI ──────────────────────────────────────────────────────────────────────────────────────────────────────────────────────────
def test_hfi_symptomatic_years_are_credited_to_every_child_undiagnosed_at_the_result():
    p = _b("hfi")
    _full, credited = W1._hfi_shares(p)
    undx = W1._hfi_undiagnosed_at_result(p)
    assert credited < undx <= 1.0
    # only a pre-result severe crisis diagnoses a child before the result
    assert W1._hfi_undiagnosed_at_result(PM.with_(p, p_sev=0.0)) == 1.0


def test_hfi_early_exposure_is_the_modern_us_share():
    p = _b("hfi")["e_first6w"]
    assert p["value"] == 0.06 and "33198077" in p["basis"] and "WAS 0.55" in p["basis"]


def test_hfi_rotavirus_channel_is_after_the_result_and_zero_until_measured():
    p = _b("hfi")
    assert p["a_rv"]["value"] > p["a_screen"]["value"] and p["p_rv_crisis"]["value"] == 0.0
    assert _split("hfi", p_rv_crisis=0.05)[0] > _split("hfi")[0]


def test_hfi_credit_split_is_a_switch_and_off_reproduces_one_credit_share():
    p = _b("hfi")
    assert p["credit_split"]["value"] == 1.0
    off = PM.with_(p, credit_split=0.0)
    assert W1._hfi_undiagnosed_at_result(off) == W1._hfi_shares(off)[1]
    assert _split("hfi", credit_split=0.0)[0] < _split("hfi")[0]


# ── the held reasons quote where the full-cost result turns (decision D-005) ─────────────────────────────────────────────────────────────
def _break_even(m, name):
    lo, hi = next((a, b) for k, a, b in PM.RANGES[m] if k == name)
    sign = lambda v: PM.nmb(*_split(m, **{name: v})[:2]) > 0
    assert sign(lo) != sign(hi), (m, name)
    for _ in range(60):
        mid = (lo + hi) / 2
        lo, hi = (mid, hi) if sign(mid) == sign(lo) else (lo, mid)
    return (lo + hi) / 2


# 2026 dollars (D-038): were chi 0.19, 0.28, 3.7, 0.067, 0.39; hfi 0.044; xlh 0.07. chi sev_share (0.37) and hfi p_present (0.30) no
# longer turn the sign inside their ranges: see the test below.
@pytest.mark.parametrize("m,name,quoted", [("chi", "w_causal", "0.16"), ("chi", "rd_ndi", "0.25"), ("chi", "median_days_expert_care", "3.1"),
                                           ("chi", "p_onset_after_return", "0.059"), ("chi", "dec_severe", "0.32"),
                                           ("hfi", "u_diet", "0.045"), ("xlh", "qaly_per_sds", "0.06")])
def test_a_held_reason_quotes_the_break_even_the_model_gives(m, name, quoted):
    """CHI's and HFI's reasons went stale when research moved their inputs; a quoted break-even that no longer matches fails here."""
    reason = PM.SLOT_META[m]["not_wired_reason"] if m != "hfi" else W1.HFI_SLOT_META["not_wired_reason"]
    assert f"{name} " in reason and f"break-even {quoted}" in reason
    assert round(_break_even(m, name), len(quoted.split(".")[1])) == float(quoted)


@pytest.mark.parametrize("m,name", [("chi", "sev_share"), ("hfi", "p_present")])
def test_a_held_reason_says_when_an_input_no_longer_turns_the_sign(m, name):
    """D-038 (2026 dollars): the full-cost result is positive across the whole range of these two inputs, and the reason says so."""
    reason = PM.SLOT_META[m]["not_wired_reason"] if m != "hfi" else W1.HFI_SLOT_META["not_wired_reason"]
    assert f"{name} " in reason and "no longer turns it" in reason
    lo, hi = next((a, b) for k, a, b in PM.RANGES[m] if k == name)
    assert all(PM.nmb(*_split(m, **{name: v})[:2]) > 0 for v in (lo, hi))
