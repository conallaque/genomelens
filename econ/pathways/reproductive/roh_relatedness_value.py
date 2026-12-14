# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""What a long-run F_ROH adds to the carrier-panel decision, if a couple's own kinship equals it: a labeled, conditional estimate. 2026-12-13.

WHAT F_ROH IS. McQuillan 2008 (Am J Hum Genet 83:359-372, PMID 18760389) defines F_ROH as the proportion of the autosomal genome in runs of homozygosity above a specified
length and found it tracks the pedigree inbreeding coefficient (r = 0.86, Orkney). This program restricts it to the long runs (8 Mb and over), the class that follows recent
parental relatedness (Kirin 2010, PLoS One 5:e13996, PMID 21085596). So a person's F_ROH estimates how related that person's own parents were. Nothing more is read from it:
no relative is named or inferred.

WHAT IT CAN SAY ABOUT THE PERSON'S CHILDREN, AND WHAT IT CANNOT. It does not say whether a partner is related to the person, and no source gives the chance that a partner is,
given the person's F_ROH, so that chance is NOT modeled and the result is never weighted by it. Bittles and Black 2010 (PNAS 107 Suppl 1:1779-1786, PMID 19805052) report that
couples who regard themselves as unrelated may still show high homozygosity where marriage within a clan, tribe, caste or biraderi is the tradition: this is why the question is
worth asking, not a probability. The estimate is therefore conditional: IF the couple's own kinship equals this F_ROH, a child's inbreeding coefficient is that value, and the
carrier-panel decision of `roh_panel_value` is revalued with a yield multiplier derived from published figures instead of an assumed one. It is never in the engine total; where the
run identifies a condition or risk that bears on family planning, it is a term of the calculated total (see the end of this file).

THE MULTIPLIER. For a recessive condition with allele frequency q, a child with inbreeding coefficient f is affected with probability q^2 + f q (1 - q) (Wright; any population
genetics text), so across conditions the excess is f x B, with B = sum of q(1 - q) = (mean number of conditions a person carries) / 2, since a person carries 2q(1 - q) of each. The
unrelated-couple risk is A0 = sum of q^2, printed by Haque 2016 (JAMA 316:734-742, PMID 27533158): 159.2 per 100,000 fetuses, Northern European couples, 94 severe or profound
conditions. Lazarin 2013 (Genet Med 15:178-186, PMID 22975760) printed that 24% of 23,453 people carried at least one of 108 disorders and 5.2% carried several, so the mean carried
is at least 0.188 x 1 + 0.052 x 2 = 0.292 (exact minimum from the two printed shares). Then m(f) = 1 + f x B / A0, applied to the extra yield of the expanded panel over the guideline
panel. Cross-check: at f = 1/16 (a first-cousin couple's child) m is about 6.7, against the 5 (range 1 to 20) the ROH-tier row assumes for a recent tier; and the excess of 0.9% of
births is below Bittles and Black's 3.5% excess mortality in first-cousin progeny, which counts all causes.

LIMITS, EACH IN THE DIRECTION IT MOVES THE RESULT. (1) Lazarin's 108 disorders include milder ones than Haque's severe or profound 94, so B is too large for A0: m is overstated.
(2) The expanded panel's extra conditions are assumed to share the whole panel's ratio of B to A0; rarer conditions have a larger ratio, which understates m. (3) Hardy-Weinberg
and independence across conditions. (4) Conditions and carrier shares come from a mostly US, mostly Northern European clinical sample. (5) The 3.5% and the 108 differ from the
94, so the high end of the range, multi-carriers carrying three conditions each (0.344), is an assumption. The range is a modeling range, not a confidence interval.

Perspective, price year, discounting and every economic input are those of `roh_panel_value` (Schofield 2025 as published at 5%; panel prices restated to the price year by the repo's
one currency convention; willingness to pay from the registry); this module adds only the multiplier.
"""
from __future__ import annotations

from econ.pathways.reproductive import roh_panel_value as R

HYPOTHETICAL_LABEL = R.HYPOTHETICAL_LABEL
A0 = R.EXPANDED_PER_100K / 1e5                         # Haque 2016: unrelated couples, 94 conditions, per fetus
#: Lazarin 2013: 24% carry at least one of 108 disorders; 5.2% carry several. The mean carried is at least P(1) x 1 + P(2+) x 2.
CARRIER_ANY, CARRIER_MULTI = 0.24, 0.052
MEAN_CARRIED_MIN = (CARRIER_ANY - CARRIER_MULTI) * 1 + CARRIER_MULTI * 2           # 0.292, exact minimum
MEAN_CARRIED_HIGH = (CARRIER_ANY - CARRIER_MULTI) * 1 + CARRIER_MULTI * 3          # multi-carriers carry three each: an assumption
CITATIONS = {
    "f_roh": "McQuillan R et al., Am J Hum Genet 2008;83:359-372, PMID 18760389",
    "long_runs": "Kirin M et al., PLoS One 2010;5:e13996, PMID 21085596",
    "community": "Bittles AH, Black ML, Proc Natl Acad Sci USA 2010;107(Suppl 1):1779-1786, PMID 19805052",
    "unrelated_risk": R._HAQUE,
    "carrier_share": "Lazarin GA et al., Genet Med 2013;15:178-186, PMID 22975760 (24% carry at least one of 108 disorders; 5.2% several)",
}
BEYOND_MODEL = ("the chance that a partner is related to the person: no source gives it for a given F_ROH, so it is not modeled and the figures below are conditional, "
                "not expected values over partners")


def multiplier(f: float, mean_carried: float = MEAN_CARRIED_MIN) -> float:
    """m(f) = 1 + f x B / A0, with B = mean conditions carried / 2."""
    return 1.0 + max(float(f), 0.0) * (mean_carried / 2.0) / A0


def relatedness_value(f_roh: float) -> dict:
    """The carrier-panel decision (expanded against guideline panel, per couple) revalued if the couple's kinship equals `f_roh`."""
    f = max(float(f_roh), 0.0)
    m_lo, m_base, m_hi = multiplier(f), multiplier(f), multiplier(f, MEAN_CARRIED_HIGH)
    base = R._per_couple(m_base, R.PREGNANCIES[0])
    lo = R._per_couple(m_lo, R.PREGNANCIES[1])
    hi = R._per_couple(m_hi, R.PREGNANCIES[2])
    zero = R._per_couple(1.0, R.PREGNANCIES[0])         # the same decision for an unrelated couple, the comparison
    qaly = lambda row: row["averted"] * R.QALY_PER_AVERTED_BIRTH  # noqa: E731
    r2 = lambda x: round(float(x), 2)  # noqa: E731
    return {
        "label": HYPOTHETICAL_LABEL, "in_engine_total": False, "in_calculated_total": True, "conditional_on": "the couple's own kinship equals this F_ROH", "beyond_model": BEYOND_MODEL,
        "f_roh": f, "child_inbreeding_coefficient": f, "multiplier": round(m_base, 3), "multiplier_range": [round(m_lo, 3), round(m_hi, 3)],
        "acting": "offer the couple the expanded carrier panel", "not_acting": "the guideline panel (CF and SMA)",
        "expected_averted_births": round(base["averted"], 6),
        "qalys_gained": round(qaly(base), 6), "qalys_gained_range": [round(qaly(lo), 6), round(qaly(hi), 6)],
        "benefit_usd": r2(base["benefit"]), "extra_panel_cost_usd": r2(base["extra_panel_cost"]),
        "qalys_added_over_unrelated": round(qaly(base) - qaly(zero), 6), "net_added_over_unrelated_usd": r2(base["net"] - zero["net"]),
        "net_usd": r2(base["net"]), "net_usd_range": [r2(lo["net"]), r2(hi["net"])],
        "qaly_flag": R.QALY_FLAG, "qaly_citation": R.QALY_CITATION,
        "citations": dict(CITATIONS),
        "range_basis": "pregnancies 1 / 2 / 3 and mean carried 0.292 / 0.292 / 0.344: a modeling range, not a confidence interval",
        "limits": ("the multiplier is overstated (Lazarin's disorders include milder ones than Haque's) and understated (the extra conditions are rarer than the panel average) at once; "
                   "Hardy-Weinberg and independence across conditions; a mostly Northern European US clinical sample; the QALY per averted birth is flagged as undefined in its source"),
    }


# ── where the value is reported: the family-planning row (owner, 2026-12-13) ─────────────────────────────────────────────────────────────────────────────────────────────
# The value is reported in the economics report and the main report only when the run identifies a condition or genetic risk that bears on family planning (a recessive carrier
# finding, or a homozygous recessive finding inside a run of homozygosity), under "Other modeled values". It enters the calculated total, never the engine total.
#
# ROH CASES, KEPT APART. (1) ROH was not assessed for this input (a sequence callset, or too few markers to scan the autosome): no number, no entry, nothing summed, and the reason says
# this is not a measured zero. (2) ROH was assessed and F_ROH is zero: the multiplier is 1.0 and the row says so. (3) F_ROH above zero: the full estimate.

KEY = "roh_family_planning"
LABEL = "ROH-adjusted family-planning value (carrier-panel decision)"
CONDITION = "the couple's own kinship equals this F_ROH"
NOT_ASSESSED_REASON = ("runs of homozygosity were not assessed for this input, so a couple's kinship cannot be read from it; no value is calculated, and this is not a measured F_ROH of zero")


def assess(roh_result: dict | None, triggers: list[dict] | tuple = ()) -> dict | None:
    """None when the run identifies no condition or risk that bears on family planning; else the state ("not_assessed", "measured_zero" or "value") and, when assessed, the revalued decision."""
    if not triggers:
        return None
    from risk.roh import was_assessed
    names = [str(t.get("label") or t.get("gene") or "") for t in triggers]
    if not roh_result or not was_assessed(roh_result) or roh_result.get("denominator_complete") is False:
        return {"state": "not_assessed", "triggers": names, "reason": NOT_ASSESSED_REASON, "in_engine_total": False, "in_calculated_total": False}
    f = float(roh_result.get("f_roh_long") or 0.0)
    return {"state": "measured_zero" if f <= 0.0 else "value", "triggers": names, "f_roh_long": f, "value": relatedness_value(f),
            "in_engine_total": False, "in_calculated_total": True}


def _why(fp: dict) -> str:
    v, f = fp["value"], fp["f_roh_long"]
    head = (f"F_ROH over runs of 8 Mb and more was measured at zero, so the multiplier is 1.0 (the same decision as for an unrelated couple)" if fp["state"] == "measured_zero"
            else f"If {CONDITION} ({f:.4f}), a child's inbreeding coefficient is {f:.4f} and the multiplier on the expanded panel's extra yield is {v['multiplier']:.1f}")
    return (head + "; bears on family planning because this run identified " + ", ".join(sorted(set(fp["triggers"]))) + f". {v['label']}: conditional on a couple's kinship, "
            "which the program does not model, so this is not an expected value over partners.")


def projected_entry(fp: dict | None) -> dict | None:
    """The calculated-total entry (`econ.totals.projected_value` vocabulary), or None unless a value was calculated. State assumption-based: it is summed into the calculated total only."""
    if not fp or fp["state"] == "not_assessed":
        return None
    v = fp["value"]
    return {"finding": LABEL, "gene": "", "category": "Reproductive (prospective child)", "why": _why(fp), "label": "Hypothetical, based on assumptions",
            "state": "assumption_based", "projected_value": v["net_usd"], "projected_terms": {"inputs": {"multiplier": v["multiplier"], "F_ROH (long runs)": v["f_roh"],
                                                                                                     "expected averted births": v["expected_averted_births"]}, "net": v["net_usd"]},
            "assumptions": [f"the value holds if {CONDITION}: the program does not model the chance that a partner is related",
                            "the multiplier applies the whole panel's carrier ratio to the expanded panel's extra conditions"],
            "source": "; ".join(v["citations"].values()), "pointer": "", "sound_value": None, "sound_text": "Not able to be computed soundly", "model_key": KEY,
            "in_engine_total": False, "in_calculated_total": True}


def research_row(fp: dict | None):
    """The "Other modeled values" row as a `ResearchRow` (`econ/adapters/rows.py`): a value when ROH was assessed, else a not-computed row giving the reason. None when no risk was identified."""
    if not fp:
        return None
    from econ.adapters import rows as AR
    mods = ("econ.pathways.reproductive.roh_relatedness_value", "econ.pathways.reproductive.roh_panel_value")
    if fp["state"] == "not_assessed":
        return AR.no_value_row(adapter=KEY, source_module=mods[0], model_key=KEY, label=LABEL, status=AR.NOT_COMPUTED, reason=fp["reason"], modules=mods, modules_used=mods)
    v = fp["value"]
    lo, hi = sorted(v["net_usd_range"])
    text, shown = AR.usd_text(v["net_usd"], low=lo, high=hi)
    t_lo, _ = AR.usd_text(lo, low=lo, high=hi)
    t_hi, _ = AR.usd_text(hi, low=lo, high=hi)
    _, s_lo = AR.usd_text(lo, low=lo, high=hi)
    _, s_hi = AR.usd_text(hi, low=lo, high=hi)
    figs = (shown, s_lo, s_hi, round(v["multiplier"], 1), round(v["multiplier_range"][0], 1), round(v["multiplier_range"][1], 1), round(v["f_roh"], 4), 8.0, 24.0, 5.2)
    return AR.ResearchRow(
        adapter=KEY, source_module=mods[0], model_key=KEY, label=LABEL, quantity=AR.NMB, status=AR.CONDITIONAL, genes=(), value=float(v["net_usd"]), units="USD per couple",
        low=float(lo), high=float(hi), interval_kind="modeling range (pregnancies 1 to 3; mean conditions carried 0.292 to 0.344), not a confidence interval",
        price_year=AR.price_year(), perspective=AR.CHILD, main_report=True, modules=mods, modules_used=mods,
        caveat=(f"{HYPOTHETICAL_LABEL}. Conditional: it holds if {CONDITION} ({v['f_roh']:.4f}, long runs of 8 Mb and more), and the chance that a partner is related is not modeled. "
                f"It is in the calculated total and in no engine total. {v['limits']}."),
        basis=(f"{'F_ROH measured at zero, multiplier 1.0' if fp['state'] == 'measured_zero' else 'F_ROH ' + format(v['f_roh'], '.4f') + ', multiplier ' + format(v['multiplier'], '.1f')}; "
               f"bears on family planning because the run identified {', '.join(sorted(set(fp['triggers'])))}. Sources: {'; '.join(v['citations'].values())}."),
        sources=tuple(v["citations"].values()), model_grade=AR.grade(KEY)["line"], model_grade_level=AR.grade(KEY)["level"],
        display=(("value", text), ("interval", f"range {t_lo} to {t_hi}"), ("caption", "Net per couple if their kinship equals this F_ROH")), figures=figs)


def research_row_dict(fp: dict | None) -> dict | None:
    """The row as the research result carries it, with the caveat that is true for this row: it is added to the calculated total only."""
    r = research_row(fp)
    if r is None:
        return None
    d = r.as_dict()
    d["in_calculated_total"] = fp["state"] != "not_assessed"
    d["in_engine_total"] = False
    if d.get("research_caveat"):
        d["research_caveat"] = ("Research model, not clinically supported: added to the calculated total only; never added to the engine total or to any headline.")
    return d
