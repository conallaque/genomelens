# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""A dollar value on the runs-of-homozygosity finding: the carrier-panel decision it informs. 2026-11-06.

Status: decisions D-036 and D-037.

PROJECT, 2026-11-06: "ROH should have a value even if it cant be 'backed up' by data. as a health economist we are supposed
to put a valuation behind it" (D-036). Until then the ROH finding was a recommendation only (`assess_carrier_panel_prior`,
tier and advice, no figure). Then, of the limits an earlier review had set (never show the lifetime cost of an affected
birth, never import uptake rates for IVF, PGT or termination as a hidden value judgment, never count averting a birth as
a benefit, never give consanguinity a risk figure): "we need to show all of this. i am a health economist" (D-037). So
every input below is shown on the row, with its source, its label and the place it was derived.

WHAT IS VALUED. Not "high F_ROH, so a higher risk for your children": a person's own F_ROH describes their parents'
relatedness, not their children's, and that model would be wrong. ROH informs one decision, the choice between an
expanded carrier panel and a guideline panel (cystic fibrosis plus spinal muscular atrophy) before a pregnancy, because a
smaller or endogamous ancestral population carries variants a guideline panel misses. So, per couple:

    expected averted births = m x (extra at-risk pregnancies an expanded panel finds) x pregnancies
                              x (affected births averted once a couple has screened)
    benefit of the panel    = expected averted births x (treatment cost saved at the margin + QALYs x WTP), the value of a birth
    value of the ROH finding = (m - 1) / m x the benefit, the part the ROH tier adds
    net value of the panel  = benefit - the extra panel cost for the couple

where m multiplies the general-population yield by the ROH tier (none 1, founder, recent). No study measures m, so it is
an assumption with a range, and it is the one invented input. When ROH was not assessed (a sequence callset), the value is
the population expectation over the tiers. The figure is a consequence for a prospective child: it is never added to the
person's value or to any total. The cost of acting on a result (IVF with PGT, prenatal diagnosis) is not charged in this row, which
imports no uptake for those routes; the carrier arm charges a sourced upper bound for one use of it (`ivf_pgt_cost`, since B11), and this
row states instead the most acting could cost per averted birth before the panel's net value turns negative.

The risk figure for related parents (Sheridan 2013) is shown beside the value, conditional on a partner's relationship.
It does not depend on the person's own F_ROH, and it is not in the dollar figure: its outcome (any congenital anomaly)
is not the recessive conditions valued here.
"""
from __future__ import annotations

from econ.parameters import params as ep
from econ.parameters.currency import to_usd, usd

HYPOTHETICAL_LABEL = "Hypothetical, based on assumptions"
CAVEAT = ("not clinically supported: no study measures how much an ROH tier raises an expanded panel's yield; the "
          "multiplier, the number of pregnancies and the tier shares are assumptions")

# Haque 2016 (JAMA, PMID 27533158, 346,790 people screened), Northern European couples: hypothetical fetuses affected by a
# severe or profound recessive condition per 100,000, with a 94-condition expanded panel and with the guideline panels.
EXPANDED_PER_100K = 159.2
GUIDELINE_PER_100K = 55.2
_HAQUE = "Haque 2016, JAMA, PMID 27533158 (Northern European couples; expanded 159.2, guideline 55.2 per 100,000)"

# Schofield 2025 (Eur J Hum Genet, PMID 40240435, open full text), one Australian birth cohort, 569 conditions: without
# screening 7,623 children are born with a recessive condition, carrying A$1.87 billion of lifetime treatment cost
# (2021-22 AUD, discounted at 5%); at 50% screening uptake 2,067 affected births are averted; the expanded panel's QALY
# gain over limited screening, 78,974 - 69,536, comes with 2,067 - 84 more affected births averted.
AFFECTED_BIRTHS = 7_623
AVERTED_BIRTHS = 2_067
SCREENING_UPTAKE = 0.50
TERMINATION_UPTAKE = 0.50          # "modeled conservatively at 50%" (spelling Americanized)
AVERTED_SHARE = AVERTED_BIRTHS / AFFECTED_BIRTHS / SCREENING_UPTAKE
LIFETIME_COST_AUD = 1.87e9 / AFFECTED_BIRTHS         # 2021-22 Australian dollars; read as 2022
QALY_PER_AVERTED_BIRTH = (78_974 - 69_536) / (2_067 - 84)
#: THE COST SIDE IS THE MARGINAL ONE, LIKE THE QALYs (project decision D2, 2026-11-28; review R2 F1). The QALY term is the expanded panel against the 3-gene panel, so the
#: treatment cost saved is too: Table 1's cost of treating the births is each strategy's total cost less its up-front screening and downstream intervention costs
#: (A$ billion: 3-gene 1.71 - 0.1502 = 1.5598; expanded 1.70 - 0.2719 = 1.4281), a saving of A$0.1317 billion over the 1,983 more births the expanded panel averts, A$66,414 each
#: (A$61 to 71 thousand inside the printed rounding of 1.70 and 1.71). The all-conditions average (A$245,310, below) is dominated by cystic fibrosis and spinal muscular
#: atrophy, which the 3-gene panel already averts, so it does not describe the births this decision adds; it stays on the row for reference and is not used.
TREATMENT_COST_3GENE_AUD = (1.71 - 0.1502) * 1e9         # Table 1: total cost less total investment, 3-gene panel
TREATMENT_COST_EXPANDED_AUD = (1.70 - 0.2719) * 1e9      # Table 1: total cost less total investment, expanded 569-condition panel
MORE_BIRTHS_AVERTED = AVERTED_BIRTHS - 84                # 2,067 against the 3-gene panel's 84
MARGINAL_COST_SAVING_AUD = (TREATMENT_COST_3GENE_AUD - TREATMENT_COST_EXPANDED_AUD) / MORE_BIRTHS_AVERTED
#: The project's rule of 2026-11-28: a figure the source does not define is shown as such, with the paper beside it.
#: The supplement (Supplementary Tables 1-4, one spreadsheet, read 2026-11-30 under the project's "include papers") does not settle it: its Table 2 gives
#: only the general population's quality-of-life weights by age and the 5% rate, and its Table 4's per-condition QALY column carries no sign
#: convention (39 of 569 entries are negative) while its life-years column is headed "life years lost". So the flag stays, for the author.
QALY_FLAG = ("UNDEFINED IN THE SOURCE: Table 1's life-years fall with screening (113,253 to 102,817) while its QALYs rise (68.9 to 78.9 thousand), so what its QALY totals "
             "count is not stated, and its text calls the total 78,974 a gain; the supplement does not define it either: Supplementary Table 2 gives only the general "
             "population's quality-of-life weights (0.96 under 15 to 0.83 at 75 and over) and the 5% rate, and Supplementary Table 4's per-condition QALY column "
             "(569 conditions, summing to 69,657) states no sign and has 39 negative entries, while its life-years column is headed life years lost")
QALY_CITATION = "Schofield D et al., Eur J Hum Genet 2025;33:1180-1187, Table 1 (p. 1183) and Supplementary Tables 2 and 4, PMID 40240435"
_SCHOFIELD = ("Schofield 2025, Eur J Hum Genet, PMID 40240435 (7,623 affected births, A$1.87 billion; 2,067 averted at "
              "50% uptake; QALYs 9,438 over 1,983 more births averted)")
#: Converted by the repo's one convention (`econ/parameters/currency.py`): at the Federal Reserve's 2022 annual-average market rate,
#: then to the price year by the CPI-U medical-care index. A transfer from another health system, not a US price.
LIFETIME_COST_USD = to_usd(LIFETIME_COST_AUD, "AUD", 2022).value
MARGINAL_COST_SAVING_USD = to_usd(MARGINAL_COST_SAVING_AUD, "AUD", 2022).value
# Schofield 2023 (Genet Med, PMID 36789890), the same group's 300-condition model, printed the pathway rates its averted
# share came from; the 2025 model takes them from the literature without printing them.
IVF_PGT_UPTAKE_2023 = 0.59
PRENATAL_DIAGNOSIS_UPTAKE_2023 = 0.90

# The two panels' US prices, per person, from the CMS Clinical Laboratory Fee Schedule entries the engine already holds.
EXPANDED_PANEL_USD = usd(2_448.56, 2026)      # CPT 81443, CY2026 (econ/research/pediatric_models_wave1.py, c_panel), in the price year
GUIDELINE_PANEL_USD = usd(556.60, 2025) + usd(137.00, 2026)   # CPT 81220 CFTR (CY2025) + CPT 81329 SMN1 (CY2026), in the price year
_CLFS = "CMS Clinical Laboratory Fee Schedule: CPT 81443 $2,448.56 (CY2026); CPT 81220 $556.60 (CY2025); CPT 81329 $137.00 (CY2026)"

PREGNANCIES = (2.0, 1.0, 3.0)                       # planned pregnancies per couple: assumption, (base, low, high)
YIELD_MULTIPLIER = {"none": (1.0, 1.0, 1.0),        # by ROH tier: assumption, (base, low, high)
                    "founder": (2.0, 1.5, 4.0),
                    "recent": (5.0, 1.0, 20.0)}
# The tier shares when ROH was not read: Yengo 2019 (Nat Commun, PMID 31481654) found extreme inbreeding (over 10% of the
# genome in runs) in about 1 in 3,652 UK Biobank participants of European ancestry, a floor for the recent tier; the
# founder share is an assumption (no founder-tier burden in 11 unrelated public genomes, the detector's calibration set).
TIER_SHARE = {"recent": (1 / 3_652, 1 / 3_652, 0.01), "founder": (0.05, 0.0, 0.20)}

# Sheridan 2013 (Lancet, PMID 23830354, Born in Bradford, 11,396 babies): a child of first-cousin parents has about twice
# the risk of a congenital anomaly (multivariate RR 2.19, 95% CI 1.67-2.85); the national rate was 165.90 per 10,000.
FIRST_COUSIN_RR = (2.19, 1.67, 2.85)
NATIONAL_ANOMALY_RATE = 165.90 / 10_000
_SHERIDAN = "Sheridan 2013, Lancet, PMID 23830354 (Born in Bradford; RR 2.19, 95% CI 1.67-2.85; national rate 165.90 per 10,000)"

NOTES = (
    "The averted share and the value of a birth both come from Schofield 2025 (569 conditions); the extra at-risk "
    "pregnancies come from Haque 2016 (94 severe or profound conditions), so the value of a birth is an average over more "
    "conditions than the yield counts.",
    "The treatment cost saved is the marginal one, expanded panel against the 3-gene panel (Table 1: A$0.1317 billion over 1,983 more births averted), because the QALY term is; "
    "the all-conditions average, A$245,310 a birth, is shown for reference and not used: it is dominated by conditions the 3-gene panel already averts.",
    "Schofield discounts at 5% (the Australian guideline); the engine's registry discounts at 3%. The cost and the QALYs are used as published, not restated.",
    "The QALY figure, 4.76 per averted birth, is " + "UNDEFINED IN THE SOURCE" + ": Table 1's life-years fall while its QALYs rise (Schofield 2025, Table 1, PMID 40240435). It is the owner's decision (D2, 2026-11-28) "
    "to keep it, flagged, and to pair it with the marginal cost saving.",
    "Price years: the lifetime cost is 2021-22 Australian dollars (read as 2022) and the panel prices are CY2025 and CY2026 "
    "US dollars; each is restated to the price year by the one convention of the repo's currency module.",
)


def _per_couple(m: float, pregnancies: float) -> dict:
    wtp = float(ep.value("wtp_per_qaly"))
    found = (EXPANDED_PER_100K - GUIDELINE_PER_100K) / 1e5
    cost = MARGINAL_COST_SAVING_USD
    per_birth = cost + QALY_PER_AVERTED_BIRTH * wtp
    averted = m * found * pregnancies * AVERTED_SHARE
    benefit = averted * per_birth
    extra_cost = 2 * (EXPANDED_PANEL_USD - GUIDELINE_PANEL_USD)
    return {"averted": averted, "benefit": benefit, "roh_value": benefit - benefit / m, "net": benefit - extra_cost,
            "extra_panel_cost": extra_cost, "per_averted_birth": per_birth}


def _expected(which: int, pregnancies: float) -> dict:
    """The population expectation over the tiers, for ROH not assessed."""
    out = {k: 0.0 for k in ("averted", "benefit", "roh_value", "net")}
    p_none = 1.0 - sum(TIER_SHARE[t][which] for t in TIER_SHARE)
    for t, share in (("recent", TIER_SHARE["recent"][which]), ("founder", TIER_SHARE["founder"][which]),
                     ("none", p_none)):
        row = _per_couple(YIELD_MULTIPLIER[t][which], pregnancies)
        for k in out:
            out[k] += share * row[k]
    general = _per_couple(1.0, pregnancies)
    out["extra_panel_cost"] = general["extra_panel_cost"]
    out["per_averted_birth"] = general["per_averted_birth"]
    return out


def _breakeven(row: dict) -> tuple[float | None, str]:
    """The most acting on a result could cost per averted birth before the panel's net value turns negative."""
    if row["averted"] > 0:
        b = row["per_averted_birth"] - row["extra_panel_cost"] / row["averted"]
        if b > 0:
            return (round(b, 2), f"acting on a result (IVF with PGT, prenatal diagnosis) could cost up to ${b:,.2f} per "
                                 f"averted birth before the expanded panel's net value turns negative")
    return (None, "the expanded panel does not pay for itself here even if acting on a result cost nothing")


def partner_relationship_risk() -> dict:
    """The published risk for a child of first-cousin parents. Conditional on a partner's relationship to the person;
    the same for every ROH tier, and not in the dollar figure."""
    rr, lo, hi = FIRST_COUSIN_RR
    r4 = lambda x: round(float(x), 4)  # noqa: E731
    return {"relationship": "first cousins", "outcome": "any congenital anomaly", "relative_risk": rr,
            "relative_risk_range": [lo, hi], "baseline": r4(NATIONAL_ANOMALY_RATE),
            "absolute": r4(NATIONAL_ANOMALY_RATE * rr),
            "absolute_range": [r4(NATIONAL_ANOMALY_RATE * lo), r4(NATIONAL_ANOMALY_RATE * hi)],
            "basis": (f"{_SHERIDAN}; the absolute figure applies the Bradford relative risk to the national rate, a "
                      "derived step"),
            "applies_to": ("a child whose parents are first cousins: it depends on a partner's relationship to you, not "
                           "on your own F_ROH, which describes your parents"),
            "in_value": False}


def roh_panel_value(tier: str | None) -> dict:
    """The valued row for an ROH tier ("none", "founder", "recent"), or for ROH not assessed (`tier` None)."""
    preg = PREGNANCIES[0]
    if tier in YIELD_MULTIPLIER:
        m, m_lo, m_hi = YIELD_MULTIPLIER[tier]
        base, lo, hi = (_per_couple(m, preg), _per_couple(m_lo, PREGNANCIES[1]), _per_couple(m_hi, PREGNANCIES[2]))
        basis = f"ROH tier '{tier}': yield multiplier {m:g} (range {m_lo:g} to {m_hi:g}), an assumption"
    else:
        base, lo, hi = _expected(0, preg), _expected(1, PREGNANCIES[1]), _expected(2, PREGNANCIES[2])
        basis = ("ROH not assessed for this input: the population expectation over the tiers (recent share "
                 f"{TIER_SHARE['recent'][0]:.5f}, founder share {TIER_SHARE['founder'][0]:g}, both assumptions)")
    r2 = lambda x: round(float(x), 2)  # noqa: E731
    wtp = float(ep.value("wtp_per_qaly"))
    breakeven, breakeven_note = _breakeven(base)
    return {
        "label": HYPOTHETICAL_LABEL, "caveat": CAVEAT, "assessed": tier in YIELD_MULTIPLIER, "tier": tier,
        "in_totals": False, "basis": basis,
        "decision": "an expanded carrier panel rather than a guideline panel (CF and SMA), per couple, before a pregnancy",
        "roh_value": r2(base["roh_value"]), "roh_value_range": [r2(lo["roh_value"]), r2(hi["roh_value"])],
        "panel_benefit": r2(base["benefit"]), "panel_net": r2(base["net"]),
        "panel_net_range": [r2(lo["net"]), r2(hi["net"])], "extra_panel_cost": r2(base["extra_panel_cost"]),
        "expected_averted_births": round(base["averted"], 6),
        "value_per_averted_birth": r2(base["per_averted_birth"]),
        "treatment_cost_saved_per_averted_birth": r2(MARGINAL_COST_SAVING_USD),
        "treatment_cost_saved_per_averted_birth_aud": r2(MARGINAL_COST_SAVING_AUD),
        "lifetime_cost_per_affected_child": r2(LIFETIME_COST_USD),                # the all-conditions average: shown for reference, NOT used in the value
        "lifetime_cost_per_affected_child_aud": r2(LIFETIME_COST_AUD),
        "qaly_per_averted_birth": round(QALY_PER_AVERTED_BIRTH, 3),
        "qaly_per_averted_birth_flag": QALY_FLAG, "qaly_per_averted_birth_citation": QALY_CITATION,
        "qaly_value_per_averted_birth": r2(QALY_PER_AVERTED_BIRTH * wtp),
        "averted_share": round(AVERTED_SHARE, 4),
        "acting_breakeven": breakeven, "acting_breakeven_note": breakeven_note,
        "benefit_counted": ("each averted affected birth, at the treatment cost it saves at the margin (expanded panel against the "
                            "3-gene panel) plus its QALYs at the registry's willingness to pay"),
        "not_charged": "the cost of acting on a result (IVF with PGT, prenatal diagnosis): this row imports no uptake for those routes; the carrier arm charges a sourced upper bound per use",
        "uptake": [
            ("couples who take up screening", SCREENING_UPTAKE,
             "Schofield 2025 base case; divided out, because this row assumes the couple screened"),
            ("termination of an affected pregnancy", TERMINATION_UPTAKE, "Schofield 2025, modeled at 50%"),
            ("IVF with preimplantation genetic testing", IVF_PGT_UPTAKE_2023,
             "Schofield 2023, PMID 36789890; the 2025 model takes its rate from the literature without printing it"),
            ("prenatal diagnosis", PRENATAL_DIAGNOSIS_UPTAKE_2023,
             "Schofield 2023, PMID 36789890; the 2025 model takes its rate from the literature without printing it"),
            ("affected births averted once a couple has screened (the model's output)", round(AVERTED_SHARE, 4),
             "Schofield 2025: 2,067 of 7,623 at 50% uptake, divided by 0.50, derived"),
        ],
        "partner_relationship": partner_relationship_risk(),
        "notes": list(NOTES),
        "inputs": [
            ("extra at-risk pregnancies found per pregnancy", r2(EXPANDED_PER_100K - GUIDELINE_PER_100K) / 1e5, _HAQUE),
            ("affected births averted once a couple has screened", round(AVERTED_SHARE, 4),
             _SCHOFIELD + "; 2,067 / 7,623 / 0.50, derived"),
            ("treatment cost saved per extra averted birth, USD (USED)", r2(MARGINAL_COST_SAVING_USD),
             f"{QALY_CITATION.split(',')[0]} 2025, Table 1 (PMID 40240435): ((1.71 - 0.1502) - (1.70 - 0.2719)) billion over 1,983 more births averted, "
             f"A${MARGINAL_COST_SAVING_AUD:,.2f} in 2021-22 Australian dollars (A$61 to 71 thousand inside the printed rounding), discounted at 5%, "
             f"converted at the Federal Reserve's 2022 annual-average rate and moved to the price year ({ep.price_year()}) by CPI-U medical care; derived"),
            ("lifetime treatment cost per affected child, USD (for reference, NOT used)", r2(LIFETIME_COST_USD),
             f"{_SCHOFIELD}; the average over 569 conditions, A${LIFETIME_COST_AUD:,.2f} in 2021-22 Australian dollars, "
             f"discounted at 5%, converted the same way; dominated by conditions the 3-gene panel already averts, so not the births this decision adds"),
            ("QALYs per averted affected birth (" + QALY_FLAG.split(':')[0] + ")", round(QALY_PER_AVERTED_BIRTH, 3),
             _SCHOFIELD + "; 9,438 / 1,983, derived, discounted at 5%. " + QALY_FLAG + ". " + QALY_CITATION),
            ("willingness to pay per QALY", wtp, "engine registry"),
            ("extra panel cost per couple", r2(base["extra_panel_cost"]), _CLFS),
            ("planned pregnancies per couple", PREGNANCIES[0], f"assumption, range {PREGNANCIES[1]:g} to {PREGNANCIES[2]:g}"),
            ("ROH-tier yield multiplier", YIELD_MULTIPLIER.get(tier, (None,))[0] if tier else None,
             "assumption: none 1, founder 2 (1.5 to 4), recent 5 (1 to 20); not assessed takes the tier shares"),
        ],
    }
