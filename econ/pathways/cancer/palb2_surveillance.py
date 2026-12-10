# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""PALB2 pathogenic variant in a woman: MRI surveillance, valued per carrier.

A NATURAL-HISTORY value built from published components; no source prints a
per-carrier dollar figure for PALB2, so none is borrowed.

    genotype (PALB2 PV, woman, identified at age a, no cancer)
      -> changed decision: annual breast MRI from 30 (or from the first
         printed start age at or after a), mammography from 40, to 74
      -> comparator: annual mammography 40-74, the strategy Lowry 2022 compares
         against. It is more intensive than average-risk screening, so this is
         the value of adding MRI for a known carrier, not of identifying her:
         it understates the value of the finding (final audit, 2026-10-23)
      -> outcomes: breast cancer deaths averted and life-years gained per
         1,000 PALB2 carriers, CISNET (two models, age-specific CARRIERS
         penetrance, lifetime 39.5%), Lowry 2022 Table 2
      -> harms and resource use: extra screening exams, false-positive
         screens and benign biopsies per 1,000, Lowry 2022 Table 3
      -> QALYs: each averted death at the age whose remaining life
         expectancy equals the source's life-years per averted death (SSA
         2023 female period table), valued at the engine's discounted QALE
         (NCHS 2024 x EQ-5D-5L norms), discounted from the age at
         identification at 3%
      -> costs (2019 USD): MRI $1,403 per screening year (Guzauskas 2020
         Table 1, US); false-positive recall without biopsy charged one
         diagnostic MRI and a benign biopsy one MRI-guided biopsy (Cott
         Chubiz 2013 cost table, 2010 USD, CPI medical care to 2019);
         exams spread evenly over the screening years and discounted
      -> uptake: 47.4% of US carriers of a high-risk variant (PALB2 among
         them) report consistent annual MRI (Kurian 2025, 9 of 19)

WHAT IS NOT IN IT, AND WHICH WAY IT CUTS
  * The change in cancer TREATMENT cost from stage shift is omitted (no
    source gives the stage distribution by strategy for all cancers, only
    screen-detected ones). Earlier stage is cheaper to treat; survivors add
    continuing care. The sign is not established, so the omission is a
    declared assumption and the row is research, never evidence.
  * Disutility of false positives is omitted (Lowry reports none); it would
    lower the value.
  * Ages at identification above 40: Lowry prints no MRI start later than
    40, and nothing is extrapolated.

The result is NEGATIVE at $100,000/QALY: roughly $285,000 per QALY at 30, in
line with the published US analogue for BRCA2 carriers, a higher-risk group
(Cott Chubiz 2013: $215,700 per QALY for alternating MRI/mammography from 30).
That is the finding. Risk-reducing surgery is a separate strategy
(`surgery_if_chosen`), valued only for a woman who chooses it.
"""
from __future__ import annotations
# Restructure Phase 5: `econ.palb2_surveillance` (the old name) is an alias of this module; registering it before anything else
# runs keeps an import of the old name that happens while this module loads (an import cycle) working as before.
import sys as _sys  # noqa: E402
if __name__ != "__main__":   # run as a script, it stays a separate copy, as before
    _sys.modules["econ.palb2_surveillance"] = _sys.modules[__name__]
    setattr(_sys.modules["econ"], "palb2_surveillance", _sys.modules[__name__])

import csv
import pathlib

from econ.parameters.params import value as _param_value

ROOT = pathlib.Path(__file__).resolve().parents[3]

LOWRY = "Lowry KP et al. JAMA Oncol 2022;8(4):587-596, PMID 35175286, PMC8855312"
GUZ20 = "Guzauskas GF et al. JAMA Netw Open 2020;3:e2022874, PMID 33119106"
COTT = "Cott Chubiz JE et al. Cancer 2013;119:1266-76, PMID 23184400, PMC3586945"
KURIAN = "Kurian AW et al. JAMA Netw Open 2025, PMID 39804645, PMC11731224"
WEI = "Wei X et al. JAMA Netw Open 2024, PMID 38334999, PMC10858404"
GUO = "Guo F et al. 2024, PMID 38353949, PMC10867683"

#: Lowry 2022, PALB2 columns, per 1,000 women, model means.
#: start age -> (life-years gained, deaths averted, total screens,
#:               false-positive screens, benign biopsies), each vs no screening
LOWRY_PALB2 = {
    "mammography_40": (621.0, 29.7, 27_412.0, 2_092.0, 279.0),
    40: (921.0, 42.4, 52_814.0, 4_233.0, 1_109.0),
    35: (992.0, 44.0, 57_392.0, 4_661.0, 1_280.0),
    30: (1_025.0, 44.7, 61_694.0, 5_075.0, 1_439.0),
}
LOWRY_PRINTED = (
    "Table 2 PALB2: mammography 40 y 621 LYG / 29.7 deaths averted; +MRI 40 y "
    "921 / 42.4; +MRI 35 y 992 / 44.0; +MRI 30 y 1025 / 44.7 per 1000",
    "Table 3 PALB2: total screens 27 412 / 52 814 / 57 392 / 61 694; false "
    "positives 2092 / 4233 / 4661 / 5075; benign biopsies 279 / 1109 / 1280 / 1439")
SCREEN_END = 74.0

MRI_COST_2019 = 1_403.0          # GUZ20 Table 1, per year of intense screening
DIAG_MRI_2010 = 619.0            # COTT cost table, screening breast MRI
MRI_BIOPSY_2010 = 1_517.0        # COTT cost table, MRI-guided biopsy
CPI_2010_TO_2019 = 498.413 / 388.436   # BLS CUUR0000SAM annual averages
UPTAKE = 0.474                   # KURIAN: 9 of 19 consistent annual MRI
UPTAKE_RANGE = (0.442, 0.512)    # first-year 19/43; ever 22/43
RATE = _param_value("discount_rate")  # the registry's discount_rate (3%)


def _female_ex() -> dict[int, float]:
    p = ROOT / "data" / "econ" / "mortality" / "ssa_period_life_table_2023_TR2026.csv"
    out = {}
    with p.open() as f:
        for r in csv.DictReader(f):
            if r["sex"] == "Female":
                out[int(r["age"])] = float(r["ex_published"])
    return out


def age_for_remaining_le(years: float) -> float:
    """The age at which SSA 2023 female remaining life expectancy equals
    `years`, linear between single years."""
    ex = _female_ex()
    ages = sorted(ex)
    for a, b in zip(ages, ages[1:]):
        if ex[a] >= years >= ex[b]:
            return a + (ex[a] - years) / (ex[a] - ex[b])
    return float(ages[-1])


def start_age_for(age: float) -> int | None:
    """The printed MRI start age a carrier identified at `age` can still
    follow: the first at or after her age, never earlier than the guideline
    start of 30. None above 40 (not printed; not extrapolated)."""
    for s in (30, 35, 40):
        if age <= s:
            return s
    return None


def _avg_discount(a: float, lo: float, hi: float) -> float:
    years = [t for t in range(int(round(lo)), int(round(hi)) + 1)]
    return sum((1 + RATE) ** -(t - a) for t in years) / len(years)


def per_carrier(age: float) -> dict | None:
    """QALYs and 2019-USD cost per carrier identified at `age`, at full
    uptake, against annual mammography 40-74. None where not printed."""
    from econ.totals.modeled_total import qale_at
    s = start_age_for(float(age))
    if s is None:
        return None
    lyg, deaths, exams, fp, bx = (x - y for x, y in
                                  zip(LOWRY_PALB2[s], LOWRY_PALB2["mammography_40"]))
    d_death = deaths / 1000.0
    ly_per_death = lyg / deaths
    d_age = age_for_remaining_le(ly_per_death)
    dq = d_death * qale_at(d_age) * (1 + RATE) ** -(d_age - float(age))
    df = _avg_discount(float(age), max(float(s), float(age)), SCREEN_END)
    mri = exams / 1000.0 * MRI_COST_2019 * df
    recall = (fp - bx) / 1000.0 * DIAG_MRI_2010 * CPI_2010_TO_2019 * df
    biopsy = bx / 1000.0 * MRI_BIOPSY_2010 * CPI_2010_TO_2019 * df
    cost = mri + recall + biopsy
    return {"age": float(age), "mri_start": s, "qaly": dq, "cost": cost,
            "deaths_averted": d_death, "ly_per_death": ly_per_death,
            "age_of_averted_death": d_age, "extra_exams": exams / 1000.0,
            "false_positives": fp / 1000.0, "benign_biopsies": bx / 1000.0,
            "mri_cost": mri, "recall_cost": recall, "biopsy_cost": biopsy,
            "icer": cost / dq if dq > 0 else None}


#: Rows for the carrier-value registry: (age at identification, QALY, cost),
#: at the ages whose strategy Lowry prints (25-40).
def carrier_rows() -> tuple[tuple[float, float, float], ...]:
    out = []
    for a in (25, 30, 35, 40):
        r = per_carrier(a)
        out.append((float(a), round(r["qaly"], 4), round(r["cost"], 2)))
    return tuple(out)


# ── risk-reducing surgery: valued only if chosen ────────────────────────────

#: Wei 2024 (UK payer, lifetime, 3.5%, 2021 GBP, carriers aged 30, 100%
#: uptake): mastectomy at 40 + salpingo-oophorectomy at 45 against
#: high-risk surveillance + tamoxifen from 30. Table 2: 20.44 vs 18.77 QALYs,
#: GBP 14,337 vs 10,376.
WEI_DQALY = 20.44 - 18.77
WEI_DCOST_2019_USD = (14_337 - 10_376) * 1.38 * (498.413 / 525.276)


#: WHAT THE SURGERY FIGURE IS, verified against Wei 2024 Table 2 (2026-09-26):
#: the strategy "RRM at 40 + RRSO at 45" against "high-risk surveillance +
#: tamoxifen from 30" among women ALREADY KNOWN to carry PALB2 -- not against
#: a woman without the result; +1.67 QALY and +GBP 3,961 per carrier (the
#: published ICER GBP 2,381/QALY reproduces: 3,961 / 1.67 = 2,372, rounding);
#: UK NHS payer, 2021 GBP, 3.5%, lifetime, identified at 30, 100% uptake,
#: 53% lifetime breast risk (Lowry: 39.5%), 16.3% tamoxifen uptake. The
#: dollar cost uses the source's own 1.38 exchange rate (not PPP) and US
#: medical CPI 2021->2019. US unit costs are far higher (GUZ20: RRM $22,110,
#: RRSO $8,476), so the cost side does not transfer; the QALY side rests on
#: the higher penetrance. Hence context-conditional and never summed.
WEI_TRANSFER = ("UK NHS payer, 2021 GBP at the source's 1.38 exchange rate, "
                "3.5% discounting, lifetime, identified at 30, 100% uptake, "
                "53% lifetime breast risk; comparator: known-carrier "
                "surveillance + tamoxifen; not transferred to US costs")


def surgery_if_chosen(wtp: float) -> dict:
    """The value of risk-reducing surgery for a PALB2 carrier who chooses
    it, against surveillance. Context-conditional: it depends on a choice
    the report does not make for her, a UK cost base and Wei's 53% lifetime
    risk (Lowry's is 39.5%), so it is shown and never summed."""
    return {"dqaly": WEI_DQALY, "dcost_usd_2019": WEI_DCOST_2019_USD,
            "value_if_chosen": WEI_DQALY * wtp - WEI_DCOST_2019_USD,
            "uptake_reference": {"mastectomy": 0.47, "salpingo_oophorectomy": 0.55,
                                 "source": GUO},
            "health_value": WEI_DQALY * wtp, "transfer": WEI_TRANSFER,
            "source": WEI}


# ── US-reconstructed cost side for the surgery strategy (2026-09-26) ────────
#: Wei 2024 text: vs surveillance + tamoxifen, RRM 40 + RRSO 45 prevents, per
#: 1,000 PALB2 carriers, "422 BC cases and 42 OC cases along with 102 BC deaths
#: and 28 OC deaths". The QALY difference is Wei's; every cost below is a US
#: 2019-dollar unit cost from Guzauskas 2020 Table 1.
WEI_PREVENTED = {"bc_cases": 0.422, "oc_cases": 0.042,
                 "bc_deaths": 0.102, "oc_deaths": 0.028}
US_RRM, US_RRSO = 22_110.0, 8_476.0              # GUZ20, 2019 USD
US_MAMMO = 228.0                                  # GUZ20, per year
US_BC_INITIAL, US_BC_LAST = 83_633.0, 68_022.0    # GUZ20, <65 y
US_OC_INITIAL, US_OC_LAST = 133_121.0, 93_005.0
#: ASSUMED event ages (no source prints the timing of prevented events for
#: PALB2): breast cancer diagnosed at 52 and death at 57 (Lowry's life-years
#: per averted death imply ~57), ovarian cancer at 60 and death at 63.
EVENT_AGES = {"bc_case": 52.0, "bc_death": 57.0, "oc_case": 60.0,
              "oc_death": 63.0}
LOWRY_LIFETIME_RISK, WEI_LIFETIME_RISK = 0.395, 0.53


def _df(t: float, a: float) -> float:
    return (1 + RATE) ** -(t - a)


def surgery_us_reconstructed(wtp: float, age: float = 30.0) -> dict:
    """INMB_US = wtp x dQALY_Wei - dCost_US, for a carrier identified at 30
    who chooses mastectomy at 40 and salpingo-oophorectomy at 45.

    dCost_US = surgery - surveillance no longer needed after mastectomy
    (Wei's arm: MRI 30-49 and mammography 40-69) - initial and last-year
    treatment of the cancers Wei says are prevented. Continuing-care costs
    of survivors are omitted (they would raise the saving). Survival to each
    screening year is not modeled (it would lower the surveillance saving
    slightly)."""
    a = float(age)
    surgery = US_RRM * _df(40, a) + US_RRSO * _df(45, a)
    mri_avoided = sum(MRI_COST_2019 * _df(t, a) for t in range(40, 50))
    mammo_avoided = sum(US_MAMMO * _df(t, a) for t in range(40, 70))
    p = WEI_PREVENTED
    treatment_avoided = (
        p["bc_cases"] * US_BC_INITIAL * _df(EVENT_AGES["bc_case"], a)
        + p["bc_deaths"] * US_BC_LAST * _df(EVENT_AGES["bc_death"], a)
        + p["oc_cases"] * US_OC_INITIAL * _df(EVENT_AGES["oc_case"], a)
        + p["oc_deaths"] * US_OC_LAST * _df(EVENT_AGES["oc_death"], a))
    dcost = surgery - mri_avoided - mammo_avoided - treatment_avoided
    scaled_q = WEI_DQALY * LOWRY_LIFETIME_RISK / WEI_LIFETIME_RISK
    return {"dqaly_wei": WEI_DQALY, "dcost_us": dcost,
            "inmb_us": WEI_DQALY * wtp - dcost,
            # sensitivity: QALY gain scaled to Lowry's lower penetrance
            # (proportional; an assumption, prevented events scaled alike)
            "dqaly_scaled_to_lowry_risk": scaled_q,
            "inmb_us_scaled": scaled_q * wtp - (
                surgery - mri_avoided - mammo_avoided
                - treatment_avoided * LOWRY_LIFETIME_RISK / WEI_LIFETIME_RISK),
            "components": {"surgery": surgery, "mri_avoided": mri_avoided,
                           "mammography_avoided": mammo_avoided,
                           "treatment_avoided": treatment_avoided},
            "assumptions": ["event ages " + ", ".join(
                f"{k} {v:g}" for k, v in EVENT_AGES.items()),
                "survivors' continuing-care costs omitted",
                "Wei's QALY difference at 3.5% discounting, 53% lifetime risk"],
            "sources": [WEI, GUZ20]}
