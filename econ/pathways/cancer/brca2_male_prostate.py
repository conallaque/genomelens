# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""BRCA2 in a man: PSA-based prostate screening, from the UK National Screening
Committee's commissioned model (2026-09-26).

THE ONLY PRINTED ECONOMICS FOR THIS DECISION. No US or peer-reviewed model of
prostate screening against none in unaffected male BRCA2 carriers was found
(research_brca_male/male_brca2_economics_2026-09-26.md: 7 briefed queries, 18
synonym sets, PubMed and Europe PMC). The UK NSC/SENSS report, "Cost-
effectiveness of Prostate Cancer Screening for Men of Average and High Risk",
v4 April 2026 FINAL (ScHARR microsimulation; gray literature, 279 pp.),
prints per man with a known BRCA2 variant the incremental cost and QALYs of
each screening strategy (PSA -> MRI -> biopsy) against no screening.

INCIDENTAL CARRIER = POPULATION RISK. Scenario 1 uses UK Biobank risk (OR
2.46) and the CAP trial's 36% uptake: the closest to a man found by genome
sequencing without a family history (the report warns UK Biobank may
understate risk). Scenario 4 (Nyberg risk, OR 5.83, family-clinic men, full
uptake) is the UK NSC's recommended group -- men WITH a family history -- and
is shown as that context's value, never counted for an incidental carrier.

FIFTEEN STRATEGIES ARE ALTERNATIVES FOR ONE DECISION (Table 45 prints 15;
before 2026-09-28 eight were missing). Their values come from one model under
one set of assumptions, so the engine selects the highest expected NMB at its
own threshold ($100,000 per QALY; at the UK's GBP 20,000 a one-off screen at
50 ranks first by mean iNMB, GBP 9.74); the others stay visible.

TRANSFER, STATED: NHS 2022/23 costs converted at the 2022 exchange rate and
restated to 2019 USD (US prices are higher, so the cost side is understated);
the source discounts at 3.5% (the engine 3%); outcomes are per man invited at
36% uptake. Research-tier (EXPECTED / MODELED), never evidence-supported.

DISCOUNT ORIGIN (source check, 2026-09-28). The cohort enters the model at 20
(p.87), but costs and QALYs are discounted "from the cycle corresponding to the
first screening intervention" (p.87), and in the probabilistic analysis "from
the cycle of the youngest age for all interventions" (p.92). For Table 45 that
is 45, so its rows are present values at age 45: at the assumed age of 45 no
restatement is needed. (An earlier note here guessed discounting from entry at
20 and an understatement of up to 2.4x; the report's own rules exclude that,
and its no-screening QALY levels match an age-45 origin.) Held, not restated:
a man identified after 45 would be owed about x1.035^(a-45) (more, once
survival to that age is conditioned on), one identified before 45 less. Table
47's origin is not printed; its run includes strategies starting at 40, so its
value at 45 could be understated by up to 1.035^5 (about 1.19); not applied.
"""
from __future__ import annotations
# Restructure Phase 5: `econ.brca2_male_prostate` (the old name) is an alias of this module; registering it before anything else
# runs keeps an import of the old name that happens while this module loads (an import cycle) working as before.
import sys as _sys  # noqa: E402
if __name__ != "__main__":   # run as a script, it stays a separate copy, as before
    _sys.modules["econ.brca2_male_prostate"] = _sys.modules[__name__]
    setattr(_sys.modules["econ"], "brca2_male_prostate", _sys.modules[__name__])

SOURCE = ("UK NSC / SENSS (ScHARR) 2026, Cost-effectiveness of Prostate Cancer "
          "Screening for Men of Average and High Risk, v4 April 2026 FINAL")
USD_PER_GBP_2022 = 1.2371          # FRED AEXUSUK (Federal Reserve), 2022 annual
FX_SOURCE = "FRED AEXUSUK (Federal Reserve G.5A), 2022 annual average"
PRICE_YEAR_GBP = 2022              # "2022/23 GBP" (Table 45 header)

#: Table 45 (v4 pp.208-210), BRCA2, Scenario 1, probabilistic, per man
#: invited: (strategy, first screen age, dcost GBP, dQALY, printed GBP iNMB at
#: GBP 20,000), all 15 rows in printed order, values as printed (one decimal
#: where the table prints one). The Figure 106 legend (p.207) says "50-63
#: (every three years)"; Tables 45 and 46 say 50-62, used here.
SCENARIO1 = (
    ("one-off PSA screen at 45", 45, 9.54, 0.0005, 0.91),
    ("biennial PSA screening 45-61", 45, 142.26, 0.0060, -22.39),
    ("one-off PSA screen at 48", 48, 11.63, 0.0010, 8.39),
    ("one-off PSA screen at 50", 50, 13.63, 0.0012, 9.74),
    ("biennial PSA screening 50-62", 50, 130.09, 0.0052, -25.13),
    ("3-yearly PSA screening 50-62", 50, 98.78, 0.0043, -13.1),
    ("4-yearly PSA screening 50-62", 50, 80.95, 0.0036, -8.13),
    ("one-off PSA screen at 55", 55, 19.48, 0.0013, 6.20),
    ("annual PSA screening 55-60", 55, 113.66, 0.0045, -23.43),
    ("annual PSA screening 55-62", 55, 151.21, 0.0048, -54.70),
    ("one-off PSA screen at 58", 58, 23.78, 0.0012, 0.76),
    ("one-off PSA screen at 60", 60, 27.06, 0.0009, -8.07),
    ("one-off PSA screen at 62", 62, 30.71, 0.0008, -15.02),
    ("one-off PSA screen at 65", 65, 35.81, 0.0005, -26.3),
    ("one-off PSA screen at 68", 68, 39.96, 0.0002, -36.43),
)
#: Table 47 (v4 p.213), the 1M-man run the text (p.211) attributes to
#: Scenario 4 (Nyberg risk, full uptake): biennial 45-61.
SCENARIO4_BIENNIAL_45_61 = (272.87, 0.0147, 20.21)


def check_printed() -> list[str]:
    """The printed iNMB at GBP 20,000 is reproduced from the printed cost and
    QALYs (rounded QALYs: within GBP 1.5)."""
    bad = []
    for name, _a, dc, dq, inmb in SCENARIO1:
        if abs((dq * 20_000.0 - dc) - inmb) > 1.5:
            bad.append(name)
    return bad
