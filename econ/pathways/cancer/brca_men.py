# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""A man with a BRCA1/2 pathogenic variant: the two decisions beyond prostate
screening (2026-09-27, research/brca2_male_pathways, primary texts checked).

PANCREATIC SURVEILLANCE. NCCN v2.2026 (Cheng 2026, PMID 41671423) supports
considering screening for a BRCA2 carrier from 50 with no family history
required. The one US cost-effectiveness model specific to BRCA2 and to sex,
Peters 2024 (JCO Oncol Pract, PMID 38086003, PMC10911581), Table 2, men:
every strategy costs more than $100,000 per QALY against no screening. The
strategies are ALTERNATIVES OF ONE DECISION, priced per man, and "no
screening" is a feasible strategy: the highest expected NMB is selected, so
the decision's value is $0 and each screening strategy's negative NMB stays
visible beside it (no positive floor, no forced value).

RELATIVES' CASCADE. Guzauskas 2020 (JAMA Netw Open, PMID 33119106,
PMC7596578), US population HBOC screening of women, 2019 USD, 3%, health
care sector: "For a 45-year-old woman, the incremental cost and QALYs gained
decreased by approximately $1 000 000 and 27" (per 100,000 screened) when
cascade testing was excluded; 30-year-olds $900,000 and 25; carrier
prevalence 0.495% over eight genes (BRCA2 0.290 of it). Per index carrier,
the increment is divided by that prevalence, as the Lynch cascade is. The
source's index is a woman and its relatives are mothers, sisters and
daughters; a man's female relatives are valued the same way by assumption,
and his male relatives (whose own prostate screening would count) are not
counted, so the figure understates on that side.
"""
from __future__ import annotations
# Restructure Phase 5: `econ.brca_men` (the old name) is an alias of this module; registering it before anything else
# runs keeps an import of the old name that happens while this module loads (an import cycle) working as before.
import sys as _sys  # noqa: E402
if __name__ != "__main__":   # run as a script, it stays a separate copy, as before
    _sys.modules["econ.brca_men"] = _sys.modules[__name__]
    setattr(_sys.modules["econ"], "brca_men", _sys.modules[__name__])

PETERS = "PMID 38086003"
PETERS_REF = ("Peters 2024, JCO Oncol Pract, Table 2, BRCA2 men (RR 6.2), per "
              "man against no screening; 2019 USD, 3%, health care sector")
GUZ20 = "PMID 33119106"
GUZ20_REF = ("Guzauskas 2020, JAMA Netw Open, Results (Scenario analyses, "
             "Cascade testing) and Table 1 (HBOC prevalence 0.495%)")
DAYS_PER_YEAR = 365.25
#: the price year of both sources' costs (Peters 2024, Table 2; Guzauskas 2020): their costs are 2019 USD and are restated to the engine's price year where they are used (E-100)
SOURCE_PRICE_YEAR = 2019
#: the cohort Peters starts, free of diagnosed cancer, at 40
PETERS_COHORT_AGE = 40.0

#: (strategy, first screen age, incremental cost $, incremental QALY-days)
PANCREAS_MEN = (
    ("once at 60", 60, 1_400.0, 3.0),
    ("annual from 65", 65, 5_300.0, 8.9),
    ("every 2 years from 60", 60, 5_700.0, 9.5),
    ("annual from 60", 60, 8_600.0, 13.0),
    ("annual from 55", 55, 12_100.0, 16.0),
    ("annual from 50", 50, 16_600.0, 16.0),
)

#: (index age, relatives' cost per person screened $, relatives' QALYs per
#: person screened): the scenario without cascade testing, per 100,000
CASCADE_ROWS = ((30.0, 900_000.0 / 100_000, 25.0 / 100_000),
                (45.0, 1_000_000.0 / 100_000, 27.0 / 100_000))
HBOC_PREVALENCE = 0.00495


def pancreas_strategies(age: float | None):
    """[(strategy, dqaly, dcost_2019, factor)] restated to the person's age,
    or [] outside the ages the published strategies all lie ahead of."""
    if age is None or not (PETERS_COHORT_AGE <= float(age) < 50.0):
        return []
    f = 1.03 ** (float(age) - PETERS_COHORT_AGE)
    return [(name, days / DAYS_PER_YEAR * f, cost * f, f)
            for name, _start, cost, days in PANCREAS_MEN]


def cascade_row(age: float | None):
    """(source index age, relatives' QALYs and cost per person screened), the
    source row nearest the person's age within 25-55, else None."""
    if age is None or not (25.0 <= float(age) <= 55.0):
        return None
    return min(CASCADE_ROWS, key=lambda r: abs(r[0] - float(age)))
