# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""How much of its accuracy a European-derived polygenic score keeps in other ancestries.

Most genome-wide association studies were run on people of European ancestry. Linkage disequilibrium, allele frequencies and
effect sizes differ across populations, so a score built there loses accuracy elsewhere: the share of its R-squared it retains is
about 0.65 in South Asian ancestry, 0.55 in Hispanic or Latino, 0.50 in East Asian and 0.25 in African ancestry (Martin 2019; Wang
2020; Prive 2022, as `risk/genomic_statistics.py` cites them).

Two engine analyses read the table: the distributional cost-effectiveness analysis (`econ/methods/frontier.py`) and the cohort
simulator (`econ/methods/cohort_simulator.py`). `risk.genomic_statistics.PORTABILITY` holds the same values for the polygenic-score
statistics. The engine cannot import `risk` (`tests/structure/test_engine_boundary.py`), so each side holds a copy, and
`tests/unit/test_engine_boundary_a13.py` pins the two equal. Before 2026-11-23 the engine read the product's table and fell back to
a literal copy of it when the import failed, in two places; this module is that one copy.
"""
from __future__ import annotations

PORTABILITY: dict[str, float] = {
    "european": 1.00, "south_asian": 0.65, "hispanic_latino": 0.55,
    "east_asian": 0.50, "african": 0.25,
}
