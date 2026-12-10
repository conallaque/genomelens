# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Independent EVSI for the lipid panel. Imports nothing from `econ.lipid_evsi`.

Written from the definition rather than from the implementation, so agreement
is evidence. It reads the same artifact and calls the same PREVENT function --
those are the inputs under test, not the arithmetic under test -- and rebuilds
the preposterior from scratch:

    V_current = max over actions of the weighted mean net benefit
    V_sample  = weighted mean of the best net benefit in each state
    EVSI      = V_sample - V_current
"""

import json
from pathlib import Path

ARTIFACT = (Path(__file__).resolve().parents[2]
            / "data" / "nhanes" / "lipid_prior_2021_2023.json")


def oracle_evsi(*, sex, age, sbp, egfr, statin_cost, rrr, loss,
                smoking=0, diabetes=0, states=None):
    from wellness.bloodwork import prevent_ascvd_10yr_detailed as prevent

    if states is None:
        key = f"{sex}:{int(age) // 10 * 10}-{int(age) // 10 * 10 + 9}"
        states = json.loads(ARTIFACT.read_text())["strata"][key]["states"]
    usable = [(tc, hdl, w) for tc, hdl, w in states
              if 130.0 <= tc <= 320.0 and 20.0 <= hdl <= 100.0]
    total = sum(w for _, _, w in usable)

    weighted_none = weighted_statin = best_total = 0.0
    switch_none = switch_statin = 0.0
    for tc, hdl, w in usable:
        p = w / total
        risk = prevent(sex=sex, age=age, total_chol=tc, hdl=hdl, sbp=sbp,
                       egfr=egfr, smoking=smoking, diabetes=diabetes)[0] / 100.0
        none = -risk * loss
        statin = -statin_cost - risk * (1.0 - rrr) * loss
        weighted_none += p * none
        weighted_statin += p * statin
        best_total += p * (none if none > statin else statin)
        if statin > none:
            switch_statin += p
        else:
            switch_none += p

    v_current = max(weighted_none, weighted_statin)
    prior_is_statin = weighted_statin > weighted_none
    switch = switch_none if prior_is_statin else switch_statin
    return {"evsi": best_total - v_current, "switch": switch,
            "v_current": v_current, "v_sample": best_total,
            "n": len(usable)}
