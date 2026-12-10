# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""usage: lynch_published_fixture.py OUT.csv     Writes, for each Lynch gene, the engine's recomputation of Kastrinos 2021, Table 2 (the secondary
published-strategy comparison carried beside each Lynch decision), in the form tools/lynch_published_check.py and
tools/lynch_published_check.R recompute independently from the source's own table. PUBLIC DATA ONLY."""
# Restructure Phase 6: `tools.lynch_published_fixture` (the old name) is an alias of this module; registering it before anything else
# runs keeps an import of the old name that happens while this module loads (an import cycle) working as before.
import sys as _sys  # noqa: E402

if __name__ != "__main__" and "tools" in _sys.modules:   # as a script it stays a separate copy, as before
    _sys.modules["tools.lynch_published_fixture"] = _sys.modules[__name__]
    setattr(_sys.modules["tools"], "lynch_published_fixture", _sys.modules[__name__])
import csv
import re
import sys

from econ.parameters.params import value as _param_value
from econ.totals import modeled_total as mt

WTP = _param_value("wtp_per_qaly")
_CODE = {"frontier": "F", "dominated": "D", "extended-dominated": "E"}


def _printed(name: str) -> str:
    m = re.match(r"colonoscopy every (\d+) years from age (\d+)", name or "")
    return f"Q{m.group(1)}Y, Start age {m.group(2)}" if m else ""


def rows() -> list:
    out = []
    for g in ("MLH1", "MSH2", "MSH6", "PMS2"):
        c = mt.lynch_published_strategy_comparison(g, WTP)
        nxt, least = c["comparisons"]
        out.append({"gene": g, "optimal": _printed(c["optimal_strategy"]), "wtp": WTP,
                    "nmb_next": "" if nxt["nmb_at_wtp"] is None else nxt["nmb_at_wtp"], "nmb_least": least["nmb_at_wtp"],
                    "classes": "".join(_CODE[x["class"]] for x in c["strategies"]),
                    "icers_not_reproduced": c["reproduction"]["printed_icers_not_reproduced"]})
    return out


if __name__ == "__main__":
    r = rows()
    with open(sys.argv[1], "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(r[0]))
        w.writeheader()
        w.writerows(r)
