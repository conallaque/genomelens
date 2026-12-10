# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""E-368 (2026-11-26, the integrator's batch-3 smoke): `_mr_findings` gives each outcome ONE row, the one with the largest avoidable cost, and a row that fails a test never holds the slot.

The slot was taken when a row was first seen, BEFORE the `avoidable_cost < 100` test, so a row barely above RR 1.0 (CAD at RR 1.01 is $85) held the outcome's slot and hid every later row for it. A public
genome whose LDL to coronary artery disease row moved from RR 0.55 to RR 1.01 lost BMI to coronary artery disease (RR 1.14, $1,190) from the economic findings while the report's own MR table still
printed it. First come was arbitrary as well (the library lists LDL before BMI), so the rule is now order-independent: the largest avoidable cost keeps the slot, and a tie goes to the earlier row.
No row is valued from here (`_MR_NOT_VALUED`), so no priced figure moves. Synthetic inputs only.
"""
from __future__ import annotations

import itertools
from unittest import mock

import pandas as pd
import pytest

from econ.totals import health_economics as he
from risk import mendelian_randomization as mr_module
from risk.mendelian_randomization import MR_LIBRARY, analyze_mr

CAD, T2D = "Coronary Artery Disease", "Type 2 Diabetes"


def _row(exposure: str, rr, outcome: str = CAD, status: str | None = None) -> dict:
    return {"status": status or he._MR_STATUS_COMPUTED, "outcome": outcome, "exposure": exposure, "outcome_relative_risk": rr, "n_used": 4}


def _shown(rows: list[dict], outcome: str = CAD) -> list[tuple]:
    return [(r["phenotype"], r["outcome_value"]) for r in rows if r["condition"] == outcome]


# ── the producer's rule, on rows of stated relative risk ───────────────────────────────────────────────────────────────────────────

@pytest.mark.parametrize("first", [0.55, 1.01])
def test_the_two_row_cases_of_the_report(first):
    """The integrator's reproduction: RR 0.55 then 1.14 gave one finding, RR 1.01 then 1.14 gave none (the 1.01 row cost $85 and took the slot, then failed the $100 test)."""
    rows = he._mr_findings({"findings": [_row("LDL", first), _row("BMI", 1.14)]})
    assert _shown(rows) == [("BMI", 1190)]


def test_a_small_row_is_listed_and_a_larger_row_of_its_outcome_outweighs_it():
    """R-07 (2026-12-02): no $100 floor. A row of $85 is the only row of its outcome, so it is listed; a larger row of the outcome takes the slot."""
    assert [(r["phenotype"]) for r in he._mr_findings({"findings": [_row("LDL", 1.01)]})] == ["LDL"]                   # $85, shown
    rows = he._mr_findings({"findings": [_row("LDL", 1.01), _row("CRP", 1.02), _row("BMI", 1.14)]})
    assert _shown(rows) == [("BMI", 1190)]                                            # RR 1.02 ($170) passes and is then outweighed by RR 1.14


@pytest.mark.parametrize("order", [(1.05, 1.14), (1.14, 1.05)])
def test_the_largest_row_keeps_the_slot_whatever_order_the_library_lists_it_in(order):
    rows = he._mr_findings({"findings": [_row(f"exposure {i}", rr) for i, rr in enumerate(order)]})
    assert [r["outcome_value"] for r in rows] == [1190]


def test_a_tie_goes_to_the_earlier_row():
    rows = he._mr_findings({"findings": [_row("first", 1.14), _row("second", 1.14)]})
    assert [r["phenotype"] for r in rows] == ["first"]


def test_each_outcome_keeps_its_own_row_and_the_rows_come_out_in_the_order_of_the_findings():
    findings = [_row("LDL", 1.2), _row("BMI", 1.14, T2D), _row("SHBG", 1.3, T2D), _row("Lp(a)", 1.6)]
    rows = he._mr_findings({"findings": findings})
    # in the order of the exposures that were kept (SHBG, then Lp(a)): not by value (Lp(a) is the larger) and not by the order the outcomes were first met (CAD came first)
    assert [(r["condition"], r["phenotype"]) for r in rows] == [(T2D, "SHBG"), (CAD, "Lp(a)")]


def test_rows_that_fail_an_earlier_test_are_still_skipped():
    findings = [_row("a", 1.14, status="insufficient_data"), _row("b", None), _row("c", 1.0), _row("d", 0.55), _row("e", 1.14, "Bone Mineral Density")]
    assert he._mr_findings({"findings": findings}) == []                              # not computed, no RR, no excess, protective, an outcome with no cost
    assert he._mr_findings(None) == [] and he._mr_findings({}) == []


# ── the real library, through `analyze_mr` ─────────────────────────────────────────────────────────────────────────────────────────

_OTHER = {"T": "C", "A": "G", "G": "A", "C": "T"}          # a non-effect letter: only the dose of the effect allele matters


def _frame(doses: dict[str, int]) -> pd.DataFrame:
    """A synthetic genotype frame: each instrument SNP of the library carries the stated dose of its effect allele (0 when not stated)."""
    rows = []
    for entry in MR_LIBRARY:
        for rsid, effect, _beta, _af in entry["exposure_snps"]:
            d = doses.get(rsid, 0)
            rows.append((rsid, "1", 1000 + len(rows), effect * d + _OTHER[effect] * (2 - d)))
    return pd.DataFrame(rows, columns=["rsid", "chromosome", "position", "genotype"]).drop_duplicates("rsid").set_index("rsid", drop=False)


def _library_with_ldl_projected() -> list[dict]:
    """E-115 withheld the LDL entry (its source prints the effect per mmol/L, not per SD), which left BMI the only projected coronary row of any size. The whole-path tests below need two coronary rows, the earlier
    one listed first, so they run the real producer over the real library with the LDL entry restored as it stood before E-115 (0.50 per SD): a stand-in for the path under test, and no claim about LDL."""
    out = []
    for e in MR_LIBRARY:
        if e["exposure"].endswith("LDL cholesterol") and e["outcome"] == CAD:
            e = {k: v for k, v in e.items() if k not in ("projection", "source_finding", "withheld_reason")} | {"mr_beta": 0.50, "mr_unit": "log-OR per 1 SD higher LDL"}
        out.append(e)
    return out


def _mr(doses: dict[str, int]) -> dict:
    """The producer's own output over the library with the LDL stand-in (see `_library_with_ldl_projected`)."""
    with mock.patch.object(mr_module, "MR_LIBRARY", _library_with_ldl_projected()):
        return analyze_mr(_frame(doses), sex="male")


def _cad(mr: dict) -> dict[str, float]:
    return {f["exposure"].split("predicted ")[1].split(" (")[0]: f["outcome_relative_risk"] for f in mr["findings"] if f["outcome"] == CAD and f["status"] == "ok"}


def _value(rr: float, outcome: str = "CAD") -> int:
    """The avoidable cost the producer gives a row of this relative risk (`round((rr - 1) x baseline 10-year risk x cost of the event)`), so that no expected figure is typed here."""
    return round((rr - 1.0) * he.MR_OUTCOME_COSTS[outcome]["baseline_10yr"] * he.MR_OUTCOME_COSTS[outcome]["cost"])


def test_the_whole_path_a_barely_raised_row_no_longer_hides_a_later_row_that_passes():
    """The report's trigger, on the real library: a CAD row barely above RR 1.0 (under the $100 line) listed BEFORE a row that passes. The row that passes is BMI to coronary disease at RR 1.05 (one copy
    of rs9939609 and two of rs1421085), the producer's own output (RR 1.04 since E-115 set its beta to the printed odds ratio of 1.36 per SD; it was 1.05 at 0.40). The barely raised row was the coffee row (RR 1.01, $85) until E-114 withheld it (the source found no effect), so it is now the producer's
    LDL row with its relative risk set to 1.01, which is listed before BMI as coffee was; before the fix of the slot the economic findings held no CAD row at all."""
    mr = _mr({"rs9939609": 1, "rs1421085": 2})
    cad = _cad(mr)
    assert cad["BMI"] == 1.04
    assert all(rr <= 1.01 for name, rr in cad.items() if name != "BMI")                # no other row of the outcome competes
    (ldl,) = [f for f in mr["findings"] if f["outcome"] == CAD and f["exposure"].endswith("LDL cholesterol")]
    ldl["outcome_relative_risk"] = 1.01
    assert _value(1.01) < 100 <= _value(1.04)
    shown = _shown(he._mr_findings(mr))
    assert shown == [("Genetically predicted BMI", _value(1.04))]


def test_the_whole_path_the_larger_later_row_beats_the_earlier_one():
    """LDL is listed before BMI (two copies of rs646776 and one of rs693, against two copies of both BMI instruments): both rows pass the $100 line, BMI's relative risk is the larger, and it keeps the outcome's
    slot (first come would have shown LDL). The earlier pair of this test was LDL against Lp(a); E-115 withheld the Lp(a) entry (its source prints no per-SD effect), so BMI is the later row now."""
    mr = _mr({"rs646776": 2, "rs693": 1, "rs9939609": 2, "rs1421085": 2})
    cad = _cad(mr)
    names = [e["exposure"] for e in MR_LIBRARY if e["outcome"] == CAD]
    assert names.index("Genetically predicted LDL cholesterol") < names.index("Genetically predicted BMI")
    assert _value(cad["LDL cholesterol"]) >= 100 and cad["LDL cholesterol"] < cad["BMI"]
    assert _shown(he._mr_findings(mr)) == [("Genetically predicted BMI", _value(cad["BMI"]))]


def test_the_shown_row_does_not_depend_on_the_order_of_the_findings():
    mr = _mr({"rs9939609": 1, "rs1421085": 2})
    cad_rows = [f for f in mr["findings"] if f["outcome"] == CAD and f["status"] == "ok"]
    assert len(cad_rows) >= 3
    seen = {tuple(_shown(he._mr_findings({"findings": list(p)}))) for p in itertools.permutations(cad_rows)}
    assert seen == {(("Genetically predicted BMI", _value(1.04)),)}


def test_with_ldl_withheld_the_real_library_shows_bmi_as_its_one_valued_coronary_row_and_values_nothing_for_ldl():
    """The library as it stands (E-115): LDL is listed before BMI and withheld, so it has no relative risk, takes no slot and has no economic row; BMI is the one valued coronary row."""
    mr = analyze_mr(_frame({"rs646776": 2, "rs693": 1, "rs9939609": 2, "rs1421085": 2}), sex="male")
    (ldl,) = [f for f in mr["findings"] if f["outcome"] == CAD and f["exposure"].endswith("LDL cholesterol")]
    assert ldl["status"] == mr_module.STATUS_WITHHELD and ldl["outcome_relative_risk"] is None
    assert "LDL cholesterol" not in _cad(mr)
    assert _shown(he._mr_findings(mr)) == [("Genetically predicted BMI", _value(_cad(mr)["BMI"]))]
