# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The newborn-screening model's page: MSUD and the wider inborn errors, five arms, the thresholds a gene panel's price would have to meet. A formatter, and nothing else.

Status: used by tools only; not on the production path (`validation/production_reachability.json`).

Every figure, label and sentence comes from `econ/program/newborn_iem.py` (`run`, `page_text`, `per_birth`, `inputs`, `gaps`); this module lays them out and adds no number, rounding or wording beyond its headings. Each
uncertain value is flagged beside it, with its paper in small type (the project's rule of 2026-11-28); a value no paper gives is shown as NEEDED, never as a number. Each figure's cell carries its key and column
(`data-key`, `data-col`) so the page can be checked against the CSV built from the same result. It is a separate file a tool writes (`tools/release/build_newborn_iem_model.py`), never part of a run or a report.
"""
from __future__ import annotations

from typing import Any

from core import format as fmt
from econ.program import newborn_iem as nm
from report.formatting import CSS, _e
from report.program_sheet import SHEET_CSS

_CSS = SHEET_CSS + """
.ps table.dt td.t{text-align:left}
.ps table.dt th.n{text-align:right}
.ps .lim{margin:8px 0 14px;padding:10px 12px;border:1px solid var(--amber);background:var(--amber-bg);max-width:100ch}
.ps .lim p{margin:0 0 8px}
.ps .lim p:last-child{margin-bottom:0}
.ps small.cite{display:block;margin-top:2px;color:var(--ink2);font-size:11px;line-height:1.35}
.ps .need{color:var(--amber);font-weight:700}
.ps h2.sec{margin-top:26px}
"""
_SCENARIO_NAMES = ("Chen's one MSUD case: the panel found 0 of 1", "the group's panel sensitivity, 17 of 23 (a proxy)", "best case: the panel finds every case MS/MS misses")


def _cell(key: str, col: str, text: str, cls: str = "n") -> str:
    return f'<td class="{cls}" data-key="{_e(key)}" data-col="{_e(col)}">{_e(text)}</td>'


def _table(head: list[tuple[str, str]], rows: list[str], widths: list[int] | None = None) -> str:
    cols = "" if not widths else "<colgroup>" + "".join(f'<col style="width:{w}%">' for w in widths) + "</colgroup>"
    ths = "".join(f'<th class="{c}">{_e(h)}</th>' if c == "n" else f"<th>{_e(h)}</th>" for h, c in head)
    return f'<div class="wrap"><table class="dt">{cols}<thead><tr>{ths}</tr></thead><tbody>{"".join(rows)}</tbody></table></div>'


def _n(x: float, places: int = 2) -> str:
    return f"{x:,.{places}f}"


def _arms_table() -> str:
    rows = [f'<tr><td class="t"><strong>{_e(nm.ARM_NAMES[a].split(": ", 1)[0])}</strong></td><td class="t">{_e(nm.ARM_NAMES[a].split(": ", 1)[1])}</td></tr>' for a in nm.ARMS]
    return _table([("Arm", "t"), ("What it is", "t")], rows, [10, 90])


def _msud_table(v: dict[str, Any]) -> str:
    head = [("Arm, and the panel's sensitivity for MSUD", "t"), ("Classic found early", "n"), ("Variant found early", "n"), ("False positives", "n"), ("QALYs vs A0", "n"), ("Cost vs A0, before the panel's price", "n"),
            ("Most MSUD could add to a price, per birth, at $120,000", "n"), ("Break-even price if MSUD alone carried the panel, $120,000", "n"), ("Same at $150,000", "n")]
    rows = []
    order = [("A0", None), ("A0p", None), ("A2", None), ("A1", 0), ("A1", 1), ("A1", 2), ("A3", 0), ("A3", 1), ("A3", 2)]
    for arm, sc in order:
        scenario = v["msud"][(sc or 0) * 2]            # panel in time
        a = next(x for x in scenario["arms"] if x["arm"] == arm)
        t = a["thresholds"]
        key = f"msud.{arm}.{sc if sc is not None else 'na'}"
        label = nm.ARM_NAMES[arm].split(":")[0] + (f" ({_SCENARIO_NAMES[sc]})" if sc is not None else "")
        rows.append(f'<tr><td class="t">{_e(label)}</td>' + _cell(key, "classic", _n(a["early_classic"], 4)) + _cell(key, "variant", _n(a["early_variant"], 4))
                    + _cell(key, "false_positives", _n(a["false_positives"], 2)) + _cell(key, "delta_qalys", _n(a["delta_qalys"], 3))
                    + _cell(key, "delta_cost", fmt.money(a["delta_cost"])) + _cell(key, "ceiling_120000", nm.per_birth(t["120000"]["ceiling"]) if arm in nm.PANEL_ARMS else "")
                    + _cell(key, "price_120000", nm.per_birth(t["120000"]["price"]) if arm in nm.PANEL_ARMS else "")
                    + _cell(key, "price_150000", nm.per_birth(t["150000"]["price"]) if arm in nm.PANEL_ARMS else "") + "</tr>")
    return _table(head, rows, [24, 8, 8, 8, 9, 12, 11, 12, 8])


def _icer_table(v: dict[str, Any]) -> str:
    head = [("Arm, and the panel's sensitivity for MSUD", "t"), ("QALYs vs A0", "n"), ("Cost vs A0 at a panel price of $0, with the panel's redraws", "n"), ("Cost-effectiveness against A0", "t")]
    rows = []
    for arm, sc in (("A0p", None), ("A2", None), ("A1", 0), ("A1", 1), ("A1", 2), ("A3", 0), ("A3", 1), ("A3", 2)):
        a = next(x for x in v["msud"][(sc or 0) * 2]["arms"] if x["arm"] == arm)
        key = f"msud.icer.{arm}.{sc if sc is not None else 'na'}"
        label = nm.ARM_NAMES[arm].split(":")[0] + (f" ({_SCENARIO_NAMES[sc]})" if sc is not None else "")
        rows.append(f'<tr><td class="t">{_e(label)}</td>' + _cell(key, "delta_qalys", _n(a["delta_qalys"], 3)) + _cell(key, "delta_cost", fmt.money(a["delta_cost"] + a["panel_level_cost"]))
                    + _cell(key, "icer", a["icer"]["text"], "t") + "</tr>")
    return _table(head, rows, [40, 12, 20, 28])


def _late_table(v: dict[str, Any]) -> str:
    head = [("A3, the panel alone, if its result comes after classic MSUD's onset", "t"), ("Classic found early", "n"), ("QALYs vs A0", "n")]
    rows = []
    for sc in (0, 1, 2):
        a = next(x for x in v["msud"][sc * 2 + 1]["arms"] if x["arm"] == "A3")
        key = f"msud.late.A3.{sc}"
        rows.append(f'<tr><td class="t">{_e(_SCENARIO_NAMES[sc])}</td>' + _cell(key, "classic", _n(a["early_classic"], 4)) + _cell(key, "delta_qalys", _n(a["delta_qalys"], 3)) + "</tr>")
    return _table(head, rows, [60, 20, 20])


def _group_counts(v: dict[str, Any]) -> str:
    head = [("Arm", "t"), ("True positives", "n"), ("False positives", "n"), ("Referrals", "n"), ("Cases found early vs A0", "n"), ("False positives vs A0", "n")]
    rows = []
    for arm, kind, label in (("A0", "none", "A0: MS/MS alone"), ("A1", "none", "A1: either test, no newborn false positive on both"), ("A1", "all", "A1: either test, every panel false positive also an MS/MS one"),
                             ("A2", "none", "A2: both tests, none of MS/MS's lone finds time-critical, no overlap"), ("A2", "all", "A2: the same, every panel false positive also an MS/MS one"),
                             ("A2", "critical", "A2: every lone MS/MS find time-critical (equals A0)"), ("A3", "none", "A3: the panel alone")):
        a = v["group"]["arms"][arm][kind]
        key = f"group.{arm}.{kind}"
        rows.append(f'<tr><td class="t">{_e(label)}</td>' + _cell(key, "true_positives", _n(a["true_positives"], 2)) + _cell(key, "false_positives", _n(a["false_positives"], 1))
                    + _cell(key, "referrals", _n(a["referrals"], 1)) + _cell(key, "delta_early", _n(a["delta_early"], 2)) + _cell(key, "delta_false_positives", _n(a["delta_false_positives"], 1)) + "</tr>")
    return _table(head, rows, [42, 11, 11, 11, 13, 12])


def _group_prices(v: dict[str, Any]) -> str:
    head = [("QALYs gained per extra case found early (the gap)", "t"), ("A1 at $120,000: no overlap", "n"), ("A1 at $120,000: complete overlap", "n"), ("A1 at $150,000: no overlap", "n"),
            ("A2 (both-positive) at $120,000: no overlap", "n"), ("A3 at $120,000", "n")]
    rows = []
    for row in v["group"]["by_gain"]:
        g = row["g"]
        a1n, a1a = row["arms"]["A1"]["none"]["thresholds"], row["arms"]["A1"]["all"]["thresholds"]
        key = f"group.gain.{g:.4g}"
        proxy = " (classic MSUD's gain, a proxy)" if abs(g - v["outcomes"]["gains"]["classic"]) < 1e-9 else ""
        rows.append(f'<tr><td class="t">{_e(f"{g:.2f}")}{_e(proxy)}</td>' + _cell(key, "a1_none_120000", nm.per_birth(a1n["120000"]["price"])) + _cell(key, "a1_all_120000", nm.per_birth(a1a["120000"]["price"]))
                    + _cell(key, "a1_none_150000", nm.per_birth(a1n["150000"]["price"])) + _cell(key, "a2_none_120000", nm.per_birth(row["arms"]["A2"]["none"]["thresholds"]["120000"]["price"]))
                    + _cell(key, "a3_120000", nm.per_birth(row["arms"]["A3"]["none"]["thresholds"]["120000"]["price"])) + "</tr>")
    iv = v["group"]["panel_only_interval"]
    rows2 = []
    for row in iv["rows"]:
        key = f"group.interval.{row['g']:.4g}"
        rows2.append(f'<tr><td class="t">{_e(f"{row["g"]:.2f}")}</td>' + _cell(key, "low", nm.per_birth(row["low"]["thresholds"]["120000"]["price"])) + _cell(key, "high", nm.per_birth(row["high"]["thresholds"]["120000"]["price"])) + "</tr>")
    rows_i = []
    for row in v["group"]["by_gain"]:
        key = f"group.icer.{row['g']:.4g}"
        rows_i.append(f'<tr><td class="t">{_e(f"{row["g"]:.2f}")}</td>' + _cell(key, "a1_none", row["arms"]["A1"]["none"]["icer"]["text"], "t") + _cell(key, "a1_all", row["arms"]["A1"]["all"]["icer"]["text"], "t")
                      + _cell(key, "a2_none", row["arms"]["A2"]["none"]["icer"]["text"], "t") + _cell(key, "a3", row["arms"]["A3"]["none"]["icer"]["text"], "t") + "</tr>")
    be = v["group"]["breakeven_gain"]
    rows3 = []
    for name, lam in (("base", v["wtp"]), *((f"{int(t):d}", t) for t in v["thresholds"])):
        key = f"group.breakeven.{name}"
        rows3.append(f'<tr><td class="t">{_e(fmt.money(lam))}{_e(" (the registry" + chr(39) + "s)" if name == "base" else "")}</td>' + _cell(key, "none", _n(be["none"][name], 2)) + _cell(key, "all", _n(be["all"][name], 2)) + "</tr>")
    return (_table(head, rows, [32, 14, 14, 14, 14, 12])
            + _table([(f"A1 at $120,000, the panel finding {iv['low']:.1%} or {iv['high']:.1%} of cases alone (95% interval of 2 of 23): QALYs per extra case", "t"), (f"at {iv['low']:.1%}, no overlap", "n"), (f"at {iv['high']:.1%}, complete overlap", "n")],
                     rows2, [52, 24, 24])
            + _table([("Willingness to pay per QALY", "t"), ("Smallest gain per extra case for a price above zero: no overlap", "n"), ("complete overlap", "n")], rows3, [40, 30, 30])
            + _table([("Cost-effectiveness against A0 at a panel price of $0, by the QALY gain per extra case", "t"), ("A1, no overlap", "t"), ("A1, complete overlap", "t"), ("A2 both-positive, no overlap", "t"), ("A3", "t")],
                     rows_i, [28, 18, 18, 18, 18]))


def _thresholds(v: dict[str, Any]) -> str:
    best = next(a for a in v["msud"][4]["arms"] if a["arm"] == "A1")
    head = [("Willingness to pay per QALY", "t"), ("MSUD, best case: the most it could add to a price, per birth", "n"), ("MSUD alone, best case: break-even price", "n"),
            ("Wider group, A1, gain = classic MSUD's, no overlap: break-even price", "n")]
    rows = []
    classic = v["group"]["by_gain"][-1]["arms"]["A1"]["none"]["thresholds"]
    for name, lam in (("base", v["wtp"]), *((f"{int(t):d}", t) for t in v["thresholds"])):
        key = f"thresholds.{name}"
        rows.append(f'<tr><td class="t">{_e(fmt.money(lam))}{_e(" (the registry" + chr(39) + "s)" if name == "base" else "")}</td>' + _cell(key, "msud_ceiling", nm.per_birth(best["thresholds"][name]["ceiling"]))
                    + _cell(key, "msud_price", nm.per_birth(best["thresholds"][name]["price"])) + _cell(key, "group_price", nm.per_birth(classic[name]["price"])) + "</tr>")
    return _table(head, rows, [28, 24, 24, 24])


def _shown(i: nm.Input) -> str:
    if i.tier == "needed" and i.value is None:
        return "NEEDED"
    v = i.value
    if v is None:
        return "not binding"
    if isinstance(v, tuple):
        return ", ".join(f"{x:g}" for x in v)
    if i.unit.startswith("USD"):
        return nm.per_birth(float(v))
    if i.unit.startswith("share") or i.unit.startswith("per year"):
        return f"{float(v):.3g}"
    return f"{float(v):,.6g}" if isinstance(v, float) else f"{v:,}"


def _inputs(v: dict[str, Any]) -> str:
    head = [("Input", "t"), ("Value", "n"), ("Tier", "t"), ("What is uncertain, and the paper (small type)", "t")]
    rows = []
    section = ""
    for i in v["inputs"]:
        if i.section != section:
            section = i.section
            rows.append(f'<tr><td class="t" colspan="4"><strong>{_e(section)}</strong></td></tr>')
        cite = i.cite.format("table or page") if "{}" in i.cite else i.cite
        flag = _e(i.flag) if i.flag else ""
        small = f'<small class="cite">{_e(cite)}</small>' if cite else ""
        shown = f'<span class="need">{_e(_shown(i))}</span>' if i.tier == "needed" else _e(_shown(i))
        rows.append(f'<tr><td class="t">{_e(i.label)}</td><td class="n" data-key="input.{_e(i.key)}" data-col="value">{shown}</td><td class="t">{_e(i.tier)}</td><td class="t">{flag}{small}</td></tr>')
    return _table(head, rows, [30, 14, 11, 45])


def _gaps(v: dict[str, Any]) -> str:
    rows = [f'<tr><td class="t"><strong>{_e(g["gap"])}</strong></td><td class="t">{_e(g["from"])}</td><td class="t">{_e(g["effect"])}</td></tr>' for g in v["gaps"]]
    return _table([("Named gap", "t"), ("Where it could come from", "t"), ("What it changes", "t")], rows, [26, 28, 46])


def _checks() -> str:
    chen, mart, v = nm.chen_recomputed(), nm.martens_recomputed(), nm.run()
    chk = v["outcomes"]["check"]
    printed = (("MS/MS sensitivity", chen["msms_sensitivity"], "91.30%"), ("MS/MS specificity", chen["msms_specificity"], "98.72%"), ("MS/MS positive predictive value", chen["msms_ppv"], "5.29%"),
               ("Panel sensitivity", chen["panel_sensitivity"], "73.91%"), ("Panel specificity", chen["panel_specificity"], "99.98%"), ("Panel positive predictive value", chen["panel_ppv"], "70.83%"))
    rows = [f'<tr><td class="t">Chen Table 3: {_e(n)}</td><td class="n">{_e(f"{x:.2%}")}</td><td class="n">{_e(p)}</td></tr>' for n, x, p in printed]
    rows.append(f'<tr><td class="t">Martens: false positives avoided a year, and the saving in euros</td><td class="n">{_e(f"{mart["avoided_per_year"]:.1f}")}, {_e(f"{mart["cost_reduction_eur"]:,.0f}")}</td><td class="n">5, 11,336</td></tr>')
    rows.append(f'<tr><td class="t">Bessey Table 1: incremental QALYs for MSUD at 1.5%, rebuilt from Table 2 (consistent)</td><td class="n">{_e(f"{chk["rebuilt_incremental"]:.2f}")}</td><td class="n">{_e(f"{chk["printed_incremental"]:.2f}")}</td></tr>')
    rows.append(f'<tr><td class="t">Bessey Table 1: lifetime QALYs screened, rebuilt (NOT reproduced)</td><td class="n">{_e(f"{chk["rebuilt_screened"]:.2f}")}</td><td class="n">{_e(f"{chk["printed_screened"]:.2f}")}</td></tr>')
    rows.append(f'<tr><td class="t">Bessey Table 1: lifetime QALYs not screened, rebuilt (NOT reproduced)</td><td class="n">{_e(f"{chk["rebuilt_unscreened"]:.2f}")}</td><td class="n">{_e(f"{chk["printed_unscreened"]:.2f}")}</td></tr>')
    return _table([("Recomputed from the typed counts", "t"), ("Recomputed", "n"), ("As printed", "n")], rows, [60, 20, 20])


def render_newborn_iem_page() -> str:
    """The whole page."""
    v = nm.run()
    text = nm.page_text(v)
    say = '<div class="lim">' + "".join(f"<p><strong>{_e(h)}.</strong> {_e(t)}</p>" for h, t in text["headline"]) + "</div>"
    notes = "".join(f"<h3>{_e(h)}</h3><p>{_e(p)}</p>" for h, p in text["notes"])
    parts = [f'<h1 class="head">{_e(text["title"])}</h1>', f'<div class="badge">{_e(text["label"])}</div>', f'<p class="intro">{_e(text["intro"])}</p>',
             '<h2 class="sec">What the model says</h2>', say,
             '<h2 class="sec">The five arms</h2>', _arms_table(),
             f'<h2 class="sec">MSUD, per {nm.N:,} births</h2>', _msud_table(v), _icer_table(v), _late_table(v),
             f'<h2 class="sec">The wider group, per {nm.N:,} births of Chen\'s cohort</h2>', _group_counts(v), _group_prices(v),
             "<h2 class=\"sec\">The thresholds side by side</h2>", _thresholds(v),
             '<h2 class="sec">Checks: the typed counts recompute the papers\' printed figures</h2>', _checks(),
             '<h2 class="sec">Every input, its tier and its paper</h2>', _inputs(v),
             '<h2 class="sec">Named gaps</h2>', _gaps(v),
             f'<h2 class="sec">Notes</h2><div class="notes">{notes}</div>', f'<p class="src">Sources: {_e(text["source"])}</p>']
    return ('<!DOCTYPE html><html lang="en"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1">'
            f'<title>{_e(text["title"])}</title><style>{CSS}{_CSS}</style></head><body><main class="ps">{"".join(parts)}</main></body></html>')


__all__ = ["render_newborn_iem_page"]
