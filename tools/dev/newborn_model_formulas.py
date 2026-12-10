# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Write the project's formulas document for the newborn-screening model (D1, 2026-11-28): every formula with its named parameters, worked on the model's own numbers, every input with its tier and its paper.

Layer: outside the product (developer tooling). The document is written FROM `econ/program/newborn_iem.py`, never typed beside it, so a number in the document is the number the model gives; a test
(`tests/unit/test_newborn_iem_formulas_d1.py`) recomputes the worked lines. Flags and citations are the page's own words. The default file is written to the Desktop; it is a read-only copy and is
not part of any repository.

    python -m tools.dev.newborn_model_formulas [--out PATH]
"""
from __future__ import annotations

import argparse
import re
import sys
from datetime import date
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from core import format as fmt  # noqa: E402
from econ.program import newborn_iem as nm  # noqa: E402


def default_path(day: date | None = None) -> Path:
    day = day or date.today()
    return Path.home() / "Desktop" / f"GenomeLens MSUD newborn model formulas {day.isoformat()}.md"


def _doi_links(text: str) -> str:
    return re.sub(r"doi:(10\.\S+?)\.( PMID|$)", r"[doi:\1](https://doi.org/\1).\2", text)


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
    return f"{float(v):,.6g}" if isinstance(v, float) else f"{v:,}"


def render(day: date | None = None) -> str:
    """The whole document as Markdown."""
    day = day or date.today()
    v = nm.run()
    text = nm.page_text(v)
    val = nm.val
    n = nm.N
    lam = v["wtp"]
    r = v["discount_rate"]
    L = v["life_expectancy"]["years"]
    L15 = nm.life_expectancy(0.015)
    cases_c, cases_v = v["cases"]["classic"], v["cases"]["variant"]
    inc = val("msud_cases_counted") / val("msud_births_counted")
    g = v["outcomes"]["gains"]
    qs = v["outcomes"]["qalys"]
    u = val("utilities")
    sc, sl = val("shares_classic_early"), val("shares_classic_late")
    vl = val("shares_variant_late")
    m_e, m_l = val("mortality_classic")
    chk = v["outcomes"]["check"]
    k = v["group"]["counts"]
    lost, recruited = val("qc_fail")
    q = lost / recruited
    best = next(a for a in v["msud"][4]["arms"] if a["arm"] == "A1")
    a0p = next(a for a in v["msud"][0]["arms"] if a["arm"] == "A0p")
    a1n, a1a = v["group"]["arms"]["A1"]["none"], v["group"]["arms"]["A1"]["all"]
    be = v["group"]["breakeven_gain"]
    c_confirm, c_fp, c_redraw = val("c_confirm"), val("c_fp"), val("c_redraw")
    pl = nm.panel_cost_per_birth()
    lines: list[str] = []
    add = lines.append

    add(f"# GenomeLens MSUD newborn model: the formulas ({day.isoformat()})")
    add("")
    add(f"*{nm.LABEL}.* Written from the model itself (`econ/program/newborn_iem.py`), so every number below is the model's. Per {n:,} births unless it says per birth; prices in {nm._params.price_year()} dollars. "
        "Each uncertain value is flagged and its paper is in small type beside it; a value no paper gives is NEEDED and is a named gap, never a number.")
    add("")
    add("## The answer, in the model's own words")
    add("")
    for heading, sentence in text["headline"]:
        add(f"- **{heading}.** {sentence}")
    add("")
    add("## 1. The frame")
    add("")
    add(f"- **N** = {n:,} births. **lambda** = {fmt.money(lam)} per QALY (the registry's, decision D-038), with the owner's four thresholds {', '.join(fmt.money(t) for t in nm.THRESHOLDS)}. **r** = {r:.0%} (the registry's discount rate). "
        "**Arms:** " + "; ".join(nm.ARM_NAMES[a] for a in nm.ARMS) + ".")
    add("")
    add("## 2. The formulas, each worked on the numbers")
    add("")
    add("### F1. Cases")
    add("`n_k = N x inc x share_k`, with `inc = cases counted / births counted`, `share_k` the subtype's share of the screen-detected cases (classic 22 of 33, variant 11 of 33).")
    add(f"Worked: inc = {val('msud_cases_counted')} / {val('msud_births_counted'):,} = {inc * 1e5:.4f} per 100,000. Classic: {n:,} x {inc:.6e} x 22/33 = **{cases_c:.5f}**. Variant: {n:,} x {inc:.6e} x 11/33 = **{cases_v:.5f}**.")
    add("")
    add("### F2. Discounted life expectancy at birth")
    add("`L(r) = mean over sexes of [ SUM_{t=0}^{T-1} (g(t) + g(t+1)) / 2  +  g(T) x e_T ]` with `g(t) = S(t) / (1 + r)^t`: the trapezoid on the discounted survival curve (the life-table convention, weights 1/2, 1, ..., 1, 1/2), "
        "S from the vendored SSA 2023 period life table, T = 119 the table's last age closed with the table's own published life expectancy e_T there, the two sexes weighted equally.")
    add(f"Worked: L(3%) = **{L:.4f}** years; L(1.5%) = {L15:.4f}; undiscounted {nm.life_expectancy(0.0):.3f}, the average of the table's published 75.79 and 81.06 (78.425).")
    add("")
    add("### F3. Per-case QALYs, by route d (early = found by screening, late = found by symptoms)")
    add("`Q(k, d) = L(r) x (1 - m(k, d)) x SUM_j share(k, d, j) x u_j`, with m the first-month mortality (classic MSUD only; normal survival after the first month and for intermediate MSUD throughout) and u the utility of each long-term state.")
    ucl_e = sum(s * x for s, x in zip(sc, u, strict=True))
    ucl_l = sum(s * x for s, x in zip(sl, u, strict=True))
    uv_l = sum(s * x for s, x in zip(vl, u, strict=True))
    add(f"Worked: u = ({', '.join(str(x) for x in u)}). Classic early: {L:.4f} x (1 - {m_e}) x ({sc[0]}x{u[0]} + {sc[1]}x{u[1]} + {sc[2]}x{u[2]} + {sc[3]}x{u[3]} = {ucl_e:.4f}) = **{qs['classic']['early']:.3f}**. "
        f"Classic late: {L:.4f} x (1 - {m_l}) x ({ucl_l:.4f}) = **{qs['classic']['late']:.3f}**. Variant early: {L:.4f} x 1 x 1 = **{qs['variant']['early']:.3f}**. Variant late: {L:.4f} x 1 x ({uv_l:.5f}) = **{qs['variant']['late']:.3f}**.")
    add("")
    add("### F4. The gain of finding a case early")
    add("`G(k) = Q(k, early) - Q(k, late)`.")
    add(f"Worked: G(classic) = {qs['classic']['early']:.3f} - {qs['classic']['late']:.3f} = **{g['classic']:.3f}** QALYs. G(variant) = {qs['variant']['early']:.3f} - {qs['variant']['late']:.3f} = **{g['variant']:.3f}**.")
    add("")
    add("### F5. The comparison with Bessey's own rate: the increment is consistent, the levels are not reproduced")
    add("The same formulas at the paper's 1.5%, weighted by the screen-detected case mix, against the lifetime QALYs the paper prints for MSUD in Table 1. This is a consistency check on a structure that differs from the paper's, not a reproduction of it.")
    add(f"Worked: increment ((22 x G15(classic) + 11 x G15(variant)) / 33) = **{chk['rebuilt_incremental']:.3f}** against {chk['printed_incremental']:.2f} printed ({24.73} - {14.17}): {chk['relative_difference']:+.1%}. "
        f"Levels: **{chk['rebuilt_screened']:.2f}** screened and **{chk['rebuilt_unscreened']:.2f}** not screened against {chk['printed_screened']:.2f} and {chk['printed_unscreened']:.2f} printed, "
        f"{chk['level_ratio_screened']:.2f} and {chk['level_ratio_unscreened']:.2f} times the paper's, with different ratios. The paper's life table is printed neither in the paper nor in its supplement, whose Figure S2 shows age-specific QALYs only as a chart. "
        "What this weakens: the wider group's row that borrows classic MSUD's gain, and the size of A3's losses; it does not touch the MSUD answer, which rests on the detection counts (0 of 22 and 0 of 1). "
        "The paper's UK costs (1.5%, personal social services) are not used.")
    add("")
    add("### F6. Cases found early, by arm (one subtype)")
    add("`E(A0) = E(A0') = E(A2) = n_k x s_M`;  `E(A1) = n_k x [s_M + (1 - s_M) x s_G x P_t]`;  `E(A3) = n_k x s_G x P_t`.  s_M = MS/MS sensitivity, s_G = the panel's, P_t = 1 if the panel's result comes before onset, else 0 (the timing node: classic MSUD, encephalopathy by days 4 to 6). "
        "The formula treats the panel's misses as independent of MS/MS's; in Chen's group the panel caught both cases MS/MS missed (2 of 2) against its 17 of 23 overall, and the best case s_G = 1 covers that.")
    add(f"Worked, best case for the panel (s_G = 1, in time): classic E(A1) = {cases_c:.5f} x [1 + 0] = {best['early_classic']:.5f}; variant E(A1) = {cases_v:.5f} x [{1 - 2 / 11:.5f} + {2 / 11:.5f} x 1 x 1] = {best['early_variant']:.5f}; "
        f"E(A0) variant = {cases_v:.5f} x {1 - 2 / 11:.5f} = {cases_v * (1 - 2 / 11):.5f}.")
    add("")
    add("### F7. QALYs against A0")
    add("`DQ(a) = SUM_k [E_a(k) - E_A0(k)] x G(k)`.")
    add(f"Worked, A1 best case: ({best['early_variant']:.5f} - {cases_v * (1 - 2 / 11):.5f}) x {g['variant']:.3f} = **{best['delta_qalys']:.4f}** QALYs per {n:,} births (classic contributes 0).")
    add("")
    add("### F8. False positives")
    add("MSUD (Martens, Dutch): `FP = cases / (years x births a year) x N`. The panel's false positives are group-level (Chen) and are charged in the wider group, not in MSUD; A3's MSUD false positives cannot be separated and are left at A0's. "
        "Wider group (Chen): `FP(A0) = N_u x f_M`, `FP(A3) = N_u x f_G`, `FP(A1) = N_u x (f_M + f_G - f_MG)` with f_MG from 0 (none overlap: what Chen's flowchart implies, derived with caveats) to f_G (complete overlap: an outer bound the flowchart does not support), `FP(A2, both-positive) = N_u x f_MG`; `A2 = A0` if every case MS/MS alone finds is time-critical.")
    add(f"Worked: old {17} / ({2.5} x {170_000:,}) x {n:,} = {nm.fp_per_n('old'):.3f}; new {4} / ({2.5} x {170_000:,}) x {n:,} = {nm.fp_per_n('new'):.4f}. Group: n_g = {n:,} x 23/29,454 = {k['cases']:.4f}; N_u = {k['unaffected']:.2f}; "
        f"f_M = 376/29,431 = {k['f_m']:.6f}; f_G = 7/29,431 = {k['f_g']:.6f}; FP(A0) = {v['group']['arms']['A0']['none']['false_positives']:.2f}; FP(A1) = {a1a['false_positives']:.2f} to {a1n['false_positives']:.2f}.")
    add("")
    add("### F9. Screening-side cost against A0")
    add("`DC(a) = DTP x c_confirm + DFP x c_FP` (plus `N x c_ratio` for A0', which is 0).")
    add(f"Worked, A0': (({nm.fp_per_n('new'):.4f} - {nm.fp_per_n('old'):.3f}) x {nm.per_birth(c_fp)}) = **{fmt.money(a0p['delta_cost'])}** per {n:,} births. "
        f"c_confirm = {nm.per_birth(c_confirm)} (the US CY2026 bundle in the pediatric registry); c_FP = {nm.per_birth(c_fp)} (Martens's EUR 2,180 = 150 + 29 + 2,001, converted by the engine: a transfer, a lower bound; 2024 assumed).")
    add("")
    add("### F10. The panel's own per-birth cost")
    add("`q_fail x c_redraw`: the share of panel runs lost to a failed quality control, each needing a second heel puncture (without the laboratory analysis, which the panel's re-run carries).")
    add(f"Worked: {lost}/{recruited:,} = {q:.5f}; c_redraw = EUR 26 + 3 + 150 = EUR 179 = {nm.per_birth(c_redraw)}; per birth = {q:.5f} x {c_redraw:.2f} = **{nm.per_birth(pl)}**.")
    add("")
    add("### F11. Net monetary benefit and the break-even price")
    add("`NMB(a, lambda) = lambda x DQ(a) - DC(a)`;  `ceiling = NMB / N` (the most the slice could add to a price per birth tested, before any panel cost);  "
        "`c_panel* = (NMB - N x q_fail x c_redraw) / (N x (1 + q_fail))` (the price if the slice had to carry the panel alone). The panel's price is NEEDED, so no arm is charged one.")
    t120 = best["thresholds"]["120000"]
    add(f"Worked, MSUD A1 best case at $120,000: NMB = 120,000 x {best['delta_qalys']:.4f} - {fmt.money(best['delta_cost'])} = {fmt.money(t120['nmb'])}; ceiling = {nm.per_birth(t120['ceiling'])} per birth; "
        f"c* = ({fmt.money(t120['nmb'])} - {n:,} x {pl:.4f}) / ({n:,} x {1 + q:.5f}) = **{nm.per_birth(t120['price'])}**.")
    add("")
    add("### F12. The smallest gain per extra case that gives the wider group a price above zero")
    add("`g* = (slice cost + panel-level cost) / (lambda x extra cases found)`.")
    add(f"Worked, A1 at $120,000: slice cost = {a1n['delta_early']:.4f} x {nm.per_birth(c_confirm)} + {a1n['delta_false_positives']:.3f} x {nm.per_birth(c_fp)} = {fmt.money(a1n['delta_cost'])} (no overlap); "
        f"panel-level cost = {fmt.money(a1n['panel_level_cost'])}; g* = ({fmt.money(a1n['delta_cost'])} + {fmt.money(a1n['panel_level_cost'])}) / (120,000 x {a1n['delta_early']:.4f}) = **{be['none']['120000']:.3f}** QALYs "
        f"({be['all']['120000']:.3f} at the outer bound where the two tests' false positives overlap completely, which Chen's flowchart does not support).")
    add("")
    add("### F13. Intervals")
    add("Wilson score 95%: `(p + z^2/2n +- z x sqrt(p(1-p)/n + z^2/4n^2)) / (1 + z^2/n)`, the method that reproduces the intervals Chen prints. "
        f"Worked: 17 of 23 gives {nm.wilson_interval(17, 23)[0]:.2%} to {nm.wilson_interval(17, 23)[1]:.2%} (printed 53.53% to 87.45%); 2 of 23 gives {nm.wilson_interval(2, 23)[0]:.1%} to {nm.wilson_interval(2, 23)[1]:.1%}; "
        f"0 of 1 gives 0% to {nm.wilson_interval(0, 1)[1]:.0%}.")
    add("")
    add("### F14. Currency")
    add("The engine's own conversion: the source year's Federal Reserve G.5A annual average rate, then CPI-U medical care to the price year. A transfer from another health system, not a US price, and a lower bound.")
    add(f"Worked: EUR 2,180 (2024) = {nm.per_birth(c_fp)}; EUR 179 (2024) = {nm.per_birth(c_redraw)}.")
    add("")
    add("### F15. The incremental cost-effectiveness ratio")
    add("`ICER(c) = [DC + N x q_fail x c_redraw + N x (1 + q_fail) x c] / DQ` for a panel arm at a panel price c per birth tested (no price term for A0 and A0'). It is undefined where DQ = 0, and at the break-even price it equals lambda by construction. "
        "Quadrants: north-east (more QALYs, more cost: a price per QALY gained), dominant (more QALYs or equal at no more cost), south-west (fewer QALYs, less cost: the saving per QALY lost, good only if it exceeds lambda), dominated.")
    a_g = v["group"]["by_gain"][-1]["arms"]["A1"]["none"]
    t_g = a_g["thresholds"]["120000"]
    at0, atbe = nm.icer_at_price(a_g, 0.0), nm.icer_at_price(a_g, t_g["price"])
    add(f"Worked, wider group A1 with the gain set to classic MSUD's {g['classic']:.3f}: DC = {fmt.money(a_g['delta_cost'])} + {fmt.money(a_g['panel_level_cost'])} = {fmt.money(a_g['delta_cost'] + a_g['panel_level_cost'])}; "
        f"DQ = {a_g['delta_early']:.4f} x {g['classic']:.3f} = {a_g['delta_qalys']:.3f}; ICER at c = $0 is **{at0['text']}**. At the $120,000 break-even price {nm.per_birth(t_g['price'])} the ICER is {fmt.money(atbe['value'])}. "
        f"MSUD A1 best case: DC = {fmt.money(best['delta_cost'] + best['panel_level_cost'])}, DQ = {best['delta_qalys']:.4f}, ICER at c = $0 is **{best['icer']['text']}**; A0': {a0p['icer']['text']}.")
    add("")
    add("## 3. The results, as on the page")
    add("")
    add("### MSUD, per 100,000 births (the panel's result in time for classic MSUD)")
    add("")
    add("| Arm | Classic found early | Variant found early | False positives | QALYs vs A0 | Cost vs A0 before the panel's price | Ceiling per birth, $120,000 | Break-even if MSUD alone carries the panel, $120,000 |")
    add("|---|---:|---:|---:|---:|---:|---:|---:|")
    labels = ("Chen's one MSUD case (0 of 1)", "the group's 17 of 23 (a proxy)", "best case (every case MS/MS misses)")
    for arm, sc_i in (("A0", None), ("A0p", None), ("A2", None), ("A1", 0), ("A1", 1), ("A1", 2), ("A3", 0), ("A3", 1), ("A3", 2)):
        a = next(x for x in v["msud"][(sc_i or 0) * 2]["arms"] if x["arm"] == arm)
        t = a["thresholds"]["120000"]
        name = nm.ARM_NAMES[arm].split(":")[0] + (f" ({labels[sc_i]})" if sc_i is not None else "")
        panel = arm in nm.PANEL_ARMS
        add(f"| {name} | {a['early_classic']:.4f} | {a['early_variant']:.4f} | {a['false_positives']:.2f} | {a['delta_qalys']:.3f} | {fmt.money(a['delta_cost'])} | "
            f"{nm.per_birth(t['ceiling']) if panel else ''} | {nm.per_birth(t['price']) if panel else ''} |")
    add("")
    add("Cost-effectiveness against A0 at a panel price of $0, MSUD alone carrying the panel's redraws:")
    add("")
    add("| Arm | QALYs vs A0 | Cost vs A0 with the redraws | Cost-effectiveness |")
    add("|---|---:|---:|---|")
    for arm, sc_i in (("A0p", None), ("A2", None), ("A1", 0), ("A1", 1), ("A1", 2), ("A3", 0), ("A3", 1), ("A3", 2)):
        a = next(x for x in v["msud"][(sc_i or 0) * 2]["arms"] if x["arm"] == arm)
        name = nm.ARM_NAMES[arm].split(":")[0] + (f" ({labels[sc_i]})" if sc_i is not None else "")
        add(f"| {name} | {a['delta_qalys']:.3f} | {fmt.money(a['delta_cost'] + a['panel_level_cost'])} | {a['icer']['text']} |")
    add("")
    add("### The wider group, per 100,000 births of Chen's cohort")
    add("")
    add("| Arm | True positives | False positives | Cases found early vs A0 | False positives vs A0 |")
    add("|---|---:|---:|---:|---:|")
    for arm, kind, label in (("A0", "none", "A0"), ("A1", "none", "A1, no overlap"), ("A1", "all", "A1, complete overlap"), ("A2", "none", "A2 both-positive, no overlap"), ("A2", "all", "A2 both-positive, complete overlap"),
                             ("A2", "critical", "A2, every lone MS/MS find time-critical (= A0)"), ("A3", "none", "A3")):
        a = v["group"]["arms"][arm][kind]
        add(f"| {label} | {a['true_positives']:.2f} | {a['false_positives']:.1f} | {a['delta_early']:.2f} | {a['delta_false_positives']:.1f} |")
    add("")
    add("Break-even price per birth by the QALY gain per extra case (the named gap), A1 at $120,000 and $150,000:")
    add("")
    add("| Gain per extra case | A1 $120,000, no overlap | A1 $120,000, complete overlap | A1 $150,000, no overlap |")
    add("|---:|---:|---:|---:|")
    for row in v["group"]["by_gain"]:
        a = row["arms"]["A1"]
        add(f"| {row['g']:.2f} | {nm.per_birth(a['none']['thresholds']['120000']['price'])} | {nm.per_birth(a['all']['thresholds']['120000']['price'])} | {nm.per_birth(a['none']['thresholds']['150000']['price'])} |")
    add("")
    add("## 4. Every input, its tier and its paper")
    add("")
    add("| Input | Value | Tier | What is uncertain, and the paper |")
    add("|---|---:|---|---|")
    for i in v["inputs"]:
        cite = i.cite.format("table or page") if "{}" in i.cite else i.cite
        add(f"| {i.label} | {_shown(i)} | {i.tier} | {i.flag}{' *(' + cite + ')*' if cite else ''} |")
    add("")
    add("## 5. Named gaps")
    add("")
    for gap in v["gaps"]:
        add(f"- **{gap['gap']}.** From: {gap['from']}. {gap['effect']}")
    add("")
    add("## 6. Checks the typed numbers pass")
    add("")
    chen = nm.chen_recomputed()
    mart = nm.martens_recomputed()
    add(f"- Chen's Table 3 recomputed from the counts: MS/MS sensitivity {chen['msms_sensitivity']:.2%}, specificity {chen['msms_specificity']:.2%}, positive predictive value {chen['msms_ppv']:.2%}; "
        f"panel {chen['panel_sensitivity']:.2%}, {chen['panel_specificity']:.2%}, {chen['panel_ppv']:.2%} (printed 91.30%, 98.72%, 5.29%; 73.91%, 99.98%, 70.83%).")
    add(f"- Martens: {mart['avoided_per_year']:.1f} false positives avoided a year x EUR {mart['workup_eur']:,.0f} = EUR {mart['cost_reduction_eur']:,.0f} a year (printed EUR 11,336).")
    add(f"- Bessey: the rebuild at 1.5% gives {chk['rebuilt_incremental']:.2f} incremental QALYs against {chk['printed_incremental']:.2f} printed (consistent), and {chk['rebuilt_screened']:.1f} and {chk['rebuilt_unscreened']:.1f} lifetime QALYs "
        f"against {chk['printed_screened']:.2f} and {chk['printed_unscreened']:.2f} (not reproduced).")
    add(f"- The US confirmation bundle ({nm.per_birth(c_confirm)}) is read from the pediatric registry's row, whose own text names it.")
    add("")
    add("## 7. Papers")
    add("")
    add("Citation details as retrieved from PubMed.")
    add("")
    for paper in nm.PAPERS:
        add(f"- {_doi_links(paper)}")
    add("")
    return "\n".join(lines) + "\n"


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--out", type=Path, default=None)
    args = ap.parse_args(argv)
    out = args.out or default_path()
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(render(), encoding="utf-8")
    print(f"wrote {out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
