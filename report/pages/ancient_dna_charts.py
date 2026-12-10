# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Charts for the ancient-DNA page: lineage bars, then-versus-now dots and allele trajectories through time.

Layer: L3 presentation. Runs in production (used by `report/pages/ancient_dna.py`). Plain HTML and inline SVG, no
scripts. One palette for every chart, checked for color-vision separation in light and dark mode: blue
(`--series-1`, round marks, solid lines) for Viking-age Scandinavia, orange (`--series-2`, square marks, dashed
lines) for Iron Age Britain and Britain and Ireland, gray for present-day ranges and other lineages. Shape and dash
carry the same identity as color, every mark has a native tooltip, and every number shown here is also in a table on
the page.
"""
from __future__ import annotations

from report.components.html import _esc

PRESENT_DAY_SHORT = {"pd_ceu": "CEU", "pd_gbr": "GBR", "pd_fin": "FIN", "pd_ibs": "IBS", "pd_gnomad_nfe": "gnomAD NFE"}
PRESENT_DAY_TEXT = "CEU, GBR, FIN, IBS and gnomAD non-Finnish Europeans"
REGION_CLASS = {"Scandinavia": "s1", "Britain and Ireland": "s2"}
MESO_SLOT, START_CE, END_CE = "Mesolithic", -4500, 1600

CSS = """
.vk-chart{margin:10px 0 4px}
.vk-row{display:grid;grid-template-columns:104px 1fr 150px;align-items:center;gap:10px;min-height:28px}
.vk-label{text-align:right;color:var(--ink-2);font-variant-numeric:tabular-nums}
.vk-track{position:relative;height:18px;border-left:1px solid var(--axis)}
.vk-bar{position:absolute;left:0;top:0;height:18px;background:var(--other);border-radius:0 4px 4px 0}
.vk-bar.mine.s1{background:var(--series-1)}
.vk-bar.mine.s2{background:var(--series-2)}
.vk-val{color:var(--ink-2);font-size:.9em;font-variant-numeric:tabular-nums}
.vk-row.mine .vk-label,.vk-row.mine .vk-val{color:var(--ink);font-weight:650}
.vk-mrow{display:grid;grid-template-columns:210px 1fr;gap:12px;align-items:center;min-height:44px}
.vk-mtrack{position:relative;height:38px;border-left:1px solid var(--axis);border-right:1px solid var(--grid);
background:linear-gradient(to right,transparent calc(50% - .5px),var(--grid) calc(50% - .5px),var(--grid) calc(50% + .5px),transparent calc(50% + .5px))}
.vk-range{position:absolute;top:30px;height:6px;background:var(--other);border-radius:3px;min-width:4px}
.vk-ci{position:absolute;height:2px}
.vk-ci.s1{top:6px;background:var(--series-1)}
.vk-ci.s2{top:19px;background:var(--series-2)}
.vk-dot{position:absolute;width:11px;height:11px;margin-left:-5.5px;box-shadow:0 0 0 2px var(--surface)}
.vk-dot.s1{top:1.5px;border-radius:50%;background:var(--series-1)}
.vk-dot.s2{top:14.5px;border-radius:2px;background:var(--series-2)}
.vk-legend{display:flex;flex-wrap:wrap;gap:16px;color:var(--ink-2);font-size:.88em;margin:6px 0 10px}
.vk-key{display:inline-block;vertical-align:middle;margin-right:6px}
.vk-key.dot{width:10px;height:10px}
.vk-key.dot.s1{border-radius:50%;background:var(--series-1)}
.vk-key.dot.s2{border-radius:2px;background:var(--series-2)}
.vk-key.range{width:22px;height:8px;border-radius:4px;background:var(--other)}
.vk-grid{display:grid;grid-template-columns:repeat(auto-fill,minmax(280px,1fr));gap:12px;margin-top:8px}
.vk-mult{background:var(--surface);border:1px solid var(--ring);border-radius:10px;padding:10px 12px}
.vk-mult h3,.vk-mult h4{margin:0;font-size:.95em}
.vk-mult svg{width:100%;height:auto;display:block;margin-top:4px}
.vk-mult .tick{fill:var(--muted);font-size:10px}
.vk-mult .grid{stroke:var(--grid);stroke-width:1}
.vk-mult .break{stroke:var(--axis);stroke-width:1;stroke-dasharray:2 2}
.vk-mult .line{fill:none;stroke-width:2;stroke-linejoin:round;stroke-linecap:round}
.vk-mult .line.s1{stroke:var(--series-1)}
.vk-mult .line.s2{stroke:var(--series-2);stroke-dasharray:5 3}
.vk-mult .whisker{stroke-width:1.5;opacity:.45}
.vk-mult .whisker.s1{stroke:var(--series-1)}
.vk-mult .whisker.s2{stroke:var(--series-2)}
.vk-mult .pt{stroke:var(--surface);stroke-width:2}
.vk-mult .pt.s1{fill:var(--series-1)}
.vk-mult .pt.s2{fill:var(--series-2)}
.vk-mult .today{fill:var(--other)}
@media (max-width:640px){.vk-row{grid-template-columns:72px 1fr 110px}.vk-mrow{grid-template-columns:1fr}}
"""


def pct(x: float | None, digits: int = 0) -> str:
    return "n/a" if x is None else f"{100 * x:.{digits}f}%"


def fold(distribution: list[dict], keep: int, mine: set[str]) -> list[dict]:
    """The `keep` largest lineages plus the reader's own; the rest summed into "Other"."""
    shown = [d for i, d in enumerate(distribution) if i < keep or d["lineage"] in mine]
    rest = [d for d in distribution if d not in shown]
    if rest:
        shown.append({"lineage": "Other", "n": sum(d["n"] for d in rest), "share": sum(d["share"] for d in rest),
                      "members": [d["lineage"] for d in rest]})
    return shown


def bars(distribution: list[dict], mine: set[str], total: int, noun: str, call: str = "", tone: str = "s1") -> str:
    """One bar per lineage; the reader's lineage (and, for a parent clade, its sub-branches) in the set's color."""
    top = max((d["share"] for d in distribution), default=0) or 1
    rows = []
    for d in distribution:
        is_mine = d["lineage"] in mine
        what = (f"{d['lineage']} ({', '.join(d['members'])})" if d.get("members") else d["lineage"])
        tip = f"{what}: {d['n']} of {total} {noun} ({pct(d['share'])})"
        tag = (f'<span class="vk-tag">{"yours" if d["lineage"] == call else "within " + _esc(call)}</span>'
               if is_mine else "")
        rows.append(
            f'<div class="vk-row{" mine" if is_mine else ""}" title="{_esc(tip)}">'
            f'<div class="vk-label">{_esc(d["lineage"])}</div>'
            f'<div class="vk-track"><div class="vk-bar{" mine " + tone if is_mine else ""}" '
            f'style="width:{100 * d["share"] / top:.1f}%"></div></div>'
            f'<div class="vk-val">{pct(d["share"])} ({d["n"]}){tag}</div></div>')
    return f'<div class="vk-chart" role="img" aria-label="{_esc(noun)} by lineage">{"".join(rows)}</div>'


def _mark(freq: dict, tone: str, label: str) -> str:
    lo, hi = freq["ci95"]
    return (f'<div class="vk-ci {tone}" style="left:{100 * lo:.1f}%;width:{100 * (hi - lo):.1f}%"></div>'
            f'<div class="vk-dot {tone}" style="left:{100 * (freq["freq"] or 0):.1f}%" '
            f'title="{_esc(label)}"></div>')


def then_now(markers: list[dict]) -> str:
    """Viking-age and Iron Age Britain frequencies (marks and 95% intervals) beside the present-day range."""
    rows = []
    for mk in markers:
        v, b = mk["ancient"]["viking"], mk["ancient"]["britain_ia"]
        pd = list(mk["present_day"].values())
        tip_v = (f"Viking Age: {pct(v['freq'])} (95% interval {pct(v['ci95'][0])} to {pct(v['ci95'][1])}, "
                 f"{v['n']} reads)")
        tip_b = (f"Iron Age Britain: {pct(b['freq'])} (95% interval {pct(b['ci95'][0])} to {pct(b['ci95'][1])}, "
                 f"{b['n']} reads)")
        tip = f"{mk['trait']}: {tip_v}; {tip_b}; present day {pct(min(pd))} to {pct(max(pd))}"
        rows.append(
            f'<div class="vk-mrow" title="{_esc(tip)}"><div><strong>{_esc(mk["trait"])}</strong>'
            f'<div class="vk-muted">{_esc(mk["gene"])} {_esc(mk["rsid"])}, allele {_esc(mk["effect_allele"])}</div>'
            f'</div><div class="vk-mtrack">'
            f'<div class="vk-range" style="left:{100 * min(pd):.1f}%;width:{100 * (max(pd) - min(pd)):.1f}%"></div>'
            f'{_mark(v, "s1", tip_v)}{_mark(b, "s2", tip_b)}</div></div>')
    axis = ('<div class="vk-mrow"><div></div><div class="vk-muted" style="display:flex;'
            'justify-content:space-between"><span>0%</span><span>50%</span><span>100%</span></div></div>')
    legend = ('<div class="vk-legend"><span><span class="vk-key dot s1"></span>Viking Age (Scandinavia)</span>'
              '<span><span class="vk-key dot s2"></span>Iron Age Britain</span>'
              f'<span><span class="vk-key range"></span>Present day: range across {PRESENT_DAY_TEXT}</span>'
              '<span>Lines: 95% intervals</span></div>')
    return (f'{legend}<div class="vk-chart" role="img" aria-label="Allele frequencies then and now">'
            f'{"".join(rows)}{axis}</div>')


def _year(ce: int) -> str:
    return f"{-ce} BC" if ce < 0 else f"AD {ce}"


def _trajectory_svg(mk: dict) -> str:
    """One marker in each period of both regions (marks, 95% whiskers, lines) and the present-day range.

    The time axis is linear from 4500 BC to AD 1600, with the Mesolithic in its own slot on the left (its people
    lived several thousand years earlier) and today on the right.
    """
    w, h, left, top, bottom = 290, 140, 30, 12, 26
    x_meso, x0, x1, x_today = left + 10, left + 30, w - 34, w - 14

    def x(row: dict) -> float:
        if row["period"] == MESO_SLOT:
            return x_meso
        ce = min(END_CE, max(START_CE, row["mean_ce"]))
        return x0 + (ce - START_CE) / (END_CE - START_CE) * (x1 - x0)

    def y(f: float) -> float:
        return top + (1 - f) * (h - top - bottom)

    parts = [f'<line class="grid" x1="{left}" x2="{w - 6}" y1="{y(g):.1f}" y2="{y(g):.1f}"/>'
             f'<text class="tick" x="{left - 4}" y="{y(g) + 3:.1f}" text-anchor="end">{int(100 * g)}</text>'
             for g in (0, 0.5, 1)]
    xb = (x_meso + x0) / 2
    parts.append(f'<line class="break" x1="{xb:.1f}" x2="{xb:.1f}" y1="{top}" y2="{h - bottom}"/>')
    ticks = [(x_meso, "Meso")] + [(x0 + (ce - START_CE) / (END_CE - START_CE) * (x1 - x0), lab)
                                  for ce, lab in ((-3000, "3000 BC"), (-1000, "1000 BC"), (1000, "AD 1000"))]
    ticks.append((x_today, "Today"))
    parts += [f'<text class="tick" x="{tx:.1f}" y="{h - 8}" text-anchor="middle">{_esc(t)}</text>' for tx, t in ticks]
    labels = []
    for region, rows in mk["timeline"].items():
        tone = REGION_CLASS.get(region, "s1")
        pts = [r for r in rows if r["n"]]
        line = [r for r in pts if r["period"] != MESO_SLOT]
        if len(line) > 1:
            parts.append(f'<polyline class="line {tone}" points="' + " ".join(
                f"{x(r):.1f},{y(r['freq']):.1f}" for r in line) + '"/>')
        for r in pts:
            lo, hi = r["ci95"]
            cx, cy = x(r), y(r["freq"])
            tip = (f"{region}, {r['period']} (about {_year(r['mean_ce'])}, {r['n_people']} people): "
                   f"{pct(r['freq'])}, {r['k']:g} of {r['n']} reads, 95% interval {pct(lo)} to {pct(hi)}")
            mark = (f'<circle class="pt {tone}" cx="{cx:.1f}" cy="{cy:.1f}" r="4.5"><title>{_esc(tip)}</title>'
                    f'</circle>' if tone == "s1" else
                    f'<rect class="pt {tone}" x="{cx - 4:.1f}" y="{cy - 4:.1f}" width="8" height="8" rx="1.5">'
                    f'<title>{_esc(tip)}</title></rect>')
            parts.append(f'<line class="whisker {tone}" x1="{cx:.1f}" x2="{cx:.1f}" y1="{y(hi):.1f}" '
                         f'y2="{y(lo):.1f}"/>{mark}')
        labels.append(f"{region}: " + ", ".join(f"{r['period']} {pct(r['freq'])}" for r in pts))
    pd = list(mk["present_day"].values())
    tip = "Present day: " + ", ".join(f"{PRESENT_DAY_SHORT[k]} {pct(v)}" for k, v in mk["present_day"].items())
    parts.append(f'<rect class="today" x="{x_today - 4:.1f}" y="{y(max(pd)):.1f}" width="8" '
                 f'height="{max(3.0, y(min(pd)) - y(max(pd))):.1f}" rx="3"><title>{_esc(tip)}</title></rect>')
    label = (f"{mk['trait']} allele {mk['effect_allele']} by period. " + "; ".join(labels) +
             f"; present day {pct(min(pd))} to {pct(max(pd))}")
    return f'<svg viewBox="0 0 {w} {h}" role="img" aria-label="{_esc(label)}">{"".join(parts)}</svg>'


def trajectories(markers: list[dict], h: str = "h4") -> str:
    """Small multiples, one per marker, all on the same 0-100% scale and time axis, with the numbers in a table. `h` is the heading of each marker: h4 under a section's own h3, h3 directly under its h2 (E-326: a heading level is not skipped)."""
    cells = "".join(
        f'<div class="vk-mult"><{h}>{_esc(mk["trait"])}</{h}><div class="vk-muted">{_esc(mk["gene"])} '
        f'{_esc(mk["rsid"])}, allele {_esc(mk["effect_allele"])}</div>{_trajectory_svg(mk)}</div>'
        for mk in markers if any(mk["timeline"].values()))
    legend = ('<div class="vk-legend"><span><span class="vk-key dot s1"></span>Ancient Scandinavians (solid line)'
              '</span><span><span class="vk-key dot s2"></span>Ancient Britain and Ireland (dashed line)</span>'
              f'<span><span class="vk-key range"></span>Present day: range across {PRESENT_DAY_TEXT}</span>'
              '<span>Whiskers: 95% intervals; each mark is a period, placed at its people&rsquo;s mean date</span>'
              '</div>')
    return f'{legend}<div class="vk-grid">{cells}</div>{_numbers(markers)}'


def _numbers(markers: list[dict]) -> str:
    rows = []
    for mk in markers:
        for region, pts in mk["timeline"].items():
            for r in pts:
                lo, hi = r["ci95"]
                rows.append(f'<tr><td>{_esc(mk["gene"])} {_esc(mk["rsid"])}</td><td>{_esc(region)}</td>'
                            f'<td>{_esc(r["period"])}</td><td class="num">{_esc(_year(r["start_ce"]))} to '
                            f'{_esc(_year(r["end_ce"]))}</td><td class="num">{r["n_people"]}</td>'
                            f'<td class="num">{r["k"]:g} of {r["n"]}</td><td class="num">{pct(r["freq"])} '
                            f'({pct(lo)} to {pct(hi)})</td></tr>')
    if not rows:
        return ""
    return ('<details class="vk-numbers"><summary>The numbers behind these charts</summary><div class="vk-tablewrap">'
            '<table class="vk"><thead><tr><th>Marker</th><th>Region</th><th>Period</th><th>Dates (people&rsquo;s '
            'mean dates)</th><th>People</th><th>Reads with the allele</th><th>Share (95% interval)</th></tr></thead>'
            f'<tbody>{"".join(rows)}</tbody></table></div></details>')
