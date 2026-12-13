# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Report sections for wellness: holistic synthesis, life-stage playbook, environment, panels, HLA, urologic, detoxification and metals.

Layer: L3 presentation. Moved verbatim from `report/renderers.py` (restructure Phase 4a).
"""

from __future__ import annotations

from core.pgx_display_policy import hla_clinical_text
from report.components.html import (
    _esc,
)


def build_holistic_synthesis_html(hs: dict | None) -> str:
    """Cross-panel synthesis — genome leverage score + insights + priorities.
    Rendered FIRST after the exec summary so readers see the meta-view."""
    if not hs or not hs.get("available"):
        return ""

    gl = hs.get("genome_leverage") or {}
    score = gl.get("score", 50)
    tier = gl.get("tier", "—")
    tier_color = {"Very favorable": "#1a7f37", "Favorable": "#2a9d8f",
                  "Balanced": "#d29922", "Actionable risk": "#b3261e"}.get(tier, "#41505f")

    reasons_up = "".join(f'<div>+ {_esc(u)}</div>' for u in gl.get("reasons_up", []))
    reasons_down = "".join(f'<div>− {_esc(d)}</div>' for d in gl.get("reasons_down", []))
    reasons_col = ""
    if reasons_up:
        reasons_col += (f'<div style="color:#1a7f37;font-size:.86em;line-height:1.6">'
                        f'<div style="font-weight:700">Drivers up</div>{reasons_up}</div>')
    if reasons_down:
        reasons_col += (f'<div style="color:#b3261e;font-size:.86em;line-height:1.6;margin-top:8px">'
                        f'<div style="font-weight:700">Drivers down</div>{reasons_down}</div>')

    leverage_hero = f"""
<div style="display:flex;gap:20px;align-items:center;flex-wrap:wrap;
     background:linear-gradient(135deg,#f4f8fc,#eef2f7);border:1.5px solid {tier_color};
     border-radius:14px;padding:20px 24px;margin:14px 0">
  <div style="text-align:center;min-width:140px">
    <div style="font-size:.75em;color:#5b6673;text-transform:uppercase;letter-spacing:.05em">
      Genome Leverage Score</div>
    <div style="font-size:3em;font-weight:800;color:{tier_color};line-height:1.2;margin-bottom:4px">{score}</div>
    <div style="font-size:.85em;color:{tier_color};font-weight:700">{_esc(tier)}</div>
  </div>
  <div style="flex:1;min-width:280px">
    <div style="line-height:1.6;color:#33404d">{_esc(gl.get('narrative',''))}</div>
    <div style="display:flex;gap:20px;margin-top:12px;flex-wrap:wrap">{reasons_col}</div>
  </div>
</div>"""

    # Insights
    insights_html = ""
    for i in hs.get("insights", []):
        impact_color = {"actionable": "#b3261e", "caution": "#d29922",
                        "informational": "#2b5f8e"}.get(i.get("impact"), "#41505f")
        # Show the MEASUREMENT, not just which module supplied it. Each evidence
        # entry carries a `value` or `finding` — "hs-CRP 2.1 mg/L", "Ferritin
        # 180", "Yamnaya 48% · EEF 31%", "COMT met/met · MAOA low" — and the pill
        # printed only e["module"], so the reader saw "bloodwork" where the
        # actual number was already computed and sitting in the dict.
        def _pill(e: dict) -> str:
            detail = e.get("value") or e.get("finding") or ""
            mod = e.get("module", "")
            label = f"{mod} · {detail}" if (mod and detail) else (detail or mod)
            return (f'<span style="background:#eef4fb;color:#12467a;'
                    f'border:1px solid #dbe3ec;border-radius:14px;padding:2px 8px;'
                    f'margin:0 3px 3px 0;font-size:.72em;display:inline-block">'
                    f'{_esc(label)}</span>')

        ev = "".join(_pill(e) for e in i.get("evidence", []))
        insights_html += f"""
<div style="border:1px solid #e3e7ec;border-left:4px solid {impact_color};
     border-radius:8px;padding:12px 14px;margin:8px 0;background:#fff;break-inside:avoid">
  <div style="display:flex;justify-content:space-between;gap:8px;align-items:baseline;flex-wrap:wrap">
    <span style="font-weight:700;color:#12467a">{_esc(i['title'])}</span>
    <span style="font-size:.78em;color:{impact_color};font-weight:600">
      {_esc(i.get('impact','—'))} · sev {i.get('severity',1)}{
        " · " + _esc(str(i.get("confidence"))) if i.get("confidence") else ""}</span>
  </div>
  <div style="line-height:1.55;color:#33404d;margin:6px 0">{_esc(i['explanation'])}</div>
  <div style="line-height:1.55;color:#2b5f8e;font-size:.9em">
    <strong>Action:</strong> {_esc(i['action'])}</div>
  <div style="margin-top:6px">{ev}</div>
</div>"""

    # Priority actions
    priority_html = ""
    for a in hs.get("priority_actions", []):
        priority_html += f"""
<li style="margin:8px 0;line-height:1.55">
  <strong style="color:#12467a">{_esc(a['title'])}</strong>
  <div style="color:#4a5560;font-size:.9em;margin-top:3px">
    <em>Why:</em> {_esc(a['why'])}</div>
  <div style="color:#2b5f8e;font-size:.9em">
    <em>Action:</em> {_esc(a['action'])}</div></li>"""

    return f"""
<section class="holistic-section" id="holistic-synthesis">
<h2>Holistic synthesis — cross-panel patterns <span class="pro-pill">V6.13</span></h2>
<p class="anc-intro">
The synthesis layer: patterns that only exist when you look across panels.
No single module can catch these — they emerge from the interaction of
genotype, labs, ancestry, neurochemistry, and behavior. A Genome Leverage
Score summarizes the overall pattern; specific cross-panel insights follow,
each cited to the underlying findings that triggered it.
</p>
{leverage_hero}
<h3 style="margin:18px 0 6px">Cross-panel insights ({hs['n_insights']})</h3>
{insights_html or '<p style="color:var(--muted)">No cross-panel patterns detected.</p>'}
{f'<h3 style="margin:18px 0 6px">Prioritized actions</h3><ol style="line-height:1.55;padding-left:22px">{priority_html}</ol>' if priority_html else ''}
<div class="anc-caveat" style="margin-top:14px">
This is a heuristic synthesis layer; each individual insight is grounded in the
underlying modules but the composite is judgment, not clinical guidance.
</div>
</section>
"""


#: The names the life-stage tags print for the modules that produce them (G7 D-A-521): a tag is a source for the reader, not a key of the program.
_SOURCE_NAMES = {"holistic_synthesis": "Holistic synthesis", "family_planning": "Family planning", "addiction_genetics": "Addiction genetics", "immunogenetics": "Immunogenetics",
                 "neurochemistry": "Neurochemistry", "bloodwork": "Bloodwork", "general": "General guidance"}


def _source_name(source: str) -> str:
    """A tag such as "holistic_synthesis / bloodwork" as "Holistic synthesis and bloodwork"; an unknown key has its underscores replaced."""
    parts = [p.strip() for p in str(source).split("/")]
    names = [_SOURCE_NAMES.get(p, p.replace("_", " ")) for p in parts]
    return names[0] if len(names) == 1 else names[0] + " and " + " and ".join(n.lower() for n in names[1:])


def build_life_stage_playbook_html(lsp: dict | None) -> str:
    """Decade-by-decade life-stage playbook, current decade highlighted."""
    if not lsp or not lsp.get("available"):
        return ""

    decades_html = ""
    for d in lsp.get("decades", []):
        cur = d.get("is_current")
        border = "#12467a" if cur else "#e3e7ec"
        bg = "linear-gradient(135deg,#eef4fb,#f4f8fc)" if cur else "#fff"
        here = ('<span style="background:#12467a;color:#fff;font-size:.7em;'
                'font-weight:700;padding:2px 8px;border-radius:10px;margin-left:8px">'
                'YOU ARE HERE</span>') if cur else ""
        base_items = "".join(f"<li style='margin:3px 0;line-height:1.5'>{_esc(x)}</li>"
                             for x in d.get("base", []))
        genome_items = ""
        for gi in d.get("genome_items", []):
            genome_items += (
                f'<li style="margin:4px 0;line-height:1.5">{_esc(gi["text"])}'
                f'<span style="color:#9aa4b0;font-size:.8em"> — {_esc(_source_name(gi["source"]))}</span></li>')
        genome_block = (f'<div style="font-weight:600;font-size:.85em;color:#12467a;'
                        f'margin-top:8px">Tuned to your genome:</div>'
                        f'<ul style="margin:4px 0 0 18px">{genome_items}</ul>'
                        ) if genome_items else ""
        decades_html += f"""
<div style="border:1.5px solid {border};border-radius:10px;padding:14px 18px;
     margin:10px 0;background:{bg};break-inside:avoid">
  <div style="font-size:1.1em;font-weight:800;color:#12467a">{_esc(d['label'])}{here}</div>
  <div style="color:#5b6673;font-style:italic;font-size:.9em;margin:2px 0 8px">{_esc(d['theme'])}</div>
  <ul style="margin:0 0 0 18px">{base_items}</ul>
  {genome_block}
</div>"""

    lev = ""
    if lsp.get("leverage_tier"):
        lev = (f'<div style="color:#5b6673;font-size:.9em;margin-top:4px">'
               f'Genome Leverage: <strong>{lsp["leverage_score"]}/100 '
               f'({_esc(lsp["leverage_tier"])})</strong> — the higher this is, the '
               f'more these decade choices actually move your outcome.</div>')

    return f"""
<section class="life-stage-section" id="life-stage-playbook">
<h2>Life-stage playbook <span class="pro-pill">V6.18</span></h2>
<p class="anc-intro">
Decade-by-decade priorities synthesized from your whole genome — an
evidence-based preventive-medicine baseline for each decade, modulated by your
specific genetic risk profile (every genome-driven item is tagged to its source).
{_esc(lsp.get('note',''))}
</p>
{lev}
{decades_html}
<div class="anc-caveat" style="margin-top:12px">
General preventive-medicine framework personalized by genotype — not a
substitute for a primary-care physician's individualized screening schedule.
Screening ages follow current US guidelines and may differ by family history
and evolving recommendations.
</div>
</section>
"""


def build_environmental_optimization_html(eo: dict | None) -> str:
    """Environmental optimization — light timing, exercise modality, vitamin-D
    seasonality."""
    if not eo or not eo.get("available"):
        return ""

    def _protocol_list(items):
        return "".join(f"<li style='margin:4px 0;line-height:1.5'>{_esc(x)}</li>"
                       for x in (items or []))

    # Circadian
    circ_html = ""
    c = eo.get("circadian")
    if c:
        circ_html = f"""
<div style="border:1px solid #e3e7ec;border-left:4px solid #7c5cbf;border-radius:8px;
     padding:12px 14px;margin:8px 0;background:#fff">
  <div style="font-weight:700">🌅 Circadian light timing — <span style="color:#7c5cbf">{_esc(c['lean'])}</span></div>
  <div style="color:#4a5560;line-height:1.55;font-size:.9em;margin:4px 0">{_esc(c['detail'])}</div>
  <ul style="margin:6px 0 0 18px">{_protocol_list(c['protocol'])}</ul>
  <div style="font-size:.74em;color:#9aa4b0;margin-top:4px">{_esc(c['gene'])} {_esc(c['rsid'])} {_esc(c['genotype'])} · 📖 {_esc(c['citation'])}</div>
</div>"""

    # Exercise
    ex_html = ""
    e = eo.get("exercise")
    if e:
        basis = "".join(f'<li style="margin:2px 0">{_esc(b["call"])} '
                        f'<span style="color:#9aa4b0">({_esc(b["genotype"])})</span></li>'
                        for b in e.get("basis", []))
        ex_html = f"""
<div style="border:1px solid #e3e7ec;border-left:4px solid #2a9d8f;border-radius:8px;
     padding:12px 14px;margin:8px 0;background:#fff">
  <div style="font-weight:700">🏋️ Exercise-modality fit — <span style="color:#2a9d8f">{_esc(e['lean'])}</span></div>
  <div style="display:flex;gap:14px;margin:6px 0;flex-wrap:wrap">
    <div style="padding:5px 12px;background:#fff6e5;border-radius:6px">Power score <strong>{e['power_score']}</strong></div>
    <div style="padding:5px 12px;background:#eef4fb;border-radius:6px">Endurance score <strong>{e['endurance_score']}</strong></div>
  </div>
  <ul style="margin:4px 0 6px 18px">{basis}</ul>
  <div style="font-weight:600;font-size:.88em;color:#33404d">Training emphasis:</div>
  <ul style="margin:4px 0 0 18px">{_protocol_list(e['emphasis'])}</ul>
  <div style="color:#8a94a3;font-size:.84em;font-style:italic;margin-top:6px">{_esc(e['caveat'])}</div>
  <div style="font-size:.74em;color:#9aa4b0;margin-top:3px">📖 {_esc(e['citation'])}</div>
</div>"""

    # Vitamin D
    vd_html = ""
    v = eo.get("vitamin_d")
    if v:
        vars_txt = ""
        if v.get("variants"):
            vars_txt = ("<div style='font-size:.8em;color:#8a94a3;margin-top:4px'>"
                        + " · ".join(f"{_esc(x['gene'])} {_esc(x['genotype'])}"
                                     for x in v["variants"]) + "</div>")
        vd_html = f"""
<div style="border:1px solid #e3e7ec;border-left:4px solid #d29922;border-radius:8px;
     padding:12px 14px;margin:8px 0;background:#fff">
  <div style="font-weight:700">☀️ Vitamin-D seasonality — <span style="color:#8a6d3b">{_esc(v['tendency'])}</span></div>
  <div style="color:#4a5560;font-size:.88em;margin:3px 0">Supplement months (from latitude {v['latitude_assumed']:.0f}°): <strong>{_esc(v['supplement_months'])}</strong></div>
  <ul style="margin:6px 0 0 18px">{_protocol_list(v['protocol'])}</ul>
  {vars_txt}
  <div style="color:#8a94a3;font-size:.84em;font-style:italic;margin-top:6px">{_esc(v['caveat'])}</div>
  <div style="font-size:.74em;color:#9aa4b0;margin-top:3px">📖 {_esc(v['citation'])}</div>
</div>"""

    return f"""
<section class="env-optimization-section" id="environmental-optimization">
<h2>Environmental optimization <span class="pro-pill">V6.17</span></h2>
<p class="anc-intro">
Actionable behavioral protocols from your genotype — the "what to actually do
differently" layer. Light timing tuned to your chronotype, training emphasis
tuned to your muscle/power genetics, and vitamin-D supplementation tuned to
your pathway variants × latitude (assumed {eo['latitude_assumed']:.0f}°N —
pass your real latitude for precision).
</p>
{circ_html}
{ex_html}
{vd_html}
<div class="anc-caveat" style="margin-top:12px">{_esc(eo.get('note',''))}</div>
</section>
"""


def build_addiction_genetics_html(ag: dict | None) -> str:
    """Addiction genetics — alcohol / opioid / nicotine / cannabis susceptibility."""
    if not ag or not ag.get("available"):
        return ""
    c = ag["composite"]

    tier_color = {
        "Strongly protected": "#1a7f37", "Modestly protected": "#2a9d8f",
        "Baseline (typical European)": "#8b949e", "Baseline": "#8b949e",
        "Mixed": "#d29922",
        "Modestly susceptible": "#d29922", "Elevated susceptibility": "#b3261e",
        "Low overall susceptibility": "#1a7f37",
    }
    alc_color = tier_color.get(c["alcohol_tier"], "#8b949e")
    overall_color = tier_color.get(c["overall_tier"], "#8b949e")

    hero = f"""
<div style="display:grid;grid-template-columns:repeat(auto-fill,minmax(280px,1fr));gap:12px;
     margin:12px 0">
  <div style="background:linear-gradient(135deg,#f4f8fc,#eef2f7);border:1.5px solid {alc_color};
       border-radius:12px;padding:14px 18px">
    <div style="font-size:.75em;color:#5b6673;text-transform:uppercase;letter-spacing:.05em">Alcohol tier</div>
    <div style="font-size:1.3em;font-weight:800;color:{alc_color};margin:4px 0">{_esc(c['alcohol_tier'])}</div>
    <div style="color:#4a5560;font-size:.9em;line-height:1.5">{_esc(c['alcohol_narrative'])}</div>
  </div>
  <div style="background:linear-gradient(135deg,#f4f8fc,#eef2f7);border:1.5px solid {overall_color};
       border-radius:12px;padding:14px 18px">
    <div style="font-size:.75em;color:#5b6673;text-transform:uppercase;letter-spacing:.05em">Overall susceptibility</div>
    <div style="font-size:1.3em;font-weight:800;color:{overall_color};margin:4px 0">{_esc(c['overall_tier'])}</div>
    <div style="color:#4a5560;font-size:.9em;line-height:1.5">{_esc(c['overall_narrative'])}</div>
    <div style="color:#8a94a3;font-size:.78em;margin-top:6px">
      {c['n_protective']} protective · {c['n_susceptible']} susceptible · {c['n_conditional']} conditional</div>
  </div>
</div>"""

    flags_html = ""
    if c["clinical_flags"]:
        rows = "".join(
            f'<div style="border-left:4px solid #12467a;background:#eef4fb;'
            f'padding:10px 14px;border-radius:0 8px 8px 0;margin:6px 0">'
            f'<div style="font-weight:700;color:#12467a">{_esc(f["title"])}</div>'
            f'<div style="color:#4a5560;line-height:1.5;margin-top:3px">{_esc(f["text"])}</div>'
            f'</div>' for f in c["clinical_flags"])
        flags_html = (f'<h3 style="margin:18px 0 6px">💡 Clinically useful flags</h3>'
                      f'{rows}')

    impact_color = {"protective": "#177232", "susceptible": "#ba1f29",
                    "clinically-relevant": "#12467a", "informational": "#57606a",
                    "conditional": "#835800", "neutral": "#57606a"}
    impact_emoji = {"protective": "✅", "susceptible": "⚠", "clinically-relevant": "🩹",
                    "informational": "ℹ", "conditional": "◐", "neutral": "·"}

    domain_html = ""
    for cat in ag.get("categories", []):
        rows = ""
        for f in ag["by_category"].get(cat, []):
            border = impact_color.get(f["impact"], "#57606a")
            emoji = impact_emoji.get(f["impact"], "·")
            rows += f"""
<div style="border:1px solid #e3e7ec;border-left:4px solid {border};
     border-radius:6px;padding:11px 13px;margin:8px 0;background:#fff;break-inside:avoid">
  <div style="display:flex;justify-content:space-between;gap:10px;flex-wrap:wrap;align-items:baseline">
    <span style="font-weight:700">{emoji} {_esc(f['name'])}
      <span style="font-weight:400;color:#8a94a3;font-size:.85em"> · {_esc(f['gene'])}</span></span>
    <span style="font-size:.8em;color:{border};font-weight:600">{_esc(f['impact'])}</span>
  </div>
  <div style="font-weight:600;margin:4px 0;color:#33404d">{_esc(f['verdict'])}</div>
  <div style="color:#4a5560;line-height:1.55;font-size:.9em">{_esc(f['mechanism'])}</div>
  <div style="font-size:.86em;color:#2b5f8e;margin-top:4px"><strong>Action:</strong> {_esc(f['action'])}</div>
  <div style="font-size:.75em;color:#9aa4b0;margin-top:3px">
    genotype {_esc(f['genotype'])} · {_esc(f['rsid'])} · {_esc(f['confidence'])} confidence · 📖 {_esc(f['citation'])}</div>
</div>"""
        domain_html += f'<h3 style="margin:16px 0 4px">{_esc(cat)}</h3>{rows}'

    return f"""
<section class="addiction-section" id="addiction-genetics">
<h2>Addiction Genetics <span class="pro-pill">V6.14</span></h2>
<p class="anc-intro">
Alcohol, opioid, nicotine, and cannabis susceptibility from your genome, plus
stress × substance-use interaction loci. Composite tier + clinically-useful
flags (naltrexone response, opioid dosing, never-smoke warning, trauma-informed-
care alerts). Grounded in the primary literature (Edenberg 2004; Higuchi 1994;
Anton 2008; Thorgeirsson 2008; Binder 2008).
</p>
{hero}
{flags_html}
{domain_html}
<div class="anc-caveat" style="margin-top:14px">
Genetics contributes ~50% of the variance in substance-use-disorder risk in
population studies, but that's variance across the population — not
deterministic within an individual. Behavior, environment, life circumstances,
and trauma history dominate individual outcomes. This section is educational.
</div>
</section>
"""


def _research_inferences_html(c: dict) -> str:
    """The labeled, cited research inferences (OXTR, FKBP5), in no total; empty when none was typed."""
    ri = c.get("research_inferences") or []
    if not ri:
        return ""
    items = "".join(
        f"<li style='margin:6px 0'><strong>{_esc(r['gene'])}</strong> <span style='color:#8a94a3'>({_esc(r['rsid'])} {_esc(r['genotype'])})</span> "
        f"{_esc(r['text'])} <span style='color:#8a94a3;font-size:.85em'>Source: {_esc(r['citation'])}</span></li>" for r in ri)
    return (f"<h3 style='margin:16px 0 4px'>Published research inferences</h3>"
            f"<ul style='margin:0 0 6px 18px;line-height:1.55'>{items}</ul>")


def build_neurochemistry_html(nc: dict | None) -> str:
    """Neurochemistry — COMT axis + composite phenotype recommendations."""
    if not nc or not nc.get("available"):
        return ""
    c = nc["composite"]

    # ── Hero: composite phenotype summary ────
    def _pill(label, value, color):
        return (f'<div style="text-align:center;padding:10px 14px;background:#fff;'
                f'border:1px solid #e3e7ec;border-radius:8px">'
                f'<div style="font-size:.72em;color:#57606a;text-transform:uppercase;'
                f'letter-spacing:.05em">{label}</div>'
                f'<div style="font-size:1.05em;font-weight:700;color:{color}">{value}</div></div>')
    comt_col = {"warrior": "#b3261e", "worrier": "#2b5f8e",
                "middle": "#1a7f37"}.get(c["comt_class"], "#33404d")
    maoa_col = {"MAOA-H": "#1a7f37", "MAOA-L": "#835800",           # on a white card: the light theme's amber (E8b)
                "heterozygous": "#33404d"}.get(c["maoa_class"], "#33404d")
    bdnf_col = "#1a7f37" if "Val/Val" in c["bdnf_class"] else "#835800"
    hero_pills = (
        _pill("COMT axis", c["comt_class"].title(), comt_col) +
        _pill("MAOA", c["maoa_class"], maoa_col) +
        _pill("BDNF plasticity", c["bdnf_class"].split(" ")[0], bdnf_col))

    subs = "".join(f"<li style='margin:4px 0'>{_esc(s)}</li>" for s in c.get("substance_flags", []))
    subs_html = (f"<h4 style='margin:10px 0 4px'>Substance / addiction flags</h4>"
                 f"<ul style='margin:0 0 6px 18px'>{subs}</ul>") if subs else ""

    hero = f"""
<div style="background:linear-gradient(135deg,#f4f8fc,#eef2f7);border:1px solid #dbe3ec;
     border-radius:12px;padding:16px 20px;margin:12px 0">
  <div style="display:flex;gap:10px;flex-wrap:wrap;margin-bottom:10px">{hero_pills}</div>
  <div style="line-height:1.6;color:#33404d">
    <div style="margin-bottom:4px"><strong>Stress-response profile:</strong> {_esc(c['stress_response_profile'])}</div>
    <div style="margin-bottom:4px"><strong>Plasticity tier:</strong> {_esc(c['plasticity_tier'])}</div>
  </div>
</div>
<div style="display:grid;grid-template-columns:repeat(auto-fill,minmax(340px,1fr));gap:10px;margin:12px 0">
  <div style="border:1px solid #dbe3ec;border-radius:8px;padding:11px 14px;background:#fff">
    <div style="font-size:.75em;color:#8a94a3;text-transform:uppercase">Stimulant response</div>
    <div style="line-height:1.55">{_esc(c['stimulant_response'])}</div></div>
  <div style="border:1px solid #dbe3ec;border-radius:8px;padding:11px 14px;background:#fff">
    <div style="font-size:.75em;color:#8a94a3;text-transform:uppercase">SSRI response</div>
    <div style="line-height:1.55">{_esc(c['ssri_response'])}</div></div>
  <div style="border:1px solid #dbe3ec;border-radius:8px;padding:11px 14px;background:#fff">
    <div style="font-size:.75em;color:#8a94a3;text-transform:uppercase">Caffeine protocol</div>
    <div style="line-height:1.55">{_esc(c['caffeine_protocol'])}</div></div>
  <div style="border:1px solid #dbe3ec;border-radius:8px;padding:11px 14px;background:#fff">
    <div style="font-size:.75em;color:#8a94a3;text-transform:uppercase">Meditation-style fit</div>
    <div style="line-height:1.55">{_esc(c['meditation_fit'])}</div></div>
  <div style="border:1px solid #dbe3ec;border-radius:8px;padding:11px 14px;background:#fff;grid-column:1/-1">
    <div style="font-size:.75em;color:#8a94a3;text-transform:uppercase">Career neurotype</div>
    <div style="line-height:1.55">{_esc(c['career_neurotype'])}</div>{subs_html}</div>
</div>"""

    research_html = _research_inferences_html(c)

    # ── Domain findings ────
    domain_html = ""
    for cat in nc.get("categories", []):
        rows = ""
        for f in nc["by_category"].get(cat, []):
            rows += f"""
<div style="border:1px solid #e3e7ec;border-left:4px solid #12467a;border-radius:6px;
     padding:11px 13px;margin:8px 0;background:#fff">
  <div style="display:flex;justify-content:space-between;gap:10px;flex-wrap:wrap;align-items:baseline">
    <span style="font-weight:700">{_esc(f['name'])}
      <span style="font-weight:400;color:#8a94a3;font-size:.85em"> · {_esc(f['gene'])}</span></span>
    <span style="font-size:.8em;color:#8a94a3">{_esc(f['confidence'])} confidence</span>
  </div>
  <div style="font-weight:600;color:#33404d;margin:4px 0">{_esc(f['phenotype'])}</div>
  <div style="line-height:1.55;color:#4a5560;font-size:.9em">{_esc(f['mechanism'])}</div>
  <div style="font-size:.86em;color:#2b5f8e;margin-top:4px"><strong>Action:</strong> {_esc(f['action'])}</div>
  <div style="font-size:.75em;color:#9aa4b0;margin-top:3px">
    genotype {_esc(f['genotype'])} · {_esc(f['rsid'])} · 📖 {_esc(f['citation'])}</div>
</div>"""
        domain_html += f'<h3 style="margin:16px 0 4px">{_esc(cat)}</h3>{rows}'

    return f"""
<section class="neurochemistry-section" id="neurochemistry">
<h2>Neurochemistry <span class="pro-pill">V6.12</span></h2>
<p class="anc-intro">
Your dopamine, serotonin, plasticity, stress, and reward-signaling profile — packaged
into a composite phenotype with concrete stimulant, SSRI, caffeine, meditation, and
career recommendations. Grounded in the primary literature (COMT: Egan 2001 PNAS,
Diamond 2007; BDNF: Egan 2003 Cell, Chen 2006 Science; MAOA: Caspi 2002 Science).
</p>
{hero}
{domain_html}
{research_html}
<div class="anc-caveat" style="margin-top:14px">
Behavioral genetics of common variants operates at the level of <em>population
tendencies</em>, not individual determinism. Effect sizes for most of these loci
are modest (OR 1.1-1.5 per allele). Use as a decision-support layer for practices
you'd already consider — not a verdict on who you are.
</div>
</section>
"""


def build_immunogenetics_html(ig: dict | None) -> str:
    """Immunogenetics — viral/bacterial/parasitic resistance + Historical Selection."""
    if not ig or not ig.get("available"):
        return ""
    impact_color = {"protective": "#177232", "susceptible": "#ba1f29",
                    "intermediate": "#835800", "neutral": "#57606a",
                    "informational": "#57606a"}
    impact_emoji = {"protective": "🛡", "susceptible": "⚠",
                    "intermediate": "◐", "neutral": "·", "informational": "ℹ"}

    # Headline resistances — hero cards
    headlines_html = ""
    if ig.get("headlines"):
        cards = ""
        for h in ig["headlines"]:
            cards += f"""
<div style="border:1.5px solid #3fb950;border-radius:10px;padding:12px 14px;
     background:linear-gradient(135deg,#f2f9f4,#eef4fb)">
  <div style="font-size:1.4em">🛡</div>
  <div style="font-weight:700;color:#12467a">{_esc(h['name'])}</div>
  <div style="color:#5b6673;font-size:.9em;margin:4px 0">{_esc(h['verdict'])}</div>
  <div style="color:#8a94a3;font-size:.78em">{_esc(h['gene'])} · {_esc(h['rsid'])} · genotype {_esc(h['genotype'])}</div>
</div>"""
        headlines_html = (f'<h3 style="margin:14px 0 8px;color:#1a7f37">🥇 Headline Resistances</h3>'
                          f'<div style="display:grid;grid-template-columns:repeat(auto-fill,minmax(300px,1fr));gap:10px;margin-bottom:14px">{cards}</div>')

    # All findings by category
    domain_html = ""
    for cat in ig.get("categories", []):
        items = ig["by_category"].get(cat, [])
        if not items:
            continue
        rows = ""
        for f in items:
            border = impact_color.get(f["impact"], "#57606a")
            emoji = impact_emoji.get(f["impact"], "·")
            hist = (f'<div style="margin-top:6px;font-size:.82em;color:#12467a;'
                    f'background:#eef4fb;border-radius:4px;padding:4px 8px">'
                    f'📜 <strong>Historical:</strong> {_esc(f["historical"])}</div>') if f.get("historical") else ""
            rows += f"""
<div style="border:1px solid var(--bdr,#e3e7ec);border-left:4px solid {border};
     border-radius:6px;padding:11px 13px;margin:8px 0;background:#fff;break-inside:avoid">
  <div style="display:flex;justify-content:space-between;gap:10px;flex-wrap:wrap;align-items:baseline">
    <span style="font-weight:700">{emoji} {_esc(f['name'])}
      <span style="font-weight:400;color:#8a94a3;font-size:.85em"> · {_esc(f['gene'])}</span></span>
    <span style="font-size:.8em;color:{border};font-weight:600">{_esc(f['impact'])}</span>
  </div>
  <div style="font-weight:600;margin:4px 0;color:#33404d">{_esc(f['verdict'])}</div>
  <div style="color:#4a5560;line-height:1.5;font-size:.9em">{_esc(f['mechanism'])}</div>
  <div style="font-size:.86em;color:#2b5f8e;margin-top:4px"><strong>Action:</strong> {_esc(f['action'])}</div>
  <div style="font-size:.75em;color:#9aa4b0;margin-top:3px">
    genotype {_esc(f['genotype'])} · {_esc(f['rsid'])} · {_esc(f['confidence'])} confidence · 📖 {_esc(f['citation'])}</div>
  {hist}
</div>"""
        domain_html += f'<h3 style="margin:16px 0 4px">{_esc(cat)}</h3>{rows}'

    # Historical Selection Timeline
    timeline_html = ""
    tl = ig.get("historical_timeline") or []
    if tl:
        rows = ""
        for ev in tl:
            rows += f"""
<tr>
  <td style="white-space:nowrap;color:#8a94a3">{_esc(ev['epoch'])}</td>
  <td><strong>{_esc(ev['driver'])}</strong></td>
  <td>{_esc(ev['finding'])}</td>
  <td style="color:#4a5560">{_esc(ev['verdict'])}</td>
</tr>"""
        timeline_html = f"""
<h3 style="margin:20px 0 6px;color:#8a4900">📜 Historical Selection Timeline</h3>
<p style="color:#5b6673;font-size:.9em">Each protective variant in your genome maps to a
historical pressure that selected for it. Reading down this list is reading a summary of
what your ancestors survived.</p>
<div class="tbl-wrap"><table class="snp-tbl"><thead><tr>
  <th>Epoch</th><th>Selection pressure</th><th>Your variant</th><th>Effect</th></tr></thead>
<tbody>{rows}</tbody></table></div>"""

    return f"""
<section class="immunogenetics-section" id="immunogenetics">
<h2>Immunogenetics <span class="pro-pill">V6.11</span></h2>
<p class="anc-intro">
Your genetic resistance and susceptibility to human pathogens — viral, bacterial,
parasitic — plus a Historical Selection Timeline that connects your protective
variants to the pandemics that shaped them. {ig['n_findings']} {'finding' if ig['n_findings'] == 1 else 'findings'}:
<span style="color:#1a7f37"><strong>{ig['n_protective']} protective</strong></span> ·
<span style="color:#b3261e"><strong>{ig['n_susceptible']} susceptible</strong></span> ·
{ig['n_intermediate']} intermediate.
</p>
{headlines_html}
{domain_html}
{timeline_html}
<div class="anc-caveat" style="margin-top:16px">
Resistance / susceptibility estimates from the screened marker set.
Population-average
effects; individual outcomes depend on exposure, vaccination, HLA, and behavior.
Vaccination and standard infection prevention still apply regardless of genotype.
</div>
</section>
"""


# ── Detoxification & metal / oxidative sections ───────────────────────────────

_DETOX_IMPACT_STYLE = {
    "higher-load":      ("var(--red)", "activates faster"),
    "reduced-clearance":("var(--red)", "clears slower"),
    "reduced":          ("var(--ora)", "reduced"),
    "intermediate":     ("var(--muted)", "intermediate"),
    "typical":          ("var(--grn)", "typical"),
    "protective":       ("var(--grn)", "protective"),
}


def build_urologic_html(ur: dict | None) -> str:
    """Urologic common-variant markers (research use only) — OAB, BPH, prostate cancer, kidney stones,
    testicular / reproductive, DHT metabolism. The inherited conditions of the urinary tract are the "Urinary Tract Genetics" section."""
    if not ur or not ur.get("available"):
        return ""
    impact_color = {
        "higher-load": "var(--red)", "reduced": "var(--ora)",
        "reduced-clearance": "var(--red)", "intermediate": "var(--muted)",
        "typical": "var(--grn)", "protective": "var(--grn)",
    }
    conf_col = {"high": "var(--grn)", "moderate": "var(--ora)", "low": "var(--muted)"}

    domains_html = ""
    for cat in ur.get("categories", []):
        items = ur["by_category"].get(cat, [])
        rows = ""
        for f in items:
            border = impact_color.get(f["impact"], "var(--muted)")
            rows += f"""
<div style="border:1px solid var(--bdr);border-left:4px solid {border};border-radius:6px;
     padding:12px;margin:8px 0;background:var(--bg2)">
  <div style="display:flex;justify-content:space-between;gap:10px;flex-wrap:wrap;align-items:baseline">
    <div style="font-weight:700">{_esc(f['trait'])}
      <span style="font-weight:400;color:var(--muted);font-size:.85em"> · {_esc(f['gene'])}</span></div>
    <div><span style="color:{border};font-weight:600;font-size:.85em">{_esc(f['impact'])}</span>
      <span style="color:{conf_col.get(f['confidence'], 'var(--muted)')};font-size:.8em"> · {_esc(f['confidence'])} confidence</span></div>
  </div>
  <div style="margin:6px 0;line-height:1.5">{_esc(f['result'])}</div>
  <div style="font-size:.9em;color:var(--acc2)"><strong>Note:</strong> {_esc(f['action'])}</div>
  <div style="font-size:.78em;color:var(--dim);margin-top:4px;font-family:var(--mono)">
    {_esc(f['rsid'])} · genotype {_esc(f['genotype'])} · {_esc(f['evidence'])}</div>
</div>"""
        domains_html += f'<h3 style="margin-top:18px">{_esc(cat)}</h3>{rows}'

    return f"""
<section class="urologic-section" id="urologic">
<h2>Urologic Common-Variant Markers <span class="pro-pill">research use only</span></h2>
<p class="anc-intro">
Common variants that have been studied in association studies of urologic traits —
<strong>bladder function (OAB)</strong>, <strong>BPH &amp; 5α-reductase</strong>,
<strong>prostate cancer</strong>, <strong>kidney stones</strong>,
<strong>testicular germ-cell tumor</strong> and <strong>sex-hormone binding</strong>.
{ur['n_findings']} markers across {len(ur.get('categories', []))} groups. Inherited conditions of the
urinary tract, including HOXB13 G84E, are read gene by gene in the Urinary Tract Genetics
section above, not here.
</p>
<div class="urologic-domains">{domains_html}</div>
<div class="anc-caveat" style="margin-top:14px">
<strong>Research use only, not a diagnosis or a risk estimate.</strong> Each marker is a
common variant with a small effect in association studies. Under this project's pre-registered
rules, such markers are susceptibility evidence only: never a diagnosis, a probability, a
treatment recommendation or an economic pathway. Family history and clinical tests remain the
tools for these conditions. Only the ADRB3 marker has been checked against the literature in
this project's urologic evidence review; the text for the other markers is limited to what is
not in dispute.
</div>
</section>
"""


def build_detox_html(dx: dict | None) -> str:
    """Detoxification & Environmental Resilience — smoke / PAH / heavy metals."""
    if not dx or not dx.get("available"):
        return ""

    sr = dx.get("smoke_resilience", {})
    sr_color = sr.get("color", "#8b949e")
    mismatch_badge = ""
    if sr.get("activate_but_dont_clear"):
        mismatch_badge = (
            '<div style="margin-top:8px;padding:8px 12px;border-radius:6px;'
            'background:rgba(248,81,73,.12);border:1px solid #f8514955;font-size:.9em">'
            '⚠ <strong>Activate-but-don’t-clear pattern detected:</strong> your '
            'Phase I enzymes bioactivate combustion toxicants faster than your '
            'Phase II / antioxidant system clears them — the genotype combination '
            'most worth protecting against smoke exposure.</div>'
        )

    score_card = f"""
<div style="border:1.5px solid {sr_color};border-radius:10px;padding:16px;margin:14px 0;
     background:linear-gradient(180deg,var(--bg3),var(--bg2))">
  <div style="display:flex;align-items:baseline;gap:12px;flex-wrap:wrap">
    <div style="font-size:1.4em;font-weight:800;color:{sr_color}">{_esc(sr.get('tier','—'))}</div>
    <div style="color:var(--muted);font-size:.9em">Wildfire-smoke resilience index</div>
  </div>
  <p style="margin:8px 0 0;line-height:1.55">{_esc(sr.get('headline',''))}</p>
  <div style="display:flex;gap:16px;margin-top:10px;flex-wrap:wrap;font-size:.86em;color:var(--muted)">
    <span>Phase I activation hits: <strong>{sr.get('activation_hits',0)}</strong></span>
    <span>Phase II clearance deficits: <strong>{sr.get('clearance_deficit_hits',0)}</strong></span>
    <span>Antioxidant deficits: <strong>{sr.get('antioxidant_deficit_hits',0)}</strong></span>
  </div>
  {mismatch_badge}
</div>
"""

    # Findings grouped by domain
    domains_html = ""
    by_cat = dx.get("by_category", {})
    for cat in dx.get("category_order", list(by_cat.keys())):
        items = by_cat.get(cat, [])
        if not items:
            continue
        rows = ""
        for f in items:
            color, label = _DETOX_IMPACT_STYLE.get(f.get("impact"), ("var(--muted)", f.get("impact", "")))
            rows += f"""
<div style="border:1px solid var(--bdr);border-left:4px solid {color};border-radius:6px;
     padding:12px;margin:8px 0;background:var(--bg2)">
  <div style="display:flex;justify-content:space-between;gap:10px;flex-wrap:wrap;align-items:baseline">
    <div style="font-weight:700">{_esc(f.get('trait',''))}
      <span style="font-weight:400;color:var(--muted);font-size:.85em"> · {_esc(f.get('gene',''))}</span></div>
    <div><span style="color:{color};font-weight:600;font-size:.85em">{_esc(label)}</span>
      <span style="color:var(--dim);font-size:.8em"> · {_esc(f.get('confidence',''))} confidence</span></div>
  </div>
  <div style="margin:6px 0;line-height:1.5">{_esc(f.get('result',''))}</div>
  <div style="font-size:.9em;color:var(--acc2)"><strong>Action:</strong> {_esc(f.get('action',''))}</div>
  <div style="font-size:.78em;color:var(--dim);margin-top:4px;font-family:var(--mono)">
    {_esc(f.get('rsid',''))} · genotype {_esc(f.get('genotype',''))} · {_esc(f.get('evidence',''))}</div>
</div>
"""
        domains_html += (
            f'<h3 style="margin-top:18px">{_esc(cat)}</h3>{rows}'
        )

    # Personalized protocol
    proto = dx.get("protocol", {})

    def _proto_block(title, items, key_item="item", key_detail="detail"):
        if not items:
            return ""
        lis = ""
        for it in items:
            emph = it.get("emphasis")
            star = (' <span style="background:var(--red);color:#fff;border-radius:4px;'
                    'padding:0 6px;font-size:.7em;vertical-align:middle">PRIORITY</span>'
                    if emph == "high" else "")
            lis += (
                f'<li style="margin:8px 0"><strong>{_esc(it.get(key_item,""))}</strong>{star}'
                f'<div style="color:var(--muted);font-size:.92em;line-height:1.5;margin-top:2px">'
                f'{_esc(it.get(key_detail,""))}</div></li>'
            )
        return (f'<h3 style="margin-top:18px">{_esc(title)}</h3>'
                f'<ul style="list-style:none;padding-left:0;margin:0">{lis}</ul>')

    protocol_html = (
        _proto_block("Your personalized nutrition levers", proto.get("nutrition"))
        + _proto_block("Behavioral protection during smoke events", proto.get("behavioral"))
        + _proto_block("Heavy-metal exposure & measurement", proto.get("metal"))
    )

    smoke = dx.get("smoke_context", "")
    smoke_html = (
        f'<div style="border-left:4px solid var(--acc);background:var(--bg2);'
        f'padding:12px 14px;border-radius:6px;margin:14px 0;line-height:1.55">'
        f'{_esc(smoke)}</div>' if smoke else ""
    )

    return f"""
<section class="detox-section" id="detoxification">
<h2>Detoxification &amp; environmental resilience <span class="pro-pill">V10</span></h2>
<p class="anc-intro">
How your genome handles the toxicant load from <strong>wildfire / wood / tobacco
smoke</strong> and <strong>heavy metals</strong> — the balance between Phase I
activation, Phase II conjugation, and the antioxidant response, plus a
genotype-tuned action plan.
</p>
{smoke_html}
{score_card}
<div class="detox-domains">{domains_html}</div>
<div class="detox-protocol">
  <h2 style="font-size:1.25em;margin-top:24px">Your Personalized Detox Protocol</h2>
  {protocol_html}
</div>
<div class="anc-caveat" style="margin-top:16px">
<strong>Informational, not diagnostic.</strong> These are consumer-chip
genotype tendencies, not measurements of your toxicant burden or detox capacity.
A true GSTM1/GSTT1-null status needs a PCR/CNV assay; blood-lead, urine
heavy-metals and lung function are lab/clinical tests. The behavioral
protections during smoke events benefit everyone regardless of genotype — the
genetics only personalize <em>emphasis</em>. Discuss supplements (especially NAC
and selenium) with a clinician before starting.
</div>
</section>
"""


def build_metal_oxidative_html(mx: dict | None) -> str:
    """Metal-handling, oxidative-defense & neurodegeneration panel (wires in the
    previously-unrendered metal_oxidative module)."""
    if not mx or not mx.get("predictions"):
        return ""
    conf_color = {"high": "#3fb950", "moderate": "#d29922", "low": "#8b949e"}
    domains_html = ""
    for cat in mx.get("categories", list(mx.get("by_category", {}).keys())):
        items = mx.get("by_category", {}).get(cat, [])
        if not items:
            continue
        rows = ""
        for f in items:
            c = conf_color.get(f.get("confidence"), "#8b949e")
            clinical = ""
            if f.get("clinical_variant"):
                cv = f["clinical_variant"]
                clinical = (
                    f'<div style="margin-top:6px;padding:6px 10px;border-radius:6px;'
                    f'background:rgba(248,81,73,.10);border:1px solid #f8514955;font-size:.85em">'
                    f'🧬 <strong>Clinically-reportable:</strong> {_esc(cv.get("gene",""))} '
                    f'{_esc(cv.get("variant",""))} — {_esc(cv.get("clinical_significance",""))} '
                    f'({_esc(cv.get("inheritance",""))})</div>'
                )
            rows += f"""
<div style="border:1px solid var(--bdr);border-left:4px solid {c};border-radius:6px;
     padding:12px;margin:8px 0;background:var(--bg2)">
  <div style="display:flex;justify-content:space-between;gap:10px;flex-wrap:wrap;align-items:baseline">
    <div style="font-weight:700">{_esc(f.get('trait',''))}</div>
    <div style="color:var(--dim);font-size:.8em">{_esc(f.get('confidence',''))} confidence</div>
  </div>
  <div style="margin:6px 0;line-height:1.5">{_esc(f.get('result',''))}</div>
  <div style="font-size:.9em;color:var(--acc2)"><strong>Action:</strong> {_esc(f.get('action',''))}</div>
  <div style="font-size:.78em;color:var(--dim);margin-top:4px;font-family:var(--mono)">{_esc(f.get('evidence',''))}</div>
  {clinical}
</div>
"""
        domains_html += f'<h3 style="margin-top:18px">{_esc(cat)}</h3>{rows}'

    return f"""
<section class="metalox-section" id="metal-oxidative">
<h2>Metal handling, oxidative defense &amp; neurodegeneration <span class="pro-pill">V9</span></h2>
<p class="anc-intro">
A functional look at copper/iron/zinc handling, red-cell and cellular
antioxidant defenses, and the LRRK2/GBA Parkinson's-risk loci — a complement to
the Detoxification section above and the Wellness oxidative-stress trait.
</p>
<div class="metalox-domains">{domains_html}</div>
<div class="anc-caveat" style="margin-top:14px">
<strong>Mostly research-grade.</strong> Metallothionein, ZIP-transporter and
GST proxy signals are hints, not clinical metal/detox tests. HFE C282Y
homozygosity and G6PD deficiency are the higher-confidence, clinically
actionable exceptions and are flagged as such.
</div>
</section>
"""


# ── V5: premium section renderers ────────────────────────────────────────────

_GROUP_WORDS = {"EUR": "European", "AFR": "African", "AMR": "admixed American", "EAS": "East Asian", "SAS": "South Asian"}


def _hla_performance_html(perf: dict | None, group: str | None) -> str:
    """How well this allele's tag finds it, measured against public truth, beside the call (RC9, ledger E-720 to E-722).

    The label says what the tag is good for; the numbers are the measurement's (data/hla_tag_performance.json), sensitivity as carriers found of carriers, by ancestry. With an ancestry call the figure for that ancestry leads,
    and the others follow; without one every ancestry is listed. A measurement is a count of people, so the count is printed with the percentage."""
    if not perf:
        return ""
    by = perf.get("by_ancestry") or {}

    def found(g: str) -> str:
        r = by.get(g) or {}
        n = (r.get("tp") or 0) + (r.get("fn") or 0)
        return "" if not n else f"{round(100 * r['tp'] / n)}% ({r['tp']} of {n})"

    def sens(g: str) -> str:
        return f"{_GROUP_WORDS.get(g, g)} {found(g)}" if found(g) else ""
    allr = by.get("ALL") or {}
    lead = f"For your ancestry ({_GROUP_WORDS.get(group, group)}) the tag found {found(group)} of carriers. " if group in by and found(group) else ""
    rest = "; ".join(x for x in (sens(g) for g in ("EUR", "AFR", "AMR", "EAS", "SAS")) if x)
    ppv = ""
    if allr.get("tp") or allr.get("fp"):
        ppv = f" Of the people it called positive, {round(100 * allr['tp'] / (allr['tp'] + allr['fp']))}% were carriers ({allr['tp']} of {allr['tp'] + allr['fp']})."
    return (f'<div class="hla-detail"><strong>How well this tag works.</strong> {_esc(perf.get("label", ""))} {_esc(lead)}'
            f'Measured against the {_esc(perf.get("truth", "public HLA types"))}, {perf.get("people_scored") or "several hundred"} people: carriers found, by ancestry: {_esc(rest)}.{_esc(ppv)}</div>')


def build_hla_html(h: dict | None, ancestry: dict | None = None) -> str:
    """The HLA section. `ancestry` is the ancestry result: where it names a population (the principal-component call, not a marker affinity) the tag-performance line leads with that ancestry's measured figures."""
    if not h:
        return ""
    group = None if (ancestry or {}).get("ancestry_call_suppressed") or (ancestry or {}).get("ambiguous") else (ancestry or {}).get("primary_population")
    cards = ""
    for a in h.get("alleles", []):
        status = a["status"]
        if status == "no_tag_available" and a.get("identity_note"):
            # A tag exists but its identity conflicts with the registered alleles, so it was refused: say that,
            # not "no tag available".
            badge = '<span class="hla-status hla-na">Tag refused</span>'
            cards += (f'<div class="hla-card"><div class="hla-head"><span class="hla-allele">{_esc(a["allele"])}</span>'
                      f'{badge}</div><div class="hla-caveat">⚠ {_esc(a["identity_note"])}</div></div>')
            continue
        if status == "no_tag_available":
            badge = '<span class="hla-status hla-na">No tag available</span>'
            cards += (
                f'<div class="hla-card">'
                f'<div class="hla-head"><span class="hla-allele">{_esc(a["allele"])}</span>{badge}</div>'
                # The METHOD, not the assay. GenomeLens infers HLA by
                # tag-SNP imputation from `snps_df` whichever way that
                # frame was produced, so "chip-based" described the input
                # rather than what is actually being done here, and was
                # wrong for a 30x run that still gets tag-SNP imputation.
                f'<div class="hla-detail">No common tag SNP available for '
                f'tag-SNP imputation. '
                f'Clinical HLA typing required for accurate detection.</div>'
                f'</div>'
            )
            continue
        if status == "untested":
            badge = '<span class="hla-status hla-na">Untested (tag SNPs not on chip)</span>'
            # Name the specific tag SNPs that would have been needed, so the gap
            # is concrete rather than an opaque "untested".
            untested = a.get("untested_tags") or []
            untested_html = ""
            if untested:
                chips = "".join(
                    f'<code class="hla-tag hla-tag-missing">{_esc(t.get("rsid", ""))}</code>'
                    for t in untested
                    if isinstance(t, dict) and t.get("rsid")
                )
                if chips:
                    untested_html = (
                        f'<div class="hla-detail">Tag SNP(s) not typed on this '
                        f"chip: {chips}</div>"
                    )
            cards += (
                f'<div class="hla-card">'
                f'<div class="hla-head"><span class="hla-allele">{_esc(a["allele"])}</span>{badge}</div>'
                f"{untested_html}"
                f'</div>'
            )
            continue
        direct = a.get("typing_method") == "direct"
        if status == "negative" and direct:
            badge = '<span class="hla-status hla-neg">Not carried (typed from the reads)</span>'
        elif status == "negative":
            badge = '<span class="hla-status hla-neg">Negative</span>'
        elif status == "homozygous":
            badge = '<span class="hla-status hla-pos">Homozygous</span>'
        else:
            badge = '<span class="hla-status hla-pos">Carrier</span>'

        clinical_html = ""
        if status in ("carrier (heterozygous)", "homozygous"):
            for label, text in a.get("clinical", []):
                clinical_html += (
                    f'<div class="hla-clinical">'
                    f'<div class="hla-clinical-label">{_esc(label)}</div>'
                    # DRUG-HIDE-01: a "Drug —" line goes through the one display policy (core/pgx_display_policy.py); a disease line is unchanged
                    f'<div class="hla-clinical-text">{_esc(hla_clinical_text(a["allele"], label, status, text))}</div>'
                    f'</div>'
                )

        tag_chips = ""
        for t in a.get("called_tags", []):
            tag_chips += (
                f'<code class="hla-tag" title="{_esc(t["ld_quality"])}">'
                f'{_esc(t["rsid"])}={_esc(t.get("genotype","?"))}</code>'
                # the tag's LD quality, printed beside it (HV-58), not only in the tooltip
                + (f' <small class="hla-ld">LD: {_esc(t["ld_quality"])}</small>' if t.get("ld_quality") else "")
            )

        caveat = ""
        if direct:
            caveat = ('<div class="hla-detail">Typed directly from your reads: '
                      f'{_esc(", ".join(a.get("typed_alleles") or []))}. {_esc(a.get("typing_source") or "")}.</div>')
        elif a.get("chip_caveat"):
            caveat = ('<div class="hla-caveat">'
                      '⚠ This allele cannot be reliably ruled in or out from common-SNP tags. '
                      'Direct HLA typing required.</div>')

        cards += f"""
<div class="hla-card">
  <div class="hla-head">
    <span class="hla-allele">{_esc(a["allele"])}</span>
    {badge}
    <span class="hla-conf">conf: {_esc(a.get("confidence","-"))}</span>
  </div>
  <div class="hla-freq">Population frequency — {_esc(a.get("frequency","—"))}</div>
  <div class="hla-tags">{tag_chips}</div>
  {clinical_html}
  {caveat}
  {_hla_performance_html(a.get("performance"), group)}
</div>
"""

    transplant_html = (
        f'<details class="hla-transplant"><summary>Transplant compatibility context</summary>'
        f'<p>{_esc(h.get("transplant_context",""))}</p></details>'
    )

    infection_lines = "".join(
        f'<li><strong>{_esc(it["hla"])}</strong>: {_esc(it["association"])}</li>'
        for it in h.get("infection_context", [])
    )
    infection_html = (
        f'<details class="hla-infection"><summary>HLA & infection response (general context)</summary>'
        f'<ul>{infection_lines}</ul></details>'
    )

    return f"""
<section class="hla-section" id="hla-immune">
<h2>Immune genotype — HLA imputation <span class="pro-pill">V5</span></h2>
<p class="hla-intro">
HLA genes are the most polymorphic in the human genome and govern immune
response — including drug hypersensitivity, autoimmune disease susceptibility,
infection control, and transplant compatibility. This module imputes
clinically actionable HLA alleles from surrounding tag SNPs.
{h.get("n_alleles_called", 0)}/{h.get("n_alleles_tested", 0)} alleles
called; {h.get("n_carrier_alleles", 0)} carrier finding(s).
</p>
<div class="hla-caveat-block">
<strong>Caveats:</strong> Tag-SNP imputation is approximate — confirm any
positive call by direct HLA typing before clinical action (especially for
drug-hypersensitivity decisions). HLA-B*15:02 has no reliable common-SNP tag
outside Asian populations.
</div>
<div class="hla-grid">{cards}</div>
{transplant_html}
{infection_html}
</section>
"""


def _wnote(p: dict) -> str:
    """The heterozygote sentence a two-class wellness trait adds (project 2026-12-03), as its own line."""
    n = p.get("genotype_note")
    return f'\n  <div class="wellness-evidence">{_esc(n)}</div>' if n else ""


def build_wellness_html(w: dict | None) -> str:
    if not w or not w.get("predictions"):
        return ""
    cat_order = ["Nutrition", "Sleep & Circadian", "Fitness & Recovery",
                 "Stress & Mood", "Aging & Longevity"]
    cards_by_cat = w.get("by_category", {})
    sections = ""
    for cat in cat_order:
        if cat not in cards_by_cat:
            continue
        items = ""
        for p in cards_by_cat[cat]:
            conf = p.get("confidence", "low")
            items += f"""
<div class="wellness-card">
  <div class="wellness-trait">{_esc(p.get("trait",""))}</div>
  <div class="wellness-result">{_esc(p.get("result",""))}</div>
  <div class="wellness-action"><strong>Action:</strong> {_esc(p.get("action",""))}</div>{_wnote(p)}
  <div class="wellness-evidence">{_esc(p.get("evidence",""))} · <span class="conf-{conf}">conf: {conf}</span></div>
</div>
"""
        sections += f"""
<details class="wellness-cat" open>
  <summary><span class="wellness-cat-name">{_esc(cat)}</span>
    <span class="wellness-cat-count">{len(cards_by_cat[cat])} predictions</span></summary>
  <div class="wellness-grid">{items}</div>
</details>
"""
    return f"""
<section class="wellness-section" id="wellness">
<h2>Wellness insights <span class="pro-pill">V4</span></h2>
<p class="wellness-intro">
Genotype-driven wellness signals across nutrition, sleep, fitness, stress, and
aging — focused on <strong>actionable lifestyle</strong> implications rather than
disease. {w['n_predictions']} predictions across {len(w['categories'])} categories.
</p>
{sections}
</section>
"""
