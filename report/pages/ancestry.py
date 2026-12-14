# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Report sections for ancestry, deep ancestry, the ancestral story, local ancestry and blood type.

Layer: L3 presentation. Moved verbatim from `report/renderers.py` (restructure Phase 4a).
"""

from __future__ import annotations

from typing import TYPE_CHECKING
from report.components.shared import (
    render_chromosome_painting_svg,
)
from report.components.html import (
    _bar, _confidence_badge, _confidence_words, _esc,
)

if TYPE_CHECKING:
    from ancestry.contracts import AncestryResult


def _build_crosscheck_html(cc: dict | None) -> str:
    """Render the Y-DNA / mtDNA geographic cross-check box."""
    if not cc:
        return ""
    verdict = cc.get("verdict", "uninformative")
    palette = {
        "concordant":    ("#3fb950", "✓", "Lineages agree"),
        "plausible":     ("#d29922", "≈", "Broadly compatible"),
        "discordant":    ("#f85149", "⚠", "Lineage conflict"),
        "uninformative": ("#8b949e", "•", "No strong constraint"),
    }
    color, glyph, label = palette.get(verdict, palette["uninformative"])

    def _line_card(line, which):
        if not line:
            return ""
        dist = line.get("dist", {})
        chips = "".join(
            f'<span style="display:inline-block;padding:1px 7px;margin:2px;border-radius:10px;'
            f'background:var(--bg4);font-size:.8em">{_esc(sp)} {w*100:.0f}%</span>'
            for sp, w in sorted(dist.items(), key=lambda kv: -kv[1]) if w >= 0.05
        )
        conf = line.get("confidence", "")
        return (
            f'<div style="flex:1;min-width:240px;background:var(--bg2);border:1px solid var(--bdr);'
            f'border-radius:8px;padding:12px">'
            f'<div style="font-size:.85em;color:var(--muted);text-transform:uppercase;letter-spacing:.04em">{_esc(which)}</div>'
            f'<div style="font-size:1.35em;font-weight:700;margin:2px 0">{_esc(line.get("haplogroup","?"))}'
            f'<span style="font-size:.55em;color:var(--muted);font-weight:400"> · {_esc(conf)} conf</span></div>'
            f'<div style="color:var(--muted);font-size:.9em;margin-bottom:6px">{_esc(line.get("region",""))}</div>'
            f'<div>{chips}</div>'
            f'</div>'
        )

    cards = _line_card(cc.get("paternal"), "Paternal line · Y-DNA") + \
            _line_card(cc.get("maternal"), "Maternal line · mtDNA")
    explanations = "".join(
        f'<li>{ex}</li>' for ex in cc.get("explanations", [])
    )
    return f"""
<div class="anc-crosscheck" style="border:1.5px solid {color};border-radius:10px;
     padding:16px;margin:18px 0;background:linear-gradient(180deg,var(--bg3),var(--bg2))">
  <div style="display:flex;align-items:center;gap:10px;margin-bottom:4px">
    <span style="font-size:1.5em;color:{color}">{glyph}</span>
    <div>
      <div style="font-weight:700;font-size:1.1em">Deep-Lineage Cross-Check — {_esc(label)}</div>
      <div style="color:var(--muted);font-size:.9em">{_esc(cc.get("summary",""))}</div>
    </div>
  </div>
  <div style="display:flex;gap:12px;flex-wrap:wrap;margin:12px 0">{cards}</div>
  <ul style="margin:6px 0 0 18px;line-height:1.5">{explanations}</ul>
  <div style="color:var(--dim);font-size:.82em;margin-top:10px">
    Your Y-DNA (strict paternal line) and mtDNA (strict maternal line) each trace
    a <em>single</em> ancestor back tens of thousands of years — they aren't the
    same as a whole-genome admixture estimate, but they must be geographically
    <em>compatible</em> with it. When they aren't, the small autosomal panel is
    the suspect, not the haplogroup.
  </div>
</div>
"""


def _consecutive_chapters(chapters: list[dict]) -> list[dict]:
    """The deterministic chapters with their "Chapter N" labels counted one after another (C9, 2026-11-23, a defect the
    project ideas of 2026-10-31 list). The story skips a chapter it has no data for (no Y-DNA call, no mtDNA call), so its
    own numbers ran 1, 3, 5 and read as chapters missing. Only the leading label changes; a title that has none is kept."""
    import re as _re
    return [{**ch, "title": _re.sub(r"^Chapter \d+\b", f"Chapter {n}", str(ch.get("title", "")))}
            for n, ch in enumerate(chapters, 1)]


def build_ancestral_story_html(story: dict | None) -> str:
    """Long-form Ancestral Story — deterministic chapters + optional AI narrative."""
    if not story or not story.get("available"):
        return ""

    ai_html = ""
    if story.get("ai_used") and story.get("ai_text"):
        # Convert markdown paragraphs → HTML paragraphs
        paragraphs = story["ai_text"].split("\n\n")
        body = ""
        for p in paragraphs:
            p = p.strip()
            if not p:
                continue
            if p.startswith("### "):
                body += f'<h3 style="color:#12467a;margin:12px 0 4px">{_esc(p[4:].strip())}</h3>'
            elif p.startswith("## "):
                body += f'<h2 style="color:#12467a;margin:14px 0 6px;border:none">{_esc(p[3:].strip())}</h2>'
            elif p.startswith("**Chapter"):
                body += f'<h3 style="color:#12467a;margin:14px 0 4px">{_esc(p.strip("*"))}</h3>'
            else:
                # Preserve inline bold
                import re as _re
                p_html = _esc(p)
                p_html = _re.sub(r'\*\*(.+?)\*\*', r'<strong>\1</strong>', p_html)
                body += f'<p style="line-height:1.65;margin:8px 0">{p_html}</p>'
        ai_html = f"""
<div style="border-left:4px solid #12467a;padding-left:16px;margin:14px 0;
     background:linear-gradient(180deg,#fbfcfd,#f5f8fb);padding:16px 20px;border-radius:0 8px 8px 0">
  <div style="color:#12467a;font-weight:700;margin-bottom:6px">✨ AI-Enhanced Narrative</div>
  {body}
</div>"""

    # Deterministic chapters
    chapters_html = ""
    for ch in _consecutive_chapters((story.get("template") or {}).get("chapters", [])):
        # Markdown-lite → HTML
        body = _esc(ch["body"])
        import re as _re
        body = _re.sub(r'\*\*(.+?)\*\*', r'<strong>\1</strong>', body)
        body = _re.sub(r'### (.+)', r'<h4 style="color:#12467a;margin:10px 0 4px">\1</h4>', body)
        body = body.replace("\n\n", "</p><p>")
        chapters_html += f"""
<article style="border:1px solid #e3e7ec;border-radius:10px;padding:16px 20px;margin:12px 0;background:#fff">
  <h3 style="color:#12467a;margin:0 0 8px">{_esc(ch['title'])}</h3>
  <div style="line-height:1.65"><p>{body}</p></div>
</article>"""

    return f"""
<section class="ancestral-story-section" id="ancestral-story">
<h2>The ancestral story <span class="pro-pill">V6.11</span></h2>
<p class="anc-intro">
A long-form narrative weaving together your Y-DNA and mtDNA haplogroups, your
autosomal ancestry components (Neanderthal, Yamnaya, EEF, WHG), and the
historical-selection events visible in your immune genome. This is the story
of what your ancestors likely lived through, what they believed, what they ate
and drank, and what pandemics shaped them. Educational and historical — a
plausibility-weighted narrative from anonymous DNA-derived data, not a
documented lineage.
</p>
{ai_html}
{chapters_html}
</section>
"""


def build_blood_type_html(bt: dict | None) -> str:
    """Blood type inference — ABO + RhD + FUT2 secretor status."""
    if not bt or not bt.get("available"):
        return ""
    combined = bt.get("combined") or "—"
    a = bt["abo"]
    d = bt["rhd"]
    s = bt["secretor"]

    # Pick a color by rarity
    rarity = {"O+": "#3fb950", "A+": "#3fb950", "B+": "#d29922", "AB+": "#d29922",
              "O-": "#f85149", "A-": "#f85149", "B-": "#b3261e", "AB-": "#b3261e"}
    hero_color = rarity.get(combined, "#8b949e")

    abo_evidence = "".join(
        f'<tr><td class="rsid-cell"><a href="https://www.ncbi.nlm.nih.gov/snp/{_esc(e["rsid"])}" '
        f'target="_blank" rel="noopener">{_esc(e["rsid"])}</a></td>'
        f'<td class="gt-cell">{_esc(e["gt"])}</td>'
        f'<td>{_esc(e["interpretation"])}</td></tr>'
        for e in a.get("evidence", []))

    hidden_o = ("<div style='margin-top:6px;color:#12467a'><strong>Carries a hidden O allele</strong> "
                "— you can pass either A or O to a child.</div>"
                if a.get("carries_hidden_O") else "")

    secretor_html = ""
    if s.get("available"):
        secretor_html = f"""
<h3 style="margin:18px 0 6px">FUT2 Secretor Status</h3>
<div style="border:1px solid var(--bdr);border-left:4px solid #12467a;background:var(--bg2);
     border-radius:6px;padding:11px 13px">
  <div style="font-weight:700">{_esc(s['secretor_status'])}</div>
  {"".join(f'<div style="color:var(--muted);font-size:.9em;margin-top:3px">{_esc(e["interpretation"])}</div>' for e in s['evidence'])}
</div>"""

    return f"""
<section class="bloodtype-section" id="blood-type">
<h2>Blood type <span class="pro-pill">V6.10</span></h2>
<div style="display:flex;gap:20px;align-items:center;flex-wrap:wrap;margin:12px 0;
     background:linear-gradient(135deg,#f4f8fc,#eef2f7);border:1.5px solid {hero_color};
     border-radius:14px;padding:20px 24px;break-inside:avoid">
  <div style="text-align:center;min-width:120px">
    <div style="font-size:.75em;color:var(--muted);text-transform:uppercase;letter-spacing:.05em">Predicted</div>
    <div style="font-size:3.4em;font-weight:800;color:{hero_color};line-height:1">{_esc(combined)}</div>
  </div>
  <div style="flex:1;min-width:220px">
    <div style="font-size:1.1em"><strong>ABO:</strong> {_esc(a['phenotype'])}
      <span style="color:var(--muted);font-size:.85em"> · genotype {_esc(a['genotype'])} · {_esc(_confidence_words(a['confidence']))}</span></div>
    <div style="font-size:1em;margin-top:2px"><strong>Rh(D):</strong> {_esc(d['status'])}
      <span style="color:var(--muted);font-size:.85em"> · {_esc(_confidence_words(d['confidence']))}</span></div>
    {hidden_o}{_abo_estimate_html(a)}
    <div style="color:var(--muted);font-size:.85em;margin-top:8px">{_esc(bt.get('population_context', ''))}</div>
  </div>
</div>
<h3 style="margin:14px 0 4px">ABO evidence</h3>
<div class="tbl-wrap"><table class="snp-tbl"><thead><tr>
  <th>rsID</th><th>Genotype</th><th>Interpretation</th></tr></thead>
<tbody>{abo_evidence}</tbody></table></div>
<h3 style="margin:14px 0 4px">Rh(D) inference</h3>
<div style="color:var(--muted);font-size:.9em">{_esc(d['method'])}</div>
{secretor_html}
<div class="anc-caveat" style="margin-top:12px">{_esc(bt.get('disclaimer',''))}</div>
</section>
"""


def _archaic_sprime_html(ar: dict | None) -> str:
    """The optional archaic-segment pack's block (`ancestry/archaic_pack.py`): empty when the pack is not installed, so the section is then exactly what it was."""
    if not ar:
        return ""
    head = '<h3 style="margin:18px 0 6px">🧩 Archaic-Segment Markers</h3>'
    credit = f'<div style="font-size:.78em;color:#9aa4b0;margin:6px 0 4px">📖 {_esc(ar.get("attribution") or ar.get("citation", ""))}</div>'     # the CC BY credit, with the method's citation inside it
    if not ar.get("available"):
        return f"""
{head}
<div style="color:#4a5560;line-height:1.55;border:1px solid #dbe3ec;border-radius:10px;padding:12px 16px;background:#fbfcfd">{_esc(ar.get("reason", ""))}</div>
{credit}"""
    rows = ""
    for r in ar.get("regions") or []:
        rows += (f'<tr><td class="gt-cell">chr{r["chrom"]}:{r["start"]:,}-{r["end"]:,}</td><td>{r["n_sites_read"]:,} of {r["n_sites_in_table"]:,}</td>'
                 f'<td>{r["n_sites_carrying"]:,}</td><td>{r["n_archaic_alleles"]:,}</td><td>{r["n_populations_called"]} of {ar.get("n_populations_in_table", 0)}</td></tr>')
    region_html = ""
    rule = ar.get("region_rule") or {}
    if rows:
        region_html = f"""
<details><summary>{len(ar["regions"])} regions where most of the sites read carry an archaic-matching allele</summary>
<div class="tbl-wrap"><table class="snp-tbl"><thead><tr>
  <th>Region (GRCh37)</th><th>Sites read</th><th>Sites carrying</th><th>Alleles</th><th>Called in</th></tr></thead>
<tbody>{rows}</tbody></table></div>
<div style="color:#8a94a3;font-size:.78em;margin-top:4px">A region is the union of the segments called in any of the reference groups, so it can be longer than any one segment. It is listed
  when at least {rule.get("min_sites_read", 0)} of its sites were read and {round(float(rule.get("min_share_carrying", 0)) * 100)}% or more of those carry an archaic-matching allele. Up to {rule.get("shown", 0)} are shown.</div></details>"""
    asked, in_table = ar.get("n_sites_asked", ar["n_sites_in_table"]), ar["n_sites_in_table"]
    sites_line = (f'at {ar["n_sites_read"]:,} of {in_table:,} table sites read' if asked >= in_table
                  else f'read at {ar["n_sites_read"]:,} of the {asked:,} sites asked (an evenly spaced subset of the {in_table:,} in the table)')
    gm = ar.get("genome_match")
    called = ("called without a reference archaic genome, so a call does not say\n      whether Neanderthals, Denisovans or another archaic population contributed it"
              if not (gm or {}).get("available") else            # a table with the match codes: the calls were then compared with two sequenced archaic genomes
              "called without a reference archaic genome; the dataset then compared each called\n      allele with two sequenced archaic genomes, as split below")
    return f"""
{head}
<div style="display:flex;gap:16px;align-items:center;flex-wrap:wrap;margin-bottom:8px;
     background:linear-gradient(135deg,#f4f8fc,#eef2f7);border:1px solid #dbe3ec;
     border-radius:10px;padding:14px 18px">
  <div style="text-align:center;min-width:110px">
    <div style="font-size:.75em;color:#8a94a3;text-transform:uppercase">Archaic-matching alleles</div>
    <div style="font-size:2.3em;font-weight:800;color:#12467a">{ar["n_archaic_alleles"]:,}</div>
    <div style="font-size:.8em;color:#8a94a3">{sites_line}</div>
  </div>
  <div style="flex:1;min-width:220px">
    <div style="color:#4a5560;line-height:1.55">{ar["n_sites_carrying"]:,} of the sites read carry at least one allele that the Sprime method called as putatively archaic-derived
      ({ar["n_sites_homozygous"]:,} carry two).</div>
    <div style="color:#8a94a3;font-size:.78em;margin-top:4px">
      A descriptive tally of a larger set of markers than the curated panel above, {called}. It is population-history information only: it is not an ancestry percentage, ranks no group,
      and says nothing about health or traits. It counts only the sites your file reads ({ar.get("read_from", "genotype file")}), so it is not comparable between files with different coverage.
      GRCh37 coordinates; the table is built from {ar.get("n_populations_in_table", 0)} reference group{"" if ar.get("n_populations_in_table", 0) == 1 else "s"} outside Africa.</div>
  </div>
</div>{_genome_match_html(gm, ar["n_archaic_alleles"])}{region_html}
{credit}"""


def _genome_match_html(gm: dict | None, total: int) -> str:
    """The split of the archaic-matching alleles by which sequenced archaic genome carries the same allele (a table of format 2), or the one line that says why there is none.
    Empty for a result made before the split existed."""
    if not gm:
        return ""
    if not gm.get("available"):
        return f'\n<div style="color:#8a94a3;font-size:.78em;margin:0 0 8px">{_esc(gm.get("reason", ""))}</div>'
    g = gm["groups"]
    rest = {k: g["neither"][k] + g["not_comparable"][k] for k in ("n_archaic_alleles", "n_sites_read")}
    rows = "".join(f'<tr><td>{label}</td><td>{v["n_archaic_alleles"]:,}</td><td>{v["n_sites_read"]:,}</td></tr>'
                   for label, v in (("The Altai Neanderthal genome only", g["neanderthal_only"]), ("The Altai Denisovan genome only", g["denisovan_only"]),
                                    ("Both genomes", g["both"]), ("Neither, or not comparable", rest)))
    return f"""
<div style="margin:0 0 10px">
<div style="font-weight:600;color:#12467a;margin:2px 0 4px">Which sequenced archaic genome carries the same allele</div>
<div class="tbl-wrap"><table class="snp-tbl"><thead><tr>
  <th>The allele matches</th><th>Alleles carried</th><th>Sites read</th></tr></thead>
<tbody>{rows}</tbody></table></div>
<div style="color:#8a94a3;font-size:.78em;margin-top:4px">A match means the sequenced archaic genome carries the same allele at that site (the dataset's NMATCH and DMATCH
  columns: "match" or "mismatch"). "Not comparable" means at least one of the two genomes was filtered at the site for quality ("notcomp") or has no single value there; of the
  {rest["n_archaic_alleles"]:,} alleles in that row, {g["neither"]["n_archaic_alleles"]:,} match neither genome. The counts are over the {gm["n_sites_read"]:,} sites read and add up to
  the {total:,} above. A shared allele is not by itself proof of which archaic population an allele came from.</div>
</div>"""


def build_deep_ancestry_html(da: dict | None) -> str:
    """State-of-the-art deep ancestry — Neanderthal, ancient populations,
    N-S European axis, and haplogroup migration timelines."""
    if not da or not da.get("available"):
        return ""

    # ── Neanderthal panel ────────────────────────────────────────────────
    n = da.get("neanderthal") or {}
    neanderthal_html = ""
    if n.get("available"):
        rows = ""
        for v in n["variants"]:
            col = "#b3261e" if v["n_alleles"] >= 2 else ("#d29922" if v["n_alleles"] == 1 else "#8b949e")
            rows += (
                f'<tr><td class="rsid-cell"><a href="https://www.ncbi.nlm.nih.gov/snp/{_esc(v["rsid"])}" '
                f'target="_blank" rel="noopener">{_esc(v["rsid"])}</a></td>'
                f'<td><strong>{_esc(v["gene"])}</strong><div style="color:#8a94a3;font-size:.82em">{_esc(v["trait"])}</div></td>'
                f'<td class="gt-cell">{_esc(v["genotype"])}</td>'
                f'<td>{_esc(v["neanderthal_allele"])}</td>'
                f'<td style="color:{col};font-weight:700">{v["n_alleles"]}</td></tr>')
        tier_color = {"Below average": "#3fb950", "Average non-African": "#8b949e",
                      "Above average": "#d29922", "High": "#b3261e"}.get(n["tier"], "#8b949e")
        neanderthal_html = f"""
<h3 style="margin:18px 0 6px">🦴 Neanderthal Introgression</h3>
<div style="display:flex;gap:16px;align-items:center;flex-wrap:wrap;margin-bottom:8px;
     background:linear-gradient(135deg,#f4f8fc,#eef2f7);border:1px solid #dbe3ec;
     border-radius:10px;padding:14px 18px">
  <div style="text-align:center;min-width:110px">
    <div style="font-size:.75em;color:#8a94a3;text-transform:uppercase">Affinity</div>
    <div style="font-size:2.3em;font-weight:800;color:{tier_color}">~{n['approx_pct']}%</div>
    <div style="font-size:.8em;color:#8a94a3">{n['n_neanderthal_alleles']}/{n['max_possible']} tagged alleles</div>
  </div>
  <div style="flex:1;min-width:220px">
    <div style="font-weight:700;color:{tier_color}">{_esc(n['tier'])}</div>
    <div style="color:#4a5560;line-height:1.55">{_esc(n['tier_note'])}</div>
    <div style="color:#8a94a3;font-size:.78em;margin-top:4px">
      Non-Africans average ~2% genome-wide Neanderthal ancestry. This is a curated-panel
      <em>affinity</em> — not a genome-wide percentage — comparable across users of this tool.
      This panel tags only a subset of the ~6,000 Neanderthal-introgressed SNPs.</div>
  </div>
</div>
<details><summary>{n['n_typed']} Neanderthal-tagged markers checked</summary>
<div class="tbl-wrap"><table class="snp-tbl"><thead><tr>
  <th>rsID</th><th>Locus / trait</th><th>Genotype</th><th>N-allele</th><th>Dose</th></tr></thead>
<tbody>{rows}</tbody></table></div></details>
<div style="font-size:.78em;color:#9aa4b0;margin:6px 0 4px">📖 {_esc(n['citation'])}</div>"""

    neanderthal_html += _archaic_sprime_html(da.get("archaic_sprime"))     # "" without the optional pack, so the section is unchanged

    # ── Ancient populations ─────────────────────────────────────────────
    ap = da.get("ancient_populations") or {}
    ancient_html = ""
    if ap.get("available"):
        cards = ""
        top_short = ap.get("top")
        for p in ap["populations"]:
            highlight = p["short"] == top_short
            border = "#12467a" if highlight else "#dbe3ec"
            cards += f"""
<div style="border:1.5px solid {border};border-radius:10px;padding:12px 14px;background:#fff;break-inside:avoid">
  <div style="display:flex;justify-content:space-between;gap:8px;align-items:baseline;flex-wrap:wrap">
    <span style="font-weight:700;color:#12467a">{_esc(p['name'])}</span>
    <span style="font-size:.85em;color:#8a94a3">{p['n_carried']}/{p['n_max']} alleles</span>
  </div>
  <div style="font-size:1.9em;font-weight:800;color:#12467a;margin:3px 0">{p['affinity']*100:.0f}%</div>
  {_bar(p['affinity'], 1.0, '#12467a')}
  <div style="font-size:.86em;color:#4a5560;line-height:1.5;margin-top:6px">{_esc(p['narrative'])}</div>
</div>"""
        ancient_html = f"""
<h3 style="margin:18px 0 6px">🏹 Ancient-Population Affinity</h3>
<p style="color:#556;margin:4px 0 8px">Your affinity to three major ancient European
gene pools, scored on the trait alleles ancient-DNA studies have traced to each:</p>
<div style="display:grid;grid-template-columns:repeat(auto-fill,minmax(280px,1fr));gap:10px">{cards}</div>
<div style="font-size:.78em;color:#9aa4b0;margin-top:4px">📖 {_esc(ap['citation'])}</div>"""

    # ── N-S European axis ───────────────────────────────────────────────
    ea = da.get("european_axis") or {}
    axis_html = ""
    if ea.get("available"):
        idx = ea["index"] * 100
        # Position a marker on a horizontal S↔N axis
        marker = f"""
<div style="position:relative;height:56px;margin:8px 0 12px">
  <div style="position:absolute;top:14px;left:0;right:0;height:8px;border-radius:4px;
       background:linear-gradient(90deg,#e76f51,#e9c46a,#2a9d8f)"></div>
  <div style="position:absolute;left:{idx:.1f}%;top:6px;transform:translateX(-50%);
       width:20px;height:20px;border-radius:50%;background:#12467a;border:3px solid #fff;
       box-shadow:0 0 0 1px rgba(0,0,0,.15)"></div>
  <div style="position:absolute;left:0;top:32px;font-size:.75em;color:#8a94a3">Southern</div>
  <div style="position:absolute;right:0;top:32px;font-size:.75em;color:#8a94a3">Northern</div>
</div>"""
        axis_html = f"""
<h3 style="margin:18px 0 6px">🧭 Sub-Continental European Axis</h3>
<div style="border:1px solid #dbe3ec;border-radius:10px;padding:14px 16px;background:#fbfcfd">
  <div style="font-weight:700;color:#12467a">{_esc(ea['lean'])}
    <span style="font-weight:400;color:#8a94a3;font-size:.82em"> · index {ea['index']}</span></div>
  {marker}
  <div style="color:#4a5560;line-height:1.5;margin-top:4px">{_esc(ea['note'])}</div>
  <div style="font-size:.8em;color:#8a94a3;margin-top:8px">
    Uses LCT (lactase persistence — Yamnaya-derived, Northern-enriched), HERC2 (blue eyes),
    TYR and MC1R. A soft axis; most modern individuals are admixed across it.</div>
</div>"""

    # ── Haplogroup migration timeline ───────────────────────────────────
    tl = da.get("haplogroup_timeline") or {}
    tl_html = ""

    def _tl_card(entry, kind):
        if not entry:
            return ""
        story = entry.get("story") or ""
        return f"""
<div style="border-left:4px solid #12467a;background:#fbfcfd;padding:10px 14px;border-radius:0 8px 8px 0;margin:6px 0">
  <div style="font-weight:700;color:#12467a">{_esc(kind)} {_esc(entry['haplogroup'])}
    <span style="font-weight:400;color:#8a94a3;font-size:.85em">
      · TMRCA ~{entry['tmrca_kya']:g} kya · {_esc(entry['origin'])}</span></div>
  {f'<div style="color:#4a5560;line-height:1.55;margin-top:4px">{_esc(story)}</div>' if story else ''}
</div>"""

    if tl.get("y") or tl.get("mt"):
        tl_html = f"""
<h3 style="margin:18px 0 6px">🗺️ Haplogroup Migration Timeline</h3>
{_tl_card(tl.get('y'), 'Y-DNA (paternal)')}
{_tl_card(tl.get('mt'), 'mtDNA (maternal)')}
<div style="font-size:.78em;color:#9aa4b0;margin-top:2px">
  TMRCAs = time to most recent common ancestor, from ISOGG / YFull.
</div>"""

    return f"""
<section class="deep-ancestry-section" id="deep-ancestry" style="margin:8px 0">
<h2 style="font-size:1.35em;border-bottom:2px solid #e3e8ee;padding-bottom:4px;color:#12467a">
  Deep Ancestry <span style="font-size:.6em;color:#8a94a3;font-weight:400">
  · archaic + ancient-population + migration</span></h2>
<p style="color:#667;margin:6px 0 10px">Beyond the continental estimate: your Neanderthal
introgression, affinity to the three major ancient European gene pools (Yamnaya-Steppe,
Anatolian Neolithic, Western Hunter-Gatherer), a Northern-vs-Southern European axis, and
the migration timeline of your Y-DNA and mtDNA haplogroups.</p>
{neanderthal_html}
{ancient_html}
{axis_html}
{tl_html}
</section>
"""


def build_ancestry_html(anc: AncestryResult | None) -> str:
    if not anc or not anc.get("available"):
        return ""
    proportions = anc.get("proportions", {})
    sorted_props = anc.get("sorted_proportions", sorted(proportions.items(), key=lambda x: -x[1]))
    bars = ""
    for sp, p in sorted_props:
        pct = p * 100
        long_name = {"EUR": "European", "AFR": "African", "EAS": "East Asian",
                     "SAS": "South Asian", "AMR": "Admixed American"}.get(sp, sp)
        bars += f"""
<div class="anc-row">
  <div class="anc-pop">{_esc(sp)} — {_esc(long_name)}</div>
  <div class="anc-bar-wrap">
    <div class="anc-bar anc-bar-{sp.lower()}" style="width:{pct:.1f}%"></div>
  </div>
  <div class="anc-pct">{pct:.1f}%</div>
</div>
"""
    plot_html = ""
    if anc.get("plot_png_b64"):
        plot_html = (
            f'<div class="anc-plot">'
            f'<img alt="Ancestry PCA scatter plot" '
            f'src="data:image/png;base64,{anc["plot_png_b64"]}" />'
            f'</div>'
        )
    primary = anc.get("primary_population")
    primary_long = {"EUR": "European", "AFR": "African", "EAS": "East Asian",
                    "SAS": "South Asian", "AMR": "Admixed American"}.get(primary, primary)
    n_indep = anc.get("n_aims_independent", anc.get("n_aims_used", 0))
    n_exp = anc.get("n_aims_expected", "—")
    conf_badge = _confidence_badge(anc.get("confidence"), anc.get("confidence_note"))

    # DEMOTED heuristic mode: show a prominent banner and skip the "best match"
    # ancestry claim entirely. A selection-confounded ~10-marker panel cannot call
    # ancestry (it mis-classified a European sample as East Asian); the markers are
    # presented as individual pigmentation/trait signals instead.
    suppressed_banner = ""
    if anc.get("ancestry_call_suppressed"):
        suppressed_banner = (
            '<div class="anc-ambiguous"><strong>No ancestry call.</strong> '
            + _esc(anc.get("suppression_reason", "")) +
            ' The markers below are individual pigmentation and trait variants, '
            'shown for interest — not a population assignment.</div>'
        )

    ambiguous_banner = ""
    if anc.get("ambiguous") and not anc.get("ancestry_call_suppressed"):
        runner = anc.get("runner_up_population")
        runner_long = {"EUR": "European", "AFR": "African", "EAS": "East Asian",
                       "SAS": "South Asian", "AMR": "Admixed American"}.get(runner, runner)
        ambiguous_banner = (
            f'<div class="anc-ambiguous">⚠️ <strong>Ambiguous call.</strong> '
            f'{_esc(primary_long)} and {_esc(runner_long)} fit your markers almost '
            'equally well; this small panel cannot reliably tell them apart. Treat '
            'the result as "best guess," not a determination.</div>'
        )

    # Evidence margin + the actual markers behind the call. The module labels
    # evidence_margin_nats "the honest measure of confidence"; used_aims are the
    # AIMs typed (some flagged LD-redundant and not double-counted). All computed
    # by ancestry_pca — previously only leaked textually in the ambiguous branch.
    margin = anc.get("evidence_margin_nats")
    margin_html = ""
    if margin is not None:
        _long = {"EUR": "European", "AFR": "African", "EAS": "East Asian",
                 "SAS": "South Asian", "AMR": "Admixed American"}
        _props = anc.get("sorted_proportions") or []
        _best = (_props[0][0] if _props and isinstance(_props[0], list | tuple)
                 else anc.get("best_population"))
        _runner = anc.get("runner_up_population") or (
            _props[1][0] if len(_props) > 1 and isinstance(_props[1], list | tuple)
            else None)
        _between = ""
        if _best and _runner:
            _between = (f" &mdash; between <strong>"
                        f"{_esc(_long.get(_best, str(_best)))}</strong> and "
                        f"<strong>{_esc(_long.get(_runner, str(_runner)))}</strong>")
        margin_html = (
            f'<div class="anc-margin"><em>Evidence margin:</em> {margin} nats'
            f'{_between} &mdash; '
            f"the log-likelihood gap between the best and runner-up population "
            f"(larger = more confident; &lt;2.3 nats ≈ within 10×, treated as "
            f"ambiguous).</div>"
        )
    aims = anc.get("used_aims") or []
    aims_html = ""
    if aims:
        def _aim_role(a: dict) -> str:
            if a.get("palindromic"):
                return "palindrome — shown only, cannot be strand-oriented"
            if not a.get("counted", True):
                return "LD-redundant (not double-counted)"
            if a.get("selection"):
                return "counted (selection-influenced marker)"
            return "counted"
        arows = "".join(
            f'<tr class="{"" if a.get("counted", True) else "anc-aim-redundant"}">'
            f'<td class="rsid-cell">'
            f'<a href="https://www.ncbi.nlm.nih.gov/snp/{_esc(a.get("rsid",""))}" '
            f'target="_blank" rel="noopener">{_esc(a.get("rsid",""))}</a></td>'
            f'<td><strong>{_esc(a.get("gene",""))}</strong></td>'
            f'<td class="gt-cell">{_esc(a.get("genotype",""))}</td>'
            f'<td>{_esc(a.get("effect_allele",""))}</td>'
            f'<td>{a.get("dosage","")}</td>'
            f'<td>{_esc(_aim_role(a))}</td>'
            f"</tr>"
            for a in aims
        )
        aims_html = (
            f'<details class="anc-aims"><summary>Ancestry-informative markers '
            f"used ({len(aims)})</summary>"
            f'<div class="tbl-wrap"><table class="snp-tbl"><thead><tr>'
            f"<th>rsID</th><th>Gene</th><th>Genotype</th><th>Effect allele</th>"
            f"<th>Copies</th><th>Role</th></tr></thead><tbody>{arows}</tbody>"
            f"</table></div></details>"
        )

    # A lineage is compared with a call, so it is printed beside a real one only: with the call suppressed there is nothing to be concordant or discordant with.
    crosscheck_html = "" if anc.get("ancestry_call_suppressed") else _build_crosscheck_html(anc.get("haplogroup_crosscheck"))
    n_palin = anc.get("n_aims_palindromic", 0)
    palin_note = ""
    if n_palin:
        palin_note = (
            f'<div class="anc-margin"><em>Strand safety:</em> {n_palin} '
            f"palindromic marker(s) (A/T or C/G, e.g. SLC45A2) were displayed but "
            f"excluded from scoring — their strand can't be recovered from "
            f"genotype alone, and mis-orienting one was a known cause of spurious "
            f"non-European calls. Remaining markers are read strand-aware.</div>"
        )

    return f"""
<section class="anc-section" id="ancestry">
<h2>Ancestry estimation <span class="pro-pill">V3</span></h2>
<p class="anc-intro">
{_esc(anc.get('method', 'Genotype-based ancestry estimate'))}.
Based on <strong>{n_indep}</strong> independent ancestry-informative markers
(of {n_exp} on this panel).
</p>
{suppressed_banner}
{conf_badge}
{margin_html}
{palin_note}
{crosscheck_html}
{ambiguous_banner}
<div class="anc-caveat">
<strong>Informational use only — this is not a genealogical or clinical
ancestry test.</strong> It is a rough estimate next to commercial products
(which use tens of thousands of markers). The bars below are <em>relative
affinities</em> — the probability that your genotype best matches each
<em>single</em> 1000 Genomes population — <strong>not admixture
proportions</strong>; they should not be read as "% of your DNA." It is most
meaningful for recent single-continent ancestry. Note that "Admixed American
(AMR)" is itself a recently-admixed reference group, so it can appear as a
spurious match for intermediate genotypes.
</div>
{plot_html}
<div class="anc-bars-label">Relative affinity to each reference population (not admixture %):</div>
<div class="anc-bars">{bars}</div>
{aims_html}
</section>
"""


def build_local_ancestry_html(la: dict | None) -> str:
    if not la or not la.get("available"):
        return ""
    svg = ""
    if render_chromosome_painting_svg:
        svg = render_chromosome_painting_svg(la)
    by_call = la.get("by_call", {})
    by_call_html = ""
    total = sum(by_call.values()) or 1
    for sp, n in sorted(by_call.items(), key=lambda x: -x[1]):
        by_call_html += (
            f'<div class="la-call"><span class="la-sp la-sp-{sp.lower()}">{_esc(sp)}</span> '
            f'{n} windows ({100*n/total:.0f}%)</div>'
        )
    deviant_html = ""
    if la.get("deviant_segments"):
        items = ""
        for w in la["deviant_segments"][:10]:
            genes = ""
            if w.get("genes"):
                genes = " — " + ", ".join(_esc(g) for g in w["genes"])
            # Per-window quantitative evidence: the confidence gap and the
            # per-superpopulation log-likelihoods that produced the call.
            ll = w.get("log_liks") or {}
            ll_txt = ""
            if ll:
                ranked = sorted(ll.items(), key=lambda kv: -kv[1])
                ll_txt = " · ".join(f"{_esc(sp)} {v:.1f}" for sp, v in ranked)
            gap_txt = f", gap {w['gap']:.1f}" if w.get("gap") is not None else ""
            aims_txt = f", {w['n_aims']} AIMs" if w.get("n_aims") is not None else ""
            evidence = (
                f'<div class="la-ll">log-lik: {ll_txt}{gap_txt}{aims_txt}</div>'
                if ll_txt
                else ""
            )
            items += (
                f'<li>chr{_esc(w["chrom"])} {w["start_mb"]:.0f}-{w["end_mb"]:.0f} Mb: '
                f'<span class="la-sp la-sp-{w["call"].lower()}">{_esc(w["call"])}</span> '
                f'({w.get("confidence","?")}){genes}{evidence}</li>'
            )
        deviant_html = (
            f'<details class="la-deviant"><summary>Ancestry-discordant segments ({la["n_deviant"]})</summary>'
            f'<ul>{items}</ul></details>'
        )
    return f"""
<section class="la-section" id="local-ancestry">
<h2>Local ancestry — chromosome painting <span class="pro-pill">V5</span></h2>
<p class="la-intro">
Per-window estimation of which ancestral superpopulation each chromosomal
segment most likely came from. {la['n_windows_called']}/{la['n_windows_total']}
windows could be confidently called given the AIM panel available.
</p>
<div class="la-caveat-block">{_esc(la.get("limitations",""))}</div>
<div class="la-summary">{by_call_html}</div>
{_painting_html(svg, la)}
{deviant_html}
</section>
"""


def _painting_html(svg: str, la: dict) -> str:
    """The chromosome painting; folded under a line that says so when under a tenth of the windows could be called (C9,
    2026-11-23, the project's ideas of 2026-10-31: an empty painting was ten screens of gray bars). Decided in Lane C on the
    project delegation: below a tenth the picture shows almost nothing but unassigned windows. Nothing is dropped."""
    if not svg:
        return ""
    paint = f'<div class="la-paint">{svg}</div>'
    called, total = int(la.get("n_windows_called") or 0), int(la.get("n_windows_total") or 0)
    if not total or called * 10 >= total:
        return paint
    return (f'<details class="la-fold"><summary>The chromosome painting: {called} of {total} windows could be called on '
            f'this genome ({100 * called / total:.1f}%), so it is almost entirely unassigned (gray)</summary>'
            f'{paint}</details>')


def _abo_estimate_html(a: dict) -> str:
    """The Estimated ABO reading, labeled, when the file held no record at the O-allele site (wellness/blood_type.py `_o_estimate`); "" otherwise."""
    e = (a or {}).get("estimate")
    if not e:
        return ""
    from report.components.provenance_label import label_html
    return (f'<div style="font-size:.95em;margin-top:4px">{label_html(e["label"], e["basis"])} <strong>{_esc(e["phenotype"])}</strong> '
            f'<span style="color:var(--muted);font-size:.85em">(genotype {_esc(e["genotype"])}, {_esc(e["flag"])})</span></div>')

