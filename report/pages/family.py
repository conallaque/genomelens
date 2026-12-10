# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Report sections for family planning, reproductive risk and the separate (non-personal) value arms.

Layer: L3 presentation. Moved verbatim from `report/renderers.py` (restructure Phase 4a).
"""

from __future__ import annotations

from report.components.html import (
    _esc,
)


# ── Professional-grade section renderers ──────────────────────────────────────

def _ancestry_basis(r, key: str = "ancestry_used") -> str:
    """What ancestry the reproductive arm used, and on whose authority.

    The previous form was `r.get("ancestry_used", "European")`. When nothing
    declared an ancestry, that literal printed as though the person had — on a
    figure the same paragraph says varies more than tenfold across
    populations. A default is disclosed as a default or the sentence is false.
    """
    declared = r.get(key)
    if isinstance(declared, str) and declared.strip():
        prov = str(r.get("ancestry_provenance") or "").lower()
        if prov and prov != "observed":
            return (f"{declared.strip()} — model default, not a declared "
                    f"ancestry for this person")
        return declared.strip()
    return ("not established — no ancestry was declared, so this arm rests on "
            "a modeling default rather than on this person")


def _fp_cost_line(it: dict, rows: list) -> str:
    """The family-planning card's cost, read from the payload row costed for the same finding (project, 2026-10-21)."""
    from report import econ_anchor as _ea
    from report.economic_opportunity import _m, at_most_html
    row = next((r for r in rows if (r.get("gene"), r.get("variant"), r.get("status"))
                == (it.get("gene"), it.get("variant"), it.get("status"))), None)
    if row is None:
        return ""
    exp = (("no expected cost is stated: no penetrance is registered" if row.get("expected_withheld") else
            "no cost of the child's condition is registered") if row.get("expected_cost_per_pregnancy") is None
           else f'expected cost of the child\'s condition {_m(row["expected_cost_per_pregnancy"])} per pregnancy'
           + (f' (up to {_m(row["expected_cost_per_pregnancy_high"])})' if row.get("expected_cost_per_pregnancy_high") is not None else ""))
    if row.get("cost_rung") == "converted_foreign_cost" and row.get("expected_cost_per_pregnancy") is not None:
        # A FIGURE FROM ANOTHER COUNTRY'S MODEL carries its flag and its citation beside it (project, 2026-11-28: "flag it, and in small ... cite the paper")
        exp += f' ({row.get("child_cost_meaning")})'
    return (f'<div{_ea.ILLUSTRATIVE} style="font-size:.85em;color:#5b4a0a;margin-top:4px"><strong>HYPOTHETICAL: cost of this '
            f'risk</strong> &mdash; {_esc(exp)}; '
            + (at_most_html(row) + "; " if row.get("expected_withheld") else "")
            + ("no partner test is priced: there is no risk for it to resolve" if row.get("no_risk_to_resolve")
               else f'{_esc(row.get("test_what"))} {_m(row["test_cost"])}') + '. '
            f'{_esc(row.get("label"))}; not in any total; the inputs are in the Reproductive Genetics Simulator.</div>')


def build_family_planning_html(fp: dict | None, risk_costs: dict | None = None) -> str:
    # The assay this run actually used, carried on the result by
    # `risk/family_planning.py`. Defaults to neutral wording.
    _fp_assay = (fp or {}).get("assay_noun") or "input data"
    """In-report reproductive-genetics section — carrier compound risk with a
    random partner, dominant transmission (kept separate from penetrance),
    sex-gated mtDNA, and hereditary-cancer partner-screening guidance."""
    if not fp or not fp.get("available"):
        return ""

    def _pct(x):
        if x is None:
            return "—"
        if x >= 0.1:
            return f"{x*100:.0f}%"
        if x >= 0.01:
            return f"{x*100:.1f}%"
        return f"{x*100:.2f}%"

    _cost_rows = list((risk_costs or {}).get("rows") or ())
    # ── Recessive compound-risk cards ────
    rec_html = ""
    for it in fp.get("recessive_items", []):
        cr = it.get("child_two_copy_risk")
        clin = it.get("child_clinical_risk")
        risk_line = ""
        if cr is not None:
            clin_txt = (f" → ~{_pct(clin[0])}–{_pct(clin[1])} after penetrance"
                        if clin else "")
            risk_line = (
                f'<div style="margin:6px 0;padding:8px 12px;background:#eef4fb;'
                f'border-radius:6px;font-size:.92em">'
                f'<strong>Child two-copy risk with a random {_esc(it["ancestry"])} '
                f'partner:</strong> ~{_pct(cr)}{clin_txt}'
                f'<div style="color:#8a94a3;font-size:.85em;margin-top:2px">'
                f'= partner carrier freq ({_pct(it.get("partner_carrier_freq"))}) '
                f'× {"25% (you carrier)" if it["status"]=="carrier" else "50% (you affected)"}</div>'
                f'</div>')
        badge = "semi-dominant" if it.get("semidominant") else "recessive"
        rec_html += f"""
<div style="border:1px solid #e3e7ec;border-left:4px solid #2a9d8f;border-radius:8px;
     padding:12px 14px;margin:8px 0;background:#fff;break-inside:avoid">
  <div style="display:flex;justify-content:space-between;gap:8px;flex-wrap:wrap;align-items:baseline">
    <span style="font-weight:700">{_esc(it['disease'])}
      <span style="font-weight:400;color:#8a94a3;font-size:.85em"> · {_esc(it['gene'])} {_esc(it['variant'])}</span></span>
    <span style="font-size:.78em;color:#1d7268;font-weight:600">{badge} · you: {_esc(it['status'])}</span>
  </div>
  {risk_line}
  <div style="color:#4a5560;line-height:1.55;font-size:.9em;margin-top:4px">{_esc(it['note'])}</div>
  <div style="font-size:.85em;color:#2b5f8e;margin-top:4px"><strong>Partner testing:</strong> {_esc(it.get('partner_test') or '—')}</div>
  {_fp_cost_line(it, _cost_rows)}
</div>"""

    # ── Dominant transmission cards (transmission ≠ disease) ────
    dom_html = ""
    for it in fp.get("dominant_items", []):
        dom_html += f"""
<div style="border:1px solid #e3e7ec;border-left:4px solid #d29922;border-radius:8px;
     padding:12px 14px;margin:8px 0;background:#fff;break-inside:avoid">
  <div style="display:flex;justify-content:space-between;gap:8px;flex-wrap:wrap;align-items:baseline">
    <span style="font-weight:700">{_esc(it['disease'])}
      <span style="font-weight:400;color:#8a94a3;font-size:.85em"> · {_esc(it['gene'])} {_esc(it['variant'])}</span></span>
    <span style="font-size:.78em;color:#835800;font-weight:600">dominant · you: {_esc(it['status'])}</span>
  </div>
  <div style="display:flex;gap:16px;margin:6px 0;flex-wrap:wrap">
    <div style="padding:6px 12px;background:#fff6e5;border-radius:6px">
      <div style="font-size:.72em;color:#8a6d3b;text-transform:uppercase">Transmission</div>
      <div style="font-weight:700;color:#8a6d3b">50% per child</div></div>
    <div style="padding:6px 12px;background:#eef2f7;border-radius:6px">
      <div style="font-size:.72em;color:#5b6673;text-transform:uppercase">Penetrance</div>
      <div style="font-weight:700;color:#5b6673">{_esc(it['penetrance_text'])}</div></div>
  </div>
  <div style="color:#8a94a3;font-size:.85em;font-style:italic">Inheriting the variant is not the same as developing the condition — most low-penetrance carriers never do.</div>
  <div style="color:#4a5560;line-height:1.55;font-size:.9em;margin-top:4px">{_esc(it['note'])}</div>
  {_fp_cost_line(it, _cost_rows)}
</div>"""

    # ── mtDNA (sex-gated) ────
    mt = fp.get("mtdna") or {}
    if mt.get("pathogenic_variants"):
        mt_vars = "".join(
            f'<li>{_esc(v["label"])} ({_esc(v["rsid"])}, {_esc(v["genotype"])}) — {_esc(v["disease"])}</li>'
            for v in mt["pathogenic_variants"])
        mt_vars = f'<ul style="margin:6px 0 0 18px">{mt_vars}</ul>'
    else:
        mt_vars = ('<div style="color:#8a94a3;font-size:.88em;margin-top:4px">'
                   'No pathogenic mtDNA variants detected among those '
                   'GenomeLens screens.</div>')
    mt_html = f"""
<div style="border:1px solid #e3e7ec;border-left:4px solid #7c5cbf;border-radius:8px;
     padding:12px 14px;margin:8px 0;background:#fff">
  <div style="font-weight:700">Mitochondrial (maternal-line) transmission
    {f'· haplogroup {_esc(mt.get("haplogroup"))}' if mt.get("haplogroup") else ''}
    {f'<span style="font-weight:400;color:#8a94a3;font-size:.82em"> ({_esc(mt["haplogroup_note"])})</span>' if mt.get("haplogroup_note") else ''}</div>
  <div style="color:#33404d;line-height:1.55;margin:6px 0">{_esc(mt['transmission_note'])}</div>
  {mt_vars}
  <div style="color:#8a94a3;font-size:.82em;margin-top:6px">{_esc(mt['screening_note'])}</div>
</div>"""

    # ── Hereditary cancer partner-screening ────
    hc_rows = ""
    for c in fp.get("hereditary_cancer", []):
        rel_color = {"HIGH": "#b3261e", "low": "#8a94a3"}.get(c["partner_relevance"], "#8a94a3")
        hc_rows += f"""
<tr>
  <td><strong>{_esc(c['syndrome'])}</strong><div style="color:#8a94a3;font-size:.85em">{_esc(c['genes'])}</div></td>
  <td style="white-space:nowrap">{_esc(c['inheritance'])}</td>
  <td style="color:{rel_color};font-weight:700;white-space:nowrap">{_esc(c['partner_relevance'])}</td>
  <td style="font-size:.9em">{_esc(c['note'])}</td>
</tr>"""
    hc_html = f"""
<h3 style="margin:18px 0 6px">Hereditary-cancer syndromes &amp; partner screening</h3>
<p style="color:#5b6673;font-size:.9em">Most hereditary-cancer syndromes are
<em>dominant</em> — a carrier parent transmits to each child with 50% probability
regardless of partner, so partner screening isn't the lever (cascade testing of
relatives + enhanced screening is). The exception is <strong>recessive</strong>
MUTYH, where partner screening genuinely matters.</p>
<div class="tbl-wrap"><table class="snp-tbl"><thead><tr>
  <th>Syndrome / genes</th><th>Inheritance</th><th>Partner screening</th><th>Notes</th>
</tr></thead><tbody>{hc_rows}</tbody></table></div>"""

    return f"""
<section class="family-planning-section" id="family-planning">
<h2>Family planning <span class="pro-pill">V6.15</span></h2>
<p class="anc-intro">
Your genome read as a reproductive-planning document. Risk figures assume an
unrelated <strong>{_esc(_ancestry_basis(fp, key="ancestry_assumption"))}</strong>
partner (Hardy-Weinberg) unless noted. Two disciplines throughout: (1)
<em>transmission probability is not disease probability</em> — kept as separate
numbers; (2) <em>mtDNA transmission is sex-gated</em> — only mothers pass it on.
</p>
<div style="background:linear-gradient(135deg,#f4f8fc,#eef2f7);border:1px solid #dbe3ec;
     border-radius:10px;padding:14px 18px;margin:10px 0;line-height:1.6">{_esc(fp.get('summary',''))}</div>
{f'<h3 style="margin:16px 0 6px">Recessive / semi-dominant — child risk depends on partner</h3>{rec_html}' if rec_html else ''}
{f'<h3 style="margin:16px 0 6px">Dominant susceptibility — 50% transmission (≠ disease)</h3>{dom_html}' if dom_html else ''}
<h3 style="margin:16px 0 6px">Mitochondrial line</h3>
{mt_html}
{hc_html}
<div class="anc-caveat" style="margin-top:14px">
This {_fp_assay} is far from a complete carrier screen. Before or during early
pregnancy, a board-certified genetic counselor + a clinical carrier-screening
panel (250+ recessive conditions via sequencing) is the standard of care.
Directory: findageneticcounselor.com.
</div>
</section>
"""


def _repro_headline(r: dict) -> str:
    """The reproductive headline, read from the upstream display object ONLY.

    The renderer does not decide which reproductive value is authoritative and
    does not derive a range from legacy fields. If `display` is absent the
    section says so rather than reaching for `total_nmb` -- silently falling
    back to a superseded point estimate is how a bare $58,097 reached a
    rendered PDF once already.
    """
    d = r.get("display") or {}
    if d.get("mode") == "scenario_range":
        return (f'${float(d["low"]):,.0f}&ndash;${float(d["high"]):,.0f}')
    if d.get("mode") == "not_assessable":
        return '<span class="arm-caveat">Not assessable</span>'
    return '<span class="arm-caveat">not yet componentized</span>'


def _repro_gene_cell(r: dict, f: dict) -> str:
    """Per-gene value, read from `display.by_gene`.

    This column once printed the legacy per-finding NMB under a "Net benefit"
    heading, so a bare $58,097 appeared one row below a headline that already
    said a range. Fixing the headline alone left the contradiction lower down,
    which is why the rendered artifact is checked and not the template.
    """
    by = ((r.get("display") or {}).get("by_gene") or {})
    g = by.get(str(f.get("gene", "")))
    if g:
        return f'${float(g["low"]):,.0f}&ndash;${float(g["high"]):,.0f}'
    if f.get("pathway") == "monitor" and f.get("nmb") is not None:
        # a condition that is monitored, not averted (hemochromatosis): the expected net benefit per pregnancy, partner's carrier status unknown
        v = float(f["nmb"])
        return f'{"-" if v < 0 else ""}${abs(v):,.0f} per pregnancy'
    return '<span class="arm-caveat">not yet componentized</span>'


def _repro_basis_prose(r: dict) -> str:
    """The caveats, driven by the display object rather than hardcoded.

    If upstream ever justifies a reference case, this text changes with it
    instead of contradicting it.
    """
    d = r.get("display") or {}
    if d.get("mode") == "not_assessable":
        names = ", ".join(_esc(g) for g in (d.get("blocked_genes") or []))
        return (f'<span class="arm-noref">No reproductive value is assessable '
                f'for {names}.</span> The finding is real and is reported '
                f'clinically, but its reproductive interpretation depends on a '
                f'modifier haplotype and its cis phase, and neither is '
                f'resolved in this dataset. Assigning a value would require a '
                f'generic penetrance the evidence does not support. Dedicated '
                f'haplotyping or reflex testing would be needed to price it.')
    if d.get("mode") != "scenario_range":
        return ("This gene is not yet componentized, so no scenario range is "
                "available and no value is shown.")
    bits = []
    if d.get("reference_case_status") == "not_defensible":
        bits.append('<span class="arm-noref">No single reference case is '
                    'currently defensible.</span> A range is shown rather '
                    'than a point estimate.')
    if d.get("upper_basis") == "current-treatment/list-price":
        bits.append(f'The upper scenario reflects '
                    f'{_esc(str(d["upper_basis"]))} assumptions; the lower '
                    f'rests only on published cost-of-illness data. '
                    f'Treatment-era therapy cost drives most of the spread.')
    elif d.get("upper_basis"):
        # no record in the range holds a list price (HBB, PAH and SERPINA1, say): the spread is not a therapy price
        # (2026-11-23; the basis is read from the records, lane B's B3)
        bits.append('The upper scenario counts every known published cost and '
                    'the assumption-tier QALY term; the lower rests only on '
                    'published cost-of-illness data. No list price is in this '
                    'range.')
    for gene, (p_lo, p_hi) in sorted((d.get("penetrance_ranges") or {}).items()):
        bits.append(f'{_esc(str(gene))}: the range also spans its registered '
                    f'penetrance, {float(p_lo):.2f} to {float(p_hi):.2f}, which '
                    f'drives most of its spread.')
    if d.get("acting_cost_note"):
        bits.append(_esc(str(d["acting_cost_note"])))
    if d.get("qaly_evidence_tier") == "exploratory":
        bits.append('Health-value components include assumptions that are '
                    '<strong>not Tier 1 evidence</strong> &mdash; the utility '
                    'decrement carries no citation and is exploratory, not '
                    'authoritative.')
    return " ".join(bits)


def build_separate_arms_html(reproductive_econ: dict | None = None,
                             substitution_econ: dict | None = None) -> str:
    """Two valuations reported BESIDE the cost-utility case, never inside it.

    Both were computed and logged for a while before they were rendered, which
    made them effectively invisible: a figure that exists only in a terminal
    line is not in the report. They are here now, under their own heading, with
    the reason they are not added to the reference-case NMB stated on the page
    rather than left to a reader's assumption.
    """
    if not reproductive_econ and not substitution_econ:
        return ""

    blocks = ""

    r = reproductive_econ or {}
    # Render when anything priced OR when a display object exists. A finding
    # whose pricing was REFUSED still has to appear with its reason -- gating
    # the card on `n_valued` alone meant a blocked finding produced no card at
    # all, so the report said nothing about a real variant.
    if r.get("n_valued") or (r.get("display") or {}).get("mode"):
        rows = ""
        for f in sorted(r.get("findings", []),
                        key=lambda d: -float(d.get("nmb") or 0)):
            rows += (
                f'<tr><td><strong>{_esc(f.get("gene",""))}</strong></td>'
                f'<td>{_esc(f.get("condition",""))}</td>'
                f'<td>{float(f.get("p_partner_carrier") or 0)*100:.1f}%</td>'
                f'<td>{float(f.get("p_affected_child") or 0)*100:.3f}%</td>'
                f'<td><strong>{_repro_gene_cell(r, f)}</strong></td>'
                f'<td class="arm-basis">{_esc(f.get("outcome_basis",""))}</td></tr>')
        if not rows:
            _bl = [u for u in (r.get("unpriced") or []) if u.get("blocked_by")]
            for u in _bl:
                rows += (f'<tr><td><strong>{_esc(u.get("gene",""))}</strong></td>'
                         f'<td colspan="4">{_esc(str(u.get("reason",""))[:400])}</td>'
                         f'<td class="arm-basis">{_esc(u.get("blocked_by",""))}'
                         f'</td></tr>')
        unpriced = ""
        if r.get("unpriced") and rows and not any(
                u.get("blocked_by") for u in r["unpriced"]):
            names = ", ".join(_esc(u.get("gene", "")) for u in r["unpriced"])
            unpriced = (
                f'<p class="arm-note">Reported clinically with no dollar '
                f'figure: <strong>{names}</strong>. No averted-outcome '
                f'magnitude is registered for those conditions, so pricing '
                f'them would mean inventing one.</p>')
        blocks += f"""
<div class="arm-card">
  <div class="arm-head">
    <h3>Reproductive value of carrier status</h3>
    <div class="arm-figure">{_repro_headline(r)}</div>
  </div>
  <p class="arm-why">{_repro_basis_prose(r)}</p>
  <p class="arm-why">
    <strong>Not added to the net benefit above, and that is deliberate.</strong>
    The beneficiary is a prospective child, not the person sequenced, so
    summing the two arms would answer a question nobody asked. This figure is
    also conditional on planning a pregnancy &mdash; it is worth nothing to
    someone who is not &mdash; and it depends on ancestry, because carrier
    frequency varies more than tenfold across populations. Ancestry used here:
    <strong>{_esc(_ancestry_basis(r))}</strong>.
  </p>
  <table class="arm-table">
    <thead><tr><th>Gene</th><th>Condition</th><th>Partner carrier freq</th>
    <th>P(affected child)</th><th>Scenario range</th><th>Outcome basis</th></tr></thead>
    <tbody>{rows}</tbody>
  </table>
  {unpriced}
  <p class="arm-src">
    Method and uptake cascade from population-based expanded reproductive
    carrier screening, which is reported cost-saving:
    Schofield et al. (2023) <em>Genet Med</em> PMID 36789890;
    Schofield et al. (2025) <em>Eur J Hum Genet</em> PMID 40240435;
    Ontario Health (2023) PMID 37637488. Averted-outcome magnitudes are
    documented therapy list prices, which is why the therapy term dominates
    and why payers do not pay it in full.
  </p>
</div>"""

    t = substitution_econ or {}
    if t.get("total_usd"):
        trows = ""
        for x in t.get("tests", []):
            trows += (
                f'<tr><td>{_esc(x.get("cpt",""))}</td>'
                f'<td>{_esc(x.get("label",""))}</td>'
                f'<td>${float(x.get("rate_usd") or 0):,.2f}</td>'
                f'<td>{"reads" if x.get("requires_reads") else "calls"}</td></tr>')
        reads = ""
        if t.get("read_level_usd"):
            reads = (
                f'<p class="arm-note">Of that total, '
                f'<strong>${float(t["read_level_usd"]):,.2f}</strong> requires '
                f'an alignment rather than a variant callset &mdash; CYP2D6 '
                f'copy number and HLA typing cannot be read from calls alone. '
                f'That is the part a BAM adds over a VCF.</p>')
        blocks += f"""
<div class="arm-card">
  <div class="arm-head">
    <h3>Replacement cost of the sequencing</h3>
    <div class="arm-figure">${float(t["total_usd"]):,.0f}</div>
  </div>
  <p class="arm-why">
    What these assays would bill at individually, from a published fee
    schedule. It carries no epidemiology at all, so unlike every other figure
    in this report it cannot be wrong about penetrance. It is
    <strong>replacement value, not an entitlement</strong>: real only for
    someone who would otherwise have had these tests ordered.
  </p>
  <table class="arm-table">
    <thead><tr><th>CPT</th><th>Assay</th><th>Rate</th><th>Needs</th></tr></thead>
    <tbody>{trows}</tbody>
  </table>
  {reads}
  <p class="arm-src">CMS Clinical Laboratory Fee Schedule,
  effective {_esc(t.get("clfs_effective",""))}. Basis:
  {_esc(t.get("basis",""))}.</p>
</div>"""

    if not blocks:
        return ""

    return f"""
<section class="arms-section" id="separate-arms">
<h2>Valued separately from the reference case</h2>
<p class="arms-intro">
Two things a cost-utility model cannot answer, reported under their own
heading. Neither is summed into the net benefit above &mdash; they measure
different quantities for different beneficiaries, and adding them would
double-count.
</p>
{blocks}
</section>
<style>
.arms-section{{margin:2.5rem 0}}
.arms-intro{{max-width:60ch;opacity:.85}}
.arm-card{{border:1px solid rgba(128,128,128,.28);border-radius:10px;
  padding:1.1rem 1.25rem;margin:1.1rem 0}}
.arm-head{{display:flex;justify-content:space-between;align-items:baseline;
  gap:1rem;flex-wrap:wrap}}
.arm-head h3{{margin:0}}
.arm-figure{{font-size:1.7rem;font-weight:700;font-variant-numeric:tabular-nums}}
.arm-why{{max-width:70ch;font-size:.94rem;opacity:.9}}
.arm-legacy{{font-size:.82rem;opacity:.6;margin:.35rem 0 0;font-variant-numeric:tabular-nums}}
.arm-noref{{font-weight:600}}
.arm-table{{width:100%;border-collapse:collapse;margin:.75rem 0;font-size:.9rem}}
.arm-table th,.arm-table td{{text-align:left;padding:.35rem .5rem;
  border-bottom:1px solid rgba(128,128,128,.18)}}
.arm-table td{{font-variant-numeric:tabular-nums}}
.arm-basis{{font-size:.82rem;opacity:.75}}
.arm-note{{font-size:.9rem;max-width:70ch}}
.arm-src{{font-size:.82rem;opacity:.72;max-width:78ch}}
</style>
"""


def _reproductive_cost_html(s: dict, i: int, rows: list) -> str:
    """The scenario's cost, from the payload row costed for the same finding (project, 2026-10-21). Rows are built from the same
    `carriers + affected` list as the scenarios, so the index matches; the gene and variant are checked, never assumed."""
    from report import econ_anchor as _ea
    from report.economic_opportunity import reproductive_risk_li
    row = rows[i] if i < len(rows) else None
    if row is None or (row.get("gene"), row.get("variant")) != (s.get("gene"), s.get("variant")):
        row = next((x for x in rows if (x.get("gene"), x.get("variant")) == (s.get("gene"), s.get("variant"))), None)
    if row is None:
        return ""
    li = reproductive_risk_li(row)
    return (f'<div class="rep-cost"{_ea.ILLUSTRATIVE}><strong>HYPOTHETICAL: cost of this risk</strong> '
            f'(per pregnancy, for a prospective child; not in any total)<ul style="margin:4px 0 0 18px">{li}</ul></div>')


def build_reproductive_html(r: dict | None, risk_costs: dict | None = None) -> str:
    if not r or not r.get("scenarios"):
        return ""
    items = ""
    _rows = list((risk_costs or {}).get("rows") or ())
    for _si, s in enumerate(r["scenarios"]):
        pop_rows = ""
        for pp in s.get("by_population", []):
            pop_rows += (
                f'<tr><td>{_esc(pp["population"])}</td>'
                f'<td>{pp["partner_carrier_freq"]*100:.2f}%</td>'
                f'<td><strong>{_esc(pp["p_affected_str"])}</strong></td>'
                f'<td>{_esc(pp.get("p_carrier_str",""))}</td></tr>'
            )
        dom_note = ""
        if s.get("dominant_note"):
            dom_note = f'<div class="rep-dom">{_esc(s["dominant_note"])}</div>'
        xnote = ""
        if s.get("xlinked_note"):
            xnote = f'<div class="rep-x">{_esc(s["xlinked_note"])}</div>'
        items += f"""
<div class="rep-scenario">
  <div class="rep-head">
    <span class="rep-gene">{_esc(s["gene"])}</span>
    <span class="rep-variant">{_esc(s["variant"])}</span>
    <span class="rep-inh">{_esc(s["inheritance"])}</span>
  </div>
  <div class="rep-disease">{_esc(s["disease"])}</div>
  {f'<div class="rep-pop-tbl"><table class="snp-tbl"><thead><tr><th>Partner population</th><th>Partner carrier freq</th><th>Affected child</th><th>Carrier child</th></tr></thead><tbody>{pop_rows}</tbody></table></div>' if pop_rows else ''}
  {dom_note}
  {xnote}
  <div class="rep-advice"><strong>Partner testing:</strong> {_esc(s.get("partner_testing_advice",""))}</div>
  <div class="rep-outlook"><strong>Treatment / outlook:</strong> {_esc(s.get("treatment_outlook",""))}</div>
  {_reproductive_cost_html(s, _si, _rows)}
</div>
"""
    roh_context = ""
    if r.get("roh_context"):
        roh_context = f'<div class="rep-roh-context">{_esc(r["roh_context"])}</div>'

    return f"""
<section class="rep-section" id="reproductive">
<h2>Reproductive genetics simulator <span class="pro-pill">V5</span></h2>
<p class="rep-intro">
For each carrier finding, modeled probability of an affected child given
different partner-ancestry carrier frequencies. Use this to prioritize
which conditions a prospective partner should be tested for.
</p>
{roh_context}
<div class="rep-list">{items}</div>
</section>
"""
