# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The main report's read-level section: repeat expansions, mitochondrial DNA and clonal hematopoiesis from the attached alignment. 2026-11-07.

Layer: L3 presentation. Renders `risk.read_findings.build(...)` and, beside it, `econ.pathways.read_scan_value.value_read_findings(...)`; it computes no result. Empty when no read-level scan ran (a run with no alignment). A scan that did not run is one
plain line with its reason, never an empty table that could read as a negative. Every dynamic string is escaped. Wording follows the interpretation modules: a count is "at least" when no read spans it, a
low-confidence call is only a prompt for confirmatory testing, and a clone below the depth's limit cannot be ruled out.
"""
from __future__ import annotations

from html import escape as _e

from core.pgx_display_policy import display_text
from report.components.provenance_label import shown_values_html as _shown_values_html

_CSS = """<style>
.rs-section{margin:8px 0}.rs-section h2{font-size:1.35em;border-bottom:2px solid #e3e8ee;padding-bottom:4px;color:#12467a}
.rs-section h3{font-size:1.05em;margin:16px 0 4px;color:#1f3b57}.rs-sub,.rs-note{color:#4a5a6a;font-size:.92em;margin:4px 0 8px}
.rs-table{border-collapse:collapse;width:100%;font-size:.93em;margin:6px 0}.rs-table th,.rs-table td{border:1px solid #dde3ea;padding:5px 8px;text-align:left;vertical-align:top}
.rs-table th{background:#f4f7fa}.rs-flag{background:#fff4e0}.rs-card{border:1px solid #dde3ea;border-radius:8px;padding:8px 12px;margin:8px 0;background:#fafcfd}
.rs-warn{border-left:4px solid #d9822b;background:#fff7ec;padding:6px 10px;margin:8px 0;font-size:.93em}.rs-quiet{color:#6b7886}.rs-gene{font-weight:600}
.rs-section details{margin:6px 0}.rs-vh{font-size:.95em;margin:12px 0 2px;color:#1f3b57}.rs-values td:nth-child(3){min-width:12em}.rs-section summary{cursor:pointer;color:#12467a}
</style>"""


def _confirm(c: dict | None) -> str:
    """One quiet line: the clinical test that confirms a finding and its Medicare laboratory fee (a cost of the next step, not a benefit)."""
    if not c:
        return ""
    return f'<div class="rs-note">Confirm with a clinical test: CPT {_e(c["cpt"])}, {_e(c["label"])}; Medicare laboratory fee ${c["rate_usd"]:,.2f}.</div>'


#: the value block's heading (project, 2026-11-08: "i want the calculated results to show up"; decision D-041)
VALUE_HEADING = "What GenomeLens calculates (on its own assumptions; never in the evidence-supported total)"
_STATE_WORDS = {"assumption_based": "Projected on GenomeLens's assumptions", "conditional": "Conditional value, weighted by the sourced chance it arises",
                "call_not_established": "Projected only if the call is right (not summed)", "reproductive": "A prospective child's value (not in the personal total)",
                "counted_elsewhere": "Counted under another row", "computed_zero": "Computed from the published evidence", "no_model_yet": "No model yet"}


def _money(v) -> str:
    """A figure in words when it is zero (an unanchored "$0" reads as a measured result), with a true minus sign when negative."""
    if v is None:
        return ""
    if round(float(v), 2) == 0:
        return "zero"
    return ("\u2212" if v < 0 else "") + f"${abs(float(v)):,.2f}"


def _values(values: dict | None, scan: str) -> str:
    """Each read-scan finding's calculated value beside the reason no published anchor supports it (econ/pathways/read_scan_value.py)."""
    es = [e for e in (values or {}).get("entries") or () if e.get("scan") == scan]
    if not es:
        return ""
    rows = []
    for e in es:
        st = str(e.get("state") or "")
        if st == "computed_zero":
            fig = "zero"
        elif e.get("projected_value") is not None:
            fig = _money(e["projected_value"])
        elif e.get("conditional_value") is not None:
            fig = f'{_money(e["conditional_value"])} if the context arises'
        else:
            fig = "not projected"
        cond = (f'<div class="rs-note">If {_e(e["context"])}: {_e(_money(e["conditional_value"]))}.</div>'
                if st == "conditional" and e.get("conditional_value") is not None and e.get("projected_value") is not None else "")
        ins = "; ".join(f"{k} {v:,.6g}" if isinstance(v, int | float) else f"{k} {v}" for k, v in ((e.get("projected_terms") or {}).get("inputs") or {}).items())
        det = ""
        if ins or e.get("assumptions") or e.get("source"):
            det = ('<details><summary>Inputs, assumptions and sources</summary>'
                   + (f'<div class="rs-note">Inputs: {_e(ins)}.</div>' if ins else "")
                   + "".join(f'<div class="rs-note">Assumption: {_e(a)}.</div>' for a in e.get("assumptions") or ())
                   + (f'<div class="rs-note">Sources: {_e(e["source"])}.</div>' if e.get("source") else "") + '</details>')
        rows.append(f'<tr><td>{_e(e["finding"])}</td><td>{_e(e.get("sound_text") or "")}<div class="rs-note">{_e(e.get("why") or "")}</div></td>'
                    f'<td><b>{_e(fig)}</b><div class="rs-note">{_e(_STATE_WORDS.get(st, st))}</div>{cond}'
                    + (f'<div class="rs-note">{_e(e["pointer"])}</div>' if e.get("pointer") and st != "conditional" else "")
                    + _shown_values_html(e.get("shown_values"), tag="div") + f'{det}</td></tr>')
    return (f'<h4 class="rs-vh">{_e(VALUE_HEADING)}</h4><table class="rs-table rs-values"><tr><th>Finding</th><th>Base case (published evidence)</th>'
            '<th>Scenario (GenomeLens calculation)</th></tr>' + "".join(rows) + '</table>')


def _pct(x) -> str:
    return f"{x:.0%}" if x >= 0.1 else f"{x:.1%}"


def _repeats(r: dict, values: dict | None = None) -> str:
    if not r.get("available"):
        return f'<h3>Repeat expansions</h3><p class="rs-note">Not assessed: {_e(r.get("reason", ""))}.</p>'
    rows = r["rows"]
    flagged = [x for x in rows if x["flag"] in ("attention", "low_confidence", "not_sized", "no_category", "no_rule")]
    calm = [x for x in rows if x["flag"] == "normal"]
    other = [x for x in rows if x["flag"] == "unresolved"]
    out = [f'<h3>Repeat expansions</h3><p class="rs-sub">{r["n_loci"]} loci scanned with ExpansionHunter; {r["n_attention"]} need attention, '
           f'{r["n_confident_normal"]} are confidently in the normal range, {len(other)} could not be sized. Sex read from the alignment: {_e(r.get("sex") or "not determined")}.</p>']
    if flagged:
        out.append('<table class="rs-table"><tr><th>Locus</th><th>Condition</th><th>Reading</th></tr>')
        for x in flagged:
            extra = "".join(f'<div class="rs-note">{_e(x[k])}</div>' for k in ("caveat", "counseling_note", "source_label") if x.get(k)) + _confirm(x.get("confirmation"))
            cls = ' class="rs-flag"' if x["flag"] == "attention" else ""
            out.append(f'<tr{cls}><td class="rs-gene">{_e(x["gene"])}</td><td>{_e("; ".join(x["diseases"]) or "no sourced condition name")}</td>'
                       f'<td>{_e(x["text"])}{extra}</td></tr>')
        out.append("</table>")
    else:
        out.append('<p class="rs-note">No locus needs attention.</p>')
    if calm or other:
        names = ", ".join(f'{x["gene"]} {"/".join(str(n) for n in x["alleles"])}' for x in calm)      # every locus is reported, with its sizes
        un = (f' Could not be sized: {_e(", ".join(x["gene"] for x in other))}.' if other else "")
        out.append(f'<details class="print-open"><summary>Loci in the normal range ({len(calm)})</summary><p class="rs-note">{_e(names)}.{un}</p></details>')
    out.append("".join(f'<p class="rs-note">{_e(n)}</p>' for n in r["notes"]))
    out.append(_values(values, "repeats"))
    return "".join(out)


_NEAR_FLOOR = "At a few percent of reads: confirm before acting."
_NEAR_FLOOR_SHALLOW = "Below the level this scan reliably finds at this depth: confirm before acting."


def _floor_text(floor) -> str:
    """What the depth allows, in the words of the measured table (`risk.mito_interpret.DEPTH_RELIABILITY`)."""
    if floor is None:
        return "no depth was measured, so no detection level can be stated"
    return f"variants above about {_pct(floor)} were reliably found again at this depth"


def _contamination_text(c) -> str:
    """The contamination check as a reader should see it: "ND" is the tool's own code for not determined, and it says so at 20x and below."""
    if (c or "").upper() == "ND":
        return "not determined (too little depth for this check)"
    return c or "not run"


def _mito(m: dict, values: dict | None = None) -> str:
    if not m.get("available"):
        return f'<h3>Mitochondrial DNA</h3><p class="rs-note">Not assessed: {_e(m.get("reason", ""))}.</p>'
    out = ['<h3>Mitochondrial DNA</h3>']
    depth = m.get("mean_depth")
    bits = [f"haplogroup {_e(m['haplogroup'])}" + (f" (match quality {m['haplogroup_quality']:.0%})" if m.get("haplogroup_quality") else "") if m.get("haplogroup") else "haplogroup not named",
            f"mean depth {depth:.0f}x" if depth else "depth not measured",
            f"{m['n_variants']} variants called, {m['n_heteroplasmic']} heteroplasmic ({_floor_text(m.get('detection_floor'))})",
            f"contamination check: {_e(_contamination_text(m.get('contamination')))}"]
    out.append(f'<p class="rs-sub">{"; ".join(bits)}.</p>')
    if (m.get("contamination") or "").upper() == "YES":
        out.append('<div class="rs-warn">The contamination check suggests this sample may mix two mitochondrial genomes, so every heteroplasmy level here is unreliable.</div>')
    if m.get("depth_note"):
        out.append(f'<div class="rs-warn">{_e(m["depth_note"])}</div>')
    a = m.get("aminoglycoside") or {}
    if a.get("carrier"):
        vs = ", ".join(f"{_e(v['variant'])} at {_pct(v['level'])}" for v in a["variants"])
        # DRUG-HIDE-01: the recommendation goes through the one display policy (core/pgx_display_policy.py); the variants, their levels,
        # how heteroplasmy is read, the maternal note and the guideline's strength stay. "Avoid" is the recommendation, so it goes too.
        shown = display_text("MT-RNR1", "aminoglycosides", "carrier", a["recommendation"])
        out.append(f'<div class="rs-warn"><b>Aminoglycoside antibiotics.</b> {vs}. {_e(shown)} {_e(a["heteroplasmy_rule"])} {_e(a["maternal_note"])} '
                   f'(CPIC guideline, strong recommendation, PMID {_e(a["guideline"]["pmid"])}).</div>')
    elif a:
        out.append(f'<p class="rs-note">No variant that raises aminoglycoside hearing-loss risk (MT-RNR1 m.1555A>G, m.1494C>T, m.1095T>C) was detected. {_e(a["none_detected_note"])}</p>')
    if m["findings"]:
        out.append('<table class="rs-table"><tr><th>Variant</th><th>Gene</th><th>Level (blood)</th><th>Condition and what is known</th></tr>')
        for f in m["findings"]:
            more = "".join(f'<div class="rs-note">{_e(t)}</div>' for t in (f.get("heteroplasmy_text"), f.get("penetrance_text")) if t)
            near = (f'<div class="rs-note">{_NEAR_FLOOR_SHALLOW if (m.get("detection_floor") or 0) >= 0.05 else _NEAR_FLOOR}</div>' if f["near_floor"] else "")
            out.append(f'<tr class="rs-flag"><td class="rs-gene">{_e(f["variant"])}</td><td>{_e(f["gene"])}</td><td>{_pct(f["level"])}' + (" (homoplasmic)" if f["homoplasmic"] else "")
                       + f'</td><td>{_e(f["disease"])} — ClinVar {_e(f["classification"] or "")}, {_e(f["review_status"] or "")}{more}{near}{_confirm(f.get("confirmation"))}</td></tr>')
        out.append("</table>")
    else:
        out.append('<p class="rs-note">No variant on the curated pathogenic list was detected.</p>')
    out.append("".join(f'<p class="rs-note">{_e(c)}</p>' for c in m["caveats"]))
    out.append(_values(values, "mito"))
    return "".join(out)


def _chip(c: dict, values: dict | None = None) -> str:
    if not c.get("available"):
        return f'<h3>Clonal hematopoiesis (CHIP)</h3><p class="rs-note">Not assessed: {_e(c.get("reason", ""))}.</p>'
    out = [f'<h3>Clonal hematopoiesis (CHIP)</h3><p class="rs-sub">{_e(c["framing"])}</p>']
    if c["findings"]:
        out.append('<table class="rs-table"><tr><th>Gene</th><th>Change</th><th>Share of reads</th></tr>')
        for f in c["findings"]:
            out.append(f'<tr class="rs-flag"><td class="rs-gene">{_e(f["gene"])}</td><td>{_e(f["change"])} ({_e(f["consequence"])}){_confirm(f.get("confirmation"))}</td>'
                       f'<td>{f["alt_reads"]} of {f["depth"]} ({_pct(f["vaf"])})</td></tr>')
        out.append("</table>")
    out.append(f'<p class="rs-note">{_e(c["statement"])}</p>')
    risk = c.get("risk")
    if risk and risk.get("report_lines"):
        out.append("".join(f'<p class="rs-note">{_e(t)}</p>' for t in risk["report_lines"]))
    out.append("".join(f'<p class="rs-note">{_e(t)}</p>' for t in c["caveats"]))
    out.append(_values(values, "chip"))
    return "".join(out)


def _hard_gene(g: dict) -> str:
    """One hard-gene reader's block: the reading under its provenance label, the reader's words, the standing limit, the confirmation and what public truth does and does not cover."""
    from core import provenance_labels as PL
    from report.components.provenance_label import label_html
    out = [f'<div class="rs-card" data-hard-gene="{_e(g["key"])}"><div class="rs-gene">{_e(g["title"])}</div>']
    if g.get("label"):
        out.append(f'<p>{label_html(g["label"], g.get("basis"))}</p><p><b>{_e(g["reading"])}</b>'
                   + (f' <span class="rs-quiet">({_e(g["flag"])})</span>' if g.get("flag") else "") + '</p>')
    else:
        out.append(f'<p class="rs-note">{_e(g["reading"])}</p>')
    est = g.get("l444p_estimate")
    if est:
        out.append(f'<p>{label_html(PL.ESTIMATED, est["basis"])} <b>about {est["copies"]:.2f} copies of the pseudogene\'s base at c.1448 (L444P)</b></p>')
    if g.get("status") != "not_assessed":
        out.append("".join(f'<p class="rs-note">{_e(t)}</p>' for t in g.get("statements") or ()))
    if g.get("standing_note"):
        out.append(f'<div class="rs-warn">{_e(g["standing_note"])}</div>')
    if g.get("findings"):
        out.append(f'<p class="rs-note">To confirm: {_e("; ".join(g["findings"]))}. {_e(g.get("screen_note") or "")}</p>')
    elif g.get("screen_note"):
        out.append(f'<p class="rs-note">{_e(g["screen_note"])}</p>')
    c = g.get("confirmation")
    if c:
        out.append(f'<p class="rs-note">Confirm with a clinical test: CPT {_e(c["cpt"])}, {_e(c["label"])}; Medicare laboratory fee <b>${c["rate_usd"]:,.2f}</b> '
                   f'(a cost of the next step, not a benefit) {label_html(PL.PUBLISHED, c.get("source"))}</p>')
    lim = g.get("limits") or {}
    out.append('<details class="print-open"><summary>What the public validation covers, and what it does not</summary>'
               + "".join(f'<div class="rs-note">Covers: {_e(t)}</div>' for t in lim.get("covers") or ())
               + "".join(f'<div class="rs-note">Does not cover: {_e(t)}</div>' for t in lim.get("does_not_cover") or ()) + '</details></div>')
    return "".join(out)


def _hard_genes(h: dict | None, values: dict | None = None) -> str:
    """GBA1/GBAP1, HBA2/HBA1 and PMS2/PMS2CL from the in-house readers (risk/hard_gene_readings.py, P1.3, 2026-11-30); "" when none of them ran."""
    if not h or not h.get("available"):
        return ""
    return ('<h3>Genes beside a pseudogene or a near-identical copy: GBA1, the alpha-globin genes, PMS2</h3><p class="rs-sub">A general variant caller misreads these genes, because reads of '
            'the gene and of its copy look alike. GenomeLens\'s own readers count the reads of BOTH copies together at the sites where they differ and the depth over each. Each result is a screen '
            'from short reads, not a clinical result, and a reading that could not be made says so and is never a negative.</p>'
            + "".join(_hard_gene(g) for g in h["genes"]) + _values(values, "hard_genes"))


def _karyotype(k: dict | None) -> str:
    """The sex-chromosome constitution finding (risk/karyotype_finding.py, RC9, 2026-12-04): what the X and Y depth shows, the published burden, and the priced blood karyotype; "" when the constitution is XX or XY."""
    if not k:
        return ""
    from core import provenance_labels as PL
    from report.components.provenance_label import label_html
    c = k.get("confirmation")
    return ('<h3>Sex chromosomes</h3><div class="rs-warn">' + label_html(k.get("label") or PL.ESTIMATED, "core.sex_karyotype from the X and Y depth") + f' {_e(k["text"])}</div>'
            + (f'<p class="rs-note">Confirm with a clinical test: CPT {_e(c["cpt"])}, {_e(c["label"])}; Medicare laboratory fee <b>${c["rate_usd"]:,.2f}</b> (a cost of the next step, not a benefit) '
               f'{label_html(PL.PUBLISHED, c.get("source"))}</p>' if c else ""))


_HARD_TITLE = ", genes beside a pseudogene"
_HARD_INTRO = ", and GenomeLens's own readers count the copies of GBA1, the alpha-globin genes and PMS2"


def _repeat_pair_estimates(est: dict | None) -> str:
    """MAOA-uVNTR and 5-HTTLPR estimated from the insert sizes of read pairs spanning the repeat (G3 D-A-516): labeled Estimated, a no-call beside the unchanged curated rows."""
    if not est:
        return ""
    items = ""
    for name, r in est.items():
        head = f'<strong>{_e(name)} ({_e(r.get("gene", ""))})</strong> <span class="prov-tag">{_e(r["label"])}</span>'
        if r.get("state") != "estimated":
            items += f'<li>{head}: not assessed from the reads: {_e(r.get("reason", ""))}. A no call.</li>'
            continue
        top = sorted(r["posterior"].items(), key=lambda kv: -kv[1])[:4]
        probs = ", ".join(f"{_e(g)} {p:.0%}" for g, p in top)
        act = r.get("activity")
        act_txt = (f" Activity class (3.5 and 4 repeats high, 3 and 5 low): high {act['high']:.0%}, low {act['low']:.0%}" + (f", not classified {act['not_classified']:.0%}" if act["not_classified"] > 0.005 else "") + ".") if act else ""
        items += (f'<li>{head}: {r["n_pairs"]} read pairs span the repeat; most likely genotypes {probs}.{act_txt} '
                  f'{_e(r.get("informativeness_note", ""))} {_e(r.get("ploidy_note", ""))} A no call. <small>{_e(r["caveat"])} Source: {_e(r["source"])}.</small></li>')
    return (f'<h3 class="rs-h3">Two repeats read from the insert sizes of read pairs</h3><p class="rs-sub">A 150-base read cannot span these repeats, so the length of the fragment between the two reads of a pair is compared with that of '
            f'pairs spanning an equally wide stretch elsewhere. The curated rows for these genes are unchanged.</p><ul>{items}</ul>')


def _structural(st: dict | None, values: dict | None = None) -> str:
    """Whole-gene deletions counted from read depth (CYP2A6 *4, UGT2B17, GSTM1; risk/structural_cards.py, E-850): the reading with its label and confidence, the published association, and the economics statement."""
    if not st or not st.get("available"):
        return ""
    from report.components.provenance_label import label_html
    out = ['<h3>Whole-gene deletions counted from read depth: CYP2A6, UGT2B17, GSTM1</h3><p class="rs-sub">A variant file cannot see a gene that is missing; here the reads inside the deleted stretch are '
           'counted against matched control windows in your own alignment. Each result is a count of deleted copies, labeled with its basis and confidence, and a locus that could not be counted '
           'says so and is never a normal copy number.</p>']
    for c in st["cards"]:
        conf = f' <span class="prov-tag">{_e(c["confidence"])} confidence</span>' if c.get("confidence") else ""
        scale = f' Locus scale {c["locus_scale"]:g} (reads inside the window map less well than in the controls).' if c.get("locus_scale") else ""
        out.append(f'<div class="rs-card"><h4>{_e(c["title"])}</h4><p><span class="prov-tag">{_e(c.get("label") or "")}</span>{conf} {_e(c["reading"])}{_e(scale)}</p>')
        if c.get("note"):
            out.append(f'<p class="rs-note">{_e(c["note"])}</p>')
        for a in c.get("associations") or ():
            out.append(f'<p class="rs-note">{label_html(a["label"], a["citation"])} {_e(a["text"])}</p>')
        out.append(f'<p class="rs-note">{_e(c["economics"]["text"])}</p><p class="rs-note">{_e(c["limits"])}</p></div>')
    return "".join(out) + _values(values, "structural")


def render_read_scans_section(result: dict | None, values: dict | None = None) -> str:
    """The section, or "" when no read-level scan ran. `values` is econ.pathways.read_scan_value.value_read_findings's result: each finding's
    calculated value beside its reason (decision D-041); without it the section shows the findings alone."""
    if not result or not result.get("available"):
        return ""
    return (f'<section class="rs-section" id="read-scans">{_CSS}<h2>From your reads: repeat expansions, mitochondrial DNA, clonal hematopoiesis{_HARD_TITLE if (result.get("hard_genes") or {}).get("available") else ""}</h2>'
            '<p class="rs-sub">These come from the alignment (BAM) you supplied, not from the variant file: pinned, permissively licensed callers read the reads at repeat loci, '
            f'the mitochondrial genome and the genes behind clonal hematopoiesis{_HARD_INTRO if (result.get("hard_genes") or {}).get("available") else ""}. They are computational results, not clinical laboratory tests, and a scan that could not run says so and is never a negative.</p>'
            f'{_repeats(result["repeats"], values)}{_mito(result["mito"], values)}{_chip(result["chip"], values)}{_hard_genes(result.get("hard_genes"), values)}{_structural(result.get("structural"), values)}{_repeat_pair_estimates(result.get("repeat_pair_estimates"))}{_karyotype(result.get("karyotype"))}</section>')
