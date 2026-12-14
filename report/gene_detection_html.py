# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Report section for the gene-detection screen (risk.gene_detection): one block per condition, a table of what the file carries.

Reader rules this page follows, each learned the hard way elsewhere in the report:
* The sentence "No pathogenic ... variant detected." is printed only when the screen ran (see risk.gene_detection.detect); otherwise the
  block says it was not assessed and why. Its scope and negative-result statements sit directly under it, never in a footnote.
* A pathogenic classification with fewer than two review stars is shown, labeled, and kept out of the "no pathogenic variant" sentence.
* Names are the standard transcript's (c., p.); the table also shows the plus-strand GRCh38 allele the file actually holds, because the
  two are reverse complements of each other for a gene on the minus strand.
* No identifier from the code reaches the page: classification and review words are written out.
"""
from __future__ import annotations

import html as _html

from report import evidence_context as _ev
from report import mave_context as _mv
from risk.clinical_variants import CIS_PHASE_NOTE
from risk.gene_detection.detect import READ_BACKED

_REVIEW_WORDS = {
    "practice_guideline": "practice guideline",
    "reviewed_by_expert_panel": "reviewed by expert panel",
    "criteria_provided,_multiple_submitters,_no_conflicts": "several submitters agree",
    "criteria_provided,_single_submitter": "one submitter",
    "criteria_provided,_conflicting_classifications": "submitters conflict",
    "no_assertion_criteria_provided": "no assertion criteria",
    "no_classification_provided": "no classification",
    "no_classifications_from_unflagged_records": "no classification",
}
_STATUS_STYLE = {
    "pathogenic_detected": ("#fdf3f3", "#f7f4fc", "#f0cfcf", "#b3261e"),
    "genotype_detected": ("#fff6e5", "#fdf3f3", "#ecd6a8", "#b06a00"),
    "limited_review": ("#fff6e5", "#fff6e5", "#ecd6a8", "#b06a00"),
    "carrier_detected": ("#f4f7fb", "#eef4fb", "#cddaea", "#2b5f8e"),
    "reading_only": ("#f4f7fb", "#eef4fb", "#cddaea", "#2b5f8e"),
    "none_detected": ("#f2f9f4", "#eef4fb", "#cfe3d6", "#2a7a5e"),
    "not_assessed": ("#f4f5f7", "#f4f5f7", "#d5d9df", "#5b6673"),
    "small_variants_only": ("#f7f6f1", "#f4f5f7", "#e0dccb", "#6b5d2a"),
    "structural_call": ("#fff6e5", "#fff6e5", "#ecd6a8", "#b06a00"),
    "no_deletion_called": ("#f2f9f4", "#eef4fb", "#cfe3d6", "#2a7a5e"),
}
LONG_HGVS = 44


def _e(x) -> str:
    return _html.escape("" if x is None else str(x), quote=True)


def _stars(n: int) -> str:
    n = max(0, min(4, int(n or 0)))
    return "★" * n + "☆" * (4 - n)


def _short_hgvs(h: str) -> str:
    """A long inserted or deleted sequence stays in the data and in a hover title; the page shows its length."""
    if len(h) <= LONG_HGVS:
        return _e(h)
    return f'<span title="{_e(h)}">{_e(h[:28])}&hellip; ({len(h)} characters)</span>'


def _allele(r: dict) -> str:
    ref, alt = r["ref"], r["alt"]
    ref = ref if len(ref) <= 12 else ref[:10] + "…"
    alt = alt if len(alt) <= 12 else alt[:10] + "…"
    return f"{_e(r['chrom'])}:{r['pos']} {_e(ref)}&gt;{_e(alt)}"


def _type_label(t: str) -> str:
    """First letter up, the rest untouched, so "3' UTR" stays an acronym."""
    return t[:1].upper() + t[1:]


def _clinvar_ids(c: dict) -> str:
    if not c.get("in_clinvar") and not c.get("vcv"):
        return '<span style="color:#8a94a3">not in ClinVar</span>'
    rcvs = c.get("rcvs") or []
    first = rcvs[0] if rcvs else ""
    more = f" (+{len(rcvs) - 1})" if len(rcvs) > 1 else ""
    rcv_html = f'<span title="{_e(", ".join(rcvs))}">{_e(first)}{more}</span>' if first else ""
    vcv = f'<div style="color:#8a94a3;font-size:.85em">{_e(c["vcv"])}</div>' if c.get("vcv") else ""
    return rcv_html + vcv


def _genotype(r: dict) -> str:
    bits = [_e(r["zygosity"])]
    if r.get("depth") is not None:
        bits.append(f"{r['depth']} reads")
    if r.get("allele_fraction") is not None:
        bits.append(f"{r['allele_fraction']:.0%} alt")
    out = " · ".join(bits)
    if r.get("quality_flags"):
        out += f'<div style="color:#b06a00;font-size:.85em">check: {_e("; ".join(r["quality_flags"]))}</div>'
    return out


def _verdict_cell(r: dict) -> str:
    if r["pathogenic"]:
        return '<strong style="color:#b3261e">TRUE</strong>'
    if r["plp_limited_review"]:
        return ('<strong style="color:#b06a00">FALSE</strong>'
                '<div style="color:#b06a00;font-size:.85em">pathogenic class, under two review stars</div>')
    if r["conflicting_includes_plp"]:
        return ('<strong style="color:#b06a00">FALSE</strong>'
                '<div style="color:#b06a00;font-size:.85em">submitters conflict; one says pathogenic</div>')
    return '<span style="color:#5b6673">FALSE</span>'


def _attention_table(rows: list, gene_names: bool) -> str:
    head = ("<tr><th>Variant (GRCh38, plus strand)</th><th>HGVS</th><th>Effect</th><th>Type</th><th>Where</th><th>ClinVar ID</th>"
            "<th>ClinVar class</th><th>Review</th><th>Pathogenic?</th><th>In this file</th></tr>")
    body = ""
    for r in rows:
        c = r["clinvar"]
        review = _REVIEW_WORDS.get(c.get("review_status", ""), c.get("review_status", "").replace("_", " "))
        review_cell = (f'<span title="{_e(review)}">{_stars(c["stars"])}</span><div style="color:#8a94a3;font-size:.85em">{_e(review)}</div>'
                       if c.get("in_clinvar") else '<span style="color:#8a94a3">&mdash;</span>')
        gene = f"{_e(r['gene'])} " if gene_names else ""
        body += (
            f'<tr data-gene="{_e(r["gene"])}" data-pos="{r["pos"]}" data-ref="{_e(r["ref"])}" data-alt="{_e(r["alt"])}" '
            f'data-pathogenic="{"TRUE" if r["pathogenic"] else "FALSE"}" data-vcv="{_e(c.get("vcv", ""))}">'
            f"<td>{_allele(r)}</td><td>{gene}{_short_hgvs(r['hgvs_c'])}</td><td>{_e(r['effect'])}</td>"
            f"<td>{_e(_type_label(r['variant_type']))}{' · splice region' if r['splice_region'] and r['variant_type'] != 'splice region' else ''}</td>"
            f"<td>{_e(r['location'])}</td><td>{_clinvar_ids(c)}</td><td>{_e(c['significance_text'])}</td><td>{review_cell}</td>"
            f"<td>{_verdict_cell(r)}</td><td>{_genotype(r)}</td></tr>")
    return (f'<div style="overflow-x:auto"><table class="gd-table gd-vars" style="border-collapse:collapse;width:100%;font-size:.84em;'
            f'line-height:1.4"><thead style="text-align:left;color:#41505f">{head}</thead><tbody>{body}</tbody></table></div>')


def _other_table(rows: list) -> str:
    body = "".join(
        f"<tr><td>{_allele(r)}</td><td>{_short_hgvs(r['hgvs_c'])}</td><td>{_e(r['effect'])}</td>"
        f"<td>{_e(_type_label(r['variant_type']))}</td><td>{_e(r['clinvar']['significance_text'])}</td></tr>" for r in rows)
    return ('<div style="overflow-x:auto"><table class="gd-table gd-vars" style="border-collapse:collapse;width:100%;font-size:.82em;line-height:1.4">'
            '<thead style="text-align:left;color:#41505f"><tr><th>Variant (GRCh38, plus strand)</th><th>HGVS</th><th>Effect</th><th>Type</th>'
            f"<th>ClinVar class</th></tr></thead><tbody>{body}</tbody></table></div>")


def _cite(pmids) -> str:
    return f' <span style="color:#8a94a3;font-size:.85em">(PMID {_e(", ".join(map(str, pmids)))})</span>' if pmids else ""


#: what a file's phasing says about two variants of one gene (relation, basis) -> the sentence printed under the reading. Nothing here is literature: it states what the
#: file contains and applies the recessive pattern (a variant on each copy, or both on one copy). An UNPHASED pair gets no sentence here (the original design, pinned by
#: tests/unit/test_urologic_phase.py); it gets the one cited note of `_cis_note` below.
_PHASE_TEXT = {
    ("trans", "two alleles at one position"): "These are different alleles at one position of the file, so they are on different copies of the gene and both copies carry a pathogenic variant.",
    ("trans", READ_BACKED): "In this file the variants are placed on different copies of the gene by read-backed phasing (they share a phase block), so both copies carry a pathogenic variant.",
    ("cis", READ_BACKED): "In this file the variants are placed on the same copy of the gene by read-backed phasing (they share a phase block), so the other copy has no pathogenic variant at these positions. That is a carrier state.",
}


def _cis_note(phase: dict | None) -> str:
    """R3, 2026-11-28: a pair of variants whose phase the file does not state is not always an affected genotype (Chen et al. 2023: 7 of 55 pairs were in cis). A separate element,
    never the `gd-phase` sentence, which stays reserved for what the file's own phasing says."""
    if (phase or {}).get("relation") != "unknown":
        return ""
    return f'<div class="gd-cis-note" style="margin-top:4px;color:#41505f;font-size:.85em">{_e(CIS_PHASE_NOTE)}</div>'


def _phase_note(phase: dict | None) -> str:
    sentence = _PHASE_TEXT.get(((phase or {}).get("relation"), (phase or {}).get("basis")))
    return f'<div class="gd-phase" style="margin-top:4px;color:#41505f;font-size:.9em"><em>In this file:</em> {_e(sentence)}</div>' if sentence else ""


def _cost_line(cost: dict | None) -> str:
    """RC7 D-A-208: the condition's labeled US cost, printed as its own line under a reading (the reading's own text stays as written)."""
    if not cost:
        return ""
    return (f'<div class="gd-cost" style="margin-top:4px;color:#41505f;font-size:.85em"><strong>Cost of the condition:</strong> about '
            f'${cost["value"]:,.0f} a year in {cost["price_year"]} dollars ({_e(cost["label"])}: {_e(cost["basis"])}); {_e(cost["scope"])}.</div>')


def _genotype_block(findings: list, cost: dict | None = None) -> str:
    if not findings:
        return ""
    items = ""
    for f in findings:
        vars_ = "; ".join(f"{_e(v['hgvs_c'])} ({_e(v['zygosity'].replace('_', ' '))})" for v in f["variants"])
        items += (f'<div class="gd-genotype" data-rule="{_e(f["id"])}" style="border-left:4px solid #b06a00;background:#fffaf0;border-radius:0 8px 8px 0;'
                  f'padding:10px 14px;margin:8px 0"><div style="font-weight:700">{_e(f["title"])}</div>'
                  f'<div style="color:#8a94a3;font-size:.85em">{vars_}</div>'
                  f'<div style="margin-top:4px;line-height:1.5">{_e(f["text"])}{_cite(f.get("pmids"))}</div>{_phase_note(f.get("phase"))}{_cis_note(f.get("phase"))}{_cost_line(cost) if f.get("counts_as_detected") else ""}</div>')
    return f'<div style="margin:10px 0"><strong>Genotype reading</strong>{items}</div>'


def _structural_block(c: dict) -> str:
    from risk.gene_detection.sv import CALLER_LIMIT, describe_event
    st = c["structural"]
    who = " and ".join(st.get("callers") or []) or "the structural-variant caller"
    if st["events"]:
        items = "".join(f"<li><strong>{_e(e['gene'])}</strong>: {_e(describe_event(e))}; positions {e['start']:,} to {e['end']:,} (GRCh38)"
                        f"{'' if e.get('genotype') in (None, '.') else '; genotype ' + _e(e['genotype'])}</li>" for e in st["events"])
        body = (f"<div><strong>Copy-number and structural calls in these genes</strong> ({_e(who)}; {_e(', '.join(st['files']))}). "
                f"An event is described by what it does to the coding exons; an overlap alone is not a pathogenic finding, and this screen does not classify these.</div>"
                f'<ul style="margin:4px 0 0 18px">{items}</ul>')
    else:
        body = (f"<div><strong>Copy-number and structural calls.</strong> {_e(who)} ({_e(', '.join(st['files']))}) called no deletion, duplication or breakpoint in the "
                f"coding exons of these genes. {_e(CALLER_LIMIT)}</div>")
    if st.get("filtered_events"):
        body += f"<div>{st['filtered_events']} further call(s) in these genes failed the caller's own filter and are not counted.</div>"
    if c.get("structural_note"):
        body += f"<div style=\"margin-top:4px\">{_e(c['structural_note'])}</div>"
    body += _ev.dosage_html(st["events"])            # ClinGen dosage sensitivity of the genes the calls touch; "" unless that optional pack is installed
    return ('<div class="gd-structural" style="margin:-4px 0 10px;padding:8px 14px;background:#f4f7fb;border-left:4px solid #9bb5d1;border-radius:0 8px 8px 0;'
            f'color:#41505f;font-size:.9em">{body}</div>')


def economics_line_html(c: dict) -> str:
    """The condition's economics: its labeled value, where it is priced instead, or the specific reason it has none (RC9 M-01). In no total."""
    e = c.get("economics")
    if not e:
        return ""
    from report.components.provenance_label import marked_html
    if e.get("disposition") == "valued":
        body = marked_html(e["label"], None, _e(e["text"]), tag="span")
    elif e.get("disposition") == "valued_elsewhere":
        body = f"Not priced here: {_e(e['reason'])}."
    else:
        body = f"No value: {_e(e['reason'])}."
    note = ' <small>A shown value, labeled; it is in no total.</small>' if e.get("disposition") == "valued" else ""
    return (f'<div class="gd-economics" data-disposition="{_e(e.get("disposition", ""))}" style="margin:-4px 0 10px;padding:7px 14px;background:#f6f9fc;'
            f'border-left:4px solid #8aa4c4;border-radius:0 8px 8px 0;color:#41505f;font-size:.9em"><strong>Economics.</strong> {body}{note}</div>')


def with_economics(res: dict | None, clinvar_genes=()) -> dict | None:
    """The screen's result with each condition's economics line attached (a copy; the screen's own result is not touched)."""
    if not res or not res.get("available"):
        return res
    from econ.totals.gene_detection_values import dispositions
    disp = dispositions(res, clinvar_genes=clinvar_genes)
    return {**res, "conditions": {k: {**c, "economics": disp.get(k)} for k, c in (res.get("conditions") or {}).items()}}


def _condition_block(c: dict, multi: bool, build: str | None = None) -> str:
    style_key = c["status"]
    if c["status"] == "genotype_detected" and c.get("headline_state") == "affected":
        style_key = "pathogenic_detected"
    bg1, bg2, border, ink = _STATUS_STYLE.get(style_key, _STATUS_STYLE["not_assessed"])
    why = f'<div style="margin-top:6px;font-weight:400">{_e(c["not_assessed_reason"])}</div>' if c.get("not_assessed_reason") else ""
    headline = (f'<div class="gd-headline" data-status="{_e(c["status"])}" style="background:linear-gradient(135deg,{bg1},{bg2});'
                f'border:1px solid {border};border-radius:10px;padding:14px 18px;margin:10px 0;color:{ink};font-weight:700">'
                f'{_e(_result_text(c))}{why}</div>')
    headline += _coverage_line(c)
    headline += economics_line_html(c)
    if c.get("coverage_note"):                      # a finding on a thinly covered gene: another variant could sit in the uncovered part
        headline += (f'<div class="gd-coverage" style="margin:-4px 0 10px;padding:8px 14px;background:#f4f5f7;border-left:4px solid #9aa4b1;border-radius:0 8px 8px 0;'
                     f'color:#41505f;font-size:.9em">{_e(c["coverage_note"])}</div>')
    if c.get("structural"):                         # present only when a copy-number or structural-variant file was read
        headline += _structural_block(c)
    headline += _ev.depth_dosage_html(c)            # ClinGen dosage sensitivity of a gene whose read depth suggests one copy; "" unless that optional pack is installed
    headline += _ev.condition_context_html(c)       # gene-disease context for a condition that reports a finding; "" unless an optional pack is installed
    rows = c.get("attention") or []
    all_other = c.get("other") or []
    other = [r for r in all_other if not r.get("deep_intronic")]
    n_deep = len(all_other) - len(other)
    table = ""
    if rows:
        table += (f'<p style="margin:10px 0 4px;color:#41505f"><strong>{len(rows)}</strong> variant{"s" if len(rows) != 1 else ""} '
                  f'to look at, strongest first.</p>' + _attention_table(rows, multi and len(c["genes"]) > 1)
                  + _ev.variant_context_html(rows))                  # CIViC and regional-constraint context for each pathogenic row; "" unless an optional pack is installed
    elif c["status"] in ("none_detected", "small_variants_only"):
        table += (f'<p style="color:#5b6673;margin:8px 0">{c["n_variants"]} small variant{"s" if c["n_variants"] != 1 else ""} '
                  f'read in {_e(", ".join(c["genes"]))}; none needs attention.</p>')
    if other:
        table += (f'<details class="print-open" style="margin:10px 0"><summary style="cursor:pointer;color:#2b5f8e">{len(other)} other variant'
                  f'{"s" if len(other) != 1 else ""} (benign or likely benign in ClinVar, or silent, intronic or untranslated)</summary>'
                  f'{_other_table(other)}</details>')
    if n_deep:
        table += (f'<p style="color:#8a94a3;font-size:.85em;margin:6px 0">A further {n_deep} intronic variant{"s" if n_deep != 1 else ""}, '
                  f'more than 50 bases from any exon and benign or unclassified in ClinVar, {"are" if n_deep != 1 else "is"} not listed here; '
                  f'{"they are" if n_deep != 1 else "it is"} in the gene_detection.json file saved beside this report.</p>')
    table += _mv.condition_html(c, build)          # experimental functional-assay scores for the listed variants; "" unless the optional MaveDB pack is installed and holds one
    legacy = any(r.get("legacy_exon") for r in rows + other)
    notes = [f"Transcript {_e(', '.join(f'{g} {t}' for g, t in c['transcripts'].items()))} (the standard MANE Select transcript)."]
    notes.extend(_ev.transcript_notes(c["transcripts"]))      # how each transcript compares with the installed MANE release; nothing unless that pack is installed
    if legacy:
        notes.append("Exon numbers count the transcript's exons; the traditional numbering, which skips exon 4, is shown in brackets.")
    minus = [g for g, st in (c.get("strands") or {}).items() if st < 0]
    if minus:
        notes.append(f"The Variant column shows the base the file holds on the GRCh38 plus strand; HGVS names are on the transcript's own strand, so for "
                     f"{', '.join(minus)} (a gene on the minus strand) the two are complements of each other.")
    else:
        notes.append("The Variant column shows the base the file holds on the GRCh38 plus strand; for these genes the HGVS names are on the same strand.")
    blind = "".join(f"<li>{_e(b['text'])}{_cite(b.get('pmids'))}</li>" for b in c.get("blind_spots", []))
    freq = c.get("frequency")
    freq_html = (f'<p class="gd-frequency" style="color:#41505f;font-size:.9em;margin:4px 0 0"><strong>How common.</strong> {_e(freq["text"])}'
                 f'{_cite(freq.get("pmids"))}</p>' if freq else "")
    return (f'<div class="gd-condition" id="cond-{_e(c["id"])}" data-condition="{_e(c["id"])}" style="margin:18px 0 0">'
            f'<h3 style="margin:0 0 4px">{_e(c["name"])}</h3>'
            f'<p style="color:#5b6673;font-size:.9em;margin:0">{_e(c["description"])}</p>{freq_html}{headline}{_genotype_block(c.get("genotype_findings") or [], c.get("cost"))}{table}'
            f'<div style="color:#8a94a3;font-size:.8em;margin-top:6px">{" ".join(notes)}</div>'
            + (f'<div class="anc-caveat" style="margin-top:8px"><strong>What this screen cannot see.</strong><ul style="margin:4px 0 0 18px">'
               f'{blind}</ul></div>' if blind else "") + "</div>")


def _collapse(block: str, c: dict) -> str:
    """With several conditions on the page, one with nothing to report folds to a single line (its result is also in the summary table above)."""
    return (f'<details class="gd-none" data-condition="{_e(c["id"])}" style="margin:12px 0;border:1px solid #edf0f3;border-radius:8px;padding:8px 14px">'
            f'<summary style="cursor:pointer;font-weight:600">{_e(c["name"])} <span style="font-weight:400;color:#5b6673">&mdash; {_e(_result_text(c))}</span></summary>'
            f"{block}</details>")


def _result_text(c: dict) -> str:
    """The headline, plus the limit a small-variant screen has when deletions or rearrangements can cause the condition (RC7 D-A-201)."""
    h = c.get("headline") or ""
    if c.get("status") == "small_variants_only" and "deletion" not in h.lower():
        h = f"{h} Small variants only: deletions and rearrangements were not assessed."
    return h


def _coverage_line(c: dict) -> str:
    """Every condition row says how much of its genes' coding exons the file covered at adequate depth, or that a variants-only file cannot
    show it (RC7 D-A-201: the original conditions printed a clean sentence with no coverage line)."""
    if c.get("coverage_note") or c.get("status") == "not_assessed":
        return ""                                   # the row already states its coverage
    cov = c.get("coverage") or {}
    if not cov:
        return ""
    if any(v.get("block_evidence") for v in cov.values()):
        text = ("Coding exons covered at adequate depth in this file: "
                + "; ".join(f"{g} {v.get('exon_fraction_adequate', 0.0):.0%}" for g, v in cov.items()) + ".")
    else:
        text = (f"This file records variants only, so how much of {', '.join(cov)} was read cannot be measured; a record in the gene is "
                "taken to mean the caller ran there.")
    return (f'<div class="gd-coverage" style="margin:-4px 0 10px;padding:8px 14px;background:#f4f5f7;border-left:4px solid #9aa4b1;'
            f'border-radius:0 8px 8px 0;color:#41505f;font-size:.9em">{_e(text)}</div>')


def clinvar_release_words(res: dict, genes=None) -> tuple[str, str]:
    """(the release the section names, a sentence for the per-gene records when they are from another release). RC7 D-A-206: one release
    everywhere, the screening table's when it was loaded; a result saved before that key existed keeps the snapshots' dates."""
    snaps = res.get("snapshots") or {}
    dates = sorted({s.get("release", "") for g, s in snaps.items() if (genes is None or g in genes) and s.get("release")})
    if "clinvar_release" not in res:
        return ", ".join(dates) or "unknown date", ""
    release = res.get("clinvar_release") or "release date not recorded"
    other = [d for d in dates if d != res.get("clinvar_release")]
    extra = ""
    if (res.get("screening_table") or {}).get("loaded") and other:
        extra = (f" A variant's classification comes from that release where it holds the record; the others, including the benign and uncertain "
                 f"records, come from the per-gene ClinVar records of {', '.join(other)}.")
    return release, extra


def build_gene_detection_html(res: dict | None) -> str:
    """The gene-detection section, or an empty string when the screen was never attempted (not a sequencing VCF)."""
    if not res:
        return ""
    if not res.get("available"):
        return (f'<section class="clinvar-section" id="condition-detection"><h2>Condition Detection <span class="pro-pill">Gene level</span></h2>'
                f'<div class="anc-caveat"><strong>Not run.</strong> {_e(res.get("reason", "not available"))}</div>'
                f'<div class="anc-caveat" style="margin-top:8px">{_e(res.get("negative_note", ""))}</div></section>')
    # the urologic conditions have their own section (report/urologic_detection_html.py); this section prints the original ones, unchanged
    conds = [c for c in res["conditions"].values() if c.get("section", "condition-detection") == "condition-detection"]
    if not conds:
        return ""
    multi = len(conds) > 1
    summary = ""
    if multi:
        rows = "".join(
            f'<tr><td><a href="#cond-{_e(c["id"])}">{_e(c["name"])}</a></td><td>{_e(_result_text(c))}</td>'
            f"<td>{c['n_pathogenic']}</td><td>{len(c['attention'])}</td></tr>" for c in conds)
        summary = ('<div style="overflow-x:auto"><table class="gd-table" style="border-collapse:collapse;width:100%;font-size:.88em;margin:8px 0">'
                   '<thead style="text-align:left;color:#41505f"><tr><th>Condition</th><th>Result</th><th>Pathogenic</th><th>To look at</th></tr></thead>'
                   f"<tbody>{rows}</tbody></table></div>")
    release, release_extra = clinvar_release_words(res)
    stale_note = release_extra
    if res.get("snapshot_stale"):
        stale_note += (" The ClinVar records behind this section are more than three months old; rebuild them with "
                      "tools/build_gene_detection_data.py before relying on a negative.")
    build = res.get("build")
    blocks = "".join(_collapse(_condition_block(c, multi, build), c) if multi and c["status"] in ("none_detected", "small_variants_only") else _condition_block(c, multi, build)
                     for c in conds)
    return f"""
<section class="clinvar-section" id="condition-detection">
<style>#condition-detection .gd-table th,#condition-detection .gd-table td{{padding:6px 9px 6px 0;vertical-align:top;
border-bottom:1px solid #edf0f3;text-align:left}}#condition-detection .gd-table th{{font-weight:600}}</style>
<h2>Condition Detection <span class="pro-pill">Gene level</span></h2>
<p class="anc-intro">
This section reads the genes behind each condition below directly from your sequencing file and lists every small variant the file carries
there, named on the standard transcript and matched to ClinVar (release of {_e(release)}). It is a deeper look at
genes the clinical-variants screen above also covers. <strong>Pathogenic?</strong> is TRUE only when ClinVar classifies a variant pathogenic
or likely pathogenic <em>and</em> the ClinVar record has two or more review stars. A pathogenic classification with fewer stars is shown and
labeled; it is never folded into a clean result.{_e(stale_note)}
</p>
{summary}{blocks}
<div class="anc-caveat" style="margin-top:14px"><strong>Assay scope: {_e(res.get('assay_scope', 'UNKNOWN'))}.</strong> {_e(res.get('assay_scope_note', ''))}</div>
<div style="background:#fff6e5;border-left:4px solid #d29922;border-radius:0 8px 8px 0;padding:12px 16px;margin:10px 0;line-height:1.55;
font-size:.92em">⚠️ <strong>{_e(res.get('negative_note', ''))}</strong></div>
</section>
"""
