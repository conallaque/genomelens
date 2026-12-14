# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Report section for the urologic gene screen: the conditions of the registry whose section is "urologic" (risk.gene_detection), grouped by category.

It is the same screen as the Condition Detection section (one transcript per gene, ClinVar-matched, a verdict flag per variant, genotype readings, what the
screen cannot see) and it reuses that section's blocks, so the two read alike. What is specific to this one:

* Conditions are grouped by the evidence framework's categories (structural, functional bladder, neuro-urologic, syndromic, stones, cancer predisposition).
* A condition whose causal alleles are mostly deletions never prints the clean sentence: its result line says deletions were not assessed.
* A clean result is printed only where the file shows the coding exons were covered at adequate depth (see risk.gene_detection.detect).
* Genes the framework studied but does not read as findings, and conditions a small-variant screen cannot read at all, are listed, so an absence is never mistaken
  for a clean result.
* No identifier from the code reaches the page.
"""
from __future__ import annotations

import json
from pathlib import Path

from report.gene_detection_html import (
    _STATUS_STYLE,
    _collapse,
    _condition_block,
    _e,
    clinvar_release_words,
)
from risk.clinical_variants import is_pathogenic_sig

SECTION = "urologic"
SECTION_ID = "urologic-detection"
DATA = Path(__file__).resolve().parent.parent / "data" / "urologic" / "section.json"

#: how a condition is ordered in the summary (lower first) and whether its block opens by default
_ORDER = {"pathogenic_detected": 0, "genotype_detected": 0, "carrier_detected": 1, "reading_only": 1, "limited_review": 2, "structural_call": 2, "not_assessed": 3,
          "small_variants_only": 4, "no_deletion_called": 5, "none_detected": 5}
_OPEN = {0, 1, 2}
_VALIDITY_WORDS = {"DEFINITIVE": "definitive", "STRONG": "strong", "MODERATE": "moderate", "LIMITED": "limited", "EMERGING": "emerging"}
_INH_WORDS = {"autosomal dominant": "dominant", "autosomal recessive": "recessive", "X-linked": "X-linked"}
_CATEGORY_ORDER = ("A", "B", "C", "D", "F", "G")


def _section_data() -> dict:
    try:
        return json.loads(DATA.read_text(encoding="utf-8"))
    except (OSError, ValueError):
        return {"category_names": {}, "not_assessed": [], "research_only": [], "see_also": []}


def _plain_reason(reasons: list, validity: str) -> str:
    """The pre-registered gate's reason in words a reader can follow."""
    text = " ".join(map(str, reasons or []))
    if "category E" in text:
        return "only common-variant associations are known, which never make a finding"
    if "stone, tubular or cancer feature" in text:
        if "feature bin is occasional" in text or "feature bin is rare" in text:
            return ("in the cohorts reviewed this feature occurs in fewer than three in ten carriers, below the threshold this screen set in advance for "
                    "reporting a finding; that is not a statement that the condition is unimportant")
        return "the stone, tubular or cancer feature is not documented often enough in a cited group of patients"
    if "neuro-urologic pair needs urinary involvement" in text or "urinary feature bin" in text:
        return "urinary involvement is not documented often enough in a cited group of patients"
    if "low-quality" in text:
        return "the evidence linking the gene to the condition is of low quality"
    if "below MODERATE" in text or validity in ("LIMITED", "EMERGING", "DISPUTED", "REFUTED"):
        return "the evidence linking the gene to the condition is not yet strong enough to report a finding"
    return "it does not meet the conditions for reporting a finding"


def _count_line(conds: list) -> str:
    def n(*statuses):
        return sum(1 for c in conds if c["status"] in statuses)
    genes = {g for c in conds for g in c["genes"]}
    found, carrier, review = n("pathogenic_detected", "genotype_detected"), n("carrier_detected", "reading_only"), n("limited_review")
    partial, thin = n("small_variants_only"), n("not_assessed")
    structural, clean_sv = n("structural_call"), n("no_deletion_called")
    parts = [f"{len(conds)} conditions read across {len(genes)} genes"]
    if found:
        parts.append(f"<strong>{found}</strong> with a finding")
    if carrier:
        parts.append(f"{carrier} carrier or reading only")
    if review:
        parts.append(f"{review} with a pathogenic classification of weaker review")
    if partial:
        parts.append(f"{partial} with no small variant found but deletions not assessed")
    if structural:
        parts.append(f"{structural} with a copy-number or structural call to review")
    if clean_sv:
        parts.append(f"{clean_sv} with no small variant and no deletion called")
    if thin:
        parts.append(f"{thin} read only in part or not read")
    return "; ".join(parts) + "."


def _summary_table(conds: list, names: dict) -> str:
    rows = ""
    for cat in _CATEGORY_ORDER:
        group = sorted((c for c in conds if c.get("category") == cat), key=lambda c: (_ORDER.get(c["status"], 3), c["name"]))
        if not group:
            continue
        rows += f'<tr><th colspan="4" style="padding-top:10px">{_e(names.get(cat, cat))}</th></tr>'
        for c in group:
            inh = _INH_WORDS.get(c["inheritance"], c["inheritance"])
            ev = _VALIDITY_WORDS.get(c.get("validity", ""), "")
            rows += (f'<tr><td><a href="#cond-{_e(c["id"])}">{_e(c["name"])}</a></td><td>{_e(inh)}{" · " + _e(ev) + " evidence" if ev else ""}</td>'
                     f'<td>{_e(c["headline"])}</td><td>{c["n_pathogenic"]}</td></tr>')
    return ('<div style="overflow-x:auto"><table class="gd-table" style="border-collapse:collapse;width:100%;font-size:.88em;margin:8px 0">'
            '<thead style="text-align:left;color:#41505f"><tr><th>Condition</th><th>Inheritance and evidence</th><th>Result</th><th>Pathogenic variants</th></tr></thead>'
            f"<tbody>{rows}</tbody></table></div>")


def _blocks(conds: list, names: dict, build: str | None = None) -> str:
    out = ""
    for cat in _CATEGORY_ORDER:
        group = sorted((c for c in conds if c.get("category") == cat), key=lambda c: (_ORDER.get(c["status"], 3), c["name"]))
        if not group:
            continue
        out += (f'<h3 style="margin:28px 0 8px;padding:7px 12px;background:#eef3f8;border-left:4px solid #2b5f8e;border-radius:4px;font-size:1.05em;'
                f'color:#1a2b3c">{_e(names.get(cat, cat))}</h3>')
        for c in group:
            block = _condition_block(c, True, build)          # the build lets the optional MaveDB scores match a GRCh38 allele; "" unless that pack is installed
            out += block if _ORDER.get(c["status"], 3) in _OPEN else _collapse(block, c)
    return out


def _coverage(res: dict, conds: list) -> str:
    """How much of each gene's coding exons the file vouches for, and at what depth. Whole-genome data can show where it did NOT look; a file that records
    variants only cannot, and the section says so instead of printing a table of zeros."""
    genes = sorted({g for c in conds for g in c["genes"]})
    cov = {g: (res.get("genes", {}).get(g) or {}).get("coverage") or {} for g in genes}
    if not genes or not any(v.get("block_evidence") for v in cov.values()):
        return ('<p style="color:#8a94a3;font-size:.88em;margin:10px 0">This file records variants only: it has no reference blocks or callable-region '
                "list, so how much of each gene was read cannot be measured. A record anywhere in a gene is taken to mean the caller ran there, "
                "which is weaker than measured coverage.</p>")
    need = min((c.get("min_exon_fraction") or 0.0) for c in conds) or 0.9
    rows = ""
    for g in genes:
        v = cov[g]
        adq, seen = v.get("exon_fraction_adequate", 0.0), v.get("exon_fraction_vouched", 0.0)
        verdict = ("read" if adq >= need else ("partly read" if seen > 0 else "not read"))
        color = {"read": "#2a7a5e", "partly read": "#b06a00", "not read": "#b3261e"}[verdict]
        rows += (f"<tr><td>{_e(g)}</td><td>{v.get('exon_bases_all', 0):,}</td><td>{adq:.0%}</td><td>{seen:.0%}</td>"
                 f'<td style="color:{color};font-weight:600">{verdict}</td></tr>')
    return ('<details class="print-open" style="margin:12px 0"><summary style="cursor:pointer;color:#2b5f8e">How much of each gene was read</summary>'
            f'<p style="color:#5b6673;font-size:.88em">Share of the coding exons covered at adequate depth (at least {int(need * 100)}% is needed before a clean result is '
            "printed) and share covered at any depth.</p>"
            '<div style="overflow-x:auto"><table class="gd-table" style="border-collapse:collapse;width:100%;font-size:.84em">'
            '<thead style="text-align:left;color:#41505f"><tr><th>Gene</th><th>Coding bases</th><th>At adequate depth</th><th>At any depth</th><th>Read?</th></tr></thead>'
            f"<tbody>{rows}</tbody></table></div></details>")


#: The whole-gene read-depth screen (`core.gene_depth`) that speaks to each region-deletion entry: the gene the deletion removes.
_DEPTH_GENE = {"uro_hnf1b_17q12": "HNF1B", "uro_wt1_wagr": "WT1"}


def _depth_line(entry: dict, depth: dict | None) -> str:
    """What the read depth over the gene a region deletion removes shows, printed under that entry when an alignment was attached (G3 W-02 / H-15); "" otherwise."""
    d = (depth or {}).get(_DEPTH_GENE.get(entry.get("id"), ""))
    if not d or d.get("state") == "not_assessable" or "ratio" not in d:
        return ""
    words = {"two_copies_consistent": "consistent with two copies: a deletion of this gene is not suggested",
             "one_copy_consistent": "consistent with one copy: a possible deletion, to confirm with a clinical deletion/duplication test",
             "three_copies_consistent": "consistent with three or more copies",
             "inconclusive": "between the bands that call one or two copies: no call"}[d["state"]]
    return (f'<li><strong>From the reads:</strong> read depth over {_e(d["gene"])} is {d["ratio"]:.2f} of its unique-sequence neighbors\', {words}. '
            f'A screen from read depth: it sees the loss of the whole gene or a region around it, not smaller events, and it is not a clinical result.</li>')


def _cannot_read(entries: list, depth: dict | None = None) -> str:
    if not entries:
        return ""
    items = ""
    for e in entries:
        why = "".join(f"<li>{_e(b['text'])}</li>" for b in e.get("blind_spots", [])) + _depth_line(e, depth)
        items += (f'<div style="margin:8px 0"><strong>{_e(e["name"])}</strong>'
                  f'<div style="color:#5b6673;font-size:.9em">{_e((e.get("description") or {}).get("text", ""))}</div>'
                  f'<ul style="margin:4px 0 0 18px;font-size:.9em">{why}</ul></div>')
    return ('<div class="anc-caveat" style="margin-top:14px"><strong>Conditions this screen cannot read.</strong> They are caused by deletions of whole '
            f"regions, which a screen of small variants does not see, so no result is printed for them.{items}</div>")


def _held(gene: str, res: dict, cv: dict | None) -> str:
    """RC7 H-16: what this file holds in a studied-but-not-read gene: the gene-detection reading where the gene has a transcript model, else
    the ClinVar screen's count of pathogenic or likely pathogenic variants in the gene. Research only."""
    g = (res.get("genes") or {}).get(gene)
    if g:
        n, p = g.get("n_variants", 0), g.get("n_pathogenic", 0)
        return (f"{n} small variant{'' if n == 1 else 's'} read in {gene}; "
                + ("none pathogenic" if not p else f"{p} pathogenic or likely pathogenic (two or more review stars)"))
    if cv and cv.get("available"):
        k = sum(1 for f in (cv.get("findings") or []) if f.get("gene") == gene and not f.get("is_vus") and is_pathogenic_sig(f.get("significance", "")))
        if not k:
            return f"no pathogenic or likely pathogenic variant in the ClinVar screen of {gene}"
        return f"{k} pathogenic or likely pathogenic variant{'' if k == 1 else 's'} in the ClinVar screen of {gene} (see Clinical Variants)"
    return "not read here: no transcript model and no ClinVar screen result for this file"


def _not_read(entries: list, res: dict | None = None, cv: dict | None = None) -> str:
    if not entries:
        return ""
    res = res or {}
    rows = "".join(
        f"<tr><td>{_e(r['gene'])}</td><td>{_e(r.get('name') or r['disease'])}</td><td>{_e(r.get('inheritance', ''))}</td>"
        f"<td>{_e(_VALIDITY_WORDS.get(r['validity'], r['validity'].lower()))}</td><td>{_e(_plain_reason(r.get('reasons'), r['validity']))}</td>"
        f"<td>{_e(_held(r['gene'], res, cv))}</td></tr>"
        for r in entries)
    return (f'<details class="print-open" style="margin:12px 0"><summary style="cursor:pointer;color:#2b5f8e">{len(entries)} gene-condition pairs studied but not read as findings</summary>'
            '<p style="color:#5b6673;font-size:.88em">A pathogenic variant in these genes is not headlined as the condition, because the evidence for the pair '
            "is too weak (the reason is in each row). The last column says what this file holds in each gene, as research only.</p>"
            '<div style="overflow-x:auto"><table class="gd-table" style="border-collapse:collapse;width:100%;font-size:.84em">'
            '<thead style="text-align:left;color:#41505f"><tr><th>Gene</th><th>Condition</th><th>Inheritance</th><th>Evidence</th><th>Why it is not read</th>'
            "<th>In this file</th></tr></thead>"
            f"<tbody>{rows}</tbody></table></div></details>")


def _see_also(entries: list, present: set) -> str:
    if not entries:
        return ""
    items = "".join((f'<li><a href="#cond-{_e(e["condition"])}">{_e(e["name"])}</a></li>' if e["condition"] in present else f'<li>{_e(e["name"])}</li>')
                    for e in entries)
    return ('<p style="margin:12px 0 4px;color:#41505f"><strong>Read elsewhere in this report.</strong> These conditions involve the kidney or urinary '
            f'tract and are covered by the Condition Detection section above.</p><ul style="margin:0 0 0 18px;font-size:.9em">{items}</ul>')


def build_urologic_detection_html(res: dict | None, clinical_variants: dict | None = None) -> str:
    """The urologic section, or an empty string when the screen was never attempted or no urologic condition was read."""
    if not res:
        return ""
    if not res.get("available"):
        return (f'<section class="clinvar-section" id="{SECTION_ID}"><h2>Urinary Tract Genetics <span class="pro-pill">Gene level</span></h2>'
                f'<div class="anc-caveat"><strong>Not run.</strong> {_e(res.get("reason", "not available"))}</div></section>')
    conds = [c for c in res["conditions"].values() if c.get("section") == SECTION]
    if not conds:
        return ""
    data = _section_data()
    names = data.get("category_names", {})
    genes = {g for c in conds for g in c["genes"]}
    release, stale = clinvar_release_words(res, genes)
    if res.get("snapshot_stale"):
        stale += " The ClinVar records behind this section are more than three months old; rebuild them before relying on a negative."
    present = {c["id"] for c in res["conditions"].values() if c.get("section") != SECTION}
    return f"""
<section class="clinvar-section" id="{SECTION_ID}">
<style>#{SECTION_ID} .gd-table th,#{SECTION_ID} .gd-table td{{padding:6px 9px 6px 0;vertical-align:top;
border-bottom:1px solid #edf0f3;text-align:left}}#{SECTION_ID} .gd-table th{{font-weight:600}}</style>
<h2>Urinary Tract Genetics <span class="pro-pill">Gene level</span></h2>
<p class="anc-intro">
This section reads the genes behind inherited conditions of the kidney and urinary tract directly from your sequencing file: how the kidneys, ureters
and bladder form, how the bladder works, nerve conditions that affect it, and syndromes in which the urinary tract is one feature. For each condition
it lists every small variant the file carries in the gene, named on the standard transcript and matched to ClinVar (release of
{_e(release)}). <strong>Pathogenic?</strong> is TRUE only when ClinVar classifies a variant pathogenic or likely pathogenic
<em>and</em> the record has two or more review stars. Each condition says what one copy or two copies of a variant mean for that condition. A clean result is printed
only where the file shows the coding exons were read at adequate depth, and never for a condition caused mostly by deletions.{_e(stale)}
</p>
<p style="color:#41505f;margin:6px 0">{_count_line(conds)}</p>
{_summary_table(conds, names)}{_coverage(res, conds)}{_blocks(conds, names, res.get("build"))}{_cannot_read(data.get("not_assessed", []), res.get("gene_depth"))}{_not_read(data.get("research_only", []), res, clinical_variants)}{_see_also(data.get("see_also", []), present)}
<div class="anc-caveat" style="margin-top:14px"><strong>Assay scope: {_e(res.get('assay_scope', 'UNKNOWN'))}.</strong> {_e(res.get('assay_scope_note', ''))}</div>
<div style="background:#fff6e5;border-left:4px solid #d29922;border-radius:0 8px 8px 0;padding:12px 16px;margin:10px 0;line-height:1.55;
font-size:.92em">⚠️ <strong>{_e(res.get('negative_note', ''))}</strong></div>
</section>
"""
