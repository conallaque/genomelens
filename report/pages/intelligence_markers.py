# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The "Biological intelligence markers" report section (`risk/intelligence_markers.py`).

Layer: L3 rendering. The caveat sits directly under the heading, in the report's disclaimer style. Each gene shows
its role, the conditions ClinVar ties to it, what this file shows, and what the GWAS Catalog holds nearby. A ClinVar
finding links to the Clinical Variants section, where it is counted; nothing here adds to a count or a headline.

The research-only cognitive-test score has its own block after the gene tables: the percentile sits beside the "not
clinically supported" caveat (the project's standing rule: the calculated value beside the caveat, never the caveat
alone), with the missing-variant share, the reference it is ranked against and the published accuracy by ancestry. It
has no tier, no IQ points and no price.
"""
from __future__ import annotations

from html import escape as _esc_raw
from typing import Any

from report.dosage import strand_estimate_of
from risk.clinvar_condition_names import condition_display
from risk.gene_detection.transcript import TYPE_OF
from risk.gene_rare_variants import NOT_A_FINDING, changes_the_protein
from risk.intelligence_markers import GROUP_TITLES


def _esc(v: Any) -> str:
    return _esc_raw(str(v if v is not None else ""), quote=True)


def _conditions_cell(g: dict) -> str:
    cv = g.get("clinvar") or {}
    n = int(cv.get("count") or 0)
    if not n:
        return "ClinVar lists no disease-causing variant in this gene."
    conds = "; ".join(_esc(c) for c in cv.get("conditions") or [])
    if n == 1:
        return "1 disease-causing variant listed" + (f", for: {conds}." if conds else ".")
    return f"{n:,} disease-causing variants listed" + (f", most often for: {conds}." if conds else ".")


def _plural(n: int, one: str, many: str) -> str:
    return f"{n:,} {one if n == 1 else many}"


def _reads_block(g: dict) -> str:
    """What the alignment itself shows in the gene: depth, and every ClinVar disease position read directly."""
    r = g.get("reads") or {}
    if r.get("error"):
        return f"<em>Reads:</em> {_esc(r['error'])}."
    out = []
    d = r.get("depth") or {}
    n, st = int(r.get("sites") or 0), r.get("states") or {}
    if d and not d.get("error") and not d.get("mean_usable_depth") and st.get("not_covered", 0) == n:
        return ("<em>Reads:</em> the alignment has no reads in this gene (a region-restricted alignment such as a "
                "slice, or no coverage), so nothing here was read.")
    if d.get("error"):
        out.append(_esc(d["error"]) + ".")
    elif d:
        out.append(f"about {d['mean_usable_depth']:g}x usable depth across the gene"
                   f"{' (sampled)' if d.get('sampled') else ''}, {d['well_mapped_frac']:.0%} of reads well mapped.")
    if not n:
        out.append("ClinVar lists no disease position here to read.")
    else:
        # every state that has a count, so the parts add up to the total; none printed as zero
        alt = int(st.get("alternate_observed") or 0)
        bits = [f"{alt:,} with the disease allele (below)"] if alt else []
        if st.get("screened_negative"):
            bits.append(f"{st['screened_negative']:,} without {'it' if alt else 'the disease allele'}")
        if st.get("not_assessable"):
            bits.append(f"{st['not_assessable']:,} not readable at this depth or mapping")
        if st.get("not_covered"):
            bits.append(f"{st['not_covered']:,} not covered by the reads")
        out.append(f"{_plural(n, 'ClinVar disease position', 'ClinVar disease positions')} checked: {', '.join(bits)}.")
    for o in r.get("observed") or []:
        out.append(f'<strong>The reads carry a disease allele:</strong> {_esc(o.get("condition"))} '
                   f'({_esc(o.get("significance"))}), chr{_esc(o.get("chrom"))}:{int(o.get("pos") or 0):,} '
                   f'{_esc(o.get("ref"))}&gt;{_esc(o.get("alt"))}; {_esc(o.get("reason"))}. Confirm with a clinical lab.')
    return "<em>Reads:</em> " + " ".join(out)


def _calls_block(g: dict, screen: str) -> str:
    """What the variant calls show: variants in the gene, and the ClinVar matches the screen already made."""
    out = []
    c = g.get("calls")
    if c is not None and c.get("contig_seen") is False:
        chrom = (g.get("span_grch38") or {}).get("chrom") or "?"
        return (f"<em>Calls:</em> this file has no chr{_esc(chrom)} records, so the calls say nothing about this "
                "gene.")
    if c is not None and (int(c["n"]) or screen != "ran"):
        out.append(f"{_plural(int(c['n']), 'variant', 'variants')} in the gene." if int(c["n"])
                   else "This file has no variant in the gene.")
    for f in g.get("findings") or []:
        stars = f.get("stars")
        out.append(f'<a href="#clinical-variants">{_esc(condition_display(f.get("condition"), f.get("gene")))}</a>: {_esc(f.get("significance"))}, '
                   f'{_esc(f.get("zygosity"))}' + (f", {int(stars)}&#9733;" if isinstance(stars, int) else "") + ".")
    if screen == "ran" and not g.get("findings"):
        out.append("No variant this file carries in the gene is classified disease-causing in ClinVar." if c is None
                   else "It is not classified disease-causing in ClinVar." if int(c["n"]) == 1
                   else "None of them is classified disease-causing in ClinVar." if c["n"]
                   else "This file has no variant in the gene, so there is nothing to compare with ClinVar.")
    w = g.get("watch") or {}
    if w:
        how = {"uncertain": "as of uncertain significance", "conflicting": "with conflicting classifications"}
        order = sorted(w, key=lambda k: (k not in how, list(how).index(k) if k in how else 0, k))
        kinds = [f"{w[k]:,} {how.get(k, 'as ' + _esc(k))}" for k in order]
        kinds[0] = kinds[0].replace(" ", " of the variants here ", 1)
        out.append(f'<a href="#clinical-variants">ClinVar lists {" and ".join(kinds)}</a> (not findings).')
    if not out:
        return ""
    return "<em>Calls:</em> " + " ".join(out)


# ── rare variants: every variant the file carries in the gene that gnomAD calls rare or has not seen (D28), listed and never added up ────

_REVEL_CUT, _SPLICE_CUT = 0.5, 0.5
#: the rules for a gene's list, in the section and only when a list is shown (the Ancient-DNA section does the same): the shared stylesheet, which every report mode embeds, is left alone, so no other output moves
_RARE_CSS = ('<style data-section-only="intelligence-rare">.im-rare-cell{font-size:12px;line-height:1.5;padding:.5em 1em 1em}'
             '.im-rare{margin:.4em 0 .9em;padding-left:1.3em}.im-rare li{margin:.3em 0;line-height:1.45}'
             # F2 (b), decided on the project's delegation 2026-11-27: the long lists fold on a screen and ALWAYS print open, so a PDF keeps every row
             '.im-rare-fold>summary{cursor:pointer;margin:.2em 0}'
             '@media print{.im-rare-fold::details-content{content-visibility:visible;display:block}.im-rare-fold>summary{list-style:none}'
             '.im-rare-fold>summary::-webkit-details-marker{display:none}}</style>\n')


def _frequency_pct(af: float) -> str:
    return f"{100 * af:.2g}%"


def _short(allele: str) -> str:
    return allele if len(allele) <= 24 else allele[:24] + "&hellip;"


def _consequence_sentence(c: dict | None) -> str:
    """What the variant does to the protein, as one sentence from the transcript model's own terms."""
    if not c:
        return "Its effect on the protein was not worked out."
    kind = str(c.get("type") or "")
    label = TYPE_OF.get(str(c.get("term") or ""), kind) or kind or "variant"
    label = label[:1].upper() + label[1:]           # not str.capitalize(): it would turn "3' UTR" into "3' utr"
    p, cc, loc = str(c.get("hgvs_p") or ""), str(c.get("hgvs_c") or ""), str(c.get("location") or "")
    out = f"{label} variant" if label != "Outside transcript" else "Outside the gene's main transcript"
    if p and p != "p.?":
        out += f", {_esc(p)}"
    if cc and label != "Outside transcript":
        out += f" ({_esc(cc)})" if p and p != "p.?" else f", {_esc(cc)}"
    if loc and label != "Outside transcript":
        out += f", in {_esc(loc)}"
    if c.get("splice_region") and kind not in ("splice", "splice region"):
        out += ", within the splice region"
    return out + "."


def _score_sentences(r: dict) -> list[str]:
    out = []
    am = r.get("alphamissense")
    if am:
        out.append(f"AlphaMissense {float(am['score']):.2f}, {_esc(am['words'])}.")
    if r.get("revel") is not None:
        v = float(r["revel"])
        out.append(f"REVEL {v:.2f}, {'predicted to damage the protein' if v >= _REVEL_CUT else 'not predicted to damage the protein'}.")
    if r.get("spliceai") is not None:
        v = float(r["spliceai"])
        out.append(f"SpliceAI {v:.2f}, {'predicted to change splicing' if v >= _SPLICE_CUT else 'not predicted to change splicing'}.")
    return out


def _clinvar_sentence(status: str) -> str:
    if status == "uncertain":
        return "ClinVar lists it as of uncertain significance."
    if status == "conflicting":
        return "ClinVar lists it with conflicting classifications."
    if status == "not listed":
        return "ClinVar does not list it as disease-causing, uncertain or conflicting."
    if status == "not listed as disease-causing":
        return "ClinVar does not list it as disease-causing."
    if status == "not checked":
        return ""                                   # said once for the section (`_rare_status`), not on every variant
    return f'<a href="#clinical-variants">ClinVar lists it as {_esc(status)}.</a>'


def _zygosity_word(r: dict, hemizygous: bool) -> str:
    """A male carries one X: a call on his X that reads homozygous is hemizygous."""
    z = str(r.get("zygosity") or "unknown")
    return "hemizygous" if hemizygous and z == "homozygous" else z


def _rare_sentence(r: dict, hemizygous: bool = False) -> str:
    g = r.get("gnomad") or {}
    if g.get("af") is not None:
        freq = f"Seen in {_frequency_pct(float(g['af']))} of gnomAD alleles."
    elif g.get("weak_absence"):
        freq = "Not found in gnomAD's table, which is thin for insertions and deletions, so this is weak evidence that it is rare."
    else:
        freq = "Not seen in gnomAD."
    head = f"<strong>chr{_esc(r['chrom'])}:{int(r['pos']):,} {_short(_esc(r['ref']))}&gt;{_short(_esc(r['alt']))},</strong> {_esc(_zygosity_word(r, hemizygous))}."
    return " ".join(s for s in (head, _consequence_sentence(r.get("consequence")), freq, *_score_sentences(r), _clinvar_sentence(str(r.get("clinvar") or "not checked"))) if s)


def _rare_status(rare_scan: dict | None) -> str:
    """The section-level sentence about the scan: why it did not run, or what it used."""
    if rare_scan is None:
        return ""
    if not rare_scan.get("available"):
        return f" Rare variants: not scanned, because {_esc(rare_scan.get('reason') or 'the scan could not run')}."
    used = ", ".join(_esc(t["name"]) for t in rare_scan.get("tables") or [])
    missing = [m for m in rare_scan.get("not_installed") or [] if m in ("REVEL", "SpliceAI")]
    refused = [r for r in rare_scan.get("refused_tables") or [] if r.get("name")]
    note = ""
    if missing:
        note += f" {' and '.join(_esc(m) for m in missing)} {'is' if len(missing) == 1 else 'are'} not installed here, so no score from {'it' if len(missing) == 1 else 'them'} is shown."
    if refused:
        note += "".join(f" {_esc(r['name'])} was not used in this run, because {_esc(r.get('why') or 'its table could not be used')}." for r in refused)
    if rare_scan.get("lifted_from"):
        note += (f" This file is on {_esc(rare_scan['lifted_from'].upper().replace('GRCH', 'GRCh'))} and the frequency table, the score tables and the gene models are on GRCh38, so each position was moved to GRCh38 to be looked up and its reference base was checked there; "
                 "the positions shown are the file's own, and a variant that could not be placed on GRCh38 with its reference base unchanged is not listed.")
    coverage = rare_scan.get("clinvar_coverage")
    if coverage == "none":
        note += " ClinVar was not checked for these variants, because the ClinVar screen did not run on this file or ran only on the two-record sample subset."
    elif coverage == "no_watch":
        note += (" The table of uncertain and conflicting ClinVar records is not installed here, so a variant ClinVar lists as uncertain or conflicting is not marked as one; "
                 "only the disease-causing ones were looked for.")
    scope = {"WES": " An exome file holds the protein-coding parts of a gene and little of its introns, so only variants in what was captured can be listed.",
             "PANEL": " A gene-panel file holds only the genes it was built for.", "VCF_EXCERPT": " This file is an excerpt of a callset, so only the variants it holds can be listed."}.get(str(rare_scan.get("assay_scope")), "")
    return (f" Rare variants: each gene below lists the variants this file carries there that gnomAD calls rare (a frequency of 1% or under) or has not seen, "
            f"with what each does to the protein and the scores of the tables used ({used}).{note}{scope} "
            "An insertion or deletion is looked up in gnomAD by its exact written form, and the table is thin for insertions and deletions in repeats and runs of one base, "
            "so those it has no record of are listed apart as weak evidence that they are rare, "
            f"unless they change the protein. {_esc(NOT_A_FINDING)}")


def _rare_parts(g: dict, rare_scan: dict | None, sex: str = "unknown") -> tuple[str, str]:
    """(what stays in the gene's 'In this file' cell, the list of rare variants that gets a full-width row under the gene). The cell is a fifth of the table's width and a gene can carry hundreds of rare
    variants, so the list is never put in it; the cell holds one short sentence. Both are empty when the scan did not run (the section says why once)."""
    if rare_scan is None or not rare_scan.get("available") or g.get("rare") is None:
        return "", ""
    r = g["rare"]
    if not r.get("scanned"):
        return f"<em>Rare variants:</em> not scanned in this gene, because {_esc(r.get('reason'))}.", ""
    rows = r.get("rare") or []
    if not rows:
        return "<em>Rare variants:</em> this file carries no variant in the gene that gnomAD calls rare or has not seen.", ""
    return "<em>Rare variants:</em> listed in the row under this one.", _rare_list(r, rows, bool(g.get("x_linked")) and sex == "male")


def _rare_block(g: dict, rare_scan: dict | None, sex: str = "unknown") -> str:
    """The rare variants this file carries in one gene as one block (the list, or the one sentence that says there is none or why it was not scanned); the table splits it with `_rare_parts`."""
    cell, listing_ = _rare_parts(g, rare_scan, sex)
    return listing_ or cell


def _rare_list(r: dict, rows: list[dict], hemizygous: bool = False) -> str:
    changes: list[dict] = []
    weak: list[dict] = []
    other: list[dict] = []
    for x in rows:
        (changes if changes_the_protein(x) else weak if (x.get("gnomad") or {}).get("weak_absence") else other).append(x)

    def listing(items: list[dict]) -> str:
        return "<ul class=\"im-rare\">" + "".join(f"<li>{_rare_sentence(x, hemizygous)}</li>" for x in items) + "</ul>"

    def block(*pieces: str) -> str:
        return "<div>" + "".join(pieces) + "</div>"
    # The second list is not headed "do not change the protein": it also holds a variant outside the gene's main transcript and one whose effect was not worked out,
    # neither of which is shown to leave the protein alone. Each sentence says what that variant is. An insertion or deletion that changes the protein stays in the first list, with
    # its own hedge in its sentence; one that does not, and that the table has no record of, is listed last as weak evidence of rarity.
    parts = [block("<em>Rare variants (research only; none is a finding):</em>")]
    if r.get("note"):
        parts.append(block(f"Effects on the protein are not named in this gene, because {_esc(r['note'])}."))
    if changes:
        parts.append(block(listing(changes)))
    # F2 (b): the heading, the note and the protein-changing list are never folded; the other two lists each fold on a screen under their own
    # heading (so the hedge words show while folded) and print open. "Other rare variants" heads its fold even when the gene has no first list
    # (Lane D's boundary, 2026-11-27): a fold needs a name, and the name is the list's own.
    if other:
        parts.append(block(_fold("<em>Other rare variants:</em>", listing(other))))
    if weak:
        parts.append(block(_fold("<em>Insertions and deletions that gnomAD's table has no record of (weak evidence that they are rare):</em>",
                                 listing(weak))))
    return "".join(parts)


def _fold(heading: str, body: str) -> str:
    """A list folded on a screen under its heading; print opens it (`_RARE_CSS`)."""
    return f'<details class="im-rare-fold"><summary>{heading}</summary>{body}</details>'


def _x_linked_line(sex: str) -> str:
    if sex == "male":
        return ("X-linked: a male has one copy, so a disease allele here would be his only copy and would show in most "
                "reads, at about half the usual depth.")
    if sex == "female":
        return "X-linked: a female has two copies, read like any other gene."
    return ("X-linked: this file's sex was not determined. A male has one copy (a disease allele would show in most "
            "reads, at about half the usual depth); a female has two.")


def _file_cell(g: dict, screen: str, sex: str = "unknown", rare_scan: dict | None = None) -> str:
    parts = []
    if g.get("x_linked"):
        parts.append(_x_linked_line(sex))
    if g.get("reads") is not None:
        parts.append(_reads_block(g))
    calls = _calls_block(g, screen)
    if calls:
        parts.append(calls)
    rare = _rare_parts(g, rare_scan, sex)[0]
    if rare:
        parts.append(rare)
    for r in g.get("database_rows") or []:
        name = f'{_esc(r.get("variant_name"))} ({_esc(r.get("rsid"))})'
        if r.get("unresolved"):
            parts.append(f"{name}: not interpretable here ({_esc(r.get('unresolved_reason'))}).")
        elif (est := strand_estimate_of(r)) is not None:   # E-181: the strand is not confirmed; an expected count, marked as one
            parts.append(f"{name}: genotype {_esc(r.get('genotype'))}, about {est['expected_copies']:.1f} copies of {_esc(r.get('risk_allele'))} "
                         f"(estimated: strand not confirmed; {est['copies_if_plus']:g} on the plus strand, {est['copies_if_other']:g} on the other, "
                         f"chance of the plus strand {float(est['p_plus']):.2f}; frequencies: {_esc(est.get('source') or 'not recorded')}).")
        else:
            n = r.get("risk_copies")
            copies = f"{n} cop{'y' if n == 1 else 'ies'} of {_esc(r.get('risk_allele'))}" if n is not None else ""
            parts.append(f"{name}: genotype {_esc(r.get('genotype'))}" + (f", {copies}" if copies else "") + ".")
    if g.get("note"):
        parts.append(f'<em>Not readable here:</em> {_esc(g["note"])} <a href="#hla-immune">See the HLA section.</a>'
                     if g.get("gene") == "HLA-DRB1" else f"<em>Note:</em> {_esc(g['note'])}")
    if not parts or (g.get("x_linked") and len(parts) == 1):
        parts.append("Not checked on this file.")
    return "<br>".join(parts)


def _num(v: Any) -> str:
    try:
        return f"{float(v):.3g}"
    except (TypeError, ValueError):
        return ""


def _readable_line(r: dict, mine: dict | None) -> str:
    """One readable result: the association as the GWAS Catalog records it, then this file's genotype."""
    eff = (mine or {}).get("effect_allele") or r.get("effect_allele_plus") or r.get("effect_allele")
    beta, lo, hi = _num(r.get("beta")), *(_num(x) for x in (r.get("ci") or [None, None])[:2])
    effect = ""
    if beta:
        word = {"decrease": " lower", "increase": " higher"}.get(str(r.get("beta_direction") or ""), "")
        unit = str(r.get("beta_unit") or "")
        effect = (f"; published effect {beta}{word} per {_esc(eff)} allele"
                  + (f" (95% CI {lo} to {hi})" if lo and hi else "")
                  + (f", as a {_esc(unit)}" if unit and unit != "unit" else ", in the study's own units"))
    if mine and mine.get("genotype"):
        k = mine.get("effect_copies")
        file_part = (f"This file: {_esc(mine['genotype'])}"
                     + (f", {k} cop{'y' if k == 1 else 'ies'} of {_esc(eff)}" if k is not None else "")
                     + f" (from the {_esc(mine.get('source'))}).")
    else:
        file_part = f"This file: not read, because {_esc((mine or {}).get('why') or 'it was not looked up')}."
    return (f"<strong>{_esc(r.get('rsid'))}</strong> ({_esc(eff)} allele): {_esc(r.get('first_author'))}, PMID "
            f"{_esc(r.get('pubmed_id'))}, p {_num(r.get('p_value'))}{effect}. {file_part}")


#: What every count in the common-variant cell counts. The cell names it in each branch, not only when the count is zero.
_GWAS_KIND = "genome-wide significant intelligence or cognitive-function result"

#: Why a result cannot be read from a genome, as a full clause about `{w}` (the results it applies to). The keys are the
#: builder's reasons (`tools/builders/build_intelligence_markers.gwas_summary`).
_UNREADABLE_CLAUSE = {
    "no effect allele recorded": "the GWAS Catalog records no effect allele for {w}",
    "strand cannot be settled from the letters": (
        "the strand of the effect allele cannot be settled for {w} (the site carries both that letter and its "
        "complement, as an A/T or C/G site does)"),
    "no single-base dbSNP record": "dbSNP holds no single-base record for {w}",
    "effect allele not registered in dbSNP": "dbSNP does not register the effect allele recorded for {w}",
}


def _which(k: int, total: int, negative: bool = True) -> str:
    """The results a reason applies to, as the object of a clause: "this result", "3 of the 5", and for all of them
    "either result" or "any of the 5 results" after a negative ("records no effect allele for both results" would read
    as "not for both"), "both results" or "all 5 results" otherwise."""
    if total == 1:
        return "this result"
    if k == total:
        if negative:
            return "either result" if k == 2 else f"any of the {k:,} results"
        return "both results" if k == 2 else f"all {k:,} results"
    return f"{k:,} of the {total:,}"


def _unreadable_clauses(reasons: dict, total: int) -> str:
    """Every reason as a clause, joined; a reason the page has no wording for is still a whole clause."""
    out = []
    for reason, k in reasons.items():
        tmpl = _UNREADABLE_CLAUSE.get(reason)       # every worded reason is a negative clause
        out.append(tmpl.format(w=_which(int(k), total)) if tmpl
                   else f"the builder recorded &ldquo;{_esc(reason)}&rdquo; for {_which(int(k), total, negative=False)}")
    return "; ".join(out) or "the reason was not recorded"


def _cannot_be_read(k: int) -> str:
    return ("It cannot be read from a genome" if k == 1 else "Neither can be read from a genome" if k == 2
            else "None of them can be read from a genome")


def _citations(results: list[dict]) -> str:
    """Each study once, with the results it reports: "Londono-Correa D, PMID 42062297, for rs683740 and rs1194323"."""
    if not results:
        return ""
    by: dict[tuple[str, str], list[str]] = {}
    for r in results:
        by.setdefault((str(r.get("first_author") or ""), str(r.get("pubmed_id") or "")), []).append(str(r.get("rsid")))
    parts = []
    for (author, pmid), rsids in sorted(by.items(), key=lambda kv: (kv[0][0].casefold(), kv[0][1])):
        who = ", ".join(x for x in (_esc(author), f"PMID {_esc(pmid)}" if pmid else "") if x) or "study not recorded"
        ids = [_esc(x) for x in rsids]
        parts.append(f"{who}, for {ids[0] if len(ids) == 1 else ', '.join(ids[:-1]) + ' and ' + ids[-1]}")
    n_studies = len(by)
    lead = "" if len(results) == 1 else (
        f"{'both' if len(results) == 2 else 'all'} in one study" if n_studies == 1 else f"from {n_studies:,} studies")
    return (f", {lead}: " if lead else ": ") + "; ".join(parts)


def _gwas_cell(g: dict) -> str:
    gw = g.get("gwas") or {}
    n = int(gw.get("n_genome_wide") or 0)
    if not n:
        return f"No {_GWAS_KIND} nearby."
    mine = {c["rsid"]: c for c in g.get("common_genotypes") or []}
    results = gw.get("results") or []
    readable = [r for r in results if r.get("readable")]
    unreadable = [r for r in results if not r.get("readable")]
    lines = [_readable_line(r, mine.get(r["rsid"])) for r in readable]
    head = f"{n:,} {_GWAS_KIND}{'s' if n != 1 else ''} nearby"
    k = n - len(readable)
    why = _unreadable_clauses(gw.get("reasons") or {}, k) if k else ""
    if not readable:
        return f"{head}{_citations(unreadable)}. {_cannot_be_read(k)}: {why}."
    if not k:
        return f"{head}:<br>" + "<br>".join(lines)
    other = "The other one" if k == 1 else f"The other {k:,}"
    return (f"{head}; {len(readable):,} can be read from a genome:<br>" + "<br>".join(lines)
            + f"<br>{other}{_citations(unreadable)}. {_cannot_be_read(k)}: {why}.")


def _accession(acc: Any) -> str:
    """The UniProt accession, linked to its entry and set in the text face: in a monospace fallback face such as Courier,
    the letter O that opens accessions such as O15409 reads as a zero (the project's screenshot, 2026-11-25). The text stays
    the accession, so it copies as is."""
    a = _esc(acc)
    return (f'<a class="im-acc" href="https://www.uniprot.org/uniprotkb/{a}/entry" target="_blank" rel="noopener">'
            f"UniProt {a}</a>")


def _table(genes: list[dict], screen: str, sex: str = "unknown", rare_scan: dict | None = None) -> str:
    def row(g: dict) -> str:
        listing_ = _rare_parts(g, rare_scan, sex)[1]
        under = f'<tr class="im-rare-row"><td colspan="5" class="im-rare-cell">{listing_}</td></tr>' if listing_ else ""
        return (f'<tr><td><strong>{_esc(g["gene"])}</strong><br>{_accession(g["uniprot"])}</td>'
                f'<td class="sum-cell">{_esc(g["role"])}</td>'
                f'<td class="sum-cell">{_conditions_cell(g)}</td>'
                f'<td class="sum-cell">{_file_cell(g, screen, sex, rare_scan)}</td>'
                f'<td class="sum-cell">{_gwas_cell(g)}</td></tr>{under}')
    rows = "".join(row(g) for g in genes)
    return ('<div class="tbl-wrap"><table class="snp-tbl"><thead><tr><th>Gene</th><th>What it does</th>'
            '<th>Conditions ClinVar ties to it</th><th>In this file</th><th>Common variants nearby</th></tr></thead>'
            f"<tbody>{rows}</tbody></table></div>")


def _ordinal(n: int) -> str:
    return f"{n}{'th' if 10 <= n % 100 <= 20 else {1: 'st', 2: 'nd', 3: 'rd'}.get(n % 10, 'th')}"


#: Under this share of homozygous-reference sites among the variants scored by coordinate, the callset is taken to hold
#: variant sites only (a judgment call, like the module's 1.5x dose-ratio gate, which this does not replace). For common
#: HapMap3 variants a random sample would hold a large share of them.
HOM_REF_MIN_SHARE = 0.05


def _hom_ref_line(rs: dict, r: dict) -> str:
    """How many scored sites are homozygous reference, and the bias warning when almost none are."""
    if rs.get("scoring_path") != "coordinate" or r.get("n_hom_reference") is None:
        return ""
    used, hom = int(r.get("n_variants_used") or 0), int(r.get("n_hom_reference") or 0)
    line = (f'<div><span class="prs-lab">Homozygous-reference sites scored:</span> {hom:,} of {used:,} variants '
            "used</div>")
    if used and hom / used < HOM_REF_MIN_SHARE:
        line += ('<div class="prs-lowconf"><strong>Likely biased:</strong> this file records almost only the sites '
                 "where it differs from the reference, so a site where the person carries two reference letters cannot "
                 "be scored. The variants that remain are not a random sample of the score, and the percentile can sit "
                 "far from the true one in either direction. A whole-genome gVCF with reference blocks would read "
                 "them all.</div>")
    return line


_NOT_SUPPORTED = ("Not clinically supported. This is a research score for one cognitive test, not an intelligence "
                  "test result: it is not placed on any intelligence scale, predicts little about any one person, and is not "
                  "used in any headline or price.")


def research_score_html(rs: dict | None) -> str:
    """The research-only cognitive-test score: the value beside the caveat, or the reason it was withheld."""
    if not rs:
        return ""
    r = rs.get("result") or {}
    cov = r.get("coverage") or {}
    total = int(cov.get("total") or rs.get("variants_number") or 0)
    missing = int(cov.get("missing") or 0)
    if r.get("status") == "computed":
        pct = float(r["percentile"])
        value = (f'<div class="prs-details"><div><span class="prs-lab">Calculated:</span> <strong>'
                 f'{_ordinal(round(pct))} percentile</strong> (z {float(r.get("z_score") or 0):+.2f})</div>'
                 f'<div><span class="prs-lab">Missing variants:</span> {missing:,} of {total:,} '
                 f'({100.0 * missing / max(total, 1):.1f}%), scored by {_esc(rs.get("scoring_path") or "?")}</div>'
                 f'<div><span class="prs-lab">Ranked against:</span> the distribution this score would have in a '
                 f'European population, computed from European allele frequencies ({int(rs.get("variants_with_frequency") or 0):,} '
                 f'of {int(rs.get("variants_in_file") or 0):,} variants have one; the rest use the program\'s 0.30 '
                 f'default). It is not a measured reference cohort.</div>{_hom_ref_line(rs, r)}</div>')
    else:
        value = (f'<div class="prs-details"><div><span class="prs-lab">Calculated:</span> not computed '
                 f'({_esc(str(r.get("status") or "unknown").replace("_", " "))}): {_esc(r.get("reason"))}</div>'
                 + (f'<div><span class="prs-lab">Missing variants:</span> {missing:,} of {total:,}</div>' if total else "")
                 + "</div>")
    perf = rs.get("performance") or []
    rows = "".join(f'<tr><td>{_esc(p["group"])}</td><td>{int(p["n"]):,}</td><td>{float(p["partial_r"]):.2f} '
                   f'({float(p["ci"][0]):.2f} to {float(p["ci"][1]):.2f})</td></tr>' for p in perf)
    first = perf[0] if perf else None
    explained = (f" In the held-out {_esc(first['group'].replace(', held out', ''))} group the published partial "
                 f"correlation is {float(first['partial_r']):.2f}; squared (derived here), that is about "
                 f"{100 * float(first['partial_r']) ** 2:.1f}% of the variation in the test score that is left after the "
                 "study's adjustments (sex, age and others)." if first else "")
    return (f'<h3>Research only: {_esc(rs.get("label"))}</h3>\n'
            f'<div class="disc"><strong>{_esc(_NOT_SUPPORTED.split(". ")[0])}.</strong> '
            f'{_esc(_NOT_SUPPORTED.partition(". ")[2])}</div>\n{value}\n'
            f'<p class="apoe-note">{_esc(rs.get("pgs_id"))}: {_esc(rs.get("trait_reported"))}, '
            f'{_esc(rs.get("publication"))} (PMID {_esc(rs.get("pmid"))}), {_esc(rs.get("method"))}, '
            f'{int(rs.get("variants_number") or 0):,} variants, trained on {_esc(rs.get("training"))}.{explained} '
            "Ancestry: the training data are all European. The table gives the published accuracy in each UK Biobank "
            "ancestry group: it is lower than in the held-out group in some groups and about the same in others, and the "
            "smaller groups' intervals are wide. How to calibrate a percentile for other ancestries is an open decision, "
            "so none is applied. No published "
            "study converts this score into points on an intelligence scale, and none is applied here.</p>\n"
            '<div class="tbl-wrap"><table class="snp-tbl"><thead><tr><th>UK Biobank test group</th><th>People</th>'
            f'<th>Partial correlation (95% CI)</th></tr></thead><tbody>{rows}</tbody></table></div>\n'
            f'<p class="apoe-note">Accuracy: {_esc(rs.get("performance_source"))}.</p>\n')


def build_intelligence_markers_html(result: dict | None) -> str:
    """The section, or '' when the analysis did not run."""
    if not result or not result.get("available"):
        return ""
    screen = result.get("screen", "")
    first, _, rest = str(result.get("caveat", "")).partition(". ")
    caveat = f"<strong>{_esc(first)}.</strong> {_esc(rest)}" if rest else f"<strong>{_esc(first)}</strong>"
    reads = result.get("reads") or {}
    if reads.get("available"):
        build = str(reads.get("build") or "").replace("grch", "GRCh")
        status = (f"Reads: this file's alignment was read directly at every ClinVar disease position in these genes"
                  f"{' (' + _esc(build) + ' positions)' if build else ''}; {_esc(reads.get('rule'))}.")
        if reads.get("identity") == "inconclusive":
            status += (" The alignment could not be confirmed as the same person as the variant calls (too few "
                       "overlapping sites), so read the reads with that caveat.")
    else:
        status = f"Reads: not checked, because {_esc(reads.get('reason') or 'no alignment was given')}."
    if screen == "ran":
        status += (f" Calls: screened against ClinVar ({_esc(result.get('clinvar_date') or 'release date not recorded')})"
                   f"{'; ' + _esc((result.get('calls') or {}).get('note')) if (result.get('calls') or {}).get('available') else ''}. "
                   f"{_esc(result.get('screen_note'))}")
    else:
        status += " " + _esc(result.get("screen_note"))
    status = (status + _rare_status(result.get("rare_scan"))).strip()
    groups = "".join(
        f"<h3>{_esc(title)}</h3>" + _table([g for g in result["genes"] if g.get("group") == key], screen,
                                           str(result.get("sex") or "unknown"), result.get("rare_scan"))
        for key, title in GROUP_TITLES.items())
    src = result.get("sources") or {}
    foot = (f"Roles: {_esc(src.get('roles'))}. ClinVar: {_esc(src.get('clinvar'))}. Common variants: GWAS Catalog, "
            f"queried {_esc(src.get('gwas_catalog_queried'))}; a result counts when {_esc(src.get('gwas_rule'))}. "
            "&ldquo;Nearby&rdquo; is the GWAS Catalog's mapped gene, which is assigned by distance, not by cause. "
            "A published effect is shown as the Catalog records it, for one variant in one study; effects are not "
            "added up or converted, and each is a small average difference in a population, not a prediction for a "
            "person. "
            "Not priced: this section carries no economic value.")
    neg = result.get("negative_disclaimer") or ""
    rare_scan = result.get("rare_scan")
    style = _RARE_CSS if rare_scan and rare_scan.get("available") and any(((g.get("rare") or {}).get("rare")) for g in result["genes"]) else ""
    return (f'<section class="im-section" id="intelligence-markers">\n{style}<h2>{_esc(result.get("title"))}</h2>\n'
            f'<div class="disc">{caveat}</div>\n<p class="apoe-note">{status}</p>\n{groups}\n'
            f'{research_score_html(result.get("research_score"))}'
            f'<p class="apoe-note">{foot}</p>\n'
            + (f'<p class="apoe-note">{_esc(neg)}</p>\n' if neg else "") + "</section>\n")
