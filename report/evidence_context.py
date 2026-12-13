# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Gene-level context lines from the optional evidence packs, as the report pages print them (`core/evidence_packs.py`).

Layer: report. Every function returns "" (or an empty list) when the pack it reads is not installed, so a page written without the packs is exactly the page that was
written before they existed (`tests/unit/test_evidence_packs_not_installed.py`). Nothing is stored: the lines are looked up when the page is written, and no key is
added to any result the screens produce.

WHAT THE LINES ARE. A curated resource's statement about a GENE, with its source: ClinGen's dosage-sensitivity scores beside the genes a structural call touches, ClinGen's,
Gene2Phenotype's and GenCC's gene-disease entries beside a gene that already has a reported finding, and MANE's status of the transcript a page names. They are labeled as
context. They never classify a variant or an event, never change a status or a headline, and carry no economic value.
"""
from __future__ import annotations

import html as _html

from core import evidence_packs as EP

#: the gene-detection statuses that report a finding in the gene; the gene-disease context lines appear for these and not for a clean or unassessed condition
FINDING_STATUSES = ("pathogenic_detected", "genotype_detected", "carrier_detected", "limited_review")
#: how many entries of one resource a line lists before it says how many more there are
SHOW = 3
_STYLE = ("margin:6px 0 0;padding:6px 12px;background:#f6f8fb;border-left:4px solid #b8c7d9;border-radius:0 8px 8px 0;color:#41505f;font-size:.85em")
_SOURCE_STYLE = "margin-top:4px;color:#7a8594;font-size:.9em"
_CONTEXT_NOTE = "context about the gene from an optional local pack, not a classification of any variant or event in this file"


def _e(x) -> str:
    return _html.escape("" if x is None else str(x), quote=True)


def _words(s: str) -> str:
    return str(s or "").replace("_", " ").strip()


def _more(n_total: int) -> str:
    return f"; and {n_total - SHOW} more" if n_total > SHOW else ""


# ── sources ──────────────────────────────────────────────────────────────────────────────────────────────────────────────────────────────

def source_html(packs) -> str:
    """One source line naming each installed pack in `packs` with its attribution and the papers it asks to be cited. "" when none is installed."""
    parts: list[str] = []
    cited: set[str] = set()
    for pack in packs:
        info = EP.pack_info(pack)
        if info is None:
            continue
        kind = "clingen" if pack.startswith("clingen") else pack
        text = _e(info["attribution"]) + "."
        if kind not in cited:
            cited.add(kind)
            text += " " + _e(EP.CITATIONS[kind])
        parts.append(text)
    return f'<div class="ev-source" style="{_SOURCE_STYLE}">Source: {" ".join(parts)}</div>' if parts else ""


# ── dosage sensitivity beside structural calls ──────────────────────────────────────────────────────────────────────────────────────────

def _dosage_item(gene: str, direction: str | None) -> str:
    row = EP.dosage_for(gene)
    if row is None:
        return f"<li><strong>{_e(gene)}</strong>: ClinGen has no dosage-sensitivity curation of this gene in the installed file.</li>"
    hi = f"haploinsufficiency score {_e(row['hi_score'])} ({_e(EP.score_text(row['hi_score'], row['hi_text']))})"
    ts = f"triplosensitivity score {_e(row['ts_score'])} ({_e(EP.score_text(row['ts_score'], row['ts_text']))})"
    # a loss is read against haploinsufficiency and a gain against triplosensitivity; a breakend or an event whose direction is not known shows both
    shown = hi if direction == "loss" else ts if direction == "gain" else f"{hi}; {ts}"
    when = f"; evaluated {_e(row['evaluated'])}" if row.get("evaluated") else ""
    return f"<li><strong>{_e(gene)}</strong>: ClinGen {shown}{when}</li>"


def dosage_html(events) -> str:
    """ClinGen dosage sensitivity for the genes of structural events (dicts with `gene` and `direction`, as the condition screens and the ACMG page's hits carry them),
    one line per gene and direction. "" when the pack is not installed or there are no events."""
    if EP.pack_info("clingen_dosage") is None:
        return ""
    seen: list[tuple[str, str | None]] = []
    for e in events or ():
        key = (str(e.get("gene") or ""), e.get("direction"))
        if key[0] and key not in seen:
            seen.append(key)
    if not seen:
        return ""
    items = "".join(_dosage_item(g, d) for g, d in seen)
    return (f'<div class="ev-pack ev-dosage" style="{_STYLE}"><strong>ClinGen dosage sensitivity</strong> ({_CONTEXT_NOTE})'
            f'<ul style="margin:3px 0 0 18px">{items}</ul>{source_html(("clingen_dosage",))}</div>')


def depth_dosage_html(c: dict) -> str:
    """ClinGen dosage sensitivity for a gene whose whole-gene read depth is consistent with one copy (`c["gene_depth"]`, `risk/gene_detection/sv.py::depth_status`): a loss, so the
    haploinsufficiency score. "" unless the pack is installed and a screened gene reads one copy."""
    depth = c.get("gene_depth") or {}
    events = [{"gene": g, "direction": "loss"} for g in (c.get("genes") or ()) if (depth.get(g) or {}).get("state") == "one_copy_consistent"]
    return dosage_html(events)


# ── gene-disease context beside a finding ────────────────────────────────────────────────────────────────────────────────────────────────

def _validity_line(e: dict) -> str:
    moi = EP.MOI_WORDS.get(e.get("moi", ""), e.get("moi", ""))
    bits = [b for b in (moi, f"evaluated {e['date']}" if e.get("date") else "") if b]
    return f"{_e(e['classification'])}: {_e(e['disease'])}" + (f" ({_e('; '.join(bits))})" if bits else "")


def _g2p_line(e: dict) -> str:
    bits = [f"allelic requirement: {_words(e['allelic_requirement'])}" if e.get("allelic_requirement") else "",
            f"mutation consequence: {_words(e['variant_consequence'])}" if e.get("variant_consequence") else "",
            f"mechanism: {_words(e['molecular_mechanism'])}" if e.get("molecular_mechanism") else ""]
    return f"{_e(_words(e['confidence']))}: {_e(e['disease'])} ({_e('; '.join(b for b in bits if b))})"


def _scope_note(gene: str, rows: list[dict]) -> str:
    """One sentence when some of a gene's entries come from the earlier ClinGen file, which holds only Definitive, Strong and Moderate curations (and Limited recessive ones):
    a weaker or disputed curation of the gene may then be missing from the list."""
    earlier = EP.validity_dates()[1]
    if not any(r.get("snapshot") == earlier for r in rows):
        return ""
    return (f" The ClinGen file of {_e(earlier)} behind some of these entries lists only Definitive, Strong and Moderate curations and Limited recessive ones, so a weaker "
            f"or disputed curation of {_e(gene)} may not appear.")


def _validity_block(gene: str) -> str:
    rows = EP.validity_for(gene)
    if not rows:
        return ""
    return (f"<div><strong>ClinGen gene-disease validity</strong> for {_e(gene)}: " + "; ".join(_validity_line(r) for r in rows[:SHOW]) + _more(len(rows)) + "."
            + _scope_note(gene, rows) + "</div>")


def _g2p_block(gene: str) -> str:
    rows = EP.g2p_for(gene)
    if not rows:
        return ""
    return (f"<div><strong>Gene2Phenotype</strong> for {_e(gene)}: " + "; ".join(_g2p_line(r) for r in rows[:SHOW]) + _more(len(rows)) + ".</div>")


#: how many submitters one classification names before the line says how many more there are
SHOW_SUBMITTERS = 4


def _gencc_line(e: dict) -> str:
    parts = []
    for c in e["classifications"]:
        names = c["submitters"]
        who = "; ".join(_e(n) for n in names[:SHOW_SUBMITTERS]) + (f"; and {len(names) - SHOW_SUBMITTERS} more" if len(names) > SHOW_SUBMITTERS else "")
        n = len(names)
        parts.append(f"{_e(c['classification'])} ({n} submitter{'s' if n != 1 else ''}" + (f": {who}" if who else "") + ")")
    moi = f" ({_e(', '.join(e['moi']))})" if e.get("moi") else ""
    return f"{_e(e['disease'])}{moi}: " + ", ".join(parts)


def _gencc_block(gene: str) -> str:
    rows = EP.gencc_for(gene)
    if not rows:
        return ""
    return (f"<div><strong>GenCC</strong> for {_e(gene)}: " + "; ".join(_gencc_line(r) for r in rows[:SHOW]) + _more(len(rows)) + ".</div>")


def _context_packs(genes) -> list[str]:
    """The packs that have something to say about at least one of the genes, in a fixed order, for the source line."""
    used = []
    if any(EP.validity_for(g) for g in genes):
        used.append("clingen_validity")
    if any(EP.g2p_for(g) for g in genes):
        used.append("g2p")
    if any(EP.gencc_for(g) for g in genes):
        used.append("gencc")
    return used


def finding_context_html(gene: str) -> str:
    """The gene-disease context under one finding on the ClinVar page: ClinGen's validity curations, Gene2Phenotype's entries and GenCC's classifications for its gene. "" when
    no such pack is installed or none lists the gene. (The page's source line is `finding_sources_html`, once.)"""
    body = _validity_block(gene) + _g2p_block(gene) + _gencc_block(gene)
    if not body:
        return ""
    return f'<div class="ev-pack ev-finding" style="margin-top:5px;color:#5b6673;font-size:.8em;line-height:1.45">{body}</div>'


def finding_sources_html(genes) -> str:
    """One source paragraph for a page's finding context lines: the packs that supplied a line for at least one of `genes`. "" when none did."""
    packs = _context_packs(list(genes))
    return f'<div class="ev-pack ev-sources" style="margin:8px 0 0;font-size:.85em">{source_html(packs)}</div>' if packs else ""


def condition_context_html(c: dict) -> str:
    """The gene-disease context of a gene-detection condition that reports a finding: ClinGen's validity for each gene and the condition's disease (the match the screen
    already made, `c["clingen"]`), Gene2Phenotype's entries and GenCC's classifications for each gene. "" for a condition with no finding, or when no such pack is installed."""
    if c.get("status") not in FINDING_STATUSES:
        return ""
    genes = list(c.get("genes") or ())
    lines: list[str] = []
    used: list[str] = []
    if EP.installed("clingen_validity"):
        for g in genes:
            st = (c.get("clingen") or {}).get(g) or {}
            state = st.get("state")
            if state == "matched":
                one = _validity_line({"classification": st.get("classification"), "disease": st.get("disease"), "moi": st.get("moi"), "date": st.get("date")})
                panel = f"; expert panel: {_e(st['gcep'])}" if st.get("gcep") else ""
                lines.append(f"<div><strong>ClinGen gene-disease validity</strong> for {_e(g)}: {one}{panel}.</div>")
            elif state == "not_curated":
                lines.append(f"<div>ClinGen has no gene-disease validity curation of {_e(g)}.</div>")
            elif state == "not_curated_for_this_disease":
                other = "; ".join(_e(o) for o in (st.get("other_curations") or ())[:SHOW])
                lines.append(f"<div>ClinGen has curated {_e(g)} for other diseases only: {other}.</div>")
            else:
                continue                         # "not_synced" or no entry: the screen has no match to show, so nothing is said
            if "clingen_validity" not in used:
                used.append("clingen_validity")
    for pack, block_of in (("g2p", _g2p_block), ("gencc", _gencc_block)):
        if EP.installed(pack):
            for g in genes:
                block = block_of(g)
                if block:
                    lines.append(block)
                    if pack not in used:
                        used.append(pack)
    if not lines:
        return ""
    return (f'<div class="ev-pack ev-condition" style="{_STYLE}"><strong>Gene-disease context</strong> ({_CONTEXT_NOTE}){"".join(lines)}{source_html(used)}</div>')


# ── MANE beside the transcript a page names ─────────────────────────────────────────────────────────────────────────────────────────────

def transcript_notes(transcripts: dict) -> list[str]:
    """Sentences (HTML-escaped) saying how each transcript a page names compares with MANE; [] when the MANE pack is not installed or lists none of the genes."""
    out: list[str] = []
    for gene, tx in (transcripts or {}).items():
        chk = EP.mane_check(gene, tx)
        if chk is None:
            continue
        sel = chk["select"]
        ens = f" (Ensembl {chk['ensembl']})" if chk["ensembl"] else ""
        if chk["state"] == "select":
            text = f"{gene} {tx} is the MANE Select transcript{ens}"
        elif chk["state"] == "plus_clinical":
            text = f"{gene} {tx} is a MANE Plus Clinical transcript; the MANE Select transcript is {sel}{ens}"
        elif sel:
            text = (f"{chk['release']} lists {sel}{ens} as the MANE Select transcript of {gene}; the transcript named here, {tx}, is not it, so for {gene} the sentence above "
                    "that calls this the standard MANE Select transcript does not hold in this release")
        else:
            text = f"{chk['release']} lists no MANE Select transcript for {gene}, so {tx} is not MANE"
        extra = [p for p in chk["plus_clinical"] if p != tx]
        if extra:
            text += f"; MANE Plus Clinical transcripts for {gene}: {', '.join(extra)}"
        out.append(_e(text) + ".")
    if not out:
        return []
    info = EP.pack_info("mane")
    return [f"MANE check ({_e(info['version'])}): " + " ".join(out) + f" Source: {_e(info['attribution'])}. {_e(EP.CITATIONS['mane'])}"]
