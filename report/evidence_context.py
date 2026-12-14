# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Gene-level and variant-level context lines from the optional evidence packs, as the report pages print them (`core/evidence_packs.py`).

Layer: report. Every function returns "" (or an empty list) when the pack it reads is not installed, so a page written without the packs is exactly the page that was
written before they existed (`tests/unit/test_evidence_packs_not_installed.py`). Nothing is stored: the lines are looked up when the page is written, and no key is
added to any result the screens produce.

WHAT THE LINES ARE. A curated resource's statement about a GENE, with its source: ClinGen's dosage-sensitivity scores beside the genes a structural call touches, ClinGen's,
Gene2Phenotype's and GenCC's gene-disease entries and ClinGen's clinical-actionability score beside a gene that already has a reported finding, and MANE's status of the
transcript a page names. Three packs speak about a VARIANT: CIViC's predisposing evidence items for a variant a page already reports as pathogenic (matched by gene and exact protein
change), the regional missense constraint of the part of the protein it sits in (matched by transcript and amino-acid position), and a separate section for CIViC's germline
evidence about the variants READ IN THIS FILE: a drug-response (cancer-treatment) item for a variant the gene screen read, matched by exact protein change, or by class when it is a variant the screen reports as pathogenic for the person ("Mutation"; "Loss-of-function" for a frameshift, stop gain or canonical splice-site variant only), and predisposing and
drug-response items for a variant CIViC names by its dbSNP number, matched against the file's own genotype at that number. They are labeled as context. They never classify a
variant or an event, never change a status or a headline, carry no economic value, and say nothing about what to do: the actionability pack holds a score and a link, and a
drug-response item prints its drug names, level, disease and citation and then a pointer to the guideline (`core/pgx_display_policy.py` words it), never the evidence statement
and never what the variant does for or against the drug.
"""
from __future__ import annotations

import html as _html
import re

from core import evidence_packs as EP
from core import pgx_display_policy as _policy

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
    for pack in dict.fromkeys(packs):
        info = EP.pack_info(pack)
        if info is None:
            continue
        kind = "clingen" if pack.startswith(("clingen", "actionability")) else pack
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


def _safe_href(url: str) -> str:
    """A link from a pack only when it is an https address on the resource's own host (the packs keep no other)."""
    return url if EP._safe_link(url) == url and url else ""


def _actionability_line(e: dict) -> str:
    """One clinical-actionability topic: its context, disease, ClinGen's overall score as given (the highest one when the topic carries several), the release date and ClinGen's
    own record address. Nothing about what to do is held, so nothing is printed."""
    n = e["n_scored"]
    bits = [f"overall score {_e(e['overall'])} (ClinGen's notation" + (f"; the highest of the {n} scores the topic carries" if n > 1 else "") + ")"]
    if e.get("release_date"):
        bits.append(f"released {_e(e['release_date'])}")
    href = _safe_href(e.get("link", ""))
    if href:
        bits.append(f'<a href="{_e(href)}" rel="noopener">ClinGen record {_e(e["doc_id"])}</a>')
    return f"{_e(e['context'].lower())} context, {_e(e['disease'])}: " + "; ".join(bits)


def _actionability_block(gene: str) -> str:
    rows = EP.actionability_for(gene)
    if not rows:
        return ""
    return (f"<div><strong>ClinGen clinical actionability</strong> for {_e(gene)}: " + "; ".join(_actionability_line(r) for r in rows[:SHOW]) + _more(len(rows))
            + ". See the ClinGen actionability report for what each score rests on.</div>")


def _context_packs(genes, actionability_genes=()) -> list[str]:
    """The packs that have something to say about at least one of the genes, in a fixed order, for the source line. ClinGen's actionability packs count only for
    `actionability_genes`, the genes whose finding the score may sit beside (`actionability_applies`, `_actionability_genes`)."""
    used = []
    if any(EP.validity_for(g) for g in genes):
        used.append("clingen_validity")
    if any(EP.g2p_for(g) for g in genes):
        used.append("g2p")
    if any(EP.gencc_for(g) for g in genes):
        used.append("gencc")
    contexts = {e["context"] for g in actionability_genes for e in EP.actionability_for(g)}
    used.extend(pack for pack, ctx in EP.ACTIONABILITY_CONTEXT.items() if ctx in contexts)
    return used


# ClinGen's clinical-actionability score is about people who have the condition. It is shown only beside a finding the program reports as pathogenic or likely pathogenic for the
# person, and never beside a carrier of a recessive condition, a finding it marks limited-review, one it marks not reportable, or one whose inheritance it does not settle.
#: the ClinVar page's own buckets whose findings are a person who has, or is expected to develop, the condition (a dominant gene's variant; two recessive alleles)
_ACTIONABLE_BUCKETS = {"AD": ("actionable", "dominant_risk"), "AR": ("affected",)}
#: the review stars the gene screen requires before it calls a variant pathogenic (`risk.gene_detection.detect.PATHOGENIC_MIN_STARS`; `tests/unit/test_evidence_packs_wave2.py` holds the two equal)
PATHOGENIC_MIN_STARS = 2


def _actionability_installed() -> bool:
    return any(EP.installed(pack) for pack in EP.ACTIONABILITY_PACKS)


def actionability_applies(finding) -> bool:
    """Whether ClinGen's actionability score may sit beside this ClinVar-page finding (`risk/clinical_variants.py`): it is reported as pathogenic or likely pathogenic with at least
    the two review stars the gene screen requires, is not marked possible clonal hematopoiesis, is not marked not reportable or unchecked for the ACMG secondary-findings list
    (`acmg_sf_reportable` False or None; absent for a gene off that list), and is a dominant gene's variant (`inheritance` AD, in the actionable or dominant-risk bucket) or two
    recessive alleles (`inheritance` AR, in the affected bucket). A carrier, a possible compound heterozygote, an X-linked finding and one whose inheritance is not settled get
    no score. False for no finding."""
    f = finding if isinstance(finding, dict) else {}
    if not f or f.get("possible_clonal_hematopoiesis") or ("acmg_sf_reportable" in f and f["acmg_sf_reportable"] is not True):
        return False
    if int(f.get("stars") or 0) < PATHOGENIC_MIN_STARS:
        return False
    return f.get("category") in _ACTIONABLE_BUCKETS.get(f.get("inheritance"), ())


def _actionability_genes(c: dict) -> list[str]:
    """The genes of a gene-detection condition beside which the score may sit: the condition reports a Mendelian finding (pathogenic detected, or a genotype reading that counts
    as at risk or affected; not a carrier, not limited-review, not a susceptibility screen) and the gene has a row the screen reports as pathogenic in a dominant gene, or
    homozygous in a recessive one."""
    genes: list[str] = []
    for r in _person_rows(c):
        gene = str(r.get("gene") or "")
        if gene and gene not in genes:
            genes.append(gene)
    return genes


def _person_rows(c: dict) -> list[dict]:
    """The rows of a gene-detection condition that are a Mendelian finding FOR THE PERSON: the condition reports a pathogenic detection or a genotype reading that counts as at risk or
    affected (not a carrier, not limited-review, not a susceptibility screen), and the row is reported as pathogenic or likely pathogenic in a dominant gene, or is homozygous in a
    recessive one. The one test the actionability score and the class match of CIViC's evidence share."""
    if c.get("status") not in ("pathogenic_detected", "genotype_detected") or c.get("kind") == "susceptibility":
        return []
    if c["status"] == "genotype_detected" and c.get("headline_state") not in ("risk", "affected"):
        return []
    return [r for r in c.get("attention") or ()
            if r.get("pathogenic") and (r.get("inheritance") == "AD" or (r.get("inheritance") == "AR" and r.get("zygosity_class") == "homozygous"))]


def finding_context_html(gene: str, finding=None) -> str:
    """The gene-level context under one finding on the ClinVar page: ClinGen's validity curations, Gene2Phenotype's entries and GenCC's classifications for its gene, and ClinGen's
    clinical-actionability score when `finding` (the finding's own dict) is one the score may sit beside (`actionability_applies`; no finding, no score). "" when no such pack is
    installed or none lists the gene. (The page's source line is `finding_sources_html`, once.)"""
    body = _validity_block(gene) + _g2p_block(gene) + _gencc_block(gene) + (_actionability_block(gene) if _actionability_installed() and actionability_applies(finding) else "")
    if not body:
        return ""
    return f'<div class="ev-pack ev-finding" style="margin-top:5px;color:#5b6673;font-size:.8em;line-height:1.45">{body}</div>'


def finding_sources_html(findings) -> str:
    """One source paragraph for a page's finding context lines: the packs that supplied a line for at least one of `findings` (dicts, as the page holds them; a bare gene name counts
    for the gene-level packs only, never for ClinGen's actionability). "" when none did."""
    genes: list[str] = []
    act: list[str] = []
    for f in findings:
        gene = str(f.get("gene") or "") if isinstance(f, dict) else str(f or "")
        genes.append(gene)
        if isinstance(f, dict) and _actionability_installed() and actionability_applies(f):
            act.append(gene)
    packs = _context_packs(genes, act)
    return f'<div class="ev-pack ev-sources" style="margin:8px 0 0;font-size:.85em">{source_html(packs)}</div>' if packs else ""


def condition_context_html(c: dict) -> str:
    """The gene-disease context of a gene-detection condition that reports a finding: ClinGen's validity for each gene and the condition's disease (the match the screen
    already made, `c["clingen"]`), Gene2Phenotype's entries and GenCC's classifications for each gene, and ClinGen's clinical-actionability score only for a gene whose finding
    the score may sit beside (`_actionability_genes`: not a carrier, not limited-review). "" for a condition with no finding, or when no such pack is installed."""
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
    act_genes = _actionability_genes(c)
    for block_of, of_genes in ((_g2p_block, genes), (_gencc_block, genes), (_actionability_block, act_genes)):
        lines.extend(b for b in (block_of(g) for g in of_genes) if b)
    used.extend(p for p in _context_packs(genes, act_genes) if p != "clingen_validity" and p not in used)      # the validity line was the screen's own match, above
    if not lines:
        return ""
    return (f'<div class="ev-pack ev-condition" style="{_STYLE}"><strong>Gene-disease context</strong> ({_CONTEXT_NOTE}){"".join(lines)}{source_html(used)}</div>')


# ── variant-level context beside a variant a page already reports as pathogenic ─────────────────────────────────────────────────────────────

_MISSENSE_NAME = re.compile(r"^p\.\(?([A-Z][a-z]{2})(\d+)([A-Z][a-z]{2})\)?$")
_VARIANTS_NOTE = ("context from optional local packs about a variant this page already reports, matched by gene and exact protein change or by transcript and amino-acid position; "
                  "not a classification of any variant in this file")
#: CIViC's variant origin for a variant common in the population, and what a page says of such an item
COMMON_ORIGIN = "Common Germline"
COMMON_NOTE = "a common-variant association; variants this common typically have small effects"


def _civic_item(e: dict) -> str:
    """One CIViC predisposing evidence item as CIViC states it: the disease, its significance and evidence direction exactly as given, the evidence level with CIViC's word for
    it, the rating, the variant origin (with a plain label when it is a common variant) and the citation. No evidence statement is held, so none is printed."""
    level = e.get("evidence_level", "")
    bits = [_e(e["disease"]), f"significance {_e(e['significance'])}", f"evidence direction {_e(e['evidence_direction'])}"]
    if level:
        bits.append(f"evidence level {_e(level)}" + (f" ({_e(EP.CIVIC_LEVELS[level])})" if level in EP.CIVIC_LEVELS else ""))
    if e.get("rating"):
        bits.append(f"rating {_e(e['rating'])} of 5")
    if e.get("variant_origin"):
        bits.append(f"origin {_e(e['variant_origin'])}")
    if e.get("variant_origin") == COMMON_ORIGIN:
        bits.append(_e(COMMON_NOTE))
    cite = _e(e["citation"]) + (f", PMID {_e(e['pmid'])}" if e.get("pmid") else "")
    href = _safe_href(e.get("link", ""))
    eid = f'<a href="{_e(href)}" rel="noopener">CIViC evidence {_e(e["evidence_id"])}</a>' if href else f"CIViC evidence {_e(e['evidence_id'])}"
    return f"{eid}: " + "; ".join(bits) + (f" ({cite})" if cite else "")


def _civic_block(gene: str, items: list[dict]) -> str:
    named = items[0]["variant"]
    return (f"<div><strong>CIViC</strong> (the variant CIViC names {_e(gene)} {_e(named)}; CIViC's numbering follows its own reference transcript): "
            + "; ".join(_civic_item(e) for e in items[:SHOW]) + _more(len(items)) + ".</div>")


def _rmc_text(region: dict) -> str:
    obs, exp = f"{region['obs']:g}", f"{region['exp']:.1f}"
    base = (f"amino acids {_e(region['lo'])} to {_e(region['hi'])}: {obs} missense variants observed, {exp} expected "
            f"(observed/expected {region['oe']:.3g}; the file's p-value for the region {region['p_value']:.2g})")
    if region["below_preprint_cutoff"]:
        return f"reduced missense tolerance, {base}: fewer than 20% of the expected missense variants, the cutoff the preprint names"
    return base


def _rmc_regions(gene: str, hgvs_p: str) -> tuple[str, list[dict]]:
    """(the program's Ensembl transcript for the gene, the regional-constraint regions that contain this missense variant's amino acid). ("", []) unless the pack is installed,
    the transcript has a table, the table's edge residues agree with the program's own protein for the transcript and with this variant's reference residue, and the position
    lies in a region."""
    m = _MISSENSE_NAME.match(hgvs_p or "")
    if not m or m.group(3) == "Ter" or not EP.installed("rmc"):
        return "", []                                                  # a stop gained, a frameshift or any other name is not a missense change
    # the program's own transcript model, read only when a pack needs it
    from risk.gene_detection.detect import load_model
    try:
        model = load_model(gene)
        enst, protein = model.ensembl_transcript, model.protein
    except (KeyError, ValueError):
        return "", []
    pos = int(m.group(2))
    if not (1 <= pos <= len(protein) and EP.AA1_TO_3.get(protein[pos - 1]) == m.group(1)) or not EP.rmc_numbering_agrees(enst, protein):
        return "", []
    regions = EP.rmc_for(enst, pos, m.group(1))
    return (enst.split(".")[0], regions) if regions else ("", [])


def variant_context_html(rows) -> str:
    """Context under a gene-detection variant table for each variant the screen reports as pathogenic (`pathogenic` True; the benign and unclassified tables get none): CIViC's
    predisposing evidence items for it, matched by gene and protein change, and, for a missense variant, the region of the transcript's regional missense constraint that holds
    its amino acid. "" when neither pack is installed or nothing matches. Each line is the source's statement as given; nothing here changes the row or its verdict."""
    if not (EP.installed("civic") or EP.installed("rmc")):
        return ""
    items: list[str] = []
    used: list[str] = []
    seen: set[tuple[str, str]] = set()
    for r in rows or ():
        gene, hp = str(r.get("gene") or ""), str(r.get("hgvs_p") or "")
        if not r.get("pathogenic") or not hp or (gene, hp) in seen:
            continue
        seen.add((gene, hp))
        parts = []
        civic = EP.civic_for(gene, hp)
        if civic:
            parts.append(_civic_block(gene, civic))
            used.append("civic")
        if r.get("variant_type") == "missense":
            enst, regions = _rmc_regions(gene, hp)
            if regions:
                parts.append(f"<div><strong>Regional missense constraint</strong> (transcript {_e(enst)}): " + "; ".join(_rmc_text(g) for g in regions) + ".</div>")
                used.append("rmc")
        if parts:
            items.append(f"<li><strong>{_e(gene)} {_e(hp)}</strong>{''.join(parts)}</li>")
    if not items:
        return ""
    return (f'<div class="ev-pack ev-variants" style="{_STYLE}"><strong>Variant-level context</strong> ({_VARIANTS_NOTE})'
            f'<ul style="margin:3px 0 0 18px">{"".join(items)}</ul>{source_html(used)}</div>')


# ── CIViC germline evidence for the variants this file carries ───────────────────────────────────────────────────────────────────────────

#: the genotype classes of a gene-screen row that are a called genotype of the file (a heterozygous call on a man's X, or a call whose sex is unresolved, is not one)
_CALLED = ("heterozygous", "homozygous", "hemizygous")
#: what a page says about the allele: CIViC's export has no field for it, so no page can say whether a genotype includes the allele an item is about
ALLELE_NOTE = ("CIViC does not state the allele these items are about in a form this program can check, so this does not say whether the genotype above includes it, "
               "and it does not suggest a higher or a lower risk, or any effect of a drug, either way")
_FILE_NOTE = ("context from an optional local pack about variants read in this file, matched exactly (by protein change for a variant the gene screen read, by dbSNP number for a "
              "genotype in the file) or, where it says so, by class (evidence CIViC lists for a gene's variants as a group, matched to a variant the gene screen reports as pathogenic "
              "or likely pathogenic for the person); not a classification of any variant in this file")


def gene_screen_variants(gene_detection_result) -> list[dict]:
    """The variants the program's own gene screen read in the file, each once: {gene, hgvs_p, zygosity} for every row (attention list or other list) of every condition that has a
    protein change and a called genotype and carries no quality flag. [] when the screen did not run (it reads a VCF only) or found nothing."""
    if not (gene_detection_result or {}).get("available"):
        return []
    out: list[dict] = []
    seen: set[tuple[str, str]] = set()
    for c in (gene_detection_result.get("conditions") or {}).values():
        for r in list(c.get("attention") or ()) + list(c.get("other") or ()):
            gene, hp = str(r.get("gene") or ""), str(r.get("hgvs_p") or "")
            if not gene or not hp or r.get("quality_flags") or (gene, hp) in seen:
                continue
            zyg = str(r.get("zygosity_class") or r.get("zygosity") or "")
            if zyg in _CALLED:
                seen.add((gene, hp))
                out.append({"gene": gene, "hgvs_p": hp, "zygosity": zyg})
    return out


def class_variants(gene_detection_result) -> list[dict]:
    """The variants a CIViC item named by class may be matched to (owner, 2026-12-13): the rows of the gene screen that are a Mendelian finding FOR THE PERSON (`_person_rows`: a
    dominant gene's variant reported as pathogenic or likely pathogenic, or two alleles in a recessive gene; never a VUS, a carrier-only finding, a limited-review one or one marked
    not reportable), with a called genotype and no quality flag. Each is {gene, variant (the protein change, else the coding change), variant_type, zygosity}. [] when the screen did not run."""
    if not (gene_detection_result or {}).get("available"):
        return []
    out: list[dict] = []
    seen: set[tuple[str, str]] = set()
    for c in (gene_detection_result.get("conditions") or {}).values():
        for r in _person_rows(c):
            if r.get("quality_flags") or r.get("possible_clonal_hematopoiesis") or ("acmg_sf_reportable" in r and r["acmg_sf_reportable"] is not True):
                continue
            gene, hp, hc = str(r.get("gene") or ""), str(r.get("hgvs_p") or ""), str(r.get("hgvs_c") or "")
            name = hp if hp and hp != "p.?" else hc
            zyg = str(r.get("zygosity_class") or r.get("zygosity") or "")
            if gene and name and zyg in _CALLED and (gene, name) not in seen:
                seen.add((gene, name))
                out.append({"gene": gene, "variant": name, "variant_type": str(r.get("variant_type") or ""), "zygosity": zyg})
    return out


def file_genotypes(snps_df, rsids) -> dict[str, str]:
    """The file's own genotype at each dbSNP number of `rsids`, from the frame the program read the file into (indexed by rsID, with a `genotype` column). Only rows read from the
    file count (a row of any other `source` was imputed); a no-call, an insertion or deletion code or anything but one or two bases is not a genotype; a number listed more than
    once with differing genotypes is not read. {} for no frame or no such column."""
    out: dict[str, str] = {}
    if snps_df is None or "genotype" not in getattr(snps_df, "columns", ()):
        return out
    index = snps_df.index
    for rs in rsids or ():
        if rs not in index:
            continue
        rows = snps_df.loc[[rs]]
        if "source" in rows.columns:
            rows = rows[rows["source"] == "chip"]
        seen = [EP.genotype_letters(g) for g in rows["genotype"]]
        if seen and seen[0] and all(g == seen[0] for g in seen):
            out[rs] = seen[0]
    return out


def file_matches(gene_detection_result, snps_df) -> list[dict]:
    """CIViC's germline evidence for what this file carries (`core.evidence_packs.civic_file_matches`): the gene screen's variants and the file's genotypes at the dbSNP numbers the
    pack names. [] when the pack is not installed (nothing is read from the file then) or nothing matches."""
    if not EP.installed("civic"):
        return []
    return EP.civic_file_matches(gene_screen_variants(gene_detection_result), file_genotypes(snps_df, EP.civic_rsids()), class_variants(gene_detection_result))


def card_evidence(gene_detection_result) -> list[dict]:
    """The entries the emergency card may list (`core.evidence_packs.civic_card_items`): drug-response items at evidence level A or B for a variant the gene screen read. [] when the
    pack is not installed or nothing matches; a dbSNP-number match is never listed."""
    if not EP.installed("civic"):
        return []
    return EP.civic_card_items(EP.civic_file_matches(gene_screen_variants(gene_detection_result), {}, class_variants(gene_detection_result)))


def _treatment_line(e: dict) -> str:
    """One drug-response item as `core.pgx_display_policy.cancer_treatment_text` words it: the drug names, evidence level, disease and citation, then the pointer to the guideline."""
    cite = ", ".join(b for b in (e["citation"], f"PMID {e['pmid']}" if e.get("pmid") else "", f"CIViC evidence {e['evidence_id']}") if b)
    text = _policy.cancer_treatment_text(e["drugs"], e["evidence_level"], e["disease"], cite, level_word=EP.CIVIC_LEVELS.get(e["evidence_level"], ""))
    return f"<div>{_e(text)}</div>" if text else ""


def _class_line(m: dict) -> str:
    """The plain line under a class match: which class CIViC lists the evidence for, in which gene, and the variant the program reports."""
    names: list[str] = []
    for e in (*m["predisposing"], *m["treatment"]):
        name = str(e.get("variant") or "").strip()
        label = f"{name} variants" if name else "the gene as a whole"
        if label not in names:
            names.append(label)
    return (f"<div>Matched by class: CIViC lists this evidence for {_e(' and for '.join(names))} in {_e(m['gene'])}, and the reported variant is {_e(m['variant'])}. "
            "This is not an exact match to the variant.</div>")


def _file_entry(m: dict) -> str:
    if m["kind"] == "class":
        head = (f"<strong>{_e(m['gene'])} {_e(m['variant'])}</strong> (reported as pathogenic or likely pathogenic by the gene screen" + (f"; {_e(m['zygosity'])}" if m.get("zygosity") else "") + ")")
        parts = [_class_line(m)] + [f"<div><strong>CIViC</strong> ({_e(e['gene'])} {_e(e['variant']) or 'gene-level'}): " + _civic_item(e) + "</div>" for e in m["predisposing"][:SHOW]]
        parts.extend(_treatment_line(e) for e in m["treatment"])
        return f"<li>{head}{''.join(parts)}</li>"
    if m["kind"] == "protein":
        head = f"<strong>{_e(m['gene'])} {_e(m['hgvs_p'])}</strong> (read by the gene screen" + (f"; {_e(m['zygosity'])}" if m.get("zygosity") else "") + ")"
    else:
        head = f"<strong>{_e(m['rsid'])}</strong> (genotype in this file: <code>{_e(m['genotype'])}</code>, as the file states it)"
    parts = [f"<div><strong>CIViC</strong> ({_e(e['gene'])} {_e(e['variant'])}): " + _civic_item(e) + "</div>" for e in m["predisposing"][:SHOW]]
    if len(m["predisposing"]) > SHOW:
        parts.append(f"<div>{_e(_more(len(m['predisposing']))[2:])}.</div>")
    parts.extend(_treatment_line(e) for e in m["treatment"])
    note = f"<div>{_e(ALLELE_NOTE)}.</div>" if m["kind"] == "rsid" else ""
    return f"<li>{head}{''.join(parts)}{note}</li>"


def file_evidence_html(matches) -> str:
    """The section for the variants this file carries (`file_matches`): one entry per variant or genotype with its CIViC predisposing items (a dbSNP-number match only) and its
    drug-response items, with the source line. "" when there is nothing to show."""
    if not matches:
        return ""
    items = "".join(_file_entry(m) for m in matches)
    return (f'<section id="evidence-packs-variants" class="ev-pack ev-file" style="{_STYLE}"><h2 style="margin:0 0 4px;font-size:1.1em">Variants in this file with CIViC evidence</h2>'
            f'<div>({_FILE_NOTE})</div><ul style="margin:3px 0 0 18px">{items}</ul>{source_html(("civic",))}</section>')


def inject_file_evidence(html: str, fragment: str) -> str:
    """The report page with the section before its closing body tag, or the page as it was when there is no section to add."""
    if not fragment:
        return html
    i = html.rfind("</body>")
    return html + fragment if i < 0 else html[:i] + fragment + "\n" + html[i:]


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
