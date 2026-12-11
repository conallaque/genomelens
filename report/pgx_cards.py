# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Pharmacist-facing pharmacogenomic cards: a wallet card and a one-page list, from the decisions the engine already made
(D16, 2026-11-23).

Layer: a page generator beside the pipeline. It takes the engine's own `pgx_result` (`pgx/contracts.py::PgxResult`) and writes
two self-contained HTML files meant for paper: `pgx_wallet_card.html` (the front and back of a card, each at the size of a credit
card, 85.6 by 54 mm, to print at 100% and cut) and `pgx_pharmacist_list.html` (one sheet). It runs no analysis, adds no finding
and states nothing the engine did not state. The wiring into a run is a patch outside this lane (see Lane D's notes).

    python -m report.pgx_cards --pgx-json PGX_RESULT.json --out DIR

WHAT IS ON THEM, AND WHERE EACH THING COMES FROM.
  - Each gene read, with its phenotype, activity score where there is one, and the engine's own confidence. A gene the file could not
    settle ("indeterminate") is listed as NOT READ WELL, never as normal.
  - Each dosing decision the engine made (`actionable_findings`): the drug as the engine labels it, the gene and phenotype, the
    guideline's recommendation for that phenotype, the guideline it comes from, and any coverage caveat. These carry the text the
    engine wrote; nothing is shortened or reworded.
  - Each other drug the CPIC database links to a variant the file carries (`database_findings`): the drug as labeled, the genes, the
    person's own result at those genes, and the guideline's evidence tier. The database's long phenotype-by-phenotype
    recommendation text is NOT printed: it covers phenotypes this person does not have, and a pharmacist reading it could take
    another phenotype's advice for theirs. The tier and the guideline link are printed, so the full text is one step away.
  - EVIDENCE TIER means the CPIC level (A to D) of the guideline for that gene and drug TOGETHER (E-428): a level belongs to a pair, and
    sertraline is A with CYP2C19 and B with CYP2B6. It is read from the row's own text, or from CPIC's table of every pair
    (`data/cpic_cc0/pair_levels.json`) by each gene the row lists and each drug of its label, printed per gene where the genes differ;
    where neither gives one the card says "tier not recorded", never a guess. The tier says how strong the guideline's evidence is, not
    that this person will have an effect.
  - "Drug label" here means the label the engine shows for the drug, verbatim. FDA labeling annotations are not in the data a
    shipped build may carry (ClinPGx's terms forbid it), so the cards say nothing about them.

THE CARD'S DISCLOSURES. Every face says it is a screening result from a DNA file, that it is not a prescription, and that a
clinical test should confirm a result before a medicine is changed. The name line is blank, to be written by hand: no name, file
name or date of birth is printed.

PRINTING. `@page` is Letter-size with 10 mm margins and the card faces are laid out at their true size with a dashed cutting
line; print at 100% (not "fit to page"). A face holds `WALLET_GENES` gene rows and `WALLET_DRUGS` drug labels, and says "and N
more: see the pharmacist list" past that: it never clips silently. The list flows onto a second sheet when a result is long; nothing
on it is cut off.
"""
from __future__ import annotations

import argparse
import html
import json
import re
from collections.abc import Mapping
from dataclasses import dataclass, field
from pathlib import Path

from core.artifact_emission import ArtifactKind, EmissionDenied, emit_text, establish, establishment
from report.components.provenance_label import label_text

CPIC_TABLE = Path(__file__).resolve().parents[1] / "data" / "cpic_cc0" / "drug_table.json"
CPIC_PAIRS = Path(__file__).resolve().parents[1] / "data" / "cpic_cc0" / "pair_levels.json"
WALLET_NAME, LIST_NAME = "pgx_wallet_card.html", "pgx_pharmacist_list.html"
TIER_NOT_RECORDED = "tier not recorded"
_TIER = re.compile(r"CPIC level ([A-D])\b")
_DRUG_NAME = re.compile(r"[A-Za-z][A-Za-z\-]+")


@dataclass
class GeneRow:
    gene: str
    phenotype: str
    activity: str = ""
    confidence: str = ""
    read: bool = True
    untested: str = ""               # HV-04: the significant alleles the panel cannot test, short names ("*3, *4, *6, *8, *35")
    typed: str = ""                  # HV-09: an unread gene's typed-site activity score, labeled ("Calculated from published data: ...")
    chance: str = ""                 # the chance an untested allele is present, and an unread gene's expected activity, both labeled


@dataclass
class DrugRow:
    label: str                       # the drug as the engine labels it, verbatim
    genes: list[str] = field(default_factory=list)
    result: str = ""                 # the person's own calls at those genes
    recommendation: str = ""         # the guideline's text for this phenotype (engine decisions only)
    guideline: str = ""
    tier: str = TIER_NOT_RECORDED    # "CPIC level A", or "tier not recorded"
    basis: str = ""                  # "the engine's decision" or "CPIC drug database"
    caveat: str = ""


def load_table(path: Path = CPIC_TABLE) -> dict[str, dict]:
    """The CPIC drug table by lower-case drug name. {} when the file is absent."""
    if not path.exists():
        return {}
    rows = json.loads(path.read_text(encoding="utf-8")).get("drugs", [])
    return {str(r.get("drug_name", "")).lower(): r for r in rows if r.get("drug_name")}


def load_pairs(path: Path = CPIC_PAIRS) -> dict[tuple[str, str], str]:
    """CPIC's level of each gene-drug pair, by (upper-case gene, lower-case drug). {} when the file is absent; a retired pair has no level and is left out."""
    if not path.exists():
        return {}
    rows = json.loads(path.read_text(encoding="utf-8")).get("pairs", [])
    return {(str(r["gene"]).upper(), str(r["drug"]).lower()): str(r["cpic_level"]) for r in rows if r.get("gene") and r.get("drug") and r.get("cpic_level") and r["cpic_level"] != "Retired"}


def label_tokens(label: str) -> list[str]:
    """The words of a drug label, lower case: "PPIs (omeprazole, lansoprazole)" gives ppis, omeprazole, lansoprazole."""
    return [w.lower() for w in _DRUG_NAME.findall(label or "")]


def tier_of(text: str, label: str, table: Mapping[str, dict], genes: tuple | list = (), pairs: Mapping[tuple[str, str], str] | None = None) -> str:
    """The CPIC level for a row. With `pairs` (CPIC's level of each gene-drug pair; E-428) it is read from the pair of each gene the row lists and each drug of its label, and a level the row's own text states does not
    override it (E-377: the text of a drug-database row carries the drug's best level, the one a pair replaces): one level when the genes agree, else per gene ("CPIC levels: CYP2B6 B, CYP2C19 A"). Never a guess: a gene
    that has no pair with the drug has no level, and a row whose drug the pair table holds but pairs with none of the row's genes reads "tier not recorded" (neither its text nor the drug table is consulted). Only for a
    drug the pair table does not hold at all does a level the row's text states stand. Without `pairs` (a caller's own table): the level the text states; else the CPIC drug table by every word of the label that is a
    drug in it (one level, or "levels A and B" when they differ); else "tier not recorded"."""
    m = _TIER.search(text or "")
    if pairs is not None:
        words = label_tokens(label)
        per_gene = {g: sorted({pairs[(str(g).upper(), w)] for w in words if (str(g).upper(), w) in pairs}) for g in genes}
        per_gene = {g: lv for g, lv in per_gene.items() if lv}
        if not per_gene:
            known_drugs = {drug for _gene, drug in pairs}
            if m and not any(w in known_drugs for w in words):
                return f"CPIC level {m.group(1)}"
            return TIER_NOT_RECORDED
        levels = sorted({lv for ls in per_gene.values() for lv in ls})
        if len({tuple(ls) for ls in per_gene.values()}) == 1:
            return f"CPIC level {levels[0]}" if len(levels) == 1 else "CPIC levels " + " and ".join(levels)
        return "CPIC levels: " + ", ".join(f"{g} {' and '.join(ls)}" for g, ls in per_gene.items())
    if m:
        return f"CPIC level {m.group(1)}"
    levels = sorted({str(table[w]["cpic_level"]) for w in label_tokens(label) if w in table and table[w].get("cpic_level")})
    if not levels:
        return TIER_NOT_RECORDED
    return f"CPIC level {levels[0]}" if len(levels) == 1 else "CPIC levels " + " and ".join(levels)


def _activity(g: Mapping) -> str:
    a = g.get("activity_score")
    return "" if a is None else f"{a:g}" if isinstance(a, int | float) else str(a)


def _short_allele(name: str) -> str:
    """"*5 (whole-gene deletion)" -> "*5": the card and the list name an allele by its star; the gene card says what each one is."""
    return name.split(" (", 1)[0].strip()


def untested_short(g: Mapping) -> str:
    """The alleles a gene's panel cannot test, by star name, or "" where the gene prints its own coverage sentence or has none (HV-04)."""
    if not g.get("untested_line"):
        return ""
    return ", ".join(_short_allele(str(a)) for a in g.get("untested_alleles") or [])


def typed_sites_text(g: Mapping) -> str:
    """An unread gene's typed-site activity score with its provenance label and basis, as plain text, or "" (HV-09)."""
    if not g.get("typed_sites_line"):
        return ""
    return label_text(str(g.get("typed_sites_label")), f"{g['typed_sites_line']} ({g.get('typed_sites_basis', '')})")


def frequency_text(g: Mapping) -> str:
    """The frequency-weighted values of one gene for a print card: the chance an untested allele is present, and, for a gene the file could not
    settle, its expected activity score. Each carries its label; empty when the frequency table gave neither."""
    parts = [f"{g[k + '_label']}: {g[k + '_line']}" for k in ("untested_chance", "expected_activity") if g.get(k + "_line")]
    return " ".join(parts)


def gene_rows(pgx: Mapping) -> list[GeneRow]:
    out = []
    for gene, g in sorted((pgx.get("per_gene") or {}).items()):
        read = not g.get("indeterminate")
        out.append(GeneRow(gene, str(g.get("phenotype") or "") if read else "not read well", _activity(g) if read else "",
                           str(g.get("confidence") or ""), read, untested_short(g), typed_sites_text(g), frequency_text(g)))
    return out


def drug_rows(pgx: Mapping, table: Mapping[str, dict] | None = None, pairs: Mapping[tuple[str, str], str] | None = None) -> tuple[list[DrugRow], list[DrugRow]]:
    """(the engine's dosing decisions, the other database matches), each in the engine's order. Without `table` and `pairs` both are read from `data/cpic_cc0/`; a caller that passes only a `table` keeps the
    drug-level lookup it asked for (a test's synthetic table)."""
    if table is None and pairs is None:
        pairs = load_pairs()
    table = load_table() if table is None else table
    calls = {g: str((v or {}).get("phenotype") or "not read well") if not (v or {}).get("indeterminate") else "not read well"
             for g, v in (pgx.get("per_gene") or {}).items()}
    decisions = [DrugRow(label=str(a.get("drug", "")), genes=[str(a.get("gene", ""))],
                         result=f"{a.get('gene', '')}: {a.get('phenotype', '')}",
                         recommendation=DRUG_TEXT_POINTER, guideline=DRUG_TEXT_POINTER,
                         tier=tier_of(str(a.get("guideline", "")) + " " + str(a.get("recommendation", "")),
                                      str(a.get("drug", "")), table, [str(a.get("gene", ""))], pairs),
                         basis="the engine's decision", caveat=str(a.get("coverage_caveat", "")))
                 for a in pgx.get("actionable_findings") or []]
    covered = {w for d in decisions for w in label_tokens(d.label)}   # a drug a decision names is not listed a second time
    others = []
    for r in pgx.get("database_findings") or []:
        genes = [str(x) for x in r.get("genes") or []]
        label = str(r.get("drug", ""))
        if set(label_tokens(label)) & covered:
            continue
        others.append(DrugRow(label=label, genes=genes,
                              result="; ".join(f"{g}: {calls.get(g, 'not in this result')}" for g in genes),
                              guideline="", tier=tier_of(str(r.get("recommendation", "")), label, table, genes, pairs),
                              basis="CPIC drug database"))
    return decisions, others


# ── the pages ────────────────────────────────────────────────────────────────

CSS = """
*{box-sizing:border-box}body{margin:0;background:#fff;color:#111;font:13px/1.35 system-ui,-apple-system,"Segoe UI",Roboto,sans-serif}
@page{size:letter;margin:10mm}
.sheet{padding:10mm;max-width:210mm;margin:0 auto}h1{margin:0 0 2px;font-size:20px}.sub{margin:0 0 10px;color:#333;font-size:12px}
.faces{display:flex;flex-wrap:wrap;gap:8mm}
.card{width:85.6mm;height:54mm;border:1px dashed #555;border-radius:3mm;padding:3mm;overflow:hidden;position:relative;background:#fff}
.card h2{margin:0 0 1mm;font-size:9.5pt;line-height:1.1}.card .nm{font-size:7pt;border-bottom:1px solid #444;margin:0 0 1.5mm;padding-bottom:.4mm}
.card table{width:100%;border-collapse:collapse;font-size:6.6pt;line-height:1.18}.card td{padding:.15mm 0;vertical-align:top}
.card td:first-child{font-weight:700;width:17mm}.card .nr{color:#555;font-style:italic}
.card ul{margin:0;padding-left:3.2mm;font-size:6.6pt;line-height:1.2}.card .fine{position:absolute;left:3mm;right:3mm;bottom:2mm;font-size:5.4pt;line-height:1.2;color:#222}
.tier{font-weight:600}.mut{color:#555}
table.list{width:100%;border-collapse:collapse;margin:4px 0 10px}table.list th,table.list td{border:1px solid #888;padding:2px 5px;text-align:left;font-size:9.5px;vertical-align:top}
table.list th{background:#eee}.nr{color:#8a1c1c;font-style:italic}.note{border:1px solid #888;padding:4px 8px;font-size:10px;margin:6px 0}
.cols{columns:3;column-gap:6mm;font-size:9px;margin:2px 0 8px}.cols div{break-inside:avoid;margin:0 0 1.5px}
h2.s{font-size:13px;margin:8px 0 2px}.cut{font-size:11px;color:#444;margin:2px 0 8px}
@media print{.sheet{padding:0;max-width:none}.cut{display:none}}
"""

#: DRUG-HIDE-01 (public release): the recommendation and citation text of each drug-gene result is not printed; the reader is pointed to the guideline.
DRUG_TEXT_POINTER = "See the CPIC guideline for this drug and phenotype (cpicpgx.org)."

#: DRUG-HIDE-01, the curated variant table (public release): the categories whose "what to do" text is advice about a medicine.
DRUG_ADVICE_CATEGORIES = frozenset({"Drug Metabolism/Pharmacogenomics", "Stimulant & Medication Response"})


def variant_advice(row: Mapping | None) -> str:
    """A curated variant's "what to do" text as the public release prints it: the guideline pointer in a medicine category."""
    row = row or {}
    rec = str(row.get("recommendation") or "")
    cats = {str(row.get("category") or ""), str(row.get("primary_category") or "")}
    return DRUG_TEXT_POINTER if rec and cats & DRUG_ADVICE_CATEGORIES else rec


def cross_reference_advice(xref: Mapping | None) -> str:
    """A cross-reference's implication as the public release prints it: the guideline pointer when it points into a medicine category."""
    xref = xref or {}
    text = str(xref.get("implication") or "")
    return DRUG_TEXT_POINTER if text and str(xref.get("category") or "") in DRUG_ADVICE_CATEGORIES else text


def hidden_drug_text(pgx: Mapping | None) -> tuple[set[tuple[str, str]], set[str], set[str]]:
    """The (gene, drug) pairs of the drug-gene results, their recommendation texts and their citations: what the public release prints as `DRUG_TEXT_POINTER`."""
    rows = (pgx or {}).get("actionable_findings") or []
    return ({(str(a.get("gene")), str(a.get("drug"))) for a in rows}, {str(a.get("recommendation") or "") for a in rows} - {""},
            {str(a.get("guideline") or "") for a in rows} - {""})


DISCLOSURE = ("Screening result from a DNA file. Not a prescription. A clinical test should confirm it before a medicine is changed.")


def _e(x) -> str:
    return html.escape(str(x))


#: how many gene rows and drug labels a card face holds before it says "and N more: see the pharmacist list". The face is a fixed
#: 54 mm tall and clips what does not fit, so the cap, not the clip, decides what is left off, and says so.
WALLET_GENES = 7
WALLET_DRUGS = 9


def _wallet(genes: list[GeneRow], decisions: list[DrugRow], date: str, level: int = 2) -> str:
    h = f"h{level}"
    read = [g for g in genes if g.read]
    unread = [g for g in genes if not g.read]
    shown = read[:WALLET_GENES]
    more_genes = len(read) - len(shown)
    rows = "".join(f"<tr><td>{_e(g.gene)}</td><td>{_e(g.phenotype)}"
                   + (f" <span class=\"mut\">(activity {_e(g.activity)})</span>" if g.activity else "")
                   + (f" <span class=\"mut\">(not tested: {_e(g.untested)})</span>" if g.untested else "") + "</td></tr>" for g in shown)
    if more_genes:
        rows += f'<tr><td class="nr">and {more_genes} more</td><td class="nr">read genes: see the pharmacist list</td></tr>'
    nr = (f'<tr><td class="nr">Not read well</td><td class="nr">{_e(", ".join(g.gene for g in unread))}</td></tr>' if unread else "")
    drugs = []
    for d in decisions:
        if d.label not in drugs:
            drugs.append(d.label)
    items = "".join(f"<li>{_e(d)}</li>" for d in drugs[:WALLET_DRUGS]) or "<li>No drug-gene result with a published guideline.</li>"
    if len(drugs) > WALLET_DRUGS:
        items += f"<li><i>and {len(drugs) - WALLET_DRUGS} more: see the pharmacist list</i></li>"
    stamp = f"Made {_e(date)}. " if date else ""
    return f"""<div class="faces">
<section class="card" aria-label="Front of the card">
<{h}>Pharmacogenomic card</{h}><div class="nm">Name: ______________________________</div>
<table>{rows}{nr}</table>
<div class="fine">{stamp}{_e(DISCLOSURE)}</div></section>
<section class="card" aria-label="Back of the card">
<{h}>Ask the pharmacist to check</{h}>
<ul>{items}</ul>
<div class="fine">Each is a drug whose standard dosing a result on the front changes, as the guideline the engine used states. {stamp}{_e(DISCLOSURE)}</div></section>
</div>"""


def render_wallet(pgx: Mapping, date: str = "", table: Mapping[str, dict] | None = None) -> str:
    genes = gene_rows(pgx)
    decisions, _others = drug_rows(pgx, table)
    return (f'<!DOCTYPE html><html lang="en"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width, '
            f'initial-scale=1"><title>Pharmacogenomic wallet card</title><style>{CSS}</style></head><body><div class="sheet">'
            f'<h1>Pharmacogenomic wallet card</h1><p class="cut">Print at 100% (not "fit to page"). Cut along the dashed lines; '
            f"the two faces are the front and the back.</p>{_wallet(genes, decisions, date)}</div></body></html>\n")


def list_body(pgx: Mapping, date: str = "", table: Mapping[str, dict] | None = None, *, level: int = 1, title: bool = True) -> str:
    """The list's markup without its document: the title and the name line (when `title`), then the gene, decision and other-drug tables.
    `level` is the heading level of the title (the tables' headings are one deeper); the card page uses 1, a page that holds the list inside
    its own sections passes the level that fits there and `title=False`."""
    genes = gene_rows(pgx)
    decisions, others = drug_rows(pgx, table)
    grows = "".join(
        f"<tr><td>{_e(g.gene)}</td>"
        + (f"<td>{_e(g.phenotype)}"
           + (f'<div class="mut">Not tested by this panel: {_e(g.untested)}; a result here does not rule them out.</div>' if g.untested else "")
           + (f'<div class="mut">{_e(g.chance)}</div>' if g.chance else "")
           + f"</td><td>{_e(g.activity) or '—'}</td><td>{_e(g.confidence) or '—'}</td>" if g.read else
           '<td class="nr" colspan="3">not read well: the file could not settle this gene; this is not a normal result'
           + (f'<div class="mut">{_e(g.typed)}</div>' if g.typed else "")
           + (f'<div class="mut">{_e(g.chance)}</div>' if g.chance else "") + '</td>')
        + "</tr>" for g in genes) or '<tr><td colspan="4">No gene was read.</td></tr>'
    drows = "".join(
        f"<tr><td>{_e(d.label)}</td><td>{_e(d.result)}</td><td>{_e(d.recommendation)}"
        + (f'<div class="mut">Caveat: {_e(d.caveat)}</div>' if d.caveat else "") + f"</td><td>{_e(d.guideline) or '—'}</td>"
        f'<td class="tier">{_e(d.tier)}</td></tr>' for d in decisions) or '<tr><td colspan="5">No drug-gene result with a published guideline.</td></tr>'
    others_html = "".join(f"<div><b>{_e(o.label)}</b> ({_e(', '.join(o.genes))}) <span class=\"tier\">{_e(o.tier)}</span></div>"
                          for o in others)
    when = f"Made {_e(date)}. " if date else ""
    hs = f"h{level + 1}"
    h1 = f"h{level}"
    top = (f'<{h1}>Pharmacogenomic summary for pharmacist review</{h1}>\n<p class="sub">{when}Patient name: ______________________________ &nbsp; {_e(DISCLOSURE)}</p>\n'
           if title else "")
    return f"""{top}<{hs} class="s">Genes read</{hs}>
<table class="list"><tr><th>Gene</th><th>Phenotype</th><th>Activity score</th><th>Confidence (engine's)</th></tr>{grows}</table>
<{hs} class="s">Drug-gene results and what published guidelines say ({len(decisions)})</{hs}>
<p class="frame">These summarize published guidelines (CPIC, DPWG) for your genotype, for discussion with your prescriber or pharmacist. They are not instructions: do not start, stop or change a medicine based on them.</p>
<table class="list"><tr><th>Drug as labeled</th><th>Result</th><th>What the published guideline says for this phenotype</th><th>Guideline</th><th>Evidence tier</th></tr>{drows}</table>
<{hs} class="s">Other drugs the CPIC database links to a variant seen ({len(others)})</{hs}>
<p class="frame">These summarize published guidelines (CPIC, DPWG) for your genotype, for discussion with your prescriber or pharmacist. They are not instructions: do not start, stop or change a medicine based on them.</p>
<p class="mut" style="font-size:10px;margin:0 0 3px">Listed with their genes and evidence tier only. The database's recommendations are written for every phenotype, so they are not printed here: check the guideline for this patient's own result at each gene (given on the first table).</p>
<div class="cols">{others_html or '<div>None.</div>'}</div>
<div class="note"><b>Evidence tier</b> is the CPIC level (A to D) of the guideline for the drug. It says how strong the guideline's evidence is. It does not say this patient will have an effect. "Tier not recorded" means neither the row nor the CPIC table gave one. Results come from a consumer or research DNA file and are screening results.</div>
"""


def render_list(pgx: Mapping, date: str = "", table: Mapping[str, dict] | None = None) -> str:
    return ('<!DOCTYPE html><html lang="en"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width, initial-scale=1">\n'
            f'<title>Pharmacogenomic summary for pharmacist review</title><style>{CSS}</style></head><body><div class="sheet">\n'
            f"{list_body(pgx, date, table)}</div></body></html>\n")


def write_cards(pgx: Mapping, out_dir: Path, *, date: str = "") -> tuple[Path, Path]:
    """Write both files into `out_dir` through the emission boundary."""
    out_dir = Path(out_dir)
    if establishment() is None:                      # called alone: the output folder is the private root
        establish(established_by="report.pgx_cards", private_roots=[out_dir])
    # No table is passed: `drug_rows` then reads CPIC's level of each gene-drug pair and the drug table itself (E-428). Passing the drug table here read each level by drug and printed it for every gene of a row.
    # these two pages are written here, not through `report.reader_text`, so they take their main landmark here (E-326)
    from report.accessibility import main_landmark
    wallet = emit_text(out_dir / WALLET_NAME, main_landmark(render_wallet(pgx, date)), writer_id="report.pgx_cards.wallet",
                       artifact_kind=ArtifactKind.HTML_REPORT)
    plist = emit_text(out_dir / LIST_NAME, main_landmark(render_list(pgx, date)), writer_id="report.pgx_cards.list",
                      artifact_kind=ArtifactKind.HTML_REPORT)
    return wallet, plist


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--pgx-json", type=Path, required=True, help="the engine's pgx_result, as JSON")
    ap.add_argument("--out", type=Path, required=True)
    ap.add_argument("--date", default="", help="a date to print on the cards, such as 2026-11-23 (none by default)")
    args = ap.parse_args(argv)
    if not args.pgx_json.exists():
        print(f"error: {args.pgx_json} not found")
        return 2
    try:
        wallet, plist = write_cards(json.loads(args.pgx_json.read_text(encoding="utf-8")), args.out, date=args.date)
    except EmissionDenied as e:
        print(f"error: not written: {e}")
        return 3
    print(f"wrote {wallet} and {plist}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
