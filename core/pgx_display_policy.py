# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""One display policy for pharmacogenomic drug text: what every output prints where a drug recommendation would be (DRUG-HIDE-01).

Layer: L0 foundation, so the FHIR export and the emergency card (`core/`) call it as well as the report pages. It reads nothing at
import. Only the mode that is off by default reads CPIC's CC0 tables in `data/cpic_cc0/`, and only when asked.

THE DEFAULT (DRUG-HIDE-01, the public release). GenomeLens does not print its own wording of what to do about a medicine, or the
guideline text in the drug-database list. Every output prints `DRUG_TEXT_POINTER` in its place, which sends the reader to the
guideline. The rule covers:
  - each gene card's line for each phenotype of each drug;
  - each drug-gene result's recommendation, and the citation that came with it;
  - the curated variant table's "what to do" in a medicine category, and a cross-reference into one;
  - the medication review's notes;
  - the drug-response simulation's notes, and its dose factors, which print nowhere (`program_dose_figure`);
  - the emergency card's G6PD list of drugs to avoid;
  - an HLA allele's drug lines;
  - CPIC's rows in the drug-database list;
  - CIViC's drug-response evidence for a germline variant (`cancer_treatment_text`, `cancer_treatment_card`): the drug names, evidence level, disease and
    citation print, labeled as cancer-treatment evidence; the item's significance, its statement and any instruction never print; the pointer ends the line.
The diplotype, phenotype, activity score, evidence level, coverage caveat and every other fact of a call still print. Only the advice
is replaced. No data file changes: the source strings stay as they are, and this module decides only what is printed.

ONE FUNCTION. Every exit point calls `display_text(gene, drug, phenotype, source_text)` to get the text to print for one item. The
exit points are each HTML page, the print cards, the FHIR bundle and `tier1_results.json`. The other functions here apply that same
call to a shape an exit point holds: a curated variant row, a cross-reference, a gene's citation, an HLA allele's line, the variant list.

CANCER-TREATMENT EVIDENCE (CIViC). An optional local pack (`core/evidence_packs.py`) can name the drugs a CIViC evidence item ties to a germline variant. That is a
statement about a drug, so it is printed here and nowhere else: `cancer_treatment_text` for a report page and `cancer_treatment_card` for the emergency card. Neither prints what the
item says the variant does for or against a drug, and neither reads a mode. `pgx_covers` is the one rule for a gene the pharmacogenomics module already speaks to, so that no
gene carries two drug statements: such a gene's CIViC items are not used.

THE SECOND MODE, OFF (pending the owner's decision). `display_text(..., mode=OFFICIAL_GUIDELINE)` prints CPIC's own published
recommendation for the gene, drug and phenotype, verbatim from `data/cpic_cc0/drug_table.json` (CC0). Beside it, it prints the issuer,
the guideline, the CPIC snapshot date, CPIC's strength rating, the pair's CPIC level and the guideline's URL. It adds `FLAG_LABEL` to an
actionable result whose pair is CPIC level A or B ("A/B" counts). It never prints GenomeLens's own wording, and never the source text
it was handed. Where CPIC has no row for exactly that gene, drug and phenotype, it prints the pointer; a multi-gene row matches only
when every gene it names is given. No CLI flag, setting or environment variable selects this mode. Only a caller passing `mode=`
selects it, and no production caller does.
"""
from __future__ import annotations

import functools
import json
import re
from collections.abc import Iterable, Mapping, Sequence
from dataclasses import dataclass
from pathlib import Path
from typing import Any

#: DRUG-HIDE-01 (public release): what prints in place of the program's own drug recommendation and guideline text.
DRUG_TEXT_POINTER = "See the CPIC guideline for this drug and phenotype (cpicpgx.org)."

#: DRUG-HIDE-01, the curated variant table (public release): the categories whose "what to do" text is advice about a medicine.
DRUG_ADVICE_CATEGORIES = frozenset({"Drug Metabolism/Pharmacogenomics", "Stimulant & Medication Response"})

#: The display modes. POINTER is the default and the only mode any output uses.
POINTER = "pointer"
OFFICIAL_GUIDELINE = "official_guideline"
MODES = (POINTER, OFFICIAL_GUIDELINE)

#: Printed by OFFICIAL_GUIDELINE beside an actionable result whose gene-drug pair is CPIC level A or B.
FLAG_LABEL = "FLAGGED — Discuss with your healthcare provider before acting on this finding."
FLAG_LEVELS = frozenset({"A", "A/B", "B"})

ISSUER = "Clinical Pharmacogenetics Implementation Consortium (CPIC)"
_CPIC_DIR = Path(__file__).resolve().parents[1] / "data" / "cpic_cc0"
CPIC_TABLE = _CPIC_DIR / "drug_table.json"
CPIC_PAIRS = _CPIC_DIR / "pair_levels.json"

#: CPIC's phenotype names to the codes the engine keys its calls by. This is the map in `pgx.cpic_tables.RESULT_CODES`, copied
#: because this layer may not import `pgx`; `tests/unit/test_pgx_display_policy.py` holds the two equal.
RESULT_CODES: dict[str, str] = {
    "Normal Metabolizer": "NM", "Intermediate Metabolizer": "IM", "Poor Metabolizer": "PM",
    "Rapid Metabolizer": "RM", "Ultrarapid Metabolizer": "UM",
    "Normal Function": "NM", "Decreased Function": "IM", "Poor Function": "PM", "Increased Function": "IF",
}

_GUIDELINE_HEAD = re.compile(r"^(CPIC guideline \([^)]*\))")
_WORD = re.compile(r"[A-Za-z][A-Za-z\-]+")


def display_text(gene: str | Sequence[str], drug: str, phenotype: str | Sequence[str], source_text: str | None, *,
                 mode: str = POINTER, actionable: bool = False) -> str:
    """The text an output prints for one drug item: the gene (or genes), the drug, the phenotype (or one per gene), and the wording
    the program holds for it.

    "" when there is no source text: nothing was going to print there. POINTER (the default) gives `DRUG_TEXT_POINTER`.
    OFFICIAL_GUIDELINE gives CPIC's own rows with their attribution, or the pointer where CPIC has no row for exactly this item;
    `actionable` (the engine listed the pair as a drug-gene result) decides whether `FLAG_LABEL` is added."""
    if not source_text:
        return ""
    if mode == POINTER:
        return DRUG_TEXT_POINTER
    if mode == OFFICIAL_GUIDELINE:
        found = official_guideline(gene, drug, phenotype, actionable=actionable)
        return found.display() if found else DRUG_TEXT_POINTER
    raise ValueError(f"unknown display mode {mode!r}; one of {MODES}")


# ── the shapes the exit points hold ─────────────────────────────────────────

def variant_advice(row: Mapping | None) -> str:
    """A curated variant's "what to do" text as printed: through `display_text` in a medicine category, as written otherwise."""
    row = row or {}
    rec = str(row.get("recommendation") or "")
    cats = {str(row.get("category") or ""), str(row.get("primary_category") or "")}
    return display_text(str(row.get("gene") or ""), "", str(row.get("variant_name") or ""), rec) if rec and cats & DRUG_ADVICE_CATEGORIES else rec


def cross_reference_advice(xref: Mapping | None, gene: str = "") -> str:
    """A cross-reference's implication as printed: through `display_text` when it points into a medicine category."""
    xref = xref or {}
    text = str(xref.get("implication") or "")
    return display_text(gene, "", "", text) if text and str(xref.get("category") or "") in DRUG_ADVICE_CATEGORIES else text


def cross_reference_summary(row: Mapping, category: str) -> str:
    """The summary of a row listed under `category`. A cross-referenced row's summary is the cross-reference's implication
    (`core.categories.build_category_map`), so under a medicine category it goes through `display_text` as the implication does."""
    summary = str(row.get("summary") or "")
    if row.get("is_cross_ref") and category in DRUG_ADVICE_CATEGORIES:
        return display_text(str(row.get("gene") or ""), "", "", summary)
    return summary


def hidden_drug_text(pgx: Mapping | None) -> tuple[set[tuple[str, str]], set[str], set[str]]:
    """The (gene, drug) pairs of the drug-gene results, their recommendation texts and their citations: the items whose citation
    `guideline_citation` sends through `display_text`."""
    rows = (pgx or {}).get("actionable_findings") or []
    return ({(str(a.get("gene")), str(a.get("drug"))) for a in rows}, {str(a.get("recommendation") or "") for a in rows} - {""},
            {str(a.get("guideline") or "") for a in rows} - {""})


def guideline_citation(gene: str, citation: str | None, hidden_citations: Iterable[str]) -> str:
    """A gene's guideline citation as printed: through `display_text` when it is the citation of a drug-gene result, as written
    otherwise (a gene with no drug-gene result keeps its citation)."""
    citation = str(citation or "")
    return display_text(gene, "", "", citation) if citation and citation in set(hidden_citations) else citation


def hla_clinical_text(allele: str, label: str, status: str, text: str | None) -> str:
    """One clinical line of an HLA allele (`pgx.hla.HLA_TAGS`) as printed: a "Drug —" line goes through `display_text`; a disease
    line is not drug text and prints as written."""
    return display_text(allele, str(label), status, text) if str(label).startswith("Drug") else str(text or "")


def program_dose_figure(figure: object, *, mode: str = POINTER) -> str:
    """A dose figure the program computed itself, such as the drug-response simulation's dose factor: "" in every mode, so no output
    prints it (the label goes with it). The default prints the pointer in the notes beside it; OFFICIAL_GUIDELINE prints CPIC's own
    text, never GenomeLens dosing."""
    if mode not in MODES:
        raise ValueError(f"unknown display mode {mode!r}; one of {MODES}")
    return ""


def displayable_variants(variants: Iterable[Mapping[str, Any]]) -> list[dict[str, Any]]:
    """The curated variant rows as a written file carries them: a copy of each row with its medicine-category "what to do" and its
    cross-references into a medicine category through the policy. The rows passed in are not changed: the economics read them."""
    out = []
    for v in variants:
        row = dict(v)
        if row.get("recommendation"):
            row["recommendation"] = variant_advice(v)
        xrefs = row.get("cross_references")
        if isinstance(xrefs, list) and xrefs:
            row["cross_references"] = [dict(x, implication=cross_reference_advice(x, str(v.get("gene") or "")))
                                       if isinstance(x, Mapping) and x.get("implication") else x for x in xrefs]
        out.append(row)
    return out


# ── OFFICIAL_GUIDELINE: CPIC's own rows (off by default, pending the owner's decision) ──

@dataclass(frozen=True)
class CpicRow:
    population: str             # "" for the general population
    strength: str               # CPIC's classification: Strong, Moderate, Optional, No Recommendation
    text: str                   # CPIC's text, byte for byte as data/cpic_cc0/drug_table.json holds it


@dataclass(frozen=True)
class OfficialGuideline:
    rows: tuple[CpicRow, ...]
    issuer: str
    guideline: str
    snapshot_date: str
    level: str                  # the pair's CPIC level from pair_levels.json; per gene for a multi-gene row; "" when none
    url: str
    flagged: bool

    def display(self) -> str:
        texts = [(f"[{r.population}] " if r.population else "") + r.text + (f" (CPIC strength: {r.strength})" if r.strength else "")
                 for r in self.rows]
        source = (f"Source: {self.issuer}, {self.guideline}" + (f", CPIC level {self.level}" if self.level else "")
                  + (f", CPIC database snapshot {self.snapshot_date}" if self.snapshot_date else "") + (f", {self.url}" if self.url else "") + ".")
        return " ".join([*texts, source, *([FLAG_LABEL] if self.flagged else [])])


@functools.cache
def _load_table(path: str) -> tuple[dict, tuple[dict, ...]]:
    p = Path(path)
    if not p.exists():
        return {}, ()
    d = json.loads(p.read_text(encoding="utf-8"))
    return dict(d.get("provenance") or {}), tuple(d.get("drugs") or ())


@functools.cache
def _load_pairs(path: str) -> dict[tuple[str, str], tuple[str, str]]:
    """(upper-case gene, lower-case drug) -> (CPIC level, the guideline's name); a retired pair has no level and is left out."""
    p = Path(path)
    if not p.exists():
        return {}
    rows = json.loads(p.read_text(encoding="utf-8")).get("pairs") or []
    return {(str(r["gene"]).upper(), str(r["drug"]).lower()): (str(r["cpic_level"]), str(r.get("guideline") or "")) for r in rows
            if r.get("gene") and r.get("drug") and r.get("cpic_level") and r["cpic_level"] != "Retired"}


def _key(name: str) -> str:
    return re.sub(r"\s+", " ", re.sub(r"\([^)]*\)", "", name)).strip().lower()


def _same_phenotype(cpic_name: str, wanted: str) -> bool:
    """CPIC's phenotype name against the one asked for, by name ("Intermediate Metabolizer (IM)") or by the engine's code ("IM")."""
    if _key(cpic_name) == _key(wanted):
        return True
    code = RESULT_CODES.get(cpic_name)
    return bool(code) and code in ({wanted.strip().upper()} | set(re.findall(r"\(([A-Z]{2,3})\)", wanted)))


def _one_drug(drug: str, drugs: Sequence[dict]) -> dict | None:
    """The one CPIC drug a label names, or None when it names none or several (a class label such as "PPIs (omeprazole, ...)")."""
    words = {w.lower() for w in _WORD.findall(drug or "")}
    whole = (drug or "").strip().lower()
    hits = [d for d in drugs if str(d.get("drug_name") or "").lower() in words or str(d.get("drug_name") or "").lower() == whole]
    return hits[0] if len({str(d.get("drug_name")).lower() for d in hits}) == 1 else None


def official_guideline(gene: str | Sequence[str], drug: str, phenotype: str | Sequence[str], *, actionable: bool = False,
                       table: Path = CPIC_TABLE, pairs: Path = CPIC_PAIRS) -> OfficialGuideline | None:
    """CPIC's rows for exactly this gene (or genes), drug and phenotype (one per gene), with their attribution; None when CPIC holds
    no such row, the label names no single CPIC drug, or the genes and phenotypes do not pair up."""
    genes = (gene,) if isinstance(gene, str) else tuple(gene)
    phenos = (phenotype,) if isinstance(phenotype, str) else tuple(phenotype)
    if not genes or len(genes) != len(phenos) or not all(genes) or not all(phenos):
        return None
    wanted = {str(g).upper(): str(p) for g, p in zip(genes, phenos, strict=True)}
    provenance, drugs = _load_table(str(table))
    entry = _one_drug(drug, drugs)
    if entry is None:
        return None
    rows = []
    for r in entry.get("recommendations") or ():
        named = [str(x).partition(" ") for x in r.get("phenotypes") or ()]
        if not named or {g.upper() for g, _s, _p in named} != set(wanted):
            continue
        if all(_same_phenotype(p, wanted[g.upper()]) for g, _s, p in named) and r.get("text"):
            pops = [p for p in r.get("populations") or () if p and p != "general"]
            rows.append(CpicRow(", ".join(pops), str(r.get("classification") or ""), str(r["text"])))
    if not rows:
        return None
    name = str(entry["drug_name"]).lower()
    pair_rows = {g: _load_pairs(str(pairs)).get((g, name), ("", "")) for g in wanted}
    levels = {g: lv for g, (lv, _gl) in pair_rows.items()}
    level = next(iter(levels.values())) if len(levels) == 1 else ", ".join(f"{g} {lv}" for g, lv in levels.items() if lv)
    # The guideline's name: CPIC's own, from the pair table; else the head of the drug's summary; else the drug's name.
    named = sorted({gl for _lv, gl in pair_rows.values() if gl})
    head = _GUIDELINE_HEAD.match(str(entry.get("dosing_recommendation") or ""))
    return OfficialGuideline(
        rows=tuple(rows), issuer=ISSUER,
        guideline="; ".join(f"CPIC guideline ({gl})" for gl in named) if named else head.group(1) if head else f"CPIC guideline for {entry['drug_name']}",
        snapshot_date=str(provenance.get("cpic_snapshot_date") or provenance.get("date_accessed") or ""),
        level=level, url=", ".join(str(u) for u in entry.get("guideline_urls") or ()),
        flagged=bool(actionable) and all(lv in FLAG_LEVELS for lv in levels.values()))


# ── cancer-treatment evidence from CIViC (an optional pack; nothing here runs unless a page or the card holds an item) ──

#: printed at the end of every statement of cancer-treatment evidence, as `DRUG_TEXT_POINTER` is for a pharmacogenomic result: the program names the drugs the item names and
#: sends the reader to the guideline
CANCER_TREATMENT_POINTER = "See the guideline for this drug and cancer type."
CANCER_TREATMENT_LABEL = "Cancer-treatment evidence from CIViC"
#: the emergency card's category for it, and the only CIViC evidence levels the card lists (A: validated, B: clinical)
CANCER_TREATMENT_CATEGORY = "Cancer Treatment Evidence (CIViC)"
CANCER_TREATMENT_CARD_LEVELS = frozenset({"A", "B"})
#: the genes the pharmacogenomics card and the emergency card speak to by hand, kept even when CPIC's table is absent from a checkout
_PGX_CARD_GENES = frozenset({
    "DPYD", "TPMT", "NUDT15", "UGT1A1", "SLCO1B1", "CYP2C19", "CYP2C9", "CYP2D6", "CYP3A5", "CYP3A4", "CYP2B6", "CYP4F2", "VKORC1", "G6PD", "NAT2", "ABCG2", "CFTR", "IFNL3",
    "HLA-A", "HLA-B", "HLA-C", "MT-RNR1", "BCHE", "RYR1", "CACNA1S"})


@functools.cache
def _pair_genes(path: str) -> frozenset[str]:
    """Every gene of CPIC's gene-drug pair table (upper case), retired pairs included: the gene is still one CPIC defines."""
    p = Path(path)
    if not p.exists():
        return frozenset()
    rows = json.loads(p.read_text(encoding="utf-8")).get("pairs") or []
    return frozenset(str(r["gene"]).upper() for r in rows if r.get("gene"))


def pgx_covers(gene: str, *, pairs: Path = CPIC_PAIRS) -> bool:
    """Whether the pharmacogenomics module already speaks to this gene's drugs: it is one of the genes the PGx card and the emergency card name, or CPIC lists a gene-drug pair for it
    in `data/cpic_cc0/pair_levels.json`. That is wider than the genes the card scores, on purpose: a gene CPIC defines carries the pointer to CPIC's guideline and never a second drug
    statement from another source. False for an empty name."""
    g = str(gene or "").strip().upper()
    return bool(g) and (g in _PGX_CARD_GENES or g in _pair_genes(str(pairs)))


def cancer_treatment_pointer() -> str:
    """The one pointer sentence a CIViC drug-response row ends with. Other modules ask for it here and keep no copy of its words."""
    return CANCER_TREATMENT_POINTER


def cancer_treatment_text(drugs: Iterable[str], level: str, disease: str = "", citation: str = "", *, level_word: str = "") -> str:
    """The text an output prints for one CIViC item of drug-response evidence for a germline variant: the label, the drug names, CIViC's evidence level (with its own word for it), the
    disease and the citation, then `CANCER_TREATMENT_POINTER`. Never the evidence statement, the item's significance (what the drug does for or against the variant's carrier) or any
    instruction: none of them is an argument. "" when no drug is named, because there is then nothing to print."""
    names = [str(d).strip() for d in (drugs or ()) if str(d).strip()]
    if not names:
        return ""
    lv = str(level or "").strip()
    head = CANCER_TREATMENT_LABEL + (f" (evidence level {lv}" + (f", {level_word}" if level_word else "") + ")" if lv else "")
    bits = [", ".join(names)] + [b for b in (str(disease or "").strip(), str(citation or "").strip()) if b]
    return f"{head}: {'; '.join(bits)}. {CANCER_TREATMENT_POINTER}"


def cancer_treatment_card(gene: str, variant: str, drugs: Iterable[str], level: str, *, level_word: str = "") -> tuple[str, str]:
    """(title, detail) of one emergency-card entry for CIViC drug-response evidence: the title names the gene, the variant and the drugs; the detail is the evidence level and the
    pointer and nothing else. ("", "") for a level other than A or B, or when no drug is named."""
    names = [str(d).strip() for d in (drugs or ()) if str(d).strip()]
    lv = str(level or "").strip()
    if not names or lv not in CANCER_TREATMENT_CARD_LEVELS:
        return "", ""
    return (f"{gene} {variant} — {', '.join(names)}", f"CIViC evidence level {lv}" + (f" ({level_word})" if level_word else "") + f". {CANCER_TREATMENT_POINTER}")
