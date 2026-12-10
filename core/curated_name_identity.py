# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Curated rows whose NAME is not the variant their rsID is: a check, and a flag carried on the row.

ROUTE 02 (clinical genomics), lane B milestone B5, 2026-11-22; the HEOR-RWE review of 2026-11-18, Q8 step 1. The curated
table (`data/snp_database.json`) names each row by gene and variant ("CHEK2 1100delC") and keys it by rsID. The allele
checks (`core.tier1.curated_letter_countable`, and the verdicts in `core.curated_identity`) ask whether the STORED
ALLELE is registered at the rsID's site, so they cannot see a row whose rsID is a DIFFERENT variant from the one its
name states: every letter such a row stores is registered there. The review found such rows; the historical allele
reconciliation table records one of them (`data/allele_reconciliation.tsv`, rs28897696: GENE_MISMATCH, BRCA1).

Two checks, each from data a run already holds:

  VARIANT CLASS  the row's name states an insertion, deletion, duplication or frameshift, and the GRCh38 coordinate
                 registry (`core.rsid_coordinates`, the one tier 1 reads) places the rsID at a single-base
                 substitution site. A name that declares itself a proxy or tag is not checked.
  GENE           the named gene lies on chromosomes other than the one the registry places the rsID on. Where a gene lies
                 is HGNC's word, from a committed snapshot (`data/hgnc_gene_chromosomes.json`, E-423, 2026-11-28), so the check
                 runs in EVERY run, with no ClinVar table installed; for a symbol the snapshot does not hold, the ClinVar tables
                 (the pathogenic table AND the uncertain and conflicting one, E-168) are asked when they are installed. A name that
                 is not a gene symbol (a region) is not checked, and neither is a gene neither source knows.

  RSID STATUS    dbSNP no longer holds the rsID as a current variant (merged into another, withdrawn, or never there), from a committed
                 snapshot of dbSNP build 157 for the curated rows (`data/validation/curated_rows_dbsnp_b157.tsv`, E-425). The row is kept
                 under its rsID; the note says what became of it.
  NAME           the row names a variant other than the one its rsID is, where the two differ although the gene is right: a short explicit
                 list (`NAME_NOTES`), each entry read against dbSNP's MANE annotation.

A row that fails is FLAGGED: its note says what the rsID is. It is not corrected, not refused and not neutralized here:
the row is curated content, its correction is the curator's, and a curated row that a check questions still surfaces
in the run, with the note beside it.

    python -m core.curated_name_identity  list the curated rows the checks flag
"""
from __future__ import annotations

import csv
import functools
import gzip
import json
import re
from collections.abc import Iterable, Mapping
from pathlib import Path
from typing import Any

from core.paths import reference_dir
from core.variant_norm import bare_chrom

ROOT = Path(__file__).resolve().parent.parent
CURATED_PATH = ROOT / "data" / "snp_database.json"
RECONCILIATION_PATH = ROOT / "data" / "allele_reconciliation.tsv"
GENE_MAP_PATH = ROOT / "data" / "rsid_gene_map.tsv"
HGNC_PATH = ROOT / "data" / "hgnc_gene_chromosomes.json"
B157_PATH = ROOT / "data" / "validation" / "curated_rows_dbsnp_b157.tsv"

#: Curated rows whose NAME states another variant than their rsID is although the gene is right (review round R8, E-425; dbSNP build 157, MANE): rsID -> what the rsID is.
#: Flagged on the row, not corrected: the name and the text under it are the curator's.
NAME_NOTES: dict[str, str] = {
    # RC4a (2026-12-01): empty. CYP2B6 rs2279343 (K262R, named *9) was retired, and WFS1 rs1801214's name (it said R611H) was corrected.
}
#: The folder `risk.clinical_variants.CLINVAR_DIR` names; `core` sits below `risk` and cannot import it.
CLINVAR_DIR = reference_dir() / "clinvar"   # under GENOMELENS_HOME (core/paths.py), this checkout unless set

#: HGVS-style indel names: "1100delC", "R608del", "1278insTATC", "c.35dupG", "1007fs". Lowercase, as HGVS writes them,
#: so "Delta32" and a word like "Parkinson's" do not match by accident.
_HGVS_INDEL = re.compile(r"(?:(?<=\d)|(?<=[A-Z])|\b)(?:del|ins|dup)(?:[ACGTN]+)?(?![a-z])|(?<=\d)fs\b")
_INDEL_WORDS = re.compile(r"\b(?:insertion|deletion|duplication|frameshift)\b|\bdelta ?32\b|\bI/D\b", re.I)
_PROXY = re.compile(r"\b(?:proxy|tag|tagging)\b", re.I)
_GENE_SYMBOL = re.compile(r"^[A-Z0-9][A-Z0-9-]*$")


def name_states_an_indel(name: str) -> bool:
    """Whether a curated row's name states an insertion, deletion, duplication or frameshift allele (and does not
    declare itself a proxy or tag for one)."""
    text = str(name or "")
    if _PROXY.search(text):
        return False
    return bool(_HGVS_INDEL.search(text) or _INDEL_WORDS.search(text))


def _single_base(coord) -> bool:
    alts = coord.alt_alleles
    return len(str(coord.ref or "")) == 1 and bool(alts) and all(len(a) == 1 for a in alts)


def _site(coord) -> str:
    return f"chr{bare_chrom(str(coord.chrom))}:{int(coord.pos):,} (GRCh38)"


@functools.lru_cache(maxsize=1)
def _placements() -> dict[str, str]:
    """rsID -> where a committed table places it, with the table named: dbSNP's genes from `data/rsid_gene_map.tsv` (the
    gene authority `core.curated_identity` reads) first, else the historical allele reconciliation table."""
    out: dict[str, str] = {}
    for path, column, label in ((GENE_MAP_PATH, "dbsnp_genes", "dbSNP places it in {} (data/rsid_gene_map.tsv)"),
                                (RECONCILIATION_PATH, "gene_authoritative",
                                 "the historical allele reconciliation table places it in {}")):
        try:
            with path.open(encoding="utf-8") as fh:
                for row in csv.DictReader(fh, delimiter="\t"):
                    gene = (row.get(column) or "").strip()
                    if gene and row.get("rsid") and row["rsid"] not in out:
                        out[row["rsid"]] = label.format(gene.replace(",", ", "))
        except OSError:
            continue
    return out


_CHROM_CACHE: dict = {}


def _clinvar_gene_tables() -> list[Path]:
    """The installed distilled tables of one build that name a gene for every record: the pathogenic and likely pathogenic
    table, then (when it is there) the uncertain and conflicting one. GRCh38 is used when installed, else GRCh37."""
    for build in ("grch38", "grch37"):
        plp = CLINVAR_DIR / f"clinvar_plp_{build}.tsv.gz"
        if plp.exists():
            watch = CLINVAR_DIR / f"clinvar_watch_{build}.tsv.gz"
            return [plp, watch] if watch.exists() else [plp]
    return []


def gene_chromosomes(genes: Iterable[str]) -> dict[str, frozenset[str]]:
    """The chromosomes ClinVar records each named gene on, from the installed distilled tables (GRCh38, else GRCh37).

    BOTH TABLES (2026-11-27, ledger E-168). It used to read the pathogenic table alone, which has no record for a gene
    without a pathogenic or likely pathogenic variant, so a row named for one (PNPLA3, VAV3, MEF2D, LIN28B, TLR6 ...) was
    never checked: 26 rows whose gene lies on another chromosome than their rsID went unflagged. The uncertain and
    conflicting table carries a gene symbol for 18,000 genes. Empty when no table is installed: the gene check is then
    not made, and `check` says nothing about genes.

    The tables are read ONCE per process for the genes asked about, and again only for genes not asked about before (a gene
    the tables do not hold is remembered too): a run asks for every gene of the curated table in one call, and a test that asks
    about a few genes of its own database must not pay for a scan of 2.9 million lines each time."""
    want = {g for g in (str(x or "").strip() for x in genes) if _GENE_SYMBOL.match(g)}
    paths = _clinvar_gene_tables()
    if not paths or not want:
        return {}
    files = tuple((str(p), p.stat().st_mtime_ns, p.stat().st_size) for p in paths)
    if _CHROM_CACHE.get("files") != files:                    # a different or rewritten table: forget everything read from the old one
        _CHROM_CACHE.clear()
        _CHROM_CACHE.update(files=files, done=set(), found={})
    done: set[str] = _CHROM_CACHE["done"]
    found: dict[str, set[str]] = _CHROM_CACHE["found"]
    missing = want - done
    if missing:
        for path in paths:
            with gzip.open(path, "rt") as fh:
                next(fh, None)
                for line in fh:
                    p = line.split("\t", 7)
                    # the gene is column 7 of both tables; it is the LAST column of the uncertain table, so it carries the newline
                    if len(p) > 6 and (gene := p[6].rstrip("\n")) in missing:
                        found.setdefault(gene, set()).add(bare_chrom(p[0]))
        done |= missing
    return {g: frozenset(found[g]) for g in want if g in found}


@functools.lru_cache(maxsize=1)
def _b157() -> dict[str, tuple[str, str]]:
    """rsID -> (dbSNP build 157 status, the rsID it was merged into) for the curated rows; empty if the snapshot cannot be read."""
    try:
        with B157_PATH.open(encoding="utf-8", newline="") as fh:
            lines = [ln for ln in fh if not ln.startswith("#")]
        return {r["rsid"]: (r["status"], r["merged_into"]) for r in csv.DictReader(lines, delimiter="\t")}
    except (OSError, KeyError, csv.Error):
        return {}


def _rsid_status_note(rsid: str) -> tuple[str, str]:
    """(status, the sentence for the row's note) for an rsID that dbSNP build 157 no longer holds as a current variant; ("CURRENT", "") otherwise."""
    status, merged = _b157().get(rsid, ("CURRENT", ""))
    if status == "MERGED":
        return status, f"dbSNP has merged {rsid} into {merged}; the row is kept under the old rsID, which an input that prints it still matches."
    if status == "WITHDRAWN_OR_NOPOS":
        return status, f"dbSNP has withdrawn {rsid} or holds no current placement for it, so a sequenced input cannot be matched to this row; only a chip that prints the old rsID can reach it."
    if status == "NOT_FOUND":
        return status, f"dbSNP does not hold {rsid}; only an input that prints this rsID can reach this row."
    return "CURRENT", ""


@functools.lru_cache(maxsize=1)
def _hgnc_snapshot() -> dict[str, frozenset[str]]:
    """symbol -> the chromosomes of the HGNC gene it names, by its current symbol, a previous one or an alias (`tools/builders/build_hgnc_gene_chromosomes.py`); empty if the file cannot be read."""
    try:
        doc = json.loads(HGNC_PATH.read_text(encoding="utf-8"))
        return {g: frozenset(v["chromosomes"]) for g, v in doc["genes"].items()}
    except (OSError, ValueError, KeyError, TypeError):
        return {}


def curated_gene_chromosomes(genes: Iterable[str]) -> dict[str, frozenset[str]]:
    """Where each named gene lies: HGNC's chromosomes from the committed snapshot (E-423, every run), and for a symbol the snapshot does not hold, ClinVar's from the
    installed tables when there are any. HGNC wins where both speak: ClinVar's chromosome for a symbol that two genes have shared is not the gene's."""
    want = {g for g in (str(x or "").strip() for x in genes) if _GENE_SYMBOL.match(g)}
    snap = _hgnc_snapshot()
    out = {g: snap[g] for g in want if g in snap}
    rest = want - set(out)
    if rest:
        out.update(gene_chromosomes(rest))
    return out


def check(rsid: str, entry: Mapping[str, Any], gene_chroms: Mapping[str, frozenset[str]] | None = None) -> dict | None:
    """The identity check for one curated row, or None when it passes or cannot be placed. `gene_chroms` comes from
    `gene_chromosomes`; without it the gene check is not made."""
    from core.rsid_coordinates import lookup
    coord = lookup(rsid)
    gene, name = str(entry.get("gene") or ""), str(entry.get("name") or "")
    class_mismatch = gene_mismatch = False
    named_on: frozenset[str] | None = None
    chrom = ""
    if coord is not None:
        chrom = bare_chrom(str(coord.chrom))
        class_mismatch = name_states_an_indel(name) and _single_base(coord)
        named_on = (gene_chroms or {}).get(gene)
        gene_mismatch = bool(named_on) and chrom not in named_on
    status, status_sentence = _rsid_status_note(rsid)
    name_what = NAME_NOTES.get(rsid, "")
    if not (class_mismatch or gene_mismatch or status_sentence or name_what):
        return None
    elsewhere = _placements().get(rsid, "")
    texts: list[str] = []
    if class_mismatch or gene_mismatch:
        what = []
        if class_mismatch:
            what.append(f"a single-base substitution site, so it is not the {name!r} the row names")
        if gene_mismatch:
            on = ", ".join(sorted(named_on or ()))
            what.append(f"on chromosome {chrom}, while {gene} lies on chromosome {on}")
        texts.append(f"the GRCh38 coordinate registry places {rsid} at {_site(coord)}, " + "; and ".join(what) + "."
                     + (f" {elsewhere[0].upper()}{elsewhere[1:]}." if elsewhere else "")
                     + " The genotype shown is the genotype at this rsID, not at the variant the row names.")
    if name_what:
        texts.append(f"{rsid} is {name_what}. The genotype shown is the genotype at this rsID, not at the variant the row names.")
    if status_sentence:
        texts.append(status_sentence)
    return {"rsid": rsid, "row": f"{gene} {name}".strip(), "site": _site(coord) if coord is not None else "", "class_mismatch": class_mismatch,
            "gene_mismatch": gene_mismatch, "name_mismatch": bool(name_what), "rsid_status": status if status_sentence else None,
            "placement": elsewhere or None, "note": "Flagged, not corrected: " + " ".join(texts)}


def identity_note(rsid: str, entry: Mapping[str, Any], gene_chroms: Mapping[str, frozenset[str]] | None = None) -> str:
    """The note a flagged row carries, or "" for a row that passes."""
    found = check(rsid, entry, gene_chroms)
    return "" if found is None else found["note"]


def audit(database: Mapping[str, Mapping[str, Any]] | None = None,
          gene_chroms: Mapping[str, frozenset[str]] | None = None) -> list[dict]:
    """Every curated row the checks flag, in rsID order. `database` defaults to `data/snp_database.json`."""
    db = database if database is not None else json.loads(CURATED_PATH.read_text(encoding="utf-8"))
    return [f for rsid in sorted(db) if (f := check(rsid, db[rsid], gene_chroms)) is not None]


def main() -> int:
    db = json.loads(CURATED_PATH.read_text(encoding="utf-8"))
    chroms = curated_gene_chromosomes(str(e.get("gene") or "") for e in db.values())
    rows = audit(db, chroms)
    print(f"{len(rows)} curated row(s) flagged" + ("" if chroms else " (no gene chromosomes available: gene check not made)"))
    for r in rows:
        print(f"  {r['rsid']}  {r['row']}\n    {r['note']}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
