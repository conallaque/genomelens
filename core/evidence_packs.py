# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Optional, local evidence packs: gene-level context that sits beside findings the program already reports.

Layer: L0 foundation (reads `reference/evidence_packs/` and the committed ClinGen extract; no network, no other layer).

WHAT A PACK IS. A small public table, downloaded once by `python setup.py --evidence-packs` into `reference/evidence_packs/<pack>/`, that the report pages read
when they are written. A pack adds a line of CONTEXT about a gene (what a curated resource says about it); it never makes a call, never changes a call, a status,
a headline or an economic row, and the values here are never an input to any calculation. With no pack installed every function here returns an empty result and the
pages are exactly what they were (`tests/unit/test_evidence_packs_not_installed.py`). Nothing is looked up on the web at analysis time.

THE PACKS.
  clingen_dosage    ClinGen dosage sensitivity: each gene's haploinsufficiency and triplosensitivity scores (CC0 1.0). One file, refreshed daily at the source.
  clingen_validity  ClinGen gene-disease validity (CC0 1.0). No download: it reads the extract that ships in `data/clingen/` and records which snapshots those are.
  g2p               Gene2Phenotype: gene-disease pairs with their allelic requirement and mutation consequence (EMBL-EBI terms of use). The OMIM and MIM
                    columns are dropped when the file is read in (a third party's rights), and the free-text comments with them.
  mane              MANE: the standard transcript of each gene (MANE Select) and the extra clinical transcripts (MANE Plus Clinical) (NCBI, no restrictions).
  gencc             GenCC: each gene-disease pair's harmonized classification and the submitters behind it (CC0 1.0). The one large download (about 26 MB, approved by the
                    owner), read in once and kept as a slim table: the OMIM identifier and original-title columns and the free-text notes are never carried.

WHERE THE DATA STAYS. Each pack is a folder with a record (`pack.json`) written last, so a pack with no record is not installed. The record names the files, their sizes and
SHA-256, the source URL, the version and the retrieval date; `record()` returns None for a missing, unreadable, mismatched or damaged record and `status()` says which.

PINNING. Each source file is pinned here by SHA-256 and size as retrieved on `PackSpec.retrieved`. A file whose name carries its release (the G2P download, MANE v1.5) must
match the pin or it is refused and an installed copy is left alone. A file the source rewrites in place (ClinGen's dosage list, daily; the GenCC export) cannot match
tomorrow: it is installed when its structure checks out, and the record says it is not the reviewed copy. Each download is capped at `PackSpec.max_bytes` (5 MB, except GenCC's).
"""
from __future__ import annotations

import csv
import gzip
import hashlib
import io
import json
import os
import re
import time
from collections.abc import Callable
from dataclasses import dataclass
from pathlib import Path

from core.paths import reference_dir

SCHEMA = "genomelens-evidence-pack/1"
ROOT_NAME = "evidence_packs"
RECORD_NAME = "pack.json"
#: A download larger than this is refused before it is read (every pack's file is far smaller; the cap is the project's limit for these files).
MAX_DOWNLOAD_BYTES = 5 * 1024 * 1024
#: A compressed file that expands past this is refused (a damaged or hostile archive).
MAX_EXPANDED_BYTES = 64 * 1024 * 1024
#: A file with fewer rows than this is not the table it is taken for (a login page, an error page, a truncated file) and is refused.
MIN_ROWS = {"clingen_dosage": 1000, "mane": 1000, "g2p": 100, "gencc": 5000}
DATA_DIR = Path(__file__).resolve().parents[1] / "data" / "clingen"

CLINGEN_ATTRIBUTION = "Clinical Genome Resource. https://clinicalgenome.org"
#: The papers the packs ask to be cited (PubMed records read 2026-12-13).
CITATIONS = {
    "clingen": ("Rehm HL et al. ClinGen--the Clinical Genome Resource. N Engl J Med 2015;372:2235-2242 (PMID 26014595); "
                "ClinGen Consortium. The Clinical Genome Resource (ClinGen): advancing genomic knowledge through global curation. Genet Med 2025;27:101228 (PMID 39404758)."),
    "g2p": "Thormann A et al. Flexible and scalable diagnostic filtering of genomic variants using G2P with Ensembl VEP. Nat Commun 2019;10:2373 (PMID 31147538).",
    "gencc": "DiStefano MT et al. The Gene Curation Coalition: a global effort to harmonize gene-disease evidence resources. Genet Med 2022;24:1732-1742 (PMID 35507016).",
    "mane": "Morales J et al. A joint NCBI and EMBL-EBI transcript set for clinical genomics and research. Nature 2022;604:310-315 (PMID 35388217).",
}


@dataclass(frozen=True)
class PackSpec:
    pack: str
    name: str
    url: str | None             # None: the pack reads data that ships with the program and downloads nothing
    filename: str               # the source file's name (and, for a pack that keeps it as it is, the stored name)
    sha256: str                 # of the source file as retrieved on `retrieved`
    size: int                   # bytes of the source file as retrieved
    version: str
    retrieved: str
    rolling: bool               # the source rewrites this file in place, so a different hash is a newer copy, not a fault
    asset: str                  # the key of its row in core.data_licence.ASSETS
    stored: str                 # the file the pack's reader opens, inside the pack folder (empty for a pack with no stored file)
    max_bytes: int = MAX_DOWNLOAD_BYTES      # the largest download accepted (GenCC's export, approved by the owner at about 26 MB, is the one that is not 5 MB)


PACKS: dict[str, PackSpec] = {
    "clingen_dosage": PackSpec(
        pack="clingen_dosage", name="ClinGen dosage sensitivity",
        url="https://ftp.clinicalgenome.org/ClinGen_gene_curation_list_GRCh38.tsv", filename="ClinGen_gene_curation_list_GRCh38.tsv",
        sha256="1460af50551b4df7828bd87aed5c43653ff152e4fc392eed7673d72e8f013768", size=250818,
        version="gene curation list, GRCh38; the file's own header is dated 13 Dec 2026 and the source rewrites it daily",
        retrieved="2026-12-13", rolling=True, asset="evidence_pack_clingen_dosage", stored="ClinGen_gene_curation_list_GRCh38.tsv"),
    "clingen_validity": PackSpec(
        pack="clingen_validity", name="ClinGen gene-disease validity",
        url=None, filename="", sha256="", size=0,
        version="the extract in data/clingen/ (gene_validity.json and inheritance_modes.json; each file's own record gives its ClinGen date)",
        retrieved="2026-12-01", rolling=False, asset="evidence_pack_clingen_validity", stored=""),
    "g2p": PackSpec(
        pack="g2p", name="Gene2Phenotype (G2P)",
        url="https://ftp.ebi.ac.uk/pub/databases/gene2phenotype/G2P_data_downloads/2026_11_28/allG2P_2026-11-28.csv.gz", filename="allG2P_2026-11-28.csv.gz",
        sha256="0873a10c3297b5c535a37c279ac26876b80dec90f0ef5349e03a7e864c5595cd", size=874095,
        version="G2P data download 2026_11_28", retrieved="2026-12-13", rolling=False, asset="evidence_pack_g2p", stored="g2p_gene_disease.tsv.gz"),
    "mane": PackSpec(
        pack="mane", name="MANE transcript set",
        url="https://ftp.ncbi.nlm.nih.gov/refseq/MANE/MANE_human/current/MANE.GRCh38.v1.5.summary.txt.gz", filename="MANE.GRCh38.v1.5.summary.txt.gz",
        sha256="d10ace2720681a3b2e0eefd9da4f551274a6b4141ac9bfd6a2565dfb6e9ad55c", size=1115288,
        version="MANE v1.5 (GRCh38 summary)", retrieved="2026-12-13", rolling=False, asset="evidence_pack_mane", stored="MANE.GRCh38.v1.5.summary.txt.gz"),
    "gencc": PackSpec(
        pack="gencc", name="GenCC gene-disease validity",
        url="https://thegencc.org/download/action/submissions-export-tsv?format=new", filename="gencc-submissions.tsv",
        sha256="b2ae17f35cab98dcc14572d5edeb3e3a1d1874ba7aeed0e7bed157bfd2b2ada8", size=26029403,
        version="GenCC submissions export (format=new), last modified Sun, 13 Dec 2026 06:01:32 GMT", retrieved="2026-12-13", rolling=True,
        asset="evidence_pack_gencc", stored="gencc_gene_disease.tsv.gz", max_bytes=30 * 1024 * 1024),
}
PACK_ORDER = tuple(PACKS)

#: the columns the G2P file must have to be read, and the ones the pack keeps. Nothing else is written: the OMIM and MIM identifier columns, the free-text comments,
#: the phenotype and publication lists and the mechanism-evidence columns are left behind.
G2P_KEEP = ("g2p id", "gene symbol", "hgnc id", "disease name", "disease MONDO", "allelic requirement", "confidence", "variant consequence", "molecular mechanism",
            "panel", "date of last review")
DOSAGE_REQUIRED = ("Gene Symbol", "Haploinsufficiency Score", "Haploinsufficiency Description", "Triplosensitivity Score", "Triplosensitivity Description", "Date Last Evaluated")
MANE_REQUIRED = ("symbol", "HGNC_ID", "RefSeq_nuc", "Ensembl_nuc", "MANE_status")
#: the GenCC columns the pack keeps, by the export's own names. The export also carries OMIM identifiers and OMIM's original titles (`disease_original_curie`,
#: `disease_original_title`, `submitted_as_disease_id`, `submitted_as_disease_name`), the submitters' own free-text notes and several submission fields; none is carried.
GENCC_KEEP = ("gene_curie", "gene_symbol", "disease_curie", "disease_title", "classification_title", "moi_title", "submitter_title")


# ── where a pack lives, and whether it is installed ─────────────────────────────────────────────────────────────────────────────────────────

def pack_root() -> Path:
    """`reference/evidence_packs/` under the setup home (read each time, so a test or an operator can point it elsewhere)."""
    return reference_dir() / ROOT_NAME


def pack_dir(pack: str) -> Path:
    return pack_root() / pack


def _sha256(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for block in iter(lambda: f.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def _read_record(pack: str) -> tuple[dict | None, str]:
    """(the pack's record, "") when the folder holds a sound one; otherwise (None, why)."""
    path = pack_dir(pack) / RECORD_NAME
    if not path.is_file():
        return None, "no record"
    try:
        rec = json.loads(path.read_text(encoding="utf-8"))
    except (OSError, ValueError):
        return None, "the record cannot be read"
    if not isinstance(rec, dict) or rec.get("schema") != SCHEMA or rec.get("pack") != pack or not isinstance(rec.get("files"), list):
        return None, "the record is not this pack's"
    for f in rec["files"]:
        if not isinstance(f, dict) or not isinstance(f.get("name"), str) or "/" in f["name"] or f["name"].startswith("."):
            return None, "the record names a file it should not"
        p = pack_dir(pack) / f["name"]
        try:
            if p.stat().st_size != f.get("bytes"):
                return None, f"{f['name']} is not the size the record states"
        except OSError:
            return None, f"{f['name']} is missing"
    return rec, ""


_VERIFIED: dict[str, tuple] = {}
_PARSED: dict[str, tuple] = {}


def _signature(pack: str, rec: dict) -> tuple:
    out = []
    for p in [pack_dir(pack) / RECORD_NAME] + [pack_dir(pack) / f["name"] for f in rec["files"]]:
        st = p.stat()
        out.append((str(p), st.st_size, st.st_mtime_ns))
    return tuple(out)


def record(pack: str) -> dict | None:
    """The pack's record when it is installed and its files are the ones the record names (sizes and SHA-256), else None."""
    rec, _why = status_record(pack)
    return rec


def _build_is_commercial() -> bool:
    """The same reading of GENOMELENS_BUILD the other license-gated readers use: commercial unless it says research, personal or noncommercial."""
    return os.environ.get("GENOMELENS_BUILD", "commercial").strip().lower() not in ("research", "personal", "noncommercial")


def status_record(pack: str) -> tuple[dict | None, str]:
    from core.data_licence import usable
    ok, _why = usable(PACKS[pack].asset, commercial=_build_is_commercial())        # the registry decides whether this build may use the pack (all four are permitted)
    if not ok:
        return None, "refused: its license row does not allow this build to use it"
    rec, why = _read_record(pack)
    if rec is None:
        return None, why
    try:
        sig = _signature(pack, rec)
    except OSError:
        return None, "a file cannot be read"
    if _VERIFIED.get(pack, (None,))[0] != sig:
        for f in rec["files"]:
            try:
                if _sha256(pack_dir(pack) / f["name"]) != f.get("sha256"):
                    _VERIFIED.pop(pack, None)
                    return None, f"{f['name']} does not match its recorded SHA-256"
            except OSError:
                return None, "a file cannot be read"
        _VERIFIED[pack] = (sig,)
    return rec, ""


def installed(pack: str) -> bool:
    return record(pack) is not None


def status(pack: str) -> tuple[str, str]:
    """("installed" | "not installed" | "damaged", detail) for `setup.py --check` and the setup record."""
    rec, why = status_record(pack)
    if rec is not None:
        return "installed", f"{rec.get('version', '')}, retrieved {rec.get('retrieved', '')}"
    if why == "no record":
        return "not installed", ""
    return ("refused", why) if why.startswith("refused") else ("damaged", why)


def pack_info(pack: str) -> dict | None:
    """What a page says about where a pack's data came from: version, retrieval date, attribution. None when it is not installed."""
    rec = record(pack)
    if rec is None:
        return None
    return {"pack": pack, "name": PACKS[pack].name, "version": rec.get("version", ""), "retrieved": rec.get("retrieved", ""), "attribution": rec.get("attribution", ""),
            "terms": rec.get("terms", "")}


def _parsed(pack: str, parse: Callable[[Path], object], empty):
    """The pack's parsed data, read once for as long as its files do not change; `empty` when the pack is not installed."""
    rec = record(pack)
    if rec is None:
        return empty
    sig = _signature(pack, rec)
    hit = _PARSED.get(pack)
    if hit is None or hit[0] != sig:
        try:
            value = parse(pack_dir(pack))
        except (OSError, ValueError, KeyError, EOFError, csv.Error):
            return empty
        _PARSED[pack] = hit = (sig, value)
    return hit[1]


def _key(gene) -> str:
    return str(gene or "").strip().upper()


# ── ClinGen dosage sensitivity ────────────────────────────────────────────────────────────────────────────────────────────────────────────

#: ClinGen's own wording for each score, used only when the file's description column is empty. The scores are categories, not a scale: 30 means the gene is tied to a
#: recessive phenotype and 40 that dosage sensitivity is unlikely, so a score is never compared as a number.
DOSAGE_SCORE_TEXT = {"3": "Sufficient evidence for dosage pathogenicity", "2": "Some evidence for dosage pathogenicity", "1": "Little evidence for dosage pathogenicity",
                     "0": "No evidence available", "30": "Gene associated with autosomal recessive phenotype", "40": "Dosage sensitivity unlikely"}


def _text_lines(raw: bytes) -> list[str]:
    """The lines of a downloaded text file, split on newlines only (a stray control character inside a field is not a line break)."""
    if len(raw) > MAX_EXPANDED_BYTES:
        raise ValueError("file too large")
    return raw.decode("utf-8").replace("\r\n", "\n").split("\n")


def _tsv_with_header(lines: list[str], first_header_cell: str) -> tuple[list[str], list[list[str]]]:
    """The header cells (any leading # removed) and the rows after the header line, skipping the comment lines above it."""
    for i, line in enumerate(lines):
        if line.lstrip("#").startswith(first_header_cell):
            rows = list(csv.reader(lines[i + 1:], delimiter="\t"))
            return [c.strip() for c in next(csv.reader([line.lstrip("#")], delimiter="\t"))], rows
    raise ValueError(f"no header line starting {first_header_cell!r}")


def _parse_dosage_file(path: Path) -> dict[str, dict]:
    with open(path, "rb") as f:
        raw = f.read(MAX_EXPANDED_BYTES + 1)
    header, rows = _tsv_with_header(_text_lines(raw), "Gene Symbol")
    col = {name: i for i, name in enumerate(header)}
    missing = [c for c in DOSAGE_REQUIRED if c not in col]
    if missing:
        raise ValueError(f"columns missing: {missing}")

    def cell(r, name):
        i = col.get(name)
        return r[i].strip() if i is not None and i < len(r) else ""
    out: dict[str, dict] = {}
    for r in rows:
        gene = cell(r, "Gene Symbol")
        if not gene:
            continue
        out[_key(gene)] = {"gene": gene, "band": cell(r, "cytoBand"), "location": cell(r, "Genomic Location"),
                           "hi_score": cell(r, "Haploinsufficiency Score"), "hi_text": cell(r, "Haploinsufficiency Description"),
                           "ts_score": cell(r, "Triplosensitivity Score"), "ts_text": cell(r, "Triplosensitivity Description"),
                           "evaluated": cell(r, "Date Last Evaluated"), "hi_disease": cell(r, "Haploinsufficiency Disease ID"),
                           "ts_disease": cell(r, "Triplosensitivity Disease ID")}
    return out


def _parse_dosage(folder: Path) -> dict[str, dict]:
    return _parse_dosage_file(folder / PACKS["clingen_dosage"].stored)


def dosage_table() -> dict[str, dict]:
    return _parsed("clingen_dosage", _parse_dosage, {})


def dosage_for(gene) -> dict | None:
    """ClinGen's dosage-sensitivity row for the gene, or None (the pack is not installed, or ClinGen has not curated the gene)."""
    return dosage_table().get(_key(gene))


def score_text(score: str, description: str = "") -> str:
    """The words for one dosage score: the file's own description, else ClinGen's standard wording for the code, else a plain statement that none is given."""
    if description.strip():
        return description.strip()
    return DOSAGE_SCORE_TEXT.get(str(score).strip(), "no description in the file")


def triplosensitivity_established(gene) -> bool:
    """True only when the pack is installed and ClinGen scores the gene's triplosensitivity 3 (sufficient evidence). Every other state, including a pack that is
    not installed, is False; a score is read as a category, never as a number (30 is not larger than 3 in any sense that matters)."""
    row = dosage_for(gene)
    return bool(row) and row["ts_score"] == "3"


# ── ClinGen gene-disease validity (the extract that ships in data/clingen/) ─────────────────────────────────────────────────────────────────

CLASSIFICATION_ORDER = ("Definitive", "Strong", "Moderate", "Supportive", "Limited", "Disputed", "Refuted", "No Known Disease Relationship")
MOI_WORDS = {"AD": "autosomal dominant", "AR": "autosomal recessive", "XL": "X-linked", "SD": "semidominant", "MT": "mitochondrial", "UD": "undetermined"}


def validity_dates() -> tuple[str, str]:
    """(the date of gene_validity.json's ClinGen download, the date of the ClinGen file inheritance_modes.json was built from), each read from the file's own record, so the
    pack never states a date the data does not carry."""
    rows_doc = json.loads((DATA_DIR / "gene_validity.json").read_text(encoding="utf-8"))
    modes = json.loads((DATA_DIR / "inheritance_modes.json").read_text(encoding="utf-8"))
    rows_date = str((rows_doc.get("provenance") or {}).get("release") or "")
    m = re.search(r"clingen_gene_validity_(\d{4}-\d{2}-\d{2})", str(modes.get("source") or ""))
    if not rows_date or m is None:
        raise ValueError("the ClinGen extract does not name its dates")
    return rows_date, m.group(1)


def _parse_validity(_folder: Path) -> dict[str, list[dict]]:
    """Every curation either file holds, per gene. The later, fuller file (all classifications, for the genes and diseases the gene-detection screen reads) wins where both
    name the same disease and mode of inheritance; an entry only the earlier file holds (a Definitive, Strong or Moderate curation of another disease, or a Limited recessive
    one) is kept beside it, carrying its own snapshot date."""
    rows_date, modes_date = validity_dates()
    rows_doc = json.loads((DATA_DIR / "gene_validity.json").read_text(encoding="utf-8"))
    modes = json.loads((DATA_DIR / "inheritance_modes.json").read_text(encoding="utf-8"))
    out: dict[str, dict[tuple[str, str], dict]] = {}
    for r in rows_doc.get("rows", []):
        out.setdefault(_key(r["gene"]), {})[(r.get("mondo", ""), r.get("moi", ""))] = {
            "classification": r["classification"], "disease": r["disease"], "moi": r.get("moi", ""), "mondo": r.get("mondo", ""), "date": r.get("date", ""), "snapshot": rows_date}
    for block in ("genes", "limited_recessive"):
        for gene, entries in (modes.get(block) or {}).items():
            slot = out.setdefault(_key(gene), {})
            for e in entries:
                slot.setdefault((e.get("mondo", ""), e.get("moi", "")), {
                    "classification": e["classification"], "disease": e["disease"], "moi": e.get("moi", ""), "mondo": e.get("mondo", ""), "date": e.get("date", ""),
                    "snapshot": modes_date})
    final: dict[str, list[dict]] = {}
    for gene, slot in out.items():
        entries = list(slot.values())
        entries.sort(key=lambda e: (CLASSIFICATION_ORDER.index(e["classification"]) if e["classification"] in CLASSIFICATION_ORDER else len(CLASSIFICATION_ORDER), e["disease"]))
        final[gene] = entries
    return final


def validity_table() -> dict[str, list[dict]]:
    return _parsed("clingen_validity", _parse_validity, {})


def validity_for(gene) -> list[dict]:
    """ClinGen's gene-disease validity curations of the gene (classification, disease, mode of inheritance, date), strongest first; [] when the pack is not installed
    or ClinGen's extract holds none."""
    return list(validity_table().get(_key(gene), []))


# ── Gene2Phenotype ────────────────────────────────────────────────────────────────────────────────────────────────────────────────────────

CONFIDENCE_ORDER = ("definitive", "strong", "moderate", "limited", "disputed", "refuted")


def distill_g2p(raw: Path, out: Path) -> int:
    """Read G2P's gzipped CSV and write the slim table: only `G2P_KEEP` columns, sorted, in a gzip file with no timestamp (so the same input is the same file). The OMIM
    and MIM identifier columns, the comments and the long lists are never carried. Returns the row count; raises ValueError for a file that is not G2P's."""
    with gzip.open(raw, "rb") as gz:
        data = gz.read(MAX_EXPANDED_BYTES + 1)
    if len(data) > MAX_EXPANDED_BYTES:
        raise ValueError("the expanded file is too large")
    rd = csv.reader(io.StringIO(data.decode("utf-8"), newline=""))
    header = next(rd, None) or []
    missing = [c for c in G2P_KEEP if c not in header]
    if missing:
        raise ValueError(f"columns missing: {missing}")
    idx = [header.index(c) for c in G2P_KEEP]
    rows = [[r[i].strip() for i in idx] for r in rd if len(r) >= len(header)]
    if len(rows) < MIN_ROWS["g2p"]:
        raise ValueError(f"only {len(rows)} rows; this is not the G2P table")
    rows.sort(key=lambda r: (r[1].upper(), r[0]))
    buf = io.StringIO(newline="")
    w = csv.writer(buf, delimiter="\t", lineterminator="\n")
    w.writerow(G2P_KEEP)
    w.writerows(rows)
    with open(out, "wb") as f, gzip.GzipFile(filename="", fileobj=f, mode="wb", mtime=0) as gz:      # no file name or timestamp in the header: the same input is the same bytes
        gz.write(buf.getvalue().encode("utf-8"))
    return len(rows)


def _parse_g2p(folder: Path) -> dict[str, list[dict]]:
    with gzip.open(folder / PACKS["g2p"].stored, "rt", encoding="utf-8", newline="") as f:
        rd = csv.DictReader(f, delimiter="\t")
        if list(rd.fieldnames or ()) != list(G2P_KEEP):
            raise ValueError("unexpected columns")
        out: dict[str, list[dict]] = {}
        for r in rd:
            out.setdefault(_key(r["gene symbol"]), []).append({
                "g2p_id": r["g2p id"], "gene": r["gene symbol"], "disease": r["disease name"], "mondo": r["disease MONDO"], "allelic_requirement": r["allelic requirement"],
                "confidence": r["confidence"], "variant_consequence": r["variant consequence"], "molecular_mechanism": r["molecular mechanism"], "panel": r["panel"],
                "reviewed": r["date of last review"][:10]})
    for entries in out.values():
        entries.sort(key=lambda e: (CONFIDENCE_ORDER.index(e["confidence"]) if e["confidence"] in CONFIDENCE_ORDER else len(CONFIDENCE_ORDER), e["disease"]))
    return out


def g2p_table() -> dict[str, list[dict]]:
    return _parsed("g2p", _parse_g2p, {})


def g2p_for(gene) -> list[dict]:
    """Gene2Phenotype's gene-disease entries for the gene, strongest confidence first; [] when the pack is not installed or G2P has none."""
    return list(g2p_table().get(_key(gene), []))


# ── GenCC ─────────────────────────────────────────────────────────────────────────────────────────────────────────────────────────────

#: GenCC's harmonized classification terms, strongest first ("Supportive" is Orphanet's term, which the export carries as it is)
GENCC_ORDER = ("Definitive", "Strong", "Moderate", "Supportive", "Limited", "Disputed Evidence", "Refuted Evidence", "No Known Disease Relationship")
#: a cell of a kept column that looks like an OMIM identifier makes the file refused rather than stored: the pack carries none of OMIM's data
_OMIM_CELL = re.compile(r"\bOMIM\b|\bMIM:\s*\d", re.I)


def distill_gencc(raw: Path, out: Path) -> int:
    """Read GenCC's submissions export (tab-separated text, about 26 MB) and write the slim table: only `GENCC_KEEP` columns, sorted, in a gzip file with no timestamp (the same
    input is the same bytes). The OMIM identifier and title columns, the free-text notes and the other submission fields are never carried. Returns the row count; raises
    ValueError for a file that is not GenCC's, or whose kept columns hold an OMIM identifier."""
    if out.exists():
        out.unlink()
    limit = csv.field_size_limit(10_000_000)          # a submitter's notes field can be longer than the module's default
    try:
        with open(raw, encoding="utf-8", newline="") as f:
            rd = csv.reader(f, delimiter="\t")
            header = next(rd, None) or []
            missing = [c for c in GENCC_KEEP if c not in header]
            if missing:
                raise ValueError(f"columns missing: {missing}")
            idx = [header.index(c) for c in GENCC_KEEP]
            rows = []
            for r in rd:
                if len(r) < len(header):
                    continue
                row = [r[i].strip() for i in idx]
                if any(_OMIM_CELL.search(c) for c in row):
                    raise ValueError("a kept column holds an OMIM identifier")
                rows.append(row)
    finally:
        csv.field_size_limit(limit)
    if len(rows) < MIN_ROWS["gencc"]:
        raise ValueError(f"only {len(rows)} rows; this is not the GenCC export")
    rows.sort(key=lambda r: (r[1].upper(), r[2], r[4], r[6]))
    buf = io.StringIO(newline="")
    w = csv.writer(buf, delimiter="\t", lineterminator="\n")
    w.writerow(GENCC_KEEP)
    w.writerows(rows)
    with open(out, "wb") as f, gzip.GzipFile(filename="", fileobj=f, mode="wb", mtime=0) as gz:      # no file name or timestamp in the header
        gz.write(buf.getvalue().encode("utf-8"))
    return len(rows)


def _parse_gencc(folder: Path) -> dict[str, list[dict]]:
    """Per gene, one entry per disease (GenCC's MONDO id): its name, the modes of inheritance named, and for each classification the submitters that gave it."""
    with gzip.open(folder / PACKS["gencc"].stored, "rt", encoding="utf-8", newline="") as f:
        rd = csv.DictReader(f, delimiter="\t")
        if list(rd.fieldnames or ()) != list(GENCC_KEEP):
            raise ValueError("unexpected columns")
        grouped: dict[str, dict[str, dict]] = {}
        for r in rd:
            d = grouped.setdefault(_key(r["gene_symbol"]), {}).setdefault(r["disease_curie"], {"gene": r["gene_symbol"], "mondo": r["disease_curie"], "disease": r["disease_title"],
                                                                                               "moi": set(), "by_class": {}})
            if r["moi_title"]:
                d["moi"].add(r["moi_title"])
            names = d["by_class"].setdefault(r["classification_title"], set())
            if r["submitter_title"]:
                names.add(r["submitter_title"])
    rank = {c: i for i, c in enumerate(GENCC_ORDER)}
    out: dict[str, list[dict]] = {}
    for gene, diseases in grouped.items():
        entries = []
        for d in diseases.values():
            classes = sorted(d["by_class"].items(), key=lambda kv: (rank.get(kv[0], len(rank)), kv[0]))
            entries.append({"gene": d["gene"], "mondo": d["mondo"], "disease": d["disease"], "moi": sorted(d["moi"]),
                            "classifications": [{"classification": c, "submitters": sorted(names)} for c, names in classes],
                            "n_submitters": len({n for _c, names in classes for n in names})})
        entries.sort(key=lambda e: (rank.get(e["classifications"][0]["classification"], len(rank)), -e["n_submitters"], e["disease"]))
        out[gene] = entries
    return out


def gencc_table() -> dict[str, list[dict]]:
    return _parsed("gencc", _parse_gencc, {})


def gencc_for(gene) -> list[dict]:
    """GenCC's gene-disease entries for the gene, strongest classification first, each with the classifications given and the submitters behind each; [] when the pack is not
    installed or GenCC has none."""
    return list(gencc_table().get(_key(gene), []))


# ── MANE ──────────────────────────────────────────────────────────────────────────────────────────────────────────────────────────────────

def _parse_mane_file(path: Path) -> dict[str, dict]:
    with gzip.open(path, "rb") as gz:
        data = gz.read(MAX_EXPANDED_BYTES + 1)
    header, rows = _tsv_with_header(_text_lines(data), "NCBI_GeneID")
    col = {name: i for i, name in enumerate(header)}
    if [c for c in MANE_REQUIRED if c not in col]:
        raise ValueError("columns missing")
    out: dict[str, dict] = {}
    for r in rows:
        if len(r) < len(header):
            continue
        entry = {"refseq": r[col["RefSeq_nuc"]], "ensembl": r[col["Ensembl_nuc"]], "hgnc": r[col["HGNC_ID"]], "status": r[col["MANE_status"]]}
        slot = out.setdefault(_key(r[col["symbol"]]), {"select": None, "plus_clinical": []})
        if entry["status"] == "MANE Select":
            slot["select"] = entry
        elif entry["status"] == "MANE Plus Clinical":
            slot["plus_clinical"].append(entry)
    return out


def _parse_mane(folder: Path) -> dict[str, dict]:
    return _parse_mane_file(folder / PACKS["mane"].stored)


def mane_table() -> dict[str, dict]:
    return _parsed("mane", _parse_mane, {})


def mane_for(gene) -> dict | None:
    """{"select": {...} | None, "plus_clinical": [...]} for the gene, or None (the pack is not installed, or MANE lists no transcript for the gene)."""
    return mane_table().get(_key(gene))


def _accession(refseq: str) -> str:
    return str(refseq or "").strip().split(".")[0]


def mane_check(gene, transcript: str) -> dict | None:
    """How the transcript a page names compares with MANE: {"state": "select" | "plus_clinical" | "other", "select": the MANE Select RefSeq accession, "ensembl": its
    Ensembl accession, "plus_clinical": [RefSeq accessions], "release": the pack's version}; None when the pack is not installed or MANE lists nothing for the gene.
    "select" means the named transcript, version included, is MANE Select; a different version of the same accession is "other" (a version change is a different
    transcript sequence), and the answer names the MANE one."""
    row = mane_for(gene)
    info = pack_info("mane")
    if row is None or info is None or not transcript:
        return None
    named = str(transcript).strip()
    sel = row["select"]
    plus = [e["refseq"] for e in row["plus_clinical"]]
    same = (lambda a, b: _accession(a) == _accession(b)) if "." not in named else (lambda a, b: a == b)      # a name without a version is compared by accession
    if sel and same(named, sel["refseq"]):
        state = "select"
    elif any(same(named, p) for p in plus):
        state = "plus_clinical"
    else:
        state = "other"
    return {"state": state, "select": sel["refseq"] if sel else "", "ensembl": sel["ensembl"] if sel else "", "plus_clinical": plus, "release": info["version"]}


# ── installing (called by setup.py) ──────────────────────────────────────────────────────────────────────────────────────────────────────

def _attribution(pack: str, retrieved: str) -> tuple[str, str]:
    """(the attribution line a page prints, the terms in a few words) for a pack."""
    if pack == "clingen_validity":
        later, earlier = validity_dates()
        return f"{CLINGEN_ATTRIBUTION} (extracts of {earlier} and {later} that ship in data/clingen/)", "CC0 1.0"
    if pack == "clingen_dosage":
        return f"{CLINGEN_ATTRIBUTION} (accessed {retrieved})", "CC0 1.0"
    if pack == "gencc":
        return (f"GenCC, the Gene Curation Coalition, https://thegencc.org, and its contributing submitters (export retrieved {retrieved}); disease names are MONDO's (CC BY 4.0)",
                "CC0 1.0")
    if pack == "g2p":
        return f"Gene2Phenotype (G2P), EMBL-EBI, https://www.ebi.ac.uk/gene2phenotype (download of 2026-11-28, retrieved {retrieved})", "EMBL-EBI terms of use"
    return f"MANE, NCBI and EMBL-EBI; acknowledgment requested by the National Library of Medicine (retrieved {retrieved})", "NCBI: no restrictions"


def _write_record(pack: str, files: list[Path], source: dict, *, retrieved: str, version: str, matches_pinned: bool | None, extra: dict | None = None) -> None:
    attribution, terms = _attribution(pack, retrieved)
    rec = {"schema": SCHEMA, "pack": pack, "name": PACKS[pack].name, "version": version, "retrieved": retrieved, "installed": time.strftime("%Y-%m-%d"),
           "attribution": attribution, "terms": terms, "asset": PACKS[pack].asset, "source": source, "matches_pinned_copy": matches_pinned,
           "files": [{"name": p.name, "bytes": p.stat().st_size, "sha256": _sha256(p)} for p in files]}
    rec.update(extra or {})
    folder = pack_dir(pack)
    tmp = folder / (RECORD_NAME + ".part")
    tmp.write_text(json.dumps(rec, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    os.replace(tmp, folder / RECORD_NAME)
    _VERIFIED.pop(pack, None)
    _PARSED.pop(pack, None)


def check_source(pack: str, path: Path) -> tuple[bool, bool, str]:
    """(usable, matches the pinned copy, a message) for a downloaded source file. A file over the size cap is refused; one that differs from the pin is refused unless the
    source rewrites the file in place, in which case it is accepted (its structure is checked on install) and flagged as not the reviewed copy."""
    spec = PACKS[pack]
    size = path.stat().st_size
    if size > spec.max_bytes:
        return False, False, f"{path.name} is {size:,} bytes, over the {spec.max_bytes:,}-byte limit for this file"
    got = _sha256(path)
    if got == spec.sha256:
        return True, True, "matches the pinned copy"
    if spec.rolling:
        return True, False, (f"{path.name} differs from the copy reviewed on {spec.retrieved} (SHA-256 {spec.sha256[:12]}..., {spec.size:,} bytes; this one is {got[:12]}..., "
                             f"{size:,} bytes): the source rewrites it in place, so it is installed if its columns check out")
    return False, False, (f"{path.name} does not match its pin: expected SHA-256 {spec.sha256} ({spec.size:,} bytes), got {got} ({size:,} bytes). "
                          "Nothing was installed and any installed copy is kept.")


def install_downloaded(pack: str, staged: Path, last_modified: str | None = None) -> tuple[bool, str]:
    """Check a downloaded file against its pin, read it in to confirm its structure, and install it (the data first, the record last). Returns (installed, message). On any
    failure the folder is left as it was."""
    spec = PACKS[pack]
    if spec.url is None:
        return False, f"{pack} downloads nothing"
    ok, matches, msg = check_source(pack, staged)
    if not ok:
        return False, msg
    folder = pack_dir(pack)
    folder.mkdir(parents=True, exist_ok=True)
    target = folder / spec.stored
    tmp = target.with_name(target.name + ".part")
    try:
        if pack == "g2p":
            n = distill_g2p(staged, tmp)
            detail = f"{n:,} gene-disease rows kept (OMIM and MIM columns, comments and long lists left out)"
        elif pack == "gencc":
            n = distill_gencc(staged, tmp)
            detail = f"{n:,} submissions kept (OMIM identifier and title columns, notes and other submission fields left out; the raw export is not kept)"
        else:
            table = (_parse_dosage_file if pack == "clingen_dosage" else _parse_mane_file)(staged)      # the structure is proved before anything is written
            if len(table) < MIN_ROWS[pack]:
                raise ValueError(f"only {len(table)} genes; this is not the expected table")
            tmp.write_bytes(staged.read_bytes())
            detail = f"{len(table):,} genes"
    except (OSError, ValueError, EOFError, csv.Error, gzip.BadGzipFile, UnicodeDecodeError) as e:
        tmp.unlink(missing_ok=True)
        return False, f"{staged.name} could not be read as the {spec.name} table ({type(e).__name__}: {e}); nothing was installed and any installed copy is kept"
    os.replace(tmp, target)
    _write_record(pack, [target], {"url": spec.url, "bytes": staged.stat().st_size, "sha256": _sha256(staged), "name": staged.name, "last_modified": last_modified},
                  retrieved=time.strftime("%Y-%m-%d"), version=spec.version, matches_pinned=matches, extra={"detail": detail})
    return True, f"{spec.name}: installed ({detail}); {msg}"


def install_bundled(pack: str = "clingen_validity") -> tuple[bool, str]:
    """Switch on the gene-disease validity display. It downloads nothing: the record names the extract that ships in data/clingen/ and the size and SHA-256 of each file."""
    spec = PACKS[pack]
    files = [DATA_DIR / "gene_validity.json", DATA_DIR / "inheritance_modes.json"]
    if not all(f.is_file() for f in files):
        return False, "the ClinGen extract in data/clingen/ is not in this copy of the program"
    folder = pack_dir(pack)
    folder.mkdir(parents=True, exist_ok=True)
    try:
        later, earlier = validity_dates()
    except (OSError, ValueError):
        return False, "the ClinGen extract in data/clingen/ does not name its dates"
    attribution, terms = _attribution(pack, later)
    version = f"the extract in data/clingen/: gene_validity.json (ClinGen download of {later}) and inheritance_modes.json (ClinGen file of {earlier})"
    rec = {"schema": SCHEMA, "pack": pack, "name": spec.name, "version": version, "retrieved": later, "installed": time.strftime("%Y-%m-%d"),
           "attribution": attribution, "terms": terms, "asset": spec.asset, "source": {"bundled": [f"data/clingen/{f.name}" for f in files]},
           "matches_pinned_copy": None, "files": [], "bundled_files": [{"name": f.name, "bytes": f.stat().st_size, "sha256": _sha256(f)} for f in files]}
    tmp = folder / (RECORD_NAME + ".part")
    tmp.write_text(json.dumps(rec, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    os.replace(tmp, folder / RECORD_NAME)
    _VERIFIED.pop(pack, None)
    _PARSED.pop(pack, None)
    return True, f"{spec.name}: switched on (no download; reads the extract in data/clingen/)"
