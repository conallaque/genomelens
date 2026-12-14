# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Optional, local evidence packs: gene-level and variant-level context that sits beside findings the program already reports.

Layer: L0 foundation (reads `reference/evidence_packs/` and the committed ClinGen extract; no network, no other layer).

WHAT A PACK IS. A small public table, downloaded once by `python setup.py --evidence-packs` into `reference/evidence_packs/<pack>/`, that the report pages read
when they are written. A pack adds a line of CONTEXT about a gene or a variant (what a curated resource says about it); it never makes a call, never changes a call, a status,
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
  actionability_adult, actionability_pediatric
                    ClinGen clinical actionability (CC0 1.0): the released gene-condition topics of each context with ClinGen's overall score and a link to its report. The
                    export's outcome and intervention text, its component scores, the OMIM columns and the curators' names are never carried: no page of this program prints
                    what to do about a finding.
  civic             CIViC (CC0 1.0): the evidence items of a Rare or Common Germline variant (never a somatic, N/A, Unknown or Mixed one), matched exactly by gene and protein
                    change, or by dbSNP number against the file's own genotype, and by CLASS (owner, 2026-12-13): an item CIViC names "Mutation" (or by its gene alone) matches a
                    variant the program reports in that gene as pathogenic or likely pathogenic for the person, and one it names "Loss-of-function" or "Truncating Mutation"
                    matches only a frameshift, stop-gain or canonical splice-site variant of that kind (never a VUS, a carrier-only finding or a limited-review finding; the page
                    says the match is by class). Predisposing items keep their level, direction and significance; Predictive (drug-response)
                    items keep the drug names, level, disease and citation and nothing of their significance, and are left out for a gene the pharmacogenomics module covers.
                    The free-text evidence statements are never carried.
  rmc               Regional missense constraint from the gnomAD v2.1.1 release (gnomAD's CC0 terms): the observed and expected missense counts of each region of a
                    transcript, read against a missense variant's amino-acid position (build-independent, matched by Ensembl transcript).

WHERE THE DATA STAYS. Each pack is a folder with a record (`pack.json`) written last, so a pack with no record is not installed. The record names the files, their sizes and
SHA-256, the source URL, the version and the retrieval date; `record()` returns None for a missing, unreadable, mismatched or damaged record and `status()` says which.

PINNING. Each source file is pinned here by SHA-256 and size as retrieved on `PackSpec.retrieved`. A file whose name carries its release (the G2P download, MANE v1.5) must
match the pin or it is refused and an installed copy is left alone. A file the source rewrites in place (ClinGen's dosage list, daily; the GenCC export) cannot match
tomorrow: it is installed when its structure checks out, and the record says it is not the reviewed copy. Each download is capped at `PackSpec.max_bytes` (5 MB, except GenCC's).
"""
from __future__ import annotations

import contextlib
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

from core import pgx_display_policy as _policy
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
#: the same sanity floors for the second wave of packs (rows kept, after the filters named in each distiller)
MIN_ACTIONABILITY_ROWS = 50
MIN_CIVIC_ROWS = 100
MIN_CIVIC_FILE_ROWS = 1000
MIN_RMC_ROWS = 5000
DATA_DIR = Path(__file__).resolve().parents[1] / "data" / "clingen"

CLINGEN_ATTRIBUTION = "Clinical Genome Resource. https://clinicalgenome.org"
#: The papers the packs ask to be cited (PubMed records read 2026-12-13).
CITATIONS = {
    "clingen": ("Rehm HL et al. ClinGen--the Clinical Genome Resource. N Engl J Med 2015;372:2235-2242 (PMID 26014595); "
                "ClinGen Consortium. The Clinical Genome Resource (ClinGen): advancing genomic knowledge through global curation. Genet Med 2025;27:101228 (PMID 39404758)."),
    "g2p": "Thormann A et al. Flexible and scalable diagnostic filtering of genomic variants using G2P with Ensembl VEP. Nat Commun 2019;10:2373 (PMID 31147538).",
    "gencc": "DiStefano MT et al. The Gene Curation Coalition: a global effort to harmonize gene-disease evidence resources. Genet Med 2022;24:1732-1742 (PMID 35507016).",
    "mane": "Morales J et al. A joint NCBI and EMBL-EBI transcript set for clinical genomics and research. Nature 2022;604:310-315 (PMID 35388217).",
    "civic": "Griffith M et al. CIViC is a community knowledgebase for expert crowdsourcing the clinical interpretation of variants in cancer. Nat Genet 2017;49:170-174 (PMID 28138153).",
    "rmc": ("Chao KR et al. The landscape of regional missense mutational intolerance quantified from 125,748 exomes. bioRxiv 2024 (preprint; PMID 38645134, "
            "doi:10.1101/2024.04.11.588920)."),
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
    "actionability_adult": PackSpec(
        pack="actionability_adult", name="ClinGen clinical actionability (adult)",
        url="https://actionability.clinicalgenome.org/ac/Adult/api/summ?format=tsv", filename="clingen_actionability_adult.tsv",
        sha256="b796210e867b5dd33772abbca25457a1e794d09b9dc6ff269957868bec3b602c", size=118787,
        version="ClinGen Clinical Actionability summary export, adult context (api/summ?format=tsv); the source rewrites it as topics are released", retrieved="2026-12-13",
        rolling=True, asset="evidence_pack_clingen_actionability", stored="actionability_adult.tsv.gz"),
    "actionability_pediatric": PackSpec(
        pack="actionability_pediatric", name="ClinGen clinical actionability (pediatric)",
        url="https://actionability.clinicalgenome.org/ac/Pediatric/api/summ?format=tsv", filename="clingen_actionability_pediatric.tsv",
        sha256="78d2fce872505ef7a9eec83ed8c834066124cef47f23d547e5c9027181933fe5", size=100759,
        version="ClinGen Clinical Actionability summary export, pediatric context (api/summ?format=tsv); the source rewrites it as topics are released", retrieved="2026-12-13",
        rolling=True, asset="evidence_pack_clingen_actionability", stored="actionability_pediatric.tsv.gz"),
    "civic": PackSpec(
        pack="civic", name="CIViC germline evidence",
        url="https://civicdb.org/downloads/01-Dec-2026/01-Dec-2026-ClinicalEvidenceSummaries.tsv", filename="01-Dec-2026-ClinicalEvidenceSummaries.tsv",
        sha256="f0939052f19ee64154061ed6183a9cdc1e406a96db90fccce14fcddcda427d08", size=4257293,
        version="CIViC release of 01-Dec-2026 (ClinicalEvidenceSummaries), last modified Tue, 01 Dec 2026 00:20:15 GMT", retrieved="2026-12-13", rolling=False,
        asset="evidence_pack_civic", stored="civic_germline.tsv.gz"),
    "rmc": PackSpec(
        pack="rmc", name="Regional missense constraint",
        url="https://storage.googleapis.com/gcp-public-data--gnomad/release/2.1.1/regional_missense_constraint/gnomAD_v2.1.1_transcripts_with_rmc.tsv",
        filename="rmc_transcripts_with_rmc.tsv", sha256="a2785f7873e87c68213ebe1c7e39a9d49431f92753f598955455fe4bfcceb0fe", size=2184736,
        version="regional missense constraint from the gnomAD v2.1.1 release (transcripts_with_rmc), file last modified Tue, 31 Oct 2023 00:00:36 GMT", retrieved="2026-12-13",
        rolling=False, asset="evidence_pack_rmc", stored="rmc_regions.tsv.gz"),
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


# ── shared by the distillers of the second wave ───────────────────────────────────────────────────────────────────────────────────────────

def _write_slim_gz(out: Path, header: tuple[str, ...], rows: list[list[str]]) -> None:
    """Write a slim table as tab-separated text in a gzip file with no file name and no timestamp in its header, so the same input is the same bytes."""
    buf = io.StringIO(newline="")
    w = csv.writer(buf, delimiter="\t", lineterminator="\n")
    w.writerow(header)
    w.writerows(rows)
    with open(out, "wb") as f, gzip.GzipFile(filename="", fileobj=f, mode="wb", mtime=0) as gz:
        gz.write(buf.getvalue().encode("utf-8"))


def _read_tsv_file(path: Path, first_header_cell: str) -> tuple[list[str], list[list[str]]]:
    """(the header cells, the rows after the header) of a downloaded tab-separated file, whose header line may start with "# " (ClinGen's actionability export). The file is
    read as text through the csv module, so a quoted field that spans lines stays one field; a file larger than the expanded-size cap is refused."""
    if path.stat().st_size > MAX_EXPANDED_BYTES:
        raise ValueError("file too large")
    with open(path, encoding="utf-8", newline="") as f:
        rd = csv.reader(f, delimiter="\t")
        for r in rd:
            if r and r[0].lstrip("# ").strip() == first_header_cell:
                return [c.lstrip("# ").strip() for c in r], [row for row in rd if row]
    raise ValueError(f"no header line starting {first_header_cell!r}")


def _slim_rows(header: list[str], rows: list[list[str]], keep: tuple[str, ...]) -> list[list[str]]:
    """The `keep` columns of each row, by name, stripped. Raises ValueError for a column the file lacks."""
    missing = [c for c in keep if c not in header]
    if missing:
        raise ValueError(f"columns missing: {missing}")
    idx = [header.index(c) for c in keep]
    need = max(idx) + 1
    return [[r[i].strip() for i in idx] for r in rows if len(r) >= need]


def _parse_slim(path: Path, keep: tuple[str, ...]) -> list[dict]:
    """The rows of a slim table this module wrote, each a dict by column name; ValueError when its columns are not `keep`."""
    with gzip.open(path, "rt", encoding="utf-8", newline="") as f:
        rd = csv.DictReader(f, delimiter="\t")
        if list(rd.fieldnames or ()) != list(keep):
            raise ValueError("unexpected columns")
        return list(rd)


_HGNC_SYMBOL = re.compile(r"^[A-Za-z][A-Za-z0-9\-\.]{0,20}$")
#: a link taken from a downloaded file is kept only when it is an https address on the resource's own host
_SAFE_LINK_HOSTS = ("actionability.clinicalgenome.org", "civicdb.org")


def _safe_link(url: str) -> str:
    m = re.fullmatch(r"https://([A-Za-z0-9.\-]+)(/[A-Za-z0-9._~:/?#@!$&*+,;=%\-]*)?", str(url or "").strip())
    return str(url).strip() if m and m.group(1) in _SAFE_LINK_HOSTS else ""


# ── ClinGen clinical actionability ────────────────────────────────────────────────────────────────────────────────────────────────────────

#: the actionability export's columns the pack reads. What it keeps is `ACTIONABILITY_KEEP`; the export's outcome and intervention text, its four component scores, the
#: curators' names, the stage statuses and the OMIM gene and disease numbers are left behind, and nothing here ever prints what to do about a finding.
ACTIONABILITY_READ = ("docId", "curationType", "context", "releaseDate", "geneOrVariant", "disease", "status-overall", "overall", "contextIri")
ACTIONABILITY_KEEP = ("context", "doc_id", "gene", "disease", "overall", "release_date", "link")
ACTIONABILITY_CONTEXT = {"actionability_adult": "Adult", "actionability_pediatric": "Pediatric"}
ACTIONABILITY_PACKS = tuple(ACTIONABILITY_CONTEXT)
_RELEASE_DATE = re.compile(r"^[A-Za-z]{3}, (\d{1,2}) ([A-Za-z]{3}) (\d{4}) ")
_MONTHS = {m: f"{i:02d}" for i, m in enumerate(("Jan", "Feb", "Mar", "Apr", "May", "Jun", "Jul", "Aug", "Sep", "Oct", "Nov", "Dec"), 1)}


def _iso_date(rfc_like: str) -> str:
    """'Wed, 28 Jun 2023 00:00:00 -0000' as 2023-06-28; '' when the text is not in that form."""
    m = _RELEASE_DATE.match(rfc_like or "")
    return f"{m.group(3)}-{_MONTHS.get(m.group(2), '00')}-{int(m.group(1)):02d}" if m and m.group(2) in _MONTHS else ""


def distill_actionability(raw: Path, out: Path, context: str) -> int:
    """Read one ClinGen clinical actionability export (adult or pediatric, tab-separated) and write the slim table of its released gene-condition topics: one row per gene and
    overall score, `ACTIONABILITY_KEEP` columns only. A topic that is not Released (ClinGen retracted it), has no overall score, is a variant-condition topic or names no gene
    symbol is not kept. The link is kept only when it is an https address on ClinGen's actionability host. Returns the row count; raises ValueError for a file that is not
    this context's export, or whose kept columns hold an OMIM identifier."""
    if out.exists():
        out.unlink()
    header, rows = _read_tsv_file(raw, "docId")
    missing = [c for c in ACTIONABILITY_READ if c not in header]
    if missing:
        raise ValueError(f"columns missing: {missing}")
    col = {c: header.index(c) for c in ACTIONABILITY_READ}
    kept: set[tuple[str, ...]] = set()
    seen_context = set()
    for r in rows:
        if len(r) < len(header):
            continue
        seen_context.add(r[col["context"]].strip())
        if r[col["status-overall"]].strip() != "Released" or r[col["curationType"]].strip() != "Gene-Condition" or not r[col["overall"]].strip():
            continue
        for gene in r[col["geneOrVariant"]].split(","):
            gene = gene.strip()
            if _HGNC_SYMBOL.match(gene):
                kept.add((context, r[col["docId"]].strip(), gene, r[col["disease"]].strip(), r[col["overall"]].strip(), _iso_date(r[col["releaseDate"]]),
                          _safe_link(r[col["contextIri"]])))
    if seen_context - {context}:
        raise ValueError(f"this is not the {context} export (it names {sorted(seen_context)})")
    out_rows = sorted(([*k] for k in kept), key=lambda k: (k[2].upper(), k[1], k[4]))
    if any(_OMIM_CELL.search(c) for row in out_rows for c in row):
        raise ValueError("a kept column holds an OMIM identifier")
    if len(out_rows) < MIN_ACTIONABILITY_ROWS:
        raise ValueError(f"only {len(out_rows)} rows; this is not the ClinGen actionability export")
    _write_slim_gz(out, ACTIONABILITY_KEEP, out_rows)
    return len(out_rows)


def _overall_rank(overall: str) -> int:
    """The number at the front of ClinGen's overall score ('10CB' is 10); -1 for a score that has none ('IN')."""
    m = re.match(r"\d+", overall or "")
    return int(m.group()) if m else -1


def _parse_actionability(pack: str) -> dict[str, list[dict]]:
    """Per gene, one entry per topic: its disease, the highest of the overall scores its rows carry, how many different scores the topic carries, the release date and the link."""
    rows = _parse_slim(pack_dir(pack) / PACKS[pack].stored, ACTIONABILITY_KEEP)
    topics: dict[tuple[str, str], dict] = {}
    for r in rows:
        t = topics.setdefault((r["gene"], r["doc_id"]), {"context": r["context"], "doc_id": r["doc_id"], "gene": r["gene"], "disease": r["disease"], "scores": [],
                                                           "release_date": r["release_date"], "link": r["link"]})
        t["scores"].append(r["overall"])
    out: dict[str, list[dict]] = {}
    for (gene, _doc), t in topics.items():
        best = max(t["scores"], key=_overall_rank)
        out.setdefault(_key(gene), []).append({**{k: v for k, v in t.items() if k != "scores"}, "overall": best, "n_scored": len(t["scores"])})
    for entries in out.values():
        entries.sort(key=lambda e: (e["context"] != "Adult", -_overall_rank(e["overall"]), e["disease"]))
    return out


def actionability_table(pack: str) -> dict[str, list[dict]]:
    return _parsed(pack, lambda _folder: _parse_actionability(pack), {})


def actionability_for(gene) -> list[dict]:
    """ClinGen's clinical-actionability topics for the gene from whichever of the adult and pediatric packs is installed (adult first, then by the number at the front of the
    overall score, highest first): {context, doc_id, gene, disease, overall, n_scored (how many different scores the topic carries), release_date, link}. [] when neither is
    installed or ClinGen has none. The overall score is ClinGen's own notation and is shown as given; no text about what to do is read or kept."""
    out: list[dict] = []
    for pack in ACTIONABILITY_PACKS:
        out.extend(actionability_table(pack).get(_key(gene), []))
    out.sort(key=lambda e: (e["context"] != "Adult", -_overall_rank(e["overall"]), e["disease"]))
    return out


# ── CIViC germline evidence ────────────────────────────────────────────────────────────────────────────────────────────────────────────────

CIVIC_READ = ("molecular_profile", "disease", "therapies", "evidence_type", "evidence_direction", "evidence_level", "significance", "citation_id", "source_type", "citation",
              "rating", "evidence_status", "evidence_id", "variant_origin", "evidence_civic_url", "is_flagged")
CIVIC_KEEP = ("evidence_type", "gene", "variant", "disease", "therapies", "evidence_level", "evidence_direction", "significance", "rating", "citation", "pmid", "evidence_id",
              "variant_origin", "link")
#: the two kinds of evidence item the pack keeps, and the variant origins it keeps them for: a germline variant is inherited DNA, the DNA this program reads. An item whose origin
#: is Somatic, N/A, Unknown, Mixed or Combined describes a tumor (or says nothing about the origin) and is never kept.
CIVIC_TYPES = ("Predisposing", "Predictive")
CIVIC_ORIGINS = ("Rare Germline", "Common Germline")
#: CIViC's evidence levels, strongest first, with its own words for each
CIVIC_LEVELS = {"A": "validated", "B": "clinical", "C": "case study", "D": "preclinical", "E": "inferential"}
#: the class names CIViC gives a germline item that is about a gene's variants as a group, and the variants the program reports that each matches (owner, 2026-12-13). "mutation" (and a
#: profile that names only the gene) matches any variant reported as pathogenic for the person; "lof" ("Loss-of-function", "Truncating Mutation") only the types below, which are the
#: program's own names for a frameshift, a stop gain and a canonical splice-site change (the first or second base of an intron). Every other class name (an Alu insertion, promoter
#: methylation, a deletion or amplification, anything structural or somatic) stays unmatched.
CIVIC_LOF_TYPES = ("frameshift", "nonsense", "splice")
AA3 = {"Ala": "A", "Arg": "R", "Asn": "N", "Asp": "D", "Cys": "C", "Gln": "Q", "Glu": "E", "Gly": "G", "His": "H", "Ile": "I", "Leu": "L", "Lys": "K", "Met": "M", "Phe": "F",
       "Pro": "P", "Ser": "S", "Thr": "T", "Trp": "W", "Tyr": "Y", "Val": "V", "Sec": "U"}
AA1_TO_3 = {one: three for three, one in AA3.items()}
#: the residues a protein change may name. X, B, Z and J are not here: CIViC writes X for "any residue" as well as for a stop, so a name that uses it is not one exact change.
_ONE_LETTER = frozenset(AA3.values())
_PROTEIN_CHANGE = re.compile(
    r"^p\.\(?(?P<ref>[A-Z][a-z]{2})(?P<pos>\d+)"
    r"(?:(?P<fsalt>[A-Z][a-z]{2})fs(?:\*|Ter)(?P<fslen>\d+|\?)|(?P<alt>[A-Z][a-z]{2}|\*))\)?$")


def protein_change_key(hgvs_p: str) -> str:
    """The one-letter form of a protein change that CIViC names variants with, for exactly the changes this program's annotator names: a substitution (p.Tyr1853Cys is
    Y1853C), a stop (p.Arg186Ter and p.Arg186* are R186*) and a frameshift written in full (p.Pro968LeufsTer33 is P968LFSTER33, with its new residue and its stop
    position: p.Pro968Leufs*33 is the same). "" for anything else: a frameshift without its new residue or its length (p.Pro968fs), an insertion, a deletion, an extension,
    a synonymous or unknown change, or a name that is not a protein change. Two notations match only when this string is equal, so a frameshift at the same residue with
    a different new residue or a different length is a different variant."""
    m = _PROTEIN_CHANGE.match(str(hgvs_p or "").strip())
    if not m or m.group("ref") not in AA3:
        return ""
    ref, pos = AA3[m.group("ref")], m.group("pos")
    if m.group("fslen") is not None:
        alt = AA3.get(m.group("fsalt"), "")
        return f"{ref}{pos}{alt}FSTER{m.group('fslen')}" if alt else ""
    alt = m.group("alt")
    if alt in ("*", "Ter"):
        return f"{ref}{pos}*"
    return f"{ref}{pos}{AA3[alt]}" if alt in AA3 and AA3[alt] != ref else ""


def _civic_variant_key(name: str) -> str:
    """A CIViC variant name in the form `protein_change_key` gives, after a trailing parenthesized cDNA name ('P25L (c.74C>T)') is set aside: a substitution ('P25L'), a stop
    ('R186*' or 'R186Ter') or a frameshift written in full ('E55RfsTer11' and 'E55Rfs*11' both become 'E55RFSTER11'). "" for any other name: a frameshift named only by its
    first changed residue ('P968FS', 'A56fs'), one in the older 'fsX177' form, an exon deletion, a rearrangement, 'Loss-of-function', a dbSNP number, a name with a residue that
    is not one of the twenty (or selenocysteine) such as 'R186X', and a 'substitution' that changes nothing ('I1145I'). Those cannot equal a protein change the program names
    in full, so they are never matched."""
    n = re.sub(r"\s*\([^)]*\)\s*$", "", str(name or ""))
    n = re.sub(r"\s+", "", n).upper()
    m = re.fullmatch(r"([A-Z])(\d+)([A-Z])FS(?:\*|TER)(\d+|\?)", n)
    if m:
        ref, pos, alt, length = m.groups()
        return f"{ref}{pos}{alt}FSTER{length}" if ref in _ONE_LETTER and alt in _ONE_LETTER else ""
    m = re.fullmatch(r"([A-Z])(\d+)(?:\*|TER)", n)
    if m:
        return f"{m.group(1)}{m.group(2)}*" if m.group(1) in _ONE_LETTER else ""
    m = re.fullmatch(r"([A-Z])(\d+)([A-Z])", n)
    if m and m.group(1) in _ONE_LETTER and m.group(3) in _ONE_LETTER and m.group(1) != m.group(3):
        return f"{m.group(1)}{m.group(2)}{m.group(3)}"
    return ""


def civic_class_key(name) -> str:
    """"mutation" for a variant CIViC names by the class "Mutation", or not at all (the profile is the gene's name alone); "lof" for "Loss-of-function" or "Truncating Mutation" (also
    written "loss of function"); "" for every other name. Case and spacing are ignored; a name with anything added ("BRCA1 Mutation, Somatic") is not one of these classes."""
    n = re.sub(r"\s+", " ", str(name or "")).strip().lower()
    if n in ("", "mutation"):
        return "mutation"
    return "lof" if n in ("loss-of-function", "loss of function", "truncating mutation") else ""


def civic_rsid_key(name) -> str:
    """'rs2736100' for a variant CIViC (or a file) names by its dbSNP number alone ('RS2736100', 'rs681673'), else ''. A name that adds anything to the number (a genotype such as
    'RS67376798 HOMOZYGOSITY', a cDNA change, a second variant) is not a bare rsID and is not matched."""
    m = re.fullmatch(r"(?i)rs(\d{1,12})", str(name or "").strip())
    return f"rs{m.group(1)}" if m else ""


def _therapy_names(cell: str) -> list[str]:
    """The therapy names of a CIViC row (a comma-separated list), each once, in the order CIViC gives them."""
    return list(dict.fromkeys(t.strip() for t in str(cell or "").split(",") if t.strip()))


def distill_civic(raw: Path, out: Path) -> int:
    """Read CIViC's clinical evidence summaries (tab-separated) and write the slim table of the evidence items that bear on a germline variant: an accepted, unflagged item of type
    Predisposing, or of type Predictive that names a therapy and supports its association, for a variant whose origin is Rare Germline or Common Germline (never Somatic, N/A,
    Unknown, Mixed or Combined: those describe a tumor), for a single variant named exactly as a protein change the program's own annotator also writes (a substitution, a stop or a
    frameshift written in full with its new residue and length), by its dbSNP number alone, or by one of the classes of `civic_class_key` ('Mutation', 'Loss-of-function',
    'Truncating Mutation', or the gene's name alone). A frameshift named by its first changed residue, a combination, an exon deletion, a methylation or insertion name, any other
    class name and a name with a genotype added cannot be matched to a variant a page reports, so they are not kept. Only the `CIVIC_KEEP` columns are written: the evidence statement is never carried, a Predictive item keeps its drug names and level and not its
    significance, and Prognostic, Diagnostic, Functional and Oncogenic evidence is not kept at all. Returns the row count; raises ValueError for a file that is not CIViC's."""
    if out.exists():
        out.unlink()
    header, rows = _read_tsv_file(raw, "molecular_profile")
    missing = [c for c in CIVIC_READ if c not in header]
    if missing:
        raise ValueError(f"columns missing: {missing}")
    col = {c: header.index(c) for c in CIVIC_READ}

    def cell(r: list[str], name: str) -> str:
        return r[col[name]].strip()
    kept: dict[str, list[str]] = {}
    n_all = 0
    for r in rows:
        if len(r) < len(header):
            continue
        n_all += 1
        kind = cell(r, "evidence_type")
        if (kind not in CIVIC_TYPES or cell(r, "variant_origin") not in CIVIC_ORIGINS or cell(r, "evidence_status") != "accepted"
                or cell(r, "is_flagged").lower() == "true"):
            continue
        drugs = _therapy_names(cell(r, "therapies"))
        if kind == "Predisposing" and drugs:
            continue
        if kind == "Predictive" and (not drugs or cell(r, "evidence_direction") != "Supports"):
            continue                      # a Predictive item that does not support its association would print as one that does: its direction and significance are not printed
        m = re.fullmatch(r"([A-Za-z][A-Za-z0-9\-]*)(?: (\S.*))?", cell(r, "molecular_profile"))
        name = (m.group(2) or "") if m else ""
        if not m or re.search(r"\bAND\b|\bOR\b", name) or not (_civic_variant_key(name) or civic_rsid_key(name) or civic_class_key(name)):
            continue                      # a combination, or a name that is neither an exact protein change, a bare dbSNP number nor a matched class (a frameshift named by its first residue, an exon deletion)
        pmid = cell(r, "citation_id") if cell(r, "source_type") == "PubMed" and cell(r, "citation_id").isdigit() else ""
        kept[cell(r, "evidence_id")] = [kind, m.group(1), name, cell(r, "disease"), "|".join(drugs), cell(r, "evidence_level"), cell(r, "evidence_direction"),
                                        cell(r, "significance") if kind == "Predisposing" else "", cell(r, "rating"), cell(r, "citation"), pmid, cell(r, "evidence_id"),
                                        cell(r, "variant_origin"), _safe_link(cell(r, "evidence_civic_url"))]
    if n_all < MIN_CIVIC_FILE_ROWS:
        raise ValueError(f"only {n_all} rows; this is not the CIViC evidence export")
    out_rows = sorted(kept.values(), key=lambda k: (k[1].upper(), k[2].upper(), k[0], k[11].zfill(9)))
    if len(out_rows) < MIN_CIVIC_ROWS:
        raise ValueError(f"only {len(out_rows)} germline evidence rows; this is not the CIViC evidence export")
    _write_slim_gz(out, CIVIC_KEEP, out_rows)
    return len(out_rows)


_EMPTY_CIVIC: dict[str, dict] = {"protein": {}, "rsid": {}, "class": {}}


def _parse_civic(folder: Path) -> dict[str, dict]:
    protein: dict[tuple[str, str], list[dict]] = {}
    rsid: dict[str, list[dict]] = {}
    by_class: dict[tuple[str, str], list[dict]] = {}
    for r in _parse_slim(folder / PACKS["civic"].stored, CIVIC_KEEP):
        rs = civic_rsid_key(r["variant"])
        if rs:
            rsid.setdefault(rs, []).append(r)
        elif _civic_variant_key(r["variant"]):
            protein.setdefault((_key(r["gene"]), _civic_variant_key(r["variant"])), []).append(r)
        elif civic_class_key(r["variant"]):
            by_class.setdefault((_key(r["gene"]), civic_class_key(r["variant"])), []).append(r)
    order = {lv: i for i, lv in enumerate(CIVIC_LEVELS)}

    def number(text: str) -> int:
        return int(text) if str(text).isdigit() else 0                  # a rating CIViC leaves empty or writes as text sorts last
    for table in (protein, rsid, by_class):
        for entries in table.values():
            entries.sort(key=lambda e: (order.get(e["evidence_level"], len(order)), -number(e["rating"]), e["disease"], number(e["evidence_id"])))
    return {"protein": protein, "rsid": rsid, "class": by_class}


def civic_table() -> dict[str, dict]:
    """The installed CIViC table: {"protein": {(GENE, key): [items]}, "rsid": {"rs123": [items]}, "class": {(GENE, "mutation" or "lof"): [items]}}; all empty when the pack is not installed."""
    return _parsed("civic", _parse_civic, _EMPTY_CIVIC)


def _predisposing(rows: list[dict]) -> list[dict]:
    return [dict(e) for e in rows if e["evidence_type"] == "Predisposing"]


def _treatment_item(e: dict) -> dict:
    """What a page or the card may hold of a Predictive item: the gene, the variant as CIViC names it, the drug names, the disease, the evidence level, the citation and the
    record's address. Not its significance, its direction, its rating or any statement: none of them is stored for a Predictive item, and none is returned."""
    return {"gene": e["gene"], "variant": e["variant"], "drugs": [d for d in e["therapies"].split("|") if d], "disease": e["disease"], "evidence_level": e["evidence_level"],
            "citation": e["citation"], "pmid": e["pmid"], "evidence_id": e["evidence_id"], "variant_origin": e["variant_origin"], "link": e["link"]}


def civic_for(gene, hgvs_p: str) -> list[dict]:
    """CIViC's predisposing evidence items for this gene and exactly this protein change, matched by the form CIViC names a variant with (`protein_change_key`): strongest
    evidence level first, then highest rating. [] when the pack is not installed, the change has no such name, or CIViC has no item for it. Each is {evidence_type, gene,
    variant, disease, therapies, evidence_level, evidence_direction, significance, rating, citation, pmid, evidence_id, variant_origin, link}; no statement text is held."""
    key = protein_change_key(hgvs_p)
    return _predisposing(civic_table()["protein"].get((_key(gene), key), [])) if key else []


def civic_rsid_for(rsid) -> list[dict]:
    """CIViC's predisposing evidence items for a variant CIViC names by this dbSNP number alone, in the order of `civic_for`. [] when the pack is not installed or has none."""
    rs = civic_rsid_key(rsid)
    return _predisposing(civic_table()["rsid"].get(rs, [])) if rs else []


def civic_treatment_for(gene, hgvs_p: str) -> list[dict]:
    """CIViC's drug-response (Predictive) items for a germline variant, for this gene and exactly this protein change: {gene, variant, drugs, disease, evidence_level, citation, pmid,
    evidence_id, variant_origin, link}. [] when the pack is not installed, the change has no such name, CIViC has no item for it, or the gene is one the pharmacogenomics module
    already speaks to (`core.pgx_display_policy.pgx_covers`), so that no gene carries two drug statements."""
    key = protein_change_key(hgvs_p)
    if not key or _policy.pgx_covers(gene):
        return []
    return [_treatment_item(e) for e in civic_table()["protein"].get((_key(gene), key), []) if e["evidence_type"] == "Predictive"]


def civic_treatment_rsid_for(rsid) -> list[dict]:
    """The Predictive items of `civic_treatment_for`, for a variant CIViC names by this dbSNP number alone; the items of a gene the pharmacogenomics module covers are left out."""
    rs = civic_rsid_key(rsid)
    return [_treatment_item(e) for e in civic_table()["rsid"].get(rs, []) if e["evidence_type"] == "Predictive" and not _policy.pgx_covers(e["gene"])] if rs else []


def civic_class_for(gene, variant_type: str) -> list[dict]:
    """CIViC's items named by class for this gene, for a variant the program reports as pathogenic for the person (the caller's test; see `report.evidence_context.class_variants`) of this
    `variant_type` (the program's own: "frameshift", "nonsense", "splice", "missense", ...): the "Mutation" items for any type and the "Loss-of-function" items only for a type of
    `CIVIC_LOF_TYPES`. Each item is {evidence_type, gene, variant (CIViC's own name, "" for a gene-level profile), disease, drugs, evidence_level, ...} as `_treatment_item` or the
    predisposing row gives it; the Predictive items of a gene the pharmacogenomics module covers are left out. [] when the pack is not installed or CIViC has none."""
    out: list[dict] = []
    classes = ("mutation", "lof") if str(variant_type or "") in CIVIC_LOF_TYPES else ("mutation",)
    for cls in classes:
        for e in civic_table()["class"].get((_key(gene), cls), []):
            if e["evidence_type"] == "Predictive":
                if not _policy.pgx_covers(e["gene"]):
                    out.append(_treatment_item(e))
            else:
                out.append(dict(e))
    return out


def civic_rsids() -> list[str]:
    """The dbSNP numbers (lower case, in numeric order) of the variants CIViC names by their number alone and for which the pack holds an item that a page may show: a
    Predisposing item, or a Predictive one of a gene the pharmacogenomics module does not cover. [] when the pack is not installed. These are the only rsIDs to look up in a file."""
    table = civic_table()["rsid"]
    shown = [rs for rs, rows in table.items() if any(e["evidence_type"] == "Predisposing" or not _policy.pgx_covers(e["gene"]) for e in rows)]
    return sorted(shown, key=lambda rs: int(rs[2:]))


def genotype_letters(text) -> str:
    """A genotype as the file states it, in capital letters, when it is one or two bases (A, C, G or T); "" for a no-call ('--', '00', 'NN'), an insertion or deletion code, an
    empty cell or anything else. A genotype that is not read is not printed."""
    g = str(text or "").strip().upper()
    return g if re.fullmatch(r"[ACGT]{1,2}", g) else ""


def civic_file_matches(variants=(), genotypes=None, class_variants=()) -> list[dict]:
    """The CIViC germline evidence that belongs to what this file carries, as a list of entries:
      {"kind": "protein", gene, hgvs_p, zygosity, "predisposing": [], "treatment": [items]}   one per variant of `variants` (dicts with `gene`, `hgvs_p`, `zygosity`: the variants
                                                                                              the program's own gene screen read in the file) whose exact protein change CIViC
                                                                                              names in a Predictive item. (Predisposing items for these variants are the gene
                                                                                              screen page's own, beside the pathogenic rows.)
      {"kind": "rsid", rsid, genotype, "predisposing": [items], "treatment": [items]}         one per entry of `genotypes` (dbSNP number -> the file's own genotype) with a Predisposing
                                                                                              or Predictive item under that number.
      {"kind": "class", gene, variant (the reported variant), variant_type, zygosity, "predisposing": [items], "treatment": [items]}   one per variant of `class_variants` (dicts with `gene`,
                                                                                              `variant`, `variant_type`, `zygosity`: variants the program reports as pathogenic or likely
                                                                                              pathogenic FOR THE PERSON, chosen by the caller) that CIViC names by class (`civic_class_for`);
                                                                                              each item's own `variant` is CIViC's class name.
    An entry with no item is not made; protein entries come first, by gene and change, then class entries by gene and variant, then rsID entries in numeric order. [] when the pack is not installed. Nothing here says
    whether a genotype includes the allele an item is about: CIViC's export has no field for the allele."""
    if not installed("civic"):
        return []
    protein: list[dict] = []
    seen: set[tuple[str, str]] = set()
    for v in variants or ():
        gene, hp = str(v.get("gene") or "").strip(), str(v.get("hgvs_p") or "").strip()
        if not gene or not hp or (gene.upper(), hp) in seen:
            continue
        seen.add((gene.upper(), hp))
        items = civic_treatment_for(gene, hp)
        if items:
            protein.append({"kind": "protein", "gene": gene, "hgvs_p": hp, "zygosity": str(v.get("zygosity") or ""), "predisposing": [], "treatment": items})
    protein.sort(key=lambda m: (m["gene"].upper(), m["hgvs_p"]))
    by_class: list[dict] = []
    seen_class: set[tuple[str, str]] = set()
    for v in class_variants or ():
        gene, name = str(v.get("gene") or "").strip(), str(v.get("variant") or "").strip()
        if not gene or not name or (gene.upper(), name) in seen_class:
            continue
        seen_class.add((gene.upper(), name))
        items = civic_class_for(gene, str(v.get("variant_type") or ""))
        if items:
            by_class.append({"kind": "class", "gene": gene, "variant": name, "variant_type": str(v.get("variant_type") or ""), "zygosity": str(v.get("zygosity") or ""),
                             "predisposing": [e for e in items if "drugs" not in e], "treatment": [e for e in items if "drugs" in e]})
    by_class.sort(key=lambda m: (m["gene"].upper(), m["variant"]))
    by_rsid: list[dict] = []
    for raw_rs, raw_gt in (genotypes or {}).items():
        rs, gt = civic_rsid_key(raw_rs), genotype_letters(raw_gt)
        if not rs or not gt:
            continue
        pre, treat = civic_rsid_for(rs), civic_treatment_rsid_for(rs)
        if pre or treat:
            by_rsid.append({"kind": "rsid", "rsid": rs, "genotype": gt, "predisposing": pre, "treatment": treat})
    by_rsid.sort(key=lambda m: int(m["rsid"][2:]))
    return protein + by_class + by_rsid


def civic_card_items(matches) -> list[dict]:
    """The entries the emergency card may list, from `civic_file_matches`: the Predictive items of a variant the gene screen read (a protein-change entry) or reported as pathogenic for the person (a class entry) at CIViC evidence level A or
    B, one entry per gene, variant and level: {gene, variant, level, level_word, drugs}. An rsID entry is never listed (CIViC does not state the allele, so the page cannot show the
    person carries it). Strongest level first."""
    groups: dict[tuple[str, str, str], dict] = {}
    for m in matches or ():
        if m.get("kind") not in ("protein", "class"):
            continue
        for e in m["treatment"]:
            level = e["evidence_level"]
            if level not in _policy.CANCER_TREATMENT_CARD_LEVELS:
                continue
            variant = m["hgvs_p"] if m["kind"] == "protein" else m["variant"]
            g = groups.setdefault((level, m["gene"], variant), {"gene": m["gene"], "variant": variant, "level": level, "level_word": CIVIC_LEVELS.get(level, ""), "drugs": []})
            g["drugs"].extend(d for d in e["drugs"] if d not in g["drugs"])
    return [groups[k] for k in sorted(groups)]


# ── regional missense constraint ──────────────────────────────────────────────────────────────────────────────────────────────────────────

RMC_READ = ("transcript", "gene_name", "start_aa", "stop_aa", "obs", "exp", "oe", "chisq", "p_value")
RMC_KEEP = ("transcript", "start_aa", "stop_aa", "obs", "exp", "oe", "p_value")
_AA_POS = re.compile(r"^([A-Z][a-z]{2})(\d+)$")
#: the cutoff the preprint itself names for its most missense-depleted regions ("regions with less than 20% of their expected missense variation"). It is the only
#: threshold used: every region's counts, ratio and p-value are printed as the file gives them, and no other line is drawn here.
RMC_PREPRINT_OE = 0.2


def distill_rmc(raw: Path, out: Path) -> int:
    """Read the regional missense constraint table (tab-separated: one row per region of a transcript, with the amino-acid span, the observed and expected missense counts, their
    ratio and a chi-square and p-value) and write it slim: the `RMC_KEEP` columns only, with the numbers in a compact form. The table's genomic coordinates (GRCh37), gene
    names and ids and its chi-square are not kept, because the amino-acid span is build-independent and the transcript names the gene; no splicing score is read or kept.
    Returns the row count; raises ValueError for a file that is not this table or whose numbers do not parse."""
    if out.exists():
        out.unlink()
    header, rows = _read_tsv_file(raw, "transcript")
    missing = [c for c in RMC_READ if c not in header]
    if missing:
        raise ValueError(f"columns missing: {missing}")
    kept = _slim_rows(header, rows, RMC_READ)
    out_rows = []
    for r in kept:
        if not (re.fullmatch(r"ENST\d{11}", r[0]) and _AA_POS.match(r[2]) and _AA_POS.match(r[3])):
            raise ValueError("a region does not name an Ensembl transcript and amino-acid span")
        try:
            nums = [f"{float(x):.6g}" for x in r[4:9]]
        except ValueError as e:
            raise ValueError("a region's counts or statistics are not numbers") from e
        out_rows.append([r[0], r[2], r[3], nums[0], nums[1], nums[2], nums[4]])          # transcript, the two ends, observed, expected, observed/expected, p-value
    if len(out_rows) < MIN_RMC_ROWS:
        raise ValueError(f"only {len(out_rows)} rows; this is not the regional missense constraint table")
    out_rows.sort(key=lambda k: (k[0], int(_AA_POS.match(k[1]).group(2)), int(_AA_POS.match(k[2]).group(2))))
    _write_slim_gz(out, RMC_KEEP, out_rows)
    return len(out_rows)


def _parse_rmc(folder: Path) -> dict[str, list[dict]]:
    out: dict[str, list[dict]] = {}
    for r in _parse_slim(folder / PACKS["rmc"].stored, RMC_KEEP):
        a, b = _AA_POS.match(r["start_aa"]), _AA_POS.match(r["stop_aa"])
        sa, sb = (a.group(1), int(a.group(2))), (b.group(1), int(b.group(2)))
        lo, hi = (sa, sb) if sa[1] <= sb[1] else (sb, sa)        # a region of a minus-strand gene is written from its high amino acid to its low one
        out.setdefault(r["transcript"], []).append({"transcript": r["transcript"], "lo": lo[1], "hi": hi[1], "lo_aa": lo[0], "hi_aa": hi[0],
                                                    "obs": float(r["obs"]), "exp": float(r["exp"]), "oe": float(r["oe"]), "p_value": float(r["p_value"])})
    return out


def rmc_table() -> dict[str, list[dict]]:
    return _parsed("rmc", _parse_rmc, {})


def rmc_numbering_agrees(transcript: str, protein: str) -> bool:
    """Whether every region edge of the transcript's table names the residue the given protein has at that position. `protein` is the program's own reference protein for the
    transcript (one letter per residue); a table made on another version of the transcript can number it differently, and then no region is used. False when the pack is not
    installed or the transcript has no table."""
    regions = rmc_table().get(str(transcript or "").strip().split(".")[0], [])
    if not regions or not protein:
        return False
    return all(1 <= pos <= len(protein) and AA1_TO_3.get(protein[pos - 1]) == aa for g in regions for pos, aa in ((g["lo"], g["lo_aa"]), (g["hi"], g["hi_aa"])))


def rmc_for(transcript: str, position: int, ref_aa: str = "") -> list[dict]:
    """The regions of the transcript (an Ensembl id, with or without its version) that contain the amino-acid position, each {transcript, lo, hi, lo_aa, hi_aa, obs, exp, oe,
    p_value, below_preprint_cutoff}, where the last is True when fewer than `RMC_PREPRINT_OE` of the expected missense variants were observed. A position on the edge of two
    regions lies in both and both are returned. When `ref_aa` (three letters) is given and the position is an edge of a region, that edge's residue must be it; a region
    whose edge residue differs is dropped. [] when the pack is not installed or the transcript has no region table (the table lists only transcripts in which regions of
    differing tolerance were found, so an absent transcript says nothing)."""
    regions = rmc_table().get(str(transcript or "").strip().split(".")[0], [])
    out = []
    for g in regions:
        if not g["lo"] <= position <= g["hi"]:
            continue
        if ref_aa and ((position == g["lo"] and g["lo_aa"] != ref_aa) or (position == g["hi"] and g["hi_aa"] != ref_aa)):
            continue
        out.append({**g, "below_preprint_cutoff": g["oe"] < RMC_PREPRINT_OE})
    return out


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
    if pack in ACTIONABILITY_CONTEXT:
        return f"{CLINGEN_ATTRIBUTION} (clinical actionability, {ACTIONABILITY_CONTEXT[pack].lower()} context; accessed {retrieved})", "CC0 1.0"
    if pack == "civic":
        return f"CIViC, the Clinical Interpretation of Variants in Cancer, https://civicdb.org (release of 2026-12-01, retrieved {retrieved})", "CC0 1.0"
    if pack == "rmc":
        return f"Regional missense constraint table, which includes data from the gnomAD v2.1.1 release (https://gnomad.broadinstitute.org; retrieved {retrieved})", "gnomAD CC0 terms"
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


_WEB_PAGE_START = re.compile(rb"^\s*(?:\xef\xbb\xbf)?\s*(?:<!doctype\s+html|<html|<head|<body|<\?xml)", re.I)


def is_web_page(path: Path) -> bool:
    """Whether a downloaded or saved file is a web page (a host's bot challenge, a login page or an error page) in place of the data: its first bytes open an HTML or XML document."""
    try:
        with open(path, "rb") as f:
            head = f.read(1024)
    except OSError:
        return False
    return bool(_WEB_PAGE_START.match(head)) or b"<html" in head.lower()


def install_downloaded(pack: str, staged: Path, last_modified: str | None = None) -> tuple[bool, str]:
    """Check a downloaded (or saved) file against its pin, read it in to confirm its structure, and install it (the data first, the record last). Returns (installed, message).
    On any failure the folder is left as it was; a web page saved in place of the file is refused in plain words."""
    spec = PACKS[pack]
    if spec.url is None:
        return False, f"{pack} downloads nothing"
    if is_web_page(staged):
        return False, (f"{staged.name} is a web page, not the {spec.name} data file (a host's bot challenge, a sign-in page or an error page looks like this); "
                       "nothing was installed and any installed copy is kept. Save the file itself, not the page it is on")
    ok, matches, msg = check_source(pack, staged)
    if not ok:
        return False, msg
    folder = pack_dir(pack)
    created = not folder.exists()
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
        elif pack in ACTIONABILITY_CONTEXT:
            n = distill_actionability(staged, tmp, ACTIONABILITY_CONTEXT[pack])
            detail = (f"{n:,} released gene-condition rows kept (overall score and link only: the outcome and intervention text, the component scores, the OMIM columns and the "
                      "curators' names left out; the raw export is not kept)")
        elif pack == "civic":
            n = distill_civic(staged, tmp)
            detail = (f"{n:,} germline evidence items kept (Predisposing, and Predictive ones that support their association, for a Rare or Common Germline variant named as an exact "
                      "protein change or a dbSNP number; the statements, the significance of a Predictive item and all somatic evidence left out; the raw file is not kept)")
        elif pack == "rmc":
            n = distill_rmc(staged, tmp)
            detail = f"{n:,} regions kept (amino-acid spans and counts only; the GRCh37 coordinates left out; the raw file is not kept)"
        else:
            table = (_parse_dosage_file if pack == "clingen_dosage" else _parse_mane_file)(staged)      # the structure is proved before anything is written
            if len(table) < MIN_ROWS[pack]:
                raise ValueError(f"only {len(table)} genes; this is not the expected table")
            tmp.write_bytes(staged.read_bytes())
            detail = f"{len(table):,} genes"
    except (OSError, ValueError, EOFError, csv.Error, gzip.BadGzipFile, UnicodeDecodeError) as e:
        tmp.unlink(missing_ok=True)
        if created:
            with contextlib.suppress(OSError):
                folder.rmdir()                    # a first install that fails leaves no folder behind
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
