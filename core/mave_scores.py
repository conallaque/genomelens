# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Optional, local MaveDB pack: experimental functional-assay scores beside variants the program already reports.

Layer: L0 foundation (reads `reference/mavedb/`; no network, no other layer). The download is `tools/builders/build_mavedb_pack.py`, which
`python setup.py --mavedb` runs; this module checks what it fetched, distills it and writes the pack, and the report pages read it here.

WHAT A SCORE IS. A multiplexed assay of variant effect (a deep mutational scan, saturation genome editing) measures, in a laboratory, how each of
thousands of variants of one gene behaves in one experiment: protein abundance, enzyme activity, cell growth. MaveDB (https://www.mavedb.org) is the
public repository of those measurements, one "score set" per experiment, each with its own scale. A score here is shown as research evidence from that
experiment and nothing more: it never makes a call, never changes a call, a status, a headline or an economic row, carries no dollar value, and is never
an input to a calculation. With the pack not installed every function returns an empty answer and the pages are exactly what they were
(`tests/unit/test_mave_scores_not_installed.py`). Nothing is looked up on the web when a report is written.

LICENSES ARE PER SCORE SET. Only sets whose MaveDB license is CC0 or CC BY 4.0 are kept (`ALLOWED_LICENSES`); CC BY-SA, CC BY-NC-SA and "Other" sets are
skipped and counted. A set's license can change after publication, so the builder reads each set's own record again immediately before fetching its
scores and refuses one whose license is no longer allowed; the record here keeps each set's license and the date it was read, and a reader refuses a
set whose recorded license is not allowed. MaveDB's code is AGPL-3.0 and none of it is used: only the data, through its public API.

MATCHING IS EXACT OR NOTHING. A score set's own variant names count from the start of the sequence that was assayed, which is often a fragment: CYP2C9
p.Val470Ala in one set is p.Val472Ala on the protein. So nothing here reads those names. MaveDB maps each variant onto a reference sequence itself
(its "post-mapped" HGVS), and only that mapping is used, in two ways:
  * protein-level sets (variants named only at the protein level): a row is kept when MaveDB maps it onto the MANE Select protein of a gene the program
    reports on, accession and version exact, as one substitution (`p.Met18Thr`, `p.Gln23Ter`, `p.Ile1855=`). It is matched to a reported variant by
    gene and protein change, and only when the transcript the page names is that MANE Select transcript, version exact.
  * nucleotide-level sets (saturation genome editing and other sets that name nucleotide changes): several nucleotide changes can make the same amino-acid
    change and score differently (the assay also reads splicing), so a row is matched only by its exact GRCh38 allele (MaveDB's `g.` on a GRCh38
    chromosome accession, single-nucleotide changes only), and only on a page whose input is GRCh38.
A row MaveDB did not map, or mapped onto another transcript or protein, is not kept, and the record counts it. No position is ever derived from an offset.
So the TPMT VAMP-seq set and the NUDT15 combined set, which MaveDB did not map, keep no row.

ONLY WHAT A PAGE CAN SHOW. A protein-level score is shown only under a gene-detection or urologic condition, for the genes of those conditions, so protein-level
rows of any other gene are not stored and a protein-level set of a gene no page shows is not downloaded. A nucleotide-level set can show for any scoped gene
(a ClinVar card, a novel-variant row), so it is kept for all of them.

NO DRUG ARMS. A set whose title, short description or method text names a drug-selection arm (`DRUG_ARM_TEXT`), and two sets named outright (`DRUG_ARM_URNS`),
is left out: its scores answer to a drug, not to the variant alone.

THRESHOLDS. Where a set's own investigators published ranges for its scores (a MaveDB calibration marked investigator-provided), the ranges and their
labels are kept and a page can say which range a score falls in. A calibration made by anyone else, one that is private, research-use-only or replaced,
and any calibration that carries an ACMG evidence code (PS3, BS3 and the like) or an odds of pathogenicity, is never kept: a range is the assay's own
reading of its scale, never a classification of a variant.
"""
from __future__ import annotations

import csv
import gzip
import hashlib
import io
import json
import math
import os
import re
import time
from collections.abc import Iterable
from pathlib import Path

from core.paths import reference_dir
from core.variant_norm import bare_chrom

SCHEMA = "genomelens-mavedb-pack/1"
ROOT_NAME = "mavedb"
RECORD_NAME = "pack.json"
TABLE_NAME = "mavedb_scores.tsv.gz"
TABLE_COLUMNS = ("gene", "kind", "key", "score", "set")
ASSET = "mavedb_scores"
API = "https://api.mavedb.org/api/v1"
SITE = "https://www.mavedb.org"
#: The MaveDB licenses a set may carry to be kept, by the short name MaveDB gives them, with the version and the license text's address.
ALLOWED_LICENSES = {"CC0": ("1.0", "https://creativecommons.org/publicdomain/zero/1.0/"),
                    "CC BY 4.0": ("4.0", "https://creativecommons.org/licenses/by/4.0/")}
#: The papers MaveDB asks to be cited (PubMed records read 2026-12-13); each score set's own publication is cited beside its score.
CITATION = ("Esposito D et al. MaveDB: an open-source platform to distribute and interpret data from multiplexed assays of variant effect. "
            "Genome Biol 2019;20:223 (PMID 31679514); Rubin AF et al. MaveDB 2024: a curated community database with over seven million variant effects "
            "from multiplexed functional assays. Genome Biol 2025;26:13 (PMID 39838450).")
#: What the pack changed, which CC BY 4.0 asks to be stated wherever the data is shown.
CHANGES = ("only the rows MaveDB maps onto a MANE Select transcript or protein (or, for nucleotide-level sets, onto a GRCh38 single-nucleotide change) "
           "are kept, and each score is rounded to six significant digits")
#: A downloaded score table that expands past this is refused (a damaged or hostile response).
MAX_EXPANDED_BYTES = 128 * 1024 * 1024
#: A set that mixes in a drug-selection arm of an assay is left out: its scores are a response to a drug (or to a mixture with one), not a measure of the
#: variant alone, and the report must never print a drug-response readout beside a variant. The set's title, short description and method text are all read
#: (the record's title alone missed sets whose method text names the drug); a drug name or the word "drug" in any of them refuses the set. Methotrexate is not
#: here on purpose: it is the growth medium of a protein-fragment complementation assay and the score measures abundance, not a response to the drug.
DRUG_ARM_TEXT = re.compile(r"(?i)\b(cisplatin|olaparib|nutlin(?:-3a?)?|etoposide|ouabain|veratridine|brevetoxin|thiopurines?|thioguanine|mercaptopurine|drugs?)\b")
#: Sets refused by name, whatever their text says: BRCA2 exon 13 "global" scores (a weighted average of cisplatin, olaparib and control assays) and the BRCA1
#: cisplatin-resistance growth assay.
DRUG_ARM_URNS = frozenset({"urn:mavedb:00001268-0-1", "urn:mavedb:00001222-a-2"})
#: An ACMG evidence code or strength in a calibration's labels: such a calibration is a pathogenicity calibration and is never kept.
_ACMG_WORDS = re.compile(r"(?i)\b(PVS|PS|PM|PP|BA|BS|BP)\d\b|\bACMG\b|patho|benign")
#: The GRCh38 chromosome accessions, version exact (a GRCh37 accession such as NC_000017.10 is not here, so it is never read as GRCh38).
GRCH38_CHROMS = {
    "NC_000001.11": "1", "NC_000002.12": "2", "NC_000003.12": "3", "NC_000004.12": "4", "NC_000005.10": "5", "NC_000006.12": "6", "NC_000007.14": "7",
    "NC_000008.11": "8", "NC_000009.12": "9", "NC_000010.11": "10", "NC_000011.10": "11", "NC_000012.12": "12", "NC_000013.11": "13", "NC_000014.9": "14",
    "NC_000015.10": "15", "NC_000016.10": "16", "NC_000017.11": "17", "NC_000018.10": "18", "NC_000019.10": "19", "NC_000020.11": "20", "NC_000021.9": "21",
    "NC_000022.11": "22", "NC_000023.11": "X", "NC_000024.10": "Y", "NC_012920.1": "MT"}
_P_ONE = re.compile(r"p\.([A-Z][a-z]{2})(\d+)([A-Z][a-z]{2}|=)")
_G_SNV = re.compile(r"g\.(\d+)([ACGT])>([ACGT])")
_NA = ("", "NA", "N/A", "NaN", "nan", "None", "null")


# ── where the pack lives, and whether it is installed ───────────────────────────────────────────────────────────────────────────────────

def pack_dir() -> Path:
    """`reference/mavedb/` under the setup home (read each time, so a test or an operator can point it elsewhere)."""
    return reference_dir() / ROOT_NAME


def _sha256(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for block in iter(lambda: f.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def license_allowed(lic) -> tuple[bool, str]:
    """(allowed, why not) for a MaveDB license record (`{"shortName": ..., "version": ...}`) or a short name."""
    short = (lic.get("shortName") or lic.get("short")) if isinstance(lic, dict) else lic
    version = lic.get("version") if isinstance(lic, dict) else None
    if short not in ALLOWED_LICENSES:
        return False, f"its license is {short or 'not stated'}, and only CC0 and CC BY 4.0 sets are kept"
    if version not in (None, "", ALLOWED_LICENSES[short][0]):
        return False, f"its license is {short} version {version}, not the version reviewed ({ALLOWED_LICENSES[short][0]})"
    return True, ""


def _build_is_commercial() -> bool:
    """The same reading of GENOMELENS_BUILD the other license-gated readers use: commercial unless it says research, personal or noncommercial."""
    return os.environ.get("GENOMELENS_BUILD", "commercial").strip().lower() not in ("research", "personal", "noncommercial")


_RECORD_TEXT: dict[str, tuple] = {}


def _load_record(path: Path):
    """The record file's parsed JSON, read again only when the file changes (a page asks for it once per variant it lists)."""
    st = path.stat()
    key = (str(path), st.st_size, st.st_mtime_ns)
    hit = _RECORD_TEXT.get("record")
    if hit is None or hit[0] != key:
        _RECORD_TEXT["record"] = hit = (key, json.loads(path.read_text(encoding="utf-8")))
    return hit[1]


def _read_record() -> tuple[dict | None, str]:
    """(the pack's record, "") when the folder holds a sound one; otherwise (None, why). Sizes are checked here; SHA-256 in `status_record`."""
    path = pack_dir() / RECORD_NAME
    if not path.is_file():
        return None, "no record"
    try:
        rec = _load_record(path)
    except (OSError, ValueError):
        return None, "the record cannot be read"
    if not isinstance(rec, dict) or rec.get("schema") != SCHEMA or not isinstance(rec.get("files"), list) or not isinstance(rec.get("sets"), dict):
        return None, "the record is not this pack's"
    names = [f.get("name") for f in rec["files"] if isinstance(f, dict)]
    if names != [TABLE_NAME]:
        return None, "the record names files it should not"
    for f in rec["files"]:
        try:
            if (pack_dir() / f["name"]).stat().st_size != f.get("bytes"):
                return None, f"{f['name']} is not the size the record states"
        except OSError:
            return None, f"{f['name']} is missing"
    for urn, s in rec["sets"].items():
        ok, why = license_allowed((s or {}).get("license") or {})
        if not ok:
            return None, f"the record lists {urn}, but {why}"
    return rec, ""


_VERIFIED: dict[str, tuple] = {}
_PARSED: dict[str, tuple] = {}


def clear_cache() -> None:
    """Forget what was verified and parsed (a test that rewrites the folder calls this; the signature check catches a real change anyway)."""
    _VERIFIED.clear()
    _PARSED.clear()
    _RECORD_TEXT.clear()


def _signature(rec: dict) -> tuple:
    out = []
    for p in (pack_dir() / RECORD_NAME, pack_dir() / TABLE_NAME):
        st = p.stat()
        out.append((str(p), st.st_size, st.st_mtime_ns))
    return tuple(out)


def status_record() -> tuple[dict | None, str]:
    """(the record, "") when the pack is installed and its table is the one the record names (size and SHA-256); otherwise (None, why)."""
    from core.data_licence import usable
    ok, _why = usable(ASSET, commercial=_build_is_commercial())
    if not ok:
        return None, "refused: its license row does not allow this build to use it"
    rec, why = _read_record()
    if rec is None:
        return None, why
    try:
        sig = _signature(rec)
        if _VERIFIED.get("pack") != sig:
            if _sha256(pack_dir() / TABLE_NAME) != rec["files"][0].get("sha256"):
                _VERIFIED.pop("pack", None)
                return None, f"{TABLE_NAME} does not match its recorded SHA-256"
            _VERIFIED["pack"] = sig
    except OSError:
        return None, "a file cannot be read"
    return rec, ""


def record() -> dict | None:
    rec, _why = status_record()
    return rec


def installed() -> bool:
    return record() is not None


def status() -> tuple[str, str]:
    """("installed" | "not installed" | "damaged" | "refused", detail) for `setup.py --check` and the setup record."""
    rec, why = status_record()
    if rec is not None:
        return "installed", f"{len(rec['sets'])} score sets, {rec.get('rows', 0):,} scores, retrieved {rec.get('retrieved', '')}"
    if why == "no record":
        return "not installed", ""
    return ("refused", why) if why.startswith("refused") else ("damaged", why)


# ── reading the table ────────────────────────────────────────────────────────────────────────────────────────────────────────────────────

def _parse_table(path: Path, sets: dict) -> dict:
    """{("p", GENE, "p.Met18Thr"): [(urn, score)], ("g", "17:43124044:A:G"): [(GENE, urn, score)]} from the installed table. A row of a set the record
    does not list (and so whose license was not recorded) is not read."""
    out: dict[tuple, list] = {}
    with gzip.open(path, "rt", encoding="utf-8", newline="") as f:
        rd = csv.reader(f, delimiter="\t")
        if tuple(next(rd, ())) != TABLE_COLUMNS:
            raise ValueError("unexpected columns")
        for gene, kind, key, score, urn in rd:
            if urn not in sets:
                continue
            value = float(score)
            if kind == "p":
                out.setdefault(("p", gene.upper(), key), []).append((urn, value))
            elif kind == "g":
                out.setdefault(("g", key), []).append((gene, urn, value))
    return out


def _table() -> dict:
    rec = record()
    if rec is None:
        return {}
    sig = _signature(rec)
    hit = _PARSED.get("table")
    if hit is None or hit[0] != sig:
        try:
            value = _parse_table(pack_dir() / TABLE_NAME, rec["sets"])
        except (OSError, ValueError, EOFError, csv.Error, gzip.BadGzipFile, UnicodeDecodeError):
            return {}
        _PARSED["table"] = hit = (sig, value)
    return hit[1]


def set_info(urn: str) -> dict | None:
    """What the record keeps about one score set (license, citation, the investigators' own ranges), or None."""
    rec = record()
    s = (rec or {}).get("sets", {}).get(urn)
    return dict(s, urn=urn) if s else None


def mane_select(gene: str) -> dict | None:
    """The MANE Select accessions the pack was built against for `gene` (`refseq_nuc`, `refseq_prot`, `ensembl_nuc`, `ensembl_prot`), or None."""
    rec = record()
    return ((rec or {}).get("mane") or {}).get("genes", {}).get(str(gene or "").upper())


def protein_scores(gene: str, hgvs_p: str, transcript: str) -> list[dict]:
    """Scores of protein-level sets for one amino-acid change of `gene`, named on `transcript`. [] unless the pack is installed and `transcript` is,
    version exact, the gene's MANE Select transcript (RefSeq or Ensembl) the pack's rows were mapped onto: a protein change named on any other
    transcript can count its residues differently."""
    sel = mane_select(gene)
    if not sel or not hgvs_p or str(transcript or "").strip() not in (sel.get("refseq_nuc"), sel.get("ensembl_nuc")):
        return []
    key = str(hgvs_p).strip().replace("*", "Ter")
    if not _P_ONE.fullmatch(key):
        return []
    hits = _table().get(("p", str(gene).upper(), key), [])
    return [{"urn": urn, "score": score, "gene": str(gene).upper(), "kind": "p", "variant": key} for urn, score in hits]


def allele_scores(chrom, pos, ref: str, alt: str, build: str) -> list[dict]:
    """Scores of nucleotide-level sets for one single-nucleotide change, matched by its exact GRCh38 allele. [] unless the pack is installed and `build`
    is GRCh38: a position of another build is a different place."""
    if str(build or "").strip().lower() not in ("grch38", "hg38"):
        return []
    ref, alt = str(ref or "").upper(), str(alt or "").upper()
    if len(ref) != 1 or len(alt) != 1 or ref not in "ACGT" or alt not in "ACGT":
        return []
    try:
        key = f"{bare_chrom(chrom or '').upper()}:{int(pos)}:{ref}:{alt}"
    except (TypeError, ValueError):
        return []
    hits = _table().get(("g", key), [])
    return [{"urn": urn, "score": score, "gene": gene, "kind": "g", "variant": key} for gene, urn, score in hits]


def range_label(urn: str, score: float) -> str:
    """The label of the investigators' own published range the score falls in, or "" (no such ranges, or none holds the score)."""
    info = set_info(urn) or {}
    for r in info.get("thresholds") or ():
        lo, hi = r.get("lo"), r.get("hi")
        above = lo is None or score > lo or (r.get("lo_inclusive") and score == lo)
        below = hi is None or score < hi or (r.get("hi_inclusive") and score == hi)
        if above and below:
            return str(r.get("label") or "")
    return ""


def citation_of(info: dict) -> str:
    """The set's own publication, in a few words: first author, year, and PMID or DOI, as MaveDB's record gives them."""
    c = info.get("citation") or {}
    who = f"{c['first_author']} et al." if c.get("first_author") else ""
    when = str(c.get("year") or "")
    ident = f"PMID {c['pmid']}" if c.get("pmid") else (f"doi:{c['doi']}" if c.get("doi") else "")
    head = " ".join(p for p in (who, when) if p)
    return f"{head} ({ident})" if head and ident else (head or ident)


# ── distilling what the builder fetched ──────────────────────────────────────────────────────────────────────────────────────────────────

def _base(accession: str) -> str:
    return str(accession or "").split(".")[0]


def mane_index(mane: dict) -> tuple[dict, dict]:
    """(protein accession, version exact -> gene; any MANE accession without its version -> gene) for the MANE Select accessions in `mane`."""
    exact: dict[str, str] = {}
    loose: dict[str, str] = {}
    for gene, acc in mane.items():
        for k in ("refseq_prot", "ensembl_prot"):
            if acc.get(k):
                exact[acc[k]] = gene
        for k in ("refseq_nuc", "refseq_prot", "ensembl_nuc", "ensembl_prot"):
            if acc.get(k):
                loose[_base(acc[k])] = gene
    return exact, loose


def _split(hgvs: str) -> tuple[str, str]:
    """("NP_009225.1", "p.Ala280Tyr") from "NP_009225.1:p.Ala280Tyr"; ("", "") for an empty or NA cell."""
    h = str(hgvs or "").strip()
    if h in _NA or ":" not in h:
        return "", ""
    acc, _, change = h.partition(":")
    return acc.strip(), change.strip()


def _score(text) -> float | None:
    if str(text or "").strip() in _NA:
        return None
    try:
        v = float(text)
    except (TypeError, ValueError):
        return None
    return v if math.isfinite(v) else None


def is_nucleotide_table(csv_text: str) -> bool:
    """Whether a score table (even one row of it) is nucleotide-level: its first data row names its variant by `hgvs_nt`. The installer asks for one row of a
    set that targets no gene a page shows a protein change for, because only a nucleotide-level set can still be shown (by exact allele)."""
    rd = csv.DictReader(io.StringIO(csv_text, newline=""))
    row = next(rd, None)
    return row is not None and str(row.get("hgvs_nt") or "").strip() not in _NA


def target_symbols(score_set: dict) -> set[str]:
    """The gene symbols a set's record names: each target's name (and the words of it, so "BRCA1 RING domain" names BRCA1) and the HGNC name MaveDB mapped it to."""
    out: set[str] = set()
    for t in score_set.get("targetGenes") or ():
        for text in (t.get("name"), t.get("mappedHgncName")):
            out.update(w for w in re.split(r"[^A-Za-z0-9-]+", str(text or "").upper()) if w)
    return out


def distill_rows(urn: str, csv_text: str, mane: dict, expected_rows: int | None = None, protein_genes=None) -> tuple[list[tuple], dict]:
    """The table rows (gene, kind, key, score, urn) kept from one score set's `variants/data` CSV (namespaces scores and mavedb), and counts of what was
    left out and why. A protein-level row is kept only for a gene in `protein_genes` (the genes a page shows a protein change for; None keeps every gene):
    no page could show the others, so they are counted as `not_displayed` and not stored. Raises ValueError for a response that is not this set's table or whose row count is not `expected_rows`."""
    if len(csv_text) > MAX_EXPANDED_BYTES:
        raise ValueError("the score table is too large")
    rd = csv.DictReader(io.StringIO(csv_text, newline=""))
    need = ("accession", "scores.score", "mavedb.post_mapped_hgvs_g", "mavedb.post_mapped_hgvs_p")
    missing = [c for c in need if c not in (rd.fieldnames or ())]
    if missing:
        raise ValueError(f"columns missing: {missing}")
    exact, loose = mane_index(mane)
    stats = {"rows": 0, "unscored": 0, "unmapped": 0, "not_mane": 0, "not_grch38": 0, "not_single": 0, "ambiguous": 0, "not_displayed": 0, "kept_protein": 0, "kept_allele": 0}
    protein_ok = None if protein_genes is None else {g.upper() for g in protein_genes}
    found: dict[tuple, set] = {}
    for row in rd:
        stats["rows"] += 1
        if not str(row.get("accession") or "").startswith(urn + "#"):
            raise ValueError(f"a row of another score set ({row.get('accession')!r}) is in {urn}'s table")
        value = _score(row.get("scores.score"))
        if value is None:
            stats["unscored"] += 1
            continue
        p_acc, p_change = _split(row.get("mavedb.post_mapped_hgvs_p"))
        c_acc, _c = _split(row.get("mavedb.post_mapped_hgvs_c"))
        g_acc, g_change = _split(row.get("mavedb.post_mapped_hgvs_g"))
        nucleotide = str(row.get("hgvs_nt") or "").strip() not in _NA
        if nucleotide:
            if not g_acc:
                stats["unmapped"] += 1
                continue
            gene = loose.get(_base(c_acc)) or loose.get(_base(p_acc))
            m = _G_SNV.fullmatch(g_change)
            if gene is None:
                stats["not_mane"] += 1
                continue
            if g_acc not in GRCH38_CHROMS:
                stats["not_grch38"] += 1
                continue
            if m is None:
                stats["not_single"] += 1
                continue
            item = (gene, "g", f"{GRCH38_CHROMS[g_acc]}:{m[1]}:{m[2]}:{m[3]}")
        else:
            if not p_acc:
                stats["unmapped"] += 1
                continue
            gene = exact.get(p_acc)
            if gene is None:
                stats["not_mane"] += 1
                continue
            if not _P_ONE.fullmatch(p_change):
                stats["not_single"] += 1
                continue
            if protein_ok is not None and gene.upper() not in protein_ok:
                stats["not_displayed"] += 1
                continue
            item = (gene, "p", p_change)
        found.setdefault(item, set()).add(float(f"{value:.6g}"))
    if expected_rows is not None and stats["rows"] != expected_rows:
        raise ValueError(f"{stats['rows']:,} rows read, but MaveDB's record of {urn} lists {expected_rows:,}; the table is incomplete or changed while it was read")
    rows: list[tuple] = []
    for (gene, kind, key), values in sorted(found.items()):
        if len(values) > 1:                     # one variant listed twice with different scores in one set: which one stands cannot be told, so neither is kept
            stats["ambiguous"] += 1
            continue
        rows.append((gene, kind, key, f"{next(iter(values)):.6g}", urn))
        stats["kept_protein" if kind == "p" else "kept_allele"] += 1
    return rows, stats


def own_thresholds(score_set: dict) -> tuple[list[dict], str]:
    """(the ranges, the calibration's title) of the one calibration the set's own investigators published for its scores, or ([], "") when there is none,
    or more than one. A calibration that is not investigator-provided, is private, research-use-only or replaced, or carries an ACMG code, an ACMG
    classification, an odds of pathogenicity or a likelihood ratio in any of its ranges, is never kept."""
    eligible = []
    for cal in score_set.get("scoreCalibrations") or ():
        if not cal.get("investigatorProvided") or cal.get("private") or cal.get("researchUseOnly"):
            continue
        if cal.get("supersedingCalibrationUrn") or cal.get("hasPublishedReplacement"):
            continue
        classes = cal.get("functionalClassifications") or []
        if not classes:
            continue
        if any(c.get("acmgClassification") or c.get("oddspathsRatio") is not None or c.get("positiveLikelihoodRatio") is not None
               or _ACMG_WORDS.search(str(c.get("label") or "")) for c in classes):
            continue
        ranges = []
        for c in classes:
            rng = c.get("range")
            if not isinstance(rng, list | tuple) or len(rng) != 2 or not str(c.get("label") or "").strip():
                ranges = []
                break
            lo, hi = rng
            ranges.append({"label": str(c["label"]).strip(), "class": str(c.get("functionalClassification") or "not_specified"),
                           "lo": None if lo is None else float(lo), "hi": None if hi is None else float(hi),
                           "lo_inclusive": bool(c.get("inclusiveLowerBound")), "hi_inclusive": bool(c.get("inclusiveUpperBound"))})
        if ranges:
            eligible.append((ranges, str(cal.get("title") or "")))
    return eligible[0] if len(eligible) == 1 else ([], "")


def set_refusal(score_set: dict) -> str:
    """Why a set is left out ("license", "private", "usage_policy", "superseded", "drug_arm"), or "" when it may be kept."""
    if not license_allowed(score_set.get("license") or {})[0]:
        return "license"
    if score_set.get("private"):
        return "private"
    if str(score_set.get("dataUsagePolicy") or "").strip():
        return "usage_policy"
    if score_set.get("supersedingScoreSet"):
        return "superseded"
    if score_set.get("urn") in DRUG_ARM_URNS or any(DRUG_ARM_TEXT.search(str(score_set.get(k) or "")) for k in ("title", "shortDescription", "methodText")):
        return "drug_arm"
    return ""


def citation_fields(score_set: dict) -> dict:
    """First author, year, journal, PMID and DOI of the set's first primary publication, as MaveDB's record gives them (no lookup is made)."""
    pubs = score_set.get("primaryPublicationIdentifiers") or []
    if not pubs:
        dois = score_set.get("doiIdentifiers") or []
        return {"doi": dois[0].get("identifier")} if dois else {}
    p = pubs[0]
    authors = p.get("authors") or []
    first = next((a.get("name") for a in authors if a.get("primary")), None) or (authors[0].get("name") if authors else "")
    surname = str(first or "").split(",")[0].strip()
    out = {"first_author": surname, "year": p.get("publicationYear"), "journal": p.get("publicationJournal") or "", "doi": p.get("doi") or ""}
    if str(p.get("dbName") or "").lower() == "pubmed":
        out["pmid"] = str(p.get("identifier") or "")
    elif not out["doi"] and p.get("identifier"):
        out["doi"] = str(p.get("identifier"))
    return {k: v for k, v in out.items() if v not in (None, "")}


def set_entry(score_set: dict, *, retrieved: str, kind: str, kept: int, stats: dict) -> dict:
    """What the record keeps about one kept set. No free text from the set (its title or descriptions) is kept, so none can reach a page."""
    lic = score_set.get("license") or {}
    ranges, title = own_thresholds(score_set)
    return {"license": {"short": lic.get("shortName"), "long": lic.get("longName"), "link": lic.get("link"), "version": lic.get("version")},
            "license_checked": retrieved, "kind": kind, "rows_kept": kept, "num_variants": score_set.get("numVariants"),
            "published": score_set.get("publishedDate"), "modified": score_set.get("modificationDate"), "citation": citation_fields(score_set),
            "url": f"{SITE}/score-sets/{score_set.get('urn')}", "thresholds": ranges, "thresholds_from": title if ranges else "", "counts": stats}


def write_pack(folder: Path, rows: Iterable[tuple], record_fields: dict) -> dict:
    """Write the table (sorted, gzip with no name or time in its header, so the same rows are the same bytes) and then the record, each moved into place
    whole. Returns the record."""
    folder.mkdir(parents=True, exist_ok=True)
    rows = sorted(rows)
    buf = io.StringIO(newline="")
    w = csv.writer(buf, delimiter="\t", lineterminator="\n")
    w.writerow(TABLE_COLUMNS)
    w.writerows(rows)
    table = folder / TABLE_NAME
    tmp = folder / (TABLE_NAME + ".part")
    with open(tmp, "wb") as f, gzip.GzipFile(filename="", fileobj=f, mode="wb", mtime=0) as gz:
        gz.write(buf.getvalue().encode("utf-8"))
    os.replace(tmp, table)
    rec = {"schema": SCHEMA, "name": "MaveDB experimental functional-assay scores", "installed": time.strftime("%Y-%m-%d"), "asset": ASSET,
           "citation": CITATION, "changes": CHANGES, "rows": len(rows), **record_fields,
           "files": [{"name": TABLE_NAME, "bytes": table.stat().st_size, "sha256": _sha256(table)}]}
    part = folder / (RECORD_NAME + ".part")
    part.write_text(json.dumps(rec, indent=1, sort_keys=True) + "\n", encoding="utf-8")
    os.replace(part, folder / RECORD_NAME)
    clear_cache()
    return rec
